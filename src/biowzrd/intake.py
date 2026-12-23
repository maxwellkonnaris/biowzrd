"""Resolve public IDs into a reviewable file list, then download and audit it."""

import hashlib
import http.client
import ipaddress
import json
import re
import shutil
import socket
import ssl
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import quote, unquote, urljoin, urlsplit

from . import annotations, archives, public, quality, tables, tools

UNSUPPORTED = set(
    ".exe .bat .cmd .sh .ps1 .html .htm .js .lnk .desktop .app .py .msi .com .scr".split()
)


def record(url, size=None, md5="", name=None):
    name = name or unquote(urlsplit(url).path.rsplit("/", 1)[-1])
    if (
        not name
        or name.startswith(".")
        or re.search(r'[<>:"/\\|?*\x00-\x1f]', name)
        or name.endswith((" ", "."))
    ):
        raise ValueError("Use a direct file link with a valid filename")
    if Path(name).suffix.lower() in UNSUPPORTED:
        raise ValueError("Choose a data file, not an application or web page")
    if md5 and not re.fullmatch("[a-fA-F0-9]{32}", md5):
        raise ValueError("Invalid provider MD5")
    if size is not None and int(size) <= 0:
        raise ValueError("Empty file in public record")
    return dict(file=name, url=url, bytes=int(size) if size else None, md5=(md5 or "").lower())


def metadata(url):
    return json.loads(archives.fetch(url))


def deposited_files(node):
    if isinstance(node, list):
        for part in node:
            yield from deposited_files(part)
    if isinstance(node, dict):
        if "path" in node and "size" in node:
            yield node
        for key in ("files", "subsections"):
            yield from deposited_files(node.get(key))


def normalize(source):
    value = source.strip()
    cloud = re.fullmatch(r"(s3|gs)://([a-z0-9.-]+)/([^?#]+)", value)
    if cloud:
        host = "s3.amazonaws.com" if cloud[1] == "s3" else "storage.googleapis.com"
        return f"https://{host}/{cloud[2]}/{cloud[3]}"
    links = [
        (r"www.ncbi.nlm.nih.gov/geo/query/acc.cgi\?acc=(GSE\d+)", ""),
        (r"www.ebi.ac.uk/ena/browser/view/([A-Z]+\d+)", ""),
        (r"www.ncbi.nlm.nih.gov/sra/([A-Z]+\d+)", ""),
        (r"www.encodeproject.org/(?:experiments|files)/(ENC[A-Z0-9]+)", ""),
        (r"portal.gdc.cancer.gov/files/([a-f0-9-]+)", ""),
        (r"www.ebi.ac.uk/biostudies/(?:arrayexpress/)?studies/([A-Z0-9-]+)", ""),
        (r"zenodo.org/records/(\d+)", "zenodo:"),
        (r"(?:[a-z0-9-]+.)?figshare.com/articles/[^?#]+/(\d+)", "figshare:"),
    ]
    for pattern, prefix in links:
        match = re.fullmatch("https://" + pattern.replace(".", r"\.") + "/?", value, re.I)
        if match:
            return prefix + match[1]
    return value


def encode(acc):
    kind = "files" if acc.startswith("ENCFF") else "experiments"
    d = metadata(f"https://www.encodeproject.org/{kind}/{acc}/?format=json")
    rows = [d] if kind == "files" else d["files"]
    return (
        "ENCODE",
        [
            record("https://www.encodeproject.org" + f["href"], f["file_size"], f["md5sum"])
            for f in rows
            if f.get("status") == "released" and not f.get("restricted") and f.get("href")
        ],
        d,
    )


def gdc(acc):
    uid = acc.split(":")[-1].lower()
    base = "https://api.gdc.cancer.gov/"
    d = metadata(
        base + "files/" + uid + "?expand=cases.project,cases.samples,analysis,associated_entities"
    )["data"]
    if d.get("access") != "open":
        raise ValueError("This GDC file is not open access")
    return "GDC", [record(base + "data/" + uid, d["file_size"], d["md5sum"], d["file_name"])], d


def biostudies(acc):
    base = "https://www.ebi.ac.uk/biostudies/"
    d = metadata(base + "api/v1/studies/" + acc)
    return (
        "BioStudies / ArrayExpress",
        [
            record(base + "files/" + acc + "/" + quote(f["path"]), f["size"])
            for f in deposited_files(d["section"])
        ],
        d,
    )


def zenodo(acc):
    d = metadata("https://zenodo.org/api/records/" + acc.split(":")[1])
    return (
        "Zenodo",
        [
            record(
                f["links"]["self"], f["size"], f["checksum"].removeprefix("md5:"), Path(f["key"]).name
            )
            for f in d["files"]
            if Path(f["key"]).suffix.lower() not in UNSUPPORTED
        ],
        d,
    )


def figshare(acc):
    d = metadata("https://api.figshare.com/v2/articles/" + acc.split(":")[1])
    return (
        "Figshare",
        [
            record(f["download_url"], f["size"], f["computed_md5"], f["name"])
            for f in d["files"]
            if not f.get("is_link_only") and Path(f["name"]).suffix.lower() not in UNSUPPORTED
        ],
        d,
    )


def resolve(source, build):
    acc = source.upper()
    if re.fullmatch(r"GSE\d+", acc):
        files = public.geo(acc, "data", build)["files"]
        return "GEO", [record(url, name=name) for name, url in files.items()], {}
    if re.fullmatch(r"(?:[DES]R[RPXS]|PRJ(?:NA|EB|DB)|SAM[NED][A-Z]?)\d+", acc):
        runs = list(archives.ena([acc], full=True))
        selected = [r for r in runs if r["fastq_ftp"]]
        entries = archives.transfer_rows(selected, "data") if selected else []
        return (
            "INSDC via ENA",
            [record(url, size, md5) for url, _, md5, size in entries],
            {"runs": runs},
        )
    if re.fullmatch(r"ENC(?:SR|FF)[A-Z0-9]{6}", acc):
        return encode(acc)
    if re.fullmatch(r"(GDC:)?[0-9A-F]{8}(?:-[0-9A-F]{4}){3}-[0-9A-F]{12}", acc):
        return gdc(acc)
    if re.fullmatch(r"(E-[A-Z]+|S-[A-Z]+)-?\d+", acc):
        return biostudies(acc)
    if re.fullmatch(r"ZENODO:\d+", acc):
        return zenodo(acc)
    if re.fullmatch(r"FIGSHARE:\d+", acc):
        return figshare(acc)
    if source.startswith("https://"):
        parts = public_url(source)
        if parts.query or parts.fragment:
            raise ValueError("Use a stable public HTTPS file URL without tokens or query parameters")
        return parts.hostname, [record(source)], {}
    raise ValueError("Enter an archive ID, zenodo:ID, figshare:ID or a direct public HTTPS file link")


def public_url(url):
    parts = urlsplit(url)
    if (
        parts.scheme != "https"
        or not parts.hostname
        or parts.port not in (None, 443)
        or parts.username is not None
        or "\\" in url
        or any(c.isspace() for c in url)
    ):
        raise ValueError("Only public HTTPS downloads on port 443 are supported")
    return parts


def connect(host):
    # Use the checked address for the connection, and the original host for TLS.
    ips = [
        ipaddress.ip_address(a[4][0]) for a in socket.getaddrinfo(host, 443, type=socket.SOCK_STREAM)
    ]
    if not ips or any(not ip.is_global or ip.is_multicast for ip in ips):
        raise ValueError("The download host must resolve to public addresses")
    for ip in sorted(set(ips), key=lambda ip: ip.version):
        try:
            sock = socket.create_connection((str(ip), 443), timeout=20)
        except OSError:
            continue
        conn = http.client.HTTPSConnection(host, timeout=60)
        with sock:
            conn.sock = ssl.create_default_context().wrap_socket(sock, server_hostname=host)
        conn.sock.settimeout(60)
        return conn
    raise ValueError(f"Could not reach {host}. Check the archive or retry later.")


@contextmanager
def remote(url):
    for _ in range(6):
        parts = public_url(url)
        conn = connect(parts.hostname)
        try:
            target = (parts.path or "/") + ("?" + parts.query if parts.query else "")
            conn.request("GET", target, headers={"User-Agent": "biowzrd public data download"})
            response = conn.getresponse()
            if response.status in (301, 302, 303, 307, 308) and response.getheader("location"):
                url = urljoin(url, response.getheader("location"))
                continue
            if response.status != 200 or response.headers.get_content_type() == "text/html":
                raise ValueError(
                    f"Expected a public data file from {parts.hostname} (HTTP {response.status})"
                )
            yield response
            return
        finally:
            conn.close()
    raise ValueError("Too many download redirects")


def retrieve(item, folder):
    limit = item["bytes"] or 2 * 1024**3
    h = hashlib.md5(usedforsecurity=False)
    with remote(item["url"]) as response, tables.output(folder / item["file"], binary=True) as out:
        length = response.getheader("Content-Length")
        expected = item["bytes"] or (int(length) if length else None)
        if expected and expected > limit:
            raise ValueError("Direct files without an archive size are limited to 2 GiB")
        while block := response.read(1024**2):
            if out.tell() + len(block) > limit:
                raise ValueError("Download exceeded the expected size")
            h.update(block)
            out.write(block)
        if (
            not out.tell()
            or (expected and out.tell() != expected)
            or (item["md5"] and h.hexdigest() != item["md5"])
        ):
            raise ValueError(f"Download incomplete or checksum mismatch for {item['file']}")


def get(source, output, build=public.BUILDS[0], execute=False, plan_id=None, metadata_only=False):
    source = normalize(source)
    try:
        provider, items, raw = resolve(source, build)
    except (TypeError, KeyError, AttributeError) as exc:
        raise ValueError("Archive metadata did not contain a usable public file list") from exc
    if (not items and not (raw and metadata_only)) or len({r["file"].casefold() for r in items}) != len(
        items
    ):
        raise ValueError(
            "No public files or ambiguous filenames. Choose a single file ID or direct URL."
        )
    items.sort(key=lambda r: r["file"])
    token = hashlib.sha256(
        json.dumps([source, provider, items, metadata_only], sort_keys=True).encode()
    ).hexdigest()
    size = sum(r["bytes"] or 0 for r in items)
    if not execute:
        return dict(
            plan_only=True,
            provider=provider,
            plan_id=token,
            files=len(items),
            bytes=size or None,
            names=[r["file"] for r in items[:10]],
            listing=items,
            metadata_only=metadata_only,
            output=str(output),
        )
    if plan_id and plan_id != token:
        raise ValueError("The archive listing changed. Preview the download again.")
    with tools.workdir(output) as root:
        if not metadata_only and size > shutil.disk_usage(root).free:
            raise ValueError("Insufficient free space for this download")
        data = root / "data"
        manifest = root / "downloads.tsv"
        if items:
            tables.write_rows(manifest, items)
        downloaded = items
        if metadata_only:
            downloaded = [
                r
                for r in items
                if (provider == "GEO" and r["file"] == "series.txt.gz")
                or (
                    provider == "BioStudies / ArrayExpress"
                    and r["file"].endswith((".idf.txt", ".sdrf.txt"))
                )
            ]
            data.mkdir()
            for item in downloaded:
                if provider == "GEO":
                    public.fetch(item["url"], data / item["file"])
                else:
                    retrieve(item, data)
            manifest = None
        elif provider == "GEO":
            public.geo(source, data, build, execute=True)
            manifest = None
        else:
            data.mkdir()
            for item in items:
                retrieve(item, data)
        archive = annotations.capture(provider, source, items, raw, data, metadata_only)
        result = quality.quality(root / "quality", directory=data, manifest=manifest, archive=archive)
        return dict(
            result, provider=provider, available=len(items), downloaded=len(downloaded), data=str(data)
        )
