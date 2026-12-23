"""Bounded, public metadata queries and verified ENA transfers."""

import csv
import hashlib
import io
import json
import re
import time
from pathlib import Path
from urllib import error, parse, request

from .reads import fingerprint
from .tables import output, rows


def fetch(address, params=None):
    if params:
        address += "?" + parse.urlencode(params, safe=",")
    for attempt in range(3):
        try:
            req = request.Request(
                address, headers={"User-Agent": "biowzrd (github.com/maxwellkonnaris/biowzrd)"}
            )
            with request.urlopen(req, timeout=35) as response:
                result = response.read(32 * 1024 * 1024 + 1)
            if len(result) > 32 * 1024 * 1024:
                raise ValueError("Metadata response exceeds 32 MiB. Narrow the query.")
            return result.decode("utf-8-sig")
        except error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise
        except (error.URLError, TimeoutError):
            if attempt == 2:
                raise
        time.sleep(2**attempt)


def ena(accessions, *, full=False):
    seen = set()
    for accession in accessions:
        if not re.fullmatch(r"[A-Za-z]+[0-9]+", accession):
            raise ValueError(f"Invalid ENA accession: {accession!r}")
        fields = [
            "study_accession",
            "run_accession",
            "sample_accession",
            "fastq_ftp",
            "fastq_md5",
            "fastq_bytes",
        ]
        text = fetch(
            "https://www.ebi.ac.uk/ena/portal/api/filereport",
            dict(
                accession=accession.upper(),
                result="read_run",
                fields="all" if full else ",".join(fields),
                format="tsv",
            ),
        )
        reader = csv.DictReader(io.StringIO(text), delimiter="\t")
        if not set(fields) <= set(reader.fieldnames or []):
            raise ValueError(f"Unexpected ENA response for {accession}")
        found = False
        for row in reader:
            if None in row or None in row.values() or not row["run_accession"]:
                raise ValueError(f"Malformed ENA result for {accession}")
            found = True
            run = row["run_accession"]
            if run not in seen:
                seen.add(run)
                yield row if full else {k: row[k] for k in fields}
        if not found:
            raise ValueError(f"No public runs for {accession}")


def transfers(manifest, directory):
    records = rows(manifest, ["run_accession", "fastq_ftp", "fastq_md5", "fastq_bytes"])
    yield from transfer_rows(records, directory)


def transfer_rows(records, directory):
    seen = set()
    for row in records:
        run = row["run_accession"]
        if not re.fullmatch("[DES]RR[0-9]+", run):
            raise ValueError(f"Unexpected run accession: {run!r}")
        for link, md5, size in zip(
            *(row[k].split(";") for k in ("fastq_ftp", "fastq_md5", "fastq_bytes")), strict=True
        ):
            address = link.removeprefix("ftp://").removeprefix("https://")
            name = address.split("/")[-1]
            if not re.fullmatch(
                r"ftp\.sra\.ebi\.ac\.uk/vol1/fastq/(?:[A-Za-z0-9_-]+/)+[A-Za-z0-9_.-]+", address
            ) or not re.fullmatch(run + r"(?:_[0-9]+)?\.fastq\.gz", name):
                raise ValueError(f"Missing or unsupported ENA FASTQ location for {run}")
            if name in seen or not re.fullmatch(r"[a-fA-F0-9]{32}", md5) or int(size) < 1:
                raise ValueError(f"Duplicate file or invalid checksum/size for {name}")
            seen.add(name)
            yield ("https://" + address, Path(directory) / name, md5.lower(), int(size))
    if not seen:
        raise ValueError("The download manifest is empty")


def download(manifest, directory, execute=False):
    files = list(transfers(manifest, directory))
    result = dict(
        files=len(files),
        bytes=sum(f[3] for f in files),
        downloaded=0,
        verified_existing=0,
        plan_only=not execute,
    )
    if not execute:
        return result
    for address, path, expected, size in files:
        if path.is_symlink():
            raise ValueError(f"Refusing symbolic link: {path}")
        if path.exists():
            if path.stat().st_size != size or fingerprint(path, "md5") != expected:
                raise ValueError(f"Existing file differs from ENA metadata, left untouched: {path}")
            result["verified_existing"] += 1
            continue
        h = hashlib.md5(usedforsecurity=False)
        with output(path, binary=True) as handle, request.urlopen(address, timeout=60) as response:
            while chunk := response.read(1024 * 1024):
                if handle.tell() + len(chunk) > size:
                    raise ValueError(f"Unexpected size: {path}")
                h.update(chunk)
                handle.write(chunk)
            if handle.tell() != size or h.hexdigest() != expected:
                raise ValueError(f"Transfer failed size or MD5 check: {path}")
        result["downloaded"] += 1
    return result


def samples(service, limit, experiment=None):
    if not 1 <= limit <= 10000:
        raise ValueError("Use a limit between 1 and 10000")
    page_size = min(limit, 100)
    emitted = set()
    next_url = None
    while len(emitted) < limit:
        if service == "mgnify":
            params = dict(page=len(emitted) // page_size + 1, page_size=page_size)
            if experiment:
                params["experiment-type"] = experiment
            address = "https://www.ebi.ac.uk/metagenomics/api/v1/samples"
        else:
            params = dict(limit=page_size)
            if experiment:
                params["sequence_type"] = experiment
            address = "https://api.mg-rast.org/search"
        response = json.loads(fetch(next_url) if next_url else fetch(address, params))
        if (
            not isinstance(response, dict)
            or not isinstance(response.get("data"), list)
            or not isinstance(response.get("links") or {}, dict)
        ):
            raise ValueError(f"Invalid metadata response from {service}")
        data = response["data"]
        next_url = (
            (response.get("links") or {}).get("next") if service == "mgnify" else response.get("next")
        )
        if next_url and (not isinstance(next_url, str) or not next_url.startswith(address + "?")):
            raise ValueError(f"Unexpected pagination link from {service}")
        for item in data:
            if not isinstance(item, dict) or (
                service == "mgnify" and not isinstance(item.get("attributes"), dict)
            ):
                raise ValueError(f"Malformed record from {service}")
            if service == "mgnify":
                attr = item["attributes"]
                row = {
                    "id": item["id"],
                    **{
                        k: attr.get(k)
                        for k in (
                            "accession",
                            "biosample",
                            "sample-name",
                            "collection-date",
                            "environment-biome",
                            "species",
                        )
                    },
                }
            else:
                row = {
                    k: item.get(k)
                    for k in (
                        "metagenome_id",
                        "project_id",
                        "sample_id",
                        "project_name",
                        "sequence_type",
                        "biome",
                        "seq_meth",
                    )
                }
            key = row.get("id") or row.get("metagenome_id")
            if not isinstance(key, str) or not key or key in emitted:
                raise ValueError(f"Missing or repeated identifier from {service}: {key!r}")
            emitted.add(key)
            yield row
            if len(emitted) >= limit:
                return
        if not data or not next_url:
            return


def publications(pmids):
    ids = list(dict.fromkeys(pmids))
    if any(not re.fullmatch("[0-9]+", i) for i in ids):
        raise ValueError("PubMed identifiers must be numeric")
    for start in range(0, len(ids), 100):
        if start:
            time.sleep(0.4)
        chunk = ids[start : start + 100]
        data = json.loads(
            fetch(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                dict(db="pubmed", id=",".join(chunk), retmode="json"),
            )
        )
        if not isinstance(data, dict) or not isinstance(data.get("result"), dict):
            raise ValueError("Malformed PubMed metadata response")
        data = data["result"]
        for pmid in chunk:
            record = data.get(pmid, {})
            if (
                not isinstance(record, dict)
                or not isinstance(record.get("articleids", []), list)
                or any(not isinstance(v, dict) for v in record.get("articleids", []))
            ):
                raise ValueError(f"Malformed PubMed record for {pmid}")
            if not record.get("title"):
                raise ValueError(f"No PubMed record for {pmid}")
            yield dict(
                PMID=pmid,
                Title=record["title"],
                Journal=record.get("source"),
                Date=record.get("pubdate"),
                DOI=next(
                    (x["value"] for x in record.get("articleids", []) if x["idtype"] == "doi"), ""
                ),
                Link=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            )


def kegg(code):
    if not re.fullmatch(r"[a-z][a-z0-9]{1,9}(?::[\w.-]+)?", code):
        raise ValueError("Use a KEGG organism code or gene ID")
    for line in fetch("https://rest.kegg.jp/conv/ncbi-geneid/" + code).splitlines():
        source, dest = line.split("\t")
        if not dest.startswith("ncbi-geneid:"):
            raise ValueError("Unexpected KEGG identifier")
        yield {"KEGG": source, "Entrez": dest.split(":")[1]}


def search(terms, limit=25, project=None, platform=None, layout=None, strategy=None):
    """Discover studies by title or request a bounded archive run catalog."""
    if not 1 <= limit <= 10000:
        raise ValueError("Use a limit between 1 and 10000")
    if project:
        if terms or not re.fullmatch(r"(?:PRJ[A-Z]+|[DES]RP)[0-9]+", project.upper()):
            raise ValueError("Use title terms or --project with a valid project ID")
        field = "study_accession" if project.upper().startswith("PRJ") else "secondary_study_accession"
        clauses = [f'{field}="{project.upper()}"']
        for name, value in (
            ("instrument_platform", platform),
            ("library_layout", layout),
            ("library_strategy", strategy),
        ):
            if value:
                if not re.fullmatch(r"[\w .-]{1,60}", value):
                    raise ValueError(f"Invalid filter for {name}")
                clauses.append(f'{name}="{value}"')
        fields = "run_accession,study_accession,sample_accession,library_strategy,library_layout,instrument_platform,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes"
        result = "read_run"
    else:
        if any((platform, layout, strategy)):
            raise ValueError("Run filters require --project")
        words = " ".join(terms).split()
        if not 1 <= len(words) <= 12 or any(not re.fullmatch(r"[\w.-]{1,60}", w) for w in words):
            raise ValueError("Supply 1–12 simple study title terms or --project")
        clauses = [f'study_title="*{word}*"' for word in words]
        fields = "study_accession,secondary_study_accession,study_title,first_public"
        result = "study"
    body = fetch(
        "https://www.ebi.ac.uk/ena/portal/api/search",
        dict(result=result, query=" AND ".join(clauses), fields=fields, limit=limit, format="tsv"),
    )
    reader = csv.DictReader(io.StringIO(body), delimiter="\t", strict=True)
    cols = fields.split(",")
    if sorted(reader.fieldnames or []) != sorted(cols):
        raise ValueError("Unexpected search columns from ENA")
    seen = set()
    for row in reader:
        if len(seen) >= limit:
            break
        key = row[cols[0]]
        if not key or key in seen or None in row or None in row.values():
            raise ValueError("Missing, malformed or repeated ENA result")
        seen.add(key)
        yield {k: row[k] for k in cols}


def discover(source, terms, limit=20):
    import xml.etree.ElementTree as ET

    if source not in ("geo", "sra") or not 1 <= limit <= 100 or not " ".join(terms).strip():
        raise ValueError("Choose geo or sra, a nonempty search and a limit from 1 to 100")
    root = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    db = "gds" if source == "geo" else "sra"
    query = " ".join(terms)
    if len(query) > 500:
        raise ValueError("Search query exceeds 500 characters")
    if source == "geo":
        query = f"({query}) AND gse[ETYP]"
    try:
        search = json.loads(
            fetch(root + "esearch.fcgi", dict(db=db, term=query, retmax=limit, retmode="json"))
        )["esearchresult"]
        ids = search["idlist"]
        if not isinstance(ids, list) or any(not isinstance(i, str) or not i.isdigit() for i in ids):
            raise ValueError("Unexpected NCBI search results")
        for start in range(0, min(len(ids), limit), 10):
            chunk = ids[start : min(start + 10, limit)]
            time.sleep(0.4)
            batch = json.loads(
                fetch(root + "esummary.fcgi", dict(db=db, id=",".join(chunk), retmode="json"))
            )["result"]
            for uid in chunk:
                rec = batch[uid]
                if source == "geo":
                    acc = rec["accession"]
                    if not re.fullmatch("GSE[0-9]+", acc):
                        raise ValueError("Expected a GEO series accession")
                    yield dict(
                        series=acc,
                        title=rec["title"],
                        organism=rec.get("taxon"),
                        samples=rec.get("n_samples"),
                        project=rec.get("bioproject"),
                        date=rec.get("pdat"),
                        platform=rec.get("gpl"),
                        pmids=";".join(map(str, rec.get("pubmedids") or [])),
                        url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + acc,
                    )
                else:
                    doc = ET.fromstring("<Record>" + rec["expxml"] + rec["runs"] + "</Record>")

                    def attr(tag, name="acc"):
                        node = doc.find(tag)
                        return node.get(name, "") if node is not None else ""

                    experiment = attr("Experiment")
                    if not experiment:
                        raise ValueError("Missing SRA experiment identifier")
                    yield dict(
                        experiment=experiment,
                        study=attr("Study"),
                        sample=attr("Sample"),
                        title=doc.findtext("Summary/Title"),
                        organism=attr("Organism", "ScientificName"),
                        strategy=doc.findtext("Library_descriptor/LIBRARY_STRATEGY"),
                        platform=doc.findtext("Summary/Platform"),
                        run_accessions=";".join(
                            n.get("acc", "")
                            for n in doc.findall("Run")
                            if n.get("is_public", "true") == "true"
                        ),
                        url="https://www.ncbi.nlm.nih.gov/sra/" + experiment,
                    )
    except (KeyError, AttributeError, TypeError, ET.ParseError) as e:
        raise ValueError(f"Malformed NCBI {source.upper()} metadata") from e
