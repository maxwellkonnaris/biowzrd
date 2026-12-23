"""Keep provider records intact and join sample annotations only through explicit IDs."""

import csv
import re
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree

from . import archives, public, tables


def ena_details(runs, raw, warnings):
    samples = {}
    for field, tag in (("study_accession", "PROJECT"), ("sample_accession", "SAMPLE")):
        ids = sorted({r[field] for r in runs if re.fullmatch(r"[A-Z]+\d+", r.get(field, ""))})
        for start in range(0, len(ids), 50):
            batch = ids[start : start + 50]
            try:
                text = archives.fetch("https://www.ebi.ac.uk/ena/browser/api/xml/" + ",".join(batch))
                if "<!DOCTYPE" in text.upper():
                    raise ValueError("Unexpected XML document type")
                tree = ElementTree.fromstring(text)
                raw.setdefault("ena_xml", []).append(text)
                found = set()
                for node in tree:
                    accession = node.get("accession")
                    if accession not in batch:
                        continue
                    found.add(accession)
                    if tag == "SAMPLE":
                        attrs = samples.setdefault(accession, {})
                        for attr in node.findall(".//SAMPLE_ATTRIBUTE"):
                            key = "attribute_" + attr.findtext("TAG", "")
                            value = (
                                attr.findtext("VALUE", "") + " " + attr.findtext("UNITS", "")
                            ).strip()
                            attrs[key] = " | ".join(filter(None, (attrs.get(key), value)))
                if len(found) < len(batch):
                    warnings.append(
                        f"Missing {len(batch) - len(found)} linked {tag} records near {batch[0]}"
                    )
            except (OSError, ValueError, ElementTree.ParseError) as exc:
                warnings.append(
                    f"Linked {tag} metadata unavailable near {batch[0]} ({type(exc).__name__})"
                )
    for row in runs:
        yield {**row, **samples.get(row.get("sample_accession"), {})}


def read_sdrf(path, labels, linked):
    with tables.open_text(path) as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        names = []
        for i, key in enumerate(header):
            names.append(key if key not in names else f"{key} [{i + 1}]")
        for i, fields in enumerate(reader, 1):
            if len(fields) != len(names):
                raise ValueError("Unexpected number of SDRF columns")
            row = dict(zip(names, fields))
            run = row.get("Comment[ENA_RUN]", "").strip()
            sample = run or row.get("Assay Name", "").strip() or row.get("Source Name", "").strip()
            key = sample if sample and sample not in labels else f"{path.name} row {i}"
            labels[key] = row
            for url in row.get("Comment[FASTQ_URI]", "").split(";"):
                if url.startswith(("ftp://", "https://")):
                    linked[url] = ("FASTQ", run, "", "")


def capture(provider, source, items, raw, folder, metadata_only):
    warnings = []
    labels = {}
    linked = {}
    runs = []
    if provider == "BioStudies / ArrayExpress":
        for path in folder.glob("*.sdrf.txt"):
            try:
                read_sdrf(path, labels, linked)
            except (csv.Error, OSError, ValueError) as exc:
                warnings.append(f"Could not read all of {path.name} ({type(exc).__name__})")
    if provider == "GDC":
        for case in raw.get("cases", []):
            for sample in case.get("samples", []):
                if sample.get("sample_id"):
                    labels[sample["sample_id"]] = {
                        k: str(v) for k, v in sample.items() if v is not None
                    }
    if provider == "GEO":
        headers = {}
        acc, labels = public.series_metadata(folder / "series.txt.gz", headers)
        if acc != source.upper():
            raise ValueError("Unexpected GEO series in download")
        raw["headers"] = headers
        for key, rows in headers.items():
            for n, values in enumerate(rows, 1):
                if key.startswith("!Sample_") and len(values) == len(labels):
                    for sample, value in zip(labels.values(), values):
                        sample[key[8:] + (f"_{n}" if n > 1 else "")] = value
                if "supplementary_file" in key:
                    for url in values:
                        if url.startswith(("https://", "ftp://", "http://")):
                            linked[url] = ("GEO supplement", "", "", "")
        relations = str(headers.get("!Series_relation", []))
        ids = sorted(set(re.findall(r"\b[DES]RP\d+\b", relations)))
        if ids:
            try:
                raw["runs"] = list(archives.ena(ids, full=True))
            except (OSError, ValueError) as exc:
                warnings.append(f"Linked read records unavailable ({type(exc).__name__})")
    if provider in ("INSDC via ENA", "GEO"):
        runs = list(ena_details(raw.get("runs", []), raw, warnings))
        by_experiment = {}
        for row in runs:
            run = row["run_accession"]
            by_experiment.setdefault(row.get("experiment_accession"), []).append(row)
            if provider != "GEO":
                labels[run] = row
            for fmt in ("fastq", "submitted", "bam", "sra"):
                paths, sizes, hashes = [
                    row.get(fmt + "_" + k, "").split(";") for k in ("ftp", "bytes", "md5")
                ]
                for i, path in enumerate(paths):
                    if path:
                        url = "https://" + path.removeprefix("ftp://").removeprefix("https://")
                        linked[url] = (
                            fmt.upper(),
                            run,
                            sizes[i] if i < len(sizes) else "",
                            hashes[i] if i < len(hashes) else "",
                        )
        if provider == "GEO":
            for sample in labels.values():
                for k, v in list(sample.items()):
                    if k.startswith("relation"):
                        for exp in re.findall(r"\b[DES]RX\d+\b", v):
                            matches = by_experiment.get(exp, [])
                            if matches:
                                sample["linked_runs"] = " | ".join(r["run_accession"] for r in matches)
                                for name in matches[0]:
                                    values = {r.get(name, "") for r in matches}
                                    if len(values) == 1 and "" not in values:
                                        sample["ena_" + name] = values.pop()
    listing = []
    for item in items:
        name = item["file"]
        kind, run, _, _ = linked.pop(item["url"], ("", "", "", ""))
        if provider == "GEO":
            kind = {"raw.tsv.gz": "Gene counts", "series.txt.gz": "GEO Series Matrix"}[name]
        if name.endswith((".idf.txt", ".sdrf.txt")):
            kind = "Study description" if name.endswith(".idf.txt") else "Sample annotations"
        if not kind:
            kind = raw.get("data_type") or (
                "".join(Path(name).suffixes[-2:]).lstrip(".") or "Archive file"
            )
        present = (folder / name).is_file()
        status = "Downloaded" if present else ("Planned" if provider == "GEO" else "Listed")
        listing.append(
            dict(
                file=name,
                status=status,
                content=kind,
                run=run,
                expected_bytes=item["bytes"],
                md5=item["md5"],
                url=item["url"],
            )
        )
    for url, (kind, run, size, digest) in linked.items():
        listing.append(
            dict(
                file=Path(url).name,
                status="Linked",
                content=kind,
                run=run,
                expected_bytes=size,
                md5=digest,
                url=url,
            )
        )
    return dict(
        provider=provider,
        source=source,
        metadata_only=metadata_only,
        retrieved=datetime.now(timezone.utc).isoformat(),
        warnings=warnings,
        listing=listing,
        labels=labels,
        runs=runs,
        raw=raw,
    )


def wide(records):
    if not records:
        return []
    fields = list(dict.fromkeys(k for row in records for k in row))
    return [{k: r.get(k, "") for k in fields} for r in records]


def fields(archive):
    rows = []

    def visit(value, key):
        if len(rows) >= 10000 or "contact" in key.lower():
            return
        if isinstance(value, dict):
            for k, v in value.items():
                visit(v, f"{key}.{k}" if key else k)
        elif isinstance(value, list):
            for i, v in enumerate(value):
                visit(v, f"{key}[{i + 1}]")
        elif value is not None and value != "":
            rows.append(dict(field=key, value=str(value)[:4000]))

    raw = archive["raw"]
    if archive["provider"] == "GEO":
        for k, values in raw["headers"].items():
            if k.startswith("!Series_"):
                visit(values, k[8:])
    elif archive["provider"] == "INSDC via ENA":
        for k in (
            "study_accession",
            "study_title",
            "study_description",
            "project_name",
            "scientific_name",
            "library_strategy",
            "instrument_platform",
        ):
            visit(sorted({r[k] for r in archive["runs"] if r.get(k)}), k)
    else:
        visit(raw, "")
    return rows
