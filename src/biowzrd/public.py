"""Public study imports. Never infer an experimental design from sample titles."""

import csv
import gzip
import re
import urllib.request
from pathlib import Path

from . import reads, reports, tables, tools

BUILDS = ("GRCh38.p13", "GRCh38.p14", "GRCm39", "GRCm38.p6")
LIMIT = 128 * 1024**2
MAX_CELLS = 5_000_000


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise ValueError("Unexpected redirect from the NCBI archive")


def fetch(url, path):
    request = urllib.request.Request(url, headers={"User-Agent": "biowzrd/geo"})
    with urllib.request.build_opener(NoRedirect()).open(request, timeout=45) as response:
        size = response.headers.get("Content-Length")
        if size and int(size) > LIMIT:
            raise ValueError("GEO file exceeds the 128 MiB download limit")
        with tables.output(path, binary=True) as target:
            n = 0
            while block := response.read(1024**2):
                if not n and not block.startswith(b"\x1f\x8b"):
                    raise ValueError("Expected a gzip file from GEO. Check accession and genome build.")
                n += len(block)
                if n > LIMIT:
                    raise ValueError("GEO file exceeds the 128 MiB download limit")
                target.write(block)
            if not n or (size and n != int(size)):
                raise ValueError("Incomplete GEO file")
    # Read through the gzip trailer, including any expression block skipped by the metadata parser.
    with gzip.open(path, "rb") as raw:
        expanded = 0
        while block := raw.read(1024**2):
            expanded += len(block)
            if expanded > 512 * 1024**2:
                raise ValueError("Expanded GEO file exceeds 512 MiB")


def geo(accession, output, build=BUILDS[0], execute=False):
    acc = accession.strip().upper()
    if not re.fullmatch(r"GSE[1-9][0-9]{0,9}", acc) or build not in BUILDS:
        raise ValueError("Use a GEO Series accession (e.g. GSE52778) and a supported genome build")
    prefix = "https://ftp.ncbi.nlm.nih.gov/geo/"
    family = "GSE" + acc[3:-3] + "nnn"
    urls = {
        "raw.tsv.gz": f"{prefix}rnaseq_counts/{family}/{acc}_raw_counts_{build}_NCBI.tsv.gz",
        "series.txt.gz": f"{prefix}series/{family}/{acc}/matrix/{acc}_series_matrix.txt.gz",
    }
    if not execute:
        return dict(
            plan_only=True, accession=acc, files=urls, output=str(output), max_bytes_per_file=LIMIT
        )
    with tools.workdir(output) as root:
        for name, url in urls.items():
            try:
                fetch(url, root / name)
            except OSError as exc:
                raise ValueError(
                    f"Could not retrieve {url}. Check that GEO provides this raw count build and a single Series Matrix. {exc}"
                ) from exc
        return import_series(root, root / "raw.tsv.gz", root / "series.txt.gz", acc, urls)


def series_metadata(path, headers=None):
    fields = {
        "!Sample_geo_accession": "Sample",
        "!Sample_title": "Title",
        "!Sample_source_name_ch1": "Source",
        "!Sample_organism_ch1": "Organism",
    }
    data = {}
    accession = None
    with tables.open_text(path) as stream:
        for _ in range(10001):
            line = stream.readline(4 * 1024**2)
            if not line or line.startswith("!series_matrix_table_begin"):
                break
            if len(line) >= 4 * 1024**2 or stream.tell() > 64 * 1024**2:
                raise ValueError("GEO metadata is too large")
            if not line.strip():
                continue
            tag, *values = next(csv.reader([line], delimiter="\t", strict=True))
            if headers is not None:
                headers.setdefault(tag, []).append(values)
            if tag == "!Series_geo_accession":
                if accession or len(values) != 1:
                    raise ValueError("Expected one GEO Series")
                accession = values[0]
            if tag == "!Sample_characteristics_ch1":
                parts = [s.partition(": ") for s in values]
                keys = {s[0].strip() for s in parts if s[1]}
                if len(keys) == 1 and all(s[1] or not s[0] for s in parts):
                    label = "trait_" + keys.pop()
                    values = [s[2] for s in parts]
                else:
                    label = "characteristic"
                key = label
                i = 2
                while key in data:
                    key = label + "_" + str(i)
                    i += 1
                data[key] = values
            elif tag in fields:
                if fields[tag] in data:
                    raise ValueError(f"Duplicate GEO field {tag}")
                data[fields[tag]] = values
        else:
            raise ValueError("Too many GEO metadata lines")
    ids = data.get("Sample", [])
    if (
        not re.fullmatch("GSE[0-9]+", accession or "")
        or not ids
        or len(ids) != len(set(ids))
        or any(not re.fullmatch("GSM[0-9]+", s) for s in ids)
        or any(len(v) != len(ids) for v in data.values())
    ):
        raise ValueError("Missing, duplicate or inconsistent Series Matrix identifiers or fields")
    return accession, {
        s: {"Sample": s, **{k: v[i] for k, v in data.items() if k != "Sample"}}
        for i, s in enumerate(ids)
    }


def integer(value):
    if not re.fullmatch("[0-9]{1,16}", value) or int(value) >= 2**53:
        raise ValueError(f"Expected a nonnegative raw integer count, got {value[:50]!r}")
    return int(value)


def export_matrix(root, counts, metadata, *, select=False):
    seen = set()
    names = []
    totals = {}
    observed = {}

    def matrix():
        for row in tables.rows(counts):
            feature = row.pop(next(iter(row))).strip()
            if not feature or feature in seen:
                raise ValueError("Empty or duplicate feature identifier")
            if not seen:
                names.extend(metadata if select else row)
                if not names or "feature" in names or not set(names) <= metadata.keys() & row.keys():
                    raise ValueError("Sample IDs do not match the count matrix and sample sheet")
                totals.update(dict.fromkeys(names, 0))
                observed.update(totals)
            seen.add(feature)
            if len(seen) * len(names) > MAX_CELLS:
                raise ValueError("Over five million matrix cells. Select a smaller cohort.")
            values = {"feature": feature}
            for sample in names:
                value = integer(row[sample])
                totals[sample] += value
                observed[sample] += value > 0
                values[sample] = value
            yield values

    n = tables.write_rows(root / "counts.tsv", matrix())
    if not all(0 < x < 2**53 for x in totals.values()):
        raise ValueError("Empty or oversized sample library")
    return dict(features=n, samples=len(names), counts=sum(totals.values())), {
        "samples": [metadata[s] for s in names],
        "libraries": [dict(Sample=s, library_size=totals[s], detected=observed[s]) for s in names],
    }


def import_series(root, counts, series, expected=None, urls=None):
    acc, metadata = series_metadata(series)
    if expected and expected != acc:
        raise ValueError("Series accession does not match the download")
    summary, sections = export_matrix(root, counts, metadata)
    sections["sources"] = [
        dict(file=p.name, sha256=reads.fingerprint(p), url=(urls or {}).get(p.name, ""))
        for p in (Path(counts), Path(series))
    ]
    included = {r["Sample"] for r in sections["samples"]}
    sections["excluded"] = [metadata[s] for s in metadata if s not in included]
    summary.update(accession=acc, metadata_only=len(sections["excluded"]))
    return reports.save(
        root,
        "geo",
        f"{acc} · RNA sequencing",
        summary,
        sections,
        [
            "Only samples with count columns are exported. Review annotations and biological replication before selecting groups.",
            "Use this folder as input to the bulk pipeline. Counts are unnormalized. Detected means a positive count.",
        ],
    )


def geo_import(counts, series, output):
    with tools.workdir(output) as root:
        return import_series(root, counts, series)


def subset(counts, metadata, column, values, output):
    if not values or len(set(values)) != len(values) or not all(values):
        raise ValueError("Choose distinct, nonempty values")
    selected = {}
    seen = set()
    for row in tables.rows(metadata, ["Sample", column]):
        s = row["Sample"]
        if not s.strip() or s in seen:
            raise ValueError("Duplicate or empty sample ID")
        seen.add(s)
        if row[column] in values:
            selected[s] = row
    if {r[column] for r in selected.values()} != set(values):
        raise ValueError("One or more selected values were absent from the metadata")
    with tools.workdir(output) as root:
        summary, sections = export_matrix(root, counts, selected, select=True)
        summary["excluded_metadata_rows"] = len(seen) - len(selected)
        return reports.save(
            root,
            "subset",
            "Selected cohort",
            summary,
            sections,
            ["Exact metadata matches only. Check the selected sample IDs before analysis."],
            dict(column=column, values=", ".join(values)),
        )
