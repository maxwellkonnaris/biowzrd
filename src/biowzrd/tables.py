"""Streaming delimited tables with explicit, non-overwriting output."""

import bz2
import csv
import gzip
import os
import re
import tempfile
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def output(path, *, binary=False):
    target = Path(path)
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"{target} exists. Choose a new output path.")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as directory:
        temp = Path(directory) / "result"
        with temp.open("wb") if binary else open_text(temp, "wt", target) as fh:
            yield fh
        # Atomic publication without replacing a competing writer's output.
        os.link(temp, target)


def open_text(path, mode="rt", format_path=None):
    suffix = Path(format_path or path).suffix.lower()
    opener = {".gz": gzip.open, ".bz2": bz2.open}.get(suffix, open)
    return opener(path, mode, encoding="utf-8-sig" if "r" in mode else "utf-8", newline="")


def delimiter(path):
    if Path(path).suffix.lower() in (".gz", ".bz2"):
        path = Path(path).with_suffix("")
    return "\t" if Path(path).suffix.lower() in {".tsv", ".tab", ".txt"} else ","


def rows(path, required=()):
    with open_text(path) as f:
        header = f.readline()
        if header.startswith("version https://git-lfs.github.com/spec/"):
            raise ValueError(f"{path} is a Git LFS pointer. Download the data before reading it.")
        f.seek(0)
        reader = csv.DictReader(f, delimiter="\t" if "\t" in header else ",", strict=True)
        cols = [name.strip() for name in reader.fieldnames or []]
        if not cols or not all(cols) or len(set(cols)) != len(cols):
            raise ValueError(f"{path}: empty or duplicate column names")
        reader.fieldnames = cols
        missing = set(required) - set(cols)
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: wrong number of fields")
            yield row


def write_rows(path, records):
    count = 0
    with output(path) as fh:
        for row in records:
            if not count:
                writer = csv.DictWriter(
                    fh, fieldnames=list(row), delimiter=delimiter(path), lineterminator="\n"
                )
                writer.writeheader()
            if len(row) != len(writer.fieldnames):
                raise ValueError(f"Output fields changed at record {count + 1}")
            writer.writerow(row)
            count += 1
        if not count:
            raise ValueError("No records found. Check the input and filters.")
    return count


def join_metadata(read, sample, target, read_key="Accession", sample_key="Run", allow_missing=False):
    """Many-to-one left join preserving identifiers, order and unmatched rows if requested."""
    index = {}
    for row in rows(sample, [sample_key]):
        key = row.pop(sample_key).strip()
        if not key or key in index:
            raise ValueError(f"{sample}: empty or duplicate {sample_key} {key!r}")
        index[key] = row
    if not index:
        raise ValueError("No sample rows")
    empty = dict.fromkeys(next(iter(index.values())), "")

    def joined():
        for row in rows(read, [read_key]):
            key = row[read_key].strip()
            if not key or (key not in index and not allow_missing):
                raise ValueError(f"No matching sample for {key!r}")
            overlap = set(row).intersection(empty)
            if overlap:
                raise ValueError(f"Ambiguous columns: {sorted(overlap)}")
            yield {**row, **index.get(key, empty)}

    return write_rows(target, joined())


def make_manifest(run, study, target):
    """Join run records to explicitly assigned project types."""
    types = {}
    for item in rows(study, ["accession", "sequencingtype"]):
        label = item["sequencingtype"].casefold().strip()
        amplicon = "16s" in label
        shotgun = "shotgun" in label or label in ("meta", "metagenomic", "wgs")
        if amplicon == shotgun:
            raise ValueError(f"Specify either 16S or shotgun for {item['accession']!r}")
        value = "16S" if amplicon else "meta"
        for code in re.split(r"[,;\s]+", item["accession"].strip()):
            if not code or types.setdefault(code, value) != value:
                raise ValueError(f"Missing project or conflicting study types for {code!r}")

    def records():
        seen = set()
        for row in rows(run):
            project = (
                row.get("Project Accession") or row.get("study_accession") or row.get("BioProject") or ""
            ).strip()
            accession = (
                row.get("Run Accession") or row.get("run_accession") or row.get("Run") or ""
            ).strip()
            if not accession or accession in seen or project not in types:
                raise ValueError(
                    f"Missing project type or duplicate/empty run: {project!r}, {accession!r}"
                )
            seen.add(accession)
            yield dict(Bioproject=project, RunAccession=accession, SequencingType=types[project])

    return write_rows(target, records())


def validate_manifest(path):
    seen = set()
    for row in rows(path, ["Bioproject", "RunAccession", "SequencingType"]):
        key = row["RunAccession"].strip()
        if not key or key in seen or not row["Bioproject"].strip():
            raise ValueError(f"Missing project or duplicate/empty run {key!r}")
        if row["SequencingType"] not in ("16S", "meta"):
            raise ValueError("Expected 16S or meta in SequencingType")
        seen.add(key)
