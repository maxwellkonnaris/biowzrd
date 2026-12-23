"""Combine public gene counts or transcript estimates by exact feature identifier."""

import csv
import math
from pathlib import Path

from . import reads, reports, tables, tools
from .public import MAX_CELLS, integer

STRANDS = ("unstranded", "stranded_first", "stranded_second")
FORMATS = {
    "salmon": ("Name", "NumReads", "TPM"),
    "kallisto": ("target_id", "est_counts", "tpm"),
    "rsem": ("gene_id", "expected_count", "TPM"),
}
SPECIAL = {"N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"}


def files(directory, metadata):
    folder = Path(directory)
    seen = set()
    samples = set()
    for row in tables.rows(metadata, ["File", "Sample"]):
        sample, name = row["Sample"], row["File"]
        if not sample.strip() or sample.strip() != sample or sample == "feature" or sample in samples:
            raise ValueError("Sample names must be distinct and nonempty. 'feature' is reserved.")
        if not name or "/" in name or "\\" in name or ":" in name or name.startswith("."):
            raise ValueError("File must be a visible filename inside the input directory")
        path = folder / name
        if (
            path.is_symlink()
            or not path.is_file()
            or path.stat().st_nlink != 1
            or path.resolve() in seen
        ):
            raise ValueError(f"Missing, linked or repeated file {name}")
        seen.add(path.resolve())
        samples.add(sample)
        yield sample, path


def star_rows(path, strand, stats):
    with tables.open_text(path) as stream:
        data = csv.DictReader(
            (line for line in stream if not line.startswith("#")), delimiter="\t", strict=True
        )
        fields = data.fieldnames or []
        if len(set(fields)) != len(fields) or not {"gene_id", "gene_name", "gene_type", strand} <= set(
            fields
        ):
            raise ValueError(f"Invalid GDC STAR header in {path.name}")
        for row in data:
            if None in row or None in row.values():
                raise ValueError(f"Malformed STAR record in {path.name}")
            gene = row["gene_id"]
            value = integer(row[strand])
            if gene in SPECIAL:
                if gene in stats:
                    raise ValueError(f"Duplicate STAR summary {gene}")
                stats[gene] = value
            else:
                yield gene, (value,), (row["gene_name"], row["gene_type"])


def estimates(path, method):
    name, count, tpm = FORMATS[method]
    for row in tables.rows(path, [name, count, tpm]):
        values = float(row[count]), float(row[tpm])
        if not all(math.isfinite(x) and 0 <= x < 2**53 for x in values):
            raise ValueError("Expected finite nonnegative estimates")
        yield row[name], values, ()


def combine(directory, metadata, output, *, strand=None, method=None):
    if strand is not None and strand not in STRANDS:
        raise ValueError("Choose a raw count column")
    annotations = {}
    columns = {}
    libraries = []
    for sample, path in files(directory, metadata):
        column = {}
        stats = {}
        source = star_rows(path, strand, stats) if strand else estimates(path, method)
        for feature, values, annotation in source:
            if not feature.strip() or feature in column or feature.strip() != feature:
                raise ValueError(f"Invalid or duplicate feature in {path.name}")
            if len(column) >= MAX_CELLS // (1 + len(columns)):
                raise ValueError("Over five million matrix cells. Use fewer samples.")
            if columns and annotations.get(feature) != annotation:
                raise ValueError(f"Feature set or annotation mismatch at {feature}")
            annotations[feature] = annotation
            column[feature] = values
        if not column or column.keys() != annotations.keys():
            raise ValueError(f"Missing features in {path.name}")
        total = sum(v[0] for v in column.values())
        if not 0 < total < 2**53:
            raise ValueError(f"Invalid library total in {path.name}")
        columns[sample] = column
        metrics = dict(
            Sample=sample,
            File=path.name,
            sha256=reads.fingerprint(path),
            total=total,
            detected=sum(v[0] > 0 for v in column.values()),
        )
        if strand:
            metrics.update({k: stats.get(k, "") for k in sorted(SPECIAL)})
        else:
            metrics["tpm_sum"] = math.fsum(v[1] for v in column.values())
        libraries.append(metrics)
    if not columns:
        raise ValueError("Supply a sample sheet with at least one file")

    def matrix(index):
        for feature in annotations:
            yield {"feature": feature, **{s: col[feature][index] for s, col in columns.items()}}

    sections = {"libraries": libraries}
    if strand:
        sections["annotations"] = (
            dict(feature=f, gene_name=a[0], gene_type=a[1]) for f, a in annotations.items()
        )
        sections["counts"] = matrix(0)
        notes = [
            "STAR summary rows are excluded from the gene counts. Confirm the library orientation and genome annotation before analysis."
        ]
    else:
        sections.update(estimated_counts=matrix(0), tpm=matrix(1))
        notes = [
            "Abundance estimates are preserved without rounding. These matrices are for descriptive use only. No differential test is run."
        ]
    with tools.workdir(output) as root:
        return reports.save(
            root,
            "expression",
            "GDC STAR counts" if strand else f"{method} · abundance estimates",
            dict(features=len(annotations), samples=len(columns)),
            sections,
            notes,
            dict(column=strand or method),
        )


def gdc(directory, metadata, output, strand=STRANDS[0]):
    return combine(directory, metadata, output, strand=strand)


def quant(directory, metadata, output, method):
    return combine(directory, metadata, output, method=method)
