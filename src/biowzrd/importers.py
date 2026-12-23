"""Import existing count data and summarize annotated feature lists."""

import csv
import math
from collections import Counter, defaultdict

from . import reports, tables, tools
from .workflow import adjust


def integer(raw):
    if not raw.isascii() or not raw.isdecimal() or len(raw) > 16 or int(raw) > 2**53 - 1:
        raise ValueError(f"Expected a nonnegative integer count, got {raw[:30]!r}")
    return int(raw)


def featurecounts(path, output):
    def records():
        with tables.open_text(path) as f:
            reader = csv.reader(f, delimiter="\t", strict=True)
            cols = next((r for r in reader if r and not r[0].startswith("#")), [])
            if cols[:6] != ["Geneid", "Chr", "Start", "End", "Strand", "Length"] or len(cols) < 7:
                raise ValueError("Expected featureCounts Geneid through Length and sample columns")
            samples = [v.strip() for v in cols[6:]]
            if len(set(samples)) != len(samples) or not all(samples) or "feature" in samples:
                raise ValueError("Blank, reserved or duplicate sample column")
            seen = set()
            for row in reader:
                if len(row) != len(cols) or not row[0].strip() or row[0].strip() in seen:
                    raise ValueError(f"Invalid or duplicate featureCounts row {reader.line_num}")
                name = row[0].strip()
                seen.add(name)
                yield {"feature": name, **dict(zip(samples, map(integer, row[6:])))}

    return dict(rows=tables.write_rows(output, records()), output=str(output))


def identifiers(path):
    ids = []
    with tables.open_text(path) as f:
        for line in f:
            name = line.split("\t", 1)[0].strip()
            if not name:
                raise ValueError(f"Blank identifier in {path}")
            ids.append(name)
    if not ids or len(set(ids)) != len(ids):
        raise ValueError(f"Empty or duplicate identifiers in {path}")
    return ids


def cells(directory, output, metadata=None, key="Barcode", sample="Sample"):
    def locate(name):
        paths = [p for p in (directory / name, directory / (name + ".gz")) if p.is_file()]
        if len(paths) != 1:
            raise ValueError(f"Supply exactly one {name} or {name}.gz")
        return paths[0]

    genes = identifiers(locate("features.tsv"))
    barcodes = identifiers(locate("barcodes.tsv"))
    if metadata and key == sample:
        raise ValueError("Barcode and sample columns must differ")
    mapping = {}
    if metadata:
        for row in tables.rows(metadata, [key, sample]):
            barcode, unit = row[key].strip(), row[sample].strip()
            if not unit or unit == "feature" or barcode in mapping:
                raise ValueError("Invalid sample name or duplicate barcode")
            mapping[barcode] = unit
        if mapping.keys() != set(barcodes):
            raise ValueError("Metadata barcodes must match matrix columns exactly")
    units = sorted(set(mapping.values()))
    if len(units) * len(genes) > 5000000:
        raise ValueError("Pseudobulk output exceeds five million cells")
    totals, detected, gene_totals, bulk = Counter(), Counter(), Counter(), defaultdict(Counter)
    with tables.open_text(locate("matrix.mtx")) as f:
        if f.readline().lower().split() != [
            "%%matrixmarket",
            "matrix",
            "coordinate",
            "integer",
            "general",
        ]:
            raise ValueError("Expected a general integer coordinate Matrix Market file")
        lines = (s.split() for s in f if s.strip() and not s.lstrip().startswith("%"))
        shape = next(lines, [])
        if len(shape) != 3 or list(map(integer, shape[:2])) != [len(genes), len(barcodes)]:
            raise ValueError("Matrix dimensions must match features and barcodes")
        expected = integer(shape[2])
        previous = -1
        seen = set()
        count = 0
        for count, fields in enumerate(lines, 1):
            if len(fields) != 3:
                raise ValueError("Expected feature, barcode and count")
            i, j, v = map(integer, fields)
            if not (1 <= i <= len(genes) and 1 <= j <= len(barcodes)) or not v:
                raise ValueError("Invalid index or zero in sparse matrix")
            if j < previous:
                raise ValueError("Expected 10x coordinates sorted by barcode column")
            if j != previous:
                seen.clear()
                previous = j
            if i in seen:
                raise ValueError("Duplicate matrix coordinate")
            seen.add(i)
            barcode, gene = barcodes[j - 1], genes[i - 1]
            totals[barcode] += v
            detected[barcode] += 1
            gene_totals[gene] += v
            if mapping:
                bulk[gene][mapping[barcode]] += v
        if count != expected:
            raise ValueError("Matrix nonzero count does not match header")
    sections = {
        "barcodes": (
            dict(barcode=b, counts=totals[b], detected=detected[b], sample=mapping.get(b, ""))
            for b in barcodes
        ),
        "features": (dict(feature=g, counts=gene_totals[g]) for g in genes),
    }
    if units:
        sections["pseudobulk"] = ({"feature": g, **{s: bulk[g][s] for s in units}} for g in genes)
    with tools.workdir(output) as root:
        return reports.save(
            root,
            "cells",
            "Single-cell quality",
            dict(
                barcodes=len(barcodes),
                features=len(genes),
                counts=sum(totals.values()),
                empty=len(barcodes) - len(totals),
                samples=len(units),
            ),
            sections,
            [
                "Column totals and detected features include all supplied feature types. Zero columns are retained. No cell calling or filtering is performed.",
                "Pseudobulk sums counts by the supplied sample ID. Use biological replicates as independent units. Different modalities should be analyzed separately.",
            ],
            dict(key=key, sample=sample),
        )


def tail(n, k, m, x):
    """P(X >= x) for a uniform sample of m from n with k marked items."""
    if x <= max(0, k + m - n):
        return 1.0
    if x > min(k, m):
        return 0.0

    def choose(a, b):
        return math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)

    logp = choose(k, x) + choose(n - k, m - x) - choose(n, m)
    high = logp
    total = 1.0
    for i in range(x, min(k, m)):
        logp += math.log((k - i) * (m - i) / ((i + 1) * (n - k - m + i + 1)))
        if logp > high:
            total = total * math.exp(high - logp) + 1
            high = logp
        else:
            total += math.exp(logp - high)
    return min(1.0, math.exp(high + math.log(total)))


def enrich(selected, background, sets, output):
    query = set(identifiers(selected))
    universe = set(identifiers(background))
    if not query < universe:
        raise ValueError("Selected IDs must be a proper subset of the tested background")
    results = []
    seen = set()
    with tables.open_text(sets) as f:
        for line in f:
            fields = [x.strip() for x in line.rstrip("\r\n").split("\t")]
            if len(fields) < 3 or not fields[0] or fields[0] in seen or not all(fields[2:]):
                raise ValueError("Expected unique GMT set names, description and feature IDs")
            seen.add(fields[0])
            members = set(fields[2:]) & universe
            if not members:
                continue
            overlap = query & members
            expected = len(members) * len(query) / len(universe)
            results.append(
                dict(
                    term=fields[0],
                    size=len(members),
                    overlap=len(overlap),
                    expected=expected,
                    fold=len(overlap) / expected,
                    p=tail(len(universe), len(members), len(query), len(overlap)),
                )
            )
    if not results:
        raise ValueError("No set members matched the tested background")
    adjust(results)
    with tools.workdir(output) as root:
        return reports.save(
            root,
            "enrichment",
            "Set enrichment",
            dict(
                selected=len(query),
                background=len(universe),
                tested=len(results),
                empty_sets=len(seen) - len(results),
            ),
            {"terms": results},
            [
                "One-sided hypergeometric overrepresentation assumes equally likely selection without replacement among background IDs. Use every eligible tested ID as background.",
                "BH adjustment includes all nonempty sets, even zero overlaps. Overlapping sets and selection biases can affect inference. Very small probabilities may underflow to zero.",
            ],
        )
