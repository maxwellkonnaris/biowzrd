"""Read-only measurements. No read identifiers or sequences are exported."""

import math
import re
from array import array
from collections import Counter
from itertools import combinations, zip_longest
from pathlib import Path

from . import reads, tables
from .public import MAX_CELLS, integer


def basename(name):
    match = reads.PATTERN.fullmatch(Path(name.replace("\\", "/")).name)
    return match[1] if match else name


Q20_LOW = bytes(range(33, 53))


def read_group(paths):
    totals = Counter()
    lengths = Counter()
    profiles = []
    ends = []
    for _ in paths:
        ends.append([[0, 0, 0] for _ in range(300)])
    for n, records in enumerate(zip_longest(*(reads.records(path) for path in paths.values())), 1):
        if None in records:
            raise ValueError(f"Different mate counts at record {n}")
        if len(records) == 2:
            left, right = (r[0] for r in records)
            if (
                left.endswith(b"/2")
                or right.endswith(b"/1")
                or left.removesuffix(b"/1") != right.removesuffix(b"/2")
            ):
                raise ValueError(f"Mate IDs disagree at record {n}")
        for i, (_, seq, quality) in enumerate(records):
            seq = seq.upper()
            lengths[len(seq)] += 1
            gc = seq.count(b"G") + seq.count(b"C")
            called = gc + seq.count(b"A") + seq.count(b"T")
            totals.update(
                reads=1,
                bases=len(seq),
                gc=gc,
                called=called,
                q30=len(quality.translate(None, reads.LOW_QUALITY)),
                q20=len(quality.translate(None, Q20_LOW)),
            )
            # The cycle plot is a bounded prefix. Whole-file rates above use every base.
            if n <= 10000:
                for pos, q in enumerate(quality[:300]):
                    entry = ends[i][pos]
                    entry[0] += 1
                    entry[1] += q - 33
                    entry[2] += q >= 63
    for end, columns in zip(paths, ends):
        for pos, (size, total_phred, at_q30) in enumerate(columns, 1):
            if size:
                profiles.append(
                    dict(
                        mate=end or "SE",
                        cycle=pos,
                        bases=size,
                        mean_phred=round(total_phred / size, 3),
                        q30=round(at_q30 / size, 5),
                    )
                )
    total = totals["bases"]
    data = dict(
        reads=totals["reads"],
        bases=total,
        min_length=min(lengths),
        max_length=max(lengths),
        mean_length=total / totals["reads"],
        q30=totals["q30"] / total,
        q20=totals["q20"] / total,
        ambiguous=1 - totals["called"] / total,
    )
    if totals["called"]:
        data["gc"] = totals["gc"] / totals["called"]
    return data, profiles


def count_metrics(path, similarity=False):
    vectors = {}
    features = set()
    columns = {}
    for row in tables.rows(path):
        feature = row.pop(next(iter(row))).strip()
        if not feature or feature in features or not row:
            raise ValueError("Duplicate feature or missing sample columns")
        features.add(feature)
        if len(features) * len(row) > MAX_CELLS:
            raise ValueError("More than five million count cells")
        for name, value in row.items():
            x = integer(value)
            if name not in columns:
                columns[name] = [0, 0, 0, 0.0]
            if similarity:
                if len(row) > 100 or len(features) * len(row) * (len(row) - 1) // 2 > 30_000_000:
                    raise ValueError(
                        "Similarity exceeds 100 samples or 30 million feature comparisons. Disable similarity or use a smaller cohort."
                    )
                if name not in vectors:
                    vectors[name] = array("d")
                vectors[name].append(math.sqrt(x))
            c = columns[name]
            c[0] += x
            c[1] += x > 0
            c[2] = max(x, c[2])
            if x:
                c[3] += x * math.log(x)
    if not columns:
        raise ValueError("Empty count matrix")
    result = {}
    for name, (total, detected, peak, entropy_term) in columns.items():
        if total >= 2**53:
            raise ValueError("Library total exceeds supported precision")
        row = dict(library_size=total, detected=detected, zero_fraction=1 - detected / len(features))
        if total:
            row.update(
                top_share=peak / total,
                effective_features=math.exp(math.log(total) - entropy_term / total),
            )
        result[name] = row
    pairs = []
    if similarity:
        for name, v in vectors.items():
            norm = math.sqrt(columns[name][0])
            if norm:
                for i in range(len(v)):
                    v[i] /= norm
        for a, b in combinations(vectors, 2):
            if columns[a][0] and columns[b][0]:
                distance = math.sqrt(
                    0.5 * math.fsum((x - y) ** 2 for x, y in zip(vectors[a], vectors[b]))
                )
                pairs.append(dict(sample=a, other=b, hellinger=distance))
    return result, pairs


def star(path):
    keys = {
        "Number of input reads": "star_reads",
        "Uniquely mapped reads %": "unique_mapping",
        "% of reads mapped to multiple loci": "multi_mapping",
        "% of reads unmapped: too short": "too_short",
    }
    output = {}
    with tables.open_text(path) as stream:
        for line in stream:
            label, sep, raw = line.strip().partition("|")
            key = keys.get(label.strip())
            if sep and key:
                if key in output:
                    raise ValueError(f"Repeated STAR metric {key}")
                if key == "star_reads":
                    output[key] = integer(raw.strip())
                elif raw.strip().endswith("%") and 0 <= float(raw.strip()[:-1]) <= 100:
                    output[key] = float(raw.strip()[:-1]) / 100
                else:
                    raise ValueError(f"Invalid STAR percentage for {key}")
    if not {"star_reads", "unique_mapping"} <= output.keys():
        raise ValueError("Missing STAR input count or mapping rate")
    return output


def assignment(path):
    totals = Counter()
    assigned = {}
    seen = set()
    for row in tables.rows(path, ["Status"]):
        label = row.pop("Status")
        if not label or label in seen or not row:
            raise ValueError("Missing or duplicate featureCounts summary status")
        seen.add(label)
        for column, value in row.items():
            x = integer(value)
            totals[column] += x
            if label == "Assigned":
                assigned[column] = x
    if not assigned or not all(totals.values()):
        raise ValueError("Missing Assigned row or zero featureCounts total")
    return [
        (
            re.sub(r"\.(bam|sam|cram)$", "", name.replace("\\", "/").split("/")[-1], flags=re.I),
            {"assignment": assigned[name] / n, "assigned": assigned[name]},
        )
        for name, n in totals.items()
    ]


def multiqc(path):
    rows = []
    for record in tables.rows(path, ["Sample"]):
        name = record.pop("Sample")
        data = {}
        for k, v in record.items():
            if v in ("", "NA", "N/A", "-"):
                continue
            try:
                value = float(v)
            except ValueError:
                continue
            if not math.isfinite(value):
                raise ValueError("Non-finite value in MultiQC general statistics")
            data["multiqc." + k] = value
        if not name.strip() or not data:
            raise ValueError("Expected named MultiQC rows with numeric metrics")
        rows.append((name, data))
    if not rows:
        raise ValueError("Empty MultiQC general statistics")
    return rows
