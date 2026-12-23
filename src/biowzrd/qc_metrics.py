"""Read-only measurements. No read identifiers or sequences are exported."""

import csv
import math
import re
from array import array
from collections import Counter
from itertools import combinations, takewhile, zip_longest
from pathlib import Path

from . import reads, tables
from .public import MAX_CELLS, integer


def basename(name):
    match = reads.PATTERN.fullmatch(Path(name.replace("\\", "/")).name)
    return match[1] if match else name


Q20_LOW = bytes(range(33, 53))


def read_group(paths, *, histograms=None):
    totals = Counter()
    lengths = Counter()
    scores = Counter()
    profiles = []
    mates = [Counter() for _ in paths]
    bins = [Counter() for _ in paths]
    ends = []
    for _ in paths:
        ends.append([[0] * 7 for _ in range(300)])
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
            scores.update(quality)
            a, c, g, t = seq.count(b"A"), seq.count(b"C"), seq.count(b"G"), seq.count(b"T")
            gc, called = g + c, a + c + g + t
            q30 = len(quality.translate(None, reads.LOW_QUALITY))
            edge = min(10, len(seq))
            mates[i].update(
                bases=len(seq),
                called=called,
                gc=gc,
                q30=q30,
                edge=edge,
                start=len(quality[:edge].translate(None, reads.LOW_QUALITY)),
                end=len(quality[-edge:].translate(None, reads.LOW_QUALITY)),
            )
            if called:
                bins[i]["Read GC (%)", round(100 * gc / called)] += 1
            bins[i]["Mean Phred", round(sum(quality) / len(seq) - 33)] += 1
            bins[i]["Read length (bp)", len(seq)] += 1
            totals.update(
                reads=1,
                bases=len(seq),
                gc=gc,
                called=called,
                q30=q30,
                q20=len(quality.translate(None, Q20_LOW)),
            )
            # The cycle plot is a bounded prefix. Whole-file rates above use every base.
            if n <= 10000:
                for pos, q in enumerate(quality[:300]):
                    entry = ends[i][pos]
                    entry[0] += 1
                    entry[1] += q - 33
                    entry[2] += q >= 63
                    base = b"ACGT".find(seq[pos])
                    if base >= 0:
                        entry[3 + base] += 1
    for end, columns in zip(paths, ends):
        for pos, (size, total_phred, at_q30, *calls) in enumerate(columns, 1):
            if size:
                profiles.append(
                    dict(
                        mate=end or "SE",
                        cycle=pos,
                        bases=size,
                        mean_phred=round(total_phred / size, 3),
                        q30=round(at_q30 / size, 5),
                        **{k: round(v / size, 5) for k, v in zip("ACGT", calls)},
                        ambiguous=round(1 - sum(calls) / size, 5),
                    )
                )
    total = totals["bases"]
    covered = 0
    for length in sorted(lengths, reverse=True):
        covered += length * lengths[length]
        if 2 * covered >= total:
            break
    errors = math.fsum(n * 10 ** (-(q - 33) / 10) for q, n in scores.items())
    data = dict(
        read_n50=length,
        expected_errors_per_read=errors / totals["reads"],
        expected_errors_per_mb=errors * 1_000_000 / total,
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
    for end, mate, histogram in zip(paths, mates, bins):
        prefix = f"r{end}_" if end else "se_"
        data[prefix + "q30"] = mate["q30"] / mate["bases"]
        data[prefix + "q30_first10"] = mate["start"] / mate["edge"]
        data[prefix + "q30_last10"] = mate["end"] / mate["edge"]
        data[prefix + "mean_length"] = mate["bases"] / n
        if mate["called"]:
            data[prefix + "gc"] = mate["gc"] / mate["called"]
        if histograms is not None:
            histograms.extend(
                dict(mate=end or "SE", measure=k, bin=x, reads=count)
                for (k, x), count in sorted(histogram.items())
            )
    if len(paths) == 2:
        data["r2_minus_r1_q30"] = data["r2_q30"] - data["r1_q30"]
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
        "Number of splices: Total": "splice_events",
        "Number of splices: Annotated (sjdb)": "annotated_splice_events",
        "Number of splices: Non-canonical": "noncanonical_splice_events",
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
                if key == "star_reads" or key.endswith("_events"):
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


def fraction(value):
    x = float(value)
    if not 0 <= x <= 1:
        raise ValueError("Expected a finite fraction between 0 and 1")
    return x


def mixture(path, kind):
    verify = kind == "VerifyBamID"
    fields = ("#SEQ_ID", "FREEMIX", "#SNPS") if verify else ("sample", "contamination", "error")
    rows = []
    seen = set()
    for row in tables.rows(path, fields):
        sample = row[fields[0]].strip()
        if not sample or sample in seen:
            raise ValueError("Missing or repeated sample in contamination report")
        seen.add(sample)
        if verify:
            metrics = dict(freemix=fraction(row["FREEMIX"]), verify_sites=integer(row["#SNPS"]))
            if not metrics["verify_sites"]:
                raise ValueError("VerifyBamID has no sites to support its estimate")
        else:
            estimate, error = fraction(row["contamination"]), float(row["error"])
            if not math.isfinite(error) or error < 0:
                raise ValueError("Invalid GATK contamination error")
            # GATK returns (0, 1) when the estimate is undefined.
            if estimate == 0 and error == 1:
                raise ValueError("Uninformative GATK estimate (0, 1). Check site coverage.")
            metrics = dict(gatk_contamination=estimate, gatk_error=error)
        rows.append((sample, metrics))
    if not rows:
        raise ValueError("Empty contamination report")
    return rows


def picard_rows(path, required):
    with tables.open_text(path) as stream:
        lines = takewhile(lambda line: not line.startswith("## HISTOGRAM"), stream)
        lines = (line for line in lines if line.strip() and not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", strict=True)
        header = reader.fieldnames or []
        if not required <= set(header) or len(set(header)) != len(header):
            raise ValueError("Missing or duplicate Picard fields")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError("Invalid Picard row")
            yield row


def fingerprints(path):
    required = {"LEFT_GROUP_VALUE", "RIGHT_GROUP_VALUE", "RESULT", "DATA_TYPE", "LOD_SCORE"}
    rows = []
    for row in picard_rows(path, required):
        result = row["RESULT"]
        lod = float(row["LOD_SCORE"])
        if result not in {
            "EXPECTED_MATCH",
            "EXPECTED_MISMATCH",
            "UNEXPECTED_MATCH",
            "UNEXPECTED_MISMATCH",
            "INCONCLUSIVE",
        } or not math.isfinite(lod):
            raise ValueError("Invalid fingerprint result or score")
        if any(not row[k].strip() for k in required) or len(rows) == 100000:
            raise ValueError("Empty fingerprint field or more than 100,000 pairs")
        rows.append(
            dict(
                left=row["LEFT_GROUP_VALUE"],
                right=row["RIGHT_GROUP_VALUE"],
                result=result,
                level=row["DATA_TYPE"],
                lod=lod,
            )
        )
    if not rows:
        raise ValueError("Empty fingerprint report")
    return rows


def wgs(path):
    fields = {"GENOME_TERRITORY", "MEAN_COVERAGE", "PCT_1X", "PCT_20X"}
    rows = picard_rows(path, fields)
    row = next(rows, None)
    if not row or next(rows, None):
        raise ValueError("Provide one Picard WGS row per file")
    depth = float(row["MEAN_COVERAGE"])
    if not math.isfinite(depth) or depth < 0 or not integer(row["GENOME_TERRITORY"]):
        raise ValueError("Invalid coverage or empty Picard territory")
    result = dict(mean_coverage=depth)
    previous = 1
    for level in (1, 10, 20, 30):
        key = f"PCT_{level}X"
        if key in row:
            rate = fraction(row[key])
            if rate > previous:
                raise ValueError("Coverage breadth increases at higher depth")
            result[f"breadth_{level}x"] = previous = rate
    return result


def blank_prevalence(path, batches):
    for row in tables.rows(path):
        feature = row.pop(next(iter(row))).strip()
        for batch, (blanks, samples) in batches.items():
            hits = sum(integer(row[s]) > 0 for s in blanks)
            if hits:
                positives = sum(integer(row[s]) > 0 for s in samples)
                yield dict(
                    batch=batch,
                    feature=feature,
                    negative_hits=hits,
                    negatives=len(blanks),
                    sample_hits=positives,
                    specimens=len(samples),
                    negative_prevalence=hits / len(blanks),
                    sample_prevalence=positives / len(samples),
                )
