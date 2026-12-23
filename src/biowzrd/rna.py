"""RNA quality summaries from annotated alignments. FASTQ mate numbers do not imply strand."""

import csv
import math
import re
from collections import Counter

from . import tables
from .public import integer

SUFFIXES = {
    "SJ.out.tab": "STAR junctions",
    "ReadsPerGene.out.tab": "STAR gene strands",
    "infer_experiment.txt": "RSeQC",
    "infer_experiment.out": "RSeQC",
    "infer_experiment.log": "RSeQC",
}


def junctions(path):
    counts = Counter()
    donors, acceptors = {}, {}
    seen = set()
    with tables.open_text(path) as f:
        for n, line in enumerate(f, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9 or not fields[0]:
                raise ValueError(f"Expected 9 STAR junction columns at line {n}")
            start, end, strand, motif, known, unique, multi, overhang = map(integer, fields[1:])
            if not 1 <= start <= end or strand > 2 or motif > 6 or known > 1 or not unique + multi:
                raise ValueError(f"Invalid STAR junction at line {n}")
            site = (fields[0], start, end, strand)
            if site in seen:
                raise ValueError(f"Repeated STAR junction at line {n}")
            seen.add(site)
            if strand and unique:
                donor, acceptor = (start, end) if strand == 1 else (end, start)
                for mapping, anchor, partner in (
                    (donors, donor, acceptor),
                    (acceptors, acceptor, donor),
                ):
                    key = (fields[0], strand, anchor)
                    if mapping.setdefault(key, partner) != partner:
                        mapping[key] = None
            counts.update(
                junctions=1,
                annotated_junctions=known,
                unannotated_junctions=1 - known,
                noncanonical_junctions=motif == 0,
                unique_junction_support=unique,
                multi_junction_support=multi,
                junctions_with_unique_support=unique > 0,
                gt_ag_junctions=motif in (1, 2),
                gc_ag_junctions=motif in (3, 4),
                at_ac_junctions=motif in (5, 6),
                intron_bases=end - start + 1,
            )
            counts[("unknown_strand_junctions", "plus_junctions", "minus_junctions")[strand]] += 1
            counts["overhang"] += overhang
    if not counts:
        raise ValueError("Empty junction report. Check the alignment and STAR filters")
    result = dict(counts)
    result["donors_with_multiple_acceptors"] = sum(v is None for v in donors.values())
    result["acceptors_with_multiple_donors"] = sum(v is None for v in acceptors.values())
    result["mean_intron_bp"] = result.pop("intron_bases") / counts["junctions"]
    for k in ("unknown_strand_junctions", "plus_junctions", "minus_junctions"):
        result.setdefault(k, 0)
    result["mean_max_overhang"] = result.pop("overhang") / counts["junctions"]
    result["annotated_fraction"] = counts["annotated_junctions"] / counts["junctions"]
    result["noncanonical_fraction"] = counts["noncanonical_junctions"] / counts["junctions"]
    return result


def orientation(path):
    patterns = {
        "++,--": "same",
        "+-,-+": "opposite",
        "1++,1--,2+-,2-+": "same",
        "1+-,1-+,2++,2--": "opposite",
    }
    values = {}
    paired = set()
    with tables.open_text(path) as stream:
        for line in stream:
            line = line.strip()
            if not line.startswith("Fraction of reads"):
                continue
            label, _, value = line.rpartition(":")
            match = re.fullmatch(r'Fraction of reads explained by "([^"]+)"', label)
            if match and match[1] in patterns:
                paired.add(match[1].startswith("1"))
                key = patterns[match[1]]
            elif label == "Fraction of reads failed to determine":
                key = "undetermined"
            else:
                raise ValueError("Unknown RSeQC strand pattern")
            x = float(value)
            if key in values or not 0 <= x <= 1:
                raise ValueError("Invalid or repeated RSeQC strand fraction")
            values[key] = x
    if (
        len(paired) != 1
        or len(values) != 3
        or not math.isclose(sum(values.values()), 1, abs_tol=0.0002)
    ):
        raise ValueError("Expected one complete set of RSeQC fractions summing to one")
    result = {"strand_" + k: v for k, v in values.items()}
    assigned = values["same"] + values["opposite"]
    if assigned:
        result["same_among_determined"] = values["same"] / assigned
    return result


def gene_strands(path, gdc=False):
    first = second = genes = 0
    with tables.open_text(path) as f:
        rows = csv.reader((line for line in f if not line.startswith("#")), delimiter="\t", strict=True)
        if gdc:
            header = next(rows, [])
            if not {"stranded_first", "stranded_second"} <= set(header):
                return {}
            i, j = header.index("stranded_first"), header.index("stranded_second")
        else:
            i, j = 2, 3
        for row in rows:
            if len(row) <= max(i, j) or not row[0] or (not gdc and len(row) != 4):
                raise ValueError("Malformed STAR gene counts")
            if row[0] in ("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"):
                continue
            first += integer(row[i])
            second += integer(row[j])
            genes += 1
    if not genes:
        raise ValueError("No genes in STAR counts")
    data = dict(star_first_counts=first, star_second_counts=second)
    if first + second:
        data["star_first_share"] = first / (first + second)
    return data


def summary(samples):
    if not samples:
        return []
    tags = (
        "donors_",
        "acceptors_",
        "mean_intron_bp",
        "junction",
        "strand_",
        "splice_events",
        "annotated_fraction",
        "noncanonical_fraction",
        "mean_max_overhang",
        "same_among",
        "star_first",
        "star_second",
    )
    fields = [
        k
        for k in samples[0]
        if k.startswith(tags) or k.endswith(("junctions", "splice_events", "junction_support"))
    ]
    return [
        dict(sample=row["sample"], **{k: row[k] for k in fields})
        for row in samples
        if any(row[k] != "" for k in fields)
    ]
