"""Composable analysis of existing feature counts, sample sheets and read quality."""

import math
import random
from itertools import combinations, product
from statistics import stdev

from . import matrix, reads, reports, tables, tools


def adjust(records):
    """Benjamini–Hochberg adjusted p-values across every row of the supplied family."""
    records.sort(key=lambda r: r["p"])
    q = 1.0
    for rank in range(len(records), 0, -1):
        row = records[rank - 1]
        q = min(q, row["p"] * len(records) / rank)
        row["q_bh"] = q


def compare(features, samples, logs, lookup, case, control, pairs, permutations, seed):
    if not logs or len(features) < 2:
        raise ValueError("Comparison needs a positive --pseudocount and two or more retained features")
    if case == control or set(lookup.values()) != {case, control}:
        raise ValueError("The two observed groups must match --case and --control exactly")
    left, right = ([i for i, s in enumerate(samples) if lookup[s] == g] for g in (case, control))
    if min(len(left), len(right)) < 2:
        raise ValueError("Need at least two independent samples per group or two complete pairs")
    if not 1 <= permutations <= 100000:
        raise ValueError("Choose 1 to 100000 permutations")
    rng = random.Random(seed)
    if pairs is not None:

        def by_pair(indices):
            mapping = {pairs[samples[i]]: i for i in indices}
            if not all(mapping) or len(mapping) != len(indices):
                raise ValueError("Each pair needs one distinct, nonempty ID per group")
            return mapping

        a, b = by_pair(left), by_pair(right)
        if a.keys() != b.keys():
            raise ValueError("Incomplete pairs across groups")
        left, right = list(a.values()), [b[k] for k in a]
        possible = 2 ** min(len(left), 18)
        exact = possible <= permutations
        bits = (
            product((0, 1), repeat=len(left))
            if exact
            else (rng.choices((0, 1), k=len(left)) for _ in range(permutations))
        )
        assignments = ([x if flag else y for x, y, flag in zip(left, right, flip)] for flip in bits)
    else:
        n, k = len(samples), min(len(left), len(right))
        possible = math.comb(n, k) if k < 18 else permutations + 1
        exact = possible <= permutations
        assignments = (
            combinations(range(n), len(left))
            if exact
            else (rng.sample(range(n), len(left)) for _ in range(permutations))
        )
    draws = possible if exact else permutations
    if draws * len(left) * len(features) > 150_000_000:
        raise ValueError(
            "Comparison exceeds 150 million operations. Reduce permutations or filter features."
        )
    totals = [math.fsum(col) for col in zip(*logs)]

    def effects(indices):
        for j, total in enumerate(totals):
            subtotal = math.fsum(logs[i][j] for i in indices)
            yield subtotal / len(left) - (total - subtotal) / len(right)

    observed = list(effects(left))

    def exceed(x, target):
        return abs(x) >= abs(target) or math.isclose(abs(x), abs(target), rel_tol=1e-10, abs_tol=1e-13)

    norm = math.hypot(*observed)
    hits = [0] * len(features)
    global_hits = 0
    for indices in assignments:
        delta = list(effects(indices))
        global_hits += exceed(math.hypot(*delta), norm)
        for j, v in enumerate(delta):
            hits[j] += exceed(v, observed[j])

    def probability(count):
        return count / draws if exact else (count + 1) / (draws + 1)

    results = []
    for j, feature in enumerate(features):
        x, y = ([logs[i][j] for i in indices] for indices in (left, right))
        se = (
            stdev(v - w for v, w in zip(x, y)) / math.sqrt(len(x))
            if pairs is not None
            else math.hypot(stdev(x) / math.sqrt(len(x)), stdev(y) / math.sqrt(len(y)))
        )
        results.append(
            dict(feature=feature, delta_clr=observed[j], standard_error=se, p=probability(hits[j]))
        )
    adjust(results)
    details = dict(
        case=case,
        control=control,
        n_case=len(left),
        n_control=len(right),
        design="paired" if pairs is not None else "independent",
        method="exact" if exact else "Monte Carlo",
        assignments=draws,
        centroid_distance=norm,
        p=probability(global_hits),
    )
    notes = [
        f"Delta CLR is the {case} mean minus the {control} mean in natural log units. Standard errors use independent group variances or within-pair differences. Neither absolute abundance nor causality is identified.",
        "Two-sided feature tests use absolute mean differences. The global statistic is the Euclidean distance between CLR centroids. Permutations require exchangeable labels across independent units or within pairs. No covariate adjustment.",
        "Exact tests enumerate all allowed assignments. Random tests add one to both exceedances and draws. BH adjustment covers retained features only. Dependence, low replication, confounding and pseudocount choice can affect inference.",
    ]
    return results, details, notes


def example(root):
    ids = [f"S{i + 1:02}" for i in range(8)]
    rng = random.Random(2026)
    for name in ids:
        for mate in (1, 2):
            bases = "".join(rng.choices("ACGT", k=100))
            with tables.output(root / f"{name}_R{mate}.fq") as f:
                f.write(f"@{name}/{mate}\n{bases}\n+\n{'I' * len(bases)}\n")
    meta, counts = root / "example-samples.tsv", root / "example-counts.tsv"
    tables.write_rows(
        meta,
        [dict(Sample=name, Group="A" if i < 4 else "B", Pair=i % 4 + 1) for i, name in enumerate(ids)],
    )
    values = [
        [12, 14, 11, 16, 62, 59, 71, 65],
        [50, 51, 49, 55, 15, 18, 11, 17],
        [5, 0, 9, 4, 6, 5, 7, 9],
        [22, 20, 19, 21, 17, 20, 24, 19],
    ]
    tables.write_rows(
        counts, [{"feature": f"F{i + 1}", **dict(zip(ids, v))} for i, v in enumerate(values)]
    )
    return counts, meta, root


def analyze(
    output,
    counts=None,
    metadata=None,
    directory=None,
    key="Sample",
    group=None,
    case=None,
    control=None,
    pair=None,
    pseudocount=None,
    min_samples=1,
    permutations=999,
    seed=42,
    distances=False,
    pca=False,
    hash_inputs=False,
    demo=False,
):
    if demo and (any((counts, metadata, directory, group, case, control, pair)) or key != "Sample"):
        raise ValueError("Use the example alone, without your own data or design")
    if not demo and not (counts or directory or metadata):
        raise ValueError("Choose a count matrix, reads directory or metadata, or use --demo")
    if not (demo or counts) and (
        group
        or case
        or control
        or pair
        or pseudocount is not None
        or pca
        or distances
        or min_samples != 1
    ):
        raise ValueError("Count analysis options require --counts")
    if group and not metadata:
        raise ValueError("Supply --metadata with --group")
    if any((case, control, pair)) and not (case and control and group and pseudocount is not None):
        raise ValueError("Comparison needs --group, --case, --control and --pseudocount")
    if pair and pair in (group, key):
        raise ValueError("Pair column must differ from group and sample ID")
    with tools.workdir(output) as root:
        if demo:
            counts, metadata, directory = example(root)
            group, case, control, distances = "Group", "B", "A", True
            pseudocount = 0.5 if pseudocount is None else pseudocount
        summary, sections, notes = {}, {}, []
        inputs = [
            (role, path, reads.fingerprint(path))
            for role, path in (("counts", counts), ("metadata", metadata))
            if path
        ]
        settings = dict(
            demo=demo,
            key=key,
            group=group,
            case=case,
            control=control,
            pair=pair,
            pseudocount=pseudocount,
            min_samples=min_samples,
            distances=distances,
            pca=pca,
            permutations=permutations,
            seed=seed,
            hash_inputs=hash_inputs,
        )

        def merge(parts):
            _, _, stats, records, explanation, _ = parts
            summary.update(stats)
            sections.update(records)
            notes.extend(explanation)

        if counts:
            comparison = None
            if case:
                pairs = (
                    {r[key].strip(): r[pair].strip() for r in tables.rows(metadata, [key, pair])}
                    if pair
                    else None
                )
                comparison = dict(
                    case=case, control=control, pairs=pairs, permutations=permutations, seed=seed
                )
            merge(
                matrix.count_parts(
                    counts,
                    min_samples,
                    distances,
                    pseudocount,
                    metadata if group else None,
                    group,
                    key,
                    pca,
                    comparison,
                )
            )
            if case:
                summary["global_p"] = sections["global_test"][0]["p"]
        if metadata:
            merge(reports.audit_parts(metadata, key))
            if summary["duplicate_keys"] or summary["blank_keys"]:
                raise ValueError(
                    "Expected one nonempty unique sample ID per row. Use audit for details."
                )
        if directory:
            merge(reports.study_parts(directory, metadata, key, hash_inputs))
        if counts and (metadata or directory):
            ids = (
                {r[key].strip() for r in tables.rows(metadata, [key])}
                if metadata
                else {r["Run"] for r in sections["runs"]}
            )
            if ids != {r["sample"] for r in sections["samples"]}:
                raise ValueError("Sample IDs must match the count columns exactly")
        if counts and directory:
            notes.insert(
                0,
                "Read quality and supplied counts are separate inputs matched by ID. No feature counts were inferred from FASTQ.",
            )
        if demo:
            notes.insert(
                0, "Synthetic example for testing the software. All measurements are illustrative."
            )
        if inputs:
            sections["inputs"] = []
            for role, path, digest in inputs:
                if reads.fingerprint(path) != digest:
                    raise ValueError(f"Input changed during analysis: {path}")
                sections["inputs"].append(dict(role=role, file=path.name, sha256=digest))
        return reports.save(
            root,
            "analysis",
            "Example cohort" if demo else "Study analysis",
            summary,
            sections,
            notes,
            settings,
        )
