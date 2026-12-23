"""Composable analysis of existing feature counts, sample sheets and read quality."""

import random

from . import matrix, reads, reports, tables, tools


def adjust(records):
    """Benjamini–Hochberg adjusted p-values across every row of the supplied family."""
    records.sort(key=lambda r: r["p"])
    q = 1.0
    for rank in range(len(records), 0, -1):
        row = records[rank - 1]
        q = min(q, row["p"] * len(records) / rank)
        row["q_bh"] = q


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
    draws=2000,
    gamma=0.5,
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
    if any((case, control, pair)) and not (case and control and group):
        raise ValueError("ALDEx3 needs --group, --case and --control")
    if pair and pair in (group, key):
        raise ValueError("Pair column must differ from group and sample ID")
    with tools.workdir(output) as root:
        if demo:
            counts, metadata, directory = example(root)
            group, distances = "Group", True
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
            draws=draws,
            gamma=gamma,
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
                    case=case, control=control, pairs=pairs, draws=draws, gamma=gamma, seed=seed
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
                summary["aldex3_features"] = len(sections["contrast"])
                settings["engine"] = "ALDEx3"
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
