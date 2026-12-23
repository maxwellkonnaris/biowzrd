"""Descriptive analysis of feature-by-sample nonnegative count tables."""

import math
import re
from collections import defaultdict
from itertools import combinations

from .reports import save
from .tables import rows
from .tools import workdir


def analyze(
    path,
    output,
    minimum=1,
    distances=False,
    pseudocount=None,
    metadata=None,
    group=None,
    key="Sample",
    pca=False,
):
    parts = count_parts(path, minimum, distances, pseudocount, metadata, group, key, pca)
    with workdir(output) as root:
        return save(root, *parts)


def count_parts(path, minimum, distances, pseudocount, metadata, group, key, pca, comparison=None):
    if minimum < 1 or (pseudocount is not None and (not math.isfinite(pseudocount) or pseudocount <= 0)):
        raise ValueError("Minimum prevalence and any CLR pseudocount must be positive and finite")
    if bool(group) != bool(metadata) or (group and group == key):
        raise ValueError("Supply --metadata and a distinct --group column together")
    samples = []
    features = []
    data = []
    seen = set()
    for line, row in enumerate(rows(path), 2):
        first = next(iter(row))
        label = row.pop(first).strip()
        if not samples:
            samples = list(row)
            if not samples or "feature" in samples:
                raise ValueError(
                    "Supply a feature ID column followed by sample columns. 'feature' is reserved."
                )
            if distances and len(samples) > 500:
                raise ValueError("Pairwise distances are limited to 500 samples")
        if not label or label in seen:
            raise ValueError(f"Duplicate or empty feature at row {line}")
        seen.add(label)
        values = []
        for name, raw in row.items():
            if not re.fullmatch(r"[0-9]{1,16}", raw.strip()) or int(raw) > 2**53 - 1:
                raise ValueError(
                    f"Expected a nonnegative integer count at feature {label}, sample {name}"
                )
            values.append(int(raw))
        if sum(v > 0 for v in values) >= minimum:
            data.append(values)
            features.append(label)
        if len(data) * len(samples) > 5000000:
            raise ValueError("Over five million retained cells. Subset the matrix before analysis.")
    if not data:
        raise ValueError("No features left after prevalence filtering")
    totals = list(map(sum, zip(*data)))
    for name, total in zip(samples, totals):
        if not total or total > 2**53 - 1:
            raise ValueError(f"Sample {name} has zero or unsupported library size after filtering")
    depth = []
    relative = []
    logs = []
    for name, total, values in zip(samples, totals, zip(*data)):
        p = [v / total for v in values]
        relative.append(p)
        h = -math.fsum(x * math.log(x) for x in p if x)
        depth.append(
            dict(
                sample=name,
                library_size=total,
                observed=sum(x > 0 for x in p),
                shannon=h,
                simpson=1 - math.fsum(x * x for x in p),
                effective_features=math.exp(h),
            )
        )
        if pseudocount is not None:
            vec = [math.log(v + pseudocount) for v in values]
            mean = math.fsum(vec) / len(vec)
            logs.append([x - mean for x in vec])
    stats = [
        dict(
            feature=label,
            total=sum(v),
            prevalence=sum(x > 0 for x in v) / len(v),
            mean_fraction=math.fsum(fracs) / len(samples),
        )
        for label, v, fracs in zip(features, data, zip(*relative))
    ]

    def wide(cols):
        for label, values in zip(features, zip(*cols)):
            yield {"feature": label, **dict(zip(samples, values))}

    sections = {"samples": depth, "features": stats, "fractions": wide(relative)}
    notes = [
        "Counts are feature rows by sample columns. Metrics use retained features only. Shannon uses natural logs. Simpson is 1 minus the sum of squared fractions.",
        "These are descriptive summaries of observed libraries. They do not estimate absolute abundance, causal effects or significance.",
    ]
    if logs:
        sections["clr"] = wide(logs)
        notes.append(
            "CLR uses log(count + pseudocount) centered across features within each sample. Results depend on zero handling."
        )
    if group:
        groups = defaultdict(list)
        lookup = {}
        for row in rows(metadata, [key, group]):
            name = row[key].strip()
            cat = row[group].strip()
            if not name or not cat or name in lookup:
                raise ValueError("Empty group or empty/duplicate sample ID")
            lookup[name] = cat
        if lookup.keys() != set(samples):
            raise ValueError("Metadata sample IDs and count columns must match exactly")
        for item in depth:
            item["group"] = lookup[item["sample"]]
            groups[item["group"]].append(item)
        sections["groups"] = [
            {
                "group": g,
                "samples": len(items),
                **{
                    "mean_" + k: math.fsum(r[k] for r in items) / len(items)
                    for k in ("library_size", "observed", "shannon", "simpson")
                },
            }
            for g, items in groups.items()
        ]
        notes.append(
            "Group summaries weight each sample equally and do not adjust for covariates or repeated measurements."
        )
    if comparison:
        from .aldex import compare

        results, details, explanation = compare(features, samples, data, lookup, **comparison)
        sections = {"contrast": results, "aldex3_model": [details], **sections}
        notes[1] = (
            "Diversity and fraction summaries are descriptive. Only ALDEx3 supplies differential-abundance tests."
        )
        notes.extend(explanation)
    if distances:
        pairs = len(samples) * (len(samples) - 1) // 2
        if not pairs or pairs * len(features) > 50000000:
            raise ValueError(
                "Distances require at least two samples and at most 50 million pair-feature comparisons"
            )

        def pairwise():
            for i, j in combinations(range(len(samples)), 2):
                a, b = relative[i], relative[j]
                union = sum(bool(x or y) for x, y in zip(a, b))
                row = dict(
                    sample_a=samples[i],
                    sample_b=samples[j],
                    bray_curtis=math.fsum(abs(x - y) for x, y in zip(a, b)) / 2,
                    jaccard=1 - sum(bool(x and y) for x, y in zip(a, b)) / union,
                )
                if logs:
                    row["aitchison"] = math.dist(logs[i], logs[j])
                yield row

        sections["distances"] = pairwise()
        notes.append(
            "Bray–Curtis uses within-sample fractions. Jaccard uses presence. Aitchison, when requested, is Euclidean distance between CLR vectors."
        )
    if pca:
        if min(len(samples), len(features)) < 2:
            raise ValueError("PCA requires at least two samples and two retained features")
        import numpy as np

        matrix = np.array(logs if logs else relative)
        centered = matrix - matrix.mean(axis=0)
        u, s, vt = np.linalg.svd(centered, full_matrices=False)
        if s[0] <= np.finfo(float).eps * max(matrix.shape) * max(1, np.linalg.norm(matrix)):
            raise ValueError("No sample variation for PCA")
        n = min(5, int(np.sum(s > s[0] * np.finfo(float).eps * max(matrix.shape))))
        signs = np.sign(vt[range(n), np.abs(vt[:n]).argmax(axis=1)])

        def components(ids, arr, col):
            return [
                {col: label, **{f"PC{k + 1}": float(v) for k, v in enumerate(vec)}}
                for label, vec in zip(ids, arr)
            ]

        sections["scores"] = components(samples, u[:, :n] * s[:n] * signs, "sample")
        sections["loadings"] = components(features, vt[:n].T * signs, "feature")
        sections["variance"] = [
            {"axis": f"PC{k + 1}", "fraction": float(v)} for k, v in enumerate((s**2 / (s**2).sum())[:n])
        ]
        notes.append(
            "PCA centers features across samples without variance scaling. Input is "
            + ("CLR values." if logs else "relative fractions.")
            + " Axis signs are arbitrary and tied components may rotate."
        )
    return (
        "counts",
        "Feature counts",
        dict(
            samples=len(samples),
            features=len(data),
            excluded=len(seen) - len(data),
            counts=sum(totals),
        ),
        sections,
        notes,
        dict(min_samples=minimum, pseudocount=pseudocount, group=group, distances=distances, pca=pca),
    )


def combine(manifest, target, feature="feature", value="count", fill_zero=False):
    """Join per-sample two-column tables, refusing to infer the meaning of missing values."""
    from pathlib import Path

    from .tables import write_rows

    samples = {}
    sources = set()
    order = {}
    if feature == value:
        raise ValueError("Feature and count columns must be distinct")
    for item in rows(manifest, ["Sample", "Path"]):
        name = item["Sample"].strip()
        source = (Path(manifest).parent / item["Path"]).resolve(strict=True)
        if not name or name == "feature" or name in samples or source in sources:
            raise ValueError(f"Duplicate path, missing or duplicate sample ID: {name!r}")
        sources.add(source)
        counts = {}
        for row in rows(source, [feature, value]):
            label = row[feature].strip()
            raw = row[value].strip()
            if (
                not label
                or label in counts
                or not re.fullmatch(r"[0-9]{1,16}", raw)
                or int(raw) > 2**53 - 1
            ):
                raise ValueError(f"Invalid count or duplicate feature {label!r} in {name}")
            counts[label] = int(raw)
        if not counts:
            raise ValueError(f"Empty count file for {name}")
        if samples and not fill_zero and counts.keys() != order.keys():
            raise ValueError(
                f"Different feature sets for {name}. Use --fill-zero only if absent means zero."
            )
        order.update(dict.fromkeys(counts))
        samples[name] = counts
        if len(order) * len(samples) > 5000000:
            raise ValueError("Combined matrix exceeds five million cells")

    def joined():
        for label in order:
            yield {"feature": label, **{name: values.get(label, 0) for name, values in samples.items()}}

    return {
        "rows": write_rows(target, joined()),
        "samples": len(samples),
        "output": str(target),
        "fill_zero": fill_zero,
    }
