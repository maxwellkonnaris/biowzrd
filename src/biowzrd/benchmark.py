"""Matched sensitivity analysis of numeric feature matrices."""

import math
from array import array
from functools import lru_cache
from itertools import combinations
from pathlib import Path

import numpy as np

from . import read_benchmark, reads, reports, tables, tools


def load(path, budget):
    digest = reads.fingerprint(path)
    features, samples, data = {}, [], array("d")
    for row in tables.rows(path):
        name = row.pop(next(iter(row))).strip()
        if not name or name in features or not row:
            raise ValueError(
                f"{path.name}: expected unique feature IDs and sample columns at {name!r}"
            )
        if not samples:
            samples = list(row)
        if (
            len(data) + len(row) > budget
            or len(features) >= 250_000
            or len(row) > 10_000
        ):
            raise ValueError(
                "Subset inputs to 12 million total cells, 250,000 features and 10,000 samples per method"
            )
        features[name] = len(features)
        try:
            data.extend(map(float, row.values()))
        except ValueError:
            raise ValueError(
                f"{path.name}: missing or invalid count for {name}"
            ) from None
    if not samples:
        raise ValueError(f"Empty matrix: {path.name}")
    x = np.frombuffer(data, dtype=float).reshape(-1, len(samples))
    if (
        not np.isfinite(x).all()
        or x.min() < 0
        or x.max() > 2**53 - 1
        or x.sum(axis=0).max() > 2**53 - 1
    ):
        raise ValueError(
            f"{path.name}: supply finite nonnegative counts with totals below 2^53"
        )
    if digest != reads.fingerprint(path):
        raise ValueError(f"Matrix changed during analysis: {path}")
    return features, dict(zip(samples, range(len(samples)))), x, digest


def align(paths, labels, shared):
    if not 2 <= len(paths) <= 16:
        raise ValueError("Choose 2 to 16 count matrices")
    if len(set(p.resolve() for p in paths)) != len(paths):
        raise ValueError("Choose distinct input files")
    sources, blocks = [], []
    budget = 12_000_000
    for path, label in zip(paths, labels):
        features, samples, x, digest = load(path, budget)
        budget -= x.size
        blocks.append((features, samples, x))
        sources.append(
            dict(
                method=label,
                file=path.name,
                sha256=digest,
                features=len(features),
                samples=len(samples),
            )
        )
    axes, excluded = [], []
    for k, axis in enumerate(("feature", "sample")):
        common = set.intersection(*(set(b[k]) for b in blocks))
        if not common:
            raise ValueError(f"No shared {axis} IDs. Check the identifier system.")
        for label, block in zip(labels, blocks):
            extra = block[k].keys() - common
            if extra and not shared:
                raise ValueError(
                    f"Different {axis} IDs, including {min(extra)!r} in {label}. Check definitions or explicitly select --shared."
                )
            excluded.extend(
                dict(method=label, axis=axis, id=name) for name in sorted(extra)
            )
        axes.append(sorted(common))
    features, samples = axes
    if len(samples) * math.comb(len(paths), 2) > 250_000:
        raise ValueError(
            "Over 250,000 paired sample rows. Compare fewer methods at a time."
        )
    if len(features) * math.comb(len(paths), 2) > 4_000_000:
        raise ValueError(
            "Over four million feature contrasts. Compare fewer methods at a time."
        )
    data = np.empty((len(paths), len(features), len(samples)))
    retained = []
    for i, (fi, si, x) in enumerate(blocks):
        cols = [si[s] for s in samples]
        data[i] = x[np.ix_([fi[f] for f in features], cols)]
        for s, before, after in zip(samples, x.sum(axis=0)[cols], data[i].sum(axis=0)):
            retained.append(
                dict(
                    method=labels[i],
                    sample=s,
                    input_total=float(before),
                    shared_total=float(after),
                    retained_fraction=float(after / before) if before else "",
                )
            )
    return (
        features,
        samples,
        data,
        dict(inputs=sources, excluded=excluded, retention=retained),
    )


@lru_cache(maxsize=256)
def median_index(n):
    # Invert the binomial tails for a conservative 95% interval for a population median.
    cumulative, mass, denominator = 0, 1, 2**n
    for i in range(n // 2 + 1):
        if 40 * (cumulative + mass) > denominator:
            return i - 1
        cumulative += mass
        mass = mass * (n - i) // (i + 1)


def sign_test(delta):
    up, down = int((delta > 0).sum()), int((delta < 0).sum())
    n = up + down
    # Sum the smaller exact binomial tail in log space so large samples remain usable.
    p = log10_p = ""
    if n:
        k = min(up, down)
        term = total = 1.0
        for i in range(k, 0, -1):
            term *= i / (n - i + 1)
            total += term
        logp = (
            math.log(2 * total)
            + math.lgamma(n + 1)
            - math.lgamma(k + 1)
            - math.lgamma(n - k + 1)
            - n * math.log(2)
        )
        log10_p = min(0.0, logp / math.log(10))
        p = min(1.0, math.exp(logp))
    index = median_index(len(delta))
    ordered = np.sort(delta)
    return dict(
        low95=ordered[index] if index >= 0 else "",
        high95=ordered[-index - 1] if index >= 0 else "",
        median_delta=float(np.median(delta)),
        increased=up,
        decreased=down,
        tied=len(delta) - n,
        p=p,
        log10_p=log10_p,
        holm="",
        log10_holm="",
    )


def adjust(tests):
    previous = -math.inf
    # Keep even the all-tied hypotheses in the prespecified family.
    for i, row in enumerate(
        sorted((r for r in tests if r["p"] != ""), key=lambda r: r["log10_p"])
    ):
        previous = max(previous, min(0.0, row["log10_p"] + math.log10(len(tests) - i)))
        row["log10_holm"] = previous
        row["holm"] = 10**previous


def variation(data, features, totals):
    complete = (totals > 0).all(axis=0)
    raw = np.std(data, axis=0, ddof=1).mean(axis=1)
    flip = ((data.min(axis=0) == 0) & (data.max(axis=0) > 0)).mean(axis=1)
    mean = data.mean(axis=(0, 2))
    change = np.ptp(data, axis=0).mean(axis=1)
    shift = spread = between = [""] * len(features)
    if complete.any():
        prop = data[:, :, complete] / totals[:, None, complete] * 1e6
        shift = np.ptp(prop, axis=0).mean(axis=1)
        spread = prop.std(axis=0, ddof=1).mean(axis=1)
        if complete.sum() > 1:
            between = prop.mean(axis=0).std(axis=1, ddof=1)
    order = sorted(
        range(len(features)), key=lambda i: -(change[i] if shift[i] == "" else shift[i])
    )
    rows = [
        dict(
            feature=features[i],
            mean_count=mean[i],
            mean_count_range=change[i],
            mean_method_sd=raw[i],
            detection_flip_fraction=flip[i],
            mean_cpm_range=shift[i],
            mean_method_sd_cpm=spread[i],
            between_sample_sd_cpm=between[i],
        )
        for i in order
    ]
    return rows, order


def block_ids(path, samples, shared):
    if not path:
        return None
    labels = {}
    for row in tables.rows(path, ["sample", "block"]):
        name, block = row["sample"].strip(), row["block"].strip()
        if not name or not block or name in labels:
            raise ValueError("Expected one nonempty block per unique sample")
        labels[name] = block
    if not set(samples) <= labels.keys() or (
        not shared and set(samples) != labels.keys()
    ):
        raise ValueError("Block table must match the sample IDs")
    return [labels[s] for s in samples]


def compare(data, samples, settings, totals, blocks):
    if blocks:
        _, groups, sizes = np.unique(blocks, return_inverse=True, return_counts=True)
    detected = (data > 0).sum(axis=1)
    pairs, tests, observations = [], [], []
    fractional = [bool(np.any(x % 1)) for x in data]
    for i, j in combinations(range(len(settings)), 2):
        a, b = settings[i], settings[j]
        diff = [k for k in a if k != "method" and a[k] != b[k]]
        keys = dict(method_a=a["method"], method_b=b["method"])
        changed = " · ".join(f"{k} {a[k]} → {b[k]}" for k in diff)
        da, db = totals[i], totals[j]
        valid = (da > 0) & (db > 0)
        tv = np.full(len(samples), np.nan)
        if valid.any():
            pa = data[i][:, valid] / da[valid]
            pb = data[j][:, valid] / db[valid]
            tv[valid] = np.abs(pa - pb).sum(axis=0) / 2
        gained = ((data[i] == 0) & (data[j] > 0)).sum(axis=0)
        lost = ((data[i] > 0) & (data[j] == 0)).sum(axis=0)
        l1 = np.abs(data[i] - data[j]).sum(axis=0)
        for s, name in enumerate(samples):
            observations.append(
                dict(
                    **keys,
                    sample=name,
                    block=blocks[s] if blocks else "",
                    total_a=da[s],
                    total_b=db[s],
                    delta=db[s] - da[s],
                    detected_a=detected[i, s],
                    detected_b=detected[j, s],
                    gained=gained[s],
                    lost=lost[s],
                    absolute_count_change=l1[s],
                    profile_distance=tv[s] if valid[s] else "",
                )
            )
        pairs.append(
            dict(
                **keys,
                changed=changed
                or ("Same recorded settings" if len(a) > 1 else "Unspecified"),
                isolated_setting=diff[0] if len(diff) == 1 else "",
                valid_profiles=int(valid.sum()),
                median_distance=float(np.median(tv[valid])) if valid.any() else "",
                p90_distance=float(np.percentile(tv[valid], 90)) if valid.any() else "",
                median_total_delta=float(np.median(db - da)),
                median_absolute_count_change=float(np.median(l1)),
                median_detection_flips=float(np.median(gained + lost)),
            )
        )
        total_delta = db - da
        if fractional[i] or fractional[j]:
            total_delta[np.isclose(da, db, rtol=1e-12, atol=0)] = 0
        for metric, delta in (
            ("Total counts", total_delta),
            ("Detected features", detected[j] - detected[i]),
        ):
            if blocks:
                delta = np.bincount(groups, weights=delta) / sizes
            tests.append(
                dict(**keys, metric=metric, units=len(delta), **sign_test(delta))
            )
    adjust(tests)
    return pairs, tests, observations


def effects(pairs, settings, observations, n):
    grouped = {}
    by_method = {row["method"]: row for row in settings}
    for k, pair in enumerate(pairs):
        key = pair["isolated_setting"]
        if not key:
            continue
        a, b = (str(by_method[pair[m]][key]) for m in ("method_a", "method_b"))
        levels = (b, a) if (key, b, a) in grouped else (a, b)
        direction = 1 if a == levels[0] else -1
        rows = observations[k * n : (k + 1) * n]
        delta = [direction * r["delta"] for r in rows]
        distances = [
            np.nan if r["profile_distance"] == "" else r["profile_distance"]
            for r in rows
        ]
        grouped.setdefault((key, *levels), []).append((delta, distances))
    results = []
    for (key, start, end), group in grouped.items():
        changes, distance = np.array(group).transpose(1, 0, 2)
        valid = np.isfinite(distance).all(axis=0)
        results.append(
            dict(
                setting=key,
                level_a=start,
                level_b=end,
                comparisons=len(group),
                median_total_delta=float(np.median(changes.mean(axis=0))),
                median_distance=float(np.median(distance[:, valid].mean(axis=0)))
                if valid.any()
                else "",
                complete_samples=int(valid.sum()),
            )
        )
    return results


def contrasts(data, features, labels, totals):
    for i, j in combinations(range(len(labels)), 2):
        x, y = data[i], data[j]
        valid = (totals[i] > 0) & (totals[j] > 0)
        mean = (y - x).mean(axis=1)
        absolute = np.abs(y - x).mean(axis=1)
        gain = ((x == 0) & (y > 0)).sum(axis=1)
        loss = ((x > 0) & (y == 0)).sum(axis=1)
        cpm = impact = [""] * len(features)
        if valid.any():
            delta = y[:, valid] / totals[j, valid] - x[:, valid] / totals[i, valid]
            cpm = delta.mean(axis=1) * 1e6
            impact = np.abs(delta).mean(axis=1) * 0.5
        for k, f in enumerate(features):
            yield dict(
                method_a=labels[i],
                method_b=labels[j],
                feature=f,
                mean_delta=mean[k],
                mean_absolute_delta=absolute[k],
                gained=gain[k],
                lost=loss[k],
                mean_cpm_delta=cpm[k],
                mean_distance_contribution=impact[k],
            )


def benchmark(
    output,
    matrices=None,
    labels=None,
    design=None,
    shared=False,
    blocks=None,
    directory=None,
    demo=False,
    feature=None,
    trim=None,
    min_mean=None,
):
    if sum(map(bool, (matrices, directory, demo))) != 1:
        raise ValueError("Choose count matrices, a FASTQ directory or the demo")
    if matrices and any(x is not None for x in (feature, trim, min_mean)):
        raise ValueError("Read settings apply only to FASTQs or the demo")
    if not matrices and (labels or shared):
        raise ValueError("Method labels and --shared apply only to count matrices")
    options = dict(
        mode="Synthetic reads" if demo else "FASTQ" if directory else "Count matrices",
        shared=shared,
    )
    with tools.workdir(output) as root:
        sources = []
        if matrices:
            paths = list(map(Path, matrices))
            labels = labels or [
                p.stem
                if p.stem not in ("counts", "estimated_counts")
                else p.parent.name
                for p in paths
            ]
            if (
                len(set(labels)) != len(paths)
                or len(labels) != len(paths)
                or any(not s.strip() or s != s.strip() for s in labels)
            ):
                raise ValueError(
                    "Supply one unique method name per matrix with --labels"
                )
            settings = [dict(method=s) for s in labels]
            if design:
                rows = list(tables.rows(design, ["method"]))
                by_name = {r["method"]: r for r in rows}
                if (
                    len(rows) != len(labels)
                    or set(by_name) != set(labels)
                    or any(not v.strip() for r in rows for v in r.values())
                ):
                    raise ValueError(
                        "Design needs one row per method label and no empty settings"
                    )
                settings = [by_name[s] for s in labels]
        else:
            feature = feature or "gc"
            if feature not in ("gc", "length", "quality"):
                raise ValueError("Choose gc, length or quality bins")
            options.update(feature=feature, encoding="Phred+33")
            paths, settings, sources = read_benchmark.experiment(
                root,
                directory,
                demo,
                feature,
                trim,
                min_mean,
                design,
            )
            labels = [r["method"] for r in settings]
        features, samples, data, sections = align(paths, labels, shared)
        totals = data.sum(axis=1)
        units = block_ids(blocks, samples, shared)
        pairs, tests, obs = compare(data, samples, settings, totals, units)
        variability, order = variation(data, features, totals)
        n = len(samples)
        count = min(len(features), max(1, 3_000_000 // (len(labels) * n)), 50000)
        selected = order[:count]
        plot = dict(
            blocks=units,
            distances=[r["profile_distance"] for r in obs],
            flips=[int(r["gained"] + r["lost"]) for r in obs],
            labels=labels,
            samples=samples,
            features=[features[k] for k in selected],
            counts=data[:, selected, :].tolist(),
            totals=totals.tolist(),
            detected=(data > 0).sum(axis=1).tolist(),
        )
        summary = dict(
            methods=len(labels),
            blocks=len(set(units)) if units else 0,
            samples=n,
            features=len(features),
            pairs=len(pairs),
            excluded_entries=len(sections["excluded"]),
            zero_libraries=int((totals == 0).sum()),
            complete_profiles=int((totals > 0).all(axis=0).sum()),
            plotted_features=count,
        )
        sections.update(
            settings=settings,
            read_files=sources,
            pairs=pairs,
            effects=effects(pairs, settings, obs, n),
            tests=tests,
            samples=obs,
            variability=variability,
            contrasts=contrasts(data, features, labels, totals),
        )
        notes = [
            "Each sample ID must represent the same original material across methods. Equal IDs alone cannot confirm this. Check units, reference and feature definitions.",
            "Total variation is half the sum of absolute differences in feature proportions. Zero means identical proportions. One means completely disjoint profiles. Empty libraries have no profile.",
            "Differences use B minus A. Two-sided paired sign tests compare total counts and detected feature numbers across independent units. With blocks, each unit is the mean paired difference within one block. Ties are omitted. Holm adjustment covers both tests for every pair. These are technical comparisons only.",
            "Feature ranges and sample SDs summarize the chosen settings. CPM uses the shared counts per million. Profile variability requires positive totals in every method. Repeated donors, unequal processing units and confounded settings can invalidate interpretations.",
            "Median change intervals use binomial order statistics for independent units from a common population. They are marginal 95% intervals, unavailable below six samples. When counts are fractional, relative total differences up to 1e-12 are tied for testing.",
            "Full tables are in the output folder. Mean distance contributions sum to the mean pair distance over valid samples. Method agreement alone cannot establish accuracy.",
        ]
        if not matrices:
            notes.append(
                "FASTQ counts represent individual reads, including both validated mates separately. Trim removes a low-quality suffix before filtering on arithmetic mean Phred. Bins describe read properties only."
            )
        return reports.save(
            root,
            "benchmark",
            "Preprocessing benchmark",
            summary,
            sections,
            notes,
            options,
            plot=plot,
        )
