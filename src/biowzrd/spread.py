"""Variance components across frozen processing backgrounds."""

import math
import random
from collections import Counter, defaultdict
from statistics import fmean

RESERVED = {"Lost", "Unassigned"}
LOW_HALF_DEPTH = 50
METRICS = ("depth", "richness", "composition", "counts")


def stable_mean(values):
    # Preserve exact equality for constant non-binary fractions.
    return values[0] if all(x == values[0] for x in values) else fmean(values)


def components(groups):
    """Equal tools, equal settings per tool. Sum squared differences over coordinates."""
    means = []
    within = []
    for vectors in groups:
        average = Counter()
        for v in vectors:
            average.update(v)
        n = len(vectors)
        mu = {f: stable_mean([v.get(f, 0) for v in vectors]) for f in average}
        means.append(mu)
        within.append(
            {
                f: math.fsum((v.get(f, 0) - x) ** 2 for v in vectors) / n
                for f, x in mu.items()
            }
        )
    total = Counter()
    for m in means:
        total.update(m)
    k = len(means)
    center = {f: stable_mean([m.get(f, 0) for m in means]) for f in total}
    across = {f: sum((m.get(f, 0) - center[f]) ** 2 for m in means) / k for f in total}
    inside = {f: sum(m.get(f, 0) for m in within) / k for f in total}
    return across, inside, [sum(v.values()) for v in within]


def vector(row, metric, half=False):
    x = {f: v for f, v in row.items() if v and f not in RESERVED}
    total = math.fsum(x.values())
    if metric == "richness":
        return {"present": len(x)}
    if metric == "depth":
        return {"depth": total * (2 if half else 1)}
    if metric == "composition":
        return {f: n / total for f, n in x.items()} if total else None
    return {f: n * (2 if half else 1) for f, n in x.items()}


def interval(values, rng, draws):
    if len(values) < 6:
        return "", ""
    a = sorted(fmean(rng.choices(values, k=len(values))) for _ in range(draws))
    return a[int(0.025 * draws)], a[math.ceil(0.975 * draws) - 1]


def summarize(
    design,
    matrices,
    blocks,
    seed,
    draws,
    depths=None,
    comparable=True,
    *,
    depth_only=(),
):
    rng = random.Random(seed)
    cells = defaultdict(list)
    for r in design:
        cells[r["dataset"], r["step"], r["background"]].append(r)
    planned = Counter((d, step) for d, step, bg in cells)
    contexts, tool_rows, feature_rows, omitted = [], [], [], []
    sample_rows = []
    scores = defaultdict(list)
    for (dataset, step, bg), runs in sorted(cells.items()):
        key = dict(dataset=dataset, step=step, background=bg)
        active = [r for r in runs if r["role"] == "choice"]
        tools = defaultdict(list)
        controls = {r["role"]: r["run"] for r in runs if r["role"] != "choice"}
        for r in active:
            tools[r["tool"]].append(r["run"])
        ids = [r["run"] for r in active]
        for stage in ("immediate", "final"):
            data = {r["run"]: matrices.get(r["run"], {}).get(stage, {}) for r in runs}
            if stage == "immediate" and not any(data.values()):
                continue
            if len(ids) < 2 or any(not data[i] for i in ids):
                omitted.append(
                    dict(**key, stage=stage, reason="Incomplete sweep or failed run")
                )
                continue
            names = set(data[ids[0]])
            if any(set(data[i]) != names for i in ids):
                omitted.append(
                    dict(
                        **key,
                        stage=stage,
                        reason="Sample IDs differ. Map cells to biological samples first.",
                    )
                )
                continue
            halves = [data.get(controls.get(role), {}) for role in ("half1", "half2")]
            minimum = ""
            if all(set(half) == names for half in halves):
                minimum = min(
                    vector(row, "depth")["depth"]
                    for half in halves
                    for row in half.values()
                )
            groups = defaultdict(list)
            for sample in sorted(names):
                groups[blocks.get((dataset, sample), sample)].append(sample)
            matched = comparable and dataset not in depth_only
            if not matched:
                omitted.append(
                    dict(
                        **key,
                        stage=stage,
                        reason="No shared forward region of at least 50 bases. Only depth is comparable.",
                    )
                )
            for metric in METRICS if matched else ("depth",):
                info = dict(**key, stage=stage, measure=metric)
                samples = {}
                for name in sorted(names):
                    values = {i: vector(data[i][name], metric) for i in ids}
                    if any(x is None for x in values.values()):
                        continue
                    parts = components(
                        [[values[i] for i in group] for group in tools.values()]
                    )
                    noise = []
                    for kind in ("repeat", "half"):
                        pair = [controls.get(kind + str(j)) for j in (1, 2)]
                        if any(name not in data.get(i, {}) for i in pair):
                            noise.append(None)
                            continue
                        a, b = [
                            vector(data[i][name], metric, kind == "half") for i in pair
                        ]
                        noise.append(
                            None
                            if a is None or b is None
                            else sum(
                                (a.get(f, 0) - b.get(f, 0)) ** 2
                                for f in a.keys() | b.keys()
                            )
                            / (4 if kind == "half" and metric != "richness" else 2)
                        )
                    samples[name] = (*parts, *noise)
                valid = {
                    g: [s for s in members if s in samples]
                    for g, members in groups.items()
                }
                valid = {g: v for g, v in valid.items() if v}
                if not valid:
                    omitted.append(
                        dict(
                            **key,
                            stage=stage,
                            reason=f"No complete {metric} comparisons",
                        )
                    )
                    continue
                weights = {
                    s: 1 / len(valid) / len(v) for v in valid.values() for s in v
                }
                for name, parts in samples.items():
                    a, w = (math.fsum(part.values()) for part in parts[:2])
                    sample_rows.append(
                        dict(
                            **info,
                            sample=name,
                            block=blocks.get((dataset, name), name),
                            across=a,
                            within=w,
                            total=a + w,
                            weight=weights[name],
                        )
                    )
                units = {
                    g: tuple(
                        fmean(sum(samples[s][i].values()) for s in v) for i in (0, 1)
                    )
                    for g, v in valid.items()
                }
                across, within = map(fmean, zip(*units.values()))
                floors = []
                for i in (3, 4):
                    floors.append(
                        sum(weights[s] * samples[s][i] for s in samples)
                        if all(x[i] is not None for x in samples.values())
                        else ""
                    )
                projected = ""
                if (
                    depths
                    and metric != "richness"
                    and floors[1] != ""
                    and not (names - samples.keys())
                ):
                    # Conditional on fixed composition and linear count yield.
                    projected = math.fsum(
                        weights[s]
                        * samples[s][4]
                        * depths[s] ** (-1 if metric == "composition" else 1)
                        for s in samples
                    )
                reference = (
                    max(floors[1], floors[0] or 0)
                    if floors[1] != "" and metric != "richness"
                    else ""
                )
                eligible = (
                    reference != "" and minimum != "" and len(names) == len(samples)
                )
                row = dict(
                    **info,
                    noise_floor=reference,
                    min_half_depth=minimum,
                    low_half_depth=minimum != "" and minimum < LOW_HALF_DEPTH,
                    above_reference=int(across + within > reference)
                    if eligible
                    else "",
                    projected_split_noise=projected,
                    across=across,
                    within=within,
                    total=across + within,
                    repeat_floor=floors[0],
                    half_floor=floors[1],
                    tools=len(tools),
                    settings=len(ids),
                    samples=len(samples),
                    excluded=len(names) - len(samples),
                )
                contexts.append(row)
                scores[dataset, step, stage, metric].append((row, units))
                for i, (tool, levels) in enumerate(tools.items()):
                    tool_rows.append(
                        dict(
                            **info,
                            tool=tool,
                            settings=len(levels),
                            within=sum(
                                weights[s] * x[2][i] for s, x in samples.items()
                            ),
                        )
                    )
                if metric in ("counts", "composition"):
                    agg = [Counter(), Counter()]
                    for s, x in samples.items():
                        for i in (0, 1):
                            agg[i].update({f: v * weights[s] for f, v in x[i].items()})
                    for f in sorted(agg[0], key=lambda f: (-agg[0][f] - agg[1][f], f)):
                        feature_rows.append(
                            dict(
                                **info,
                                feature=f,
                                across=agg[0][f],
                                within=agg[1][f],
                                total=agg[0][f] + agg[1][f],
                            )
                        )
    impacts = []
    for (dataset, step, stage, metric), entries in scores.items():
        rows, unitsets = zip(*entries)
        totals = [r["total"] for r in rows]
        avg = lambda k: fmean(r[k] for r in rows)
        across, within = avg("across"), avg("within")
        common = set.intersection(*(set(u) for u in unitsets))
        balanced = all(set(u) == common for u in unitsets)
        values = (
            [fmean(sum(u[g]) for u in unitsets) for g in sorted(common)]
            if balanced
            else []
        )
        lo, hi = interval(values, rng, draws)
        noise = {
            k: avg(k) if all(r[k] != "" for r in rows) else ""
            for k in ("repeat_floor", "half_floor", "projected_split_noise")
        }
        eligible = [r for r in rows if r["above_reference"] != ""]
        impacts.append(
            dict(
                dataset=dataset,
                step=step,
                stage=stage,
                measure=metric,
                across=across,
                within=within,
                total=across + within,
                across_share=across / (across + within) if across + within else "",
                **noise,
                noise_floor=max(noise["half_floor"], noise["repeat_floor"] or 0)
                if noise["half_floor"] != ""
                else "",
                low95=lo,
                high95=hi,
                background_min=min(totals),
                background_max=max(totals),
                backgrounds=len(rows),
                planned_backgrounds=planned[dataset, step],
                assessed_backgrounds=len(eligible),
                above_backgrounds=sum(r["above_reference"] for r in eligible),
                low_depth_backgrounds=sum(r["low_half_depth"] for r in rows),
                units=len(values) if balanced else "",
                across_estimable=all(r["tools"] > 1 for r in rows),
                excluded_samples=sum(r["excluded"] for r in rows),
            )
        )
    return dict(
        step_impact=impacts,
        sample_sensitivity=sample_rows,
        backgrounds=contexts,
        tool_sensitivity=tool_rows,
        feature_sensitivity=feature_rows,
        omitted=omitted,
    )


def joint_basis(configs, weights=None):
    """Orthogonal method and nested setting contrasts on observed pipelines."""
    import numpy as np

    n = len(configs)
    w = np.ones(n) if weights is None else np.asarray(weights) * n
    columns, labels = [], []
    rank = 0
    for step in sorted(configs[0]):
        levels = [c[step] for c in configs]
        options = sorted(set(levels))
        if len(options) == 1:
            continue
        rank += len(options) - 1
        for method in sorted({m for m, _ in levels}):
            mask = np.array([m == method for m, v in levels], float)
            size = w @ mask
            if len({m for m, _ in levels}) > 1:
                columns.append((mask - size / n) / math.sqrt(size))
                labels.append((step, "method"))
            variants = [v for m, v in options if m == method]
            if len(variants) > 1:
                for value in variants:
                    x = np.array([p == (method, value) for p in levels], float)
                    columns.append((x - mask * (w @ x) / size) / math.sqrt(w @ x))
                    labels.append((step, "parameter"))
    if not columns or rank >= n:
        return None
    x = np.stack(columns, axis=1) * np.sqrt(w[:, None])
    # Symmetric orthogonalization shares overlap without privileging column order.
    eig, v = np.linalg.eigh(x.T @ x)
    keep = eig > 1e-10
    if keep.sum() != rank:
        return None
    b = x @ (v[:, keep] / np.sqrt(eig[keep])) @ v[:, keep].T
    groups = list(dict.fromkeys(labels))
    pool = np.array([[float(key == k) for k in groups] for key in labels])
    return b * np.sqrt(w[:, None]), pool, groups + [("combined", "combination")], rank


def joint_energy(gram, basis, weights=None):
    """Sum of variances over coordinates, partitioned in squared outcome units."""
    import numpy as np

    n = len(gram)
    b, pool, _, _ = basis
    total = (
        (np.trace(gram) - gram.sum() / n) / n
        if weights is None
        else weights @ gram.diagonal() - weights @ gram @ weights
    )
    if total <= np.finfo(float).eps * max(1, n) * abs(np.trace(gram)) / n:
        return np.zeros(pool.shape[1] + 1)
    projected = np.einsum("ij,ij->j", b, gram @ b) @ pool / n
    projected = np.maximum(projected, 0)
    residual = max(0.0, total - projected.sum())
    if residual < 1e-12 * total:
        residual = 0.0
    return np.append(projected, residual)


def shares(energy):
    return 100 * energy / energy.sum() if energy.sum() > 0 else None


def leader(basis, energy):
    totals = Counter()
    for (step, kind), x in zip(basis[2], energy):
        if kind != "combination":
            totals[step] += x
    best = totals.most_common(2)
    if not best or best[0][1] <= 1e-10 * sum(energy):
        return ""
    if len(best) > 1 and math.isclose(best[0][1], best[1][1], rel_tol=1e-9):
        return ""
    return best[0][0]


def share_table(dataset, outcome, basis, energy, noise, resamples):
    import numpy as np

    pct = shares(energy)
    draws = [x for a in resamples if (x := shares(a)) is not None]
    bounds = (
        np.percentile(draws, [2.5, 97.5], axis=0)
        if len(draws) >= 20 and len(draws) >= 0.9 * len(resamples)
        else None
    )
    for i, (step, component) in enumerate(basis[2]):
        yield dict(
            dataset=dataset,
            outcome=outcome,
            step=step,
            component=component,
            variance=float(energy[i]),
            total=float(energy.sum()),
            share_pct=float(pct[i]) if pct is not None else "",
            low95=float(bounds[0, i]) if bounds is not None and pct is not None else "",
            high95=float(bounds[1, i])
            if bounds is not None and pct is not None
            else "",
            bootstrap_valid=len(draws),
            bootstrap_attempted=len(resamples),
            split_variance=float(noise[i]) if noise is not None else "",
            noise_pct_of_total=float(100 * noise[i] / energy.sum())
            if noise is not None and pct is not None
            else "",
            split_scale="half-depth diagnostic"
            if outcome in ("zeros", "richness", "detection", "findings", "effects")
            else "full-depth approximation",
        )


def chance_adjusted(configs, basis, energy):
    """Estimate chance projection from leftover variance on a partial grid."""
    import numpy as np

    n = len(configs)
    df = n - 1 - basis[3]
    if df <= 0 or math.prod(len({c[k] for c in configs}) for k in configs[0]) == n:
        return energy
    ranks = []
    for step, kind in basis[2][:-1]:
        levels = {c[step] for c in configs}
        methods = len({m for m, _ in levels})
        ranks.append(methods - 1 if kind == "method" else len(levels) - methods)
    adjusted = energy.copy()
    adjusted[:-1] = np.maximum(0, energy[:-1] - energy[-1] * np.array(ranks) / df)
    adjusted[-1] = max(0, energy.sum() - adjusted[:-1].sum())
    return adjusted


def rectangles(configs, gram):
    """Compare two choices at each of two steps with all other options fixed."""
    from itertools import combinations

    import numpy as np

    levels = {k: {c[k] for c in configs} for k in configs[0]}
    for a, b in combinations(sorted(k for k, v in levels.items() if len(v) > 1), 2):
        cells = defaultdict(lambda: defaultdict(dict))
        for i, c in enumerate(configs):
            cells[tuple(c[k] for k in sorted(c) if k not in (a, b))][c[a]][c[b]] = i
        count = 0
        squares = 0.0
        for rows in cells.values():
            for x, y in combinations(rows.values(), 2):
                for u, v in combinations(sorted(x.keys() & y.keys()), 2):
                    i, j, k, l = x[u], x[v], y[u], y[v]
                    value = (
                        gram[i, i]
                        + gram[j, j]
                        + gram[k, k]
                        + gram[l, l]
                        + 2
                        * (
                            gram[i, l]
                            + gram[j, k]
                            - gram[i, j]
                            - gram[k, l]
                            - gram[i, k]
                            - gram[j, l]
                        )
                    )
                    squares += max(0, float(value))
                    count += 1
        if count:
            yield a, b, count, float(np.sqrt(squares / count))
