"""Assess the same two-group contrast across final choice matrices."""

from collections import Counter, defaultdict

from . import aldex, spread, tables


def compare(
    folder,
    design,
    matrices,
    blocks,
    case,
    control,
    seed,
    draws,
    gamma,
    include_halves=False,
):
    groups, pairs = defaultdict(dict), defaultdict(dict)
    for r in tables.rows(folder / "groups.tsv", ["dataset", "sample", "group"]):
        d, s, group = r["dataset"], r["sample"], r["group"]
        if not s or s in groups[d] or group not in (case, control):
            raise ValueError(
                "Use one row per sample with the requested group labels in groups.tsv"
            )
        groups[d][s] = group
        if r.get("pair"):
            pairs[d][s] = r["pair"]
    for d in {r["dataset"] for r in design}:
        if (
            set(groups[d].values()) != {case, control}
            or min(Counter(groups[d].values()).values()) < 2
        ):
            raise ValueError(f"{d} requires at least two biological samples per group")
        if pairs[d] and pairs[d].keys() != groups[d].keys():
            raise ValueError("Provide all pair identifiers or none")
        block_ids = [blocks.get((d, s), s) for s in groups[d]]
        if len(set(block_ids)) != len(block_ids) and any(
            pairs[d].get(s) != b for s, b in zip(groups[d], block_ids)
        ):
            raise ValueError(
                "Repeated samples require matched pair IDs equal to the biological blocks"
            )
    counts, effects, status = Counter(), [], []
    by_feature = defaultdict(list)
    cache = {}
    for row in design:
        if row["role"] != "choice" and not (
            include_halves and row["role"] in ("half1", "half2", "matched")
        ):
            continue
        if row.get("units") == "estimated_counts":
            raise ValueError("ALDEx3 requires observed integer counts")
        d, run = row["dataset"], row["run"]
        counts[d] += int(row["role"] == "choice")
        x = matrices.get(run, {}).get("final", {})
        names = sorted(groups[d])
        if x and set(names) != x.keys():
            raise ValueError(f"groups.tsv must match final samples for {run}")
        base = dict(
            dataset=d,
            run=run,
            step=row["step"],
            background=row["background"],
            tool=row["tool"],
            setting=row["setting"],
            role=row["role"],
        )
        reason = ""
        if not x:
            reason = "Missing final matrix"
        elif any(
            not any(v for f, v in r.items() if f not in spread.RESERVED)
            for r in x.values()
        ):
            reason = "Empty sample"
        else:
            features = sorted(
                {
                    f
                    for r in x.values()
                    for f, v in r.items()
                    if v and f not in spread.RESERVED
                }
            )
            values = tuple(tuple(x[s].get(f, 0) for s in names) for f in features)
            if any(not float(v).is_integer() for r in values for v in r):
                raise ValueError("ALDEx3 requires observed integer counts")
            key = (d, tuple(features), values)
            if key not in cache:
                try:
                    results, _, _ = aldex.compare(
                        features,
                        names,
                        values,
                        groups[d],
                        case,
                        control,
                        pairs[d] or None,
                        draws,
                        gamma,
                        seed,
                    )
                    cache[key] = (results, "")
                except ValueError as exc:
                    cache[key] = ([], str(exc).splitlines()[0][:300])
            results, reason = cache[key]
            for result in results:
                effects.append({**base, **result})
                if row["role"] == "choice":
                    by_feature[d, result["feature"]].append(result)
        status.append(
            dict(**base, status="skipped" if reason else "tested", reason=reason)
        )
    summary = []
    for (d, feature), rows in sorted(by_feature.items()):
        valid = [r for r in rows if r["mean_log2_effect"] != "" and r["p_adj_bh"] != ""]
        values = [r["mean_log2_effect"] for r in valid]
        pos = sum(v > 0 for v in values)
        neg = sum(v < 0 for v in values)
        significant = [r["mean_log2_effect"] for r in valid if r["p_adj_bh"] < 0.05]
        hits = len(significant)
        if significant and min(significant) < 0 < max(significant):
            verdict = "Direction reverses"
        elif len(valid) != counts[d] or counts[d] < 2:
            verdict = "Incomplete evidence"
        elif hits == len(valid) and (pos == hits or neg == hits):
            verdict = "Direction and BH significance retained"
        elif 0 < hits < len(valid):
            verdict = "BH significance changes"
        elif not hits:
            verdict = "Never BH significant"
        else:
            verdict = "Direction unresolved"
        summary.append(
            dict(
                dataset=d,
                feature=feature,
                planned=counts[d],
                tested=len(valid),
                positive=pos,
                negative=neg,
                significant=hits,
                minimum=min(values, default=""),
                maximum=max(values, default=""),
                conclusion=verdict,
            )
        )
    return dict(conclusion_runs=status, pipeline_effects=effects, conclusions=summary)


def classification(result):
    effect, q = result["mean_log2_effect"], result["p_adj_bh"]
    if effect == "" or q == "":
        return None
    return (effect, (int(effect > 0) - int(effect < 0)) if q < 0.05 else 0)


def finding_resamples(folder, d, ids, matrices, shared, opts, include_absent=False):
    """Refit on the same biological resample in every pipeline."""
    import random

    rows = [r for r in tables.rows(folder / "groups.tsv") if r["dataset"] == d]
    groups = {r["sample"]: r["group"] for r in rows}
    pairs = {r["sample"]: r["pair"] for r in rows if r.get("pair")}
    strata = defaultdict(list)
    if pairs:
        for s, pair in pairs.items():
            strata[pair].append(s)
    else:
        for s, g in groups.items():
            strata[g].append(s)
    n = len(strata) if pairs else len(groups)
    if n < 6:
        return
    rng = random.Random(opts["seed"])
    for _ in range(opts["finding_draws"] or 0):
        if pairs:
            groups_of_samples = [strata[k] for k in rng.choices(sorted(strata), k=n)]
        else:
            groups_of_samples = [
                rng.choices(sorted(v), k=len(v)) for v in strata.values()
            ]
        sampled = [s for batch in groups_of_samples for s in batch]
        covered = set(shared)
        for run in ids:
            x = matrices[run]["final"]
            covered.intersection_update(
                f for s in set(sampled) for f, n in x[s].items() if n
            )
        if not include_absent and len(covered) < len(shared):
            yield len(covered), None
            continue
        names = [f"S{i}" for i in range(len(sampled))]
        labels = dict(zip(names, (groups[s] for s in sampled)))
        pair_ids = {s: str(i // 2) for i, s in enumerate(names)} if pairs else None
        fits = []
        for run in ids:
            x = matrices[run]["final"]
            features = sorted(
                {
                    f
                    for s in sampled
                    for f, v in x[s].items()
                    if v and f not in spread.RESERVED
                }
            )
            counts = [[x[s].get(f, 0) for s in sampled] for f in features]
            try:
                results, _, _ = aldex.compare(
                    features,
                    names,
                    counts,
                    labels,
                    opts["case"],
                    opts["control"],
                    pair_ids,
                    opts["da_draws"],
                    opts["gamma"],
                    opts["seed"],
                )
                fits.append(
                    {
                        r["feature"]: c
                        for r in results
                        if (c := classification(r)) is not None
                    }
                )
                if include_absent:
                    fits[-1].update(
                        {f: (None, None) for f in set(shared) - set(features)}
                    )
            except ValueError:
                fits.append({})
        yield len(covered), fits


def finding_changes(d, ids, configs, fits, matched, halves):
    """Only compare runs that agree on every other step."""
    for step, i, j in matched:
        for feature in sorted(fits[i].keys() & fits[j].keys()):
            a, b = fits[i][feature][1], fits[j][feature][1]
            if a == b:
                continue
            split = []
            for k in (i, j):
                if (
                    halves
                    and k < len(halves[0])
                    and all(feature in h[k] for h in halves)
                ):
                    split.append(halves[0][k][feature][1] != halves[1][k][feature][1])
            yield dict(
                dataset=d,
                feature=feature,
                step=step,
                run_a=ids[i],
                run_b=ids[j],
                option_a=" · ".join(configs[i][step]),
                option_b=" · ".join(configs[j][step]),
                call_a="not detected" if a is None else a,
                call_b="not detected" if b is None else b,
                change="gained detection"
                if a is None
                else "lost detection"
                if b is None
                else "reverses"
                if a * b < 0
                else "appears"
                if b
                else "disappears",
                split_disagreements=sum(split),
                split_comparisons=len(split),
            )
