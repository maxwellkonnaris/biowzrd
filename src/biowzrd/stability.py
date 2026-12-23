"""Assess the same two-group contrast across final choice matrices."""

from collections import Counter, defaultdict

from . import aldex, spread, tables


def compare(folder, design, matrices, blocks, case, control, seed, draws, gamma):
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
        if row["role"] != "choice":
            continue
        if row.get("units") == "estimated_counts":
            raise ValueError("ALDEx3 requires observed integer counts")
        d, run = row["dataset"], row["run"]
        counts[d] += 1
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
