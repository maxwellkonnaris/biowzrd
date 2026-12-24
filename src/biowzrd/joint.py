"""Compare final outputs over a joint grid of processing configurations."""

import json
import math
from collections import Counter, defaultdict
from itertools import combinations
from statistics import fmean

from . import spread, tables


def normalize(design, folder):
    """Accept explicit [method, setting] or IDs from a planner choices table."""
    lookup = {}
    if folder and (folder / "choices.tsv").is_file():
        for row in tables.rows(
            folder / "choices.tsv", ["id", "step", "tool", "setting"]
        ):
            if row["id"] in lookup:
                raise ValueError("Duplicate choice ID")
            lookup[row["id"]] = row
    keys, seen = {}, set()
    rows = {}
    for row in design:
        d, run, role = row["dataset"], row["run"], row["role"]
        d = (d, row.get("workflow", ""))
        raw = json.loads(row.get("configuration", "{}"))
        if (
            not isinstance(raw, dict)
            or not raw
            or keys.setdefault(d, set(raw)) != set(raw)
        ):
            raise ValueError(
                "Joint pipelines need matching configuration keys within each dataset"
            )
        config = {}
        for step, value in sorted(raw.items()):
            if isinstance(value, str) and value in lookup:
                entry = lookup[value]
                if entry["step"] != step:
                    raise ValueError("Choice ID belongs to another step")
                value = [entry["tool"], entry["setting"]]
            if (
                not step.strip()
                or not isinstance(value, list)
                or len(value) != 2
                or not all(
                    isinstance(v, (str, int, float)) and str(v).strip() for v in value
                )
            ):
                raise ValueError(
                    "Joint configuration requires [method, setting] per step or matching choices.tsv IDs"
                )
            config[step] = tuple(map(str, value))
        key = (d, tuple(config.items()), role)
        if key in seen:
            raise ValueError(f"Duplicate joint configuration and role for {run}")
        seen.add(key)
        rows[run] = config
    for d, c, role in seen:
        if role == "stress":
            if (d, c, "choice") in seen:
                raise ValueError("Stress run duplicates a main configuration")
            continue
        if role == "matched":
            if (d, c, "choice") in seen:
                raise ValueError(
                    "Matched configurations must be distinct from estimation pipelines"
                )
            continue
        if (d, c, "choice") not in seen:
            raise ValueError(
                "Every joint control must match a full choice configuration"
            )
    return rows


def contrasts(configs):
    for step in sorted(configs[0]):
        matched = defaultdict(list)
        for i, c in enumerate(configs):
            matched[tuple((k, v) for k, v in c.items() if k != step)].append(i)
        for indices in matched.values():
            for a, b in combinations(indices, 2):
                yield step, a, b


def omissions(configs):
    for step in sorted(configs[0]):
        levels = sorted({c[step] for c in configs})
        if len(levels) < 2:
            continue
        for level in levels:
            keep = [i for i, c in enumerate(configs) if c[step] != level]
            yield step, level, keep, spread.joint_basis([configs[i] for i in keep])


def vectors(rows, features, metric, half=False):
    import numpy as np

    if metric in ("depth", "richness", "zeros"):
        n = [sum(x.values()) if metric == "depth" else len(x) for x in rows]
        if metric == "zeros":
            n = [len(features) - v for v in n]
        return np.array(n, float)[:, None] * (2 if half and metric == "depth" else 1)
    positions = {f: i for i, f in enumerate(features)}
    result = np.zeros((len(rows), len(features)))
    for i, counts in enumerate(rows):
        for feature, value in counts.items():
            result[i, positions[feature]] = value
    return result


def sample_grams(rows, features, halves, metric):
    def matrix(items, half):
        if metric in ("depth", "richness", "zeros"):
            return vectors(items, features, metric, half)
        a = vectors(items, features, metric)
        if metric == "detection":
            return (a > 0).astype(float)
        if metric == "composition":
            totals = a.sum(axis=1, keepdims=True)
            if not totals.all():
                return None
            return a / totals
        return a * (2 if half else 1)

    full = matrix(rows, False)
    if full is None:
        return None, None

    # Center before taking products so invariant large counts do not mask small changes.
    def gram(y):
        centered = y - y[0]
        return centered @ centered.T

    noise = None
    if halves:
        a, b = (matrix(x, True) for x in halves)
        if a is not None and b is not None:
            scale = math.sqrt(2) if metric in ("detection", "zeros", "richness") else 2
            noise = gram((a - b) / scale)
    return gram(full), noise


def partition(
    d,
    metric,
    configs,
    basis,
    leave,
    observations,
    seed,
    draws,
    out,
    warnings,
    refits=None,
):
    import numpy as np

    partial = math.prod(len({c[k] for c in configs}) for k in configs[0]) != len(
        configs
    )
    retained = {}
    store_matrices = partial and refits is None
    energies = defaultdict(list)
    gram = noise = None
    complete = True
    n = 0
    # Weight repeated samples equally within each biological unit.
    for unit, x, control, weight in observations:
        if x is None:
            warnings.append(
                f"{d} · {metric} unavailable because an assigned sample is empty."
            )
            return
        n += 1
        energies[unit].append(spread.joint_energy(x, basis))
        if store_matrices:
            if unit not in retained and (len(retained) + 1) * x.nbytes > 128 * 1024**2:
                retained.clear()
                store_matrices = False
            elif unit not in retained:
                retained[unit] = np.zeros_like(x, dtype=float)
            if store_matrices:
                retained[unit] += x * weight
        if gram is None:
            gram = np.zeros_like(x, dtype=float)
            noise = np.zeros_like(x, dtype=float)
        gram += weight * x
        if control is None:
            complete = False
        else:
            noise += weight * control
    if not n:
        return
    raw = spread.joint_energy(gram, basis)
    mean = spread.chance_adjusted(configs, basis, raw)
    reference = spread.joint_energy(noise, basis) if complete else None
    for a, b, count, strength in spread.rectangles(configs, gram):
        out["interactions"].append(
            dict(
                dataset=d,
                outcome=metric,
                step_a=a,
                step_b=b,
                matched_rectangles=count,
                rms_difference_of_differences=strength,
            )
        )
    samples = []
    rng = np.random.default_rng(seed)

    def resample(matrix):
        if matrix is None:
            return np.zeros_like(raw)
        if not partial:
            return spread.joint_energy(matrix, basis)
        w = rng.dirichlet(np.ones(len(configs)))
        boot = spread.joint_basis(configs, w)
        if boot is None:
            return np.zeros_like(raw)
        value = spread.joint_energy(matrix, boot, w)
        return spread.chance_adjusted(configs, boot, value)

    if refits is not None:
        samples = [resample(g) for g in refits]
    elif len(energies) >= 6 and draws >= 20:
        units = np.stack([np.mean(x, axis=0) for x in energies.values()])
        if partial:
            if retained:
                matrices = np.stack([g for g in retained.values()])
                for _ in range(draws):
                    freq = rng.multinomial(
                        len(units), np.full(len(units), 1 / len(units))
                    )
                    samples.append(resample(np.einsum("i,ijk->jk", freq, matrices)))
            else:
                warnings.append(
                    f"{d} · {metric} intervals withheld because the pipeline resampling matrices exceed 128 MiB."
                )
        else:
            samples = units[rng.integers(len(units), size=(draws, len(units)))].mean(
                axis=1
            )
    table = list(spread.share_table(d, metric, basis, mean, reference, samples))
    for i, row in enumerate(table):
        row["sensitivity_low"] = row["low95"]
        row["sensitivity_high"] = row["high95"]
        if partial or metric == "findings":
            row["low95"] = row["high95"] = ""
        row.update(
            raw_share_pct=float(100 * raw[i] / raw.sum()) if raw.sum() else "",
            chance_removed_pp=float(100 * max(0, raw[i] - mean[i]) / raw.sum())
            if raw.sum()
            else "",
            interval_scope="sensitivity to these pipelines and biological units"
            if partial
            else "biological units",
        )
    out["shares_" + metric].extend(table)
    top = spread.leader(basis, mean)
    changed = []
    for step, (method, setting), keep, sub in leave:
        score = winner = ""
        if sub:
            subset = spread.joint_energy(gram[np.ix_(keep, keep)], sub)
            subset = spread.chance_adjusted([configs[i] for i in keep], sub, subset)
            winner = spread.leader(sub, subset)
            pct = spread.shares(subset)
            for i, (key, component) in enumerate(sub[2]):
                out["leave_one_out_shares"].append(
                    dict(
                        dataset=d,
                        outcome=metric,
                        omitted_step=step,
                        omitted_method=method,
                        omitted_setting=setting,
                        step=key,
                        component=component,
                        share_pct=float(pct[i]) if pct is not None else "",
                    )
                )
            if winner:
                score = sum(
                    v for (k, _), v in zip(sub[2], spread.shares(subset)) if k == winner
                )
        fixed = bool(top and len({configs[i][top] for i in keep}) == 1)
        change = bool(top and winner and top != winner and not fixed)
        if change:
            changed.append(f"{step} / {method} {setting}")
        out["option_influence"].append(
            dict(
                dataset=d,
                outcome=metric,
                step=step,
                method=method,
                setting=setting,
                remaining=len(keep),
                baseline_top=top,
                top_without=winner,
                top_share_pct=float(score) if score != "" else "",
                changed=change,
                status="not estimable"
                if not sub
                else "leader fixed by omission"
                if fixed
                else "no unique leader"
                if not winner
                else "ok",
            )
        )
    if changed:
        warnings.append(
            f"{d} · {metric} leader changes when omitting "
            + ", ".join(changed[:5])
            + "."
        )
    out["joint_summary"].append(
        dict(
            dataset=d,
            outcome=metric,
            pipelines=len(configs),
            units=len(energies) if refits is None else "",
            top_step=top,
            changed=len(changed),
            total=float(mean.sum()),
            noise=float(reference.sum()) if reference is not None else "",
        )
    )


def option_text(level):
    return f"{level[0]} · {level[1]}"


def trace_zero(traces, run_a, run_b, sample, missing, step):
    """Compare the same fragment IDs. No inference from library size."""
    routes = defaultdict(Counter)
    if run_a in traces and run_b in traces and missing:
        la, a = traces[run_a]
        lb, b = traces[run_b]
        if len(a[sample]) != len(b[sample]):
            raise ValueError("Different fragment sets in matched pipelines")
        for i, j in zip(a[sample], b[sample]):
            f = la[abs(i)]
            if f not in missing:
                continue
            target = lb[abs(j)]
            fate = (
                "removed"
                if target == "Lost"
                else "unassigned"
                if target == "Unassigned"
                else "merged"
                if j < 0 and step in ("denoising", "errors")
                else "reassigned"
            )
            routes[f][fate, target] += 1
    for f, n in missing.items():
        if not routes[f]:
            routes[f]["unknown", ""] = n
        if sum(routes[f].values()) != n:
            raise ValueError("Fragment trace does not match feature counts")
    return routes


def diagnostics(
    d,
    ids,
    configs,
    full,
    features,
    names,
    groups,
    tracking,
    accuracy,
    out,
    matched,
    traces,
    primary_count,
):
    by_run = defaultdict(list)
    for r in tracking:
        by_run[r["run"]].append(r)
    truth = defaultdict(dict)
    for r in accuracy:
        if r["stage"] == "final":
            truth[r["run"]][r["sample"]] = r["truth_distance"]
    zeros = defaultdict(Counter)
    routes = Counter()
    support = Counter()
    changes = defaultdict(Counter)
    pairs = Counter()
    truth_deltas = defaultdict(list)
    sizes = defaultdict(list)
    moved = defaultdict(list)
    # Run-local trace codes use different labels. Reindex onto shared coordinates.
    import numpy as np

    codes = {
        f: i
        for i, f in enumerate(
            sorted({f for x in full for row in x.values() for f in row}), 1
        )
    }
    translation = {
        run: np.array([codes.get(f, 0) for f in traces[run][0]], dtype=np.int32)
        for run in ids
        if run in traces
    }

    def assigned(run, sample):
        return translation[run][np.abs(np.asarray(traces[run][1][sample]))]

    original = {}
    for run in ids:
        for r in by_run[run]:
            original.setdefault((run, r["sample"]), r["reads_in"])
    for step, i, j in matched:
        kind = "method" if configs[i][step][0] != configs[j][step][0] else "parameter"
        for s in names:
            x, y = full[i][s], full[j][s]
            nx, ny = sum(x.values()), sum(y.values())
            if nx and ny:
                tv = 50 * sum(
                    abs(x.get(f, 0) / nx - y.get(f, 0) / ny)
                    for f in x.keys() | y.keys()
                )
                sizes[step, kind].append(((nx + ny) / 2, tv, len(x.keys() ^ y.keys())))
                if ids[i] in translation and ids[j] in translation:
                    a, b = assigned(ids[i], s), assigned(ids[j], s)
                    if len(a) != len(b):
                        raise ValueError("Mismatched fragment sets")
                    moved[step, kind].append(
                        100 * float(np.mean((a > 0) & (b > 0) & (a != b)))
                    )
        for a, b in ((i, j), (j, i)):
            key = (step, configs[a][step], configs[b][step])
            for s in names:
                x, y = full[a][s], full[b][s]
                if not x or not y:
                    continue
                if s in truth[ids[a]] and s in truth[ids[b]]:
                    truth_deltas[key].append(truth[ids[b]][s] - truth[ids[a]][s])
                pairs[key] += 1
                delta = changes[key]
                delta.update(x)
                delta.subtract(y)
                missing = {f: n for f, n in x.items() if not y.get(f)}
                support[key] += sum(n >= 10 for n in x.values())
                for f, paths in trace_zero(
                    traces, ids[a], ids[b], s, missing, step
                ).items():
                    fates = Counter()
                    for (fate, target), n in paths.items():
                        fates[fate] += n
                        routes[key, s, f, fate, target] += n
                    if x[f] >= 10:
                        reason = next(iter(fates)) if len(fates) == 1 else "mixed"
                        zeros[key][s, f, reason] += 1
    for (step, kind), data in sizes.items():
        kept, movement, taxa = map(fmean, zip(*data))
        out["matched_magnitudes"].append(
            dict(
                dataset=d,
                step=step,
                component=kind,
                mean_reads_kept=kept,
                reads_moved_pct=fmean(moved[step, kind]) if moved[step, kind] else "",
                composition_moved_pct=movement,
                detections_changed=taxa,
                matched_samples=len(data),
            )
        )
    for ((step, a, b), sample, f, fate, target), n in routes.items():
        out["read_fates"].append(
            dict(
                dataset=d,
                step=step,
                option_a=option_text(a),
                option_b=option_text(b),
                sample=sample,
                feature=f,
                fate=fate,
                destination=target,
                reads=n,
            )
        )
    for key, delta in changes.items():
        step, a, b = key
        for f, n in sorted(delta.items(), key=lambda t: (-t[1], t[0])):
            if n > 0:
                out["feature_losses"].append(
                    dict(
                        dataset=d,
                        step=step,
                        option_a=option_text(a),
                        option_b=option_text(b),
                        feature=f,
                        mean_decrease=n / pairs[key],
                        matched_samples=pairs[key],
                    )
                )
    for (step, a, b), values in truth_deltas.items():
        out["truth_changes"].append(
            dict(
                dataset=d,
                step=step,
                option_a=option_text(a),
                option_b=option_text(b),
                mean_error_change=fmean(values),
                matched_samples=len(values),
            )
        )
    for key, n in support.items():
        step, a, b = key
        base = dict(
            dataset=d, step=step, present_in=option_text(a), zero_in=option_text(b)
        )
        lost = sum(zeros[key].values())
        reasons = Counter()
        for (_, _, reason), count in zeros[key].items():
            reasons[reason] += count
        base.update(
            {
                reason: reasons[reason]
                for reason in (
                    "merged",
                    "removed",
                    "reassigned",
                    "unassigned",
                    "mixed",
                    "unknown",
                )
            }
        )
        out["zero_rates"].append(
            dict(**base, events=lost, opportunities=n, percent=100 * lost / n)
        )
        for (s, f, reason), count in sorted(zeros[key].items()):
            out["processing_zeros"].append(
                dict(
                    dataset=d,
                    step=step,
                    present_in=option_text(a),
                    zero_in=option_text(b),
                    sample=s,
                    feature=f,
                    reason=reason,
                    events=count,
                )
            )
    # Option averages describe only the estimation sample.
    configs = configs[:primary_count]
    for step in sorted(configs[0]):
        options = sorted({c[step] for c in configs})
        if len(options) < 2:
            continue
        for level in options:
            indices = [i for i, c in enumerate(configs) if c[step] == level]
            base = dict(dataset=d, step=step, method=level[0], setting=level[1])
            profiles = [full[i][s] for i in indices for s in names]
            richness = [len(x) for x in profiles]
            denominators = [original.get((ids[i], s)) for i in indices for s in names]
            errors = [e for i in indices for e in truth[ids[i]].values()]
            out["option_metrics"].append(
                dict(
                    **base,
                    pipelines=len(indices),
                    assigned=fmean(sum(x.values()) for x in profiles),
                    kept_pct=100
                    * sum(sum(x.values()) for x in profiles)
                    / sum(denominators)
                    if all(denominators)
                    else "",
                    detected=fmean(richness),
                    zeros=len(features) - fmean(richness),
                    truth_distance=fmean(errors) if errors else "",
                    truth_observations=len(errors),
                )
            )
            losses = defaultdict(list)
            for i in indices:
                for r in by_run[ids[i]]:
                    if r["reads_in"] and r["sample"] in names:
                        losses[r["step"], r["sample"]].append(
                            100 * r["lost"] / r["reads_in"]
                        )
            grouped = defaultdict(list)
            for (stage, s), values in sorted(losses.items()):
                group = groups.get((d, s), "")
                out["sample_losses"].append(
                    dict(
                        **base,
                        stage=stage,
                        sample=s,
                        group=group,
                        mean_lost_pct=fmean(values),
                        pipelines=len(values),
                    )
                )
                if group:
                    grouped[stage, group].append(fmean(values))
            for stage in sorted({k for k, g in grouped}):
                rates = {g: fmean(v) for (k, g), v in grouped.items() if k == stage}
                if len(rates) > 1:
                    lo, hi = min(rates, key=rates.get), max(rates, key=rates.get)
                    out["loss_gaps"].append(
                        dict(
                            **base,
                            stage=stage,
                            largest_loss_group=hi if rates[hi] > rates[lo] else "",
                            smallest_loss_group=lo if rates[hi] > rates[lo] else "",
                            gap_points=rates[hi] - rates[lo],
                        )
                    )
            for (stage, group), values in sorted(grouped.items()):
                out["group_losses"].append(
                    dict(
                        **base,
                        stage=stage,
                        group=group,
                        samples=len(values),
                        mean_lost_pct=fmean(values),
                    )
                )


def profiles(d, ids, full, features, groups, sections, out, case):
    """Keep all full-run features. A failed test never implies nondetection."""
    results = {
        (r["run"], r["feature"]): r
        for r in sections.get("pipeline_effects", [])
        if r["dataset"] == d and r["role"] == "choice"
    }
    seen = defaultdict(dict)
    totals = []
    for run, counts in zip(ids, full):
        total = Counter()
        by_group = defaultdict(Counter)
        for sample, row in counts.items():
            total.update(row)
            group = groups.get((d, sample))
            if group:
                by_group[group].update(row)
        for group, totals_in_group in by_group.items():
            for f, count in totals_in_group.items():
                if count >= 10:
                    seen[group].setdefault(f, (run, count))
        totals.append((total, by_group))
    for run, (total, by_group) in zip(ids, totals):
        for f in features:
            result = results.get((run, f), {})
            effect = result.get("mean_log2_effect", "")
            q = result.get("p_adj_bh", "")
            state = (
                "not detected"
                if not total[f]
                else "detected"
                if not case
                else "test unavailable"
                if q == ""
                else "significant"
                if q < 0.05
                else "not significant"
            )
            flags = [g for g, row in by_group.items() if not row[f] and f in seen[g]]
            flag = ", ".join(flags)
            if result:
                result["zero_group"] = flag
            if flags:
                out["group_zeros"].append(
                    dict(
                        dataset=d,
                        feature=f,
                        run=run,
                        zero_group=flag,
                        present_elsewhere=", ".join(seen[g][f][0] for g in flags),
                        supporting_reads=", ".join(str(seen[g][f][1]) for g in flags),
                        state=state,
                        log2_effect=effect,
                        q=q,
                    )
                )
            out["taxon_profiles"].append(
                dict(
                    dataset=d,
                    feature=f,
                    run=run,
                    reads=total[f],
                    state=state,
                    zero_group=flag,
                    log2_effect=effect,
                    q=q,
                )
            )


def findings(
    folder,
    d,
    ids,
    controls,
    configs,
    basis,
    leave,
    matched,
    matrices,
    opts,
    sections,
    out,
    warnings,
    features,
    comparison_ids,
    comparison_configs,
):
    import numpy as np

    from . import stability

    lookup = defaultdict(dict)
    for r in sections["pipeline_effects"]:
        if r["dataset"] == d and (v := stability.classification(r)) is not None:
            lookup[r["run"]][r["feature"]] = v

    def fits_for(runs):
        fits = []
        for run in runs:
            present = {
                f
                for counts in matrices[run]["final"].values()
                for f, n in counts.items()
                if n and f not in spread.RESERVED
            }
            fits.append(
                {
                    **lookup[run],
                    **{f: (None, None) for f in features if f not in present},
                }
            )
        return fits

    fits = fits_for(ids)
    halves = [fits_for(h) for h in controls]
    estimation_ids = set(ids)
    significant = sorted(
        {
            r["feature"]
            for r in sections["pipeline_effects"]
            if r["dataset"] == d
            and r["role"] == "choice"
            and r["run"] in estimation_ids
            and r["p_adj_bh"] != ""
            and r["p_adj_bh"] < 0.05
        }
    )
    # Keep one-step changes for discoveries in either compared run, including extras.
    compared = fits + fits_for(comparison_ids[len(ids) :])
    out["finding_changes"].extend(
        r
        for r in stability.finding_changes(
            d, comparison_ids, comparison_configs, compared, matched, halves
        )
        if r["call_a"] in (-1, 1) or r["call_b"] in (-1, 1)
    )
    common = sorted(set.intersection(*(set(lookup[i]) for i in ids)))
    out["finding_coverage"].append(
        dict(
            dataset=d,
            common_features=len(common),
            share_features=len(significant),
            detection_features=len(features),
            tested_union=len(set.union(*(set(lookup[i]) for i in ids))),
            pipelines=len(ids),
            significant_features=len(significant),
            unavailable=sum(len(set(significant) - r.keys()) for r in fits),
        )
    )

    def encode(rows, metric, panel):
        if rows is None or not all(set(panel) <= row.keys() for row in rows):
            return None
        if metric == "effects":
            if any(row[f][0] is None for row in rows for f in panel):
                return None
            return np.array([[row[f][0] for f in panel] for row in rows], float)[
                :, :, None
            ]
        # Equal squared distance for every change between nominal states.
        codes = [
            [0 if row[f][1] is None else 1 + int(bool(row[f][1])) for f in panel]
            for row in rows
        ]
        return np.eye(3)[codes] / math.sqrt(2)

    def gram(y):
        z = (y - y[:1]).reshape(len(ids), -1)
        return z @ z.T

    panels = {"effects": common}
    if significant:
        panels["findings"] = significant
    else:
        warnings.append(
            f"{d} · No feature reached BH-adjusted p below 0.05 in an estimation pipeline. No findings share was calculated. See detection for changes in presence."
        )
    required = sorted(set(common) | set(significant))
    draws = defaultdict(list)
    if opts["finding_draws"] and required:
        for i, (covered, trial) in enumerate(
            stability.finding_resamples(
                folder,
                d,
                ids,
                matrices,
                required,
                opts,
                include_absent=bool(significant),
            ),
            1,
        ):
            status = {"effects": "unavailable", "findings": "no significant features"}
            for metric, panel in panels.items():
                y = encode(trial, metric, panel) if panel else None
                status[metric] = "refitted" if y is not None else "unavailable"
                draws[metric].append(gram(y) if y is not None else None)
            out["finding_bootstrap"].append(
                dict(
                    dataset=d,
                    draw=i,
                    required=len(required),
                    present_in_all=covered,
                    **status,
                )
            )
    elif not opts["finding_draws"] and required:
        warnings.append(
            f"{d} · ALDEx3 sensitivity ranges need --finding-draws to refit ALDEx3 on resampled biological units."
        )
    for metric, panel in panels.items():
        y = encode(fits, metric, panel) if panel else None
        if y is None:
            warnings.append(
                f"{d} · {metric} shares unavailable. Some detected features lack valid tests or there is no common effect panel."
            )
            continue
        noise = None
        if halves:
            a, b = (encode(h, metric, panel) for h in halves)
            if a is not None and b is not None:
                noise = (a - b) / math.sqrt(2)
        if noise is None:
            warnings.append(f"{d} · {metric} split estimate unavailable on this panel.")
        obs = [("contrast", gram(y), gram(noise) if noise is not None else None, 1)]
        partition(
            d,
            metric,
            configs,
            basis,
            leave,
            obs,
            opts["seed"],
            opts["draws"],
            out,
            warnings,
            draws[metric],
        )
        for j, f in enumerate(panel):
            z = y[:, j]
            if np.all(z == z[0]):
                continue
            energy = spread.chance_adjusted(
                configs, basis, spread.joint_energy(z @ z.T, basis)
            )
            out["feature_findings"].append(
                dict(
                    dataset=d,
                    feature=f,
                    outcome=metric,
                    top_step=spread.leader(basis, energy),
                    variance=float(sum(energy)),
                    half_depth_variance=float(noise[:, j].var(axis=0).sum())
                    if noise is not None
                    else "",
                )
            )


def analyze(folder, design, matrices, blocks, opts, sections, depth_only, traces=None):
    configs_by_run = normalize(design, folder)
    for result in sections.get("pipeline_effects", []):
        result["zero_group"] = ""
    out = defaultdict(list)
    warnings = []
    groups = {}
    if folder and (folder / "groups.tsv").exists():
        for r in tables.rows(folder / "groups.tsv", ["dataset", "sample", "group"]):
            key = r["dataset"], r["sample"]
            if key in groups or not r["group"]:
                raise ValueError("A unique group per sample is required")
            groups[key] = r["group"]
    for d in sorted({r["dataset"] for r in design}):
        rows = [r for r in design if r["dataset"] == d]
        linked = {
            (tuple(configs_by_run[r["run"]].items()), r["role"]): r["run"] for r in rows
        }
        planned = [r["run"] for r in rows if r["role"] == "choice"]
        ids = [i for i in planned if matrices.get(i, {}).get("final")]
        if len(ids) < 2:
            warnings.append(f"{d} · Fewer than two usable pipelines.")
            continue
        if len(ids) > 4096:
            raise ValueError(
                "Joint analysis supports at most 4096 complete pipelines per dataset"
            )
        configs = [configs_by_run[i] for i in ids]
        names = sorted(matrices[ids[0]]["final"])
        if any(set(matrices[i]["final"]) != set(names) for i in ids):
            raise ValueError(
                "Joint comparisons require identical sample IDs in every full pipeline"
            )
        if len(ids) != len(planned):
            warnings.append(
                f"{d} · {len(planned) - len(ids)} failed pipelines omitted. Attribution covers observed choices only."
            )
        controls = [
            [linked.get((tuple(c.items()), role)) for c in configs]
            for role in ("half1", "half2")
        ]
        if not all(
            set(matrices.get(i, {}).get("final", {})) == set(names)
            for h in controls
            for i in h
        ):
            controls = []
            warnings.append(
                f"{d} · Missing or mismatched halves. Noise is unavailable."
            )

        def clean(i):
            return {
                s: {f: v for f, v in counts.items() if v and f not in spread.RESERVED}
                for s, counts in matrices[i]["final"].items()
            }

        full = [clean(i) for i in ids]
        split = [[clean(i) for i in h] for h in controls]
        features = sorted({f for x in full for counts in x.values() for f in counts})
        if d in depth_only:
            warnings.append(
                f"{d} · Incompatible coordinates. Only depth is partitioned."
            )
        for run, c, x in zip(ids, configs, full):
            for s in names:
                out["pipeline_detection"].append(
                    dict(
                        dataset=d,
                        run=run,
                        sample=s,
                        assigned=sum(x[s].values()),
                        detected=len(x[s]) if d not in depth_only else "",
                        zeros=len(features) - len(x[s]) if d not in depth_only else "",
                    )
                )
            for step, level in c.items():
                out["pipeline_options"].append(
                    dict(
                        dataset=d, run=run, step=step, method=level[0], setting=level[1]
                    )
                )
        if split:
            for j, run in enumerate(ids):
                n = min(sum(h[j][s].values()) for h in split for s in names)
                out["split_depth"].append(
                    dict(
                        dataset=d,
                        run=run,
                        min_half_depth=n,
                        low=n < spread.LOW_HALF_DEPTH,
                    )
                )
            count = sum(r["low"] for r in out["split_depth"] if r["dataset"] == d)
            if count:
                warnings.append(
                    f"{d} · {count} pipelines have a sample half below {spread.LOW_HALF_DEPTH} assigned counts."
                )
        extra = [
            r["run"]
            for r in rows
            if r["role"] == "matched" and matrices.get(r["run"], {}).get("final")
        ]
        if any(set(matrices[run]["final"]) != set(names) for run in extra):
            raise ValueError(
                "Matched comparisons require the same sample IDs as the estimation grid"
            )
        comparison_ids = ids + extra
        comparison_configs = [configs_by_run[i] for i in comparison_ids]
        matched = [
            (step, i, j) for step, i, j in contrasts(comparison_configs) if i < len(ids)
        ]
        linked_extras = {j for _, _, j in matched if j >= len(ids)}
        if len(linked_extras) != len(extra):
            warnings.append(
                f"{d} · Some extra runs have no usable one-step match. They are excluded from the comparisons."
            )
        for step, i, j in matched:
            out["matched_pairs"].append(
                dict(
                    dataset=d,
                    step=step,
                    run_a=comparison_ids[i],
                    run_b=comparison_ids[j],
                    extra=j >= len(ids),
                    option_a=option_text(comparison_configs[i][step]),
                    option_b=option_text(comparison_configs[j][step]),
                )
            )
        if d not in depth_only:
            profiles(d, ids, full, features, groups, sections, out, opts["case"])
            diagnostics(
                d,
                comparison_ids,
                comparison_configs,
                full + [clean(i) for i in extra],
                features,
                names,
                groups,
                sections["step_reads"],
                sections["truth_comparison"],
                out,
                matched,
                traces or {},
                len(ids),
            )
        size = math.prod(len({c[k] for c in configs}) for k in configs[0])
        if not matched:
            warnings.append(
                f"{d} · No pair differs in only one option. Zero and finding changes cannot be assigned to a step."
            )
        out["grid"].append(
            dict(
                dataset=d,
                pipelines=len(ids),
                planned=len(planned),
                matched_runs=len(extra),
                extra_pairs=sum(j >= len(ids) for _, _, j in matched),
                observed_product=size,
                samples=len(names),
                features=len(features) if d not in depth_only else "",
                matched_pairs=len(matched),
            )
        )
        if size != len(ids):
            warnings.append(
                f"{d} · Incomplete or constrained grid. The combination remainder also reflects incomplete coverage."
            )
        basis = spread.joint_basis(configs)
        if basis is None:
            warnings.append(
                f"{d} · Confounded grid. Cannot isolate steps. Add independent combinations before ranking."
            )
            continue
        if basis[3] == len(ids) - 1:
            warnings.append(
                f"{d} · Saturated grid. No residual degrees of freedom to estimate combinations separately."
            )
        units = {s: blocks.get((d, s), s) for s in names}
        sizes = Counter(units.values())
        leave = list(omissions(configs))
        for metric in (
            ("depth",)
            if d in depth_only
            else ("counts", "composition", "depth", "richness", "zeros", "detection")
        ):

            def observations():
                for s in names:
                    raw = [x[s] for x in full]
                    halves = [[x[s] for x in h] for h in split]
                    universe = (
                        features
                        if metric == "zeros"
                        else sorted(
                            {f for r in raw for f in r}
                            | {f for h in halves for r in h for f in r}
                        )
                    )
                    a, b = sample_grams(raw, universe, halves, metric)
                    yield units[s], a, b, 1 / len(sizes) / sizes[units[s]]

            partition(
                d,
                metric,
                configs,
                basis,
                leave,
                observations(),
                opts["seed"],
                opts["draws"],
                out,
                warnings,
            )
        if opts["case"] and d not in depth_only:
            findings(
                folder,
                d,
                ids,
                controls,
                configs,
                basis,
                leave,
                matched,
                matrices,
                opts,
                sections,
                out,
                warnings,
                features,
                comparison_ids,
                comparison_configs,
            )
    magnitudes = {
        (r["dataset"], r["step"], r["component"]): r for r in out["matched_magnitudes"]
    }
    for name, rows in out.items():
        if name.startswith("shares_"):
            for row in rows:
                values = magnitudes.get(
                    (row["dataset"], row["step"], row["component"]), {}
                )
                for field in (
                    "mean_reads_kept",
                    "reads_moved_pct",
                    "composition_moved_pct",
                    "detections_changed",
                    "matched_samples",
                ):
                    row[field] = values.get(field, "")
    return dict(out), warnings


def report_profiles(sections):
    """Keep an index of priority features and bound the per-pipeline detail."""
    profiles = sections.get("taxon_profiles", [])
    stats = defaultdict(dict)
    hits = Counter()
    for r in profiles:
        d, f, n = r["dataset"], r["feature"], r["reads"]
        # Min, max, detected, significant, group-zero, total pipelines.
        v = stats[d].setdefault(f, [n, n, 0, 0, 0, 0])
        v[0], v[1] = min(n, v[0]), max(n, v[1])
        v[2] += n > 0
        v[3] += r["state"] == "significant"
        v[4] += bool(r["zero_group"])
        v[5] += 1
        if r["state"] == "significant":
            hits[d, r["run"]] += 1

    lookup = {}
    for d, features in stats.items():

        def change(f):
            v = features[f]
            return (v[0] - v[1], f)

        priority = {f for f, v in features.items() if v[3] or v[4]}
        priority.update(sorted(features, key=change)[:50])
        ordered = sorted(
            priority,
            key=lambda f: (-features[f][3], -features[f][4], change(f)),
        )
        budget = 24000
        lookup[d] = {}
        for f in ordered:
            v = features[f]
            full = v[5] <= budget
            lookup[d][f] = [[] if full else None, [], v, Counter(), False]
            if full:
                budget -= v[5]
    for r in profiles:
        entry = lookup[r["dataset"]].get(r["feature"])
        if entry and entry[0] is not None:
            entry[0].append(
                [
                    r[k]
                    for k in ("run", "reads", "state", "zero_group", "log2_effect", "q")
                ]
            )

    # Bound route examples separately. Record complete totals before truncation.
    limits = {
        d: min(300, 10000 // max(1, sum(v[0] is not None for v in items.values())))
        for d, items in lookup.items()
    }
    for r in sections.get("read_fates", []):
        entry = lookup.get(r["dataset"], {}).get(r["feature"])
        if entry is None or entry[0] is None:
            continue
        entry[3][r["fate"]] += r["reads"]
        if len(entry[1]) < limits[r["dataset"]]:
            entry[1].append(
                [
                    r[k]
                    for k in (
                        "step",
                        "option_a",
                        "option_b",
                        "sample",
                        "fate",
                        "destination",
                        "reads",
                    )
                ]
            )
        else:
            entry[4] = True

    tested = [
        dict(dataset=r["dataset"], run=r["run"], hits=hits[r["dataset"], r["run"]])
        for r in sections.get("conclusion_runs", [])
        if r["role"] == "choice" and r["status"] == "tested"
    ]
    return {d: list(features.items()) for d, features in lookup.items()}, tested


def report(root, summary, opts, sections):
    from . import reports

    summary["pipelines"] = sum(r["role"] == "choice" for r in sections["design"])
    summary["matched_runs"] = sum(r["role"] == "matched" for r in sections["design"])
    detail = {"datasets": sorted({r["dataset"] for r in sections["design"]})}
    detail["taxa"], detail["finding_counts"] = report_profiles(sections)
    previews = []
    for name, rows in sections.items():
        if not isinstance(rows, list) or not rows:
            continue
        previews.append(
            dict(name=name, total=len(rows), columns=len(rows[0]), rows=rows[:10])
        )
        if name.startswith("shares_") or name in (
            "workflow_shares",
            "workflow_levels",
            "workflow_status",
            "workflow_distances",
            "workflow_omissions",
            "joint_summary",
            "interactions",
            "grid",
            "pipeline_options",
            "loss_gaps",
            "truth_changes",
            "sampling",
            "option_metrics",
            "zero_rates",
            "option_influence",
            "group_losses",
            "finding_coverage",
        ):
            detail[name] = rows
        elif name in (
            "feature_losses",
            "matched_pairs",
            "group_zeros",
            "finding_bootstrap",
            "processing_zeros",
            "finding_changes",
            "feature_findings",
            "sample_losses",
            "conclusions",
            "split_depth",
            "run_status",
            "conclusion_runs",
        ):
            data = defaultdict(list)
            for row in rows:
                data[row.get("dataset", "")].append(row)
            if name == "group_zeros":
                for items in data.values():
                    items.sort(key=lambda r: r["state"] != "significant")
            key = {
                "feature_losses": "mean_decrease",
                "processing_zeros": "events",
                "feature_findings": "variance",
            }.get(name)
            detail[name] = [
                r
                for items in data.values()
                for r in (sorted(items, key=lambda x: -x[key]) if key else items)[:100]
            ]
    if opts.get("workflows"):
        depth = defaultdict(list)
        for sample in sections["sample_metrics"]:
            if sample["stage"] == "final":
                depth[sample["run"]].append(sample["depth"])
        detail["runs"] = [
            dict(
                assigned=fmean(depth[r["run"]]) if depth[r["run"]] else "",
                dataset=r["dataset"],
                run=r["run"],
                workflow=r["workflow"],
                role=r["role"],
                baseline=r.get("baseline", False),
                reason_for_choice=r.get("reason", ""),
                configuration=r["configuration"],
                **{k: v for k, v in status.items() if k != "run"},
            )
            for r, status in zip(sections["design"], sections["run_status"])
        ]
        if "genus_status" in sections:
            coverage = defaultdict(list)
            for r in sections["genus_coverage"]:
                coverage[r["run"]].append(r)
            for dataset in list(detail["datasets"]):
                detail["datasets"].append(dataset + " · genus")
            for run, status in zip(list(detail["runs"]), sections["genus_status"]):
                samples = coverage[run["run"]]
                detail["runs"].append(
                    {
                        **run,
                        **status,
                        "dataset": run["dataset"] + " · genus",
                        "assigned": fmean(r["depth"] for r in samples)
                        if samples
                        else "",
                        "unclassified": sum(r["unassigned"] or 0 for r in samples),
                    }
                )
        detail["stable"] = [
            r
            for r in sections.get("conclusions", [])
            if r["conclusion"] == "Direction and BH significance retained"
        ]
        return reports.save(
            root,
            "joint",
            "Which workflow choices changed the result?",
            summary,
            {},
            [
                "Each workflow has equal weight. Within a workflow each main configuration has equal weight. Biological blocks have equal weight, with samples averaged within blocks.",
                "Between compares workflow means. Within averages the workflow variances. Each setting share uses its own workflow variance as denominator. Interactions are the remainder after the individual settings. A dash means zero total spread.",
                "These are descriptive shares on the predeclared grid. They do not establish accuracy or sampling uncertainty. Only workflows with complete main grids enter each split. Stress runs never enter the primary comparison.",
                "Matched size is the mean absolute change between otherwise identical settings. Count distance sums absolute differences. Composition uses half their sum on proportions. Split noise is shown in percentage points of total variance, never subtracted. Detection, richness, zeros and findings use half-depth diagnostics.",
                "Shared sequence coordinates can collapse distinct variants and OTU membership can differ from ASV identity. Inspect native_counts.tsv, feature_map.tsv and shared_regions.tsv before interpreting differences.",
                "Finding states compare significance, nonsignificance and nondetection for features significant in at least one main run. Stable findings require consistent direction and BH-adjusted p below 0.05 in every main pipeline.",
            ],
            opts,
            previews=previews,
            plot=detail,
        )
    return reports.save(
        root,
        "joint",
        "Which processing choices changed the result?",
        summary,
        {},
        [
            "Only estimation pipelines enter shares, each with equal weight. Extra matched runs contribute only to one-step comparisons. Method and nested setting contrasts are orthogonalized symmetrically. The remainder includes nonadditivity, unresolved variation and any chance adjustment.",
            "Missing bars indicate zero total variation or insufficient support. Noise is the split-difference contribution divided by observed total variation. It is not subtracted and may exceed 100%. Detection and finding controls are half-depth diagnostics.",
            "For incomplete grids we subtract the estimated chance contribution of each main effect using residual variance per degree of freedom. Shares removed from main effects go to the remainder. This approximation assumes exchangeable residuals. Saturated grids cannot be corrected.",
            "Sensitivity to these pipelines shows the central resampling range. It is not calibrated for full-grid coverage. Partial grids vary pipeline weights as well as biological units. At least six units and 20 usable draws are required. ALDEx3 ranges need --finding-draws refits.",
            "Finding shares use features significant in at least one estimation pipeline. The same panel is used for the halves and resamples. All features remain in detection. The states significant, not significant and undetected have equal distances. Failed tests have no state. Effect sizes require common numerical estimates. A missing group can inflate an estimated effect without proving it is spurious.",
            "A processing zero is absent in one nonempty library but has at least 10 counts with one other choice changed. This does not prove biological absence or a processing error.",
            "Option averages describe observed pipelines. Truth distance is total variation of assigned proportions against supplied truth. Changing database coverage can change assignment without changing the specimen.",
        ],
        opts,
        previews=previews,
        plot=detail,
    )
