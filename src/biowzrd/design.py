"""Build a one-step or joint plan without launching external workflows."""

import json
import math
import random
from collections import Counter, defaultdict

from . import reads, reports, tables, tools
from .sensitivity import catalog


def configurations(options, compatible, seed, limit):
    """Enumerate feasible designs or balance a seeded pool of distinct neighbors."""
    if not 2 <= limit <= 4096:
        raise ValueError("Choose --max-pipelines between 2 and 4096")
    size = math.prod(map(len, options.values()))
    if size > 2**63 - 1:
        raise ValueError("Reduce the number of grid options")
    rng = random.Random(seed)
    plans = {}
    capacity = max(limit + 1, min(8192, max(512, limit * 12)))
    # A lazy Fisher-Yates shuffle avoids materializing a large product.
    moved = {}
    for i in range(min(size, 250000)):
        j = rng.randrange(i, size)
        index = moved.get(j, j)
        moved[j] = moved.pop(i, i)
        value = index
        plan = {}
        for name, levels in options.items():
            value, k = divmod(value, len(levels))
            plan[name] = levels[k]
        if compatible(plan):
            plans[index] = plan
            if len(plans) >= capacity:
                break
    else:
        if size > 250000:
            raise ValueError(
                "Too many incompatible configurations. Simplify choices or lower --max-pipelines."
            )
    if len(plans) < 2:
        raise ValueError("At least two compatible pipelines are required")
    if len(plans) <= limit:
        return [plans[i] for i in sorted(plans)]
    widths = list(map(len, options.values()))
    strides = [math.prod(widths[:k]) for k in range(len(widths))]

    def digits(i):
        return tuple((i // s) % w for w, s in zip(widths, strides))

    # Add nearby alternatives when the product dwarfs the candidate pool.
    if size > capacity:
        for i in list(plans)[: min(limit, 512)]:
            for k, (name, levels) in enumerate(options.items()):
                old = digits(i)[k]
                alt = rng.randrange(len(levels))
                j = i + (alt - old) * strides[k]
                candidate = {**plans[i], name: levels[alt]}
                if j not in plans and compatible(candidate):
                    plans[j] = candidate
    levels = {i: digits(i) for i in plans}
    counts = [Counter() for _ in widths]
    matches = Counter()
    picked = set()

    def neighbors(key):
        return [key[:k] + (-1,) + key[k + 1 :] for k in range(len(widths))]

    from itertools import combinations

    pair_counts = Counter()

    def crossed(key):
        return combinations(enumerate(key), 2)

    coverage = Counter()

    def score(i):
        key = levels[i]
        imbalance = sum(c[v] for c, v in zip(counts, key))
        return (
            imbalance
            + 0.18 * sum(pair_counts[x] for x in crossed(key))
            - 1.1
            * min(
                4,
                sum(
                    matches[x] * (1 + 1.5 / (1 + coverage[k]))
                    for k, x in enumerate(neighbors(key))
                ),
            )
        )

    candidates = list(plans)
    for _ in range(limit):
        pool = candidates if len(candidates) <= 800 else rng.sample(candidates, 800)
        i = min(pool, key=score)
        candidates.remove(i)
        picked.add(i)
        for k, x in enumerate(neighbors(levels[i])):
            coverage[k] += matches[x]
        matches.update(neighbors(levels[i]))
        pair_counts.update(crossed(levels[i]))
        for c, v in zip(counts, levels[i]):
            c[v] += 1
    # Swap only one setting at a time to repair marginal imbalance.
    for k, (width, stride, c) in enumerate(zip(widths, strides, counts)):
        for _ in range(limit):
            lo = min(range(width), key=lambda v: c[v])
            hi = max(range(width), key=lambda v: c[v])
            if c[hi] - c[lo] <= 1:
                break
            swaps = [
                (i, i + (lo - hi) * stride)
                for i in sorted(picked)
                if levels[i][k] == hi
            ]
            feasible = [(i, j) for i, j in swaps if j in plans and j not in picked]
            if not feasible:
                break
            i, j = min(feasible, key=lambda pair: score(pair[1]) - score(pair[0]))
            picked.remove(i)
            picked.add(j)
            matches.subtract(neighbors(levels[i]))
            pair_counts.subtract(crossed(levels[i]))
            pair_counts.update(crossed(levels[j]))
            matches.update(neighbors(levels[j]))
            c[hi] -= 1
            c[lo] += 1
    return [plans[i] for i in sorted(picked)]


def plan(
    output,
    assay="amplicon",
    choices=None,
    backgrounds=10,
    seed=42,
    dataset="Study",
    ampliseq=None,
    primers=None,
    already_trimmed=False,
    profile="docker",
    split_reads=False,
    joint=False,
    max_pipelines=360,
):
    if not 1 <= backgrounds <= 100 or not dataset.strip():
        raise ValueError("Choose 1 to 100 backgrounds and a dataset label")
    menu = [{**row, "tools": ", ".join(row["tools"])} for row in catalog(assay)]
    allowed = {row["step"] for row in menu}
    allowed.add("minimum_count")
    if ampliseq:
        allowed.add("clustering")
    if split_reads and (not ampliseq or len(ampliseq) != 1):
        raise ValueError("--split-reads requires exactly one --ampliseq samplesheet")
    if (primers or already_trimmed) and not ampliseq:
        raise ValueError("Primer flags require --ampliseq")
    sections = {"steps": menu}
    settings = dict(seed=seed, assay=assay, dataset=dataset)
    settings.update(joint=joint, max_pipelines=max_pipelines)
    if joint and not choices:
        raise ValueError("Joint design requires --choices")
    if choices:
        settings["choices_sha256"] = reads.fingerprint(choices)
        options = defaultdict(list)
        source = {}
        for r in tables.rows(choices, ["id", "step", "tool", "setting", "reason"]):
            k = r["id"]
            if r["step"] not in allowed:
                raise ValueError(
                    f"Unknown step {r['step']}. Choose from {', '.join(sorted(allowed))}"
                )
            if (
                not all(
                    r[f].strip() for f in ("id", "step", "tool", "setting", "reason")
                )
                or k in source
                or r["step"] not in allowed
            ):
                raise ValueError(
                    "Provide unique choice IDs, valid step names, tools, levels and reasons"
                )
            if any(
                (v["tool"], v["setting"]) == (r["tool"], r["setting"])
                for v in options[r["step"]]
            ):
                raise ValueError("Repeated tool and setting")
            source[k] = r
            options[r["step"]].append(r)
        forbidden = {k: set(r.get("excludes", "").split()) for k, r in source.items()}
        if any(not x <= source.keys() for x in forbidden.values()):
            raise ValueError("Unknown incompatible choice ID")
        if not any(len(v) > 1 for v in options.values()):
            raise ValueError("Supply two or more choices for at least one step")

        def compatible(config):
            ids = {r["id"] for r in config.values()}
            return not any(forbidden[k] & ids for k in ids)

        rng = random.Random(seed)
        rows = []
        skipped = []
        if joint:
            grid = configurations(options, compatible, seed, max_pipelines)
            for i, config in enumerate(grid, 1):
                for role in ("choice", "half1", "half2"):
                    rows.append(
                        dict(
                            run=f"R{len(rows) + 1:06d}",
                            dataset=dataset,
                            background=str(i),
                            step="joint",
                            tool="pipeline",
                            setting=str(i),
                            role=role,
                            reason="Joint preprocessing grid",
                            configuration=json.dumps(
                                {k: v["id"] for k, v in config.items()}, sort_keys=True
                            ),
                        )
                    )
        for bg in range(1, 1 if joint else backgrounds + 1):
            for _ in range(1000):
                base = {k: rng.choice(v) for k, v in options.items()}
                if compatible(base):
                    break
            else:
                raise ValueError("No compatible background found after 1000 attempts")
            for step, variants in options.items():
                if len(variants) < 2:
                    continue
                viable = [r for r in variants if compatible({**base, step: r})]
                for r in variants:
                    if r not in viable or len(viable) < 2:
                        skipped.append(
                            dict(
                                background=bg,
                                step=step,
                                id=r["id"],
                                reason="Incompatible or no alternate choice",
                            )
                        )
                if len(viable) < 2:
                    continue
                for role, r in [("choice", r) for r in viable] + [
                    (k, base[step]) for k in ("repeat1", "repeat2", "half1", "half2")
                ]:
                    config = {k: v["id"] for k, v in {**base, step: r}.items()}
                    rows.append(
                        dict(
                            run=f"R{len(rows) + 1:06d}",
                            dataset=dataset,
                            background=bg,
                            step=step,
                            tool=r["tool"],
                            setting=r["setting"],
                            role=role,
                            reason=r["reason"],
                            configuration=json.dumps(config, sort_keys=True),
                        )
                    )
        sections.update(design=rows, choices=list(source.values()), skipped=skipped)
    with tools.workdir(output) as root:
        if ampliseq:
            from .ampliseq import prepare

            if assay != "amplicon":
                raise ValueError("ampliseq requires the amplicon assay")
            prepare(
                root,
                sections,
                ampliseq,
                primers,
                already_trimmed,
                profile,
                split_reads,
                seed,
            )
        return reports.save(
            root,
            "audit",
            "Processing design",
            dict(
                steps=len(menu),
                planned_runs=len(sections.get("design", [])),
                skipped=len(sections.get("skipped", [])),
            ),
            sections,
            [
                (
                    "Run bash run-ampliseq.sh from the plan folder, then use that folder as sensitivity input. Without independent half sheets, no split estimate is reported."
                    if ampliseq
                    else "Use the design table to run each choice."
                ),
                "This is a plan. No external tool was run. Record a reason for every setting. Combine inseparable choices in one step and encode incompatible ID pairs in excludes.",
                "One full run and two complementary half controls per pipeline when available. Import design.tsv with choices.tsv and counts.tsv."
                if joint
                else "Run each configuration on identical inputs. Use independent reruns and complementary random halves for the control roles. Keep failed runs in the manifest.",
            ],
            settings,
        )
