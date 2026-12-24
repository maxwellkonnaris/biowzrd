"""Build a one-step or joint plan without launching external workflows."""

import json
import math
import random
from collections import defaultdict

from . import reads, reports, tables, tools
from .sensitivity import catalog


def configurations(options, compatible, seed, limit):
    """Draw without replacement, then balance each factor independently."""
    if not 2 <= limit <= 4096:
        raise ValueError("Choose --max-pipelines between 2 and 4096")
    size = math.prod(map(len, options.values()))
    if size > 2**63 - 1:
        raise ValueError("Reduce the number of grid options")
    rng = random.Random(seed)
    widths = list(map(len, options.values()))
    strides = [math.prod(widths[:k]) for k in range(len(widths))]

    def decode(i):
        return {k: v[(i // s) % len(v)] for (k, v), s in zip(options.items(), strides)}

    # A lazy shuffle permits large products with compatibility constraints.
    picked = {}
    moved = {}
    for i in range(min(size, 250000)):
        j = rng.randrange(i, size)
        index = moved.get(j, j)
        moved[j] = moved.pop(i, i)
        plan = decode(index)
        if compatible(plan):
            if len(picked) == limit:
                break
            picked[index] = plan
    else:
        if size > 250000:
            raise ValueError(
                "Too many incompatible configurations. Simplify choices or lower --max-pipelines."
            )
        if len(picked) < 2:
            raise ValueError("At least two compatible pipelines are required")
        return [picked[i] for i in sorted(picked)]

    # Swap one coordinate at a time. Other margins stay fixed. No pair scores.
    for width, stride in zip(widths, strides):
        if width < 2:
            continue
        groups = defaultdict(list)
        for i in picked:
            groups[(i // stride) % width].append(i)
        for indices in groups.values():
            rng.shuffle(indices)
        levels = list(range(width))
        rng.shuffle(levels)
        for _ in range(limit):
            levels.sort(key=lambda v: len(groups[v]))
            changed = False
            for hi in reversed(levels):
                if len(groups[hi]) - len(groups[levels[0]]) <= 1:
                    break
                for lo in levels:
                    if len(groups[hi]) - len(groups[lo]) <= 1:
                        break
                    for i in groups[hi]:
                        j = i + (lo - hi) * stride
                        if j not in picked and compatible(plan := decode(j)):
                            picked.pop(i)
                            picked[j] = plan
                            groups[hi].remove(i)
                            groups[lo].append(j)
                            changed = True
                            break
                    if changed:
                        break
                if changed:
                    break
            if not changed:
                break
    return [picked[i] for i in sorted(picked)]


def joint_runs(options, compatible, seed, limit, matched_runs):
    """Freeze the estimation sample before choosing any extra comparisons."""
    if not 0 <= matched_runs <= 4096:
        raise ValueError("Choose --matched-runs between 0 and 4096")
    grid = configurations(options, compatible, seed, limit)
    for i, config in enumerate(grid, 1):
        for role in ("choice", "half1", "half2"):
            yield i, config, role
    if (
        not matched_runs
        or len(grid) < limit
        or math.prod(map(len, options.values())) == len(grid)
    ):
        return
    rng = random.Random(f"{seed}:matched")

    def key(config):
        return tuple(v["id"] if isinstance(v, dict) else v for v in config.values())

    used = {key(c) for c in grid}

    def alternatives(step):
        levels = list(options[step])
        for base in rng.sample(grid, len(grid)):
            rng.shuffle(levels)
            for value in levels:
                candidate = {**base, step: value}
                if key(candidate) not in used and compatible(candidate):
                    yield candidate

    # Rotate across steps, always matching one of the original pipelines.
    steps = [s for s, v in options.items() if len(v) > 1]
    rng.shuffle(steps)
    queue = [alternatives(s) for s in steps]
    while queue and len(used) - len(grid) < matched_runs:
        candidates = queue.pop(0)
        candidate = next(candidates, None)
        if candidate is not None:
            used.add(key(candidate))
            yield len(used), candidate, "matched"
            queue.append(candidates)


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
    matched_runs=20,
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
    settings.update(joint=joint, max_pipelines=max_pipelines, matched_runs=matched_runs)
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
            for i, config, role in joint_runs(
                options, compatible, seed, max_pipelines, matched_runs
            ):
                rows.append(
                    dict(
                        run=f"R{len(rows) + 1:06d}",
                        dataset=dataset,
                        background=str(i),
                        step="joint",
                        tool="pipeline",
                        setting=str(i),
                        role=role,
                        reason="One-step comparison only"
                        if role == "matched"
                        else "Joint preprocessing grid",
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
                "Each estimation pipeline has two complementary half controls when available. Matched runs are additional full inputs for one-step comparisons only. Import design.tsv with choices.tsv and counts.tsv."
                if joint
                else "Run each configuration on identical inputs. Use independent reruns and complementary random halves for the control roles. Keep failed runs in the manifest.",
            ],
            settings,
        )
