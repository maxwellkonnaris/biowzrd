"""Build a reproducible, one-step-at-a-time plan without launching external workflows."""

import json
import random
from collections import defaultdict

from . import reads, reports, tables, tools
from .sensitivity import catalog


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
        for bg in range(1, backgrounds + 1):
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
                "Run each configuration on identical inputs. Use independent reruns and complementary random halves for the control roles. Keep failed runs in the manifest.",
            ],
            settings,
        )
