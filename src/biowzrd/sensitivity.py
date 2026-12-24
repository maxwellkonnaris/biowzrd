"""Step-wise sensitivity experiments and sparse, precomputed study imports."""

import hashlib
import json
import math
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from importlib.resources import files
from pathlib import Path

from . import amplicons, pipelines, reads, reports, spread, tables, tools

ASSAYS = ("amplicon", "shotgun", "bulk", "singlecell", "post")
ROLES = ("choice", "repeat1", "repeat2", "half1", "half2")


def catalog(assay):
    if assay not in ASSAYS:
        raise ValueError("Unknown assay")
    return json.loads(
        files("biowzrd").joinpath(f"assay_{assay}.json").read_text("utf8")
    )


def number(v):
    x = float(v)
    if not math.isfinite(x) or not 0 <= x < 2**53:
        raise ValueError("Expected nonnegative, finite observed counts below 2^53")
    return x


def records(folder, file, columns):
    if folder and (folder / file).is_file():
        for r in tables.rows(folder / file, columns.split()):
            if any(not r[k].strip() for k in columns.split()):
                raise ValueError(f"Missing required value in {file}")
            yield r


def imported(folder, joint=False):
    design = list(records(folder, "design.tsv", "run dataset"))
    for row in design:
        if joint and "workflow" in row:
            for key, value in dict(
                background=row["run"],
                step="joint",
                tool=row["workflow"],
                setting=row["run"],
            ).items():
                row.setdefault(key, value)
        if not all(
            row.get(k, "").strip() for k in ("background", "step", "tool", "setting")
        ):
            raise ValueError("Supply background, step, tool and setting for each run")
    runs = {r["run"]: r for r in design}
    if not design or len(runs) != len(design):
        raise ValueError("Supply a nonempty design.tsv with unique run IDs")
    keys = set()
    backgrounds = {}
    for r in design:
        if joint:
            if r.setdefault("role", "choice") not in (
                ("choice", "stress", "half1", "half2")
                if "workflow" in r
                else (*ROLES, "matched")
            ):
                raise ValueError("Unknown control role")
            if not isinstance(json.loads(r.get("configuration", "null")), dict):
                raise ValueError("Joint design requires a configuration object per row")
            continue
        if "configuration" in r:
            config = json.loads(r["configuration"])
            if not isinstance(config, dict) or r["step"] not in config:
                raise ValueError("Configuration must include the varied step")
            config.pop(r["step"])
            group = r["dataset"], r["background"], r["step"]
            if backgrounds.setdefault(group, config) != config:
                raise ValueError("Only the selected step may vary within a background")
        role = r.setdefault("role", "choice")
        if role not in ROLES:
            raise ValueError("Unknown control role")
        key = (
            r["dataset"],
            r["background"],
            r["step"],
            role,
            r["tool"] if role == "choice" else "",
            r["setting"] if role == "choice" else "",
        )
        if key in keys:
            raise ValueError(
                "Duplicate method setting or control role within a background"
            )
        keys.add(key)
    units = {r.get("units", "counts") for r in design}
    if len(units) != 1 or not units <= {
        "counts",
        "estimated_counts",
        "fragments",
        "UMIs",
    }:
        raise ValueError(
            "Use one consistent count unit. Separate estimates, counts and proportions."
        )
    if (folder / "ampliseq.tsv").is_file() and not (folder / "counts.tsv").is_file():
        from . import ampliseq

        return ampliseq.load(folder, design)
    mappings = {}
    mapped = (folder / "feature_map.tsv").is_file()
    for r in records(folder, "feature_map.tsv", "run feature shared"):
        key = r["run"], r["feature"]
        if key in mappings or r["run"] not in runs:
            raise ValueError("Duplicate mapping or unknown run")
        mappings[key] = r["shared"]
    matrices = {}
    seen = set()
    for r in records(folder, "counts.tsv", "run sample feature count"):
        run, s, f = r["run"], r["sample"], r["feature"]
        stage = r.get("stage", "final")
        coord = (run, stage, s, f)
        if run not in runs or stage not in ("immediate", "final") or coord in seen:
            raise ValueError(f"Unknown or duplicate sparse coordinate {coord}")
        seen.add(coord)
        key = run, f
        target = mappings.setdefault(
            key,
            f if f in spread.RESERVED or not mapped else "Unassigned",
        )
        x = matrices.setdefault(run, {}).setdefault(stage, {}).setdefault(s, Counter())
        x[target] += number(r["count"])
    tracking = []
    for r in records(folder, "step_reads.tsv", "run sample step reads_in reads_out"):
        if r["run"] not in runs:
            raise ValueError("Unknown run in step_reads.tsv")
        a, b = number(r["reads_in"]), number(r["reads_out"])
        if b > a:
            raise ValueError(
                "Reads out exceed reads in. Use consistent fragment units."
            )
        tracking.append(
            dict(
                run=r["run"],
                sample=r["sample"],
                step=r["step"],
                reads_in=a,
                reads_out=b,
                lost=a - b,
            )
        )
    statuses = {}
    for r in records(folder, "run_status.tsv", "run status"):
        run = r["run"]
        if (
            run not in runs
            or run in statuses
            or r["status"] not in ("finished", "empty", "failed")
        ):
            raise ValueError("Invalid run status")
        if r["status"] == "failed":
            matrices.pop(run, None)
            statuses[run] = r.get("reason") or "Upstream failure"
        else:
            statuses[run] = ""
    for r in design:
        name = r["run"]
        if not matrices.get(name, {}).get("final"):
            matrices.pop(name, None)
    return design, matrices, tracking, mappings, statuses


def sequence_datasets(design, mappings):
    """Detect heterogeneous DNA coordinates separately for each imported study."""
    datasets = {r["run"]: r["dataset"] for r in design}
    lengths = defaultdict(set)
    others = set()
    for run, feature in mappings:
        if feature in spread.RESERVED:
            continue
        dataset = datasets[run]
        if re.fullmatch(
            "[ACGTN]+" if len(feature) < 50 else "[ACGTRYSWKMBDHVN]+", feature, re.I
        ):
            lengths[dataset].add(len(feature))
        else:
            others.add(dataset)
    selected = {d for d, sizes in lengths.items() if len(sizes) > 1}
    for d in selected & others:
        if max(lengths[d]) >= 50:
            raise ValueError(
                f"{d} mixes variable-length DNA and other labels. Supply feature_map.tsv before ranking."
            )
    return selected - others


def pilot(folder, options, inventory, traces=None):
    custom = list(records(folder, "choices.tsv", "id step tool setting reason"))
    design, matrices, tracking, mappings, errors, truth = [], {}, [], {}, {}, {}
    primers = None
    databases = {}
    if options["demo"]:
        datasets = amplicons.synthetic(options["seed"])
    else:
        for r in records(folder, "primers.tsv", "primer"):
            if not re.fullmatch("[ACGTacgt]+", r["primer"]):
                raise ValueError("Use observed ACGT primer sequences in mate order")
            if primers is None:
                primers = []
            primers.append(r["primer"].upper().encode())
        for r in records(folder, "reference.tsv", "sequence shared"):
            reference = databases.setdefault(r.get("database", "default"), {})
            seq = r["sequence"].upper()
            if (
                seq in reference
                or not re.fullmatch("[ACGT]+", seq)
                or r["shared"] in spread.RESERVED
            ):
                raise ValueError("Expected unique ACGT sequences in reference.tsv")
            reference[seq] = r["shared"]
        if folder and (folder / "databases").is_dir():
            for path in sorted((folder / "databases").glob("*.tsv")):
                if path.stem in databases or path.is_symlink():
                    raise ValueError("Supply distinct local database names")
                reference = databases[path.stem] = {}
                for r in records(path.parent, path.name, "sequence shared"):
                    seq = r["sequence"].upper()
                    if (
                        seq in reference
                        or not re.fullmatch("[ACGT]+", seq)
                        or r["shared"] in spread.RESERVED
                    ):
                        raise ValueError(
                            f"Invalid sequence or shared label in {path.name}"
                        )
                    reference[seq] = r["shared"]
                if not reference:
                    raise ValueError(f"Empty database {path.name}")
        if folder and (folder / "reference.tsv").is_file() and not databases:
            raise ValueError("Provide at least one sequence in reference.tsv")
        datasets = [
            (
                "Reads",
                amplicons.collect(
                    folder, options["reads_per_sample"], options["seed"], inventory
                ),
                {},
                next(iter(databases.values()), {}),
            )
        ]
    for dataset, raw, expected, reference in datasets:
        if options["demo"]:
            if not inventory:
                inventory.extend(
                    dict(
                        sample=s,
                        available=len(v),
                        analyzed=len(v),
                        sampled_out=0,
                        seed=options["seed"],
                    )
                    for s, v in raw.items()
                )
            databases = {
                "complete": reference,
                "partial": dict(list(reference.items())[:-1]),
            }
            if "primers" in (options["steps"] or []):
                primers = (b"ACGT", b"TGCA")
                raw = {
                    s: [
                        tuple(
                            (primer + seq, b"IIII" + q)
                            for primer, (seq, q) in zip(primers, pair)
                        )
                        for pair in pairs
                    ]
                    for s, pairs in raw.items()
                }
        truth.update({(dataset, s): x for s, x in expected.items()})
        assignments = {} if traces is not None else None
        for info, mat, history, match, err in amplicons.sweep(
            dataset,
            raw,
            reference,
            options["backgrounds"],
            options["seed"],
            options["threads"],
            options["vsearch"],
            options["dada2"],
            options["steps"],
            primers,
            databases,
            custom,
            options["max_mismatch_rate"],
            options["joint"],
            options["max_pipelines"],
            assignments,
            options["matched_runs"],
        ):
            run = f"R{len(design) + 1:06d}"
            if assignments and info["role"] in ("choice", "matched") and not err:
                traces[run] = assignments.pop(int(info["background"]))
            design.append(dict(run=run, **info))
            errors[run] = err
            for step, before, after in history:
                for s in raw:
                    tracking.append(
                        dict(
                            run=run,
                            sample=s,
                            step=step,
                            reads_in=before[s],
                            reads_out=after[s],
                            lost=before[s] - after[s],
                        )
                    )
            for stage, cols in mat.items():
                for s, x in cols.items():
                    x["Lost"] = history[0][1][s] - sum(x.values())
                    x.setdefault("Unassigned", 0)
                    if x["Lost"] < 0:
                        raise ValueError("Assignment count exceeds input fragments")
            matrices[run] = mat
            mappings.update({(run, f): shared for f, shared in match.items()})
            if not reference:
                for cols in mat.values():
                    for x in cols.values():
                        for f in x:
                            if f not in spread.RESERVED:
                                mappings[run, f] = f
    return design, matrices, tracking, mappings, errors, truth


def output_rows(design, matrices, errors, truth):
    status, samples, accuracy = [], [], []
    for info in design:
        run = info["run"]
        data = matrices.get(run, {})
        final = data.get("final", {})
        empty = []
        for stage, cols in data.items():
            for s, x in cols.items():
                valid = {f: v for f, v in x.items() if f not in spread.RESERVED and v}
                total = sum(valid.values())
                if stage == "final" and not total:
                    empty.append(s)
                samples.append(
                    dict(
                        run=run,
                        stage=stage,
                        sample=s,
                        depth=total,
                        present=len(valid),
                        unassigned=x.get("Unassigned", ""),
                        lost=x.get("Lost", ""),
                    )
                )
                ref = truth.get((info["dataset"], s))
                if ref and total and sum(ref.values()):
                    tv = (
                        sum(
                            abs(
                                valid.get(k, 0) / total
                                - ref.get(k, 0) / sum(ref.values())
                            )
                            for k in valid.keys() | ref.keys()
                        )
                        / 2
                    )
                    accuracy.append(
                        dict(run=run, stage=stage, sample=s, truth_distance=tv)
                    )
        failure = errors.get(run) or ("Missing final counts" if not final else "")
        status.append(
            dict(
                run=run,
                status="failed" if failure else "empty" if empty else "finished",
                reason=failure or ("Empty assigned sample(s)" if empty else ""),
                empty_samples=";".join(empty),
            )
        )
    return status, samples, accuracy


def method_results(design, metrics, contexts, blocks):
    """Report absolute outcomes only for matched, complete choice panels."""
    panel = {
        (r["dataset"], r["step"], r["background"], r["stage"])
        for r in contexts
        if r["measure"] == "depth"
    }
    by_run = defaultdict(list)
    for row in metrics:
        by_run[row["run"], row["stage"]].append(row)
    results, cells = [], []
    methods = defaultdict(list)
    fields = ("assigned", "features_per_sample", "lost", "unassigned", "empty_samples")

    def total(rows, field):
        if any(r[field] == "" for r in rows):
            return ""
        return math.fsum(r[field] for r in rows)

    for run in design:
        if run["role"] != "choice":
            continue
        dataset, step, bg, tool = (
            run[k] for k in ("dataset", "step", "background", "tool")
        )
        for stage in ("immediate", "final"):
            if (dataset, step, bg, stage) not in panel:
                continue
            rows = by_run[run["run"], stage]
            key = dict(
                dataset=dataset, step=step, background=bg, stage=stage, tool=tool
            )
            result = dict(
                **key,
                level="setting",
                setting=run["setting"],
                run=run["run"],
                settings=1,
                samples=len(rows),
                assigned=total(rows, "depth"),
                features_per_sample=total(rows, "present") / len(rows),
                lost=total(rows, "lost"),
                unassigned=total(rows, "unassigned"),
                empty_samples=sum(r["depth"] == 0 for r in rows),
            )
            results.append(result)
            methods[dataset, step, bg, stage, tool].append(result)
            for r in rows:
                sample = r["sample"]
                cells.append(
                    [
                        run["run"],
                        stage,
                        sample,
                        blocks.get((dataset, sample), ""),
                        r["depth"],
                        r["present"],
                        r["lost"],
                        r["unassigned"],
                    ]
                )
    for rows in methods.values():
        values = {k: total(rows, k) for k in fields}
        means = {k: v / len(rows) if v != "" else "" for k, v in values.items()}
        results.append(
            {
                **rows[0],
                "level": "method",
                "setting": "",
                "run": "",
                "settings": len(rows),
                **means,
            }
        )
    return results, cells


def long_rows(matrices):
    for run, data in matrices.items():
        for stage, cols in data.items():
            for s, x in cols.items():
                for f, v in sorted(x.items()):
                    if v or f in spread.RESERVED:
                        yield dict(run=run, stage=stage, sample=s, feature=f, count=v)
                if not any(x.values()) and not spread.RESERVED.intersection(x):
                    yield dict(
                        run=run, stage=stage, sample=s, feature="Unassigned", count=0
                    )


def runtime(options):
    env = pipelines.identity([])
    if options["vsearch"]:
        binary = shutil.which("vsearch")
        if not binary:
            raise ValueError("VSEARCH requested but not installed")
        env["vsearch_sha256"] = reads.fingerprint(binary)
        version = subprocess.run([binary, "--version"], capture_output=True, text=True)
        env["vsearch"] = (
            (version.stderr or version.stdout or "unknown")
            .splitlines()[0]
            .split(",")[0]
        )
    if options["dada2"]:
        if not shutil.which("Rscript"):
            raise ValueError(
                "DADA2 requires Rscript on PATH. Install Bioconductor dada2 or select --vsearch only."
            )
        proc = subprocess.run(
            [
                "Rscript",
                "--vanilla",
                "-e",
                'cat(R.version.string,as.character(packageVersion("dada2")))',
            ],
            capture_output=True,
            text=True,
        )
        if proc.returncode:
            raise ValueError("DADA2 requested but unavailable")
        env["dada2"] = proc.stdout
        env["dada2_driver"] = hashlib.sha256(
            tools.asset("run_dada2.R").read_bytes()
        ).hexdigest()
    return env


def decisions(result, status, design, inventory=()):
    """Descriptive triage. A comparison with a noise reference is not a test."""

    def span(key):
        values = [r[key] for r in inventory]
        if not values:
            return ""
        return (
            str(min(values))
            if min(values) == max(values)
            else f"{min(values)}–{max(values)}"
        )

    analyzed, available = span("analyzed"), span("available")
    issues = Counter(
        (r["dataset"], r["step"])
        for r, s in zip(design, status)
        if r["role"] == "choice" and s["status"] != "finished"
    )

    def movers(rows, field):
        grouped = defaultdict(Counter)
        for r in rows:
            if r["stage"] == "final":
                grouped[r["dataset"], r["step"], r["measure"]][r[field]] += r["total"]
        return grouped

    samples = movers(result["sample_sensitivity"], "sample")
    features = movers(result["feature_sensitivity"], "feature")
    out = []
    for r in result["step_impact"]:
        if r["stage"] != "final":
            continue
        d, step, measure = r["dataset"], r["step"], r["measure"]
        above, assessed = r["above_backgrounds"], r["assessed_backgrounds"]
        missing = r["planned_backgrounds"] - assessed
        if measure == "richness":
            label = "Depth-dependent"
            action = "Compare detection at similar depth. Half-depth richness does not estimate full-depth noise."
        elif not assessed:
            label = "No noise estimate"
            action = "Collect complete split controls before judging practical impact."
        else:
            noun = "background" if assessed == 1 else "backgrounds"
            label = f"Above reference in {above} of {assessed} {noun}"
            if assessed == 1:
                action = (
                    (
                        "Spread exceeded the reference."
                        if above
                        else "Spread did not exceed the reference."
                    )
                    + " Only one background was assessed. Check other settings before generalizing."
                )
            elif above * 2 > assessed:
                action = "Spread exceeded local noise in most assessed backgrounds. Fix and report this setting."
            elif above:
                action = "Results depend on the other settings. Inspect the backgrounds above reference before choosing."
            else:
                action = "No assessed background exceeded its own reference. This does not establish equivalence."
            if missing:
                action += f" Backgrounds without a valid comparison: {missing}."
        if issues[d, step] or r["excluded_samples"]:
            action += " Review failed runs and excluded or empty samples."
        low = r["low_depth_backgrounds"]
        if low and measure != "richness":
            action += f" Check retention in {low} low-depth " + (
                "background." if low == 1 else "backgrounds."
            )

        def top(group):
            return " | ".join(
                f for f, v in group[d, step, measure].most_common(3) if v > 0
            )

        out.append(
            dict(
                dataset=d,
                step=step,
                measure=measure,
                assessment=label,
                analyzed_per_sample=analyzed,
                available_per_sample=available,
                projected_split_noise=r["projected_split_noise"],
                action=action,
                noise=r["noise_floor"],
                above_backgrounds=above,
                assessed_backgrounds=assessed,
                planned_backgrounds=r["planned_backgrounds"],
                low_depth_backgrounds=low,
                samples=top(samples),
                features=top(features),
            )
        )
    return out


def export_matrix(root, run, matrices):
    cols = matrices.get(run, {}).get("final")
    if not cols:
        raise ValueError(f"No final counts for {run}. Choose a run from design.tsv.")
    samples = sorted(cols)
    features = sorted(
        {
            f
            for x in cols.values()
            for f, v in x.items()
            if v and f not in spread.RESERVED
        }
    )
    if not features or "feature" in samples:
        raise ValueError(
            "Need nonempty assigned counts and sample IDs distinct from feature"
        )
    tables.write_rows(
        root / "matrix.tsv",
        ({"feature": f, **{s: cols[s].get(f, 0) for s in samples}} for f in features),
    )
    ids = {f: i for i, f in enumerate(features)}
    data = [
        [ids[f], j, v]
        for j, s in enumerate(samples)
        for f, v in sorted(cols[s].items())
        if f in ids and v
    ]

    def labels(names):
        return [dict(id=n, metadata=None) for n in names]

    from datetime import datetime, timezone

    with tables.output(root / "matrix.biom") as stream:
        json.dump(
            dict(
                id=run,
                format="Biological Observation Matrix 1.0.0",
                format_url="http://biom-format.org",
                type="OTU table",
                generated_by="biowzrd",
                date=datetime.now(timezone.utc).isoformat(),
                matrix_type="sparse",
                matrix_element_type="float",
                shape=[len(features), len(samples)],
                rows=labels(features),
                columns=labels(samples),
                data=data,
            ),
            stream,
            allow_nan=False,
        )


def sensitivity(
    output,
    inputs=None,
    assay="amplicon",
    demo=False,
    backgrounds=10,
    seed=42,
    draws=500,
    threads=1,
    steps=None,
    vsearch=False,
    dada2=False,
    container_digest=None,
    database_release=None,
    expected=None,
    reads_per_sample=None,
    max_mismatch_rate=0.1,
    export_run=None,
    case=None,
    control=None,
    da_draws=128,
    gamma=0.5,
    joint=False,
    max_pipelines=360,
    finding_draws=None,
    matched_runs=20,
    workflows=False,
    amplicon_length=None,
    plan_only=False,
    no_workflow_splits=False,
    verified_genus=None,
):
    limit = reads_per_sample
    reads_per_sample = 5000 if limit is None else limit
    opts = dict(
        joint=joint,
        max_pipelines=max_pipelines,
        matched_runs=matched_runs,
        finding_draws=finding_draws,
        assay=assay,
        reads_per_sample=reads_per_sample,
        max_mismatch_rate=max_mismatch_rate,
        export_run=export_run,
        case=case,
        control=control,
        da_draws=da_draws,
        gamma=gamma,
        demo=demo,
        backgrounds=backgrounds,
        seed=seed,
        draws=draws,
        threads=threads,
        steps=steps,
        vsearch=vsearch,
        dada2=dada2,
        container_digest=container_digest,
        database_release=database_release,
    )
    if (
        bool(inputs) == demo
        or not 1 <= backgrounds <= 100
        or not 1 <= draws <= 10000
        or not 1 <= seed <= 2147483647
        or threads < 1
    ):
        raise ValueError(
            "Choose a demo or one input directory, 1–100 backgrounds and 1–10000 resamples"
        )
    if reads_per_sample < 1 or not 0 <= max_mismatch_rate <= 0.2:
        raise ValueError(
            "Set a positive sample limit and a mismatch rate between 0 and 0.2"
        )
    if (case is not None or control is not None) and (
        not case
        or not control
        or case == control
        or demo
        or not 2 <= da_draws <= 100000
        or not math.isfinite(gamma)
        or gamma < 0
    ):
        raise ValueError(
            "Provide distinct --case and --control with groups.tsv, valid draws and nonnegative gamma"
        )
    if container_digest and not re.fullmatch(r"sha256:[0-9a-f]{64}", container_digest):
        raise ValueError("Use a full sha256 container digest")
    folder = Path(inputs).resolve(strict=True) if inputs else None
    if folder and (
        not folder.is_dir() or Path(output).resolve().is_relative_to(folder)
    ):
        raise ValueError("Use a dedicated input directory and save results outside it")
    source = {"inputs": folder} if folder else {}
    hashes = pipelines.inventory(source)
    precomputed = folder and (folder / "design.tsv").exists()
    if precomputed:
        workflows = workflows or "workflow" in next(
            records(folder, "design.tsv", "run"), {}
        )
    if workflows:
        from . import workflows as wf

        if (
            not precomputed
            and not demo
            and any(
                (folder / name).is_file() for name in ("feature_map.tsv", "counts.tsv")
            )
        ):
            raise ValueError("Supply design.tsv to compare imported workflow counts")
        if (
            demo
            or steps
            or limit is not None
            or finding_draws
            or assay != "amplicon"
            or not 1 <= max_pipelines <= 4096
        ):
            raise ValueError(
                "Workflow mode uses complete amplicon grids and full libraries. Omit pilot, subsampling and refit flags."
            )
        if precomputed and (plan_only or amplicon_length):
            raise ValueError(
                "Plan and overlap options apply only to workflow FASTQ inputs"
            )
        if not precomputed and not (vsearch or dada2):
            vsearch = dada2 = True
        joint = True
        opts.update(
            workflows=True,
            joint=True,
            plan_only=plan_only,
            no_workflow_splits=no_workflow_splits,
            amplicon_length=amplicon_length,
            vsearch=vsearch,
            dada2=dada2,
            reads_per_sample=None,
        )
    elif amplicon_length or plan_only or no_workflow_splits:
        raise ValueError("Use --workflows with --amplicon-length or --plan-only")
    if precomputed and (steps or vsearch or dada2):
        raise ValueError("Use the supplied design without FASTQ options")
    if not precomputed and assay != "amplicon":
        raise ValueError("This assay requires sparse design.tsv and counts.tsv inputs")
    if precomputed and not joint:
        joint = all(r["step"] == "joint" for r in records(folder, "design.tsv", "step"))
        opts["joint"] = joint
    if finding_draws is not None and (
        not joint or not case or not 20 <= finding_draws <= 10000
    ):
        raise ValueError(
            "--finding-draws requires --joint, a case/control contrast and 20–10000 refits"
        )
    inventory = []
    extra_tables = {}
    if workflows and not precomputed:
        libs, design, levels, quality = wf.plan(folder, opts, inventory)
        from .joint import normalize

        normalize(design, folder)
        extra_tables.update(workflow_levels=levels, quality_bins=quality)
        if plan_only:
            with tools.workdir(output) as root:
                return reports.save(
                    root,
                    "workflow-plan",
                    "Review this grid before running",
                    dict(runs=len(design), libraries=len(libs)),
                    dict(
                        design=design,
                        workflows=levels,
                        quality_bins=quality,
                        sampling=inventory,
                    ),
                    [
                        "No pipeline was executed. Review quality and overlap. Copy workflows.tsv to the input directory to freeze the levels."
                    ],
                    opts,
                )
    env = runtime(
        {
            **opts,
            "dada2": dada2
            or bool(
                workflows
                and any((folder / n).exists() for n in ("genus.fa", "genus.fa.gz"))
            ),
        }
    )
    if joint:
        try:
            import numpy as np
        except ImportError as exc:
            raise ImportError(
                "Joint comparisons need NumPy. Install biowzrd[analysis]."
            ) from exc
        env["numpy"] = np.__version__
    if case:
        from . import aldex

        env["aldex"] = aldex.runtime()
    if expected and (env != expected["environment"] or hashes != expected["inputs"]):
        raise ValueError("Runtime or inputs changed since the original experiment")
    with tools.workdir(output) as root:
        traces = {} if joint else None
        if precomputed:
            design, matrices, tracking, mappings, errors = imported(folder, joint)
            if workflows:
                if not (folder / "counts.tsv").is_file():
                    raise ValueError("Supply counts.tsv for workflow imports")
                if any(
                    not r.get("workflow") or not r.get("reason", "").strip()
                    for r in design
                ):
                    raise ValueError(
                        "Workflow imports require workflow and reason for each run"
                    )
                shutil.copyfile(folder / "counts.tsv", root / "native_counts.tsv")
            truth = {}
        elif workflows:
            tables.write_rows(root / "planned.tsv", design)
            tables.write_rows(root / "workflows.tsv", levels)
            matrices, tracking, mappings, errors = wf.execute(
                libs, design, opts, inventory, traces
            )
            if matrices:
                tables.write_rows(root / "native_counts.tsv", long_rows(matrices))
            truth = {}
        else:
            design, matrices, tracking, mappings, errors, truth = pilot(
                folder, opts, inventory, traces
            )
        for r in records(folder, "truth.tsv", "dataset sample feature count"):
            profile = truth.setdefault((r["dataset"], r["sample"]), {})
            if r["feature"] in profile:
                raise ValueError("Duplicate truth coordinate")
            profile[r["feature"]] = number(r["count"])
        align = set()
        if precomputed:
            if not (folder / "counts.tsv").is_file():
                align = {r["dataset"] for r in design}
            elif not (folder / "feature_map.tsv").is_file():
                core = [r for r in design if r["role"] not in ("matched", "stress")]
                core_ids = {r["run"] for r in core}
                align = sequence_datasets(
                    core, {k: v for k, v in mappings.items() if k[0] in core_ids}
                )
                if (
                    len(core) < len(design)
                    and sequence_datasets(design, mappings) - align
                ):
                    raise ValueError(
                        "Extra runs introduced different DNA lengths. Supply feature_map.tsv to preserve estimation coordinates."
                    )
                if any(dataset in align for dataset, sample in truth):
                    raise ValueError(
                        "Supply feature_map.tsv to put variable-length sequences and truth.tsv on the same coordinates"
                    )
        elif (
            not demo
            and not (folder / "reference.tsv").is_file()
            and not any((folder / "databases").glob("*.tsv"))
        ):
            align = {"Reads"}
        if align and any(d in align for d, s in truth):
            raise ValueError(
                "Supply reference.tsv or feature_map.tsv to align truth and sequence identifiers"
            )
        regions = {}
        depth_only = set()
        for d in sorted(align):
            subset = [r for r in design if r["dataset"] == d]
            region = amplicons.align_features(subset, matrices, mappings)
            if region and region["features"]:
                regions[d] = region
            else:
                depth_only.add(d)
        if depth_only and case:
            raise ValueError(
                "ALDEx3 comparison requires a shared region or an explicit feature map"
            )
        blocks = {}
        for r in records(folder, "blocks.tsv", "dataset sample block"):
            key = r["dataset"], r["sample"]
            if key in blocks:
                raise ValueError("Duplicate biological unit assignment")
            blocks[key] = r["block"]
        if blocks and any(
            (r["dataset"], s) not in blocks
            for r in design
            for cols in matrices.get(r["run"], {}).values()
            for s in cols
        ):
            raise ValueError("Missing block for one or more samples")
        status, samples, accuracy = output_rows(design, matrices, errors, truth)
        depths = {r["sample"]: r["available"] / r["analyzed"] for r in inventory}
        result = (
            dict(
                step_impact=[],
                omitted=[],
                backgrounds=[],
                sample_sensitivity=[],
                feature_sensitivity=[],
            )
            if joint
            else spread.summarize(
                design,
                matrices,
                blocks,
                seed,
                draws,
                depths,
                depth_only=depth_only,
            )
        )
        if hashes != pipelines.inventory(source):
            raise ValueError("Input files changed while running")
        cells = []
        for r in records(folder, "cells.tsv", "run sample cell kept"):
            if r["kept"] not in ("0", "1"):
                raise ValueError("Cell retention requires kept=0 or 1")
            cells.append(r)
        if cells:
            ids = {r["run"] for r in design}
            keys = {(r["run"], r["sample"], r["cell"]) for r in cells}
            if len(keys) != len(cells) or any(k[0] not in ids for k in keys):
                raise ValueError("Duplicate cell ID or unknown cell run")
        methods, observations = method_results(
            design, samples, result["backgrounds"], blocks
        )
        sections = dict(
            sampling=inventory,
            decisions=decisions(result, status, design, inventory),
            shared_regions=[
                dict(
                    dataset=d,
                    feature=k,
                    sequence=v,
                    start=region["start"],
                    end=region["end"],
                )
                for d, region in regions.items()
                for k, v in region["features"].items()
            ],
            method_results=methods,
            design=design,
            run_status=status,
            step_reads=tracking,
            cell_retention=cells,
            feature_map=[
                dict(run=i, feature=f, shared=v) for (i, f), v in mappings.items()
            ],
            sample_metrics=samples,
            truth_comparison=accuracy,
            **result,
        )
        sections.update(extra_tables)
        if case:
            from . import stability

            sections.update(
                stability.compare(
                    folder,
                    design,
                    matrices,
                    blocks,
                    case,
                    control,
                    seed,
                    da_draws,
                    gamma,
                    include_halves=joint,
                )
            )
        if joint:
            from .joint import analyze

            if workflows:
                genus, genus_warnings = wf.genus_comparison(
                    folder,
                    root,
                    opts,
                    design,
                    blocks,
                    sections,
                    traces,
                    errors,
                    verified_genus,
                )
            for row in design:
                run = row["run"]
                if (row["dataset"] in align or workflows) and run in traces:
                    labels, fragments = traces[run]
                    traces[run] = (
                        [mappings.get((run, f), f) for f in labels],
                        fragments,
                    )

            if workflows:
                extra, joint_warnings = wf.compare(
                    folder, design, matrices, blocks, opts, sections, depth_only, traces
                )
                joint_warnings.extend(genus_warnings)
                for key, vals in genus.items():
                    if key in sections:
                        sections[key].extend(vals)
                    else:
                        extra.setdefault(key, []).extend(vals)
            else:
                extra, joint_warnings = analyze(
                    folder, design, matrices, blocks, opts, sections, depth_only, traces
                )
            sections.update(extra)
        if export_run:
            export_matrix(root, export_run, matrices)
        if samples:
            sections["counts"] = long_rows(matrices)
        sections["effects"] = result["step_impact"]
        sections["blocks"] = [
            dict(dataset=d, sample=s, block=b) for (d, s), b in blocks.items()
        ]
        for name, rows in sections.items():
            if rows:
                tables.write_rows(root / (name + ".tsv"), rows)
        products = {p.name: reads.fingerprint(p) for p in sorted(root.glob("*.tsv"))}
        if expected and expected["products"] != products:
            raise ValueError("Analytical tables differ from the locked experiment")
        lock = dict(
            recipe="sensitivity",
            schema_version=1,
            options=opts,
            inputs=hashes,
            environment=env,
            products=products,
        )
        with tables.output(root / "run.lock.json") as f:
            json.dump(lock, f, indent=2, allow_nan=False)
        summary = dict(
            runs=len(design),
            failed=sum(x["status"] == "failed" for x in status),
            empty=sum(x["status"] == "empty" for x in status),
            omitted=len(result["omitted"]),
            datasets=len({r["dataset"] for r in design}),
            mode="Imported" if precomputed else "Synthetic" if demo else "FASTQ",
        )
        failed = summary["empty"] + summary["failed"]
        warnings = []
        for d in sorted(depth_only):
            warnings.append(
                f"Warning: {d} has no usable shared region of at least 50 bases. Only assigned depth is ranked. Provide a feature map to compare features."
            )
        if precomputed and regions and (folder / "counts.tsv").is_file():
            warnings.append(
                "Variable-length DNA was matched assuming a common forward start and orientation. Check shared_regions.tsv or provide feature_map.tsv."
            )
        if any(r["sampled_out"] for r in inventory):
            warnings.append(
                "Shares apply to the sampled depth. Recheck the ranking at full depth."
                if joint
                else "Verdicts apply to sampled depth. Projected split noise assumes stable composition and linear yield. Re-run at full depth to check the ranking."
            )
        affected = sum(
            s["status"] != "finished"
            for r, s in zip(design, status)
            if r["role"] == "choice"
        )
        choices = sum(r["role"] == "choice" for r in design)
        if failed * 2 >= len(status) or (choices and affected * 2 >= choices):
            warnings.append(
                f"Warning: {failed} of {len(status)} runs failed or contained empty samples. Review read retention and settings before drawing conclusions."
            )
        if not joint and not result["step_impact"]:
            warnings.append(
                "No complete comparisons. Inspect the design, samples and run status."
            )
        if case and any(r["status"] != "tested" for r in sections["conclusion_runs"]):
            warnings.append(
                "ALDEx3 could not test every requested run. See conclusion_runs.tsv."
            )
        if joint:
            from .joint import report

            summary["warnings"] = warnings + joint_warnings
            return report(root, summary, opts, sections)
        summary["warnings"] = warnings
        plot = dict(
            decisions=sections["decisions"],
            low_half_depth=spread.LOW_HALF_DEPTH,
            regions={d: [r["start"], r["end"]] for d, r in regions.items()},
            sampling=inventory,
            conclusions=sections.get("conclusions", []),
            effects=[
                [
                    r[k]
                    for k in (
                        "dataset",
                        "feature",
                        "run",
                        "mean_log2_effect",
                        "p_adj_bh",
                    )
                ]
                for r in sections.get("pipeline_effects", [])
            ],
            conclusion_runs=sections.get("conclusion_runs", []),
            omitted=result["omitted"],
            impact=result["step_impact"],
            backgrounds=result["backgrounds"],
            catalog=catalog(assay),
            methods=methods,
            observations=observations,
            tools=result["tool_sensitivity"],
            sensitivity=[
                [
                    r[k]
                    for k in (
                        "dataset",
                        "step",
                        "background",
                        "stage",
                        "measure",
                        "sample",
                        "across",
                        "within",
                    )
                ]
                for r in result["sample_sensitivity"]
            ],
            units=design[0].get("units", "counts") if precomputed else "fragments",
            runs=[
                dict(**r, outcome=s["status"], message=s["reason"])
                for r, s in zip(design, status)
            ],
            top=top_features(result["feature_sensitivity"]),
        )
        notes = [
            "Verdicts count backgrounds whose spread exceeds their own split and rerun references. Each assessed background counts once. Backgrounds reuse samples and are not independent replications.",
            "The bars describe variation over the tested choices. Each method has equal weight and its settings divide that weight equally. Differences also depend on the range and stringency of those settings.",
            "A background holds other processing choices fixed. Method means average the settings in that background. The outcome tables show observed sample totals and averages before block weighting.",
            "A missing split control means no sampling-noise estimate. Reruns describe repeatability only. Split differences in counts and proportions are scaled to full depth assuming independent sampling. Richness remains a half-depth diagnostic.",
            "Intervals require six or more independent units with the same unit set across backgrounds. Noise comparisons are descriptive, not formal tests or evidence of equivalence.",
            "Each sample contributes equally unless a block table groups repeated measures. Intervals resample independent units and hold backgrounds fixed.",
            "Empty samples contribute to depth and richness. Their proportions are undefined. Failed sweeps are listed separately. An unavailable floor is not zero.",
            "The pilot compares observed sequence identities unless a mapping is provided. Different trimmed lengths can create different features. Sensitivity alone cannot identify the most accurate choice.",
        ]
        previews = [
            dict(
                name=k,
                rows=sections[k][:200],
                total=len(sections[k]),
                columns=len(sections[k][0]),
            )
            for k in (
                "step_impact",
                "method_results",
                "sample_sensitivity",
                "omitted",
                "sampling",
                "decisions",
                "conclusions",
                "conclusion_runs",
            )
            if sections.get(k)
        ]
        return reports.save(
            root,
            "sensitivity",
            "Step sensitivity",
            summary,
            {},
            notes,
            opts,
            plot=plot,
            previews=previews,
        )


def top_features(rows):
    top = defaultdict(Counter)
    across = defaultdict(Counter)
    for r in rows:
        key = r["dataset"], r["step"], r["stage"], r["measure"]
        top[key][r["feature"]] += r["total"]
        across[key][r["feature"]] += r["across"]
    return [
        dict(
            dataset=d,
            step=s,
            stage=stage,
            measure=m,
            feature=f,
            score=v,
            across=across[d, s, stage, m][f],
        )
        for (d, s, stage, m), values in top.items()
        for f, v in values.most_common(10)
    ]
