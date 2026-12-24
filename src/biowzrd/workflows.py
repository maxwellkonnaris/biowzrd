"""Predeclared, workflow-specific amplicon experiments."""

import json
import math
import subprocess
from collections import Counter
from importlib.resources import as_file
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

from . import reads, tables, tools

DADA = "https://benjjneb.github.io/dada2/tutorial.html"
VSEARCH = "https://manpages.debian.org/testing/vsearch/vsearch.1.en.html"


def defaults(paired):
    # First level of each setting is the baseline. Never infer a cut from an outcome.
    common = {
        "max_ee": (
            ["1", "2"],
            "One expected error and a less stringent two-error comparison.",
        ),
        **(
            {
                "min_overlap": (
                    ["10", "20"],
                    "VSEARCH default and a longer overlap check.",
                ),
                "max_diffs": (["10"], "VSEARCH merge default."),
            }
            if paired
            else {}
        ),
    }
    return {
        "DADA2": {
            "truncation": (
                ["0:0" if paired else "0"],
                "No fixed cut without a study-specific quality review. Truncate at Q2.",
            ),
            "max_ee": (
                ["2:2", "2:5"] if paired else ["2", "1"],
                "Tutorial starting point and reverse relaxation or stricter single-read filter.",
            ),
            "pool": (
                ["independent", "pseudo", "pooled"],
                "Compare documented levels of sharing across samples.",
            ),
            "chimera": (["consensus"], "DADA2 tutorial consensus removal."),
        },
        "UNOISE": {
            **common,
            "minsize": (["8"], "VSEARCH UNOISE default abundance."),
            "alpha": (["2"], "VSEARCH UNOISE default abundance skew."),
            "chimera": (["uchime3_denovo"], "Post-denoising chimera check for UNOISE."),
        },
        "OTU": {
            **common,
            "identity": (
                ["0.97", "0.99"],
                "Conventional 97% clusters and a finer 99% comparison.",
            ),
            "singletons": (
                ["remove", "keep"],
                "Compare exclusion and retention of globally unique sequences during centroid discovery.",
            ),
            "chimera": (
                ["uchime_denovo"],
                "De novo chimera check on abundance-labelled centroids.",
            ),
        },
    }


def validate(key, value, paired, stress):
    choices = {
        "pool": ("independent", "pseudo", "pooled"),
        "singletons": ("keep", "remove"),
        "chimera": (
            "consensus",
            "pooled",
            "per-sample",
            "uchime_denovo",
            "uchime3_denovo",
        ),
    }
    if key in choices:
        if value not in choices[key] and not (
            stress and key == "chimera" and value == "none"
        ):
            raise ValueError(f"Invalid {key}: {value}")
        return value
    parts = value.split(":")
    expected = 2 if paired and key in ("truncation", "max_ee") else 1
    if len(parts) != expected:
        raise ValueError(f"Check mate values for {key}: {value}")
    result = []
    for p in parts:
        x = float(p)
        if (
            not math.isfinite(x)
            or x < 0
            or (not x and key not in ("truncation", "max_diffs"))
        ):
            raise ValueError(f"Invalid {key}: {value}")
        if key not in ("max_ee", "alpha", "identity") and not x.is_integer():
            raise ValueError(f"Expected integer {key}")
        if (key == "identity" and x > 1) or (key == "min_overlap" and x < 5):
            raise ValueError(f"Invalid {key}: {value}")
        result.append(str(int(x)) if x.is_integer() else str(x))
    return ":".join(result)


def plan(folder, options, inventory):
    libs = list(reads.inventory(folder))
    paired = bool(libs[0]["Fastq2"])
    longest = options["amplicon_length"]
    if paired and (not longest or longest < 1):
        raise ValueError(
            "Supply --amplicon-length for the longest expected primer-free insert, including biological length variation."
        )
    if longest and not paired:
        raise ValueError("Omit --amplicon-length for single-end workflows.")
    if (folder / "primers.tsv").exists():
        raise ValueError(
            "Workflow mode requires primer-free FASTQ. Remove primers upstream."
        )
    if (folder / "choices.tsv").exists():
        raise ValueError(
            "Use workflows.tsv for workflow-specific settings. Keep legacy choices.tsv in a separate input folder."
        )
    if any((folder / f).exists() for f in ("reference.tsv", "databases", "truth.tsv")):
        raise ValueError(
            "Use imported workflow counts and feature_map.tsv for reference or truth comparisons."
        )
    lengths = []
    cuts = [0, 0] if paired else [0]
    quality = []
    for lib in libs:
        if bool(lib["Fastq2"]) != paired:
            raise ValueError("Separate paired and single-end libraries.")
        sizes = Counter()
        bins = [Counter() for _ in cuts]
        bases = [Counter() for _ in cuts]
        for pair in reads.paired_records(lib["Fastq1"], lib["Fastq2"] or None):
            sizes[tuple(len(r[1]) for r in pair)] += 1
            for side, (_, _, q) in enumerate(pair):
                for i in range(0, len(q), 10):
                    chunk = q[i : i + 10]
                    bins[side][i] += sum(chunk) - 33 * len(chunk)
                    bases[side][i] += len(chunk)
        for side, row in enumerate(bins):
            for pos, score in sorted(row.items()):
                mean = score / bases[side][pos]
                quality.append(
                    dict(
                        sample=lib["Accession"],
                        mate=side + 1,
                        start=pos + 1,
                        mean_q=round(mean, 3),
                        bases=bases[side][pos],
                    )
                )
                if pos >= 50 and mean < 25:
                    cuts[side] = min(cuts[side] or pos, pos)
        lengths.append(sizes)
        total = sum(sizes.values())
        inventory.append(
            dict(
                sample=lib["Accession"],
                available=total,
                analyzed=total,
                sampled_out=0,
                seed=options["seed"],
            )
        )
    enabled = defaults(paired)
    if any(cuts) and all(
        all(
            all(c <= n for c, n in zip(cuts, p))
            and (not paired or sum(c or n for c, n in zip(cuts, p)) >= longest + 20)
            for p in sizes
        )
        for sizes in lengths
    ):
        enabled["DADA2"]["truncation"] = (
            [":".join(map(str, cuts)), ":".join("0" for _ in cuts)],
            "Biowzrd sensitivity check following the tutorial quality review. Cut before the first 10-base bin averaging below Q25 after base 50 in any library, versus no fixed cut. Zero preserves that mate.",
        )
    if not options["dada2"]:
        enabled.pop("DADA2")
    if not options["vsearch"]:
        enabled.pop("UNOISE")
        enabled.pop("OTU")
    changes = {}
    stress = []
    path = folder / "workflows.tsv"
    if path.exists():
        for r in tables.rows(
            path, ("workflow", "setting", "value", "reason", "source")
        ):
            w, k = r["workflow"], r["setting"]
            if (
                w not in enabled
                or k not in enabled[w]
                or not r["reason"].strip()
                or not r["source"].strip()
            ):
                raise ValueError(
                    f"Check workflow, setting, source and reason for {w} / {k}"
                )
            tier = r.get("tier", "main")
            if tier not in ("main", "stress"):
                raise ValueError("Use main or stress for tier")
            value = validate(k, r["value"], paired and w == "DADA2", tier == "stress")
            if (
                k == "chimera"
                and value != "none"
                and value.startswith("uchime") == (w == "DADA2")
            ):
                raise ValueError("Chimera setting belongs to another workflow")
            item = (value, r["reason"], r["source"])
            if tier == "stress":
                stress.append((w, k, item))
            else:
                changes.setdefault((w, k), []).append(item)
    runs, levels = [], []
    for w, settings in enabled.items():
        menu = {}
        for k, (values, reason) in settings.items():
            items = changes.get(
                (w, k),
                [
                    (
                        v,
                        reason,
                        DADA
                        if w == "DADA2"
                        else "https://pmc.ncbi.nlm.nih.gov/articles/PMC5012273/"
                        if k == "identity"
                        else VSEARCH,
                    )
                    for v in values
                ],
            )
            menu[k] = [v for v, _, _ in items]
            if len(set(menu[k])) != len(items):
                raise ValueError(f"Duplicate {w} {k} level")
            for v, why, src in items:
                levels.append(
                    dict(
                        workflow=w,
                        setting=k,
                        value=v,
                        reason=why,
                        source=src,
                        tier="main",
                    )
                )
        if len(runs) + math.prod(map(len, menu.values())) > options["max_pipelines"]:
            raise ValueError(
                "Complete workflow grid exceeds --max-pipelines. Narrow the settings or raise the limit. No subset was drawn."
            )
        baseline = {k: v[0] for k, v in menu.items()}
        plans = [
            (dict(zip(menu, values)), "choice") for values in product(*menu.values())
        ]
        for name, k, (v, why, src) in stress:
            if name == w:
                if v in menu[k]:
                    raise ValueError("Stress values must differ from main levels")
                levels.append(
                    dict(
                        workflow=w,
                        setting=k,
                        value=v,
                        reason=why,
                        source=src,
                        tier="stress",
                    )
                )
                plans.append(({**baseline, k: v}, "stress"))
        for config, role in plans:
            cuts = list(
                map(int, config.get("truncation", "0:0" if paired else "0").split(":"))
            )
            required = 20 if w == "DADA2" else int(config.get("min_overlap", 0))
            for lib, sizes in zip(libs, lengths):

                def usable(pair):
                    kept = [c or n for c, n in zip(cuts, pair)]
                    return all(50 <= x <= n for x, n in zip(kept, pair)) and (
                        not paired or sum(kept) >= longest + required
                    )

                if not any(usable(pair) for pair in sizes):
                    raise ValueError(
                        f"{w} has no usable lengths for {lib['Accession']} at {cuts}. Check truncation and overlap ({required} bases)."
                    )
            run = f"W{len(runs) + 1:05d}"
            runs.append(
                dict(
                    run=run,
                    dataset="Reads",
                    background=run,
                    step="joint",
                    tool=w,
                    setting=run,
                    workflow=w,
                    role=role,
                    baseline=config == baseline,
                    reason="See workflow_levels.tsv",
                    configuration=json.dumps(
                        {k: [w, v] for k, v in config.items()}, sort_keys=True
                    ),
                )
            )
    if len(runs) > 4096:
        raise ValueError(
            "Limit workflow experiments to 4096 runs including stress tests."
        )
    for level in levels:
        if level["setting"] == "max_ee" and level["source"] == VSEARCH:
            level["source"] = (
                "https://pmc.ncbi.nlm.nih.gov/articles/PMC9580936/"
                if level["value"] == "1"
                else "https://doi.org/10.3390/microorganisms11051365"
            )
    return libs, runs, levels, quality


def invoke(args, cwd):
    run = subprocess.run(list(map(str, args)), cwd=cwd, capture_output=True, text=True)
    if run.returncode:
        msg = (run.stderr or run.stdout).replace(str(cwd), "<work>")
        raise ValueError(" ".join(msg.split())[-500:] or f"{args[0]} failed")


def dada(libs, config, opts, tmp):
    table = tmp / "input.tsv"
    tables.write_rows(
        table,
        (
            dict(
                Bioproject="study",
                RunAccession=r["Accession"],
                Fastq1=r["Fastq1"],
                Fastq2=r["Fastq2"],
                SequencingType="16S",
                Validated=1,
            )
            for r in libs
        ),
    )
    cuts = config["truncation"].split(":")
    dest = tmp / "out"
    with as_file(tools.asset("run_dada2.R")) as script:
        invoke(
            [
                "Rscript",
                "--vanilla",
                script.resolve(),
                "study",
                table,
                opts["threads"],
                dest,
                "-",
                "--trunc=" + cuts[0],
                "--reverse_trunc=" + (cuts[1] if len(cuts) > 1 else "0"),
                "--max_ee=" + config["max_ee"],
                "--pool=" + config["pool"],
                "--chimera=" + config["chimera"],
                "--seed=" + str(opts["seed"]),
            ],
            tmp,
        )
    counts = {r["Accession"]: Counter() for r in libs}
    for row in tables.rows(dest / "counts.tsv"):
        for sample, c in counts.items():
            n = int(row[sample])
            if n:
                c[row["feature"]] = n
    stages = {}
    for r in tables.rows(dest / "tracking.tsv"):
        stages[r["sample"]] = {
            k: int(r[k]) for k in ("filtered", "denoised", "combined", "retained")
        }
        if sum(counts[r["sample"]].values()) != int(r["retained"]):
            raise ValueError("DADA2 count and read totals disagree")
    return counts, stages


def cluster(libs, workflow, cfg, opts, tmp):
    def run(*args):
        invoke(["vsearch", *args, "--quiet", "--threads", opts["threads"]], tmp)

    filtered = {}
    stages = {}
    pooled = Counter()
    for i, r in enumerate(libs):
        stages[r["Accession"]] = stage = {}
        path = r["Fastq1"]
        if r["Fastq2"]:
            merged = tmp / f"merged{i}.fq"
            run(
                "--fastq_mergepairs",
                path,
                "--reverse",
                r["Fastq2"],
                "--fastqout",
                merged,
                "--fastq_minovlen",
                cfg["min_overlap"],
                "--fastq_maxdiffs",
                cfg["max_diffs"],
                "--fastq_qmax",
                93,
            )
            path = merged
            stage["merged"] = (
                sum(1 for _ in reads.records(merged)) if merged.stat().st_size else 0
            )
        dest = tmp / f"filtered{i}.fq"
        if Path(path).stat().st_size:
            run(
                "--fastq_filter",
                path,
                "--fastq_maxee",
                cfg["max_ee"],
                "--fastq_maxns",
                0,
                "--fastq_qmax",
                93,
                "--fastqout",
                dest,
            )
        row = Counter()
        if dest.exists() and dest.stat().st_size:
            row.update(s.decode().upper() for _, s, _ in reads.records(dest))
        stage["filtered"] = sum(row.values())
        filtered[r["Accession"]] = row
        pooled.update(row)
    counts = {s: Counter() for s in filtered}
    if not pooled:
        return counts, stages
    seqs = sorted(pooled, key=lambda x: (-pooled[x], x))
    with (tmp / "reads.fa").open("w") as f:
        for i, s in enumerate(seqs):
            f.write(f">{i};size={pooled[s]};\n{s}\n")
    path = "reads.fa"
    if workflow == "UNOISE":
        args = [
            "--cluster_unoise",
            path,
            "--minsize",
            cfg["minsize"],
            "--unoise_alpha",
            cfg["alpha"],
        ]
    else:
        if cfg["singletons"] == "remove":
            if max(pooled.values()) < 2:
                return counts, stages
            run(
                "--sortbysize",
                path,
                "--minsize",
                2,
                "--output",
                "selected.fa",
                "--sizeout",
            )
            path = "selected.fa"
        args = ["--cluster_size", path, "--id", cfg["identity"]]
    run(*args, "--sizein", "--sizeout", "--centroids", "centroids.fa")
    db = "centroids.fa"
    if not (tmp / db).stat().st_size:
        return counts, stages
    if cfg["chimera"] != "none":
        run("--" + cfg["chimera"], db, "--nonchimeras", "clean.fa")
        db = "clean.fa"
    if not (tmp / db).stat().st_size:
        return counts, stages
    # Recruit filtered reads, including those excluded from centroid discovery.
    run(
        "--usearch_global",
        "reads.fa",
        "--db",
        db,
        "--id",
        cfg.get("identity", "0.97"),
        "--maxaccepts",
        1,
        "--strand",
        "plus",
        "--uc",
        "map.uc",
    )
    mapping = {}
    with (tmp / "map.uc").open() as f:
        for line in f:
            fields = line.split("\t")
            if fields[0] == "H":
                source, target = (seqs[int(x.split(";")[0])] for x in fields[8:10])
                mapping[source] = target
    for s, row in filtered.items():
        for f, n in row.items():
            if f in mapping:
                counts[s][mapping[f]] += n
    return counts, stages


def execute(libs, design, opts, inventory):
    matrices, tracking, mappings, errors = {}, [], {}, {}
    totals = {r["sample"]: r["available"] for r in inventory}
    for row in design:
        run, w = row["run"], row["workflow"]
        cfg = {k: v[1] for k, v in json.loads(row["configuration"]).items()}
        try:
            with TemporaryDirectory() as folder:
                tmp = Path(folder)
                counts, stages = (
                    dada(libs, cfg, opts, tmp)
                    if w == "DADA2"
                    else cluster(libs, w, cfg, opts, tmp)
                )
        except (ValueError, subprocess.SubprocessError) as exc:
            errors[run] = str(exc)
            continue
        for s, c in counts.items():
            n = sum(c.values())
            if n > totals[s]:
                raise ValueError("Read count exceeds input")
            before = totals[s]
            if w != "DADA2":
                stages[s]["assigned"] = n
            for step, after in stages[s].items():
                if after > before:
                    raise ValueError("Read accounting increased during " + step)
                tracking.append(
                    dict(
                        run=run,
                        sample=s,
                        step=step,
                        reads_in=before,
                        reads_out=after,
                        lost=before - after,
                    )
                )
                before = after
            for f in c:
                mappings[run, f] = f
            c["Lost"] = totals[s] - n
        matrices[run] = {"final": counts}
    return matrices, tracking, mappings, errors


def partition(gram, groups, configs):
    """Exact finite-grid decomposition, uniform workflows then uniform settings."""
    import numpy as np

    n = len(gram)
    centers = []
    within = []
    for w, idx in groups.items():
        p = np.zeros(n)
        p[idx] = 1 / len(idx)
        centers.append(p)
        amount = float(gram.diagonal()[idx].mean() - p @ gram @ p)
        if np.all(gram[idx] == gram[idx[0]]):
            amount = 0.0
        within.append((w, max(0.0, amount)))
    z = np.array(centers)
    z -= z.mean(axis=0)
    between = max(0.0, float(((z @ gram) * z).sum() / len(z)))
    total = between + sum(x for _, x in within) / len(groups)

    def row(workflow, source, value, denom):
        return dict(
            workflow=workflow,
            source=source,
            variance=value,
            total=denom,
            share_pct=100 * value / denom if denom else "",
        )

    yield row("All", "Between workflows", between, total)
    yield row("All", "Within workflows", total - between, total)
    for (w, amount), p in zip(within, centers):
        idx = groups[w]
        assigned = 0.0
        for setting in configs[idx[0]]:
            levels = {configs[i][setting] for i in idx}
            if len(levels) < 2:
                continue
            value = 0.0
            for level in sorted(levels):
                selected = [i for i in idx if configs[i][setting] == level]
                q = -p.copy()
                q[selected] += 1 / len(selected)
                value += float(q @ gram @ q) / len(levels)
            if value > amount - assigned + 1e-9 * max(1.0, abs(gram).max()):
                raise ValueError(
                    "Setting variance exceeded the workflow total. Check grid balance."
                )
            value = min(max(0.0, value), max(0.0, amount - assigned))
            assigned += value
            yield row(w, setting, value, amount)
        yield row(w, "Interactions", max(0.0, amount - assigned), amount)


def compare(folder, design, matrices, blocks, opts, sections, depth_only):
    from collections import defaultdict

    import numpy as np

    from . import joint, spread

    parsed = joint.normalize(design, folder)
    out = defaultdict(list)
    warnings = []
    statuses = {r["run"]: r["status"] for r in sections["run_status"]}
    labels = {}
    if (folder / "groups.tsv").is_file():
        for r in tables.rows(folder / "groups.tsv", ["dataset", "sample", "group"]):
            labels[r["dataset"], r["sample"]] = r["group"]
    for d in sorted({r["dataset"] for r in design}):
        rows = [r for r in design if r["dataset"] == d and r["role"] == "choice"]
        if not rows:
            raise ValueError("Each dataset needs primary workflows")
        if len(rows) > 4096:
            raise ValueError("Use at most 4096 main configurations per study.")
        ids = [r["run"] for r in rows]
        configs = [parsed[i] for i in ids]
        groups = defaultdict(list)
        for i, r in enumerate(rows):
            w = r["workflow"]
            if not w.strip() or w == "All":
                raise ValueError("Give each workflow a distinct name other than All")
            groups[w].append(i)
            for k, (method, setting) in configs[i].items():
                out["pipeline_options"].append(
                    dict(dataset=d, run=ids[i], step=k, method=method, setting=setting)
                )
        for w, idx in groups.items():
            size = math.prod(len({configs[i][k] for i in idx}) for k in configs[idx[0]])
            if size != len(idx):
                raise ValueError(
                    f"{w} needs the complete main grid. Include failed runs and mark unusual alternatives as stress."
                )
            out["workflow_status"].append(
                dict(
                    dataset=d,
                    workflow=w,
                    planned=len(idx),
                    finished=sum(statuses[ids[i]] == "finished" for i in idx),
                )
            )
        if any(statuses[i] != "finished" for i in ids):
            warnings.append(
                f"{d} · A main run failed or has an empty sample. The planned comparison is withheld. Review run_status.tsv."
            )
            continue
        full = [
            {
                s: {f: v for f, v in c.items() if v and f not in spread.RESERVED}
                for s, c in matrices[i]["final"].items()
            }
            for i in ids
        ]
        names = sorted(full[0])
        if any(sorted(r) != names for r in full):
            raise ValueError("Workflow samples must match")
        features = sorted({f for x in full for c in x.values() for f in c})
        out["grid"].append(
            dict(
                dataset=d,
                features=len(features),
                pipelines=len(ids),
                samples=len(names),
            )
        )
        if d not in depth_only:
            joint.profiles(d, ids, full, features, labels, sections, out, opts["case"])
        units = [blocks.get((d, s), s) for s in names]
        sizes = Counter(units)
        distances = Counter()
        for s, u in [] if d in depth_only else zip(names, units):
            samples = [x[s] for x in full]
            universe = sorted({f for x in samples for f in x})
            a = joint.vectors(samples, universe, "counts")
            rel = a / a.sum(axis=1, keepdims=True)
            means = {
                w: (a[idx].mean(axis=0), rel[idx].mean(axis=0))
                for w, idx in groups.items()
            }
            weight = 1 / len(sizes) / sizes[u]
            for left, right in combinations(groups, 2):
                for j in (0, 1):
                    distances[left, right, j] += (
                        float(np.abs(means[left][j] - means[right][j]).sum()) * weight
                    )
        for left, right in combinations([] if d in depth_only else groups, 2):
            out["workflow_distances"].append(
                dict(
                    dataset=d,
                    workflow_a=left,
                    workflow_b=right,
                    mean_absolute_count_sum=distances[left, right, 0],
                    composition_moved_pct=50 * distances[left, right, 1],
                )
            )

        def add(metric, gram):
            for r in partition(gram, groups, configs):
                out["workflow_shares"].append(dict(dataset=d, outcome=metric, **r))

        for metric in (
            ("depth",)
            if d in depth_only
            else ("counts", "composition", "depth", "richness", "zeros", "detection")
        ):
            gram = np.zeros((len(ids), len(ids)))
            for s, u in zip(names, units):
                samples = [x[s] for x in full]
                universe = (
                    features
                    if metric == "zeros"
                    else sorted({f for x in samples for f in x})
                )
                g, _ = joint.sample_grams(samples, universe, [], metric)
                gram += g / (len(sizes) * sizes[u])
            add(metric, gram)
        if opts["case"]:
            panel = [r for r in out["taxon_profiles"] if r["dataset"] == d]
            sig = sorted({r["feature"] for r in panel if r["state"] == "significant"})
            if not sig:
                warnings.append(
                    f"{d} · No significant feature for the findings split. Check ALDEx3 coverage."
                )
                continue
            selected = set(sig)
            states = {
                (r["run"], r["feature"]): r["state"]
                for r in panel
                if r["feature"] in selected
            }
            if "test unavailable" in states.values():
                warnings.append(
                    f"{d} · Missing tests on the significant panel. Findings split withheld."
                )
                continue
            z = np.array([[states[i, f] for f in sig] for i in ids])
            x = np.concatenate(
                [z == k for k in ("significant", "not significant", "not detected")],
                axis=1,
            ).astype(float)
            x -= x[0].copy()
            add("findings", (x @ x.T) / 2)
    return dict(out), warnings
