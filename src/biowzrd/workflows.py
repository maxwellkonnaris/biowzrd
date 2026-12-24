"""Predeclared, workflow-specific amplicon experiments."""

import json
import math
import subprocess
from collections import Counter
from importlib.resources import as_file
from itertools import combinations, product
from pathlib import Path
from statistics import median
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
            "minsize": (["8", "4"], "Minimum abundance for centroid discovery."),
            "assignment_identity": (
                ["0.97"],
                "Biowzrd recruitment threshold for filtered reads after centroid discovery.",
            ),
            "assignment_search": (
                ["best"],
                "Search all eligible centroids and retain the highest-identity hit. Ties take one match.",
            ),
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
        "assignment_search": ("best", "first"),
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
        if (
            key not in ("max_ee", "alpha", "identity", "assignment_identity")
            and not x.is_integer()
        ):
            raise ValueError(f"Expected integer {key}")
        if (key in ("identity", "assignment_identity") and x > 1) or (
            key == "min_overlap" and x < 5
        ):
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
    suggested = []
    lengths_by_mate = []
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
        cuts = [0] * len(bins)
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
        typical_lengths = []
        for side in range(len(cuts)):
            cumulative = 0
            for n in sorted({p[side] for p in sizes}):
                cumulative += sum(v for p, v in sizes.items() if p[side] == n)
                if cumulative * 2 >= sum(sizes.values()):
                    typical_lengths.append(n)
                    if not cuts[side]:
                        cuts[side] = max(50, n - 10)
                    break
        suggested.append(cuts)
        lengths_by_mate.append(typical_lengths)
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
    typical = [round(median(x[j] for x in suggested)) for j in range(len(cuts))]
    cap = [round(median(x[j] for x in lengths_by_mate)) for j in range(len(cuts))]
    for row, local in zip(inventory, suggested):
        row["suggested_cut"] = ":".join(map(str, local))
        row["typical_cut"] = ":".join(map(str, typical))
        row["early_decline"] = any(a + 20 <= b for a, b in zip(local, typical))
    enabled = defaults(paired)
    candidates = []
    for shift in (0, -10, 10, -20, 20):
        candidate = [n + shift for n in typical]
        if (
            any(x < 50 or x > limit for x, limit in zip(candidate, cap))
            or candidate == cap
        ):
            continue
        if paired and sum(candidate) < longest + 20:
            continue
        if any(
            not any(all(x <= n for x, n in zip(candidate, pair)) for pair in sizes)
            for sizes in lengths
        ):
            continue
        candidates.append(":".join(map(str, candidate)))
        if len(candidates) == 3:
            break
    enabled["DADA2"]["truncation"] = (
        candidates,
        "Biowzrd 16S sensitivity grid around the median library cut by mate. Shift 10 or 20 bases where read length and overlap permit.",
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
    if "DADA2" in enabled:
        zeros = "0:0" if paired else "0"
        if any(v[0] == zeros for v in changes.get(("DADA2", "truncation"), [])):
            raise ValueError(
                "Use tier stress for no fixed truncation in 16S workflows."
            )
        if not any(
            w == "DADA2" and k == "truncation" and item[0] == zeros
            for w, k, item in stress
        ):
            stress.append(
                (
                    "DADA2",
                    "truncation",
                    (zeros, "No fixed cut is a stress test for 16S.", DADA),
                )
            )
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
            if not items:
                raise ValueError(
                    "No feasible 16S truncation with sufficient overlap. Check --amplicon-length or provide reviewed truncation values in workflows.tsv."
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
        if (
            sum(r["role"] == "choice" for r in runs)
            + math.prod(map(len, menu.values()))
            > options["max_pipelines"]
        ):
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
    if not options.get("no_workflow_splits"):
        for row in list(runs):
            if row["role"] == "choice":
                for role in ("half1", "half2"):
                    runs.append(
                        {
                            **row,
                            "role": role,
                            "baseline": False,
                            "run": row["run"] + "_" + role,
                        }
                    )
    if sum(r["role"] in ("choice", "stress") for r in runs) > 4096:
        raise ValueError(
            "Limit workflow experiments to 4096 runs including stress tests."
        )
    for level in levels:
        if (
            level["setting"] == "minsize"
            and level["reason"] == "Minimum abundance for centroid discovery."
        ):
            if level["value"] == "4":
                level.update(
                    reason="Lower minimum used in a published 16S sediment study.",
                    source="https://pmc.ncbi.nlm.nih.gov/articles/PMC8236954/",
                )
            else:
                level["reason"] = "VSEARCH UNOISE default abundance."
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


def dada(libs, config, opts, tmp, assign):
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
                "--trace_reads=" + ("2" if assign else "0"),
                "--chimera=" + config["chimera"],
                "--seed=" + str(opts["seed"]),
            ],
            tmp,
        )
    if assign:
        for r in tables.rows(dest / "assignments.tsv"):
            assign(r["sample"], int(r["fragment"]), r["target"])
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


def cluster(libs, workflow, cfg, opts, tmp, assign):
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
        cfg.get("identity", cfg.get("assignment_identity")),
        "--maxaccepts",
        0 if cfg.get("assignment_search") == "best" else 1,
        "--maxrejects",
        0 if cfg.get("assignment_search") == "best" else 32,
        "--maxhits",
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
    for i, (s, row) in enumerate(filtered.items()):
        if assign and row:
            for label, seq, _ in reads.records(tmp / f"filtered{i}.fq"):
                target = mapping.get(seq.decode().upper())
                if target:
                    assign(s, int(label), target)
        for f, n in row.items():
            if f in mapping:
                counts[s][mapping[f]] += n
    return counts, stages


def prepared(libs, inventory, opts, tmp):
    """Use the same fragment positions and complementary halves for every method."""
    from contextlib import ExitStack

    import numpy as np

    sources = {"choice": []}
    if not opts.get("no_workflow_splits"):
        sources.update(half1=[], half2=[])
    for i, (lib, meta) in enumerate(zip(libs, inventory)):
        n = meta["available"]
        if len(sources) > 1 and n < 2:
            raise ValueError("Split controls need at least two fragments per sample")
        rng = np.random.default_rng([opts["seed"], i])
        mask = np.arange(n) < n // 2
        rng.shuffle(mask)
        with ExitStack() as stack:
            files = {}
            for role in sources:
                entry = dict(Accession=lib["Accession"], Fastq2="")
                files[role] = []
                for side in range(2 if lib["Fastq2"] else 1):
                    path = tmp / f"{i}-{role}-{side}.fq"
                    entry["Fastq" + str(side + 1)] = str(path)
                    files[role].append(stack.enter_context(path.open("wb")))
                sources[role].append(entry)
            for j, pair in enumerate(
                reads.paired_records(lib["Fastq1"], lib["Fastq2"] or None)
            ):
                for side, (_, seq, q) in enumerate(pair):
                    record = b"@%d\n%s\n+\n%s\n" % (j, seq, q)
                    files["choice"][side].write(record)
                    if len(sources) > 1:
                        files["half1" if mask[j] else "half2"][side].write(record)
    return sources


def execute(libs, design, opts, inventory, traces):
    with TemporaryDirectory() as tmp:
        sources = prepared(libs, inventory, opts, Path(tmp))
        return run_grid(sources, design, opts, inventory, traces)


def run_grid(sources, design, opts, inventory, traces):
    matrices, tracking, mappings, errors = {}, [], {}, {}
    sizes = {r["sample"]: r["available"] for r in inventory}
    for row in design:
        run, w = row["run"], row["workflow"]
        role = row["role"]
        libs = sources.get(role, sources["choice"])
        totals = {
            s: (n // 2 if role == "half1" else n - n // 2 if role == "half2" else n)
            for s, n in sizes.items()
        }
        if role == "choice":
            from array import array

            labels = {"Lost": 0}
            indexes = {s: array("I", [0]) * n for s, n in sizes.items()}

            def assign(sample, j, seq):
                if j < 0 or j >= sizes[sample] or indexes[sample][j]:
                    raise ValueError("Invalid or duplicate fragment")
                indexes[sample][j] = labels.setdefault(seq, len(labels))
        else:
            assign = None
        cfg = {k: v[1] for k, v in json.loads(row["configuration"]).items()}
        try:
            with TemporaryDirectory() as folder:
                tmp = Path(folder)
                counts, stages = (
                    dada(libs, cfg, opts, tmp, assign)
                    if w == "DADA2"
                    else cluster(libs, w, cfg, opts, tmp, assign)
                )
        except (ValueError, subprocess.SubprocessError) as exc:
            errors[run] = str(exc)
            continue
        if assign:
            names = list(labels)
            for s, c in counts.items():
                if Counter(names[j] for j in indexes[s] if j) != c:
                    raise ValueError("Fragment assignments disagree with native counts")
            traces[run] = (names, indexes)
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


def genus_tables(folder, native, opts, verified_genus=None):
    """Map native variants before projection, using one reference for every workflow."""
    reference = next(
        (folder / n for n in ("genus.fa.gz", "genus.fa") if (folder / n).is_file()),
        None,
    )
    manual = folder / "genus.tsv"
    if not reference and not manual.is_file():
        return None
    if (
        sum((folder / n).is_file() for n in ("genus.fa.gz", "genus.fa", "genus.tsv"))
        != 1
    ):
        raise ValueError("Supply just one genus.tsv or DADA2 genus training FASTA.")
    from . import spread

    # DADA2 can break taxonomic ties randomly even after set.seed().
    if verified_genus is not None:
        manual = verified_genus
    if manual.is_file():
        taxonomy = {}
        for r in tables.rows(manual, ["feature", "genus"]):
            if (
                r["feature"] in taxonomy
                or not r["feature"].strip()
                or r["genus"] == "Lost"
            ):
                raise ValueError(
                    "Use unique native identifiers and valid genera in genus.tsv"
                )
            taxonomy[r["feature"]] = r["genus"].strip() or "Unassigned"
    else:
        seqs = sorted(
            {
                r["feature"]
                for r in tables.rows(native)
                if r["feature"] not in spread.RESERVED
            }
        )
        if any(set(s.upper()) - set("ACGTN") for s in seqs):
            raise ValueError(
                "Training FASTA requires native DNA sequences. Supply genus.tsv for other identifiers."
            )
        with TemporaryDirectory() as td:
            tmp = Path(td)
            (tmp / "seq").write_text("\n".join(seqs) + "\n")
            code = """args <- commandArgs(TRUE)
set.seed(as.integer(args[2]))
x <- readLines("seq")
a <- dada2::assignTaxonomy(x, args[1], minBoot=50, multithread=1)
stopifnot("Genus" %in% colnames(a), identical(rownames(a), x))
writeLines(ifelse(is.na(a[,"Genus"]), "Unassigned", a[,"Genus"]), "result")"""
            invoke(["Rscript", "--vanilla", "-e", code, reference, opts["seed"]], tmp)
            taxonomy = dict(
                zip(seqs, (tmp / "result").read_text().splitlines(), strict=True)
            )
    matrices = {}
    for r in tables.rows(native):
        if r.get("stage", "final") != "final":
            continue
        c = matrices.setdefault(r["run"], {"final": {}})["final"].setdefault(
            r["sample"], Counter()
        )
        f = r["feature"]
        key = f if f in spread.RESERVED else taxonomy.setdefault(f, "Unassigned")
        c[key] += float(r["count"])
    return matrices, taxonomy


def genus_comparison(
    folder, root, opts, design, blocks, sections, traces, errors, verified_genus=None
):
    from . import sensitivity, stability

    native = root / "native_counts.tsv"
    result = (
        genus_tables(folder, native, opts, verified_genus) if native.exists() else None
    )
    if result is None:
        return {}, []
    matrices, taxonomy = result
    for run, reason in errors.items():
        if reason:
            matrices.pop(run, None)
    if matrices:
        tables.write_rows(root / "genus_counts.tsv", sensitivity.long_rows(matrices))
    status, samples, _ = sensitivity.output_rows(design, matrices, errors, {})
    inputs = dict(run_status=status, sample_metrics=samples)
    if opts["case"]:
        inputs.update(
            stability.compare(
                folder,
                design,
                matrices,
                blocks,
                opts["case"],
                opts["control"],
                opts["seed"],
                opts["da_draws"],
                opts["gamma"],
                include_halves=True,
            )
        )
    mapped = {
        i: ([taxonomy.get(f, "Unassigned") if f != "Lost" else f for f in labels], a)
        for i, (labels, a) in traces.items()
    }
    result, warnings = compare(
        folder, design, matrices, blocks, opts, inputs, set(), mapped
    )
    for k in ("pipeline_effects", "conclusions", "conclusion_runs"):
        if k in inputs:
            result[k] = inputs[k]
    for table in result.values():
        for r in table:
            r["dataset"] += " · genus"
    result["genus_map"] = [
        dict(feature=f, genus=g) for f, g in sorted(taxonomy.items())
    ]
    result["genus_status"] = status
    result["genus_coverage"] = samples
    return result, ["Genus comparison · " + w for w in warnings]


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


def matched_changes(d, ids, configs, groups, full, names, weights, traces, out):
    """Attribute changes only to pairs that differ at a single workflow setting."""
    from collections import defaultdict

    from . import joint

    sizes = defaultdict(Counter)
    pairs = defaultdict(list)
    for w, idx in groups.items():
        for k, x, y in joint.contrasts([configs[i] for i in idx]):
            i, j = idx[x], idx[y]
            pairs[w, k].append((i, j))
            for s, weight in zip(names, weights):
                a, b = full[i][s], full[j][s]
                na, nb = sum(a.values()), sum(b.values())
                features = a.keys() | b.keys()
                values = sizes[w, k]
                values["counts"] += weight * sum(
                    abs(a.get(f, 0) - b.get(f, 0)) for f in features
                )
                values["depth"] += weight * abs(na - nb)
                values["richness"] += weight * abs(len(a) - len(b))
                values["zeros"] = values["richness"]
                values["detection"] += weight * len(a.keys() ^ b.keys())
                values["composition"] += (
                    50
                    * weight
                    * sum(abs(a.get(f, 0) / na - b.get(f, 0) / nb) for f in features)
                )
                for u, v, old, new in ((i, j, a, b), (j, i, b, a)):
                    missing = {f: n for f, n in old.items() if f not in new}
                    if not missing:
                        continue
                    paths = joint.trace_zero(traces, ids[u], ids[v], s, missing, k)
                    for f, routes in paths.items():
                        for (fate, target), n in routes.items():
                            out["read_fates"].append(
                                dict(
                                    dataset=d,
                                    step=w + " · " + k,
                                    option_a=ids[u],
                                    option_b=ids[v],
                                    sample=s,
                                    feature=f,
                                    fate=fate,
                                    destination=target,
                                    reads=n,
                                )
                            )
    return pairs, sizes


def summarize_grid(
    d, metric, gram, configs, groups, out, pairs, sizes, noise=None, unsupported=()
):
    rows = list(partition(gram, groups, configs))
    ref = (
        {}
        if noise is None
        else {
            (r["workflow"], r["source"]): r["variance"]
            for r in partition(noise, groups, configs)
            if r["workflow"] not in unsupported
        }
    )
    for r in rows:
        key = r["workflow"], r["source"]
        r["matched_pairs"] = len(pairs.get(key, []))
        r["mean_change"] = (
            sizes[key][metric] / len(pairs[key])
            if key in pairs and metric in sizes[key]
            else ""
        )
        r["split_variance"] = ref.get(key, "")
        r["noise_pct_of_total"] = (
            100 * ref[key] / r["total"] if key in ref and r["total"] else ""
        )
        out["workflow_shares"].append(dict(dataset=d, outcome=metric, **r))

    def leader(data, w):
        ranks = [
            r
            for r in data
            if r["workflow"] == w
            and r["source"] != "Interactions"
            and r["variance"] > 0
        ]
        return max(ranks, key=lambda r: r["variance"])["source"] if ranks else ""

    for w, idx in groups.items():
        top = leader(rows, w)
        for k in configs[idx[0]]:
            levels = sorted({configs[i][k] for i in idx})
            if len(levels) < 2:
                continue
            for level in levels:
                subset = {**groups, w: [i for i in idx if configs[i][k] != level]}
                trial = list(partition(gram, subset, configs))
                after = leader(trial, w)
                out["workflow_omissions"].append(
                    dict(
                        dataset=d,
                        outcome=metric,
                        workflow=w,
                        setting=k,
                        omitted=joint_label(level),
                        original_leader=top,
                        new_leader=after,
                        changed=after != top,
                        leader_fixed=k == top and len(levels) == 2,
                        between_pct=trial[0]["share_pct"],
                        remaining_shares=json.dumps(
                            {
                                r["source"]: r["share_pct"]
                                for r in trial
                                if r["workflow"] == w
                            },
                            sort_keys=True,
                        ),
                    )
                )


def joint_label(level):
    return " · ".join(level)


def compare(folder, design, matrices, blocks, opts, sections, depth_only, traces=None):
    from collections import defaultdict

    import numpy as np

    from . import joint, spread

    parsed = joint.normalize(design, folder)
    # Only eligible primary runs receive group-zero flags. Keep one export schema.
    for result in sections.get("pipeline_effects", []):
        result["zero_group"] = ""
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
        early = [
            r["sample"] for r in sections.get("sampling", []) if r.get("early_decline")
        ]
        if early:
            warnings.append(
                f"{d} · Quality declines at least 20 bases earlier than typical in: {', '.join(early)}. Review quality_bins.tsv."
            )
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
                    failed=sum(statuses[ids[i]] == "failed" for i in idx),
                    empty=sum(statuses[ids[i]] == "empty" for i in idx),
                )
            )
        incomplete = {
            w
            for w, idx in groups.items()
            if any(statuses[ids[i]] != "finished" for i in idx)
        }
        if incomplete:
            warnings.append(
                f"{d} · Incomplete main grids excluded from shares: {', '.join(sorted(incomplete))}. Completed runs and affected samples remain in run_status.tsv."
            )
            keep = [i for i, r in enumerate(rows) if r["workflow"] not in incomplete]
            if not keep:
                continue
            ids = [ids[i] for i in keep]
            configs = [configs[i] for i in keep]
            groups = defaultdict(list)
            for j, i in enumerate(keep):
                groups[rows[i]["workflow"]].append(j)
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

        weights = [1 / len(sizes) / sizes[u] for u in units]
        pairs, magnitudes = (
            ({}, {})
            if d in depth_only
            else matched_changes(
                d, ids, configs, groups, full, names, weights, traces or {}, out
            )
        )
        linked = {
            (r["workflow"], tuple(parsed[r["run"]].items()), r["role"]): r["run"]
            for r in design
            if r["dataset"] == d
        }
        by_id = {r["run"]: r for r in rows}
        halves_ids = [
            [
                linked.get((by_id[i]["workflow"], tuple(parsed[i].items()), role))
                for i in ids
            ]
            for role in ("half1", "half2")
        ]
        unsupported = {
            w
            for w, idx in groups.items()
            if any(
                statuses.get(h[i]) != "finished"
                or sorted(matrices[h[i]]["final"]) != names
                for h in halves_ids
                for i in idx
            )
        }
        if unsupported:
            warnings.append(
                f"{d} · Split controls missing, failed or empty for {', '.join(sorted(unsupported))}. Overall noise unavailable."
            )
            unsupported.add("All")
        controls = []
        if set(groups) - unsupported:
            for half in halves_ids:
                # Equal placeholders preserve array coordinates only. Never report their reference.
                controls.append(
                    [
                        full[i]
                        if by_id[ids[i]]["workflow"] in unsupported
                        else {
                            s: {
                                f: v
                                for f, v in x.items()
                                if f not in spread.RESERVED and v
                            }
                            for s, x in matrices[r]["final"].items()
                        }
                        for i, r in enumerate(half)
                    ]
                )
        for metric in (
            ("depth",)
            if d in depth_only
            else ("counts", "composition", "depth", "richness", "zeros", "detection")
        ):
            gram = np.zeros((len(ids), len(ids)))
            noise = np.zeros_like(gram) if controls else None
            for s, u in zip(names, units):
                samples = [x[s] for x in full]
                universe = (
                    features
                    if metric == "zeros"
                    else sorted({f for x in samples for f in x})
                )
                halves = [[v[s] for v in x] for x in controls]
                if halves and metric not in ("depth", "richness", "zeros"):
                    universe = sorted(
                        set(universe) | {f for x in halves for y in x for f in y}
                    )
                g, reference = joint.sample_grams(samples, universe, halves, metric)
                if reference is not None:
                    noise += reference / (len(sizes) * sizes[u])
                gram += g / (len(sizes) * sizes[u])
            summarize_grid(
                d,
                metric,
                gram,
                configs,
                groups,
                out,
                pairs,
                magnitudes,
                noise,
                unsupported,
            )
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
            for key, matches in pairs.items():
                magnitudes[key]["findings"] = sum(
                    int((z[i] != z[j]).sum()) for i, j in matches
                )
            missing = set(unsupported)
            q = {
                (r["run"], r["feature"]): r["p_adj_bh"]
                for r in sections["pipeline_effects"]
                if r["dataset"] == d
            }
            controls_encoded = []
            for half in halves_ids:
                encoded = np.zeros((len(ids), len(sig), 3))
                for i, run in enumerate(half):
                    workflow = by_id[ids[i]]["workflow"]
                    if workflow in missing:
                        continue
                    present = {
                        f
                        for c in matrices[run]["final"].values()
                        for f, n in c.items()
                        if n
                    }
                    for j, f in enumerate(sig):
                        if f in present and q.get((run, f), "") == "":
                            missing.update((workflow, "All"))
                            break
                        state = 0 if f not in present else 1 + int(q[run, f] < 0.05)
                        encoded[i, j, state] = 1
                controls_encoded.append(encoded.reshape(len(ids), -1))
            delta = (controls_encoded[0] - controls_encoded[1]) / 2
            summarize_grid(
                d,
                "findings",
                (x @ x.T) / 2,
                configs,
                groups,
                out,
                pairs,
                magnitudes,
                delta @ delta.T,
                missing,
            )
    return dict(out), warnings
