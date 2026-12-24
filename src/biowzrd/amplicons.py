"""Small, matched amplicon experiments with shared upstream results."""

import hashlib
import json
import random
import subprocess
from array import array
from collections import Counter
from functools import lru_cache
from importlib.resources import as_file
from pathlib import Path
from tempfile import TemporaryDirectory

from . import reads, tables, tools

COMPLEMENT = bytes.maketrans(b"ACGTN", b"TGCAN")
EE = [10 ** ((33 - q) / 10) for q in range(127)]


def synthetic(seed):
    rng = random.Random(seed)
    ref = [bytes(rng.choices(b"ACGT", k=100)) for i in range(6)]
    for index in range(2):
        samples, truth = {}, {}
        for i in range(6):
            name = f"S{i + 1}"
            pairs = []
            truth[name] = Counter()
            for k in range(600):
                j = rng.choices(
                    range(6),
                    weights=(
                        [50, 28, 13, 6, 2, 1] if index else [28, 25, 20, 12, 10, 5]
                    ),
                )[0]
                truth[name][f"Group {j + 1}"] += 1
                seq = ref[j]
                mates = []
                for side in [seq[:72], seq[::-1].translate(COMPLEMENT)[:72]]:
                    tail = 0 if k % 8 == 0 else rng.randrange(0, 7 + index * 5)
                    q = bytes([rng.choice([60, 66, 71])]) * (72 - tail) + b"&" * tail
                    if tail and rng.random() < 0.4:
                        side = side[:-1] + rng.choice([b"A", b"C", b"G", b"T"])
                    mates.append((side, q))
                pairs.append(tuple(mates))
            samples[name] = pairs
        yield (
            "Synthetic " + str(index + 1),
            samples,
            truth,
            {s.decode(): f"Group {i + 1}" for i, s in enumerate(ref)},
        )


def collect(folder, limit=5000, seed=42, inventory=None):
    samples = {}
    for row in reads.inventory(folder):
        sample = row["Accession"]
        rng = random.Random(f"{seed}:{sample}")
        pairs = []
        n = 0
        for n, pair in enumerate(
            reads.paired_records(row["Fastq1"], row["Fastq2"] or None), 1
        ):
            j = n - 1 if n <= limit else rng.randrange(n)
            if j < limit:
                item = (n, tuple((s.upper(), q) for _, s, q in pair))
                if n <= limit:
                    pairs.append(item)
                else:
                    pairs[j] = item
        if not pairs:
            raise ValueError(f"No fragments for {sample}")
        samples[sample] = [p for _, p in sorted(pairs)]
        if inventory is not None:
            inventory.append(
                dict(
                    sample=sample,
                    available=n,
                    analyzed=len(pairs),
                    sampled_out=n - len(pairs),
                    seed=seed,
                )
            )
    if len({len(p[0]) for p in samples.values()}) > 1:
        raise ValueError("Separate single-end and paired libraries")
    return samples


def levels(paired, external, dada):
    grid = {
        "trimming": [
            ("none", 0),
            ("fixed tail", 3),
            ("fixed tail", 6),
            ("quality tail", 15),
            ("quality tail", 25),
        ],
        "filtering": [
            ("mean quality", 20),
            ("mean quality", 25),
            ("expected errors", 1),
            ("expected errors", 2),
        ],
        "read_use": [("forward", 0)],
        "denoising": [("exact minimum", 1), ("exact minimum", 2), ("exact minimum", 4)],
    }
    if paired:
        grid["read_use"] += [("overlap", 12), ("overlap", 20), ("join", 0)]
    if external:
        grid["denoising"] += [
            ("VSEARCH UNOISE", 2),
            ("VSEARCH UNOISE", 4),
            ("VSEARCH OTU", 0.97),
            ("VSEARCH OTU", 0.99),
        ]
    if dada:
        grid["denoising"] += [("DADA2", "independent"), ("DADA2", "pooled")]
    return grid


CODES = bytes.maketrans(b"ACGT", bytes((1, 2, 4, 8)))


def overlap(s, q, r, p, minimum, rate):
    # One-hot bases make every substitution flip exactly two bits.
    left = int.from_bytes(s.translate(CODES), "little")
    right = int.from_bytes(r.translate(CODES), "little")
    for k in range(min(len(s), len(r)), minimum - 1, -1):
        mask = (1 << (8 * k)) - 1
        changes = ((left >> (8 * (len(s) - k))) ^ (right & mask)).bit_count() // 2
        if changes > int(rate * k):
            continue
        seq, qual = bytearray(s), bytearray(q)
        for i in range(k):
            j = len(s) - k + i
            if p[i] > q[j]:
                seq[j], qual[j] = r[i], p[i]
        return ((bytes(seq) + r[k:], bytes(qual) + p[k:]),)
    return ()


def process(pair, step, method, v, rate=0.1):
    if step == "trimming":
        result = []
        for s, q in pair:
            if method == "fixed front":
                if v >= len(s):
                    return ()
                result.append((s[v:], q[v:]))
                continue
            n = (
                min(v, len(q))
                if method == "truncate"
                else len(q)
                if method == "none"
                else len(q) - v
                if method == "fixed tail"
                else len(q.rstrip(bytes(range(33, 33 + v))))
            )
            if n < 1:
                return ()
            result.append((s[:n], q[:n]))
        return tuple(result)
    if step == "filtering":
        for s, q in pair:
            if b"N" in s or (
                sum(q) < (33 + v) * len(q)
                if method == "mean quality"
                else sum(EE[c] for c in q) > v
            ):
                return ()
        return pair
    if method == "forward":
        return pair[:1]
    (s, q), (r, p) = pair
    r, p = r[::-1].translate(COMPLEMENT), p[::-1]
    if method == "join":
        return ((s + b"NNNNNNNNNN" + r, q + b"!!!!!!!!!!" + p),)
    return overlap(s, q, r, p, v, 0 if method == "exact overlap" else rate)


class Assigned(dict):
    """Counts with the denoiser's mapping, before downstream projection."""

    clusters = None
    fragments = None


def vsearch(data, method, v, threads):
    pooled = Counter()
    for row in data.values():
        pooled.update(row)
    if not pooled:
        return data
    seqs = sorted(pooled, key=lambda s: (-pooled[s], s))
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        with (path / "unique.fa").open("w") as stream:
            for i, s in enumerate(seqs):
                stream.write(f">{i};size={pooled[s]};\n{s}\n")
        opt = (
            ["--cluster_unoise", "unique.fa", "--minsize", str(v)]
            if method.endswith("UNOISE")
            else ["--cluster_size", "unique.fa", "--id", str(v)]
        )
        run = subprocess.run(
            [
                "vsearch",
                *opt,
                "--sizein",
                "--uc",
                "clusters.uc",
                "--threads",
                str(threads),
                "--minseqlength",
                "1",
                "--quiet",
            ],
            cwd=tmp,
            capture_output=True,
            text=True,
        )
        if run.returncode:
            raise ValueError(run.stderr[-250:])
        mapping = {}
        with (path / "clusters.uc").open() as stream:
            for line in stream:
                fields = line.split("\t")
                if fields[0] in ("H", "S"):
                    original = seqs[int(fields[8].split(";")[0])]
                    mapping[original] = (
                        original
                        if fields[0] == "S"
                        else seqs[int(fields[9].split(";")[0])]
                    )
        out = Assigned({s: Counter() for s in data})
        out.clusters = mapping
        for s, row in data.items():
            for f, n in row.items():
                if f in mapping:
                    out[s][mapping[f]] += n
        return out


def dada2(data, pool, seed, threads, order="random", trace=False):
    with TemporaryDirectory() as tmp, as_file(tools.asset("run_dada2.R")) as script:
        d = Path(tmp)
        manifest = []
        for i, (s, pairs) in enumerate(data.items()):
            fq = d / f"{i}.fq"
            with fq.open("wb") as f:
                for j, ((seq, q),) in enumerate(pairs):
                    f.write(f"@{j}\n".encode() + seq + b"\n+\n" + q + b"\n")
            manifest.append(dict(Bioproject="study", RunAccession=s, Fastq1=str(fq)))
        tables.write_rows(d / "samples.tsv", manifest)
        run = subprocess.run(
            [
                "Rscript",
                "--vanilla",
                str(script.resolve()),
                "study",
                "samples.tsv",
                str(threads),
                ".",
                "-",
                f"--pool={pool}",
                f"--seed={seed}",
                "--chimera=none",
                f"--order={order}",
                f"--trace_reads={int(trace)}",
            ],
            cwd=d,
            capture_output=True,
            text=True,
        )
        if run.returncode:
            raise ValueError("DADA2: " + run.stderr[-220:].replace(str(d), "<work>"))
        rows = Assigned({s: Counter() for s in data})
        if trace:
            rows.fragments = {s: {} for s in data}
            for r in tables.rows(d / "assignments.tsv"):
                s, i = r["sample"], int(r["fragment"])
                if i in rows.fragments[s] or not 0 <= i < len(data[s]):
                    raise ValueError("Invalid DADA2 fragment ID")
                rows.fragments[s][i] = r["target"]
        for r in tables.rows(d / "counts.tsv"):
            for s in data:
                if int(r[s]):
                    rows[s][r["feature"]] = int(r[s])
        if trace and any(Counter(rows.fragments[s].values()) != rows[s] for s in data):
            raise ValueError("DADA2 assignments disagree with the count matrix")
        return rows


def frequencies(data):
    return {
        s: Counter(pair[0][0].decode() for pair in pairs) for s, pairs in data.items()
    }


def evaluate(data, method, value, threads, seed):
    rows = frequencies(data)
    if method.startswith("VSEARCH"):
        return vsearch(rows, method, value, threads)
    return {
        s: Counter({f: x for f, x in row.items() if x >= value})
        for s, row in rows.items()
    }


def project(counters, reference, strict=False):
    if not reference:
        return {s: row.copy() for s, row in counters.items()}, {}
    lookup = {}
    out = {}
    for name, row in counters.items():
        out[name] = Counter()
        for seq, n in row.items():
            if seq not in lookup:
                ends = seq.split("N" * 10)
                hits = (
                    {reference[seq]}
                    if strict and seq in reference
                    else set()
                    if strict
                    else {
                        label
                        for ref, label in reference.items()
                        if ref.startswith(ends[0])
                        and (len(ends) == 1 or ref.endswith(ends[-1]))
                    }
                )
                lookup[seq] = next(iter(hits)) if len(hits) == 1 else "Unassigned"
            out[name][lookup[seq]] += n
    return out, lookup


def align_features(design, matrices, mappings):
    """Project a dataset and its controls onto one forward-coordinate window."""
    runs = {r["run"] for r in design}
    offsets = {}
    start, stop = 0, None
    for row in design:
        run = row["run"]
        trim = json.loads(row.get("configuration", "{}")).get("trimming")
        front = 0
        if isinstance(trim, list) and trim[:1] == ["fixed front"]:
            if len(trim) != 2 or type(trim[1]) is not int or trim[1] < 0:
                raise ValueError("Expected a nonnegative fixed front offset")
            front = trim[1]
        for stage, cols in matrices.get(run, {}).items():
            offset = 0 if stage == "immediate" and row["step"] == "primers" else front
            offsets[run, stage] = offset
            if row.get("role") in ("matched", "stress") or (row.get("workflow") and row.get("role")!="choice"):
                continue
            start = max(start, offset)
            for counts in cols.values():
                ends = Counter()
                for seq, n in counts.items():
                    if seq not in ("Unassigned", "Lost") and n:
                        end = len(seq.upper().partition("NNNNNNNNNN")[0])
                        ends[offset + end] += n
                # Avoid letting one short outlier set the resolution of every run.
                total, covered = sum(ends.values()), 0
                for end in sorted(ends, reverse=True):
                    covered += ends[end]
                    if covered * 100 >= 95 * total:
                        stop = end if stop is None else min(stop, end)
                        break
    stop = min(stop or 0, start + 200)
    if stop - start < 50:
        return None
    labels = {}
    assigned = {}

    @lru_cache(maxsize=8192)
    def identify(seq, offset):
        if offset > start:
            return "Unassigned"
        region = seq.upper().partition("NNNNNNNNNN")[0][start - offset : stop - offset]
        if len(region) != stop - start or set(region).difference("ACGT"):
            return "Unassigned"
        label = "SR-" + hashlib.sha256(region.encode()).hexdigest()[:12]
        if labels.setdefault(label, region) != region:
            raise ValueError("Shared region identifier collision")
        return label

    for (run, stage), offset in offsets.items():
        for sample, counts in matrices[run][stage].items():
            projected = Counter()
            for seq, n in counts.items():
                if seq in ("Lost", "Unassigned"):
                    projected[seq] += n
                    continue
                label = identify(seq, offset)
                assigned[run, seq] = label
                projected[label] += n
            matrices[run][stage][sample] = projected
    for key, sequence in mappings.items():
        if key[0] in runs and sequence not in ("Lost", "Unassigned"):
            mappings[key] = assigned.get((key[0], sequence), "Unassigned")
    return dict(start=start + 1, end=stop, features=labels)


def uchime(rows, threads):
    pooled = Counter()
    for r in rows.values():
        pooled.update(r)
    if not pooled:
        return rows
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        with (path / "unique.fa").open("w") as stream:
            for i, (s, n) in enumerate(pooled.most_common()):
                stream.write(f">{i};size={n};\n{s}\n")
        run = subprocess.run(
            [
                "vsearch",
                "--uchime_denovo",
                "unique.fa",
                "--nonchimeras",
                "kept.fa",
                "--fasta_width",
                "0",
                "--threads",
                str(threads),
                "--quiet",
            ],
            cwd=tmp,
            capture_output=True,
            text=True,
        )
        if run.returncode:
            raise ValueError(run.stderr[-250:])
        keep = {
            s.strip()
            for s in (path / "kept.fa").read_text().splitlines()
            if not s.startswith(">")
        }
        return {
            s: Counter({f: n for f, n in x.items() if f in keep})
            for s, x in rows.items()
        }


def trim_primers(raw, primers, method, mismatches):
    def trim(pair):
        result = []
        for (seq, q), primer in zip(pair, primers):
            n = len(primer)
            if len(seq) <= n or (
                method == "anchored"
                and sum(a != b for a, b in zip(seq, primer)) > mismatches
            ):
                return ()
            result.append((seq[n:], q[n:]))
        return tuple(result)

    return {s: [p for pair in reads if (p := trim(pair))] for s, reads in raw.items()}


def read_choices(rows, grid):
    """Validate native FASTQ settings against the tools available in this run."""
    options, details, names = {}, {}, set()
    for r in rows:
        step, tool, value, name = (r[k] for k in ("step", "tool", "setting", "id"))
        if step == "minimum_count":
            step = "denoising"
        if step not in grid:
            raise ValueError(f"Unknown step {step}. Available steps: {', '.join(grid)}")
        allowed = {t for t, _ in grid[step]}
        if step == "trimming":
            allowed.update(("fixed front", "truncate"))
        if step == "read_use" and "overlap" in allowed:
            allowed.add("exact overlap")
        if tool not in allowed:
            raise ValueError(f"{step}: choose one of {', '.join(sorted(allowed))}")
        if tool in (
            "fixed front",
            "truncate",
            "fixed tail",
            "exact minimum",
            "overlap",
            "exact overlap",
            "minimum length",
            "VSEARCH UNOISE",
            "quality tail",
            "mean quality",
        ):
            value = int(value)
            if value < (0 if tool == "minimum length" else 1) or (
                tool in ("mean quality", "quality tail") and value > 93
            ):
                raise ValueError(f"Invalid setting for {tool}")
        elif tool in ("expected errors", "VSEARCH OTU"):
            value = float(value)
            if not 0 < value < float("inf") or (tool == "VSEARCH OTU" and value > 1):
                raise ValueError(f"Invalid setting for {tool}")
        else:
            lookup = {str(v): v for t, v in grid[step] if t == tool}
            if value not in lookup:
                raise ValueError(f"{tool}: choose {', '.join(lookup)}")
            value = lookup[value]
        option = tool, value
        if name in names or (step, option) in details:
            raise ValueError("Duplicate choice ID or setting")
        names.add(name)
        options.setdefault(step, []).append(option)
        details[step, option] = r
    if any(set(r.get("excludes", "").split()) - names for r in rows):
        raise ValueError("Unknown incompatible choice ID")
    return options, details


def fragment_map(raw, prev, indices, inferred, final, mapping):
    """A negative index marks a correction to another denoised sequence."""
    labels = {"Lost": 0, "Unassigned": 1}
    samples = {}
    for s, pairs in prev.items():
        codes = array("i", [0]) * len(raw[s])
        observed = Counter()
        for i, (index, pair) in enumerate(zip(indices[s], pairs)):
            seq = pair[0][0].decode()
            if getattr(inferred, "fragments", None) is not None:
                target = inferred.fragments[s].get(i)
            elif getattr(inferred, "clusters", None) is not None:
                target = inferred.clusters.get(seq)
            else:
                target = seq
            if target not in final[s]:
                continue
            observed[target] += 1
            code = labels.setdefault(mapping.get(target, target), len(labels))
            codes[index] = -code if target != seq else code
        if observed != final[s]:
            raise ValueError("Fragment assignments disagree with the retained counts")
        samples[s] = codes
    return list(labels), samples


def sweep(
    dataset,
    raw,
    reference,
    backgrounds,
    seed,
    threads,
    external,
    dada,
    steps,
    primers=None,
    databases=None,
    custom=None,
    rate=0.1,
    joint=False,
    max_pipelines=360,
    traces=None,
    matched_runs=20,
):
    rng = random.Random(seed)
    paired = len(next(iter(raw.values()))[0]) == 2
    grid = levels(paired, external, dada)
    primary = list(grid)
    if primers:
        if len(primers) != 1 + paired:
            raise ValueError("Provide one primer per mate")
        grid["primers"] = [("fixed trim", 0), ("anchored", 0), ("anchored", 1)]
    if external:
        grid["chimera"] = [("none", 0), ("VSEARCH UCHIME", 1)]
    if dada:
        grid["errors"] = [("DADA2", "input"), ("DADA2", "random")]
    if databases and len(databases) > 1:
        grid["database"] = [(name, "as supplied") for name in databases]
    if reference:
        grid["classifier"] = [("exact match", 0), ("unique prefix", 0)]
    grid["offtarget"] = [
        ("minimum length", 0),
        ("minimum length", 50),
        ("minimum length", 75),
    ]
    overrides, details = read_choices(custom or [], grid)
    grid.update(overrides)
    real = [opt for opt in grid["denoising"] if opt[0] != "exact minimum"]
    if joint and real and "denoising" not in overrides:
        grid["denoising"] = real

    def valid(plan):
        entries = [details[k, v] for k, v in plan.items() if (k, v) in details]
        ids = {r["id"] for r in entries}
        return not any(
            ids.intersection(r.get("excludes", "").split()) for r in entries
        ) and not (plan["read_use"][0] == "join" and plan["denoising"][0] == "DADA2")

    minimum_only = all(t == "exact minimum" for t, v in grid["denoising"])
    if steps and "minimum_count" in steps and not minimum_only:
        raise ValueError("Use denoising when comparing external tools")
    selected = (
        [("denoising" if k == "minimum_count" else k) for k in steps]
        if steps
        else [k for k in (overrides or primary) if len(grid[k]) > 1]
    )
    if (
        joint
        and not steps
        and "database" in grid
        and "database" not in selected
        and len(grid["database"]) > 1
    ):
        selected.append("database")
    if not selected:
        raise ValueError("Provide at least two settings for a step")

    if len(set(selected)) != len(selected) or any(
        len(grid.get(k, [])) < 2 for k in selected
    ):
        raise ValueError(
            f"Invalid or repeated step in {selected}. Available here: {', '.join('minimum_count' if k == 'denoising' and minimum_only else k for k in grid if len(grid[k]) > 1)}"
        )
    halves = [{}, {}]
    for s, pairs in raw.items():
        order = list(pairs)
        random.Random(f"{seed}:halves:{s}").shuffle(order)
        halves[0][s], halves[1][s] = order[::2], order[1::2]
    for bg in range(1, 2 if joint else backgrounds + 1):
        frozen = {k: rng.choice(grid[k]) for k in primary}
        frozen["denoising"] = rng.choice(real or grid["denoising"])
        frozen.update(
            primers=("fixed trim", 0),
            chimera=("none", 0),
            errors=("DADA2", "random"),
            classifier=("unique prefix", 0),
            database=(next(iter(databases)) if databases else "default", "as supplied"),
            offtarget=("minimum length", 0),
        )
        if dada and frozen["read_use"][0] == "join" and "read_use" not in overrides:
            frozen["read_use"] = grid["read_use"][0]
        for _ in range(1000):
            frozen.update({k: rng.choice(v) for k, v in overrides.items()})
            if real and "denoising" not in overrides:
                frozen["denoising"] = rng.choice(real)
            if valid(frozen):
                break
        else:
            raise ValueError(
                "No compatible FASTQ background. Check choices.tsv and excludes."
            )

        @lru_cache(maxsize=12)
        def upstream(source, primer, choices):
            if not choices:
                prev = [raw, raw, *halves][source]
                indices = {s: range(len(x)) for s, x in prev.items()}
                if not primers:
                    return prev, [], indices
                history = []
                step = "primers"

                def apply(pair):
                    values = trim_primers({"s": [pair]}, primers, *primer)["s"]
                    return values[0] if values else ()
            else:
                prev, history, indices = upstream(source, primer, choices[:-1])
                step = primary[len(choices) - 1]

                def apply(pair):
                    return process(pair, step, *choices[-1], rate)

            nxt, kept = {}, {}
            for s, pairs in prev.items():
                nxt[s], kept[s] = [], array("I")
                for index, pair in zip(indices[s], pairs):
                    if result := apply(pair):
                        nxt[s].append(result)
                        kept[s].append(index)
            return (
                nxt,
                history
                + [
                    (
                        step,
                        {s: len(v) for s, v in prev.items()},
                        {s: len(v) for s, v in nxt.items()},
                    )
                ],
                kept,
            )

        @lru_cache(maxsize=16)
        def finish(source, primer, choices, order):
            prev, history, indices = upstream(source, primer, choices[:-1])
            method, v = choices[-1]
            result = (
                dada2(prev, v, seed, threads, order, traces is not None and source == 0)
                if method == "DADA2"
                else evaluate(prev, method, v, threads, seed)
            )
            return result, history + [
                (
                    "minimum_count" if minimum_only else "denoising",
                    {s: len(v) for s, v in prev.items()},
                    {s: sum(r.values()) for s, r in result.items()},
                )
            ]

        def error_method():
            allowed = [option for option in grid["denoising"] if option[0] == "DADA2"]
            if not allowed:
                raise ValueError(
                    "Comparing error learning requires a DADA2 denoising choice"
                )
            return frozen["denoising"] if frozen["denoising"] in allowed else allowed[0]

        def jobs():
            if joint:
                from .design import joint_runs

                varying = {k: grid[k] for k in selected}
                if "errors" in varying and "denoising" not in varying:
                    frozen["denoising"] = error_method()

                def compatible(part):
                    plan = {**frozen, **part}
                    return valid(plan) and (
                        "errors" not in varying or plan["denoising"][0] == "DADA2"
                    )

                for i, part, role in joint_runs(
                    varying, compatible, seed, max_pipelines, matched_runs
                ):
                    source = {"half1": 2, "half2": 3}.get(role, 0)
                    yield (
                        i,
                        "joint",
                        ("pipeline", i),
                        role,
                        source,
                        {**frozen, **part},
                    )
                return
            for step in selected:
                base = dict(frozen)
                if step == "errors":
                    base["denoising"] = error_method()
                design = [
                    ("choice", 0, opt)
                    for opt in grid[step]
                    if valid({**base, step: opt})
                ]
                design += [
                    (role, i, base[step])
                    for role, i in (
                        ("repeat1", 0),
                        ("repeat2", 1),
                        ("half1", 2),
                        ("half2", 3),
                    )
                ]
                for role, source, option in design:
                    plan = {**base, step: option}
                    yield bg, step, option, role, source, plan

        for context, step, option, role, source, plan in jobs():
            choices = tuple(plan[k] for k in primary)
            info = dict(
                dataset=dataset,
                background=str(context),
                step="minimum_count" if minimum_only and step == "denoising" else step,
                tool=option[0],
                setting=str(option[1]),
                role=role,
                reason=details.get((step, option), {}).get(
                    "reason",
                    "Predeclared pilot levels for retention and feature sensitivity",
                ),
                configuration=json.dumps(
                    {
                        ("minimum_count" if minimum_only and k == "denoising" else k): v
                        for k, v in plan.items()
                        if k in grid
                    },
                    sort_keys=True,
                ),
            )
            try:
                final, history = finish(
                    source, plan["primers"], choices, plan["errors"][1]
                )
                if step in primary[:3] or step == "primers":
                    cut = 0 if step == "primers" else primary.index(step) + 1
                    immediate = frequencies(
                        upstream(source, plan["primers"], choices[:cut])[0]
                    )
                else:
                    immediate = final
                inferred = final
                for stage in ("chimera", "offtarget"):
                    before = {s: sum(r.values()) for s, r in final.items()}
                    if stage == "chimera" and plan[stage][1]:
                        final = uchime(final, threads)
                    if stage == "offtarget" and plan[stage][1]:
                        final = {
                            s: Counter(
                                {
                                    f: n
                                    for f, n in row.items()
                                    if len(f) >= plan[stage][1]
                                }
                            )
                            for s, row in final.items()
                        }
                    if stage in grid:
                        history = history + [
                            (
                                stage,
                                before,
                                {s: sum(r.values()) for s, r in final.items()},
                            )
                        ]
                    if step == stage:
                        immediate = final
                ref = databases[plan["database"][0]] if databases else reference
                strict = plan["classifier"][0] == "exact match"
                output, mapping = project(final, ref, strict)
                if traces is not None and role in ("choice", "matched"):
                    prev, _, indices = upstream(source, plan["primers"], choices[:-1])
                    traces[context] = fragment_map(
                        raw, prev, indices, inferred, final, mapping
                    )
                direct, early = ({}, {}) if joint else project(immediate, ref, strict)
                if ref:
                    before = {s: sum(r.values()) for s, r in final.items()}
                    history = history + [
                        (
                            "classification",
                            before,
                            {
                                s: sum(x.values()) - x["Unassigned"]
                                for s, x in output.items()
                            },
                        )
                    ]
                yield (
                    info,
                    {"final": output}
                    if joint
                    else {"immediate": direct, "final": output},
                    history,
                    {**early, **mapping},
                    "",
                )
            except (ValueError, OSError, subprocess.SubprocessError) as exc:
                yield info, {}, [], {}, str(exc)
        upstream.cache_clear()
        finish.cache_clear()
