"""Prepare pinned nf-core commands and read ASV outputs without executing a shell."""

import csv
import gzip
import json
import random
import re
import shlex
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

from . import reads, tables

VERSION = "3.2.0"
PARAMETERS = {
    "denoising": {"sample_inference"},
    "read_use": {"mergepairs_strategy"},
    "clustering": {"vsearch_cluster", "vsearch_cluster_id"},
    "trimming": {"trunclenf", "trunclenr", "truncq"},
    "filtering": {"max_ee", "max_ee_r", "min_len"},
    "primers": {"cutadapt_min_overlap", "cutadapt_max_error_rate"},
}


def flags(entry):
    step = entry["step"]
    tool = {"primers": "cutadapt", "clustering": "vsearch"}.get(step, "dada2")
    if entry["tool"].lower() != tool or step not in PARAMETERS:
        raise ValueError(
            "Use cutadapt for primers, VSEARCH for clustering, or DADA2 for trimming, filtering, denoising or read_use"
        )
    args = []
    enums = {
        "sample_inference": ("independent", "pooled", "pseudo"),
        "mergepairs_strategy": ("merge", "concatenate", "consensus"),
        "vsearch_cluster": ("true", "false"),
    }
    seen = set()
    for item in entry["setting"].split():
        name, _, value = item.partition("=")
        if name in PARAMETERS[step] and name not in seen and name in enums:
            if value not in enums[name]:
                raise ValueError(f"Expected {name} from {enums[name]}")
            seen.add(name)
            if name != "vsearch_cluster":
                args.extend(["--" + name, value])
            elif value == "true":
                args.append("--vsearch_cluster")
            continue
        if (
            name not in PARAMETERS[step]
            or name in seen
            or not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value)
        ):
            raise ValueError(
                f"Use name=value from {sorted(PARAMETERS[step])} once per parameter"
            )
        seen.add(name)
        if name == "vsearch_cluster_id":
            if not 0 < float(value) <= 1:
                raise ValueError("Cluster identity must be in (0, 1]")
        elif name == "cutadapt_max_error_rate":
            if float(value) > 1:
                raise ValueError("Primer error rate must be between zero and one")
        elif not value.isdigit() or (
            int(value) == 0 and name not in ("truncq", "trunclenf", "trunclenr")
        ):
            raise ValueError(f"Invalid integer for {name}")
        args.extend(["--" + name, value])
    if "vsearch_cluster_id" in seen and "--vsearch_cluster" not in args:
        raise ValueError("Cluster identity requires vsearch_cluster=true")
    return args


def split_sheet(root, sheet, seed):
    """Two streaming passes give an exact random partition with bounded memory."""
    halves = [[], []]
    for i, row in enumerate(tables.rows(sheet, ["sample", "fastq_1"]), 1):
        files = [Path(row[k]) for k in ("fastq_1", "fastq_2") if row.get(k)]
        if not row["fastq_1"] or any(
            not p.is_absolute() or not p.is_file() for p in files
        ):
            raise ValueError("Splitting requires absolute paths to local FASTQ files")
        n = sum(1 for _ in reads.paired_records(*files))
        if n < 2:
            raise ValueError("Need at least two fragments per sample to split")
        rng = random.Random(f"{seed}:{row['sample']}")
        remaining = n // 2
        with ExitStack() as stack:
            handles = {}
            for h in range(2):
                part = row.copy()
                for j in range(len(files)):
                    path = root / f"sample{i}_half{h + 1}_R{j + 1}.fastq.gz"
                    part[f"fastq_{j + 1}"] = str(path.resolve())
                    handles[h, j] = stack.enter_context(
                        gzip.GzipFile(path, "xb", mtime=0)
                    )
                halves[h].append(part)
            for k, pair in enumerate(reads.paired_records(*files)):
                if k >= n:
                    raise ValueError("FASTQ length changed while splitting")
                h = int(rng.randrange(n - k) >= remaining)
                remaining -= h == 0
                for j, (label, seq, quality) in enumerate(pair):
                    handles[h, j].write(
                        b"@" + label + b"\n" + seq + b"\n+\n" + quality + b"\n"
                    )
            if k + 1 != n:
                raise ValueError("FASTQ length changed while splitting")
    sheets = [sheet]
    for h, rows in enumerate(halves, 1):
        sheets.append(root / f"half{h}.tsv")
        tables.write_rows(sheets[-1], rows)
    return sheets


def prepare(
    root, sections, sheets, primers, trimmed, profile, split_reads=False, seed=42
):
    if len(sheets) not in (1, 3) or not sections.get("design"):
        raise ValueError(
            "Provide choices and one full samplesheet, optionally followed by two half sheets"
        )
    if trimmed:
        if primers or any(r["step"] == "primers" for r in sections["choices"]):
            raise ValueError("Cannot combine already-trimmed reads and primer options")
        fixed = ["--skip_cutadapt"]
    else:
        if (
            not primers
            or len(primers) != 2
            or any(not re.fullmatch("[ACGTRYSWKMBDHVN]+", s.upper()) for s in primers)
        ):
            raise ValueError("Supply two --primers or confirm --already-trimmed")
        fixed = ["--primer_fwd", primers[0], "--primer_rev", primers[1]]
    fixed.append("--skip_taxonomy")
    samples = None
    if len({f.resolve() for f in sheets}) != len(sheets):
        raise ValueError("Full and half samplesheets must be distinct")
    for sheet in sheets:
        ids = [r["sample"] for r in tables.rows(sheet, ["sample", "fastq_1"])]
        if (
            not ids
            or len(ids) != len(set(ids))
            or not all(ids)
            or (samples and set(ids) != samples)
        ):
            raise ValueError("Use matching unique sample names in every ampliseq sheet")
        samples = set(ids)
    opts = {r["id"]: flags(r) for r in sections["choices"]}
    if any("--mergepairs_strategy" in v for v in opts.values()) and any(
        not r.get("fastq_2") for sheet in sheets for r in tables.rows(sheet)
    ):
        raise ValueError("Merge strategies require paired FASTQs")
    if split_reads:
        sheets = split_sheet(root, sheets[0], seed)
    commands = []
    sections["design"] = [
        r
        for r in sections["design"]
        if len(sheets) == 3 or not r["role"].startswith("half")
    ]
    for r in sections["design"]:
        sheet = sheets[{"half1": 1, "half2": 2}.get(r["role"], 0)]
        run = r["run"]
        args = [
            "nextflow",
            "run",
            "nf-core/ampliseq",
            "-r",
            VERSION,
            "-profile",
            profile,
            "-w",
            str((root.parent / (root.name + "-work") / run).resolve()),
            "--input",
            str(sheet.resolve()),
            "--outdir",
            str((root / "results" / run).resolve()),
            *fixed,
        ]
        for choice in json.loads(r["configuration"]).values():
            args.extend(opts[choice])
        commands.append(
            dict(
                run=run,
                version=VERSION,
                clustered=int("--vsearch_cluster" in args),
                sheet_sha256=reads.fingerprint(sheet),
                command=shlex.join(args),
            )
        )
    sections["ampliseq"] = commands
    sections["expected_samples"] = [dict(sample=s) for s in sorted(samples)]
    with tables.output(root / "run-ampliseq.sh") as stream:
        stream.write("#!/usr/bin/env bash\nset -euo pipefail\nfailed=0\n")
        for row in commands:
            stream.write(row["command"] + " || failed=1\n")
        stream.write('exit "$failed"\n')


def sequences(path):
    result = {}
    with path.open(encoding="utf8") as stream:
        name = None
        for line in stream:
            if line.startswith(">"):
                name = line[1:].strip().split(" ")[0].split("\t")[0]
                if not name or name in result:
                    raise ValueError("Duplicate or empty ASV identifier")
                result[name] = ""
            elif line.strip():
                if not name:
                    raise ValueError("Expected FASTA header")
                result[name] += line.strip().upper()
    if not result or not all(re.fullmatch("[ACGTN]+", s) for s in result.values()):
        raise ValueError("Invalid ASV sequence")
    return result


def read_run(folder, samples, clustered=False):
    seq = sequences(
        folder / ("ASV_post_clustering_filtered.fna" if clustered else "ASV_seqs.fasta")
    )
    cols = {s: Counter() for s in sorted(samples)}
    with (
        folder
        / ("ASV_post_clustering_filtered.table.tsv" if clustered else "ASV_table.tsv")
    ).open(encoding="utf-8-sig") as f:
        rows = csv.reader(f, delimiter="\t")
        header = next(rows, [])[1:]
        if not header or len(header) != len(set(header)):
            raise ValueError("Invalid ASV header")
        by_feature = set(header) == samples
        if not by_feature and set(header) != set(seq):
            raise ValueError("ASV columns do not match samples or FASTA identifiers")
        seen = set()
        for row in rows:
            if (
                len(row) != len(header) + 1
                or row[0] in seen
                or row[0] not in (seq if by_feature else samples)
            ):
                raise ValueError("Invalid or duplicate ASV table row")
            seen.add(row[0])
            for col, val in zip(header, row[1:]):
                if not val.isdigit():
                    raise ValueError("Expected nonnegative ASV counts")
                feature, sample = (row[0], col) if by_feature else (col, row[0])
                if int(val):
                    cols[sample][seq[feature]] += int(val)
        if seen != (set(seq) if by_feature else samples):
            raise ValueError("Incomplete ASV table")
    return cols, seq


def load(folder, design):
    samples = {
        r["sample"] for r in tables.rows(folder / "expected_samples.tsv", ["sample"])
    }
    clustered = {
        r["run"]
        for r in tables.rows(folder / "ampliseq.tsv", ["run"])
        if r.get("clustered") == "1"
    }
    matrices, mapping, status = {}, {}, {}
    for r in design:
        run = r["run"]
        if not re.fullmatch(r"R[0-9]+", run):
            raise ValueError("Expected a generated ampliseq run ID")
        try:
            subdir = "vsearch_cluster" if run in clustered else "dada2"
            cols, seq = read_run(
                folder / "results" / run / subdir, samples, run in clustered
            )
        except (ValueError, OSError) as exc:
            status[run] = (
                "Missing ampliseq ASV files" if isinstance(exc, OSError) else str(exc)
            )
            continue
        matrices[run] = {"final": cols}
        mapping.update({(run, f): s for f, s in seq.items()})
    if not matrices:
        raise ValueError(
            "No complete ampliseq results. Check results/R…/dada2/ASV_table.tsv and ASV_seqs.fasta"
        )
    return design, matrices, [], mapping, status
