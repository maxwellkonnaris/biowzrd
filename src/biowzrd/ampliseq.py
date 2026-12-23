"""Prepare pinned nf-core commands and read ASV outputs without executing a shell."""

import csv
import json
import re
import shlex
from collections import Counter

from . import reads, tables

VERSION = "3.2.0"
PARAMETERS = {
    "trimming": {"trunclenf", "trunclenr", "truncq"},
    "filtering": {"max_ee", "max_ee_r", "min_len"},
    "primers": {"cutadapt_min_overlap", "cutadapt_max_error_rate"},
}


def flags(entry):
    step = entry["step"]
    tool = "cutadapt" if step == "primers" else "dada2"
    if entry["tool"].lower() != tool or step not in PARAMETERS:
        raise ValueError(
            "ampliseq supports cutadapt primers and DADA2 trimming or filtering"
        )
    args = []
    for item in entry["setting"].split():
        name, _, value = item.partition("=")
        if (
            name not in PARAMETERS[step]
            or "--" + name in args
            or not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value)
        ):
            raise ValueError(
                f"Use name=value from {sorted(PARAMETERS[step])} once per parameter"
            )
        if name == "cutadapt_max_error_rate":
            if float(value) > 1:
                raise ValueError("Primer error rate must be between zero and one")
        elif not value.isdigit() or (
            int(value) == 0 and name not in ("truncq", "trunclenf", "trunclenr")
        ):
            raise ValueError(f"Invalid integer for {name}")
        args.extend(["--" + name, value])
    return args


def prepare(root, sections, sheets, primers, trimmed, profile):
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


def read_run(folder, samples):
    seq = sequences(folder / "ASV_seqs.fasta")
    cols = {s: Counter() for s in sorted(samples)}
    with (folder / "ASV_table.tsv").open(encoding="utf-8-sig") as f:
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
    matrices, mapping, status = {}, {}, {}
    for r in design:
        run = r["run"]
        if not re.fullmatch(r"R[0-9]+", run):
            raise ValueError("Expected a generated ampliseq run ID")
        try:
            cols, seq = read_run(folder / "results" / run / "dada2", samples)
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
