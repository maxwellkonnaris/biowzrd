"""Optional tools. No shell interpolation, implicit job submission or global setup."""

import importlib.util
import json
import re
import shutil
import subprocess
from contextlib import contextmanager
from importlib.resources import as_file, files
from pathlib import Path

from .reads import summarize
from .tables import output, rows, write_rows

TOOLS = {
    "fastp": "qc",
    "jellyfish": "kmers",
    "Rscript": "counts-16s",
    "metaphlan": "profile",
    "motus": "profile",
    "aws": "hmp",
    "sbatch": "cluster jobs",
}
ASSETS = {"theme.R": "plotting", "run_dada2.R": "microbiomecounts"}


def doctor():
    report = {name: shutil.which(name) for name in TOOLS}
    for name in ("Bio", "tokenizers", "sentence_transformers", "numpy", "mcp"):
        report[name] = importlib.util.find_spec(name) is not None
    if report["Rscript"]:
        try:
            result = subprocess.run(
                [report["Rscript"], "--vanilla", "-e", 'cat(requireNamespace("dada2",quietly=TRUE))'],
                capture_output=True,
                text=True,
                timeout=20,
            )
            report["dada2"] = result.returncode == 0 and result.stdout.strip() == "TRUE"
        except (OSError, subprocess.TimeoutExpired):
            report["dada2"] = False
    from .aldex import runtime

    try:
        report["ALDEx3"] = runtime()
    except (ImportError, ValueError, OSError, subprocess.TimeoutExpired) as exc:
        report["ALDEx3"] = {"available": False, "reason": str(exc)}
    return {"core": "ready", "optional": report}


def asset(name):
    file = files("biowzrd").joinpath("resources", name)
    if not file.is_file():
        file = Path(__file__).resolve().parents[2] / ASSETS[name] / name
    return file


@contextmanager
def workdir(destination):
    """Reserve a new output directory. Interrupted runs are clearly marked."""
    root = Path(destination).absolute()
    root.mkdir(parents=True, exist_ok=False)
    marker = root / "INCOMPLETE"
    marker.write_text("Do not use partial results. Retry in a new directory.\n")
    yield root
    marker.write_text("All requested steps finished.\n")
    marker.rename(root / "COMPLETE")


def run(command, root, expected=()):
    binary = shutil.which(command[0])
    if not binary:
        raise ValueError(f"{command[0]} missing. Run biowzrd doctor and check the optional tools guide.")
    args = [str(a) for a in command]
    with (root / "commands.jsonl").open("a", encoding="utf8") as log:
        print(json.dumps(args), file=log)
    with (root / "tools.log").open("ab") as log:
        result = subprocess.run(
            [str(Path(binary).resolve()), *args[1:]], cwd=root, stdout=log, stderr=subprocess.STDOUT
        )
    if result.returncode:
        raise ValueError(f"{command[0]} exited {result.returncode}. See {root / 'tools.log'}")
    for path in expected:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"{command[0]} produced no {path.name}. See {root / 'tools.log'}")


def file_path(value):
    path = Path(value).resolve(strict=True)
    if not path.is_file():
        raise ValueError(f"Expected a file: {path}")
    return path


def external(args):
    tool = args.command
    if tool == "hmp":
        if not re.fullmatch(r"(?:hmp1|ihmp)/[a-zA-Z0-9_/.-]+", args.prefix) or ".." in args.prefix:
            raise ValueError("Use an HMP public data prefix under hmp1/ or ihmp/")
        origin = "s3://hmpdcc/" + args.prefix
        if not args.execute:
            return {"source": origin, "destination": str(args.output), "plan_only": True}
        with workdir(args.output) as root:
            run(
                [
                    "aws",
                    "s3",
                    "cp",
                    origin,
                    str(root / "data"),
                    "--recursive",
                    "--no-sign-request",
                    "--only-show-errors",
                ],
                root,
            )
            if not any(p.is_file() for p in (root / "data").rglob("*")):
                raise ValueError("No HMP objects returned")
        return {"directory": str(root)}
    threads = args.threads
    if tool == "counts-16s":
        table = file_path(args.input)
        taxonomy = file_path(args.taxonomy) if args.taxonomy else "-"
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.project):
            raise ValueError("Invalid project identifier")
        records = []
        for row in rows(table, ["Bioproject", "RunAccession", "Fastq1"]):
            if row["Bioproject"] != args.project:
                continue
            if row.get("SequencingType", "16S") != "16S":
                raise ValueError("Expected 16S samples")
            if not row["RunAccession"].strip() or row.get("Validated", "1") != "1":
                raise ValueError("Expected a nonempty run ID and a validated input")
            row["Fastq1"] = str(file_path(table.parent / row["Fastq1"]))
            if row.get("Fastq2"):
                row["Fastq2"]=str(file_path(table.parent / row["Fastq2"]))
            summarize(row["Fastq1"],row.get("Fastq2") or None)
            records.append(row)
        if (
            not records
            or len({r["RunAccession"] for r in records}) != len(records)
            or len({r["Fastq1"] for r in records}) != len(records)
        ):
            raise ValueError("Project missing or duplicate sample IDs or files")
        options=[f"--{k}={getattr(args,k)}" for k in ("use","pool","chimera","order","trunc","reverse_trunc","max_ee","learn_bases","seed","min_overlap","mismatches","bootstrap","rank") if getattr(args,k,None) is not None]
        with workdir(args.output) as root:
            manifest = root / "input.csv"
            write_rows(manifest, records)
            with as_file(asset("run_dada2.R")) as driver:
                run(
                    ["Rscript", "--vanilla", driver, args.project, manifest, threads, root, taxonomy, *options],
                    root,
                    [root / (args.project + "_dada2_" + s + ".rds") for s in (("counts", "taxa") if args.taxonomy else ("counts",))],
                )
        return {"directory": str(root), "samples": len(records)}
    reads = file_path(args.reads)
    mate = file_path(args.mate) if getattr(args, "mate", None) else None
    if mate and reads.samefile(mate):
        raise ValueError("Mate files must be distinct")
    with workdir(args.output) as root:
        if tool == "qc":
            out = root / "reads_1.fastq.gz"
            expected = [out, root / "fastp.json", root / "fastp.html"]
            cmd = [
                "fastp",
                "-i",
                reads,
                "-o",
                out,
                "--thread",
                threads,
                "--json",
                expected[1],
                "--html",
                expected[2],
                "--dont_overwrite",
            ]
            if mate:
                expected.append(root / "reads_2.fastq.gz")
                cmd += ["-I", mate, "-O", expected[-1]]
            run(cmd, root, expected)
        elif tool == "kmers":
            if reads.suffix.lower() in (".gz", ".bz2"):
                raise ValueError("Jellyfish requires an uncompressed FASTA or FASTQ here")
            counts = root / "counts.jf"
            run(
                [
                    "jellyfish",
                    "count",
                    "-m",
                    args.k,
                    "-s",
                    args.hash_size,
                    "-t",
                    threads,
                    "-o",
                    counts,
                    reads,
                ],
                root,
                [counts],
            )
            run(
                ["jellyfish", "dump", "-c", "-o", root / "counts.txt", counts],
                root,
                [root / "counts.txt"],
            )
        elif tool == "profile":
            out = root / (args.method + ".tsv")
            if args.method == "metaphlan":
                if not args.database or not Path(args.database).is_dir():
                    raise ValueError("Supply an existing MetaPhlAn database directory via --database")
                if "," in str(reads) or (mate and "," in str(mate)):
                    raise ValueError("MetaPhlAn paths cannot contain commas")
                files = str(reads) + ("," + str(mate) if mate else "")
                cmd = [
                    "metaphlan",
                    files,
                    "--input_type",
                    "fastq",
                    "--nproc",
                    threads,
                    "--bowtie2db",
                    Path(args.database).resolve(),
                    "--offline",
                    "-o",
                    out,
                ]
            else:
                pair = ["-f", reads, "-r", mate] if mate else ["-s", reads]
                cmd = ["motus", "profile", *pair, "-c", "-t", threads, "-o", out]
            run(cmd, root, [out])
    return {"directory": str(root)}


def prune(tree, keep, destination):
    from Bio import Phylo
    from Bio.Phylo.NewickIO import NewickError

    try:
        parsed = Phylo.read(tree, "newick")
    except NewickError as exc:
        raise ValueError(f"Invalid Newick tree: {exc}") from exc
    wanted = set(Path(keep).read_text().splitlines())
    wanted = {t.strip() for t in wanted if t.strip()}
    names = [n.name for n in parsed.get_terminals()]
    if len(wanted) < 2 or None in names or len(set(names)) != len(names):
        raise ValueError("Expected unique named tips and at least two requested taxa")
    unknown = wanted - set(names)
    if unknown:
        raise ValueError(f"Unknown tips: {sorted(unknown)[:5]}")
    for node in parsed.get_terminals():
        if node.name not in wanted:
            parsed.prune(node)
    with output(destination) as f:
        Phylo.write(parsed, f, "newick", format_branch_length="%.15g")
    return {"tips": len(wanted)}


def embed(table, model, target, batch):
    from itertools import islice

    from sentence_transformers import SentenceTransformer

    encoder = SentenceTransformer(
        str(Path(model).resolve(strict=True)), local_files_only=True, trust_remote_code=False
    )

    def encoded():
        it = rows(table)
        i = 0
        while chunk := list(islice(it, batch)):
            texts = [" ".join(f"{k}: {v}" for k, v in item.items()) for item in chunk]
            for _, vector in zip(texts, encoder.encode(texts, batch_size=batch), strict=True):
                i += 1
                yield {"row": i, **{f"dim_{j}": float(v) for j, v in enumerate(vector)}}

    return write_rows(target, encoded())
