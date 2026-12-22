"""Command line interface for biowzrd."""

import argparse
import csv
import gzip
import json
import sys
import tempfile
import zlib
from http.client import HTTPException
from pathlib import Path

from . import __version__, archives, reads, tables, tools


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


def parser():
    p = argparse.ArgumentParser(
        prog="biowzrd",
        description="Public sequencing data, read integrity and metadata tools.",
        epilog="Start with biowzrd demo. Run biowzrd COMMAND --help for examples and options.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(required=True, dest="command", metavar="COMMAND")

    def cmd(name, desc, example=""):
        return sub.add_parser(
            name,
            help=desc,
            description=desc,
            epilog=("Example: biowzrd " + name + " " + example) if example else None,
        )

    def out(c):
        c.add_argument(
            "-o",
            "--output",
            required=True,
            type=Path,
            help="New output file or directory. Existing results are preserved.",
        )

    def threads(c):
        c.add_argument("-t", "--threads", type=positive, default=1, help="Worker threads (default: 1)")

    c = cmd("demo", "Run a self-contained paired-read and metadata example.", "--output example")
    c.add_argument("-o", "--output", type=Path, help="Keep example files in a new directory.")
    cmd("doctor", "Report optional executables and Python modules as JSON.")
    c = cmd(
        "validate",
        "Check every four-line FASTQ record, optionally checking mate IDs.",
        "reads_R1.fq.gz --mate reads_R2.fq.gz",
    )
    c.add_argument("reads", type=Path)
    c.add_argument("--mate", type=Path)
    c.add_argument("--md5", help="Expected archive MD5 of the first input file")
    c.add_argument("--sha256", help="Expected SHA-256 of the first input file")
    c = cmd("inventory", "Summarize a folder of plain, gzip or bzip2 reads.", "reads -o inventory.tsv")
    c.add_argument("directory", type=Path)
    c.add_argument("--names-only", action="store_true", help="Group files without reading the contents.")
    out(c)
    c = cmd(
        "prepare",
        "Validate a folder and attach read paths to a run manifest.",
        "manifest.csv reads -o ready.csv",
    )
    c.add_argument("manifest", type=Path)
    c.add_argument("directory", type=Path)
    out(c)
    c = cmd("check", "Compare one expected run ID per line with local filenames.", "runs.txt reads")
    c.add_argument("expected", type=Path)
    c.add_argument("directory", type=Path)
    c = cmd(
        "merge",
        "Join a read table to unique sample metadata.",
        "-r inventory.tsv -s runinfo.csv -o merged.tsv",
    )
    c.add_argument("-r", "--read", required=True)
    c.add_argument("-s", "--sample", required=True)
    c.add_argument("--read-key", default="Accession")
    c.add_argument("--sample-key", default="Run")
    c.add_argument("--allow-missing", action="store_true")
    out(c)
    c = cmd(
        "manifest",
        "Map project metadata to runs without dropping unmatched records.",
        "-r runs.tsv -s studies.csv -o manifest.csv",
    )
    c.add_argument("-r", "--run", required=True)
    c.add_argument("-s", "--study", "--silverman", required=True)
    out(c)
    for name, help_text, example in [
        (
            "runs",
            "Get ENA accessions, public file links, sizes and MD5 digests.",
            "ERR164407 -o runs.tsv",
        ),
        ("pubmed", "Look up PubMed publication summaries.", "31452104 -o papers.csv"),
    ]:
        c = cmd(name, help_text, example)
        c.add_argument("ids", nargs="*", help="One or more identifiers")
        c.add_argument("-i", "--input", type=Path, help="Text file with one identifier per line")
        out(c)
    c = cmd(
        "download",
        "Plan ENA downloads. Pass --execute to retrieve and verify the files.",
        "runs.tsv -o reads",
    )
    c.add_argument("manifest", type=Path)
    c.add_argument("--execute", action="store_true")
    out(c)
    for name, label in (("mgnify", "MGnify"), ("mgrast", "MG-RAST")):
        c = cmd(
            name, "Fetch a bounded table of public " + label + " metadata.", "--limit 10 -o samples.tsv"
        )
        c.add_argument("--limit", type=positive, default=100)
        c.add_argument("--experiment", help="Archive-specific experiment or sequence type")
        out(c)
    c = cmd("kegg", "Map KEGG identifiers to NCBI Gene IDs.", "hsa:10458 -o mapping.tsv")
    c.add_argument("code")
    out(c)
    c = cmd(
        "hmp",
        "Plan a public HMP S3 prefix transfer. Use --execute for AWS CLI.",
        "hmp1/hhs/microbiome/16s/analysis/trimmed/ -o hmp-data",
    )
    c.add_argument("prefix")
    c.add_argument("--execute", action="store_true")
    out(c)
    for name, description in [
        ("qc", "Run fastp with HTML and JSON reports."),
        ("kmers", "Count k-mers in uncompressed reads with Jellyfish."),
        ("profile", "Run MetaPhlAn or mOTUs for one sample."),
    ]:
        c = cmd(name, description)
        c.add_argument("reads", type=Path)
        out(c)
        threads(c)
        if name != "kmers":
            c.add_argument("--mate", type=Path)
        else:
            c.add_argument("-k", type=positive, required=True)
            c.add_argument("--hash-size", type=positive, default=1000000)
        if name == "profile":
            c.add_argument("--method", required=True, choices=["metaphlan", "motus"])
            c.add_argument("--database", type=Path, help="Preinstalled MetaPhlAn 4 database directory")
    c = cmd("counts-16s", "Run the bundled single-end DADA2 workflow for one project.")
    c.add_argument("-i", "--input", type=Path, required=True)
    c.add_argument("--project", required=True)
    c.add_argument("--taxonomy", type=Path, required=True)
    out(c)
    threads(c)
    c = cmd("tree", "Prune a Newick tree to a file of tip names with Biopython.")
    c.add_argument("--tree", required=True)
    c.add_argument("--keep", "--prune_to", required=True)
    out(c)
    c = cmd("theme", "Export the bundled ggplot2 theme for use in R.", "-o theme.R")
    out(c)
    c = cmd("tokenize", "Train a byte-pair tokenizer from local FASTA or FASTQ files.")
    c.add_argument("files", nargs="+", type=Path)
    c.add_argument("--vocab-size", type=positive, default=4096)
    out(c)
    c = cmd("embed", "Encode table rows using a locally installed sentence-transformers model.")
    c.add_argument("table")
    c.add_argument("--model", required=True, help="Local model directory")
    c.add_argument("--batch-size", type=positive, default=16)
    out(c)
    return p


def demo(folder):
    with tools.workdir(folder) as root:
        for mate in (1, 2):
            with gzip.open(root / f"RUN01_R{mate}.fastq.gz", "wt") as f:
                f.write(f"@a/{mate}\nACGT\n+\nIIII\n@b/{mate}\nTTAA\n+\nIIII\n")
        tables.write_rows(root / "samples.csv", [dict(Run="RUN01", Study="Example", Group="A")])
        tables.write_rows(root / "inventory.tsv", reads.inspect_directory(root))
        tables.join_metadata(root / "inventory.tsv", root / "samples.csv", root / "merged.tsv")
        row = next(tables.rows(root / "merged.tsv"))
        if (row["reads"], row["bases"], row["Study"]) != ("4", "16", "Example"):
            raise ValueError("Demo validation failed")
    return {"status": "ok", "runs": 1, "reads": 4, "bases": 16, "joined": 1}


def dispatch(a):
    cmd = a.command
    if cmd == "demo":
        if a.output:
            return dict(demo(a.output), directory=str(a.output))
        with tempfile.TemporaryDirectory() as tmp:
            return demo(Path(tmp) / "demo")
    if cmd == "doctor":
        return tools.doctor()
    if cmd == "validate":
        for method in ("md5", "sha256"):
            digest = getattr(a, method)
            if digest and reads.fingerprint(a.reads, method) != digest.lower():
                raise ValueError(f"{method} mismatch for {a.reads}. Input preserved.")
        return reads.summarize(a.reads, a.mate)
    if cmd == "prepare":
        with tempfile.TemporaryDirectory() as tmp:
            inv = Path(tmp) / "inventory.tsv"
            tables.write_rows(inv, reads.inspect_directory(a.directory))
            tables.validate_manifest(a.manifest)
            n = tables.join_metadata(a.manifest, inv, a.output, "RunAccession", "Accession")
        return {"rows": n, "output": str(a.output)}
    if cmd == "check":
        wanted = set(a.expected.read_text(encoding="utf-8-sig").split())
        if not wanted:
            raise ValueError("Empty accession list")
        present = {r["Accession"] for r in reads.inventory(a.directory)}
        return {
            "missing": sorted(wanted - present),
            "unexpected": sorted(present - wanted),
            "found": len(wanted & present),
        }
    if cmd == "download":
        return archives.download(a.manifest, a.output, a.execute)
    if cmd in ("hmp", "qc", "kmers", "counts-16s", "profile"):
        return tools.external(a)
    if cmd == "tree":
        return tools.prune(a.tree, a.keep, a.output)
    if cmd == "theme":
        with tables.output(a.output, binary=True) as f:
            f.write(tools.asset("theme.R").read_bytes())
        return {"output": str(a.output)}
    if cmd == "tokenize":
        from .tokenizer import DNABPETokenizer

        trainer = DNABPETokenizer(vocab_size=a.vocab_size)
        for path in a.files:
            trainer.add_file(str(tools.file_path(path)))
        with tables.output(a.output) as f:
            trainer.train()
            f.write(trainer.tokenizer.to_str())
        return {"output": str(a.output), "vocabulary": trainer.tokenizer.get_vocab_size()}
    if cmd == "embed":
        count = tools.embed(a.table, a.model, a.output, a.batch_size)
    elif cmd == "merge":
        count = tables.join_metadata(
            a.read, a.sample, a.output, a.read_key, a.sample_key, a.allow_missing
        )
    elif cmd == "manifest":
        count = tables.make_manifest(a.run, a.study, a.output)
    else:
        if cmd == "inventory":
            records = (reads.inventory if a.names_only else reads.inspect_directory)(a.directory)
        elif cmd in ("runs", "pubmed"):
            ids = a.ids + (a.input.read_text(encoding="utf-8-sig").split() if a.input else [])
            if not ids:
                raise ValueError("Supply identifiers or --input FILE")
            records = (archives.ena if cmd == "runs" else archives.publications)(ids)
        elif cmd == "kegg":
            records = archives.kegg(a.code)
        else:
            records = archives.samples(cmd, a.limit, a.experiment)
        count = tables.write_rows(a.output, records)
    return {"rows": count, "output": str(a.output)}


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        result = dispatch(args)
    except ImportError as e:
        extra = {"tree": "tree", "tokenize": "ml", "embed": "embeddings"}.get(args.command, "test")
        print(
            f"biowzrd: {e}. Install the [{extra}] extra from the same biowzrd distribution.",
            file=sys.stderr,
        )
        return 2
    except (
        OSError,
        ValueError,
        RuntimeError,
        EOFError,
        zlib.error,
        csv.Error,
        KeyError,
        HTTPException,
    ) as e:
        print(f"biowzrd {args.command}: {e}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("Interrupted.", file=sys.stderr)
        return 130
    print(json.dumps(result, ensure_ascii=False))
    return 1 if result.get("missing") else 0


def entrypoint():
    """Return the same process status when invoked through zipapp."""
    raise SystemExit(main())
