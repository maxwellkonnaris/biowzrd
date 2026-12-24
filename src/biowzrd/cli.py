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

from . import (
    __version__,
    archives,
    assays,
    automation,
    compare,
    expression,
    importers,
    inspectors,
    intake,
    matrix,
    pipelines,
    public,
    quality,
    reads,
    registry,
    reports,
    tables,
    tools,
    workflow,
)


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


def parser():
    p = automation.Parser(
        prog="biowzrd",
        description="Discover studies, check sequencing files and analyze count matrices.",
        epilog="Try biowzrd demo, export the browser app with biowzrd studio -o app.html, or use biowzrd schema for automation.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    p.add_argument(
        "--json", action="store_true", help="Versioned JSON results and errors for automation"
    )
    sub = p.add_subparsers(required=True, dest="command", metavar="COMMAND")

    def cmd(name, desc, example=""):
        return sub.add_parser(
            name,
            help=desc,
            description=desc,
            epilog=("Example: biowzrd " + name + " " + example) if example else None,
        )

    def joint_options(c):
        c.add_argument("--joint",action="store_true",help="Compare combinations together and allocate total variation (analysis extra)")
        c.add_argument("--max-pipelines",type=positive,default=360,help="Maximum number of balanced estimation pipelines, excluding controls and extra matches")
        c.add_argument("--matched-runs",type=int,default=20,help="Up to this many extra one-step comparison runs per sampled grid (0 disables)")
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

    c = cmd(
        "get",
        "Enter a study ID or a public HTTPS file link. Preview the files, then download and check them together.",
        "GSE52778 --execute -o airway",
    )
    c.add_argument("source", help="Study ID or public file URL")
    c.add_argument(
        "--build",
        choices=public.BUILDS,
        default=public.BUILDS[0],
        help="Genome build for GEO counts only",
    )
    c.add_argument(
        "--execute", action="store_true", help="Download the listed files and run quality checks"
    )
    c.add_argument(
        "--metadata-only",
        action="store_true",
        help="Save archive records and inventory without bulk files. GEO retrieves the Series Matrix.",
    )
    c.add_argument("--plan-id", help="Require the same file list as a previous preview")
    out(c)
    c=cmd("design","Review an assay guide or build a matched design from a choices table.","--assay bulk -o study-plan")
    c.add_argument("--assay",choices=["amplicon","shotgun","bulk","singlecell","post"],default="amplicon")
    joint_options(c)
    c.add_argument("--choices",type=Path,help="Optional table with id, step, tool, setting, reason and optional excludes")
    c.add_argument("--dataset",default="Study")
    c.add_argument("--ampliseq",nargs="+",type=Path,help="nf-core samplesheet, optionally followed by two matching half sheets")
    c.add_argument("--split-reads",action="store_true",help="Write balanced complementary FASTQ halves for one local ampliseq sheet")
    c.add_argument("--primers",nargs="+",help="Forward and reverse primers for ampliseq")
    c.add_argument("--already-trimmed",action="store_true",help="Confirm input to ampliseq has primers removed")
    c.add_argument("--profile",choices=["docker","singularity","apptainer","conda"],default="docker")
    c.add_argument("--backgrounds",type=positive,default=10)
    c.add_argument("--seed",type=positive,default=42)
    out(c)
    c=cmd("sensitivity", "Separate variation across tools from variation within tools. Supply an amplicon FASTQ folder, sparse run tables, or the synthetic pilot.", "--demo -o step-review")
    joint_options(c)
    c.add_argument("--workflows",action="store_true",help="Compare complete, primer-free DADA2, UNOISE and OTU workflows. Uses all reads and requires local tools.")
    c.add_argument("--amplicon-length",type=positive,help="Longest expected primer-free insert in bases. Required for paired workflows.")
    c.add_argument("--plan-only",action="store_true",help="Inspect the full workflow grid and quality profiles before running tools.")
    c.add_argument("--no-workflow-splits",action="store_true",help="Omit complementary half runs to reduce workflow runtime. No noise estimate will be reported.")
    c.add_argument("--finding-draws",type=positive,help="Optional biological bootstrap refits of joint ALDEx3 shares, at least 20")
    c.add_argument("--inputs",type=Path,help="Folder of paired or single amplicon reads, or design.tsv and counts.tsv")
    c.add_argument("--demo",action="store_true",help="Generate two synthetic communities with known sample profiles")
    c.add_argument("--assay",choices=["amplicon","shotgun","bulk","singlecell","post"],default="amplicon")
    c.add_argument("--backgrounds",type=positive,default=10,help="Frozen configurations for raw data")
    c.add_argument("--steps",nargs="+",help="Steps to compare, e.g. trimming filtering read_use minimum_count, denoising with external tools, or database with multiple references")
    c.add_argument("--reads-per-sample",type=positive,help="Pilot only. Seeded sample of up to this many fragments per FASTQ library (default 5000). Put custom choices.tsv in the input folder.")
    c.add_argument("--max-mismatch-rate",type=float,default=0.1,help="Fraction of discordant bases allowed in a paired overlap (0 to 0.2)")
    c.add_argument("--export-run",help="Write the named run's final matrix as BIOM and R-ready TSV")
    c.add_argument("--case",help="Case group in groups.tsv for ALDEx3 across pipelines")
    c.add_argument("--control",help="Reference group in groups.tsv")
    c.add_argument("--da-draws",type=positive,default=128,help="Monte Carlo draws per ALDEx3 fit")
    c.add_argument("--gamma",type=float,default=0.5,help="ALDEx3 scale uncertainty")
    c.add_argument("--vsearch",action="store_true",help="Include installed VSEARCH UNOISE and OTU clustering")
    c.add_argument("--dada2",action="store_true",help="Include installed DADA2 via Rscript")
    c.add_argument("--seed",type=positive,default=42)
    c.add_argument("--draws",type=positive,default=500,help="Biological bootstrap resamples")
    c.add_argument("--container-digest",help="Optional user-supplied sha256 image digest")
    c.add_argument("--database-release",help="Optional user-supplied reference release")
    threads(c)
    out(c)
    c = cmd(
        "benchmark",
        "Compare preprocessing choices on the same samples. Use count matrices, a FASTQ folder or the built-in example.",
        "--matrices original.tsv filtered.tsv -o sensitivity",
    )
    c.add_argument("--matrices", type=Path, nargs="+", help="One count matrix per method, feature rows and sample columns. Add one path per line.")
    c.add_argument("--labels", nargs="+", help="Optional method names in matrix order, one per line")
    c.add_argument("--design", type=Path, help="Optional table with method and one column per processing choice")
    c.add_argument("--blocks", type=Path, help="Optional sample and block columns. Average differences within donor or block before testing.")
    c.add_argument("--shared", action="store_true", help="Use only shared IDs and report all exclusions")
    c.add_argument("--directory", type=Path, help="Folder of single-end or paired FASTQs")
    c.add_argument("--feature", choices=["gc","length","quality"], help="Group reads by GC percentage, length or mean Phred")
    c.add_argument("--trim", type=positive, help="Trim trailing bases below this Phred score (default 20)")
    c.add_argument("--min-mean", type=positive, help="Minimum mean read quality for filtering (default 25)")
    c.add_argument("--demo", action="store_true", help="Compare four choices on synthetic reads")
    out(c)
    c = cmd(
        "compare",
        "Compare verified study folders or quality reports. Each sample retains its study label.",
        "--studies study-a study-b -o comparison",
    )
    c.add_argument(
        "--studies",
        required=True,
        type=Path,
        nargs="+",
        help="Two or more completed download or quality folders, one per line",
    )
    c.add_argument(
        "--counts-pca",
        action="store_true",
        help="Use compatible downloaded count matrices for PCA. Confirm identical feature definitions and reference builds first.",
    )
    out(c)
    c = cmd(
        "quality",
        "Audit a study folder, verify downloads and compare sample quality across tools. Save the report outside the input folder.",
        "--directory study -o review",
    )
    c.add_argument(
        "--directory", type=Path, help="Study folder scanned recursively. All files are hashed."
    )
    c.add_argument(
        "--manifest",
        type=Path,
        help="ENA runs table, SHA256SUMS, checksums.json, sources.tsv or previous files.tsv",
    )
    c.add_argument(
        "--metadata", type=Path, help="Optional sample sheet. Defaults to samples.tsv in the study."
    )
    c.add_argument(
        "--counts", type=Path, help="Optional integer matrix. Defaults to counts.tsv in the study."
    )
    c.add_argument("--key", default="Sample", help="Sample ID column")
    c.add_argument("--group", help="Compare within this metadata column, for example Batch")
    c.add_argument("--batch", help="Batch column for group design or QC_role control comparisons")
    c.add_argument(
        "--similarity",
        action="store_true",
        help="Check count-profile similarity using Hellinger distance (up to 100 samples)",
    )
    c.add_argument(
        "--min-q30", type=float, help="Optional minimum Q30 fraction from FASTQ, between 0 and 1"
    )
    c.add_argument(
        "--min-retention", type=float, help="Optional minimum retained read fraction from fastp"
    )
    c.add_argument(
        "--max-freemix", type=float, help="Optional maximum VerifyBamID FREEMIX fraction (0 to 1)"
    )
    c.add_argument(
        "--max-gatk-contamination",
        type=float,
        help="Optional maximum GATK contamination fraction (0 to 1)",
    )
    c.add_argument("--z-limit", type=float, default=3.5, help="Absolute robust z threshold for review")
    c.add_argument(
        "--fail-on",
        choices=["never", "blocker", "review"],
        default="never",
        help="Return a failure status after saving the report",
    )
    c.add_argument("--demo", action="store_true", help="Generate a synthetic study with quality issues")
    out(c)
    c = cmd(
        "catalog",
        "Explore built-in recipes and versioned external workflows. Only --online contacts nf-core.",
        "--online -o library",
    )
    c.add_argument("--query", help="Filter by name or area")
    c.add_argument(
        "--online",
        action="store_true",
        help="Check nf-core for stable releases and flag changed revisions",
    )
    out(c)
    c = cmd(
        "pipeline",
        "Run a local multi-step recipe and save a verified run record.",
        "--recipe example -o first-run",
    )
    c.add_argument(
        "--recipe",
        choices=list(pipelines.recipes()),
        default="example",
        help="Choose a recipe. Names ending in -da require R and ALDEx3.",
    )
    c.add_argument("--inputs", type=Path, help="Folder containing the named recipe inputs")
    c.add_argument("--spec", type=Path, help="Optional custom JSON steps in place of a preset")
    c.add_argument("--group", default="Group", help="Sample sheet condition column")
    c.add_argument("--case", default="B")
    c.add_argument("--control", default="A")
    c.add_argument("--pair", help="Optional matched subject column")
    c.add_argument("--gamma", type=float, default=0.5, help="ALDEx3 clr.sm log2 scale uncertainty")
    c.add_argument("--draws", type=positive, default=2000)
    c.add_argument("--seed", type=positive, default=42)
    out(c)
    c = cmd(
        "replay", "Check a completed pipeline and repeat it in a fresh folder.", "first-run -o repeated"
    )
    c.add_argument("directory", type=Path, help="Original completed pipeline directory")
    c.add_argument("--inputs", type=Path, help="Same input files, optionally in a new location")
    out(c)
    c = cmd("workbench", "Open the complete local tool catalog in a browser.")
    c.add_argument("--workspace", type=Path, default=Path.cwd())
    c.add_argument("--no-browser", action="store_true")
    c.add_argument("--port", type=int, default=0)
    c = cmd(
        "analyze",
        "Combine counts, sample metadata, read quality and optional ALDEx3 tests in one report.",
        "--demo -o example-study",
    )
    c.add_argument("--counts", type=Path, help="Feature rows and one integer count column per sample")
    c.add_argument(
        "--metadata", type=Path, help="One row per sample, with IDs matching the count columns"
    )
    c.add_argument("--directory", type=Path, help="FASTQ folder with basenames matching sample IDs")
    c.add_argument("--key", default="Sample", help="Sample ID column")
    c.add_argument("--group", help="Column defining the groups in your sample sheet")
    c.add_argument("--case", help="Group of interest for a two-group comparison")
    c.add_argument("--control", help="Reference group")
    c.add_argument("--pair", help="Optional subject ID column for paired comparisons")
    c.add_argument("--pseudocount", type=float, help="Positive offset for descriptive CLR only")
    c.add_argument(
        "--min-samples",
        type=positive,
        default=1,
        help="Minimum samples with a nonzero count per feature",
    )
    c.add_argument(
        "--distances", action="store_true", help="Bray–Curtis, Jaccard and optional Aitchison distances"
    )
    c.add_argument("--pca", action="store_true", help="Principal components with NumPy")
    c.add_argument("--hash-inputs", action="store_true", help="Record SHA-256 for each read file")
    c.add_argument("--draws", type=positive, default=2000, help="ALDEx3 Monte Carlo draws")
    c.add_argument(
        "--gamma", type=float, default=0.5, help="ALDEx3 clr.sm scale uncertainty on the log2 scale"
    )
    c.add_argument("--seed", type=positive, default=42)
    c.add_argument("--demo", action="store_true", help="Use synthetic data instead of your files")
    out(c)
    c = cmd("cells", "Summarize a 10x sparse matrix and optionally sum counts by biological sample.")
    c.add_argument(
        "directory",
        type=Path,
        help="Folder with matrix.mtx, features.tsv and barcodes.tsv, optionally gzipped",
    )
    c.add_argument("--metadata", type=Path, help="Optional barcode to sample mapping")
    c.add_argument("--key", default="Barcode")
    c.add_argument("--sample", default="Sample", help="Sample ID column")
    out(c)
    c = cmd(
        "geo",
        "Plan an NCBI GEO raw RNA count and Series Matrix import. Enable execute to download.",
        "GSE52778 --execute -o airway",
    )
    c.add_argument("accession", help="GEO Series ID, for example GSE52778")
    c.add_argument(
        "--build",
        choices=public.BUILDS,
        default=public.BUILDS[0],
        help="Build named on the GEO raw count file",
    )
    c.add_argument(
        "--execute", action="store_true", help="Download both files and create a study report"
    )
    out(c)
    c = cmd("geo-import", "Match a local GEO raw integer matrix to a Series Matrix by GSM accession.")
    c.add_argument("--counts", required=True, type=Path)
    c.add_argument("--series", required=True, type=Path)
    out(c)
    c = cmd(
        "subset",
        "Select samples by exact metadata values. Export aligned counts and sample annotations.",
    )
    c.add_argument("--counts", required=True, type=Path)
    c.add_argument("--metadata", required=True, type=Path, help="Sample sheet with a Sample column")
    c.add_argument("--column", required=True, help="Metadata column, e.g. trait_treatment")
    c.add_argument("--values", nargs="+", required=True, help="Values to keep")
    out(c)
    for name, desc in [
        ("gdc", "Combine GDC STAR raw gene counts with matching annotations."),
        ("quant", "Compare Salmon, kallisto or RSEM abundance estimates without rounding."),
    ]:
        c = cmd(name, desc)
        c.add_argument("directory", type=Path, help="Folder with one file per sample")
        c.add_argument(
            "--metadata",
            required=True,
            type=Path,
            help="Sheet with Sample and File columns. Use filenames without folders.",
        )
        if name == "gdc":
            c.add_argument("--strand", choices=expression.STRANDS, default="unstranded")
        else:
            c.add_argument("--method", required=True, choices=list(expression.FORMATS))
        out(c)
    for name, desc in [
        ("fastqc", "Combine FastQC ZIP reports or summary.txt files."),
        ("peaks", "Compare BED or narrowPeak coverage for 2–50 files on one genome build."),
        ("variants", "Check missingness, filter status and heterozygosity in a genotype VCF."),
        ("methylation", "Summarize sorted Bismark coverage by chromosome and total depth."),
    ]:
        c = cmd(name, desc)
        c.add_argument("directory" if name in ("fastqc", "peaks") else "path", type=Path)
        if name == "methylation":
            c.add_argument("--min-depth", type=positive, default=1)
        out(c)

    c = cmd("featurecounts", "Convert an integer featureCounts export into a count matrix.")
    c.add_argument("path", type=Path)
    out(c)
    c = cmd("enrich", "Test feature-set overrepresentation with a supplied universe.")
    c.add_argument("selected", type=Path, help="Selected IDs, one per line without header")
    c.add_argument("background", type=Path, help="All eligible tested IDs, one per line without header")
    c.add_argument("sets", type=Path, help="Tab-delimited GMT gene sets")
    out(c)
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
    c.add_argument(
        "--names-only", action="store_true", help="Group files without reading the contents."
    )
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
    c = cmd("counts-16s", "Denoise 16S reads with DADA2 and optionally summarize a taxonomy rank.")
    c.add_argument("-i", "--input", type=Path, required=True)
    c.add_argument("--project", required=True)
    c.add_argument("--taxonomy", type=Path,help="Optional DADA2 training FASTA")
    c.add_argument("--use",choices=["auto","forward","merge","join"])
    c.add_argument("--pool",choices=["independent","pooled","pseudo"])
    c.add_argument("--chimera",choices=["none","consensus","pooled","per-sample"])
    c.add_argument("--order",choices=["random","input"])
    c.add_argument("--rank",choices=["Kingdom","Phylum","Class","Order","Family","Genus","Species"])
    for option in ("trunc","reverse-trunc","learn-bases","seed","min-overlap","mismatches","bootstrap"):
        c.add_argument("--"+option,type=positive)
    c.add_argument("--max-ee",type=float)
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
    c = cmd(
        "discover",
        "Search NCBI GEO series or SRA experiment metadata.",
        "geo human adipose RNA --limit 5 -o series.tsv",
    )
    c.add_argument("source", choices=["geo", "sra"])
    c.add_argument("terms", nargs="+", help="Public metadata search terms")
    c.add_argument("--limit", type=positive, default=20)
    out(c)
    c = cmd(
        "combine", "Join per-sample count files from a Sample,Path table.", "files.csv -o counts.tsv"
    )
    c.add_argument("manifest", type=Path)
    c.add_argument("--feature", default="feature")
    c.add_argument("--value", default="count")
    c.add_argument("--fill-zero", action="store_true", help="Treat features absent from a file as zero")
    out(c)
    c = cmd("fastp-report", "Compare fastp summaries across a directory tree.", "qc -o filtering")
    c.add_argument("directory", type=Path)
    out(c)
    c = cmd(
        "studio",
        "Export the standalone browser workbench. Open the HTML file locally.",
        "-o biowzrd.html",
    )
    out(c)
    c = cmd(
        "search",
        "Find ENA studies by title or list runs in a project.",
        "gut microbiome --limit 10 -o studies.tsv",
    )
    c.add_argument("terms", nargs="*", help="Title words, all required")
    c.add_argument("--project", help="Project or secondary study accession")
    c.add_argument("--platform", help="Instrument platform, e.g. ILLUMINA")
    c.add_argument("--layout", choices=["SINGLE", "PAIRED"])
    c.add_argument("--strategy", help="Library strategy, e.g. RNA-Seq")
    c.add_argument("--limit", type=positive, default=25)
    out(c)
    c = cmd(
        "inspect",
        "Summarize a FASTA, FASTQ, VCF, SAM, BED, GFF, GTF or delimited table.",
        "reference.fa.gz",
    )
    c.add_argument("path", type=Path)
    c.add_argument("--format", choices=sorted(set(inspectors.FORMATS.values())))
    c = cmd(
        "study",
        "Check a read directory and build a portable study report.",
        "reads --samples samples.csv -o report",
    )
    c.add_argument("directory", type=Path)
    c.add_argument("--samples", type=Path, help="Optional sample sheet with exactly one row per run")
    c.add_argument("--key", default="Run")
    c.add_argument(
        "--hash-inputs", action="store_true", help="Also compute SHA-256 over each input file"
    )
    out(c)
    c = cmd(
        "audit",
        "Profile missing fields, numeric values and duplicate identifiers.",
        "samples.csv --key Run -o audit",
    )
    c.add_argument("table", type=Path)
    c.add_argument("--key", help="Column whose values should be unique")
    out(c)
    c = cmd(
        "counts",
        "Summarize feature-by-sample count matrices and diversity.",
        "counts.tsv --distances -o analysis",
    )
    c.add_argument("path", type=Path)
    c.add_argument(
        "--min-samples",
        type=positive,
        default=1,
        help="Features must be nonzero in at least this many samples",
    )
    c.add_argument(
        "--distances",
        action="store_true",
        help="Compute pairwise Bray-Curtis and Jaccard dissimilarities",
    )
    c.add_argument(
        "--pseudocount",
        type=float,
        help="Explicit positive value to enable centered log ratios and optional Aitchison distances",
    )
    c.add_argument("--metadata", type=Path)
    c.add_argument("--group", help="Column for descriptive group summaries")
    c.add_argument("--key", default="Sample", help="Metadata sample ID column")
    c.add_argument("--pca", action="store_true", help="Run PCA on fractions or CLR with NumPy")
    out(c)
    c = cmd("verify", "Check completed report files against saved SHA-256 values.", "report")
    c.add_argument("directory", type=Path)
    c = cmd("schema", "Print JSON tool definitions for automation.", "counts")
    c.add_argument("tool", nargs="?")
    c = cmd(
        "request",
        "Read one JSON tool call or an array of calls. Defaults to stdin.",
        "jobs.json --plan",
    )
    c.add_argument("path", nargs="?", default="-")
    c.add_argument(
        "--allow-transfer", action="store_true", help="Permit explicit GEO, HMP and ENA downloads"
    )
    c.add_argument(
        "--plan", action="store_true", help="Validate argument types without running any tools"
    )
    c.add_argument("--keep-going", action="store_true", help="Continue after runtime failures")
    return p


def demo(folder):
    with tools.workdir(folder) as root:
        for mate in (1, 2):
            with gzip.open(root / f"RUN01_R{mate}.fastq.gz", "wt") as f:
                f.write(f"@a/{mate}\nACGT\n+\nIIII\n@b/{mate}\nTTAA\n+\nIIII\n")
        tables.write_rows(root / "samples.csv", [dict(Run="RUN01", Study="Example", Group="A")])
        tables.write_rows(
            root / "counts.tsv",
            [
                {"feature": "A", "S1": 8, "S2": 2, "S3": 5},
                {"feature": "B", "S1": 2, "S2": 8, "S3": 5},
                {"feature": "C", "S1": 0, "S2": 1, "S3": 3},
            ],
        )
        tables.write_rows(root / "inventory.tsv", reads.inspect_directory(root))
        tables.join_metadata(root / "inventory.tsv", root / "samples.csv", root / "merged.tsv")
        row = next(tables.rows(root / "merged.tsv"))
        if (row["reads"], row["bases"], row["Study"]) != ("4", "16", "Example"):
            raise ValueError("Demo validation failed")
    return {"status": "ok", "runs": 1, "reads": 4, "bases": 16, "joined": 1}


def dispatch(a):
    cmd = a.command
    handlers = {
        "get": intake.get,
        "compare": compare.compare,
        "quality": quality.quality,
        "geo": public.geo,
        "geo-import": public.geo_import,
        "subset": public.subset,
        "gdc": expression.gdc,
        "quant": expression.quant,
        "peaks": assays.peaks,
        "variants": assays.variants,
        "methylation": assays.methylation,
        "fastqc": assays.fastqc,
    }
    if cmd == "design":
        from .design import plan
        handlers[cmd] = plan
    if cmd == "sensitivity":
        from .sensitivity import sensitivity
        handlers[cmd] = sensitivity
    if cmd == "benchmark":
        try:
            from .benchmark import benchmark
        except ImportError as exc:
            raise ImportError("Benchmarking needs NumPy. Use the native app or install biowzrd[analysis].") from exc
        handlers[cmd] = benchmark
    if cmd in handlers:
        return handlers[cmd](**{k: v for k, v in vars(a).items() if k not in ("command", "json")})
    if cmd in ("catalog", "pipeline", "replay"):
        fn = {"catalog": registry.catalog, "pipeline": pipelines.run, "replay": pipelines.replay}[cmd]
        return fn(**{k: v for k, v in vars(a).items() if k not in ("command", "json")})
    if cmd == "workbench":
        from .workbench import serve

        return serve(a.workspace, a.no_browser, a.port)
    if cmd in ("analyze", "cells", "featurecounts", "enrich"):
        fn = workflow.analyze if cmd == "analyze" else getattr(importers, cmd)
        return fn(**{k: v for k, v in vars(a).items() if k not in ("command", "json")})
    if cmd == "discover":
        count = tables.write_rows(a.output, archives.discover(a.source, a.terms, a.limit))
        return {"rows": count, "output": str(a.output), "limit_reached": count == a.limit}
    if cmd == "combine":
        return matrix.combine(a.manifest, a.output, a.feature, a.value, a.fill_zero)
    if cmd == "fastp-report":
        return reports.fastp_summary(a.directory, a.output)
    if cmd == "studio":
        return reports.studio(a.output)
    if cmd == "study":
        return reports.study(a.directory, a.output, a.samples, a.key, a.hash_inputs)
    if cmd == "audit":
        return reports.audit(a.table, a.output, a.key)
    if cmd == "verify":
        return reports.verify(a.directory)
    if cmd == "counts":
        return matrix.analyze(
            a.path,
            a.output,
            a.min_samples,
            a.distances,
            a.pseudocount,
            a.metadata,
            a.group,
            a.key,
            a.pca,
        )
    if cmd == "inspect":
        return inspectors.inspect(a.path, a.format)
    if cmd == "search":
        count = tables.write_rows(
            a.output, archives.search(a.terms, a.limit, a.project, a.platform, a.layout, a.strategy)
        )
        return {"rows": count, "output": str(a.output), "limit_reached": count == a.limit}
    if cmd == "schema":
        return automation.catalog(parser(), a.tool)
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


def run_one(args):
    command = args.command
    try:
        result = dispatch(args)
        if result.get("gate_failed"):
            return 1, dict(
                code="quality_gate",
                message=f"Quality threshold reached. Report saved to {result['report']}",
                details=result,
            )
        if result.get("missing"):
            return 1, {
                "code": "missing_runs",
                "message": "Some expected runs are missing",
                "details": result,
            }
        return 0, result
    except ImportError as e:
        if "ALDEx3" in str(e):
            return 2, dict(code="missing_dependency", message=str(e))
        extra = {
            "tree": "tree",
            "tokenize": "ml",
            "embed": "embeddings",
            "counts": "analysis",
            "analyze": "analysis",
        }.get(command)
        return 2, dict(
            code="missing_dependency", message=f"{e}. Install the [{extra}] extra." if extra else str(e)
        )
    except automation.UsageError:
        raise
    except (
        OSError,
        ValueError,
        RuntimeError,
        EOFError,
        zlib.error,
        csv.Error,
        KeyError,
        HTTPException,
        OverflowError,
    ) as e:
        code = (
            "output_exists"
            if isinstance(e, FileExistsError)
            else "not_found"
            if isinstance(e, FileNotFoundError)
            else "invalid_data"
            if isinstance(e, (ValueError, csv.Error, EOFError, zlib.error))
            else "execution_failed"
        )
        return 1, dict(code=code, message=str(e))


def envelope(command, status, data):
    return {
        "schema_version": 1,
        "version": __version__,
        "command": command,
        "ok": status == 0,
        "exit_code": status,
        ("result" if not status else "error"): data,
    }


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    structured = argv[:1] in (["--json"], ["request"])
    command = None
    root = parser()
    try:
        if argv[:1] == ["--json"] and any(x in ("--help", "-h", "--version") for x in argv):
            spec = automation.catalog(root) if "--version" not in argv else {"version": __version__}
            print(json.dumps(envelope("schema", 0, spec)))
            return 0
        args = root.parse_args(argv)
        command = args.command
        if command == "request":
            jobs = automation.load_jobs(args.path, root, args.allow_transfer)
            items = []
            status = 0
            for job in jobs:
                rc, data = (0, {"plan_only": True}) if args.plan else run_one(job)
                items.append(envelope(job.command, rc, data))
                status = max(status, rc)
                if rc and not args.keep_going:
                    break
            result = {"items": items, "skipped": len(jobs) - len(items)}
            if status:
                result.update(code="job_failed", message="One or more calls failed")
        else:
            status, result = run_one(args)
    except automation.UsageError as e:
        status, result = 2, dict(code="invalid_arguments", message=str(e))
    except (OSError, ValueError) as e:
        status, result = 1, dict(code="invalid_request", message=str(e))
    except KeyboardInterrupt:
        status, result = 130, dict(code="interrupted", message="Interrupted")
    if structured:
        print(json.dumps(envelope(command, status, result), allow_nan=False))
    elif not status:
        print(json.dumps(result, allow_nan=False))
    elif result["code"] == "missing_runs":
        print(json.dumps(result["details"]))
    else:
        print(f"biowzrd {command or ''}: {result['message']}", file=sys.stderr)
        if command is None:
            print("Run biowzrd --help for commands.", file=sys.stderr)
    return status


def entrypoint():
    if len(sys.argv) != 1:
        raise SystemExit(main())
    if getattr(sys, "frozen", False) or sys.argv[0].lower().endswith(".pyz"):
        app = Path(sys.executable if getattr(sys, "frozen", False) else sys.argv[0]).resolve()
        folder = app.parent / "biowzrd-workspace"
        try:
            if folder.is_symlink():
                raise ValueError("Choose a regular workspace directory")
            folder.mkdir(exist_ok=True)
        except (OSError, ValueError) as e:
            raise SystemExit(f"{e}. Move biowzrd to a writable project folder.") from e
        raise SystemExit(main(["workbench", "--workspace", str(folder)]))
    raise SystemExit(main(["workbench"]))
