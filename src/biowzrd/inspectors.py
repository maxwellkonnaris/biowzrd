"""Stream local files for structural summaries without disclosing sequences."""

import math
import re
from collections import Counter
from pathlib import Path

from . import reads, tables

FORMATS = {
    "fa": "fasta",
    "fna": "fasta",
    "fasta": "fasta",
    "fq": "fastq",
    "fastq": "fastq",
    "vcf": "vcf",
    "sam": "sam",
    "bed": "bed",
    "gtf": "gtf",
    "gff": "gff",
    "gff3": "gff",
    "csv": "table",
    "tsv": "table",
    "txt": "table",
}


def fasta(stream):
    sizes = []
    ids = set()
    length = gc = called = ambiguous = 0
    for number, raw in enumerate(stream, 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()
            if not name or name[0] in ids:
                raise ValueError(f"Missing or duplicate FASTA ID on line {number}")
            if ids:
                if not length:
                    raise ValueError(f"Empty sequence before line {number}")
                sizes.append(length)
            ids.add(name[0])
            length = 0
        else:
            if not ids or not re.fullmatch(r"[ACGTURYSWKMBDHVN]+", line, re.I | re.ASCII):
                raise ValueError(f"Expected an IUPAC nucleotide FASTA at line {number}")
            line = line.upper()
            length += len(line)
            n = line.count("G") + line.count("C")
            gc += n
            called += n + line.count("A") + line.count("T")
            ambiguous += line.count("N")
    if not length:
        raise ValueError("Empty FASTA or final sequence")
    sizes.append(length)
    total = sum(sizes)
    cumulative = 0
    for i, size in enumerate(sorted(sizes, reverse=True), 1):
        cumulative += size
        if cumulative * 2 >= total:
            break
    return dict(
        records=len(sizes),
        bases=total,
        minimum=min(sizes),
        maximum=max(sizes),
        n50=size,
        l50=i,
        gc_fraction=gc / called if called else None,
        n_fraction=ambiguous / total,
    )


def annotations(stream, fmt):
    stats = Counter()
    refs = set()
    header = None
    samples = 0
    for n, line in enumerate(stream, 1):
        line = line.rstrip("\r\n")
        if not line or line.startswith("##"):
            if fmt == "gff" and line == "##FASTA":
                break
            continue
        fields = line.split("\t")
        if fmt == "vcf" and line.startswith("#CHROM"):
            if (
                header
                or fields[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                or (len(fields) > 8 and fields[8] != "FORMAT")
                or len(set(fields[9:])) != len(fields[9:])
            ):
                raise ValueError(f"Invalid VCF header at line {n}")
            header = len(fields)
            samples = max(0, header - 9)
            continue
        if (
            line.startswith("#")
            or (fmt == "sam" and line.startswith(("@HD\t", "@SQ\t", "@PG\t", "@RG\t", "@CO\t")))
            or (fmt == "bed" and line.startswith(("track ", "browser ")))
        ):
            continue
        try:
            if fmt == "sam":
                if len(fields) < 11:
                    raise ValueError
                flag, pos, mapq = map(int, (fields[1], fields[3], fields[4]))
                if (
                    not 0 <= flag <= 65535
                    or pos < 0
                    or not 0 <= mapq <= 255
                    or (fields[10] != "*" and len(fields[9]) != len(fields[10]))
                ):
                    raise ValueError
                for title, bit in (
                    ("unmapped", 4),
                    ("secondary", 256),
                    ("duplicate_flag", 1024),
                    ("supplementary", 2048),
                ):
                    stats[title] += int(bool(flag & bit))
                stats["mapped"] += int(not flag & 4)
                ref = fields[2]
            elif fmt == "vcf":
                if (
                    not header
                    or len(fields) != header
                    or int(fields[1]) < 1
                    or not fields[3]
                    or not fields[4]
                ):
                    raise ValueError
                if fields[5] != "." and not math.isfinite(float(fields[5])):
                    raise ValueError
                stats["pass_filter"] += int(fields[6] == "PASS")
                stats["multiallelic"] += int("," in fields[4])
                stats["samples"] = samples
                ref = fields[0]
            else:
                if fmt == "bed":
                    start, end = int(fields[1]), int(fields[2])
                else:
                    if len(fields) != 9:
                        raise ValueError
                    start, end = int(fields[3]) - 1, int(fields[4])
                if start < 0 or end <= start:
                    raise ValueError
                stats["summed_interval_bases"] += end - start
                ref = fields[0]
            if not ref:
                raise ValueError
            if ref != "*":
                refs.add(ref)
            stats["records"] += 1
        except (ValueError, IndexError) as e:
            raise ValueError(f"Invalid {fmt.upper()} row at line {n}") from e
    if not stats["records"]:
        raise ValueError(f"No {fmt.upper()} records")
    return dict(stats, references=len(refs))


def inspect(path, fmt=None):
    path = Path(path)
    plain = path.with_suffix("") if path.suffix.lower() in (".gz", ".bz2") else path
    fmt = fmt or FORMATS.get(plain.suffix[1:].lower())
    if fmt not in FORMATS.values():
        raise ValueError("Unknown format. Specify --format or use a supported filename extension.")
    if fmt == "fastq":
        result = reads.summarize(path)
    elif fmt == "table":
        n = 0
        for n, row in enumerate(tables.rows(path), 1):
            if n == 1:
                cols = list(row)
        if not n:
            raise ValueError("Empty table")
        result = dict(records=n, columns=cols)
    else:
        with tables.open_text(path) as stream:
            result = fasta(stream) if fmt == "fasta" else annotations(stream, fmt)
    return dict(format=fmt, bytes=path.stat().st_size, **result)
