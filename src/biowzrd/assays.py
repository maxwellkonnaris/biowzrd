"""Descriptive QC for processed study files. Coordinates are never converted between builds."""

import csv
import io
import re
import zipfile
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from . import reports, tables, tools
from .public import integer


def records(path):
    with tables.open_text(path) as stream:
        for line in stream:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            yield line.rstrip("\r\n").split("\t")


def union(path):
    intervals = defaultdict(list)
    for i, row in enumerate(records(path), 1):
        if len(row) < 3 or not row[0].strip() or i > 2_000_000:
            raise ValueError("Expected BED intervals, at most two million per file")
        left, right = map(integer, row[1:3])
        if left >= right:
            raise ValueError("BED requires start < end")
        intervals[row[0]].append((left, right))
    if not intervals:
        raise ValueError("No BED intervals")
    for chrom in sorted(intervals):
        bounds = sorted(intervals[chrom])
        left, right = bounds[0]
        for start, end in bounds[1:]:
            if start > right:
                yield chrom, left, right
                left = start
            right = max(right, end)
        yield chrom, left, right


def overlap(a, b):
    i = j = total = 0
    while i < len(a) and j < len(b):
        c, x, y = a[i]
        d, u, v = b[j]
        if c == d:
            total += max(0, min(y, v) - max(x, u))
        if (c, y) < (d, v):
            i += 1
        else:
            j += 1
    return total


def peaks(directory, output):
    paths = sorted(
        p
        for p in Path(directory).iterdir()
        if p.name.lower().removesuffix(".gz").endswith((".bed", ".narrowpeak", ".broadpeak"))
    )
    if not 2 <= len(paths) <= 50:
        raise ValueError("Supply 2–50 BED, narrowPeak or broadPeak files from one genome build")
    merged = {}
    for p in paths:
        if p.is_symlink() or not p.is_file():
            raise ValueError("Expected regular peak files")
        merged[p.name] = list(union(p))
        if sum(map(len, merged.values())) > 2_000_000:
            raise ValueError("More than two million merged intervals")
    sizes = {s: sum(y - x for _, x, y in vals) for s, vals in merged.items()}
    pairs = []
    for a, b in combinations(merged, 2):
        shared = overlap(merged[a], merged[b])
        size = sizes[a] + sizes[b] - shared
        pairs.append(dict(first=a, second=b, shared_bp=shared, union_bp=size, jaccard=shared / size))
    with tools.workdir(output) as root:
        return reports.save(
            root,
            "peaks",
            "Peak coverage and overlap",
            dict(files=len(paths), pairs=len(pairs)),
            {
                "coverage": [
                    dict(file=s, merged_regions=len(vals), bases=sizes[s]) for s, vals in merged.items()
                ],
                "overlaps": pairs,
                "intervals": (
                    dict(file=s, chromosome=c, start=x, end=y)
                    for s, vals in merged.items()
                    for c, x, y in vals
                ),
            },
            [
                "Zero-based, half-open intervals are merged within each file. Jaccard is shared bases divided by union bases. Chromosome labels must match exactly. Confirm the same assembly for all files. Strand and scores are ignored."
            ],
        )


def methylation(path, output, min_depth=1):
    totals = defaultdict(Counter)
    skipped = 0
    last = {}
    for row in records(path):
        if len(row) != 6 or not row[0].strip():
            raise ValueError("Expected six Bismark coverage fields")
        chrom = row[0]
        pos, end = map(integer, row[1:3])
        pct = float(row[3])
        m, u = map(integer, row[4:])
        depth = m + u
        if pos != end or pos <= last.get(chrom, 0):
            raise ValueError("Supply sorted, unique, one-based single-site coordinates per chromosome")
        last[chrom] = pos
        if not 0 <= pct <= 100 or not depth or abs(pct - 100 * m / depth) > 0.51:
            raise ValueError("Coverage percentage disagrees with counts or depth is zero")
        if depth < min_depth:
            skipped += 1
            continue
        totals[chrom].update(sites=1, methylated=m, unmethylated=u)
    if not totals:
        raise ValueError("No sites at the requested minimum depth")

    def metrics(c):
        return dict(
            sites=c["sites"],
            methylated=c["methylated"],
            unmethylated=c["unmethylated"],
            fraction=c["methylated"] / (c["methylated"] + c["unmethylated"]),
        )

    with tools.workdir(output) as root:
        return reports.save(
            root,
            "methylation",
            "Methylation coverage",
            dict(**metrics(sum(totals.values(), Counter())), skipped=skipped),
            {"chromosomes": [dict(chromosome=k, **metrics(v)) for k, v in sorted(totals.items())]},
            [
                "Fractions pool methylated and unmethylated calls over retained sites. Highly covered sites carry more weight. No differential methylation test is performed."
            ],
            dict(min_depth=min_depth),
        )


def variants(path, output):
    samples = None
    totals = Counter()
    chroms = defaultdict(Counter)
    by_sample = {}
    with tables.open_text(path) as stream:
        for row in csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
            if not row or row[0].startswith("##"):
                continue
            if row[0] == "#CHROM":
                samples = row[9:]
                if (
                    by_sample
                    or row[:9]
                    != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                    or not samples
                    or len(set(samples)) != len(samples)
                    or not all(s.strip() for s in samples)
                ):
                    raise ValueError("Expected a single VCF header with unique samples")
                by_sample = {s: Counter() for s in samples}
                continue
            if not samples or len(row) != 9 + len(samples) or not row[0] or not integer(row[1]):
                raise ValueError("Invalid VCF header, position or sample width")
            fields = row[8].split(":")
            if fields[0] != "GT" or len(set(fields)) != len(fields):
                raise ValueError("VCF requires GT first and unique FORMAT keys")
            alleles = 0 if row[4] == "." else len(row[4].split(","))
            chrom = chroms[row[0]]
            status = {"PASS": "passed", ".": "unfiltered"}.get(row[6], "filtered")
            for counter in (chrom, totals):
                counter.update(["sites", status])
                counter["multiallelic"] += alleles > 1
            for sample, raw in zip(samples, row[9:]):
                gt = raw.split(":", 1)[0]
                parts = re.split("[|/]", gt)
                if any(v != "." and integer(v) > alleles for v in parts):
                    raise ValueError("Genotype refers to an absent allele")
                stats = by_sample[sample]
                if "." in parts:
                    stats["missing"] += 1
                else:
                    stats["called"] += 1
                    if len(parts) == 2:
                        stats["diploid"] += 1
                        stats["het"] += int(parts[0]) != int(parts[1])
    if not totals:
        raise ValueError("No VCF genotype records")

    def measures(c):
        return {k: c[k] for k in ("sites", "passed", "filtered", "unfiltered", "multiallelic")}

    with tools.workdir(output) as root:
        return reports.save(
            root,
            "variants",
            "Genotype quality",
            dict(samples=len(samples), **measures(totals)),
            {
                "samples": [
                    dict(
                        Sample=s,
                        called=c["called"],
                        missing=c["missing"],
                        call_rate=c["called"] / totals["sites"],
                        diploid=c["diploid"],
                        heterozygous=c["het"],
                        heterozygosity=c["het"] / c["diploid"] if c["diploid"] else "",
                    )
                    for s, c in by_sample.items()
                ],
                "chromosomes": [dict(chromosome=k, **measures(v)) for k, v in sorted(chroms.items())],
            },
            [
                "All records contribute, including filtered records. Partial calls count as missing. Heterozygosity uses only fully called diploid genotypes. These are QC summaries, with no clinical interpretation."
            ],
        )


def fastqc(directory, output):
    rows = []
    samples = []
    for path in sorted(Path(directory).iterdir()):
        if not path.name.endswith(("_fastqc.zip", "summary.txt")):
            continue
        if path.is_symlink() or not path.is_file():
            raise ValueError("Expected regular FastQC reports")
        if path.suffix == ".zip":
            try:
                with zipfile.ZipFile(path) as archive:
                    matches = [
                        m for m in archive.infolist() if m.filename.split("/")[-1] == "summary.txt"
                    ]
                    if len(matches) != 1 or matches[0].file_size > 1024**2:
                        raise ValueError("Expected one FastQC summary under 1 MiB")
                    data = archive.read(matches[0])
            except zipfile.BadZipFile as exc:
                raise ValueError("Invalid FastQC zip") from exc
        else:
            with path.open("rb") as stream:
                data = stream.read(1024**2 + 1)
            if len(data) > 1024**2:
                raise ValueError("FastQC summary exceeds 1 MiB")
        counts = Counter()
        names = set()
        modules = set()
        for row in csv.reader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t"):
            if (
                len(row) != 3
                or row[0] not in ("PASS", "WARN", "FAIL")
                or not row[1]
                or not row[2]
                or row[1] in modules
            ):
                raise ValueError(f"Invalid FastQC summary in {path.name}")
            status, module, name = row
            names.add(name)
            modules.add(module)
            counts[status] += 1
            rows.append(dict(report=path.name, file=name, module=module, status=status))
        if len(names) != 1:
            raise ValueError("Expected one sample per report")
        samples.append(
            dict(
                report=path.name,
                file=names.pop(),
                passed=counts["PASS"],
                warnings=counts["WARN"],
                failed=counts["FAIL"],
            )
        )
    if not samples:
        raise ValueError("No *_fastqc.zip or *summary.txt files")
    with tools.workdir(output) as root:
        return reports.save(
            root,
            "fastqc",
            "FastQC overview",
            dict(reports=len(samples), failed_modules=sum(s["failed"] for s in samples)),
            {"samples": samples, "modules": rows},
            [
                "Flags come from FastQC. Review the original plots and assay context before excluding samples."
            ],
        )
