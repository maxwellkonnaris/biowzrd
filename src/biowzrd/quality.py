"""Local quality audit. File integrity and cohort-relative review are separate decisions."""

import csv
import hashlib
import json
import math
import os
import random
import re
import tempfile
import zlib
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from . import (
    annotations,
    archives,
    assays,
    automation,
    compare,
    qc_metrics,
    reads,
    reports,
    rna,
    tables,
    tools,
)

ERRORS = (
    ValueError,
    OSError,
    EOFError,
    csv.Error,
    zlib.error,
    OverflowError,
    RecursionError,
    RuntimeError,
)
METRICS = (
    "reads",
    "q30",
    "gc",
    "ambiguous",
    "mean_length",
    "retention",
    "expected_errors_per_mb",
    "read_n50",
    "mean_coverage",
    "breadth_20x",
    "freemix",
    "gatk_contamination",
    "annotated_fraction",
    "noncanonical_fraction",
    "same_among_determined",
    "star_first_share",
    "r2_minus_r1_q30",
    "unique_mapping",
    "assignment",
    "library_size",
    "detected",
    "top_share",
    "effective_features",
)
PRIORITY = {"Blocker": 0, "Review": 1, "Info": 2}


def walk(folder):
    def stop(error):
        raise error

    result = {}
    for parent, dirs, names in os.walk(folder, onerror=stop):
        dirs[:] = [name for name in dirs if not name.startswith(".")]
        for name in sorted(dirs + names):
            if name.startswith("."):
                continue
            path = Path(parent) / name
            if path.is_symlink() or (
                not path.is_dir() and (not path.is_file() or path.stat().st_nlink != 1)
            ):
                raise ValueError("Use a directory without linked or special files")
            if path.is_file():
                result[path.relative_to(folder).as_posix()] = path
    return dict(sorted(result.items()))


def expected_files(manifest, folder):
    expected = {}

    def add(name, algorithm, digest, size="", url=""):
        if (
            not isinstance(name, str)
            or not name
            or name in expected
            or any(k.startswith(".") or not k for k in name.split("/"))
            or "\\" in name
            or ":" in name
            or not isinstance(digest, str)
            or not re.fullmatch("[0-9a-fA-F]{" + str(64 if algorithm == "sha256" else 32) + "}", digest)
        ):
            raise ValueError(f"Invalid or duplicate manifest entry {name!r}")
        expected[name] = (algorithm, digest.lower(), size, url)

    if manifest.name == "checksums.json":
        data = json.loads(
            manifest.read_text(encoding="utf-8-sig"), object_pairs_hook=automation.unique_fields
        )
        if not isinstance(data, dict):
            raise ValueError("Expected a flat checksum object")
        for name, digest in data.items():
            add(name, "sha256", digest)
    elif manifest.name.upper().startswith("SHA256SUMS"):
        with tables.open_text(manifest) as stream:
            for line in stream:
                match = re.fullmatch(r"([a-fA-F0-9]{64}) [ *](.+)", line.rstrip("\r\n"))
                if not match:
                    raise ValueError("Invalid SHA256SUMS line")
                add(match[2], "sha256", match[1])
    else:
        first = next(tables.rows(manifest), {})
        if {"file", "url", "md5", "bytes"} <= first.keys():
            for row in tables.rows(manifest):
                name = row["file"]
                if not name or name in expected or "/" in name or "\\" in name or name.startswith("."):
                    raise ValueError("Invalid download filename")
                size = int(row["bytes"]) if row["bytes"] else ""
                if row["md5"]:
                    add(name, "md5", row["md5"], size, row["url"])
                else:
                    expected[name] = ("", "", size, row["url"])
        elif "fastq_ftp" in first:
            for url, path, md5, size in archives.transfers(manifest, folder):
                add(path.name, "md5", md5, size, url)
        else:
            for row in tables.rows(manifest, ["file", "sha256"]):
                if row.get("integrity") == "Missing":
                    raise ValueError("A report with missing files cannot serve as a baseline")
                add(
                    row["file"],
                    "sha256",
                    row["sha256"],
                    int(row["bytes"]) if row.get("bytes") else "",
                    row.get("url", ""),
                )
    if not expected:
        raise ValueError("Empty download manifest")
    return expected


def role(path):
    name = path.name
    if reads.PATTERN.fullmatch(name):
        return "FASTQ"
    if name.endswith(("_fastqc.zip", "summary.txt")):
        return "FastQC"
    if name == "fastp.json" or name.endswith((".fastp.json", "_report.json")):
        return "fastp"
    if name.endswith(".rna_seq.augmented_star_gene_counts.tsv"):
        return "GDC STAR"
    for suffix, kind in rna.SUFFIXES.items():
        if name.endswith(suffix):
            return kind
    if name.endswith("Log.final.out"):
        return "STAR"
    if name.endswith((".crosscheck_metrics", ".crosscheck_metrics.txt")):
        return "Picard fingerprints"
    if name.endswith(".selfSM"):
        return "VerifyBamID"
    if name.endswith((".contamination.table", ".contamination.tsv")) or name == "contamination.table":
        return "GATK contamination"
    if name.endswith((".wgs_metrics", ".wgs_metrics.txt")):
        return "Picard WGS"
    if name.endswith(".summary"):
        return "featureCounts"
    if name == "multiqc_general_stats.txt":
        return "MultiQC"
    return {
        "samples.tsv": "Metadata",
        "counts.tsv": "Counts",
        "raw.tsv.gz": "GEO counts",
        "series.txt.gz": "GEO matrix",
        "sources.tsv": "Sources",
        "checksums.json": "Checksums",
        "report.json": "Report",
        "report.html": "Report",
        "COMPLETE": "Marker",
        "INCOMPLETE": "Marker",
    }.get(name, "Other")


def stamp(path):
    st = path.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def example(root):
    rng = random.Random(8412)
    count_rows = [{"feature": f"F{i + 1}"} for i in range(48)]
    meta = []
    for i in range(12):
        s = f"LIB-{i + 1:02d}"
        meta.append(dict(Sample=s, Group="A" if i < 6 else "B"))
        n = 150 + i * 7 if i != 9 else 42
        for row in count_rows:
            row[s] = rng.randint(0, 65) if i != 9 else rng.randint(0, 2)
        for end in (1, 2):
            with tables.output(root / f"{s}_R{end}.fq") as f:
                for j in range(n):
                    seq = "".join(rng.choices("ACGT", k=90))
                    edge = (25 if end == 2 else 8) if i == 9 else rng.randint(0, 5)
                    qual = "I" * (90 - edge) + "5" * edge
                    f.write(f"@{j}/{end}\n{seq}\n+\n{qual}\n")
        stats = lambda reads: dict(
            total_reads=reads, total_bases=90 * reads, q30_rate=0.95, gc_content=0.5
        )
        with tables.output(root / f"{s}.fastp.json") as f:
            json.dump(
                {
                    "summary": {
                        "before_filtering": stats(2 * n),
                        "after_filtering": stats(2 * int(n * (0.55 if i == 9 else 0.91 + i / 200))),
                    }
                },
                f,
            )
        with tables.output(root / f"{s}_summary.txt") as f:
            f.write(("WARN" if i == 9 else "PASS") + f"\tPer base sequence quality\t{s}_R2.fq\n")
        with tables.output(root / f"{s}.infer_experiment.txt") as f:
            same = 0.48 if i == 9 else 0.01 + i * 0.001
            f.write(
                "Fraction of reads failed to determine: 0.0200\n"
                f'Fraction of reads explained by "1++,1--,2+-,2-+": {same:.4f}\n'
                f'Fraction of reads explained by "1+-,1-+,2++,2--": {0.98 - same:.4f}\n'
            )
        with tables.output(root / f"{s}.SJ.out.tab") as f:
            for j in range(20):
                known = int(j >= (10 if i == 9 else 1 + i % 3))
                start = j * 100 + 1 if j % 5 else 1
                f.write(f"chrDemo\t{start}\t{j * 100 + 50}\t1\t1\t{known}\t{i + j + 1}\t0\t16\n")
    with tables.output(root / "demo.selfSM") as f:
        f.write("#SEQ_ID\t#SNPS\tFREEMIX\n")
        for row in meta:
            s = row["Sample"]
            f.write(f"{s}\t1500\t{0.06 if s == 'LIB-10' else 0.001}\n")
    tables.write_rows(root / "counts.tsv", count_rows)
    tables.write_rows(root / "samples.tsv", meta)
    with tables.output(root / "SHA256SUMS") as f:
        for path in sorted(root.glob("*.fq")):
            f.write(reads.fingerprint(path) + "  " + path.name + "\n")


class Study:
    def __init__(self, folder):
        self.folder = folder
        self.issues = []
        self.values = defaultdict(dict)
        self.sources = {}
        self.conflicts = set()
        self.modules = []
        self.cycles = []
        self.histograms = []
        self.baselines = []
        self.files = []
        self.groups = {}
        self.design = []
        self.labels = {}
        self.roles = {}
        self.fingerprints = []
        self.controls = []
        self.blanks = []
        self.pairs = []
        self.members = set()
        self.raw = defaultdict(list)

    def flag(self, level, check, observed, action, sample="", file=""):
        self.issues.append(
            dict(
                severity=level,
                sample=sample,
                check=check,
                observed=str(observed),
                action=action,
                file=file,
            )
        )

    def measure(self, sample, metrics, source):
        if not sample.strip():
            raise ValueError("Empty sample name")
        for key, value in metrics.items():
            pair = (sample, key)
            if pair in self.conflicts:
                continue
            if key in self.values[sample]:
                self.flag(
                    "Blocker",
                    "Conflicting sources",
                    key,
                    "Resolve duplicate sample names before comparison.",
                    sample,
                    self.sources[pair] + " | " + source,
                )
                self.conflicts.add(pair)
                del self.values[sample][key]
                continue
            self.values[sample][key] = value
            self.sources[pair] = source

    def inventory(self, paths, manifest):
        expected = expected_files(manifest, self.folder) if manifest else {}
        ena = {}
        if (
            manifest
            and any(spec[0] == "md5" for spec in expected.values())
            and "run_accession" in next(tables.rows(manifest), {})
        ):
            for row in tables.rows(manifest, ["run_accession"]):
                run = row["run_accession"]
                if run in ena:
                    raise ValueError(f"Repeated ENA run {run}")
                ena[run] = row
        receipts = {}
        if "sources.tsv" in paths and "series.txt.gz" in paths:
            receipts = expected_files(paths["sources.tsv"], self.folder)
        seen = {}
        for name in sorted(paths.keys() | expected.keys() | receipts.keys()):
            path = paths.get(name)
            spec = expected.get(name) or receipts.get(name)
            algo, digest, size, url = spec or ("", "", "", "")
            url = receipts.get(name, ("", "", "", url))[3] or url
            sample = qc_metrics.basename(name) if role(Path(name)) == "FASTQ" else ""
            item = dict(
                file=name,
                type=role(Path(name)),
                bytes="",
                integrity="Missing",
                sample=sample,
                study_accession=ena.get(sample, {}).get("study_accession", ""),
                sample_accession=ena.get(sample, {}).get("sample_accession", ""),
                sha256="",
                receipt_sha256=receipts[name][1] if name in receipts else "",
                algorithm=algo,
                expected=digest,
                observed="",
                expected_bytes=size,
                url=url,
            )
            self.files.append(item)
            if not path:
                self.flag(
                    "Blocker",
                    "Missing file",
                    name,
                    "Retrieve the expected file and check its digest.",
                    sample,
                    name,
                )
                continue
            sha = hashlib.sha256()
            md5 = hashlib.md5(usedforsecurity=False) if algo == "md5" else None
            with path.open("rb") as stream:
                while block := stream.read(1024**2):
                    sha.update(block)
                    if md5:
                        md5.update(block)
            n = path.stat().st_size
            actual = (md5 or sha).hexdigest()
            item.update(
                bytes=n,
                sha256=sha.hexdigest(),
                observed=actual if spec else "",
                integrity="Matched" if digest else "Unlisted" if manifest and not spec else "Recorded",
            )
            if (
                (digest and actual != digest)
                or (size != "" and size != n)
                or (name in receipts and receipts[name][1] != sha.hexdigest())
            ):
                item["integrity"] = "Mismatch"
                self.flag(
                    "Blocker",
                    "File mismatch",
                    f"{n} bytes, {algo} {actual}",
                    "Compare size, expected digest and any GEO receipt. Restore the correct file.",
                    sample,
                    name,
                )
            if (
                item["integrity"] == "Unlisted"
                and manifest
                and manifest.name == "files.tsv"
                and item["type"] != "FASTQ"
            ):
                self.flag(
                    "Review",
                    "Added since baseline",
                    name,
                    "Check whether this change was intended.",
                    file=name,
                )
            if item["type"] == "FASTQ":
                if n and sha.hexdigest() in seen:
                    self.flag(
                        "Review",
                        "Identical FASTQ bytes",
                        seen[sha.hexdigest()],
                        "Check whether a file was copied or assigned twice.",
                        sample,
                        name,
                    )
                seen[sha.hexdigest()] = name
                if manifest and not spec:
                    self.flag(
                        "Review",
                        "Unlisted FASTQ",
                        name,
                        "Confirm this file belongs to the study.",
                        sample,
                        name,
                    )
            if path.name.lower().endswith((".partial", ".part", ".crdownload", ".incomplete")):
                self.flag(
                    "Review",
                    "Partial download",
                    name,
                    "Confirm that the transfer finished before proceeding.",
                    file=name,
                )
            if path.name == "INCOMPLETE" or (not n and path.name != "COMPLETE"):
                self.flag(
                    "Blocker" if path.name == "INCOMPLETE" or item["type"] != "Other" else "Review",
                    "Incomplete output" if path.name == "INCOMPLETE" else "Empty file",
                    name,
                    "Check the producing run before using its outputs.",
                    file=name,
                )

    def metadata(self, path, key, group, batch):
        blank = Counter()
        cells = Counter()
        for row in tables.rows(path, [key] + [k for k in (group, batch) if k]):
            sample = row[key].strip()
            if not sample or sample in self.members:
                raise ValueError(f"Missing or duplicate sample ID {sample!r}")
            self.members.add(sample)
            self.labels[sample] = dict(row)
            self.groups[sample] = row[group].strip() if group else "All"
            blank.update(k for k, v in row.items() if not v.strip())
            if "QC_role" in row:
                role = row["QC_role"].strip().lower()
                block = row[batch].strip() if batch else row.get("QC_batch", "All").strip()
                if role not in {"negative", "sample", "ignore"} or not block:
                    raise ValueError("QC_role requires negative, sample or ignore and a nonblank batch")
                self.roles[sample] = (role, block)
                if role != "sample":
                    continue
            if group and batch and row[batch].strip() and self.groups[sample]:
                cells[row[batch].strip(), self.groups[sample]] += 1
        if cells:
            batches = sorted({b for b, g in cells})
            groups = sorted({g for b, g in cells})
            if len(batches) * len(groups) > 100000:
                raise ValueError("Too many batch and group combinations. Check the metadata columns.")
            self.design = [dict(batch=b, group=g, samples=cells[b, g]) for b in batches for g in groups]
            if len(groups) > 1 and all(sum(cells[b, g] > 0 for g in groups) == 1 for b in batches):
                self.flag(
                    "Review",
                    "Group and batch confounded",
                    "Each batch contains one group only",
                    "Group differences cannot be separated from fixed batch effects in this design.",
                    file=path.name,
                )
            elif any(not r["samples"] for r in self.design):
                self.flag(
                    "Review",
                    "Incomplete batch coverage",
                    "Some group-by-batch cells are empty",
                    "Review the design table and available within-batch contrasts.",
                    file=path.name,
                )
        if not self.members:
            raise ValueError("Empty sample sheet")
        for k, n in blank.items():
            self.flag(
                "Review" if k in (group, batch) else "Info",
                "Missing metadata",
                f"{k} · {n} blank cells",
                "Review completeness before modeling.",
                file=path.name,
            )

    def compare_blanks(self, path, matrix):
        batches = defaultdict(lambda: ([], []))
        for sample, (role, batch) in self.roles.items():
            if role == "ignore":
                continue
            blanks, specimens = batches[batch]
            if matrix.get(sample, {}).get("library_size"):
                (blanks if role == "negative" else specimens).append(sample)
            else:
                self.flag(
                    "Review",
                    "Unavailable control comparison",
                    batch,
                    "Check the sample ID and library size. Empty or missing libraries are omitted.",
                    sample,
                )
        matched = {}
        for batch, (blanks, samples) in sorted(batches.items()):
            usable = bool(blanks and samples)
            self.controls.append(
                dict(
                    batch=batch,
                    negatives=len(blanks),
                    specimens=len(samples),
                    comparison="Evaluated" if usable else "Unavailable",
                )
            )
            if usable:
                matched[batch] = blanks, samples
            if min(len(blanks), len(samples)) < 2:
                self.flag(
                    "Review",
                    "Limited negative controls",
                    f"{batch} · {len(blanks)} negatives, {len(samples)} specimens",
                    "Compare replicated controls and specimens from the same batch.",
                )
        if not matched:
            return
        for row in qc_metrics.blank_prevalence(path, matched):
            if len(self.blanks) == 100000:
                self.blanks.clear()
                self.controls.clear()
                raise ValueError("More than 100,000 blank-feature rows. Review one batch at a time.")
            self.blanks.append(row)
        enriched = sum(r["negative_prevalence"] > r["sample_prevalence"] for r in self.blanks)
        if enriched:
            self.flag(
                "Review",
                "More frequent in negatives",
                f"Feature–batch comparisons to review · {enriched}",
                "Inspect blank counts, depth and batch. Shared features alone cannot establish contamination.",
                file=path.name,
            )

    def collect_counts(self, counts, similarity):
        source = (
            counts.resolve().relative_to(self.folder).as_posix()
            if counts.resolve().is_relative_to(self.folder)
            else counts.name
        )
        try:
            matrix, self.pairs = qc_metrics.count_metrics(counts, similarity)
            if self.roles:
                self.compare_blanks(counts, matrix)
            for pair in self.pairs:
                if pair["hellinger"] < 1e-12:
                    for sample, other in [
                        (pair["sample"], pair["other"]),
                        (pair["other"], pair["sample"]),
                    ]:
                        self.flag(
                            "Review",
                            "Identical composition",
                            other,
                            "Check sample assignments and possible technical replicates.",
                            sample,
                            source,
                        )
            for sample, values in matrix.items():
                self.measure(sample, values, source)
        except ERRORS as exc:
            self.invalid(source, exc)

    def collect(self, paths):
        fastqc = defaultdict(Counter)
        fq_sources = defaultdict(list)
        seen_reports = {}
        for name, path in paths.items():
            kind = role(path)
            try:
                if kind == "FASTQ":
                    match = reads.PATTERN.fullmatch(path.name)
                    self.raw[match[1]].append((match[2] or "", name))
                elif kind == "FastQC":
                    stats, rows = assays.fastqc_file(path)
                    sample = qc_metrics.basename(stats["file"])
                    previous = seen_reports.get(stats["file"])
                    if previous:
                        self.flag(
                            "Review",
                            "Repeated FastQC input",
                            stats["file"],
                            "Check whether both reports refer to the same read file.",
                            sample,
                            previous + " | " + name,
                        )
                    seen_reports[stats["file"]] = name
                    fq_sources[sample].append(name)
                    for row in rows:
                        self.modules.append(
                            dict(
                                sample=sample,
                                source=name,
                                module=row["module"],
                                status=row["status"],
                            )
                        )
                        fastqc[sample][row["status"]] += 1
                        if row["status"] != "PASS":
                            self.flag(
                                "Review",
                                "FastQC · " + row["module"],
                                row["status"],
                                "Check the original plot and assay context.",
                                sample,
                                name,
                            )
                elif kind == "fastp":
                    row = reports.fastp_file(path, self.folder)
                    sample = (
                        re.sub(r"(\.fastp\.json|_report\.json)$", "", path.name)
                        if path.name != "fastp.json"
                        else ("fastp" if path.parent == self.folder else path.parent.name)
                    )
                    self.measure(
                        sample,
                        dict(
                            before_reads=row["before_total_reads"],
                            retention=row["retained_fraction"],
                            after_q30=row["after_q30_rate"],
                            after_reads=row["after_total_reads"],
                        ),
                        name,
                    )
                elif kind in ("VerifyBamID", "GATK contamination"):
                    for sample, values in qc_metrics.mixture(path, kind):
                        self.measure(sample, values, name)
                elif kind == "Picard fingerprints":
                    pairs = qc_metrics.fingerprints(path)
                    self.fingerprints.extend(dict(**row, source=name) for row in pairs)
                    results = Counter(r["result"] for r in pairs)
                    for result, count in sorted(results.items()):
                        if not result.startswith("EXPECTED_"):
                            self.flag(
                                "Review",
                                "Fingerprint " + result.lower().replace("_", " "),
                                f"Comparisons to review · {count}",
                                "Review the fingerprint pairs, expected labels and site coverage.",
                                file=name,
                            )
                elif kind == "Picard WGS":
                    self.measure(
                        path.name.removesuffix(".txt").removesuffix(".wgs_metrics"),
                        qc_metrics.wgs(path),
                        name,
                    )
                elif kind == "GDC STAR":
                    from .expression import star_rows

                    values = [v[0] for _, v, _ in star_rows(path, "unstranded", {})]
                    if not values:
                        raise ValueError("Empty GDC STAR table")
                    self.measure(
                        path.name.split(".")[0],
                        dict(
                            library_size=sum(values),
                            detected=sum(v > 0 for v in values),
                            **rna.gene_strands(path, gdc=True),
                        ),
                        name,
                    )
                elif kind in rna.SUFFIXES.values():
                    suffix = next(k for k in rna.SUFFIXES if path.name.endswith(k))
                    sample = path.name.removesuffix(suffix).rstrip("._-") or (
                        "STAR" if path.parent == self.folder else path.parent.name
                    )
                    parse = {
                        "RSeQC": rna.orientation,
                        "STAR gene strands": rna.gene_strands,
                        "STAR junctions": rna.junctions,
                    }[kind]
                    self.measure(sample, parse(path), name)
                elif kind == "STAR":
                    self.measure(
                        path.name.removesuffix("Log.final.out").rstrip("._-")
                        or ("STAR" if path.parent == self.folder else path.parent.name),
                        qc_metrics.star(path),
                        name,
                    )
                elif kind in ("featureCounts", "MultiQC"):
                    for sample, metrics in (
                        qc_metrics.assignment if kind == "featureCounts" else qc_metrics.multiqc
                    )(path):
                        self.measure(sample, metrics, name)
            except ERRORS as exc:
                self.invalid(name, exc)
        for sample, c in fastqc.items():
            self.measure(
                sample,
                dict(fastqc_warn=c["WARN"], fastqc_fail=c["FAIL"]),
                " | ".join(fq_sources[sample]),
            )
        self.collect_reads(paths)

    def collect_reads(self, paths):
        for sample, items in self.raw.items():
            data = dict(sorted(items))
            names = " | ".join(name for _, name in items)
            if len(items) != len(data) or set(data) not in ({""}, {"1", "2"}):
                self.flag(
                    "Blocker",
                    "Ambiguous or orphan FASTQ",
                    names,
                    "Check lane names, duplicate names and both mates.",
                    sample,
                    names,
                )
                continue
            try:
                histogram = []
                values, cycles = qc_metrics.read_group(
                    {end: paths[name] for end, name in data.items()}, histograms=histogram
                )
                self.histograms.extend(dict(sample=sample, **row) for row in histogram)
                self.measure(sample, values, names)
                self.cycles.extend(dict(sample=sample, **r) for r in cycles)
                if "gc" not in values:
                    self.flag(
                        "Review",
                        "Undefined GC",
                        "No A/C/G/T calls",
                        "Inspect ambiguity and read encoding.",
                        sample,
                        names,
                    )
            except ERRORS as exc:
                self.invalid(names, exc, sample)

    def invalid(self, name, exc, sample=""):
        self.flag(
            "Blocker",
            "Invalid input",
            str(exc).replace(str(self.folder) + os.sep, "")[:450],
            "Check the file format, completeness and sample labels.",
            sample,
            name,
        )

    def evaluate(self, group, limits, z_limit):
        if self.members:
            for sample in sorted(self.members - self.values.keys()):
                self.flag(
                    "Review",
                    "Metadata only",
                    "No measured data",
                    "Check sample aliases and missing files.",
                    sample,
                )
            for sample in sorted(self.values.keys() - self.members):
                self.flag(
                    "Review",
                    "Unmatched sample",
                    "No matching metadata",
                    "Check the ID column and sample names.",
                    sample,
                )
        if not any(self.values.values()) and not self.fingerprints:
            self.flag(
                "Review",
                "No sample metrics",
                "Inventory only",
                "Supply recognized QC reports, FASTQ or a count matrix.",
            )
        groups = defaultdict(list)
        for sample, metrics in self.values.items():
            label = self.groups.get(sample, "" if group else "All")
            role = self.roles.get(sample, ("", ""))[0]
            if label and (not self.roles or role == "sample"):
                groups[label].append(sample)
            if metrics.get("strand_undetermined") == 1 or (
                "star_first_counts" in metrics and "star_first_share" not in metrics
            ):
                self.flag(
                    "Review",
                    "Uninformative strand evidence",
                    "No assigned orientation",
                    "Review reference annotation and alignment coverage.",
                    sample,
                )
            if metrics.get("library_size") == 0:
                self.flag(
                    "Review" if role == "negative" else "Blocker",
                    "Empty library",
                    "0 counts",
                    "Check the count matrix and sample ID.",
                    sample,
                    self.sources[sample, "library_size"],
                )
            if (
                "before_reads" in metrics
                and "reads" in metrics
                and metrics["before_reads"] != metrics["reads"]
            ):
                self.flag(
                    "Review",
                    "Read count discrepancy",
                    f"FASTQ {metrics['reads']}, fastp input {metrics['before_reads']}",
                    "Confirm both sources describe the same processing stage and lanes.",
                    sample,
                    self.sources[sample, "before_reads"],
                )
            for key, limit in limits.items():
                if limit is None or role in {"negative", "ignore"}:
                    continue
                if key not in metrics:
                    self.flag(
                        "Review",
                        "Missing requested metric",
                        key,
                        "Supply the matching input or revise the policy.",
                        sample,
                    )
                elif key in ("freemix", "gatk_contamination") and metrics[key] > limit:
                    self.flag(
                        "Review",
                        "High FREEMIX" if key == "freemix" else "High GATK contamination",
                        f"{metrics[key]:.4%} above {limit:.4%}",
                        "Review the original estimate, model assumptions and assay policy.",
                        sample,
                        self.sources[sample, key],
                    )
                elif key in ("q30", "retention") and metrics[key] < limit:
                    self.flag(
                        "Review",
                        f"Low {key}",
                        f"{metrics[key]:.2%} below {limit:.2%}",
                        "Review the study threshold and source data.",
                        sample,
                        self.sources[sample, key],
                    )
        self.compare_groups(groups, z_limit)

    def compare_groups(self, groups, z_limit):
        for label, names in sorted(groups.items()):
            for key in METRICS:
                vals = {s: self.values[s][key] for s in names if key in self.values[s]}
                if not vals:
                    continue
                mid = median(vals.values())
                mad = median(abs(v - mid) for v in vals.values())
                state = "Small group" if len(vals) < 6 else "Zero MAD" if not mad else "Evaluated"
                self.baselines.append(
                    dict(
                        group=label,
                        metric=key,
                        n=len(vals),
                        missing=len(names) - len(vals),
                        median=mid,
                        mad=mad,
                        minimum=min(vals.values()),
                        maximum=max(vals.values()),
                        comparison=state,
                    )
                )
                if state != "Evaluated":
                    continue
                for s, x in vals.items():
                    z = 0.67448975 * (x - mid) / mad
                    if abs(z) > z_limit:
                        self.flag(
                            "Review",
                            f"Unusual {key}",
                            f"{x:.5g} · median {mid:.5g} · MAD {mad:.5g} · robust z {z:+.2f} · n={len(vals)}",
                            "Check group composition, batch and protocol before interpreting this difference.",
                            s,
                            self.sources[s, key],
                        )

    def save(self, output, settings, fail_on, archive=None):
        self.issues.sort(key=lambda r: (PRIORITY[r["severity"]], r["sample"], r["check"], r["file"]))
        levels = Counter(r["severity"] for r in self.issues)
        by_sample = {}
        for row in self.issues:
            by_sample.setdefault(row["sample"], row["severity"])
        fields = sorted({k for metrics in self.values.values() for k in metrics})
        samples = []
        evidence = []
        for s in sorted(
            self.members
            | self.values.keys()
            | self.raw.keys()
            | {r["sample"] for r in self.files if r["sample"]}
        ):
            values = self.values.get(s, {})
            samples.append(
                dict(
                    sample=s,
                    group=self.groups.get(s, "" if settings["group"] else "All"),
                    status=by_sample.get(s, "No flags"),
                    **(
                        dict(
                            qc_role=self.roles.get(s, ("", ""))[0],
                            qc_batch=self.roles.get(s, ("", ""))[1],
                        )
                        if self.roles
                        else {}
                    ),
                    **{k: values.get(k, "") for k in fields},
                )
            )
            for k, v in sorted(values.items()):
                evidence.append(dict(sample=s, metric=k, value=v, source=self.sources[s, k]))
        counts = Counter(r["integrity"] for r in self.files)
        comparisons = Counter(b["comparison"] for b in self.baselines)
        summary = dict(
            splice_samples=sum("junctions" in v or "splice_events" in v for v in self.values.values()),
            strand_samples=sum("strand_same" in v for v in self.values.values()),
            strand_counts=sum("star_first_share" in v for v in self.values.values()),
            fingerprint_pairs=len(self.fingerprints),
            mixture_samples=sum(
                "freemix" in v or "gatk_contamination" in v for v in self.values.values()
            ),
            control_batches=sum(r["comparison"] == "Evaluated" for r in self.controls),
            evaluated=comparisons["Evaluated"],
            measured_samples=sum(bool(v) for v in self.values.values()),
            small_groups=comparisons["Small group"],
            zero_mad=comparisons["Zero MAD"],
            status="Blocked" if levels["Blocker"] else "Review" if levels["Review"] else "No flags",
            samples=len(samples),
            files=len(self.files) - counts["Missing"],
            bytes=sum(r["bytes"] or 0 for r in self.files),
            matched=counts["Matched"],
            missing=counts["Missing"],
            mismatched=counts["Mismatch"],
            unverified=counts["Recorded"] + counts["Unlisted"],
            blockers=levels["Blocker"],
            reviews=levels["Review"],
            reads=sum(v.get("reads", 0) for v in self.values.values()),
        )
        for key in ("freemix", "gatk_contamination"):
            values = [v[key] for v in self.values.values() if key in v]
            if values:
                summary[key + "_max"] = max(values)
        sections = dict(
            findings=self.issues,
            samples=samples,
            files=self.files,
            fingerprints=self.fingerprints,
            controls=self.controls,
            blanks=self.blanks,
            baselines=self.baselines,
            modules=self.modules,
            cycles=self.cycles,
            read_distributions=self.histograms,
            rna=rna.summary(samples),
            evidence=evidence,
            design=self.design,
            similarity=self.pairs,
        )
        if archive:
            self.labels.update(archive["labels"])
            files = {f["file"]: f for f in self.files}
            for item in archive["listing"]:
                local = files.get(item["file"], {}) if item["status"] == "Downloaded" else {}
                item.update(
                    bytes=local.get("bytes", ""),
                    sha256=local.get("sha256", ""),
                    integrity=local.get("integrity", ""),
                )
            transferred = {r["file"] for r in archive["listing"] if r["status"] == "Downloaded"}
            for row in self.files:
                row["origin"] = "Downloaded" if row["file"] in transferred else "Generated"
            sections["downloads"] = archive["listing"]
            sections["runs"] = annotations.wide(archive["runs"])
            sections["archive_fields"] = annotations.fields(archive)
            summary.update(
                provider=archive["provider"],
                source=archive["source"],
                metadata_only=archive["metadata_only"],
                metadata_warnings=archive["warnings"],
                downloaded=sum(r["status"] == "Downloaded" for r in archive["listing"]),
                linked=sum(r["status"] == "Linked" for r in archive["listing"]),
                listed=sum(r["status"] in ("Listed", "Planned") for r in archive["listing"]),
            )
        sections["annotations"] = annotations.wide(
            [
                {
                    "sample": s,
                    "measurements": "Available" if self.values.get(s) else "Metadata only",
                    **{"field." + k: v for k, v in row.items()},
                }
                for s, row in self.labels.items()
            ]
        )
        summary["annotated"] = len(self.labels)
        notes = [
            "Read distributions show whole-file read length, rounded per-read GC percentage and rounded arithmetic mean Phred. Terminal Q30 rates cover up to ten bases per read. Ends overlap for short reads.",
            "Hidden files and directories are skipped. A match means agreement with the supplied record. Local digests cannot authenticate an archive. Unlisted files have no comparison digest.",
            "Read counts include both mates. Q20 and Q30 assume Phred+33. GC uses A/C/G/T only. Cycle profiles use the first 10,000 records per file and up to 300 cycles. Overall rates use all records.",
            "Expected errors sum the Phred error probabilities. Calibration and read length matter. Read N50 is the length at which the longest reads account for at least half of all bases.",
            "STAR junctions count reported introns. Splice events and junction support can count a read more than once. The junction strand is genomic. RSeQC same and opposite refer to read 1 or a single read relative to transcripts. STAR gene count shares are assignment summaries. No library orientation or isoform change is inferred from FASTQ alone.",
            "Fingerprint results retain Picard’s expected labels and scores. Unexpected and inconclusive pairs need review. A mismatch can reflect incorrect metadata or low coverage.",
            "Mixture estimates come from VerifyBamID or GATK reports. Missing results are unknown. Negative-control prevalence is descriptive. Neither screen rules out swaps or index hopping.",
            "Cohort comparisons use 0.67448975 × (value − median) / median absolute deviation (MAD). Absolute scores above the configured cutoff prompt review. Comparisons need six measured samples and nonzero MAD. Missing groups are skipped.",
            "Review flags are descriptive. They do not determine exclusion or establish a batch effect. A blocker can affect related measurements. Resolve it and repeat the audit before analysis.",
            "No sequence or quality string is exported. Sample labels, group names, filenames and URLs may be identifying. HTML previews are bounded. TSVs include every row.",
        ]
        if settings["similarity"]:
            notes.append(
                "Hellinger distance compares square-root relative counts. Zero indicates identical compositions and one indicates disjoint support. Zero libraries are omitted. Similarity alone cannot establish sample identity."
            )
        if settings["demo"]:
            notes.insert(
                0,
                "Synthetic demonstration. LIB-10 has reduced depth, lower quality, a 6% FREEMIX estimate and a mixed RSeQC orientation. STAR and RSeQC outputs are simulated.",
            )
        with tools.workdir(output) as root:
            if archive:
                with tables.output(root / "archive.json") as stream:
                    json.dump(
                        {k: v for k, v in archive.items() if k not in ("runs", "labels")},
                        stream,
                        ensure_ascii=False,
                        allow_nan=False,
                    )
            chart = compare.plot_data(samples, [self.labels.get(s["sample"], {}) for s in samples])
            result = reports.save(
                root, "quality", "Study quality", summary, sections, notes, settings, plot=chart
            )
        result["gate_failed"] = bool(
            (fail_on in ("blocker", "review") and levels["Blocker"])
            or (fail_on == "review" and levels["Review"])
        )
        return result


def quality(output, directory=None, *, demo=False, **options):
    if not demo:
        if not directory:
            raise ValueError("Choose a dedicated study directory or use --demo")
        return audit(output, Path(directory), **options)
    if (
        directory
        or any(options.get(k) for k in ("manifest", "metadata", "counts", "group", "batch"))
        or options.get("key", "Sample") != "Sample"
    ):
        raise ValueError("Demo generates its own inputs, sample IDs and groups")
    with tempfile.TemporaryDirectory() as temp:
        example(Path(temp))
        options["similarity"] = True
        return audit(output, Path(temp), demo=True, **options)


def audit(
    output,
    folder,
    *,
    manifest=None,
    metadata=None,
    counts=None,
    key="Sample",
    group=None,
    min_q30=None,
    min_retention=None,
    max_freemix=None,
    max_gatk_contamination=None,
    z_limit=3.5,
    fail_on="never",
    demo=False,
    batch=None,
    similarity=False,
    archive=None,
):
    limits = dict(
        q30=min_q30,
        retention=min_retention,
        freemix=max_freemix,
        gatk_contamination=max_gatk_contamination,
    )
    if (
        any(v is not None and not 0 <= v <= 1 for v in limits.values())
        or not math.isfinite(z_limit)
        or z_limit <= 0
    ):
        raise ValueError("Rate limits must be in [0, 1] and z-limit must be finite and positive")
    if (
        folder.is_symlink()
        or not folder.is_dir()
        or folder.resolve() in (Path.home().resolve(), Path(folder.resolve().anchor))
    ):
        raise ValueError("Choose a dedicated, unlinked study directory")
    folder = folder.resolve()
    if Path(output).resolve().is_relative_to(folder):
        raise ValueError("Save quality reports outside the study directory")
    paths = walk(folder)
    manifest = (
        Path(manifest)
        if manifest
        else paths.get("checksums.json") or paths.get("SHA256SUMS") or paths.get("sources.tsv")
    )
    counts = Path(counts) if counts else paths.get("counts.tsv")
    metadata = Path(metadata) if metadata else paths.get("samples.tsv")
    if similarity and not counts:
        raise ValueError("Provide a count matrix for sample similarity")
    if batch and (not metadata or batch == group):
        raise ValueError("Supply distinct group and batch columns for design checks")
    if group and not metadata:
        raise ValueError("Specify a sample sheet with the comparison group")
    if not paths and not manifest and not archive:
        raise ValueError(
            "Empty study directory. Supply an expected manifest to audit missing downloads."
        )
    watched = set(paths.values()) | {p for p in (manifest, metadata, counts) if p}
    if any(not p.is_file() or p.is_symlink() or p.stat().st_nlink != 1 for p in watched):
        raise ValueError("Choose existing, unlinked inputs")
    before = {p: stamp(p) for p in watched}
    study = Study(folder)
    study.inventory(paths, manifest)
    if metadata:
        try:
            study.metadata(metadata, key, group, batch)
        except ERRORS as exc:
            study.roles.clear()
            study.labels.clear()
            study.members.clear()
            study.groups.clear()
            study.design.clear()
            study.invalid(metadata.name, exc)
    if batch and not group and study.members and not study.roles:
        raise ValueError("Supply a group or QC_role column for batch checks")
    if study.roles and not counts:
        study.flag(
            "Review",
            "Missing count matrix",
            "QC_role supplied",
            "Provide counts.tsv to compare negative controls.",
        )
    if counts:
        study.collect_counts(counts, similarity)
    study.collect(paths)
    if not archive or not archive["metadata_only"]:
        study.evaluate(group, limits, z_limit)
        if archive and archive["provider"] == "GEO":
            for sample in sorted(archive["labels"].keys() - study.members):
                study.flag(
                    "Review",
                    "Metadata only",
                    "No count column",
                    "Check the original GEO sample and matrix coverage.",
                    sample,
                )
    for warning in (archive or {}).get("warnings", []):
        study.flag(
            "Review", "Incomplete metadata", warning, "Check the provider record or retry later."
        )
    settings = dict(
        similarity=similarity,
        batch=batch,
        manifest=manifest.name if manifest else "None",
        key=key,
        group=group,
        z_limit=z_limit,
        fail_on=fail_on,
        demo=demo,
        min_q30=min_q30,
        min_retention=min_retention,
        max_freemix=max_freemix,
        max_gatk_contamination=max_gatk_contamination,
    )
    for label, path in (("manifest", manifest), ("metadata", metadata), ("counts", counts)):
        if path:
            settings[label + "_sha256"] = reads.fingerprint(path)
    if paths != walk(folder) or any(stamp(p) != stat for p, stat in before.items()):
        raise ValueError("Inputs changed during quality review. Stop concurrent writes and retry.")
    return study.save(output, settings, fail_on, archive)
