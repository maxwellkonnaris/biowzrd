"""Read-only, bounded-memory inspection of unwrapped FASTQ records."""

import bz2
import gzip
import hashlib
import re
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path

BASES = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn"
LOW_QUALITY = bytes(range(33, 63))
PATTERN = re.compile(r"^(.+?)(?:[_.-](?:R)?([12])(?:_001)?)?\.(?:fq|fastq)(?:\.(?:gz|bz2))?$", re.I)


def fingerprint(path, algorithm="sha256"):
    h = hashlib.new(algorithm, usedforsecurity=False)
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def records(path):
    path = Path(path)
    opener = {".gz": gzip.open, ".bz2": bz2.open}.get(path.suffix.lower(), open)
    with opener(path, "rb") as f:
        n = 0
        while header := f.readline():
            n += 1
            header = header.rstrip(b"\r\n")
            seq = f.readline().rstrip(b"\r\n")
            sep = f.readline().rstrip(b"\r\n")
            quality = f.readline().rstrip(b"\r\n")
            if not header.startswith(b"@") or not header[1:].strip() or not sep.startswith(b"+"):
                raise ValueError(f"{path}: invalid FASTQ header or separator at record {n}")
            label, *rest = header[1:].split(maxsplit=1)
            if header[1:2].isspace() or (sep[1:] and sep[1:] not in (label, header[1:])):
                raise ValueError(f"{path}: inconsistent record identifiers at record {n}")
            if rest and rest[0].startswith((b"1:", b"2:")):
                suffix = b"/" + rest[0][:1]
                if label.endswith((b"/1", b"/2")) and not label.endswith(suffix):
                    raise ValueError(f"{path}: conflicting mate tags at record {n}")
                if not label.endswith(suffix):
                    label += suffix
            if not seq or len(seq) != len(quality) or seq.translate(None, BASES):
                raise ValueError(
                    f"{path}: invalid sequence or unequal sequence and quality lengths at record {n}"
                )
            if min(quality) < 33 or max(quality) > 126:
                raise ValueError(f"{path}: invalid quality at record {n}")
            yield label, seq, quality
        if not n:
            raise ValueError(f"{path}: no FASTQ records")


def paired_records(path, mate=None):
    streams = [records(path)]
    if mate is not None:
        if Path(path).samefile(mate):
            raise ValueError("Mate files must be distinct")
        streams.append(records(mate))
    for n, pair in enumerate(zip_longest(*streams), 1):
        if None in pair:
            raise ValueError(f"Different mate counts at record {n}")
        if mate is not None:
            left, right = pair[0][0], pair[1][0]
            if (
                left.removesuffix(b"/1") != right.removesuffix(b"/2")
                or left.endswith(b"/2")
                or right.endswith(b"/1")
            ):
                raise ValueError(f"Mate IDs disagree at record {n}")
        yield pair


def summarize(path, mate=None):
    """Summarize one file or synchronized mates, assuming Phred+33 encoding."""
    total = bases = q30 = gc = called = longest = 0
    shortest = None
    for pair in paired_records(path, mate):
        for _, seq, quality in pair:
            total += 1
            bases += len(seq)
            shortest = min(shortest or len(seq), len(seq))
            longest = max(longest, len(seq))
            seq = seq.upper()
            g = seq.count(b"G") + seq.count(b"C")
            gc += g
            called += g + seq.count(b"A") + seq.count(b"T")
            q30 += len(quality.translate(None, LOW_QUALITY))
    return dict(
        reads=total,
        bases=bases,
        min_length=shortest,
        max_length=longest,
        mean_length=round(bases / total, 4),
        gc_fraction=round(gc / called, 6) if called else None,
        q30_fraction=round(q30 / bases, 6),
    )


def inventory(directory):
    """Group conventional single files and paired mates by run basename."""
    files = defaultdict(dict)
    for path in sorted(Path(directory).absolute().iterdir()):
        m = PATTERN.fullmatch(path.name)
        if not path.is_file() or not m:
            continue
        acc, mate = m.groups()
        if mate in files[acc]:
            raise ValueError(f"Duplicate input for {acc}: {path}")
        files[acc][mate] = path
    if not files:
        raise ValueError(f"No FASTQ files in {directory}")
    for acc, group in sorted(files.items()):
        if set(group) not in ({None}, {"1", "2"}):
            raise ValueError(f"Missing mate or ambiguous files for {acc}")
        yield dict(
            Accession=acc, Fastq1=str(group.get(None) or group["1"]), Fastq2=str(group.get("2", ""))
        )


def inspect_directory(directory):
    for row in inventory(directory):
        yield {**row, "Validated": 1, **summarize(row["Fastq1"], row["Fastq2"] or None)}
