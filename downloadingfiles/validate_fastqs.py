#!/usr/bin/env python3
"""Check all reads and any existing checksums, without modifying inputs."""
import argparse
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from biowzrd.reads import PATTERN, fingerprint, summarize


def load_checksums(path):
    checksums = {}
    if path.exists():
        for line in path.read_text().splitlines():
            if not line.strip():
                continue
            digest, name = line.split(maxsplit=1)
            key = name.lstrip("*").removeprefix("./")
            if key in checksums:
                raise ValueError(f"Duplicate checksums for {key}")
            checksums[key] = digest.lower()
    return checksums


def main(base_dir="fastq_data", max_workers=1):
    root = Path(base_dir)
    known = load_checksums(root / "checksums.md5")
    files = sorted(p for p in root.rglob("*") if p.is_file() and PATTERN.fullmatch(p.name))
    if not files:
        raise ValueError(f"No FASTQ files in {root}")
    failed = False
    for path in files:
        try:
            expected = known.get(path.relative_to(root).as_posix(), known.get(path.name))
            if expected and fingerprint(path, "md5") != expected:
                raise ValueError("MD5 mismatch")
            print(f"[OK] {path}: {summarize(path)['reads']} reads")
        except (ValueError, OSError, EOFError, zlib.error) as exc:
            failed = True
            print(f"[FAIL] {path}: {exc}", file=sys.stderr)
    return int(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", default="fastq_data")
    try:
        raise SystemExit(main(parser.parse_args().directory))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
