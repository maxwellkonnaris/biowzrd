#!/usr/bin/env python3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from biowzrd.cli import main
from biowzrd.tables import join_metadata

def merge_files(read_level_file, sample_level_file, output_file, chunksize=100000):
    return join_metadata(read_level_file, sample_level_file, output_file)

if __name__ == "__main__":
    raise SystemExit(main(["merge", *sys.argv[1:]]))
