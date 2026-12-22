#!/usr/bin/env python3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from biowzrd.cli import main

if __name__ == "__main__":
    raise SystemExit(main(["manifest", "-r", "run_accessions.csv", "-s", "silverman_datarepo.csv",
                           "-o", "input.csv", *sys.argv[1:]]))
