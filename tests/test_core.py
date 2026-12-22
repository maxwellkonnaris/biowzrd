import bz2
import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest

from biowzrd import reads, tables
from biowzrd.cli import main, parser

GOOD = b"@abc\nACGTN\n+\nI!I!I\n"


def test_all_help(capsys):
    commands = parser()._subparsers._group_actions[0].choices
    for command in commands:
        with pytest.raises(SystemExit) as exc:
            main([command, "--help"])
        assert exc.value.code == 0
        assert "usage:" in capsys.readouterr().out


def test_demo(tmp_path, capsys):
    dest = tmp_path / "demo folder"
    assert main(["demo", "-o", str(dest)]) == 0
    assert json.loads(capsys.readouterr().out)["reads"] == 4
    before = (dest / "merged.tsv").read_bytes()
    assert main(["demo", "-o", str(dest)]) == 1
    assert (dest / "merged.tsv").read_bytes() == before
    assert (dest / "COMPLETE").exists() and not (dest / "INCOMPLETE").exists()


@pytest.mark.parametrize(
    "suffix,compress", [(".fq", bytes), (".fastq.gz", gzip.compress), (".fq.bz2", bz2.compress)]
)
def test_read_stats(tmp_path, suffix, compress):
    p = tmp_path / ("run" + suffix)
    p.write_bytes(compress(GOOD))
    stats = reads.summarize(p)
    assert stats == dict(
        reads=1, bases=5, min_length=5, max_length=5, mean_length=5, gc_fraction=0.5, q30_fraction=0.6
    )
    assert main(["validate", str(p), "--md5", reads.fingerprint(p, "md5")]) == 0
    before = p.read_bytes()
    assert main(["validate", str(p), "--sha256", "0" * 64]) == 1
    assert p.read_bytes() == before


@pytest.mark.parametrize(
    "bad", [b"", GOOD * 18 + b"@bad\nTG\n+\nI\n", b"@x\nA\n-\nI\n", b"@x\nA\n+\n \n", b"bad gzip"]
)
def test_corrupt_input(tmp_path, bad):
    p = tmp_path / "bad.fastq.gz"
    before = bad if bad == b"bad gzip" else gzip.compress(bad)
    p.write_bytes(before)
    assert main(["inventory", str(tmp_path), "-o", str(tmp_path / "out.tsv")]) == 1
    assert not (tmp_path / "out.tsv").exists() and p.read_bytes() == before


def test_mates(tmp_path):
    first, second = (tmp_path / f"run.01_R{n}_001.fq" for n in (1, 2))
    first.write_bytes(GOOD.replace(b"abc", b"abc/1"))
    with pytest.raises(ValueError, match="Missing mate"):
        list(reads.inventory(tmp_path))
    second.write_bytes(GOOD.replace(b"abc", b"abc/2"))
    (row,) = reads.inspect_directory(tmp_path)
    assert row["reads"] == 2 and row["Accession"] == "run.01"
    second.write_bytes(GOOD * 2)
    with pytest.raises(ValueError, match="counts"):
        reads.summarize(first, second)
    second.write_bytes(GOOD.replace(b"abc", b"xyz"))
    with pytest.raises(ValueError, match="IDs"):
        reads.summarize(first, second)
    with pytest.raises(ValueError, match="distinct"):
        reads.summarize(first, first)
    (tmp_path / "run.01.fastq").write_bytes(GOOD)
    with pytest.raises(ValueError, match="ambiguous"):
        list(reads.inventory(tmp_path))


def test_check(tmp_path, capsys):
    (tmp_path / "run.fq").write_bytes(GOOD)
    expected = tmp_path / "list.txt"
    expected.write_text("run\nabsent\n")
    assert main(["check", str(expected), str(tmp_path)]) == 1
    assert json.loads(capsys.readouterr().out)["missing"] == ["absent"]


def test_merge(tmp_path):
    a, b, c = [tmp_path / x for x in ("a.csv", "b.tsv", "c.tsv")]
    a.write_text('Accession,Field\n001,"a,b"\n002,a\n')
    b.write_text("Run\tGroup\n001\tB\n")
    with pytest.raises(ValueError, match="matching"):
        tables.join_metadata(a, b, c)
    assert not c.exists()
    assert tables.join_metadata(a, b, c, allow_missing=True) == 2
    assert list(tables.rows(c)) == [
        dict(Accession="001", Field="a,b", Group="B"),
        dict(Accession="002", Field="a", Group=""),
    ]
    with pytest.raises(FileExistsError):
        tables.join_metadata(a, b, c, allow_missing=True)
    b.write_text("Run\tGroup\n001\tA\n001\tB\n")
    with pytest.raises(ValueError, match="duplicate"):
        tables.join_metadata(a, b, tmp_path / "other")


@pytest.mark.parametrize(
    "data",
    [
        "Run,Run\n1,2\n",
        "A,B\n1\n",
        "version https://git-lfs.github.com/spec/v1\n",
        "A,B\n1,2,3\n",
        'A,B\n"x,y\n',
    ],
)
def test_malformed(tmp_path, data):
    p = tmp_path / "a"
    p.write_text(data)
    with pytest.raises((ValueError, tables.csv.Error)):
        list(tables.rows(p))


def test_manifest_to_reads(tmp_path):
    runs, studies, manifest, inventory, ready = [
        tmp_path / x for x in ("runs", "studies", "manifest.csv", "inventory.tsv", "ready.csv")
    ]
    runs.write_text("study_accession\trun_accession\nP1\tRUN01\n")
    studies.write_text('accession,sequencingtype\n"P1;P2",16S\n')
    assert tables.make_manifest(runs, studies, manifest) == 1
    (tmp_path / "RUN01.fq").write_bytes(GOOD)
    tables.write_rows(inventory, reads.inspect_directory(tmp_path))
    tables.join_metadata(manifest, inventory, ready, "RunAccession", "Accession")
    assert main(["prepare", str(manifest), str(tmp_path), "-o", str(tmp_path / "prepared.csv")]) == 0
    assert ready.read_bytes() == (tmp_path / "prepared.csv").read_bytes()
    (row,) = tables.rows(ready)
    assert row["Validated"] == "1" and Path(row["Fastq1"]).is_file() and row["SequencingType"] == "16S"
    studies.write_text("accession,sequencingtype\nP1,16S\nP1,shotgun\n")
    with pytest.raises(ValueError, match="conflicting"):
        tables.make_manifest(runs, studies, tmp_path / "conflict")


def test_legacy_validator(tmp_path):
    script = Path(__file__).resolve().parents[1] / "downloadingfiles" / "validate_fastqs.py"
    if not script.exists():
        pytest.skip("source checkout only")
    p = tmp_path / "run.fastq.gz"
    before = gzip.compress(GOOD)
    p.write_bytes(before)
    (tmp_path / "checksums.md5").write_text("0" * 32 + "  run.fastq.gz\n")
    check = subprocess.run([sys.executable, str(script), str(tmp_path)], capture_output=True)
    assert check.returncode == 1 and b"MD5 mismatch" in check.stderr
    assert p.read_bytes() == before


def test_legacy_scratch_and_run_boundaries(tmp_path):
    pytest.importorskip("fcntl")
    repo = Path(__file__).resolve().parents[1]
    if not (repo / "downloadingfiles").is_dir():
        pytest.skip("source checkout only")
    from downloadingfiles import download_fastq as single
    from downloadingfiles import download_fastq_2 as batch

    p = tmp_path / "SRR1_1.fastq.gz"
    p.write_bytes(b"sample")
    other = tmp_path / "SRR10.fastq.gz"
    other.write_bytes(b"unrelated")
    for mod in (single, batch):
        assert mod.accession_files(tmp_path, "SRR1", ".fastq.gz") == [str(p)]
    batch.remove_file_safely(p, tmp_path / "log", tmp_path / "lock")
    (backup,) = tmp_path.glob(".biowzrd-preserved-*/SRR1_1.fastq.gz")
    assert backup.read_bytes() == b"sample"
    result = subprocess.run(
        [sys.executable, batch.__file__, "--tmp-dir", str(tmp_path), "--accessions-file", "missing"],
        cwd=tmp_path,
        capture_output=True,
    )
    assert result.returncode != 0 and other.read_bytes() == b"unrelated"
    dry = subprocess.run(
        [sys.executable, single.__file__, "--accession", "SRR1", "--dry-run"],
        cwd=tmp_path,
        capture_output=True,
    )
    assert dry.returncode == 0 and b"Would retrieve" in dry.stdout
