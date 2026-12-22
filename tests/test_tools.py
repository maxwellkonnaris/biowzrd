import gzip
import json
import random
import shutil
import sys
import types
from pathlib import Path

import pytest

from biowzrd import tables, tools
from biowzrd.cli import main


def test_optional_files(tmp_path):
    assert main(["theme", "-o", str(tmp_path / "theme.R")]) == 0
    assert "maxwell_theme" in (tmp_path / "theme.R").read_text()
    assert tools.asset("run_dada2.R").is_file()


def test_missing_tool(tmp_path, monkeypatch):
    p = tmp_path / "r.fq"
    p.write_text("@x\nAC\n+\nII\n")
    monkeypatch.setattr(shutil, "which", lambda *a: None)
    assert main(["qc", str(p), "-o", str(tmp_path / "qc")]) == 1
    assert (tmp_path / "qc" / "INCOMPLETE").exists()
    assert not (tmp_path / "qc" / "COMPLETE").exists()


def test_symlink_output(tmp_path):
    link = tmp_path / "link"
    try:
        link.symlink_to(tmp_path / "other", target_is_directory=True)
    except OSError:
        pytest.skip("symlinks unavailable")
    assert main(["demo", "-o", str(link)]) == 1
    assert not (tmp_path / "other").exists()


def test_prune(tmp_path):
    pytest.importorskip("Bio")
    source, tips, out = [tmp_path / x for x in ("a.nwk", "tips", "small.nwk")]
    source.write_text("((a:1,b:2):3,c:4);")
    tips.write_text("a\nc\n")
    result = tools.prune(source, tips, out)
    assert result == {"tips": 2} and "a:4" in out.read_text()
    tips.write_text("a\nabsent\n")
    with pytest.raises(ValueError, match="Unknown tips"):
        tools.prune(source, tips, tmp_path / "bad.nwk")


def test_tokenizer(tmp_path):
    pytest.importorskip("Bio")
    tok = pytest.importorskip("tokenizers")
    fasta = tmp_path / "file.fa.gz"
    fasta.write_bytes(gzip.compress(b">first\nACGTACGT\n>second\nAATT\n"))
    fastq = tmp_path / "file.fastq"
    fastq.write_text("@one\nGGT\n+\nIII\n")
    out = tmp_path / "model.json"
    assert main(["tokenize", str(fasta), str(fastq), "--vocab-size", "32", "-o", str(out)]) == 0
    model = tok.Tokenizer.from_file(str(out))
    assert model.encode("ACGT").ids == model.encode("acgt").ids
    assert "[UNK]" not in model.encode("ACGT").tokens
    fastq.write_text("")
    assert main(["tokenize", str(fastq), "-o", str(tmp_path / "bad.json")]) == 1
    assert not (tmp_path / "bad.json").exists()


def test_embeddings_stay_local(tmp_path, monkeypatch):
    class Model:
        def __init__(self, model, **kwargs):
            assert Path(model) == tmp_path and kwargs == dict(
                local_files_only=True, trust_remote_code=False
            )

        def encode(self, texts, batch_size):
            assert len(texts) <= batch_size
            return [[1.0, 2.0] for _ in texts]

    monkeypatch.setitem(
        sys.modules, "sentence_transformers", types.SimpleNamespace(SentenceTransformer=Model)
    )
    p, out = tmp_path / "source.csv", tmp_path / "data.tsv"
    p.write_text("name\nabc\ndef\n")
    assert main(["embed", str(p), "--model", str(tmp_path), "--batch-size", "1", "-o", str(out)]) == 0
    assert [r["row"] for r in tables.rows(out)] == ["1", "2"]


def test_counts_contract(tmp_path, monkeypatch):
    p = tmp_path / "r.fq"
    p.write_text("@x\nAC\n+\nII\n")
    m = tmp_path / "manifest.csv"
    m.write_text("Bioproject,RunAccession,Fastq1,Fastq2\nABC,X,r.fq,r2.fq\n")
    tax = tmp_path / "test.fa"
    tax.write_text("placeholder")
    args = [
        "counts-16s",
        "-i",
        str(m),
        "--project",
        "ABC",
        "--taxonomy",
        str(tax),
        "-o",
        str(tmp_path / "counts"),
    ]
    assert main(args) == 1 and not (tmp_path / "counts").exists()
    m.write_text("Bioproject,RunAccession,Fastq1,Fastq2\nABC,X,r.fq,\n")

    def run(cmd, root, expected):
        assert cmd[:4] == ["Rscript", "--vanilla", tools.asset("run_dada2.R"), "ABC"]
        assert cmd[-1] == tax and cmd[5] == 1
        assert next(tables.rows(cmd[4]))["Fastq1"] == str(p.resolve())
        for path in expected:
            path.write_text("stub")

    monkeypatch.setattr(tools, "run", run)
    assert main(args) == 0


@pytest.mark.parametrize("profiler", ["motus", "metaphlan"])
def test_native_profile_command(tmp_path, monkeypatch, profiler):
    p = tmp_path / "sample name.fq"
    p.write_text("@x\nAC\n+\nII\n")

    def run(cmd, root, expected):
        assert cmd[0] == profiler and str(p.resolve()) in list(map(str, cmd))
        if profiler == "metaphlan":
            assert "--offline" in cmd
        expected[0].write_text("native format")

    monkeypatch.setattr(tools, "run", run)
    assert (
        main(
            [
                "profile",
                str(p),
                "--method",
                profiler,
                "--database",
                str(tmp_path),
                "-o",
                str(tmp_path / "out"),
            ]
        )
        == 0
    )


@pytest.mark.parametrize("name,exe", [("kmers", "jellyfish"), ("qc", "fastp")])
def test_native_tools(tmp_path, name, exe):
    if not shutil.which(exe):
        pytest.skip(f"optional {exe} unavailable")
    seq = tmp_path / "sample file.fastq"
    rand = random.Random(19)
    with seq.open("w", newline="\n") as f:
        for i in range(200):
            f.write(f"@r{i}\n{''.join(rand.choices('ACGT', k=80))}\n+\n{'I' * 80}\n")
    out = tmp_path / "my results"
    extra = ["-k", "5"] if name == "kmers" else []
    assert main([name, str(seq), "-o", str(out), *extra]) == 0
    assert (out / "COMPLETE").is_file()
    if name == "kmers":
        assert (
            sum(int(line.split()[-1]) for line in (out / "counts.txt").read_text().splitlines())
            == 200 * 76
        )
    else:
        assert (
            json.loads((out / "fastp.json").read_text())["summary"]["before_filtering"]["total_reads"]
            == 200
        )
