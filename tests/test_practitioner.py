import csv
import json
import random
from collections import Counter

import pytest

from biowzrd import (
    amplicons,
    design,
    pipelines,
    reports,
    sensitivity,
    spread,
    stability,
)


def write(path, content):
    path.write_text(content, encoding="utf8")
    return path


def rows(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_sampling_noise_known_distribution():
    rng = random.Random(91)
    runs = []
    matrices = {}
    for role in ("choice", "choice", "repeat1", "repeat2", "half1", "half2"):
        run = str(len(runs))
        runs.append(
            dict(run=run, role=role, tool=run, dataset="D", step="x", background="1")
        )
        n = 50 if role.startswith("half") else 100
        samples = {}
        for j in range(1200):
            a = sum(rng.random() < 0.3 for _ in range(n))
            samples[str(j)] = {"A": a, "B": n - a}
        matrices[run] = {"final": samples}
    x = {
        r["measure"]: r
        for r in spread.summarize(runs, matrices, {}, 42, 10)["step_impact"]
    }
    assert x["counts"]["half_floor"] == pytest.approx(42, rel=0.12)
    assert x["composition"]["half_floor"] == pytest.approx(0.0042, rel=0.12)
    assert spread.interval([1] * 5, rng, 20) == ("", "")
    assert spread.interval([1] * 6, rng, 20) == (1, 1)
    matrices["3"] = matrices["2"]
    for r in spread.summarize(runs[:-1], matrices, {}, 42, 10)["step_impact"]:
        assert r["repeat_floor"] == 0 and r["noise_floor"] == ""


def test_overlap_disagreement():
    assert not amplicons.overlap(b"A" * 10, b"!" * 10, b"CAAAAAAAAA", b"I" * 10, 10, 0)
    assert (
        amplicons.overlap(b"A" * 10, b"!" * 10, b"CAAAAAAAAA", b"I" * 10, 10, 0.1)[0][0]
        == b"CAAAAAAAAA"
    )
    assert not amplicons.overlap(
        b"A" * 10, b"!" * 10, b"CCAAAAAAAA", b"I" * 10, 10, 0.1
    )


def test_per_library_sampling_custom_levels_and_replay(tmp_path):
    folder = tmp_path / "inputs"
    folder.mkdir()
    for sample in ("a", "b"):
        write(
            folder / (sample + ".fq"),
            "".join(
                f"@id{i}\n{'ACGT'[i % 4] * 10}\n+\nIIIIIIIIII\n" for i in range(150)
            ),
        )
    write(
        folder / "choices.tsv",
        "id\tstep\ttool\tsetting\treason\nf\ttrimming\tfixed front\t2\tfront\nt\ttrimming\ttruncate\t5\tlength\n",
    )
    out = tmp_path / "out"
    sensitivity.sensitivity(
        out, folder, backgrounds=1, reads_per_sample=20, export_run="R000001"
    )
    assert [r["analyzed"] for r in rows(out / "sampling.tsv")] == ["20", "20"]
    assert [r["sampled_out"] for r in rows(out / "sampling.tsv")] == ["130", "130"]
    assert {r["reason"] for r in rows(out / "design.tsv")} == {"front", "length"}
    biom = json.loads((out / "matrix.biom").read_text())
    assert biom["shape"][1] == 2 and (out / "matrix.tsv").exists()
    pipelines.replay(out, tmp_path / "replay", folder)
    with pytest.raises(ValueError, match="Available here"):
        sensitivity.sensitivity(tmp_path / "bad", folder, steps=["typo"])


def test_empty_warning_and_default_name(tmp_path):
    folder = tmp_path / "inputs"
    folder.mkdir()
    write(folder / "x.fastq", "@a\nACGT\n+\n!!!!\n")
    out = tmp_path / "out"
    summary = sensitivity.sensitivity(out, folder, backgrounds=1)["summary"]
    assert "Warning" in summary["warnings"][0]
    assert "minimum_count" in {r["step"] for r in rows(out / "design.tsv")}
    assert "denoising" not in {r["step"] for r in rows(out / "design.tsv")}


def test_ampliseq_bridge(tmp_path):
    sheet = write(
        tmp_path / "samples.tsv", "sample\tfastq_1\nA\t/a.fq.gz\nB\t/b.fq.gz\n"
    )
    choices = write(
        tmp_path / "choices.tsv",
        "id\tstep\ttool\tsetting\treason\nx\tfiltering\tDADA2\tmax_ee=1\tx\ny\tfiltering\tDADA2\tmax_ee=2\ty\n",
    )
    root = tmp_path / "plan"
    design.plan(
        root, choices=choices, backgrounds=1, ampliseq=[sheet], already_trimmed=True
    )
    commands = rows(root / "ampliseq.tsv")
    assert len(commands) == 4 and "--max_ee 1" in commands[0]["command"]
    assert "-r 3.2.0" in commands[0]["command"]
    for i, r in enumerate(commands):
        d = root / "results" / r["run"] / "dada2"
        d.mkdir(parents=True)
        write(d / "ASV_seqs.fasta", f">id{i}\nACTG\n")
        write(d / "ASV_table.tsv", f"ASV\tA\tB\nid{i}\t{4 + i}\t8\n")
    out = tmp_path / "report"
    sensitivity.sensitivity(out, root)
    assert {r["feature"] for r in rows(out / "counts.tsv")} == {"ACTG"}
    assert all(not r["noise_floor"] for r in rows(out / "step_impact.tsv"))
    reports.verify(out)
    pipelines.replay(out, tmp_path / "repeat", root)


def test_stability_keeps_missing_runs_and_direction(tmp_path, monkeypatch):
    write(
        tmp_path / "groups.tsv",
        "dataset\tsample\tgroup\nD\tA\tx\nD\tB\tx\nD\tC\ty\nD\tD\ty\n",
    )
    runs = [
        dict(
            run=str(i),
            dataset="D",
            step="f",
            background="1",
            tool="m",
            setting=str(i),
            role="choice",
        )
        for i in range(3)
    ]
    matrices = {
        str(i): {"final": {s: Counter(a=i + 1, b=10) for s in "ABCD"}} for i in range(2)
    }

    def fake(features, names, values, *args):
        return (
            [
                dict(
                    feature="a",
                    mean_log2_effect=1 if values[0][0] == 1 else -1,
                    p_adj_bh=0.01,
                ),
                dict(feature="b", mean_log2_effect=1, p_adj_bh=0.01),
            ],
            {},
            [],
        )

    monkeypatch.setattr(stability.aldex, "compare", fake)
    out = stability.compare(tmp_path, runs, matrices, {}, "x", "y", 10, 20, 0)
    a, b = out["conclusions"]
    assert a["conclusion"] == "Direction reverses" and a["tested"] == 2
    assert b["conclusion"] == "Incomplete evidence" and b["planned"] == 3
    assert out["conclusion_runs"][-1]["status"] == "skipped"
