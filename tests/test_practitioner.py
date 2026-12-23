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
    assert {r["measure"] for r in rows(out / "step_impact.tsv")} == {"depth"}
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


def test_shared_coordinates_respect_front_trims_and_short_reads():
    sequence = "ACGT" * 60
    rows_ = [
        dict(run=key, step="trimming", configuration=json.dumps({"trimming": trim}))
        for key, trim in [("a", ["none", 0]), ("b", ["fixed front", 3])]
    ]
    counts = {
        "a": Counter({sequence: 80, sequence + "N" * 10 + "G" * 70: 20, "TTG": 2}),
        "b": Counter({sequence[3:210]: 100}),
    }
    matrices = {k: {"final": {"s": v}} for k, v in counts.items()}
    mapping = {(k, f): f for k, v in counts.items() for f in v}
    region = amplicons.align_features(rows_, matrices, mapping)
    assert (region["start"], region["end"]) == (4, 203)
    label = mapping["a", sequence]
    assert label.startswith("SR-") and region["features"][label] == sequence[3:203]
    assert mapping["b", sequence[3:210]] == label
    assert matrices["a"]["final"]["s"] == {label: 100, "Unassigned": 2}
    assert matrices["b"]["final"]["s"] == {label: 100}


def test_depth_projection_and_fixed_backgrounds(tmp_path):
    folder = tmp_path / "reads"
    folder.mkdir()
    write(
        folder / "a.fastq",
        "".join(f"@id{i}\n{'ACGT'[i % 4] * 80}\n+\n{'I' * 80}\n" for i in range(300)),
    )
    for cap in (100, 300):
        out = tmp_path / str(cap)
        sensitivity.sensitivity(out, folder, backgrounds=2, reads_per_sample=cap)
        for row in rows(out / "decisions.tsv"):
            assert row["analyzed_per_sample"] == str(cap)
            assert row["available_per_sample"] == "300"
        for row in rows(out / "step_impact.tsv"):
            if row["measure"] == "richness":
                assert row["projected_split_noise"] == ""
            elif row["half_floor"]:
                scale = cap / 300 if row["measure"] == "composition" else 300 / cap
                assert float(row["projected_split_noise"]) == pytest.approx(
                    float(row["half_floor"]) * scale
                )
    assert (tmp_path / "100/design.tsv").read_bytes() == (
        tmp_path / "300/design.tsv"
    ).read_bytes()


def test_null_signs_are_not_reversals(tmp_path, monkeypatch):
    write(
        tmp_path / "groups.tsv",
        "dataset\tsample\tgroup\nD\tA\tx\nD\tB\tx\nD\tC\ty\nD\tD\ty\n",
    )
    runs = [
        dict(
            run=str(i),
            dataset="D",
            step="s",
            background="1",
            tool="m",
            setting=str(i),
            role="choice",
        )
        for i in (1, 2)
    ]
    matrices = {
        str(i): {"final": {s: {f"f{j}": i for j in range(51)} for s in "ABCD"}}
        for i in (1, 2)
    }

    def fake(features, names, values, *args):
        pos = values[0][0] == 1
        return (
            [
                dict(
                    feature=f,
                    mean_log2_effect=1e-6 if pos else -1e-6,
                    p_adj_bh=0.01 if pos and f == "f50" else 0.9,
                )
                for f in features
            ],
            {},
            [],
        )

    monkeypatch.setattr(stability.aldex, "compare", fake)
    out = stability.compare(tmp_path, runs, matrices, {}, "x", "y", 42, 128, 0.5)
    assert Counter(r["conclusion"] for r in out["conclusions"]) == {
        "Never BH significant": 50,
        "BH significance changes": 1,
    }


def test_ampliseq_split_and_clustered_results(tmp_path):
    import gzip

    from biowzrd import ampliseq, reads

    for j in (1, 2):
        with gzip.open(tmp_path / f"r{j}.fq.gz", "wt") as f:
            for i in range(9):
                f.write(f"@pair{i}/{j}\nACGT\n+\nIIII\n")
    sheet = write(
        tmp_path / "sheet.tsv",
        f"sample\tfastq_1\tfastq_2\trun\nA\t{tmp_path / 'r1.fq.gz'}\t{tmp_path / 'r2.fq.gz'}\t1\n",
    )
    choices = write(
        tmp_path / "choices.tsv",
        "id\tstep\ttool\tsetting\treason\n"
        "a\tclustering\tVSEARCH\tvsearch_cluster=true vsearch_cluster_id=0.98\tx\n"
        "b\tclustering\tVSEARCH\tvsearch_cluster=false\ty\n"
        "c\tdenoising\tDADA2\tsample_inference=pseudo\tx\n"
        "d\tread_use\tDADA2\tmergepairs_strategy=merge\tx\n",
    )
    root = tmp_path / "plan"
    design.plan(
        root,
        choices=choices,
        ampliseq=[sheet],
        already_trimmed=True,
        backgrounds=1,
        split_reads=True,
    )
    halves = []
    for j in (1, 2):
        r = rows(root / f"half{j}.tsv")[0]
        assert r["run"] == "1"
        halves.append(
            {pair[0][0] for pair in reads.paired_records(r["fastq_1"], r["fastq_2"])}
        )
    assert list(map(len, halves)) == [4, 5] and not halves[0] & halves[1]
    assert halves[0] | halves[1] == {f"pair{i}/1".encode() for i in range(9)}
    commands = rows(root / "ampliseq.tsv")
    assert len(commands) == 6
    assert "--vsearch_cluster --vsearch_cluster_id 0.98" in commands[0]["command"]
    assert "--vsearch_cluster" not in commands[1]["command"]
    for r in commands:
        assert all(
            k in r["command"]
            for k in (
                "--sample_inference pseudo",
                "--skip_taxonomy",
                "--mergepairs_strategy merge",
            )
        )
        cluster = r["clustered"] == "1"
        d = root / "results" / r["run"] / ("vsearch_cluster" if cluster else "dada2")
        d.mkdir(parents=True)
        write(
            d / ("ASV_post_clustering_filtered.fna" if cluster else "ASV_seqs.fasta"),
            f">id\n{'G' * 80}\n",
        )
        write(
            d
            / (
                "ASV_post_clustering_filtered.table.tsv" if cluster else "ASV_table.tsv"
            ),
            f"ASV\tA\nid\t{3 if cluster else 2}\n",
        )
    result = ampliseq.load(root, rows(root / "design.tsv"))[1]
    assert result["R000001"]["final"]["A"]["G" * 80] == 3
    assert result["R000002"]["final"]["A"]["G" * 80] == 2
    with pytest.raises(ValueError):
        ampliseq.flags(
            dict(step="denoising", tool="DADA2", setting="sample_inference=garbage")
        )


def test_fastq_report_in_chrome(tmp_path):
    import shutil
    import subprocess

    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome:
        pytest.skip("Chrome or Chromium required for browser regression")
    folder = tmp_path / "reads"
    folder.mkdir()
    write(
        folder / "s.fastq",
        "".join(f"@r{i}\n{'ACGT' * 25}\n+\n{'I' * 100}\n" for i in range(60)),
    )
    out = tmp_path / "report"
    sensitivity.sensitivity(out, folder, backgrounds=1)
    dom = subprocess.run(
        [
            chrome,
            "--headless",
            "--disable-gpu",
            "--disable-background-networking",
            f"--user-data-dir={tmp_path / 'profile'}",
            "--dump-dom",
            (out / "report.html").as_uri(),
        ],
        capture_output=True,
        check=True,
        timeout=45,
    ).stdout.decode()
    assert 'id="chart"><button' in dom
    assert "60 of 60 fragments analyzed" in dom
    assert "Evaluated at 60 of 60" in dom
    assert 'id="region">Shared forward bases 1–94' in dom
    assert "above own reference" in dom


def test_verdict_counts_backgrounds_instead_of_averaging_noise():
    design, matrices = [], {}
    for bg in range(1, 6):
        # Three clear comparisons, a highly variable shallow split and a missing control.
        pairs = [
            ("choice", 60, 40),
            ("choice", 40, 60),
            ("half1", 12, 0) if bg == 4 else ("half1", 50, 50),
        ]
        if bg != 5:
            pairs.append(("half2", 0, 14) if bg == 4 else ("half2", 50, 50))
        for role, x, y in pairs:
            run = str(len(design))
            design.append(
                dict(
                    dataset="Study",
                    step="filter",
                    tool=run,
                    background=bg,
                    run=run,
                    role=role,
                )
            )
            matrices[run] = {"final": {"S": Counter(x=x, y=y)}}
    data = spread.summarize(design, matrices, {}, 42, 20)
    rows_ = [r for r in data["backgrounds"] if r["measure"] == "composition"]
    assert sum(r["total"] for r in rows_[:4]) < sum(r["noise_floor"] for r in rows_[:4])
    assert [r["above_reference"] for r in rows_] == [1, 1, 1, 0, ""]
    assert rows_[3]["low_half_depth"] and rows_[3]["min_half_depth"] == 12
    assert rows_[4]["min_half_depth"] == ""
    status = [dict(status="finished") for r in design]
    decisions = {r["measure"]: r for r in sensitivity.decisions(data, status, design)}
    r = decisions["composition"]
    assert r["assessment"] == "Above reference in 3 of 4 backgrounds"
    assert r["planned_backgrounds"] == 5 and r["low_depth_backgrounds"] == 1
    assert "most assessed" in r["action"]
    assert decisions["richness"]["assessed_backgrounds"] == 0


def test_local_reference_uses_reruns_and_does_not_count_ties():
    design, matrices = [], {}
    for i, (role, n) in enumerate(
        [
            ("choice", 12),
            ("choice", 8),
            ("half1", 5),
            ("half2", 5),
            ("repeat1", 20),
            ("repeat2", 10),
        ]
    ):
        design.append(
            dict(dataset="d", step="x", tool=str(i), background=1, run=i, role=role)
        )
        matrices[i] = {"final": {"s": Counter(x=n)}}
    results = spread.summarize(design, matrices, {}, 42, 10)
    rows_ = {r["measure"]: r for r in results["backgrounds"]}
    assert rows_["counts"]["noise_floor"] == 50
    assert rows_["counts"]["above_reference"] == 0
    assert rows_["composition"]["total"] == rows_["composition"]["noise_floor"] == 0
    assert rows_["composition"]["above_reference"] == 0


def test_imported_dna_windows_per_dataset_and_explicit_mapping(tmp_path):
    folder = tmp_path / "counts"
    folder.mkdir()
    write(
        folder / "design.tsv",
        "run\tdataset\tbackground\tstep\ttool\tsetting\n"
        + "".join(
            f"{d}{i}\t{d}\t1\ttrimming\ttrim\t{i}\n"
            for d in ("Long", "Short", "Labels")
            for i in (1, 2)
        ),
    )
    records = {
        "Long1": "acgt" * 60,
        "Long2": "ACGT" * 50 + "N" * 10 + "G" * 8,
        "Short1": "A" * 40,
        "Short2": "A" * 35,
        "Labels1": "OTU_1",
        "Labels2": "OTU_2",
    }
    write(
        folder / "counts.tsv",
        "run\tsample\tfeature\tcount\n"
        + "".join(f"{run}\ts\t{seq}\t12\n" for run, seq in records.items()),
    )
    out = tmp_path / "matched"
    sensitivity.sensitivity(out, folder)
    impacts = rows(out / "step_impact.tsv")
    composition = {
        r["dataset"]: float(r["total"])
        for r in impacts
        if r["measure"] == "composition"
    }
    assert composition == {"Long": 0, "Labels": 0.5}
    assert {r["measure"] for r in impacts if r["dataset"] == "Short"} == {"depth"}
    assert rows(out / "shared_regions.tsv")[0]["sequence"] == "ACGT" * 50
    assert {
        r["shared"]
        for r in rows(out / "feature_map.tsv")
        if r["run"].startswith("Long")
    } == {rows(out / "shared_regions.tsv")[0]["feature"]}
    reports.verify(out)
    pipelines.replay(out, tmp_path / "replay", folder)
    write(
        folder / "feature_map.tsv",
        "run\tfeature\tshared\n"
        + "".join(f"{run}\t{seq}\tID{run[-1]}\n" for run, seq in records.items()),
    )
    explicit = tmp_path / "explicit"
    sensitivity.sensitivity(explicit, folder)
    assert not (explicit / "shared_regions.tsv").exists()
    assert all(
        float(r["total"]) == 0.5
        for r in rows(explicit / "step_impact.tsv")
        if r["measure"] == "composition"
    )
