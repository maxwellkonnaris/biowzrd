import json
from collections import defaultdict
from itertools import product

import pytest

from biowzrd import (
    aldex,
    amplicons,
    design,
    joint,
    pipelines,
    reports,
    sensitivity,
    spread,
    stability,
    tables,
)

np = pytest.importorskip("numpy")


def rows(root, name):
    return list(tables.rows(root / f"{name}.tsv"))


def test_grid_enumeration_and_sample():
    options = {"a": range(10), "b": range(6), "c": range(6)}

    def grid(n, seed=12):
        return design.configurations(options, lambda c: True, seed, n)

    assert len(grid(360)) == 360
    assert grid(60) == grid(60) != grid(60, 11)
    assert len({tuple(x.values()) for x in grid(60)}) == 60
    assert len(design.configurations(options, lambda c: c["b"] != 0, 2, 360)) == 300
    with pytest.raises(ValueError, match="compatible"):
        design.configurations(options, lambda c: False, 0, 60)


def test_joint_variance_identity():
    ab = list(product((-1, 1), repeat=2))
    configs = [{"trim": (str(a), "x"), "filter": ("q", str(b))} for a, b in ab]
    y = np.array([10 + 2 * a + 3 * b + 4 * a * b for a, b in ab])
    basis = spread.joint_basis(configs)
    energy = spread.joint_energy(np.outer(y, y), basis)
    assert dict(zip(basis[2], energy)) == pytest.approx(
        {
            ("trim", "method"): 4,
            ("filter", "parameter"): 9,
            ("combined", "combination"): 16,
        }
    )
    assert sum(spread.shares(energy)) == pytest.approx(100)
    assert spread.leader(basis, energy) == "filter"
    interaction = np.array([a * b for a, b in ab])
    assert not spread.leader(
        basis, spread.joint_energy(np.outer(interaction, interaction), basis)
    )
    assert spread.joint_basis(configs[::3]) is None
    assert spread.shares(np.zeros(3)) is None


def test_nested_and_subset_invariance():
    configs = [
        {"a": a, "b": (b, "0")}
        for a, b in product([("A", "1"), ("A", "2"), ("B", "1")], "xyz")
    ][1:]

    def split(items, y):
        basis = spread.joint_basis(items)
        return dict(zip(basis[2], spread.joint_energy(np.outer(y, y), basis)))

    y = np.arange(len(configs), dtype=float)
    v = split(configs, y)
    assert v == pytest.approx(split(configs[::-1], y[::-1]))
    assert sum(v.values()) == pytest.approx(y.var())
    assert v["a", "method"] > 0 and v["a", "parameter"] > 0


def test_influence_and_missing_noise():
    configs = [{"a": ("m", a), "b": (b, "x")} for a, b in product("012", "pq")]
    y = np.array([10 * (c["a"][1] == "2") + (c["b"][0] == "q") for c in configs])
    out = defaultdict(list)
    warnings = []
    joint.partition(
        "d",
        "counts",
        configs,
        spread.joint_basis(configs),
        list(joint.omissions(configs)),
        [("unit", np.outer(y, y), None, 1)],
        42,
        50,
        out,
        warnings,
    )
    assert [x["setting"] for x in out["option_influence"] if x["changed"]] == ["2"]
    assert warnings and out["leave_one_out_shares"]
    assert all(r["low95"] == r["split_variance"] == "" for r in out["shares_counts"])


def test_import_joint_plan(tmp_path, monkeypatch):
    choices = tmp_path / "choices.tsv"
    choices.write_text(
        "id\tstep\ttool\tsetting\treason\n"
        "A\ttrimming\ttrim\t1\tshort\nB\ttrimming\ttrim\t2\tlong\n"
        "C\tfiltering\tq\t10\tfirst\nD\tfiltering\te\t20\tsecond\n"
    )
    src = tmp_path / "plan"
    design.plan(src, choices=choices, joint=True)
    plans = rows(src, "design")
    assert len(plans) == 12
    counts = ["run\tsample\tfeature\tcount"]
    stages = ["run\tsample\tstep\treads_in\treads_out"]
    for r in plans:
        c = json.loads(r["configuration"])
        den = 1 if r["role"] == "choice" else 2
        for i in range(6):
            s = f"{r['run']}\ts{i}"
            for f, n in [
                ("lost", 20 * (c["filtering"] == "C")),
                ("base", 40 + 2 * (c["trimming"] == "A")),
                ("other", 20),
            ]:
                counts.append(f"{s}\t{f}\t{n // den}")
            stages.append(f"{s}\tfiltering\t100\t{80 if i < 3 else 90}")
    (src / "counts.tsv").write_text("\n".join(counts) + "\n")
    (src / "step_reads.tsv").write_text("\n".join(stages) + "\n")
    (src / "groups.tsv").write_text(
        "dataset\tsample\tgroup\n"
        + "".join(f"Study\ts{i}\t{i // 3}\n" for i in range(6))
    )
    (src / "truth.tsv").write_text(
        "dataset\tsample\tfeature\tcount\nStudy\ts0\tbase\t40\n"
    )

    def fit(features, *args):
        return (
            [
                dict(
                    feature=f,
                    mean_log2_effect=1 if "lost" in features else -1,
                    p_adj_bh=0.01,
                )
                for f in features
            ],
            None,
            None,
        )

    monkeypatch.setattr(aldex, "runtime", lambda: "fixture")
    monkeypatch.setattr(aldex, "compare", fit)
    dest = tmp_path / "results"
    sensitivity.sensitivity(
        dest, src, draws=25, case="1", control="0", finding_draws=20
    )
    assert reports.verify(dest)["verified"] > 20
    assert len(rows(dest, "conclusion_runs")) == 12
    assert len(rows(dest, "finding_bootstrap")) == 20
    assert {r["change"] for r in rows(dest, "finding_changes")} == {"reverses"}
    assert {r["tested"] for r in rows(dest, "conclusions")} == {"2", "4"}
    assert rows(dest, "truth_changes")
    assert {float(r["gap_points"]) for r in rows(dest, "loss_gaps")} == {10.0}
    assert all(r["truth_distance"] for r in rows(dest, "option_metrics"))
    assert {float(r["mean_lost_pct"]) for r in rows(dest, "group_losses")} == {
        10.0,
        20.0,
    }
    assert any(
        float(r["percent"]) == pytest.approx(100 / 3) for r in rows(dest, "zero_rates")
    )
    assert {r["feature"] for r in rows(dest, "processing_zeros")} == {"lost"}
    assert any(r["feature"] == "lost" for r in rows(dest, "feature_losses"))
    for outcome in (
        "counts",
        "composition",
        "depth",
        "zeros",
        "richness",
        "detection",
        "effects",
        "findings",
    ):
        data = rows(dest, "shares_" + outcome)
        assert sum(float(r["share_pct"]) for r in data) == pytest.approx(100)
        assert all(r["low95"] and float(r["split_variance"]) == 0 for r in data)
    assert {
        r["step"] for r in rows(dest, "shares_findings") if float(r["share_pct"]) > 99
    } == {"filtering"}
    assert len(rows(dest, "pipeline_detection")) == 24


def test_joint_demo_replay(tmp_path):
    d = tmp_path / "result"
    sensitivity.sensitivity(
        d,
        demo=True,
        joint=True,
        steps=["filtering", "database"],
        max_pipelines=8,
        draws=25,
    )
    assert {
        r["method"] for r in rows(d, "option_metrics") if r["step"] == "database"
    } == {"complete", "partial"}
    assert all(r["pipelines"] == "8" for r in rows(d, "grid"))
    assert "/*REPORT*/null" not in (d / "report.html").read_text()
    pipelines.replay(d, tmp_path / "again")
    assert rows(d, "shares_counts") == rows(tmp_path / "again", "shares_counts")


@pytest.mark.parametrize("external,dada", [(True, False), (False, True), (True, True)])
def test_real_denoiser_background(monkeypatch, external, dada):
    raw = {"s": [((b"ACGT" * 25, b"I" * 100),)] * 30}
    monkeypatch.setattr(
        amplicons, "dada2", lambda data, *args: amplicons.frequencies(data)
    )
    monkeypatch.setattr(
        amplicons, "evaluate", lambda data, *args: amplicons.frequencies(data)
    )
    for joint_mode in (False, True):
        jobs = amplicons.sweep(
            "Study", raw, {}, 3, 42, 1, external, dada, ["filtering"], joint=joint_mode
        )
        methods = [
            json.loads(info["configuration"])["denoising"][0] for info, *_ in jobs
        ]
        assert methods and set(methods) <= {"DADA2", "VSEARCH UNOISE", "VSEARCH OTU"}


def test_database_files_change_assignment(tmp_path):
    src = tmp_path / "input"
    db = src / "databases"
    db.mkdir(parents=True)
    seqs = ["ACGT" * 25, "TGCA" * 25]
    (src / "s.fastq").write_text(
        "".join(f"@r{i}\n{seqs[i % 2]}\n+\n{'I' * 100}\n" for i in range(60))
    )
    ref = f"sequence\tshared\n{seqs[0]}\tTaxon1\n"
    (db / "curated.tsv").write_text(ref)
    (db / "expanded.tsv").write_text(ref + f"{seqs[1]}\tTaxon2\n")
    d = tmp_path / "result"
    sensitivity.sensitivity(d, src, joint=True, steps=["database"])
    assert {r["method"]: float(r["detected"]) for r in rows(d, "option_metrics")} == {
        "curated": 1,
        "expanded": 2,
    }
    assert {float(r["zeros"]) for r in rows(d, "option_metrics")} == {0, 1}
    assert all(r["low95"] == "" for r in rows(d, "shares_richness"))
    assert any(float(r["percent"]) == 50 for r in rows(d, "zero_rates"))


def test_split_scales_and_aliased_design():
    full = [{"f": 10}, {"f": 12}]
    halves = [[{"f": 4}, {"f": 6}], [{"f": 6}, {"f": 6}]]
    matrix, noise = joint.sample_grams(full, ["f"], halves, "counts")
    assert noise[1, 1] == matrix[1, 1] == 4
    keys = dict(dataset="D", role="choice", configuration='{"a":["A",1]}')
    with pytest.raises(ValueError, match="Duplicate joint"):
        joint.normalize([dict(keys, run="X"), dict(keys, run="Y")], None)
    with pytest.raises(ValueError, match="control"):
        joint.normalize([dict(keys, run="X", role="half1")], None)


def test_uncertain_panel_avoids_ineligible_refits(tmp_path, monkeypatch):
    (tmp_path / "groups.tsv").write_text(
        "dataset\tsample\tgroup\n" + "".join(f"D\ts{i}\t{i // 3}\n" for i in range(6))
    )
    x = {f"s{i}": {"common": 10, f"rare{i}": 1} for i in range(6)}
    matrices = {"run": {"final": x}}
    monkeypatch.setattr(
        aldex, "compare", lambda *args: pytest.fail("Incomplete panel was fitted")
    )
    trial = list(
        stability.finding_resamples(
            tmp_path,
            "D",
            ["run"],
            matrices,
            ["common"] + [f"rare{i}" for i in range(6)],
            dict(seed=42, finding_draws=1),
        )
    )
    assert len(trial) == 1 and trial[0][0] < 7 and trial[0][1] is None
