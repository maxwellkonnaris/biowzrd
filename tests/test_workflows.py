import json
from collections import defaultdict

import pytest

from biowzrd import aldex, reports, sensitivity, tables, workflows

np = pytest.importorskip("numpy")


def test_workflow_variance_identity():
    # A has two levels. B has a 2x2 interaction. Equal workflow weights.
    groups = {"A": [0, 1], "B": [2, 3, 4, 5]}
    configs = [{"pool": v} for v in (0, 1)] + [
        {"id": i, "cut": j} for i in range(2) for j in range(2)
    ]
    values = np.array([0.0, 2.0, 4.0, 6.0, 6.0, 4.0])
    by = {
        (r["workflow"], r["source"]): r
        for r in workflows.partition(np.outer(values, values), groups, configs)
    }
    assert by["All", "Between workflows"]["variance"] == pytest.approx(4)
    assert by["All", "Within workflows"]["variance"] == pytest.approx(1)
    assert by["A", "pool"]["share_pct"] == pytest.approx(100)
    assert by["B", "Interactions"]["share_pct"] == pytest.approx(100)
    assert by["B", "id"]["variance"] == pytest.approx(0)
    assert all(
        r["share_pct"] == ""
        for r in workflows.partition(np.zeros((6, 6)), groups, configs)
    )


def fixture(src, fail=False):
    src.mkdir()
    design = []
    counts = []
    for run, w, key, value, n in [
        ("A", "one", "pool", 0, 2),
        ("B", "one", "pool", 1, 4),
        ("C", "two", "identity", 97, 10),
        ("D", "two", "identity", 99, 12),
        ("S", "one", "pool", 2, 100000),
    ]:
        design.append(
            dict(
                run=run,
                dataset="D",
                workflow=w,
                step="joint",
                background=run,
                tool=w,
                setting=value,
                configuration=json.dumps({key: [w, value]}),
                role="stress" if run == "S" else "choice",
                reason="Predeclared test",
            )
        )
        if fail and run == "B":
            continue
        for i in range(6):
            counts.append(dict(run=run, sample=str(i), feature="X", count=n))
            counts.append(
                dict(run=run, sample=str(i), feature="rare", count=int(i == 0))
            )
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    tables.write_rows(
        src / "groups.tsv",
        [dict(dataset="D", sample=i, group="a" if i < 3 else "b") for i in range(6)],
    )


def test_nested_import_retains_stress_and_rare(tmp_path, monkeypatch):
    src = tmp_path / "inputs"
    fixture(src)
    dest = tmp_path / "out"
    monkeypatch.setattr(aldex, "runtime", lambda: "fixture")

    def fit(features, names, values, *args):
        return (
            [
                dict(
                    feature=f,
                    mean_log2_effect=1,
                    p_adj_bh=0.01 if f == "X" or max(values[0]) > 5 else 0.8,
                )
                for f in features
            ],
            None,
            None,
        )

    monkeypatch.setattr(aldex, "compare", fit)
    sensitivity.sensitivity(dest, src, case="b", control="a")
    assert (dest / "native_counts.tsv").read_bytes() == (
        src / "counts.tsv"
    ).read_bytes()
    assert {r["run"] for r in tables.rows(dest / "taxon_profiles.tsv")} == set("ABCD")
    assert {
        r["run"] for r in tables.rows(dest / "counts.tsv") if r["feature"] == "rare"
    } == set("ABCDS")
    shares = defaultdict(list)
    for r in tables.rows(dest / "workflow_shares.tsv"):
        if r["workflow"] == "All":
            shares[r["outcome"]].append(r)
    assert float(shares["counts"][0]["variance"]) == pytest.approx(16)
    assert float(shares["findings"][0]["share_pct"]) == pytest.approx(100)
    assert {
        r["feature"]
        for r in tables.rows(dest / "conclusions.tsv")
        if int(r["significant"]) == 4
    } == {"X"}
    assert reports.verify(dest)["verified"] > 0


def test_missing_main_result_withholds_split(tmp_path):
    fixture(tmp_path / "inputs", True)
    result = sensitivity.sensitivity(tmp_path / "out", tmp_path / "inputs")
    assert result["summary"]["failed"] == 1
    assert any("withheld" in s for s in result["summary"]["warnings"])
    assert not (tmp_path / "out/workflow_shares.tsv").exists()


def test_native_plan_checks_pair_geometry_without_running_tools(tmp_path, monkeypatch):
    src = tmp_path / "inputs"
    src.mkdir()
    for k in (1, 2):
        (src / f"S_R{k}.fastq").write_text(
            f"@r/{k}\n" + "ACGT" * 25 + "\n+\n" + "I" * 80 + "#" * 20 + "\n"
        )

    def forbid(*args):
        raise AssertionError("Planning must not run a tool")

    monkeypatch.setattr(workflows, "execute", forbid)
    for length, match in [(None, "amplicon-length"), (181, "overlap")]:
        with pytest.raises(ValueError, match=match):
            sensitivity.sensitivity(
                tmp_path / "bad",
                src,
                workflows=True,
                amplicon_length=length,
                plan_only=True,
            )
    with pytest.raises(ValueError, match="No subset"):
        sensitivity.sensitivity(
            tmp_path / "bad",
            src,
            workflows=True,
            amplicon_length=140,
            plan_only=True,
            max_pipelines=2,
        )
    dest = tmp_path / "plan"
    sensitivity.sensitivity(
        dest, src, workflows=True, amplicon_length=140, plan_only=True
    )
    levels = list(tables.rows(dest / "workflows.tsv"))
    assert all(r["source"] and r["reason"] for r in levels)
    assert {r["value"] for r in levels if r["setting"] == "truncation"} == {
        "80:80",
        "0:0",
    }
    assert [r["value"] for r in levels if r["setting"] == "minsize"] == ["8"]
    assert reports.verify(dest)["verified"] > 0
    (src / "workflows.tsv").write_text(
        "workflow\tsetting\tvalue\treason\tsource\ttier\nUNOISE\talpha\t3\tcheck\tstudy plan\tstress\n"
    )
    sensitivity.sensitivity(
        tmp_path / "alternative",
        src,
        workflows=True,
        amplicon_length=140,
        plan_only=True,
    )
    runs = list(tables.rows(tmp_path / "alternative/design.tsv"))
    assert len([r for r in runs if r["role"] == "stress"]) == 1
