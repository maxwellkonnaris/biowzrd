import json
from collections import defaultdict

import pytest

from biowzrd import aldex, pipelines, reports, sensitivity, tables, workflows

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


def fixture(src, fail=False, halves=False):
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
    if halves:
        for row in list(design):
            if row["role"] == "stress":
                continue
            for role in ("half1", "half2"):
                run = row["run"] + role
                design.append(dict(row, run=run, role=role))
                for c in list(counts):
                    if c["run"] == row["run"]:
                        counts.append(
                            dict(
                                c, run=run, count=(c["count"] + (role == "half1")) // 2
                            )
                        )
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    tables.write_rows(
        src / "groups.tsv",
        [dict(dataset="D", sample=i, group="a" if i < 3 else "b") for i in range(6)],
    )


@pytest.mark.parametrize("halves", [False, True])
def test_nested_import_retains_stress_and_rare(tmp_path, monkeypatch, halves):
    src = tmp_path / "inputs"
    fixture(src, halves=halves)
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
        r["run"]
        for r in tables.rows(dest / "counts.tsv")
        if r["feature"] == "rare" and "half" not in r["run"]
    } == set("ABCDS")
    if halves:
        effects = list(tables.rows(dest / "pipeline_effects.tsv", ["zero_group"]))
        assert {r["role"] for r in effects} == {"choice", "half1", "half2"}
        assert all(not r["zero_group"] for r in effects if r["role"] != "choice")
    shares = defaultdict(list)
    for r in tables.rows(dest / "workflow_shares.tsv"):
        if r["workflow"] == "All":
            shares[r["outcome"]].append(r)
    assert float(shares["counts"][0]["variance"]) == pytest.approx(16)
    assert float(shares["findings"][0]["share_pct"]) == pytest.approx(100)
    assert bool(shares["findings"][0]["split_variance"]) == halves
    assert {
        r["feature"]
        for r in tables.rows(dest / "conclusions.tsv")
        if int(r["significant"]) == 4
    } == {"X"}
    assert reports.verify(dest)["verified"] > 0


def test_missing_main_result_keeps_intact_workflows(tmp_path):
    fixture(tmp_path / "inputs", True)
    result = sensitivity.sensitivity(tmp_path / "out", tmp_path / "inputs")
    assert result["summary"]["failed"] == 1
    assert any("excluded" in s for s in result["summary"]["warnings"])
    shares = list(tables.rows(tmp_path / "out/workflow_shares.tsv"))
    assert {r["workflow"] for r in shares} == {"All", "two"}
    assert any(
        r["source"] == "identity" and float(r["mean_change"]) == pytest.approx(2)
        for r in shares
    )
    assert all(r["split_variance"] == "" for r in shares)
    assert {
        r["workflow"] for r in tables.rows(tmp_path / "out/workflow_omissions.tsv")
    } == {"two"}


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
        "90:90",
        "0:0",
    }
    assert [r["value"] for r in levels if r["setting"] == "minsize"] == ["8", "4"]
    assert next(r for r in levels if r["value"] == "0:0")["tier"] == "stress"
    assert {
        r["setting"]: r["value"]
        for r in levels
        if r["setting"].startswith("assignment")
    } == {"assignment_identity": "0.97", "assignment_search": "best"}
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
    assert len([r for r in runs if r["role"] == "stress"]) == 2


def test_typical_quality_and_stress_only(tmp_path):
    src = tmp_path / "study"
    src.mkdir()
    for i, n in enumerate((60, 100, 100)):
        (src / f"x{i}.fq").write_text(
            "@read\n" + "A" * 130 + "\n+\n" + "I" * n + "#" * (130 - n) + "\n"
        )
    inventory = []
    _, runs, levels, _ = workflows.plan(
        src,
        dict(dada2=True, vsearch=False, amplicon_length=None, seed=3, max_pipelines=36),
        inventory,
    )
    assert [r["early_decline"] for r in inventory] == [True, False, False]
    assert [
        r["value"]
        for r in levels
        if r["setting"] == "truncation" and r["tier"] == "main"
    ] == ["100", "90", "110"]
    assert all(
        json.loads(r["configuration"])["truncation"][1] != "0"
        for r in runs
        if r["role"] != "stress"
    )
    assert len([r for r in runs if r["role"] == "half1"]) == 18


def test_genus_collapses_different_labels_and_preserves_half_checks(tmp_path):
    src = tmp_path / "import"
    src.mkdir()
    design = []
    counts = []
    for tool in ("A", "B"):
        for value in (1, 2):
            for role in ("choice", "half1", "half2"):
                run = f"{tool}{value}{role}"
                design.append(
                    dict(
                        dataset="D",
                        workflow=tool,
                        configuration=json.dumps({"cut": [tool, value]}),
                        run=run,
                        role=role,
                        reason="test",
                    )
                )
                n = (
                    10 * value
                    if role == "choice"
                    else 5 * value + (1 if role == "half1" else -1)
                )
                counts.append(dict(run=run, sample="S", feature=tool, count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    (src / "genus.tsv").write_text("feature\tgenus\nA\tgen\nB\tgen\n")
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, src)
    shares = list(tables.rows(dest / "workflow_shares.tsv"))
    between = {
        r["dataset"]: float(r["variance"])
        for r in shares
        if r["outcome"] == "counts" and r["source"] == "Between workflows"
    }
    assert between["D"] > 0 and between["D · genus"] == pytest.approx(0)
    assert all(r["split_variance"] != "" for r in shares)
    assert {r["feature"] for r in tables.rows(dest / "genus_counts.tsv")} == {"gen"}
    tables.write_rows(
        src / "run_status.tsv",
        [dict(run="A1half1", status="failed", reason="control lost")],
    )
    partial = tmp_path / "partial"
    sensitivity.sensitivity(partial, src)
    recheck = list(tables.rows(partial / "workflow_shares.tsv"))
    assert all((r["split_variance"] != "") == (r["workflow"] == "B") for r in recheck)
    assert {r["workflow"] for r in recheck} == {"A", "B", "All"}
    assert {r["feature"] for r in tables.rows(dest / "native_counts.tsv")} == {"A", "B"}
    assert reports.verify(dest)["verified"] > 0


def test_fragment_accounting_uses_real_ids():
    out = defaultdict(list)
    configs = [{"x": ("w", "a")}, {"x": ("w", "b")}]
    traces = {
        "a": (["Lost", "f", "g"], {"s": [1, 1, 2]}),
        "b": (["Lost", "g"], {"s": [0, 1, 1]}),
    }
    workflows.matched_changes(
        "D",
        ["a", "b"],
        configs,
        {"w": [0, 1]},
        [{"s": {"f": 2, "g": 1}}, {"s": {"g": 2}}],
        ["s"],
        [1],
        traces,
        out,
    )
    assert {(r["fate"], r["destination"], r["reads"]) for r in out["read_fates"]} == {
        ("removed", "Lost", 1),
        ("reassigned", "g", 1),
    }


def test_replay_freezes_verified_genus_assignments(tmp_path, monkeypatch):
    src = tmp_path / "study"
    fixture(src)
    (src / "genus.fa").write_text(">example\nACGT\n")
    monkeypatch.setattr(sensitivity, "runtime", lambda options: {})
    fixed = tmp_path / "map.tsv"
    fixed.write_text("feature\tgenus\nX\tAlpha\nrare\tBeta\n")
    original = workflows.genus_tables
    calls = []

    def classify(folder, native, opts, verified_genus=None):
        calls.append(verified_genus)
        return original(folder, native, opts, verified_genus or fixed)

    monkeypatch.setattr(workflows, "genus_tables", classify)
    first, second = tmp_path / "first", tmp_path / "second"
    sensitivity.sensitivity(first, src)
    pipelines.replay(first, second, inputs=src)
    assert calls == [None, first / "genus_map.tsv"]
    assert (first / "genus_counts.tsv").read_bytes() == (
        second / "genus_counts.tsv"
    ).read_bytes()
