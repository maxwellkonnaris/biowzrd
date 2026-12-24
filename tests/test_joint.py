import json
from collections import Counter, defaultdict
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
    assert {r["change"] for r in rows(dest, "finding_changes")} == {
        "reverses",
        "lost detection",
    }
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
        assert all(
            r["sensitivity_low"] and float(r["split_variance"]) == 0 for r in data
        )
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


def test_balanced_matched_grid():
    options = {
        k: [("level", str(i)) for i in range(n)]
        for k, n in zip("abcde", [5, 4, 4, 3, 2])
    }
    grid = design.configurations(options, lambda c: True, 42, 60)
    for step in options:
        hist = Counter(c[step] for c in grid)
        assert (
            len(hist) == len(options[step])
            and max(hist.values()) - min(hist.values()) <= 1
        )
    jobs = list(design.joint_runs(options, lambda c: True, 42, 60, 20))
    assert [c for _, c, r in jobs if r == "choice"] == grid
    extras = [c for _, c, r in jobs if r == "matched"]
    assert len(extras) == 20
    assert len(jobs) == 60 * 3 + 20
    assert all(
        any(sum(g[k] != x[k] for k in options) == 1 for g in grid) for x in extras
    )
    assert len(set(tuple(x.items()) for x in grid + extras)) == 80
    assert list(design.joint_runs(options, lambda c: True, 42, 60, 0)) == jobs[:180]
    assert spread.joint_basis(grid) is not None


def test_interaction_and_chance_adjustment():
    grid = [
        {"a": ("m", a), "b": ("m", b), "c": ("m", c)}
        for a, b, c in product((-1, 1), repeat=3)
    ]
    y = np.array([r["a"][1] * r["b"][1] for r in grid])
    ranked = sorted(spread.rectangles(grid, np.outer(y, y)), key=lambda x: -x[-1])
    assert ranked[0] == ("a", "b", 2, 4.0)
    assert ranked[1][-1] == ranked[2][-1] == 0
    energy = np.array([1.0, 3.0, 5.0, 6.0])
    assert np.array_equal(
        spread.chance_adjusted(grid, spread.joint_basis(grid), energy), energy
    )
    small = grid[:-1]
    adjusted = spread.chance_adjusted(small, spread.joint_basis(small), energy)
    assert adjusted == pytest.approx([0, 1, 3, 11])
    assert sum(adjusted) == sum(energy)
    g = np.outer(y[:-1], y[:-1])
    out = defaultdict(list)
    joint.partition(
        "D",
        "counts",
        small,
        spread.joint_basis(small),
        [],
        [(i, g, g, 1 / 6) for i in range(6)],
        42,
        40,
        out,
        [],
    )
    assert any(
        r["sensitivity_low"] != r["sensitivity_high"] for r in out["shares_counts"]
    )
    assert all(r["low95"] == r["high95"] == "" for r in out["shares_counts"])
    assert all("pipeline" in r["interval_scope"] for r in out["shares_counts"])


def test_fates_require_fragment_evidence():
    traces = {
        "A": (["Lost", "Unassigned", "f"], {"s": [2] * 5}),
        "B": (["Lost", "Unassigned", "g"], {"s": [-2, -2, 0, 1, 2]}),
    }

    def classify(data):
        return joint.trace_zero(data, "A", "B", "s", {"f": 5}, "denoising")["f"]

    assert classify(traces) == {
        ("merged", "g"): 2,
        ("removed", "Lost"): 1,
        ("unassigned", "Unassigned"): 1,
        ("reassigned", "g"): 1,
    }
    assert classify({}) == {("unknown", ""): 5}


def test_union_includes_dropped_taxa_and_group_zeros(tmp_path, monkeypatch):
    src = tmp_path / "source"
    src.mkdir()
    (src / "design.tsv").write_text(
        "run\tdataset\tbackground\tstep\ttool\tsetting\tconfiguration\n"
        + "".join(f'{k}\tD\t1\tjoint\tp\t{k}\t{{"filter":["m","{k}"]}}\n' for k in "AB")
    )
    (src / "groups.tsv").write_text(
        "dataset\tsample\tgroup\n" + "".join(f"D\ts{i}\t{i // 3}\n" for i in range(6))
    )
    lines = ["run\tsample\tfeature\tcount"]
    for k in "AB":
        for i in range(6):
            for f in ("left", "right", "stable"):
                n = (
                    20
                    if f == "stable"
                    or (f == "left" and k == "A")
                    or (f == "right" and k == "B")
                    else 0
                )
                if k == "A" and i < 3 and f == "stable":
                    n = 0
                lines.append(f"{k}\ts{i}\t{f}\t{n}")
    (src / "counts.tsv").write_text("\n".join(lines) + "\n")
    monkeypatch.setattr(aldex, "runtime", lambda: "fixture")

    def fit(features, *args):
        return (
            [
                dict(
                    feature=f,
                    mean_log2_effect=4,
                    p_adj_bh=0.6 if f == "right" else 0.01,
                )
                for f in features
            ],
            None,
            None,
        )

    monkeypatch.setattr(aldex, "compare", fit)
    dest = tmp_path / "result"
    sensitivity.sensitivity(dest, src, case="1", control="0")
    states = {(r["run"], r["feature"]): r for r in rows(dest, "taxon_profiles")}
    assert states["A", "left"]["state"] == "significant"
    assert states["B", "left"]["state"] == "not detected"
    assert states["B", "right"]["state"] == "not significant"
    assert states["A", "stable"]["zero_group"] == "0"
    assert rows(dest, "finding_coverage")[0]["share_features"] == "2"
    assert rows(dest, "finding_coverage")[0]["detection_features"] == "3"
    assert rows(dest, "finding_coverage")[0]["common_features"] == "1"
    assert float(rows(dest, "shares_findings")[0]["share_pct"]) == pytest.approx(100)
    assert {r["reason"] for r in rows(dest, "processing_zeros")} == {"unknown"}
    assert all(r["split_variance"] == "" for r in rows(dest, "shares_findings"))


def test_clustering_reassigns_reads_without_changing_depth(tmp_path):
    import random
    import shutil

    if not shutil.which("vsearch"):
        pytest.skip("VSEARCH required to check centroid assignments")
    src = tmp_path / "input"
    src.mkdir()
    parent = "".join(random.Random(55).choices("ACGT", k=120))
    child = parent[:60] + ("A" if parent[60] != "A" else "C") + parent[61:]
    (src / "s.fastq").write_text(
        "".join(
            f"@r{i}\n{parent if i < 80 else child}\n+\n{'I' * 120}\n"
            for i in range(100)
        )
    )
    (src / "choices.tsv").write_text(
        "id\tstep\ttool\tsetting\treason\n"
        "first\tdenoising\tVSEARCH OTU\t0.97\tcoarse\n"
        "last\tdenoising\tVSEARCH OTU\t1\tfine\n"
        "fixed\ttrimming\tnone\t0\tfixed\n"
        "filter\tfiltering\tmean quality\t20\tfixed\n"
    )
    d = tmp_path / "report"
    sensitivity.sensitivity(d, src, joint=True, vsearch=True)
    assert {r["reason"] for r in rows(d, "processing_zeros")} == {"merged"}
    assert {int(r["assigned"]) for r in rows(d, "pipeline_detection")} == {100}
    assert sum(int(r["reads"]) for r in rows(d, "read_fates")) == 20
    assert float(rows(d, "shares_counts")[0]["reads_moved_pct"]) == pytest.approx(20)


def test_comparison_runs_cannot_change_shares_or_feature_universe(tmp_path):
    core = tmp_path / "core"
    augmented = tmp_path / "extra"
    for dest, budget in [(core, 0), (augmented, 5)]:
        sensitivity.sensitivity(
            dest,
            demo=True,
            joint=True,
            steps=["trimming", "filtering", "database"],
            draws=20,
            max_pipelines=18,
            matched_runs=budget,
        )
    assert {r["matched_runs"] for r in rows(augmented, "grid")} == {"5"}
    assert any(r["extra"] == "True" for r in rows(augmented, "matched_pairs"))
    for name in (
        "option_metrics",
        "joint_summary",
        "option_influence",
        "interactions",
        "leave_one_out_shares",
    ):
        assert rows(core, name) == rows(augmented, name)
    for path in core.glob("shares_*.tsv"):

        def estimates(dest):
            return [
                list(r.items())[: list(r).index("mean_reads_kept")]
                for r in rows(dest, path.stem)
            ]

        assert estimates(core) == estimates(augmented)
    assert "Sensitivity to these pipelines" in (augmented / "report.html").read_text()
    assert "95% interval" not in (augmented / "report.html").read_text()


def test_extra_fragments_do_not_shorten_the_shared_region():
    design = [dict(run="x", role="choice"), dict(run="y", role="matched")]
    matrices = {
        k: {"final": {"s": Counter({"A" * n: 10})}} for k, n in (("x", 130), ("y", 60))
    }
    region = amplicons.align_features(design, matrices, {})
    assert region["end"] == 130
    assert matrices["y"]["final"]["s"]["Unassigned"] == 10


def test_group_zero_requires_ten_reads_in_the_same_group_and_run():
    groups = {("D", s): g for s, g in zip("abc", "112")}
    samples = [
        {"a": {}, "b": {}, "c": {"f": 20}},
        {"a": {"f": 5}, "b": {"f": 4}, "c": {"f": 20}},
        {"a": {"f": 4}, "b": {"f": 5}, "c": {"f": 20}},
    ]

    def flags():
        out = defaultdict(list)
        joint.profiles("D", list("ABC"), samples, ["f"], groups, {}, out, None)
        return out["group_zeros"]

    assert flags() == []
    samples[2]["b"]["f"] = 6
    assert [
        (r["run"], r["zero_group"], r["present_elsewhere"], r["supporting_reads"])
        for r in flags()
    ] == [("A", "1", "C", "10")]


def test_finding_panel_ignores_matched_and_split_discoveries():
    design = []
    matrices = {}
    effects = []
    for run, role, a, b in [
        ("A", "choice", 0, 0),
        ("B", "choice", 0, 1),
        ("C", "choice", 1, 0),
        ("E", "matched", 1, 1),
        ("H", "half1", 0, 0),
    ]:
        config = {"a": ["m", a], "b": ["m", b]}
        design.append(
            dict(dataset="D", run=run, role=role, configuration=json.dumps(config))
        )
        matrices[run] = {"final": {"s": {"f": 10, "stable": 5}}}
        for feature in ("f", "stable"):
            effects.append(
                dict(
                    dataset="D",
                    run=run,
                    role=role,
                    feature=feature,
                    mean_log2_effect=1,
                    p_adj_bh=0.01 if role != "choice" else 0.6,
                )
            )
    opts = dict(draws=20, seed=42, case="case", finding_draws=None)
    sections = dict(pipeline_effects=effects, step_reads=[], truth_comparison=[])
    out, warnings = joint.analyze(None, design, matrices, {}, opts, sections, set())
    assert "shares_findings" not in out
    assert any("No feature reached" in w for w in warnings)
    assert out["finding_coverage"][0]["share_features"] == 0
    assert "shares_detection" in out
    assert all(r["run"] != "E" for r in out["taxon_profiles"])
    assert any(r["run_b"] == "E" for r in out["finding_changes"])
    effects[0]["p_adj_bh"] = 0.049
    out, _ = joint.analyze(None, design, matrices, {}, opts, sections, set())
    assert out["finding_coverage"][0]["share_features"] == 1
    assert {
        r["feature"] for r in out["feature_findings"] if r["outcome"] == "findings"
    } == {"f"}
    assert sum(r["share_pct"] for r in out["shares_findings"]) == pytest.approx(100)


def test_report_bounds_profiles_and_preserves_all_flags():
    profiles = [
        dict(
            dataset="D",
            feature=str(i),
            run=str(j),
            reads=i if j else 0,
            state="significant" if i == 1 and not j else "detected",
            zero_group="A" if 2 <= i <= 80 and j else "",
            log2_effect="",
            q="",
        )
        for i in range(150)
        for j in range(360)
    ]
    runs = [
        dict(dataset="D", run=str(j), role=role, status=status)
        for j, (role, status) in enumerate(
            [
                ("choice", "tested"),
                ("choice", "tested"),
                ("choice", "skipped"),
                ("matched", "tested"),
            ]
        )
    ]
    route = dict(
        dataset="D",
        feature="1",
        step="filter",
        option_a="A",
        option_b="B",
        sample="s",
        fate="removed",
        destination="Lost",
        reads=2,
    )
    taxa, counts = joint.report_profiles(
        dict(taxon_profiles=profiles, conclusion_runs=runs, read_fates=[route] * 400)
    )
    index = dict(taxa["D"])
    assert set(index) == {str(i) for i in [*range(1, 81), *range(100, 150)]}
    assert sum(len(v[0] or []) for v in index.values()) <= 24000
    assert len(index["1"][0]) == 360
    assert index["1"][3]["removed"] == 800 and index["1"][4]
    assert len(index["1"][1]) <= 300
    assert index["100"][0] is None and index["100"][2][:3] == [0, 100, 359]
    assert [r["hits"] for r in counts] == [1, 0]
    assert len(profiles) == 54000


def test_joint_summary_in_chrome(tmp_path):
    import shutil
    import subprocess

    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome:
        pytest.skip("Chrome or Chromium required for browser regression")
    base = dict(
        dataset="D",
        step="filtering",
        component="method",
        variance=3,
        share_pct=75,
        sensitivity_low="",
        raw_share_pct=75,
        composition_moved_pct=23,
        bootstrap_valid=0,
        bootstrap_attempted=0,
    )
    options = [
        dict(
            dataset="D",
            step="filtering",
            method=k,
            setting="1",
            run=k,
            kept_pct=v,
            pipelines=1,
        )
        for k, v in [("A", 85), ("B", 51)]
    ]
    plot = dict(
        datasets=["D"],
        grid=[dict(dataset="D", pipelines=2, samples=6)],
        option_metrics=options,
        pipeline_options=options,
        finding_counts=[
            dict(dataset="D", run=k, hits=n) for k, n in [("A", 4), ("B", 0)]
        ],
        joint_summary=[],
    )
    for m in ["counts", "composition", "findings"]:
        plot["joint_summary"].append(
            dict(dataset="D", outcome=m, top_step="filtering", total=4, noise=0)
        )
        plot["shares_" + m] = [
            dict(
                base, step="combined", component="combination", share_pct=25, variance=1
            ),
            base,
        ]
    html = tmp_path / "report.html"
    reports.studio(
        html,
        dict(kind="joint", summary=dict(failed=0, warnings=[]), notes=[], settings={}),
        plot,
    )
    probe = tmp_path / "check.html"
    probe.write_text(
        html.read_text().replace(
            "</script>",
            """
    const check=[];
    for(const m of ["counts","composition","findings"]){
      $("metric").value=m;render(false);
      check.push($("evidence").textContent)
    }
    check.push($("overview").querySelectorAll("th").length,$("overview").querySelector("td").textContent,$("details").open);
    document.body.textContent=JSON.stringify(check);
    </script>""",
        )
    )
    dom = subprocess.run(
        [
            chrome,
            "--headless",
            "--disable-gpu",
            "--disable-background-networking",
            f"--user-data-dir={tmp_path / 'profile'}",
            "--dump-dom",
            probe.as_uri(),
        ],
        capture_output=True,
        check=True,
        timeout=45,
    ).stdout.decode()
    counts, composition, findings, columns, first, opened = json.loads(
        dom.split("<body>")[1].split("</body>")[0]
    )
    assert "85.0%" in counts and "51.0%" in counts
    assert "23.0% of relative abundance" in composition and "kept" not in composition
    assert "significant taxa" in findings and "(4)" in findings and "(0)" in findings
    assert (columns, first, opened) == (4, "Filtering", False)
