import json
from collections import Counter

import pytest

from biowzrd import (
    amplicons,
    cli,
    design,
    pipelines,
    reports,
    sensitivity,
    spread,
    tables,
    workbench,
)


def put(p, text):
    p.write_text(text, encoding="utf8")
    return p


def read(p):
    return list(tables.rows(p))


def test_components_equal_tool_weights():
    a, w, tools = spread.components([[{"x": 0}, {"x": 2}], [{"x": 5}]])
    assert (a["x"], w["x"], tools) == (4, 0.5, [1, 0])
    assert a["x"] + w["x"] == pytest.approx((9 + 1) / 4 + 4 / 2)
    a, w, _ = spread.components([[{"x": 10**12 + 1}, {"x": 10**12 - 1}]])
    assert a["x"] == 0 and w["x"] == 1


def test_sparse_and_subset(tmp_path):
    inp = tmp_path / "in"
    inp.mkdir()
    put(
        inp / "design.tsv",
        "run,dataset,background,step,tool,setting\na,D,one,align,A,1\nb,D,one,align,A,2\nc,D,one,align,B,1\n",
    )
    put(
        inp / "counts.tsv",
        "run,sample,feature,count\na,S,L,0\nb,S,M,1\nb,S,N,1\nc,S,K,5\nc,S,Q,2\nc,S,Lost,1\n",
    )
    put(inp / "feature_map.tsv", "run,feature,shared\na,L,X\nb,M,X\nb,N,X\nc,K,Y\n")
    out = tmp_path / "out"
    summary = sensitivity.sensitivity(out, inp, assay="bulk")["summary"]
    assert summary["empty"] == 1
    d = {r["measure"]: r for r in read(out / "step_impact.tsv")}
    assert float(d["depth"]["total"]) == 4.5 and d["depth"]["low95"] == ""
    assert "composition" not in d
    assert d["counts"]["noise_floor"] == ""
    assert float(d["counts"]["total"]) == 7
    assert float(read(out / "sample_metrics.tsv")[-1]["unassigned"]) == 2
    assert read(out / "run_status.tsv")[0]["status"] == "empty"
    pipelines.replay(out, tmp_path / "rerun", inp)
    put(inp / "blocks.tsv", "dataset,sample,block\nD,S,P")
    with pytest.raises(ValueError, match="changed"):
        pipelines.replay(out, tmp_path / "replay", inp)


def test_failure_retained(tmp_path):
    d = tmp_path / "in"
    d.mkdir()
    put(
        d / "design.tsv",
        "run,dataset,background,step,tool,setting\nx,d,1,A,Q,1\ny,d,1,A,Q,2\n",
    )
    put(d / "counts.tsv", "run,sample,feature,count\nx,S,A,6\n")
    put(d / "run_status.tsv", "run,status,reason\ny,failed,Missing result\n")
    out = tmp_path / "out"
    r = sensitivity.sensitivity(out, d)
    assert r["summary"]["failed"] == 1 and r["summary"]["omitted"] == 1
    assert read(out / "run_status.tsv")[1]["reason"] == "Missing result"
    assert not (out / "step_impact.tsv").exists()


def test_noise_and_blocks():
    design = []
    matrices = {}
    for role, tool, counts in [
        ("choice", "A", [1, 1, 1]),
        ("choice", "B", [3, 3, 7]),
        ("repeat1", "A", [1, 1, 1]),
        ("repeat2", "A", [3, 3, 3]),
        ("half1", "A", [1, 1, 1]),
        ("half2", "A", [3, 3, 3]),
    ]:
        run = str(len(design))
        design.append(
            dict(run=run, dataset="d", step="x", background="1", role=role, tool=tool)
        )
        matrices[run] = {"final": {str(i): Counter(x=n) for i, n in enumerate(counts)}}
    blocks = {("d", str(i)): str(i // 2) for i in range(3)}
    r = spread.summarize(design, matrices, blocks, 4, 200)
    x = r["step_impact"][0]
    assert x["total"] == 5 and x["units"] == 2
    assert x["repeat_floor"] == 2 and x["half_floor"] == 4
    assert x["low95"] == x["high95"] == ""


def test_controls_do_not_inflate_tool_count(tmp_path):
    d = tmp_path / "demo"
    args = workbench.prepare(
        tmp_path,
        dict(
            command="sensitivity",
            arguments=dict(demo=True, backgrounds=2, output="demo"),
        ),
    )
    code, data = cli.run_one(args)
    assert code == 0 and data["summary"]["datasets"] == 2
    assert len(read(d / "design.tsv")) == 128
    assert json.loads((d / "run.lock.json").read_text())["options"]["gamma"] == 0.5
    assert any(r["measure"] == "composition" and r["assessment"] in {"Above reference", "Within reference"} for r in read(d / "decisions.tsv"))
    assert len(read(d / "step_reads.tsv")) > 1000
    assert {r["stage"] for r in read(d / "step_impact.tsv")} == {"immediate", "final"}
    assert all(
        float(r["total"]) == pytest.approx(float(r["within"]) + float(r["across"]))
        for r in read(d / "step_impact.tsv")
    )
    assert all(
        float(r["across"]) == 0
        for r in read(d / "step_impact.tsv")
        if r["step"] == "minimum_count"
    )
    assert "/*REPORT*/null" not in (d / "report.html").read_text(encoding="utf8")
    assert json.loads((d / "run.lock.json").read_text())["options"]["seed"] == 42
    assert reports.verify(d)["verified"] > 10
    pipelines.replay(d, tmp_path / "repeat")
    assert (tmp_path / "repeat/step_impact.tsv").read_bytes() == (
        d / "step_impact.tsv"
    ).read_bytes()
    put(d / "counts.tsv", "damaged")
    with pytest.raises(ValueError, match="changed"):
        reports.verify(d)


def test_design_compatibility_and_registry(tmp_path):
    assert [len(sensitivity.catalog(k)) for k in sensitivity.ASSAYS] == [
        10,
        10,
        8,
        9,
        6,
    ]
    options = put(
        tmp_path / "levels.csv",
        "id,step,tool,setting,reason,excludes\nA,alignment,A,1,test,C\nB,alignment,B,2,test,\nC,assignment,C,1,test,\nD,assignment,D,2,test,\n",
    )
    out = tmp_path / "out"
    design.plan(out, "bulk", options)
    assert all(
        not {"A", "C"} <= set(json.loads(r["configuration"]).values())
        for r in read(out / "design.tsv")
    )
    assert read(out / "skipped.tsv")


def test_join_and_projection():
    pair = ((b"ACGT", b"IIII"), (b"ACGT", b"IIII"))
    assert amplicons.process(pair, "read_use", "exact overlap", 3) == pair[:1]
    assert not amplicons.process(pair, "read_use", "exact overlap", 5)
    rows, _ = amplicons.project(
        {"S": {"AC": 1, "GG": 3}}, {"ACCG": "a", "ACCA": "b", "GGG": "c"}
    )
    assert rows["S"] == {"Unassigned": 1, "c": 3}


def test_input_rejections(tmp_path):
    d = tmp_path / "in"
    d.mkdir()
    put(
        d / "design.tsv",
        "run,dataset,background,step,tool,setting\nx,d,1,A,Q,1\ny,d,1,A,Q,2\n",
    )
    put(d / "counts.tsv", "run,sample,feature,count\nx,S,A,6\nx,S,A,5\n")
    with pytest.raises(ValueError, match="duplicate sparse"):
        sensitivity.imported(d)
    with pytest.raises(ValueError, match="outside"):
        sensitivity.sensitivity(d / "output", d)


def test_reporting_does_not_mutate_cached_counts(tmp_path):
    d = tmp_path / "reads"
    d.mkdir()
    put(
        d / "S.fastq",
        "@a\nACGTACGTACGT\n+\nIIIIIIIIIIII\n@b\nACGTACGTACGT\n+\nIIIIIIIIIIII\n@c\nGGGGGGGGGGGG\n+\n!!!!!!!!!!!!\n",
    )
    out = tmp_path / "result"
    sensitivity.sensitivity(out, d, backgrounds=2, draws=20)
    start = {
        r["run"]: int(r["reads_in"])
        for r in read(out / "step_reads.tsv")
        if r["step"] == "trimming"
    }
    for r in read(out / "sample_metrics.tsv"):
        assert (
            sum(int(r[k]) for k in ("depth", "lost", "unassigned")) == start[r["run"]]
        )
    assert not any(
        r["feature"] in {"Lost", "Unassigned"} for r in read(out / "feature_map.tsv")
    )


def test_identical_fraction_and_confounded_import(tmp_path):
    a, w, _ = spread.components([[{"x": 0.1}] * 3, [{"x": 0.1}]])
    assert a["x"] == w["x"] == 0
    put(
        tmp_path / "design.tsv",
        "run\tdataset\tbackground\tstep\ttool\tsetting\tconfiguration\n"
        'a\tD\t1\ttrim\tA\t1\t{"trim":"x","filter":"on"}\n'
        'b\tD\t1\ttrim\tB\t2\t{"trim":"y","filter":"off"}\n',
    )
    with pytest.raises(ValueError, match="Only the selected step"):
        sensitivity.imported(tmp_path)


def test_method_report_matches_samples_settings_and_blocks(tmp_path):
    d = tmp_path / "tables"
    d.mkdir()
    put(
        d / "design.tsv",
        "run,dataset,background,step,tool,setting,role\n"
        "a,D,1,filter,quality,20,choice\nb,D,1,filter,quality,25,choice\n"
        "c,D,1,filter,errors,1,choice\nd,D,1,filter,errors,1,repeat1\n",
    )
    put(d / "blocks.tsv", "dataset,sample,block\nD,S1,one\nD,S2,one\nD,S3,two\n")
    put(
        d / "counts.tsv",
        "run,sample,feature,count\n"
        + "".join(
            f"{run},S{i},x,{value}\n"
            for run, counts in {
                "a": [235, 239, 243],
                "b": [199, 217, 222],
                "c": [8, 14, 0],
                "d": [90, 90, 90],
            }.items()
            for i, value in enumerate(counts, 1)
        ),
    )
    out = tmp_path / "out"
    sensitivity.sensitivity(out, d)
    methods = read(out / "method_results.tsv")
    assert len(methods) == 5 and not any(r["run"] == "d" for r in methods)
    means = {r["tool"]: r for r in methods if r["level"] == "method"}
    assert float(means["quality"]["assigned"]) == (717 + 638) / 2
    assert float(means["errors"]["empty_samples"]) == 1
    assert means["quality"]["lost"] == means["quality"]["unassigned"] == ""
    per_sample = read(out / "sample_sensitivity.tsv")
    assert len([r for r in per_sample if r["measure"] == "composition"]) == 2
    for row in read(out / "step_impact.tsv"):
        rows = [s for s in per_sample if s["measure"] == row["measure"]]
        for key in ("within", "across", "total"):
            assert sum(
                float(s["weight"]) * float(s[key]) for s in rows
            ) == pytest.approx(float(row[key]))
    report = json.loads((out / "report.json").read_text())
    assert {"method_results", "sample_sensitivity"} <= {
        s["name"] for s in report["sections"]
    }
    html = (out / "report.html").read_text(encoding="utf8")
    plot = json.JSONDecoder().raw_decode(html.split("const report=", 1)[1])[0]["plot"]
    assert len(plot["observations"]) == 9
    assert {s[0]: s[4] for s in plot["observations"] if s[2] == "S1"} == {
        "a": 235,
        "b": 199,
        "c": 8,
    }
    assert 'id="pairPlot"' in html and 'id="matrix"' in html


def test_missing_panels_do_not_suggest_method_effects(tmp_path):
    d = tmp_path / "inputs"
    d.mkdir()
    put(
        d / "design.tsv",
        "run,dataset,background,step,tool,setting\na,D,1,x,A,1\nb,D,1,x,B,2\n",
    )
    put(d / "counts.tsv", "run,sample,feature,count\na,s1,x,3\nb,s2,x,5\n")
    out = tmp_path / "result"
    sensitivity.sensitivity(out, d)
    assert not (out / "method_results.tsv").exists()
    assert not (out / "sample_sensitivity.tsv").exists()
    assert "Sample IDs differ" in (out / "omitted.tsv").read_text()
