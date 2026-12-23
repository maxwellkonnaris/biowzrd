from math import comb

import pytest

from biowzrd import cli, reports, tables, workbench

np = pytest.importorskip("numpy")
from biowzrd.benchmark import benchmark, sign_test


def put(path, text):
    path.write_text(text, encoding="utf8")
    return path


def rows(out, name):
    return list(tables.rows(out / (name + ".tsv")))


def test_matched_order_and_scale(tmp_path):
    a = put(tmp_path / "a.tsv", "id\tX\tY\nf\t5\t0\ng\t5\t10\n")
    b = put(tmp_path / "b.csv", "id,Y,X\ng,20,10\nf,0,10\n")
    out = tmp_path / "result"
    benchmark(out, [a, b])
    assert [r["sample"] for r in rows(out, "samples")] == ["X", "Y"]
    assert all(
        float(r["profile_distance"]) == 0 and float(r["delta"]) == 10
        for r in rows(out, "samples")
    )
    assert rows(out, "tests")[0]["p"] and rows(out, "tests")[1]["p"] == ""
    assert float(rows(out, "variability")[0]["mean_method_sd_cpm"]) == 0
    assert float(rows(out, "variability")[0]["mean_method_sd"]) > 0
    assert reports.verify(out)["verified"] >= 9
    with pytest.raises(FileExistsError):
        benchmark(out, [a, b])


def test_flips_zero_depth_and_contributions(tmp_path):
    a = put(tmp_path / "a.csv", "id,X,Y,Z\nf,1,0,0\ng,0,2,0\n")
    b = put(tmp_path / "b.csv", "id,X,Y,Z\nf,0,1,1\ng,1,1,1\n")
    out = tmp_path / "out"
    summary = benchmark(out, [a, b])["summary"]
    assert summary["complete_profiles"] == 2 and summary["zero_libraries"] == 1
    paired = rows(out, "samples")
    assert [r["profile_distance"] for r in paired] == ["1.0", "0.5", ""]
    assert paired[0]["gained"] == paired[0]["lost"] == "1"
    assert sum(
        float(r["mean_distance_contribution"]) for r in rows(out, "contrasts")
    ) == pytest.approx(0.75)
    assert float(rows(out, "pairs")[0]["median_distance"]) == 0.75


def test_nonshared_ids_are_not_zero(tmp_path):
    a = put(tmp_path / "a.csv", "id,X,Y\nf,4,2\ng,6,3\n")
    b = put(tmp_path / "b.csv", "id,X,Z\nf,2,8\nh,10,9\n")
    with pytest.raises(ValueError, match="Different feature"):
        benchmark(tmp_path / "fail", [a, b])
    out = tmp_path / "shared"
    benchmark(out, [a, b], shared=True)
    assert {r["id"] for r in rows(out, "excluded")} == {"Y", "Z", "g", "h"}
    assert float(rows(out, "retention")[0]["retained_fraction"]) == 0.4
    assert float(rows(out, "samples")[0]["profile_distance"]) == 0


@pytest.mark.parametrize(
    "content",
    [
        "id,s\nf,-1",
        "id,s\nx,nan",
        "id,s\ny,inf",
        "id,s\nx,",
        "id,s\nx,1\nx,1",
        "id,s,s\nx,1,1",
        "id,s\nx,1e25",
        "id,s\nx,1.2.3",
    ],
)
def test_malformed(tmp_path, content):
    with pytest.raises(ValueError):
        benchmark(
            tmp_path / "failed",
            [put(tmp_path / "a", content), put(tmp_path / "b", "id,s\nx,1")],
        )
    assert not (tmp_path / "failed/COMPLETE").exists()


def test_tests_against_enumeration():
    for n in range(1, 30):
        for k in range(n // 2 + 1):
            p = sign_test(np.array([-1] * k + [1] * (n - k) + [0] * 3))
            assert p["p"] == pytest.approx(
                min(1, sum(comb(n, i) for i in range(k + 1)) * 2 / 2**n)
            )
            assert p["tied"] == 3
    assert sign_test(np.zeros(50))["p"] == ""
    assert sign_test(np.arange(5))["low95"] == ""
    assert sign_test(np.arange(6))["high95"] == 5
    assert sign_test(np.arange(6))["low95"] == 0
    assert sign_test(np.ones(2000))["p"] == 0


def test_fractional_and_unavailable(tmp_path):
    a = put(tmp_path / "a.csv", "id,S\nf,0.1\ng,0.2")
    b = put(tmp_path / "b.csv", "id,S\nf,0.3\ng,0")
    c = put(tmp_path / "c.csv", "id,S\nf,0\ng,0")
    out = tmp_path / "out"
    benchmark(out, [a, b, c])
    assert rows(out, "tests")[0]["tied"] == "1"
    assert rows(out, "pairs")[1]["median_distance"] == ""
    assert rows(out, "variability")[0]["mean_cpm_range"] == ""
    assert float(rows(out, "contrasts")[0]["mean_delta"]) == pytest.approx(0.2)


def test_design_and_names(tmp_path):
    paths = [
        put(tmp_path / f"{k}.csv", f"id,S\nf,{v}\ng,1")
        for k, v in enumerate([1, 2, 5, 8])
    ]
    spec = put(
        tmp_path / "design.csv", "method,trim,aligner\nA,0,a\nD,1,b\nB,1,a\nC,0,b"
    )
    out = tmp_path / "out"
    benchmark(out, paths, list("ABCD"), spec)
    assert len(rows(out, "effects")) == 2
    effects = {r["setting"]: r for r in rows(out, "effects")}
    assert float(effects["trim"]["median_total_delta"]) == 2
    assert float(effects["aligner"]["median_total_delta"]) == 5
    assert sum(bool(r["isolated_setting"]) for r in rows(out, "pairs")) == 4
    with pytest.raises(ValueError, match="Design"):
        benchmark(tmp_path / "bad", paths[:2], list("AB"), spec)
    with pytest.raises(ValueError, match="unique"):
        benchmark(tmp_path / "dupes", paths[:2], list("AA"))
    with pytest.raises(ValueError, match="distinct"):
        benchmark(tmp_path / "same", paths[:1] * 2, list("AB"))


def test_fastq_and_custom_settings(tmp_path):
    d = tmp_path / "reads"
    d.mkdir()
    put(d / "A_R1.fq", "@a/1\nACGT\n+\nII!!\n")
    put(d / "A_R2.fq", "@a/2\nNCGT\n+\nIIII\n")
    out = tmp_path / "out"
    benchmark(out, directory=d, feature="length")
    assert len(rows(out, "read_files")) == 2
    assert {r["feature"]: r["A"] for r in rows(out, "Trim")} == {
        "2 bp": "1",
        "4 bp": "1",
    }
    assert sum(int(r["A"]) for r in rows(out, "Filter")) == 1
    assert sum(int(r["A"]) for r in rows(out, "Both")) == 2
    spec = put(
        tmp_path / "choices.csv",
        "method,trim_q,mean_q,max_n,min_length\nOriginal,0,0,10,1\n../strict,20,25,0,3",
    )
    custom = tmp_path / "custom"
    benchmark(custom, directory=d, design=spec)
    assert rows(custom, "pairs")[0]["valid_profiles"] == "0"
    assert not (tmp_path / "strict.tsv").exists()
    assert rows(custom, "inputs")[1]["file"] == "method-02.tsv"
    with pytest.raises(ValueError, match="design table"):
        benchmark(tmp_path / "mixed", directory=d, design=spec, trim=20)
    put(d / "A_R2.fq", "@b/2\nACGT\n+\nIIII\n")
    with pytest.raises(ValueError, match="Mate IDs"):
        benchmark(tmp_path / "mismatch", directory=d)


def test_workbench_demo_and_json(tmp_path):
    args = workbench.prepare(
        tmp_path, dict(command="benchmark", arguments=dict(demo=True, output="demo"))
    )
    code, res = cli.run_one(args)
    assert code == 0 and res["summary"]["pairs"] == 6
    assert len(rows(tmp_path / "demo", "tests")) == 12
    assert len(rows(tmp_path / "demo", "effects")) == 2
    assert float(rows(tmp_path / "demo", "tests")[0]["holm"]) == pytest.approx(
        24 / 2**16
    )
    with pytest.raises(ValueError, match="visible relative"):
        workbench.prepare(
            tmp_path,
            dict(
                command="benchmark",
                arguments=dict(matrices=["../outside", "b"], output="c"),
            ),
        )
    with pytest.raises(ValueError, match="Choose count"):
        benchmark(tmp_path / "failed", demo=True, matrices=["a", "b"])


def test_html_escaped(tmp_path):
    paths = [
        put(tmp_path / f"{i}.csv", "id,s\n</script><script>alert(),1") for i in range(2)
    ]
    benchmark(tmp_path / "output", paths)
    html = (tmp_path / "output/report.html").read_text(encoding="utf8")
    assert "</script><script>alert()" not in html
    assert "/*REPORT*/null" not in html


def test_repeated_donors(tmp_path):
    paths = [
        put(tmp_path / f"{i}.csv", f"id,A,B,C,D\nf,{4 + i},{4 + i},{4 + i},{4 - i}")
        for i in [0, 1]
    ]
    blocks = put(tmp_path / "blocks.tsv", "sample\tblock\nD\t2\nC\t1\nA\t1\nB\t1")
    out = tmp_path / "blocked"
    s = benchmark(out, paths, blocks=blocks)["summary"]
    assert s["samples"] == 4 and s["blocks"] == 2
    test = rows(out, "tests")[0]
    assert test["units"] == "2" and float(test["median_delta"]) == 0
    assert float(rows(out, "pairs")[0]["median_total_delta"]) == 1
    assert float(test["p"]) == pytest.approx(1)
    with pytest.raises(ValueError, match="Block table"):
        benchmark(
            tmp_path / "missing",
            paths,
            blocks=put(tmp_path / "short", "sample,block\nA,1"),
        )


def test_replay_demo_counts(tmp_path):
    out = tmp_path / "demo"
    benchmark(out, demo=True)
    run = tmp_path / "again"
    labels = ["Original", "Trim", "Filter", "Both"]
    benchmark(
        run, matrices=[out / (m + ".tsv") for m in labels], design=out / "settings.tsv"
    )
    for name in ("samples", "pairs", "tests", "contrasts", "variability", "effects"):
        assert rows(run, name) == rows(out, name)


def test_raw_count_shift_cancellation(tmp_path):
    a = put(tmp_path / "a.csv", "id,A,B\nf,10,20")
    b = put(tmp_path / "b.csv", "id,B,A\nf,10,20")
    out = tmp_path / "out"
    benchmark(out, [a, b])
    row = rows(out, "contrasts")[0]
    assert float(row["mean_delta"]) == 0
    assert float(row["mean_absolute_delta"]) == 10
    assert float(rows(out, "variability")[0]["mean_count_range"]) == 10
