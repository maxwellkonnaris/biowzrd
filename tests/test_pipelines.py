import gzip
import json
import shutil
import subprocess
from datetime import datetime, timezone

import pytest

from biowzrd import (
    aldex,
    cli,
    pipelines,
    registry,
    reports,
    tables,
    workbench,
    workflow,
)


def fixture(root):
    root.mkdir()
    (root / "dataset").mkdir()
    (root / "dataset" / "counts.tsv").write_text("gene\tA\tB\nx\t1\t2\n")
    reads = root / "reads"
    reads.mkdir()
    counts, meta, _ = workflow.example(reads)
    shutil.copy(counts, root / "counts.tsv")

    lines = counts.read_text().splitlines()
    (root / "featureCounts.txt").write_text(
        "Geneid\tChr\tStart\tEnd\tStrand\tLength\t"
        + lines[0].split("\t", 1)[1]
        + "\n"
        + "".join(row.replace("\t", "\t1\t1\t8\t+\t8\t", 1) + "\n" for row in lines[1:])
    )
    matrix = root / "matrix"
    matrix.mkdir()
    ids = lines[0].split("\t")[1:]
    (matrix / "features.tsv").write_text("F1\nF2\nF3\nF4\n")
    (matrix / "barcodes.tsv").write_text("".join("barcode" + s + "\n" for s in ids))
    (root / "barcodes.tsv").write_text("Barcode\tSample\n" + "".join(f"barcode{s}\t{s}\n" for s in ids))
    entries = [
        f"{i} {j} {v}"
        for j in range(1, 9)
        for i, line in enumerate(lines[1:], 1)
        if (v := line.split("\t")[j]) != "0"
    ]
    (matrix / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n4 8 31\n" + "\n".join(entries) + "\n"
    )
    (root / "qc").mkdir()
    stats = dict(total_reads=100, total_bases=10000, q30_rate=0.8, gc_content=0.53)
    (root / "qc" / "fastp.json").write_text(
        json.dumps(dict(summary=dict(before_filtering=stats, after_filtering=stats)))
    )
    (root / "selected.txt").write_text("F1\n")
    (root / "tested.txt").write_text("F1\nF2\nF3\nF4\n")
    (root / "sets.gmt").write_text("term\tinfo\tF1\tF2\n")
    (root / "qc/sample_summary.txt").write_text("WARN\tSequence Length Distribution\tsample.fq\n")
    (root / "peaks").mkdir()
    (root / "peaks/a.bed").write_text("chr1\t0\t5\nchr1\t4\t10\n")
    (root / "peaks/b.bed").write_text("chr1\t5\t15\n")
    (root / "sites.cov").write_text("chr1\t1\t1\t25\t1\t3\nchr2\t2\t2\t0\t0\t2\n")
    (root / "cohort.vcf").write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n1\t2\t.\tA\tT\t.\tPASS\t.\tGT\t1/0\t./.\n"
    )
    (root / "series.txt.gz").write_bytes(
        gzip.compress(b'!Series_geo_accession\t"GSE1"\n\n!Sample_geo_accession\t"GSM2"\t"GSM1"\n')
    )
    (root / "raw.tsv.gz").write_bytes(gzip.compress(b"GeneID\tGSM1\tGSM2\n1\t4\t3\n2\t1\t2\n"))
    sheet = list(tables.rows(meta))
    for row in sheet:
        row["File"] = row["Sample"] + ".tsv"
    tables.write_rows(root / "samples.tsv", sheet)
    for folder, header in [
        ("star", "gene_id\tgene_name\tgene_type\tunstranded"),
        ("salmon", "Name\tNumReads\tTPM"),
        ("kallisto", "target_id\test_counts\ttpm"),
        ("rsem", "gene_id\texpected_count\tTPM"),
    ]:
        (root / folder).mkdir()
        for i, s in enumerate(ids, 1):
            body = (
                "".join(
                    f"F{j}\tgene\tcoding\t{line.split()[i]}\n" for j, line in enumerate(lines[1:], 1)
                )
                if folder == "star"
                else "tx\t1.25\t1000000\n"
            )
            (root / folder / (s + ".tsv")).write_text(header + "\n" + body)
    return root


def has_aldex():
    try:
        return aldex.runtime().get("ALDEx3")
    except (OSError, ImportError, ValueError, subprocess.TimeoutExpired):
        return False


@pytest.mark.parametrize("recipe", list(pipelines.recipes()))
def test_recipe_replay(tmp_path, recipe):
    opts = {}
    if recipe.endswith("-da"):
        if not has_aldex():
            pytest.skip("Requires R with ALDEx3")
        opts = dict(draws=32, pair="Pair", gamma=0.25)
    source = None if recipe.startswith("example") else fixture(tmp_path / "data")
    out = tmp_path / "out"
    pipelines.run(out, recipe, inputs=source, **opts)
    assert reports.verify(out)["verified"] > 4
    if source:
        source = source.rename(tmp_path / "moved")
    again = tmp_path / "rerun"
    result = pipelines.replay(out, again, inputs=source)
    assert result["summary"]["replayed"]
    lock = pipelines.read_json(out / "run.lock.json")
    assert lock["analytical"] == pipelines.read_json(again / "run.lock.json")["analytical"]
    if recipe.endswith("-da"):
        assert lock["environment"]["ALDEx3"]
        assert any(k.endswith("/contrast.tsv") for k in lock["analytical"])
    if recipe == "sensitivity-da":
        assert len(list(tables.rows(out / "sensitivity.tsv"))) == 4


def test_no_fallback(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("PATH", "")
    source = fixture(tmp_path / "data")
    out = tmp_path / "out"
    assert (
        cli.main(
            [
                "--json",
                "analyze",
                "--counts",
                str(source / "counts.tsv"),
                "--metadata",
                str(source / "samples.tsv"),
                "--group",
                "Group",
                "--case",
                "B",
                "--control",
                "A",
                "-o",
                str(out),
            ]
        )
        == 2
    )
    error = json.loads(capsys.readouterr().out)["error"]
    assert error["code"] == "missing_dependency" and "ALDEx3" in error["message"]
    assert not (out / "contrast.tsv").exists() and (out / "INCOMPLETE").exists()


@pytest.mark.parametrize("drift", ["input", "runtime", "result", "added_output"])
def test_drift(tmp_path, monkeypatch, drift):
    source = fixture(tmp_path / "data")
    out = tmp_path / "first"
    pipelines.run(out, "bulk", source)
    if drift == "runtime":
        monkeypatch.setattr(pipelines, "identity", lambda _: {"changed": True})
    elif drift == "input":
        with (source / "counts.tsv").open("a") as f:
            f.write("extra\n")
    elif drift == "result":
        with (out / "steps/study/samples.tsv").open("a") as f:
            f.write("extra\n")
    else:
        (out / "steps/change").write_text("extra")
    with pytest.raises(ValueError, match="changed|differs"):
        pipelines.replay(out, tmp_path / "again", source)
    assert not (tmp_path / "again").exists()


@pytest.mark.parametrize(
    "path",
    [
        "inputs/../../outside",
        "steps/future/table",
        "absolute",
        "inputs/.private",
        "inputs/C:drive",
        "inputs/a\\b",
    ],
)
def test_reject_paths(tmp_path, path):
    with pytest.raises(ValueError):
        pipelines.validate([pipelines.step("audit", "audit", table=path)], tmp_path, tmp_path / "output")


def test_custom_pipeline(tmp_path):
    source = fixture(tmp_path / "data")
    spec = tmp_path / "study.json"
    spec.write_text(json.dumps(pipelines.recipes()["featurecounts"]))
    pipelines.run(tmp_path / "result", spec=spec, inputs=source)
    assert (tmp_path / "result/steps/study/samples.tsv").is_file()
    with pytest.raises(ValueError):
        pipelines.validate(
            [pipelines.step("download", "reads", execute=True)], tmp_path, tmp_path / "output"
        )


def test_registry():
    entry = dict(
        name="rnaseq",
        full_name="nf-core/rnaseq",
        stargazers_count=17,
        archived=False,
        disabled=False,
        private=False,
    )
    release = dict(tag_name="3.9.0", tag_sha="a" * 40, published_at="2025-02-01T00:00:00Z")
    entry["releases"] = [
        release,
        {**release, "tag_name": "dev"},
        {**release, "tag_name": "4.0.0-beta"},
        {**release, "tag_name": "3.10.0"},
    ]
    d = registry.snapshot({"remote_workflows": [entry]})
    assert d["entries"][0]["version"] == "3.10.0"
    entry["releases"][-1]["tag_sha"] = "b" * 40
    new = registry.snapshot({"remote_workflows": [entry]})
    assert registry.changes(d, new)[0]["status"] == "retagged"
    assert registry.changes(d, {"entries": []})[0]["status"] == "unavailable"
    with pytest.raises(ValueError):
        registry.snapshot({"remote_workflows": [{**entry, "archived": True}]})
    with pytest.raises(ValueError):
        registry.snapshot({"remote_workflows": [entry, entry]})


def test_local_check_is_opt_in(tmp_path, monkeypatch):
    session = workbench.Session(tmp_path)
    monkeypatch.setattr(session, "start", lambda body: body["request"])
    assert session.check_if_due() is None
    session.set_automatic(True)
    assert session.check_if_due()["arguments"]["online"] is True
    folder = tmp_path / "release-checks" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
    folder.mkdir(parents=True)
    (folder / "COMPLETE").write_text("completed")
    assert not session.check_if_due()
    session.set_automatic(False)
    assert not session.automatic()


def test_aldex_raw_vs_offset(tmp_path):
    if not has_aldex():
        pytest.skip("Requires R with ALDEx3")
    data = fixture(tmp_path / "data")
    settings = dict(
        counts=data / "counts.tsv",
        metadata=data / "samples.tsv",
        group="Group",
        case="B",
        control="A",
        draws=64,
    )
    for name, offset in [("a", None), ("b", 3.5)]:
        workflow.analyze(tmp_path / name, pseudocount=offset, **settings)
    assert (tmp_path / "a/contrast.tsv").read_bytes() == (tmp_path / "b/contrast.tsv").read_bytes()
    assert (tmp_path / "a/aldex3_model.tsv").is_file()
