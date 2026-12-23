import gzip
import hashlib
import json
import math
import zipfile

import pytest

from biowzrd import cli, qc_metrics, quality, reports, tables, workbench


def put(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def items(out, name):
    return list(tables.rows(out / (name + ".tsv")))


def test_demo(tmp_path):
    out = tmp_path / "out"
    result = quality.quality(out, demo=True)
    assert result["summary"]["matched"] == 24 and result["summary"]["samples"] == 12
    assert {r["sample"] for r in items(out, "findings")} == {"LIB-10"}
    assert len(items(out, "cycles")) == 2160
    assert len(items(out, "similarity")) == 66
    assert reports.verify(out)["verified"] > 6
    assert "/*REPORT*/null" not in (out / "report.html").read_text(encoding="utf8")
    with pytest.raises(FileExistsError):
        quality.quality(out, demo=True)


def test_manifest_and_gate(tmp_path, capsys):
    folder = tmp_path / "study"
    folder.mkdir()
    body = gzip.compress(b"@x/1\nACGT\n+\nIIII\n", mtime=0)
    (folder / "SRR1_1.fastq.gz").write_bytes(body)
    digest = hashlib.md5(body, usedforsecurity=False).hexdigest()
    manifest = put(
        tmp_path / "ena.tsv",
        "run_accession\tfastq_ftp\tfastq_md5\tfastq_bytes\nSRR1\t"
        + ";".join(f"ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1_{i}.fastq.gz" for i in [1, 2])
        + f"\t{digest};{digest}\t{len(body)};{len(body)}\n",
    )
    out = tmp_path / "report"
    assert (
        cli.main(
            [
                "--json",
                "quality",
                "--directory",
                str(folder),
                "--manifest",
                str(manifest),
                "--fail-on",
                "blocker",
                "-o",
                str(out),
            ]
        )
        == 1
    )
    error = json.loads(capsys.readouterr().out)["error"]
    assert error["code"] == "quality_gate" and error["details"]["summary"]["missing"] == 1
    a, b = items(out, "files")
    assert a["integrity"] == "Matched" and a["algorithm"] == "md5" and a["expected"] == digest
    assert b["integrity"] == "Missing"
    assert reports.verify(out)
    assert {r["check"] for r in items(out, "findings")} == {
        "Missing file",
        "Ambiguous or orphan FASTQ",
        "No sample metrics",
    }
    assert error["details"]["summary"]["blockers"] == 2


def test_bytes_corrupt_and_duplicate(tmp_path):
    d = tmp_path / "reads"
    d.mkdir()
    for name in ("A", "B"):
        (d / (name + ".fq")).write_bytes(b"@x\nGCNA\n+\nI!5?\n")
    (d / "bad.fq.gz").write_bytes(b"\x1f\x8b\x08")
    put(d / "SHA256SUMS", "a" * 64 + "  A.fq\n")
    out = tmp_path / "report"
    result = quality.quality(out, d, min_q30=0.65)
    assert result["summary"]["mismatched"] == 1
    flags = {x["check"] for x in items(out, "findings")}
    assert {
        "Invalid input",
        "File mismatch",
        "Identical FASTQ bytes",
        "Unlisted FASTQ",
        "Low q30",
    } <= flags
    for r in items(out, "samples"):
        if r["sample"] in ("A", "B"):
            assert float(r["gc"]) == pytest.approx(2 / 3)
            assert float(r["ambiguous"]) == 0.25
            assert float(r["q30"]) == 0.5 and float(r["q20"]) == 0.75
    assert not result["gate_failed"]


def test_snapshot_detects_modified_added_removed(tmp_path):
    d = tmp_path / "d"
    put(d / "a.fq", "@x\nGC\n+\nII\n")
    put(d / "b.fq", "@y\nGA\n+\nII\n")
    quality.quality(tmp_path / "prior", d)
    new = tmp_path / "new"
    put(new / "a.fq", "@x\nGG\n+\nII\n")
    put(new / "c.fq", "@z\nGG\n+\nII\n")
    quality.quality(tmp_path / "now", new, manifest=tmp_path / "prior/files.tsv")
    assert [r["integrity"] for r in items(tmp_path / "now", "files")] == [
        "Mismatch",
        "Missing",
        "Unlisted",
    ]


def test_sources_and_hidden_incomplete(tmp_path):
    d = tmp_path / "d"
    put(d / "raw.tsv.gz", "abc")
    put(d / "series.txt.gz", "series")
    put(d / "sources.tsv", "file\tsha256\turl\nraw.tsv.gz\t" + "a" * 64 + "\thttps://example.org/a\n")
    put(d / "checksums.json", json.dumps({"raw.tsv.gz": hashlib.sha256(b"abc").hexdigest()}))
    put(d / "sub/INCOMPLETE", "unfinished")
    out = tmp_path / "out"
    result = quality.quality(out, d)
    assert result["summary"]["mismatched"] == 1 and result["summary"]["blockers"] == 2
    assert any(r["url"] == "https://example.org/a" for r in items(out, "files"))


@pytest.mark.parametrize("bad", ["../X", "/tmp/x", "sub/../X", "C:/a", "dir\\name", "./x"])
def test_reject_manifest_traversal(tmp_path, bad):
    put(tmp_path / "data/SHA256SUMS", "1" * 64 + "  " + bad + "\n")
    with pytest.raises(ValueError):
        quality.quality(tmp_path / "review", tmp_path / "data")


def test_paired_metrics_and_incompatible_mates(tmp_path):
    d = tmp_path / "d"
    put(d / "good_R1.fq", "@id/1\nNN\n+\nI!\n")
    put(d / "good_R2.fq", "@id/2\nNT\n+\nII\n")
    put(d / "bad_R1.fq", "@x/1\nNA\n+\n5I\n")
    put(d / "bad_R2.fq", "@y/2\nNA\n+\n5I\n")
    out = tmp_path / "review"
    quality.quality(out, d)
    a, b = items(out, "samples")
    assert a["status"] == "Blocker" and b["reads"] == "2" and float(b["q30"]) == 0.75
    assert len(items(out, "cycles")) == 4
    assert "Mate IDs" in items(out, "findings")[0]["observed"]


def test_imports_and_collisions(tmp_path):
    d = tmp_path / "d"
    d.mkdir()
    with zipfile.ZipFile(d / "p_fastqc.zip", "w") as z:
        z.writestr("p/summary.txt", "FAIL\tAdapter Content\tp_R1.fastq.gz\n")
    put(d / "p.Log.final.out", "Number of input reads | 12\nUniquely mapped reads % | 81.25%\n")
    put(d / "f.summary", "Status\tp.bam\nAssigned\t8\nUnassigned\t2\n")
    put(d / "multiqc_general_stats.txt", "Sample\tseq_gc\tversion\np\t48.5\tv3\n")
    put(d / "q.fastp.json", "{}")
    put(d / "bad_fastqc.zip", "invalid zip")
    out = tmp_path / "out"
    quality.quality(out, d)
    row = items(out, "samples")[0]
    assert row["sample"] == "p" and row["fastqc_fail"] == "1" and row["multiqc.seq_gc"] == "48.5"
    assert float(row["assignment"]) == 0.8 and float(row["unique_mapping"]) == 0.8125
    assert len([r for r in items(out, "findings") if r["check"] == "Invalid input"]) == 2
    put(d / "second/f.summary", "Status\tp.bam\nAssigned\t8\n")
    quality.quality(tmp_path / "dup", d)
    assert "assignment" not in items(tmp_path / "dup", "samples")[0]
    assert "Conflicting sources" in {r["check"] for r in items(tmp_path / "dup", "findings")}


def test_small_group_zero_mad_and_design(tmp_path):
    d = tmp_path / "study"
    put(
        d / "samples.tsv",
        "Sample\tGroup\tBatch\n" + "".join(f"S{i}\t{i // 6}\tB{i // 6}\n" for i in range(10)),
    )
    put(d / "counts.tsv", "id\t" + "\t".join(f"S{i}" for i in range(10)) + "\na\t" + "1\t" * 9 + "999\n")
    out = tmp_path / "out"
    result = quality.quality(out, d, group="Group", batch="Batch")
    assert result["summary"]["zero_mad"] and result["summary"]["small_groups"]
    assert result["summary"]["evaluated"] == 0
    assert len(items(out, "design")) == 4
    assert {r["check"] for r in items(out, "findings")} == {"Group and batch confounded"}


def test_distance_and_empty_library(tmp_path):
    d = tmp_path / "d"
    put(d / "counts.tsv", "id\tA\tB\tC\tD\tE\nx\t2\t4\t0\t1\t0\ny\t0\t0\t1\t1\t0\n")
    out = tmp_path / "out"
    quality.quality(out, d, similarity=True)
    pairs = {(r["sample"], r["other"]): float(r["hellinger"]) for r in items(out, "similarity")}
    assert len(pairs) == 6 and pairs["A", "B"] == 0 and pairs["A", "C"] == 1
    assert pairs["A", "D"] == pytest.approx(math.sqrt(1 - math.sqrt(0.5)))
    assert {r["check"] for r in items(out, "findings")} == {"Empty library", "Identical composition"}


def test_no_overwrite_and_no_links(tmp_path):
    d = tmp_path / "d"
    f = put(d / "a.txt", "study")
    with pytest.raises(ValueError, match="outside"):
        quality.quality(d / "results", d)
    try:
        (d / "link").symlink_to(f)
    except OSError:
        pytest.skip("Links unsupported")
    with pytest.raises(ValueError):
        quality.quality(tmp_path / "out", d)
    with pytest.raises(ValueError):
        workbench.prepare(tmp_path, dict(command="quality", arguments=dict(directory="d", output="out")))


def test_midscan_change(tmp_path, monkeypatch):
    d = tmp_path / "reads"
    put(d / "a.fq", "@x\nAG\n+\nII\n")
    original = qc_metrics.read_group

    def changed(paths):
        put(d / "late.fq", "@x\nGG\n+\nII\n")
        return original(paths)

    monkeypatch.setattr(qc_metrics, "read_group", changed)
    with pytest.raises(ValueError, match="changed"):
        quality.quality(tmp_path / "report", d)
    assert not (tmp_path / "report").exists()


def test_untrusted_metadata(tmp_path):
    d = tmp_path / "d"
    payload = "</script><script>alert(1)</script>"
    put(d / "samples.tsv", "Sample\tGroup\nA\t" + payload + "\n")
    put(d / "counts.tsv", "id\tA\nx\t5\n")
    quality.quality(tmp_path / "report", d, group="Group")
    assert payload not in (tmp_path / "report/report.html").read_text(encoding="utf8")
    assert items(tmp_path / "report", "samples")[0]["group"] == payload


@pytest.mark.parametrize(
    "options", [dict(min_q30=1.1), dict(z_limit=float("nan")), dict(z_limit=0), dict(min_retention=-0.1)]
)
def test_invalid_options(tmp_path, options):
    with pytest.raises(ValueError):
        quality.quality(tmp_path / "report", demo=True, **options)
