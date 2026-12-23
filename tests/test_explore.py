import gzip

import pytest

from biowzrd import (
    annotations,
    compare,
    intake,
    quality,
    reports,
    rna,
    tables,
    workbench,
)


def put(p, text):
    p.parent.mkdir(exist_ok=True, parents=True)
    p.write_text(text, encoding="utf8")
    return p


def rows(out, name):
    return list(tables.rows(out / (name + ".tsv")))


def test_mate_features(tmp_path):
    d, out = tmp_path / "d", tmp_path / "o"
    put(d / "A_R1.fq", "@a/1\nACGT\n+\nIIII\n@b/1\nGG\n+\nII\n")
    put(d / "A_R2.fq", "@a/2\nTNT\n+\n!!!\n@b/2\nNN\n+\n!!\n")
    quality.quality(out, d)
    (s,) = rows(out, "samples")
    assert float(s["r2_minus_r1_q30"]) == -1
    assert float(s["r1_q30_last10"]) == 1 and float(s["r2_q30_first10"]) == 0
    assert float(s["r1_gc"]) == pytest.approx(2 / 3)
    assert float(s["r2_mean_length"]) == 2.5
    assert rows(out, "cycles")[0]["G"] == "0.5"
    bins = rows(out, "read_distributions")
    assert sum(int(r["reads"]) for r in bins if r["measure"] == "Read GC (%)") == 3
    assert "strand_same" not in s


def test_rna_sources(tmp_path):
    d, out = tmp_path / "sample", tmp_path / "q"
    put(d / "x.SJ.out.tab", "chr1\t1\t99\t1\t1\t1\t15\t3\t20\nchr2\t2\t3\t0\t0\t0\t0\t2\t12\n")
    put(
        d / "x.infer_experiment.txt",
        "This is PairEnd Data\nFraction of reads failed to determine: 0.1\n"
        'Fraction of reads explained by "1++,1--,2+-,2-+": 0.18\nFraction of reads explained by "1+-,1-+,2++,2--": 0.72\n',
    )
    put(d / "x.ReadsPerGene.out.tab", "N_unmapped\t12\t12\t12\ng1\t4\t1\t3\ng2\t4\t1\t3\n")
    put(
        d / "x.Log.final.out",
        "Number of input reads | 72\nUniquely mapped reads % | 92%\nNumber of splices: Total | 30\n",
    )
    summary = quality.quality(out, d)["summary"]
    (s,) = rows(out, "rna")
    assert summary["strand_samples"] == summary["splice_samples"] == 1
    assert s["junctions"] == "2" and s["splice_events"] == "30" and s["unique_junction_support"] == "15"
    assert float(s["noncanonical_fraction"]) == 0.5 and float(s["annotated_fraction"]) == 0.5
    assert float(s["star_first_share"]) == 0.25
    assert float(s["same_among_determined"]) == pytest.approx(0.2)
    assert reports.verify(out)


@pytest.mark.parametrize(
    "body", ["", "a\t1\t9", "x\t1\t2\t3\t1\t0\t1\t2\t5", "a\t9\t1\t0\t0\t1\t1\t1\t1"]
)
def test_bad_junctions(tmp_path, body):
    with pytest.raises(ValueError):
        rna.junctions(put(tmp_path / "bad.SJ.out.tab", body))


def test_undetermined(tmp_path):
    d = tmp_path / "reads"
    text = 'Fraction of reads failed to determine: 1\nFraction of reads explained by "++,--": 0\nFraction of reads explained by "+-,-+": 0\n'
    p = put(d / "lib.infer_experiment.out", text)
    result = quality.quality(tmp_path / "audit", d)
    assert result["summary"]["reviews"] == 1
    assert "same_among_determined" not in rows(tmp_path / "audit", "samples")[0]
    for bad in [
        text.replace(": 1", ": 0.7"),
        text.replace(": 1", ": NaN"),
        text.replace("++,--", "1++,1--,2+-,2-+"),
    ]:
        with pytest.raises(ValueError):
            rna.orientation(put(p, bad))


def test_metadata_only(tmp_path, monkeypatch):
    out = tmp_path / "study"

    def fetch(url, path):
        assert "series_matrix" in url
        path.write_bytes(
            gzip.compress(
                b'!Series_geo_accession\t"GSE1"\n!Series_title\t"Study"\n!Series_supplementary_file\t"ftp://example.org/f.tsv"\n!Sample_geo_accession\t"GSM1"\n!Sample_data_processing\t"one"\n!Sample_data_processing\t"two"\n'
            )
        )

    monkeypatch.setattr(intake.public, "fetch", fetch)
    preview = intake.get("GSE1", out)
    with pytest.raises(ValueError, match="changed"):
        intake.get("GSE1", out, execute=True, plan_id=preview["plan_id"], metadata_only=True)
    result = intake.get("GSE1", out, execute=True, metadata_only=True)
    assert result["downloaded"] == 1 and not (out / "data/raw.tsv.gz").exists()
    report = out / "quality"
    assert rows(report, "annotations")[0]["field.data_processing_2"] == "two"
    assert [r["status"] for r in rows(report, "downloads")] == ["Planned", "Downloaded", "Linked"]
    assert reports.verify(report)
    put(report / "archive.json", "changed")
    with pytest.raises(ValueError, match="changed"):
        reports.verify(report)


def test_ena_annotations(tmp_path, monkeypatch):
    runs = [
        dict(
            run_accession="SRR1",
            sample_accession="SAMN1",
            study_accession="PRJNA1",
            fastq_ftp="ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1.fastq.gz",
            fastq_md5="1" * 32,
            fastq_bytes="7",
        )
    ]
    monkeypatch.setattr(intake.archives, "ena", lambda *a, **kw: runs)
    monkeypatch.setattr(
        intake.archives,
        "fetch",
        lambda url: (
            '<SAMPLE_SET><SAMPLE accession="SAMN1"><SAMPLE_ATTRIBUTE><TAG>tissue</TAG><VALUE>muscle</VALUE></SAMPLE_ATTRIBUTE></SAMPLE></SAMPLE_SET>'
            if "SAMN" in url
            else '<PROJECT_SET><PROJECT accession="PRJNA1"/></PROJECT_SET>'
        ),
    )
    result = intake.get("SRR1", tmp_path / "r", execute=True, metadata_only=True)
    assert result["downloaded"] == result["summary"]["files"] == 0
    assert rows(tmp_path / "r/quality", "annotations")[0]["field.attribute_tissue"] == "muscle"
    assert rows(tmp_path / "r/quality", "downloads")[0]["status"] == "Listed"

    def failed(*args):
        raise OSError()

    monkeypatch.setattr(intake.archives, "fetch", failed)
    result = intake.get("SRR1", tmp_path / "r2", execute=True, metadata_only=True)
    assert len(result["summary"]["metadata_warnings"]) == 2 and result["summary"]["reviews"] == 2


def test_sdrf(tmp_path):
    labels, links = {}, {}
    path = put(
        tmp_path / "a.sdrf.txt",
        "Source Name\tProtocol REF\tProtocol REF\tComment[FASTQ_URI]\tComment[ENA_RUN]\nS\tone\ttwo\tftp://example.org/a.fq\tERR1\n",
    )
    annotations.read_sdrf(path, labels, links)
    assert labels["ERR1"]["Protocol REF [3]"] == "two"
    assert links["ftp://example.org/a.fq"][1] == "ERR1"


def studies(tmp_path):
    roots = [tmp_path / "first", tmp_path / "second"]
    for root, body in zip(
        roots, ["a\t6\t3\nb\t3\t6\nc\t1\t1\nonly\t1\t1\n", "c\t7\t1\nb\t1\t7\na\t2\t2\nother\t1\t1\n"]
    ):
        d = root / "data"
        put(d / "counts.tsv", "feature\tA\tB\n" + body)
        put(d / "samples.tsv", "Sample\tBatch\nA\tA\nB\tB\n")
        quality.quality(root / "quality", d)
    return roots


def test_count_pca(tmp_path):
    np = pytest.importorskip("numpy")
    roots = studies(tmp_path)
    out = tmp_path / "joint"
    result = compare.compare(roots, out, True)
    assert result["summary"]["shared_features"] == 3
    data = rows(out, "samples")
    assert [r["sample"] for r in data] == ["A", "B", "A", "B"]
    assert len(set(r["study"] for r in data)) == 2
    x = np.log1p(np.array([[6, 3, 1], [3, 6, 1], [2, 1, 7], [2, 7, 1]]) * 1e6 / 11)
    x -= x.mean(axis=0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    scores = np.array([[float(r["PC1"]), float(r["PC2"])] for r in data])
    assert np.allclose(scores @ scores.T, (u[:, :2] * s[:2] ** 2) @ u[:, :2].T)
    assert reports.verify(out)
    put(roots[0] / "data/counts.tsv", "changed")
    with pytest.raises(ValueError, match="unchanged"):
        compare.compare(roots, tmp_path / "changed", True)


def test_cross_study_protection(tmp_path):
    a, b = studies(tmp_path)
    args = workbench.prepare(
        tmp_path,
        {"command": "compare", "arguments": {"studies": ["first", "second"], "output": "joint"}},
    )
    assert args.studies == [a, b]
    with pytest.raises(ValueError, match="distinct"):
        compare.compare([a, a], tmp_path / "dup")
    with pytest.raises(ValueError):
        compare.compare([a], tmp_path / "single")
    put(a / "quality/samples.tsv", "changed")
    with pytest.raises(ValueError, match="changed"):
        compare.compare([a, b], tmp_path / "bad")


def test_full_sample_columns_and_missing():
    samples = [
        dict(sample=str(i), status="OK", group="all", q30="" if i == 10 else 0.98) for i in range(3500)
    ]
    plot = compare.plot_data(samples, [{}] * len(samples))
    assert len(plot["ids"]) == 3500 and plot["metrics"]["q30"][10] is None


def test_alternative_sites_by_strand(tmp_path):
    body = (
        "chr1\t10\t90\t1\t1\t1\t6\t0\t9\n"
        "chr1\t10\t95\t1\t3\t0\t1\t0\t9\n"
        "chr1\t10\t90\t2\t2\t1\t3\t0\t9\n"
        "chr1\t10\t95\t2\t4\t1\t1\t0\t9\n"
        "chr1\t14\t95\t1\t1\t1\t0\t3\t9\n"
    )
    p = put(tmp_path / "SJ.out.tab", body)
    metrics = rna.junctions(p)
    assert metrics["donors_with_multiple_acceptors"] == 1
    assert metrics["acceptors_with_multiple_donors"] == 1
    assert metrics["gt_ag_junctions"] == 3 and metrics["gc_ag_junctions"] == 2
    with pytest.raises(ValueError, match="Repeated"):
        rna.junctions(put(p, body + body))
