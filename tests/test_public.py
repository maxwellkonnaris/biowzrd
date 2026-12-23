import gzip
import io
import random
import zipfile

import pytest

from biowzrd import assays, automation, cli, expression, public, reports, tables


def make(path, data):
    path.write_text(data)
    return path


def source(tmp_path):
    counts = make(tmp_path / "genes.tsv", "GeneID\tGSM1\tGSM2\n1\t4\t3\n2\t1\t2\n")
    series = make(
        tmp_path / "series.txt",
        '!Series_geo_accession\t"GSE1"\n\n!Sample_geo_accession\t"GSM2"\t"GSM1"\t"GSM3"\n!Sample_characteristics_ch1\t"condition: B"\t"condition: A"\t"condition: C"\n',
    )
    return counts, series


def test_archive(tmp_path, monkeypatch):
    counts, series = source(tmp_path)
    out = tmp_path / "out"
    plan = public.geo("gse1", out)
    assert plan["plan_only"] and not out.exists() and "GSEnnn/" in plan["files"]["raw.tsv.gz"]

    def fake(url, path):
        assert url in plan["files"].values()
        path.write_bytes(gzip.compress((series if "matrix" in url else counts).read_bytes()))

    monkeypatch.setattr(public, "fetch", fake)
    info = public.geo("GSE1", out, execute=True)
    assert info["summary"]["metadata_only"] == 1
    assert reports.verify(out)
    assert list(tables.rows(out / "samples.tsv")) == [
        dict(Sample="GSM1", trait_condition="A"),
        dict(Sample="GSM2", trait_condition="B"),
    ]
    with pytest.raises(FileExistsError):
        public.geo("GSE1", out, execute=True)
    public.subset(
        out / "counts.tsv", out / "samples.tsv", "trait_condition", ["B"], tmp_path / "selected"
    )
    assert next(tables.rows(tmp_path / "selected/counts.tsv")) == {"feature": "1", "GSM2": "3"}
    with pytest.raises(ValueError, match="absent"):
        public.subset(
            out / "counts.tsv", out / "samples.tsv", "trait_condition", ["A", "C"], tmp_path / "missing"
        )
    with pytest.raises(automation.UsageError, match="allow-transfer"):
        automation.prepare(
            cli.parser(),
            {"command": "geo", "arguments": {"accession": "GSE1", "execute": True, "output": "dir"}},
        )


@pytest.mark.parametrize(
    "value", ["https://example.org", "GSE2/../../x", "GSM12", "GSE-1", "GSE0", "GSE12?"]
)
def test_bad_accession(value, tmp_path):
    with pytest.raises(ValueError):
        public.geo(value, tmp_path / "out", execute=True)


@pytest.mark.parametrize("bad", ["1.1", "-3", "NA", "9007199254740992", ""])
def test_bad_counts(tmp_path, bad):
    counts, series = source(tmp_path)
    data = make(tmp_path / "bad.tsv", counts.read_text().replace("4", bad))
    with pytest.raises(ValueError):
        public.geo_import(data, series, tmp_path / "out")
    assert (tmp_path / "out/INCOMPLETE").exists()


def test_geo_mismatch(tmp_path):
    counts, series = source(tmp_path)
    for i, ids in enumerate(["GSM1\tGSM1", "GSM1\tGSM5", "GSM1"]):
        wrong = make(
            tmp_path / f"new{i}.txt", "!Series_geo_accession\tGSE1\n!Sample_geo_accession\t" + ids + "\n"
        )
        with pytest.raises(ValueError):
            public.geo_import(counts, wrong, tmp_path / f"out{i}")
    with pytest.raises(ValueError, match="accession"):
        public.import_series(tmp_path, counts, series, "GSE3")


@pytest.mark.parametrize(
    "body,size", [(b"short", 5), (b"\x1f\x8b", 20), (b"\x1f\x8b" + "a".encode() * 10, None)]
)
def test_failed_transfer(tmp_path, monkeypatch, body, size):
    buf = io.BytesIO(body)
    buf.headers = {"Content-Length": size}
    monkeypatch.setattr(public, "LIMIT", 8)

    class Opener:
        def open(self, *args, **kwargs):
            return buf

    monkeypatch.setattr(public.urllib.request, "build_opener", lambda *_: Opener())
    with pytest.raises(ValueError):
        public.fetch("https://ftp.ncbi.nlm.nih.gov/geo/", tmp_path / "new.gz")
    assert not (tmp_path / "new.gz").exists()


def test_gdc(tmp_path):
    header = "# model\ngene_id\tgene_name\tgene_type\tunstranded\tstranded_first\n"
    make(tmp_path / "a", header + "N_unmapped\t\t\t40\t40\nf1\tx\tgene\t10\t4\nf2\ty\tgene\t8\t3\n")
    make(tmp_path / "b", header + "f2\ty\tgene\t11\t6\nf1\tx\tgene\t21\t15\n")
    sheet = make(tmp_path / "metadata", "Sample\tFile\nA\ta\nB\tb\n")
    expression.gdc(tmp_path, sheet, tmp_path / "result", "stranded_first")
    assert list(tables.rows(tmp_path / "result/counts.tsv")) == [
        dict(feature="f1", A="4", B="15"),
        dict(feature="f2", A="3", B="6"),
    ]
    assert next(tables.rows(tmp_path / "result/libraries.tsv"))["N_unmapped"] == "40"
    make(tmp_path / "c", header + "f1\tchanged\tgene\t10\t3\n")
    for i, name in enumerate(["c", "a", "../a", "dir/a", "C:\\x"]):
        other = make(tmp_path / f"design{i}", "Sample\tFile\nA\ta\nB\t" + name + "\n")
        with pytest.raises(ValueError):
            expression.gdc(tmp_path, other, tmp_path / f"bad{i}")


@pytest.mark.parametrize("v", ["-1", "NaN", "inf", "3.125"])
def test_quant(tmp_path, v):
    sheet = make(tmp_path / "sheet", "Sample\tFile\nA\ta\n")
    make(tmp_path / "a", "Name\tNumReads\tTPM\nx\t" + v + "\t5\n")
    if v != "3.125":
        with pytest.raises(ValueError):
            expression.quant(tmp_path, sheet, tmp_path / "out", "salmon")
    else:
        expression.quant(tmp_path, sheet, tmp_path / "out", "salmon")
        assert next(tables.rows(tmp_path / "out/estimated_counts.tsv"))["A"] == v
        assert not (tmp_path / "out/counts.tsv").exists()


def test_peaks_reference(tmp_path):
    rng = random.Random(42)
    for i in range(20):
        sets = []
        for side in ("a", "b"):
            spans = [
                (rng.choice(["chr1", "chr2"]), rng.randint(0, 50), rng.randint(1, 9)) for _ in range(12)
            ]
            path = make(
                tmp_path / f"{i}{side}.bed", "".join(f"{c}\t{x}\t{x + w}\n" for c, x, w in spans)
            )
            sets.append((list(assays.union(path)), {(c, x + j) for c, x, w in spans for j in range(w)}))
        (a, aa), (b, bb) = sets
        assert assays.overlap(a, b) == len(aa & bb)
        assert sum(y - x for _, x, y in a) == len(aa)


def test_methylation(tmp_path):
    path = make(tmp_path / "sites", "chr1\t1\t1\t100\t2\t0\nchr1\t2\t2\t0\t0\t6\n")
    assert assays.methylation(path, tmp_path / "res")["summary"]["fraction"] == 0.25
    assert assays.methylation(path, tmp_path / "deep", 3)["summary"]["fraction"] == 0
    for i, extra in enumerate(["chr1\t2\t2\t100\t2\t0", "chr1\t3\t3\t0\t2\t0", "chr1\t3\t3\t0\t0\t0"]):
        with pytest.raises(ValueError):
            assays.methylation(
                make(tmp_path / f"bad{i}", path.read_text() + extra), tmp_path / f"invalid{i}"
            )


def test_genotypes(tmp_path):
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\ttwo\n"
    body = "1\t1\t.\tC\tT,G\t.\tPASS\t.\tGT:DP\t1|2:6\t0/.:4\n1\t2\t.\tG\tA\t.\tLow\t.\tGT\t0\t1/1\n"
    path = make(tmp_path / "data", header + body)
    info = assays.variants(path, tmp_path / "out")
    assert info["summary"]["multiallelic"] == 1
    a, b = list(tables.rows(tmp_path / "out/samples.tsv"))
    assert a["diploid"] == "1" and a["heterozygosity"] == "1.0"
    assert b["call_rate"] == "0.5"
    with pytest.raises(ValueError, match="absent"):
        assays.variants(make(tmp_path / "bad", header + body.replace("1|2", "1|3")), tmp_path / "badout")


def test_fastqc_no_extraction(tmp_path):
    folder = tmp_path / "input"
    folder.mkdir()
    with zipfile.ZipFile(folder / "a_fastqc.zip", "w") as z:
        z.writestr("../summary.txt", "FAIL\tAdapter Content\tlane.fq\n")
    assert assays.fastqc(folder, tmp_path / "report")["summary"]["failed_modules"] == 1
    assert not (tmp_path / "summary.txt").exists()
    make(folder / "b_fastqc.zip", "oops")
    with pytest.raises(ValueError, match="Invalid FastQC"):
        assays.fastqc(folder, tmp_path / "bad")
