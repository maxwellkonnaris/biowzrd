import gzip
import hashlib
import io
from contextlib import contextmanager

import pytest

from biowzrd import automation, cli, intake, reports, tables


@pytest.mark.parametrize(
    "source,expected",
    [
        ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778", "GSE52778"),
        ("https://www.ebi.ac.uk/ena/browser/view/DRR123", "DRR123"),
        ("https://zenodo.org/records/42", "zenodo:42"),
        ("https://figshare.com/articles/dataset/Study/104", "figshare:104"),
        ("https://www.encodeproject.org/experiments/ENCSR000AKS/", "ENCSR000AKS"),
        ("gs://study-data/a.fq", "https://storage.googleapis.com/study-data/a.fq"),
        ("s3://study-data/a.fq", "https://s3.amazonaws.com/study-data/a.fq"),
    ],
)
def test_links(source, expected):
    assert intake.normalize(source) == expected


class Response(io.BytesIO):
    def getheader(self, name):
        return str(len(self.getvalue()))


def fake_download(monkeypatch, body):
    @contextmanager
    def download(url):
        with Response(body) as stream:
            yield stream

    monkeypatch.setattr(intake, "remote", download)


def test_public_url(tmp_path, monkeypatch):
    url = "https://data.example.org/sample.fq"
    fake_download(monkeypatch, b"@a\nAC\n+\nII\n")
    out = tmp_path / "out"
    plan = intake.get(url, out)
    assert plan["plan_only"] and not out.exists()
    with pytest.raises(ValueError, match="changed"):
        intake.get(url, out, execute=True, plan_id="wrong")
    assert not out.exists()
    result = intake.get(url, out, execute=True, plan_id=plan["plan_id"])
    assert result["summary"]["reads"] == 1 and result["summary"]["unverified"] == 1
    assert reports.verify(out / "quality")
    with pytest.raises(FileExistsError):
        intake.get(url, out, execute=True)


@pytest.mark.parametrize("acc", ["SRR123", "ERR123", "DRR123", "PRJNA123", "PRJDB123", "PRJEB123"])
def test_read_archives(acc, tmp_path, monkeypatch):
    raw = gzip.compress(b"@r\nAC\n+\nII\n")
    fake_download(monkeypatch, raw)
    run = acc if acc[1:3] == "RR" else "SRR123"
    item = dict(
        run_accession=run,
        fastq_ftp=f"ftp.sra.ebi.ac.uk/vol1/fastq/reads/{run}.fastq.gz",
        fastq_bytes=str(len(raw)),
        fastq_md5=hashlib.md5(raw, usedforsecurity=False).hexdigest(),
    )
    monkeypatch.setattr(intake.archives, "ena", lambda ids, **kwargs: [item])
    out = tmp_path / "study"
    plan = intake.get(acc, out)
    assert plan["bytes"] == len(raw)
    assert intake.get(acc, out, execute=True)["summary"]["matched"] == 1
    assert next(tables.rows(out / "quality/files.tsv"))["algorithm"] == "md5"


@pytest.mark.parametrize(
    "url",
    [
        "http://example.org/a",
        "https://x:y@example.org/file",
        "https://x/a?key=1",
        "https://x/%2E%2E%2Fx",
        "https://x/run.exe",
        "https://x:82/foo",
        "file:///etc/hosts",
    ],
)
def test_invalid_sources(url, tmp_path):
    with pytest.raises(ValueError):
        intake.get(url, tmp_path / "test")


def test_public_only(tmp_path):
    with pytest.raises(ValueError, match="public addresses"):
        intake.get("https://127.0.0.1/file.fq", tmp_path / "out", execute=True)
    req = {"command": "get", "arguments": dict(output="study", source="GSE123", execute=True)}
    with pytest.raises(automation.UsageError, match="allow-transfer"):
        automation.prepare(cli.parser(), req)


def test_checksum_failure(tmp_path, monkeypatch):
    fake_download(monkeypatch, b"abc")
    with pytest.raises(ValueError, match="checksum"):
        intake.retrieve(intake.record("https://example.org/a", 3, "0" * 32), tmp_path)
    assert not (tmp_path / "a").exists()


def test_gdc(tmp_path, monkeypatch):
    uid = "01234567-1234-1234-1234-123456789012"
    row = dict(access="controlled", file_size=10, file_name="a.tsv", md5sum="0" * 32)
    monkeypatch.setattr(intake, "metadata", lambda url: {"data": row})
    with pytest.raises(ValueError, match="open access"):
        intake.get(uid, tmp_path / "out")
    row["access"] = "open"
    assert intake.get(uid, tmp_path / "out")["provider"] == "GDC"


def test_sources(tmp_path, monkeypatch):
    md5 = "a" * 32
    for acc, data in [
        (
            "zenodo:100",
            {
                "files": [
                    dict(
                        key="a.tsv",
                        size=5,
                        checksum="md5:" + md5,
                        links={"self": "https://example.org/a.tsv"},
                    )
                ]
            },
        ),
        (
            "figshare:100",
            {
                "files": [
                    dict(
                        name="a.tsv", size=5, computed_md5=md5, download_url="https://example.org/a.tsv"
                    )
                ]
            },
        ),
        ("E-MTAB-513", {"section": {"subsections": [{"files": [dict(path="a.tsv", size=5)]}]}}),
        (
            "ENCSR000AKS",
            {
                "files": [
                    dict(status="released", href="/files/a.tsv", file_size=5, md5sum=md5),
                    dict(status="released", restricted=True),
                ]
            },
        ),
    ]:
        monkeypatch.setattr(intake, "metadata", lambda url: data)
        assert intake.get(acc, tmp_path / "out")["names"] == ["a.tsv"]


def test_geo_path(tmp_path, monkeypatch):
    def fake(url, path):
        data = (
            b'!Series_geo_accession\t"GSE1"\n!Sample_geo_accession\t"GSM1"\n'
            if "series_matrix" in url
            else b"GeneID\tGSM1\nA\t8\n"
        )
        path.write_bytes(gzip.compress(data))

    monkeypatch.setattr(intake.public, "fetch", fake)
    out = tmp_path / "study"
    result = intake.get("GSE1", out, execute=True)
    assert result["summary"]["samples"] == 1 and result["downloaded"] == 2
    assert reports.verify(out / "data") and reports.verify(out / "quality")
