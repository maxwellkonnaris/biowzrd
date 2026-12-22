import hashlib
import io
import json

import pytest

from biowzrd import archives, tables
from biowzrd.cli import main


def manifest(path, data=b"test", url="ftp.sra.ebi.ac.uk/vol1/fastq/ERR123/ERR1234/ERR1234.fastq.gz"):
    tables.write_rows(
        path,
        [
            dict(
                run_accession="ERR1234",
                fastq_ftp=url,
                fastq_md5=hashlib.md5(data, usedforsecurity=False).hexdigest(),
                fastq_bytes=len(data),
            )
        ],
    )


def test_plan_and_verify(tmp_path, monkeypatch):
    m, d = tmp_path / "file.tsv", tmp_path / "out"
    manifest(m)
    assert archives.download(m, d)["plan_only"] and not d.exists()
    monkeypatch.setattr(archives.request, "urlopen", lambda *a, **k: io.BytesIO(b"test"))
    assert archives.download(m, d, True)["downloaded"] == 1
    assert archives.download(m, d, True)["verified_existing"] == 1
    (file,) = d.iterdir()
    file.write_bytes(b"bad!")
    with pytest.raises(ValueError, match="differs"):
        archives.download(m, d, True)
    assert file.read_bytes() == b"bad!"


@pytest.mark.parametrize("received", [b"abc", b"xxxx", b"oversize"])
def test_broken_download(tmp_path, monkeypatch, received):
    m, d = tmp_path / "file.tsv", tmp_path / "out"
    manifest(m)
    monkeypatch.setattr(archives.request, "urlopen", lambda *a, **k: io.BytesIO(received))
    with pytest.raises(ValueError):
        archives.download(m, d, True)
    assert not list(d.iterdir())


def test_bad_host(tmp_path):
    m = tmp_path / "file.tsv"
    manifest(m, url="example.org/ERR1234.fastq.gz")
    with pytest.raises(ValueError, match="location"):
        archives.download(m, tmp_path / "out")


def test_archive_queries(monkeypatch):
    monkeypatch.setattr(
        archives,
        "fetch",
        lambda url, params: params["fields"].replace(",", "\t") + "\nP\tERR1\tS\t\t\t\n",
    )
    assert len(list(archives.ena(["ERR1", "ERR1"]))) == 1
    monkeypatch.setattr(
        archives,
        "fetch",
        lambda *args: json.dumps(
            {"result": {"25": {"title": "Paper", "articleids": [{"idtype": "doi", "value": "test"}]}}}
        ),
    )
    assert list(archives.publications(["25", "25"]))[0]["DOI"] == "test"
    monkeypatch.setattr(archives, "fetch", lambda *args: "hsa:10458\tncbi-geneid:10458\n")
    assert list(archives.kegg("hsa:10458"))[0]["Entrez"] == "10458"


@pytest.mark.parametrize("source", ["mgrast", "mgnify"])
def test_pagination(monkeypatch, source):
    def fetch(url, params=None):
        key = "a" if params else "b"
        next_url = url + "?page=2" if params else None
        return json.dumps(
            dict(
                data=[dict(id=key, metagenome_id=key, attributes={})],
                next=next_url,
                links=dict(next=next_url),
            )
        )

    monkeypatch.setattr(archives, "fetch", fetch)
    assert len(list(archives.samples(source, 2))) == 2


def test_bad_pagination(monkeypatch):
    monkeypatch.setattr(archives, "fetch", lambda *a: '{"data":[],"next":"https://example.org/"}')
    with pytest.raises(ValueError, match="pagination"):
        list(archives.samples("mgrast", 4))


def test_hmp_plan(tmp_path):
    assert main(["hmp", "hmp1/example/", "-o", str(tmp_path / "out")]) == 0
    assert not (tmp_path / "out").exists()
    assert main(["hmp", "hmp1/../x", "-o", str(tmp_path / "out")]) == 1
