import bz2
import concurrent.futures
import gzip
import io
import json
import math
import random

import pytest

from biowzrd import archives, automation, inspectors, matrix, reads, reports, tables
from biowzrd.cli import demo, main, parser


@pytest.mark.parametrize(
    "suffix,body,expected",
    [
        (
            "fa",
            ">a\nG\nCATNN\n>b\nGG\n>c\nT\n",
            {"records": 3, "n50": 6, "l50": 1, "bases": 9, "gc_fraction": 4 / 7},
        ),
        ("sam", "@HD\tVN:1.6\nr\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\n", {"unmapped": 1, "mapped": 0}),
        ("bed", "chr1\t0\t20\nchr1\t15\t24\n", {"summed_interval_bases": 29}),
        (
            "gff3",
            "##gff-version 3\nchr1\t.\tgene\t1\t10\t.\t+\t.\tID=foo\n##FASTA\n>x\nACG\n",
            {"summed_interval_bases": 10},
        ),
        ("gtf", 'chr1\t.\tgene\t3\t3\t.\t+\t.\tgene_id "x";\n', {"summed_interval_bases": 1}),
        (
            "vcf",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tC,G\t10\tPASS\t.\n",
            {"multiallelic": 1, "pass_filter": 1},
        ),
        ("csv", "A,B\n1,2\n", {"records": 1, "columns": ["A", "B"]}),
        ("fastq", "@x\nNNNN\n+\nIIII\n", {"reads": 1, "gc_fraction": None}),
    ],
)
def test_inspection(tmp_path, suffix, body, expected):
    f = tmp_path / ("a." + suffix + ".gz")
    f.write_bytes(gzip.compress(body.encode()))
    result = inspectors.inspect(f)
    assert {k: result[k] for k in expected} == expected


@pytest.mark.parametrize(
    "suffix,bad",
    [
        ("fa", ">X\nA\n>X\nT"),
        ("fa", ">a\n>b\nN"),
        ("fa", "TT\n"),
        ("vcf", "1\t2"),
        ("bed", "1\t4\t1"),
        ("gtf", "a"),
        ("sam", "a\t1"),
        ("txt", "A,B\n"),
    ],
)
def test_inspect_bad(tmp_path, suffix, bad):
    path = tmp_path / ("bad." + suffix)
    path.write_text(bad)
    with pytest.raises(ValueError):
        inspectors.inspect(path)


def test_matrix_known_answers(tmp_path):
    pytest.importorskip("numpy")
    data, meta, out = tmp_path / "counts.csv", tmp_path / "meta.tsv", tmp_path / "report"
    data.write_text("feature,A,B,C\nx,5,0,5\ny,0,5,5\nz,0,0,0\n")
    meta.write_text("Sample\tgroup\nB\tb\nC\tb\nA\ta\n")
    result = matrix.analyze(
        data, out, pseudocount=1, distances=True, metadata=meta, group="group", pca=True
    )
    assert result["summary"] == dict(samples=3, features=2, excluded=1, counts=20)
    a, b, c = tables.rows(out / "samples.tsv")
    assert float(a["shannon"]) == 0 and float(c["shannon"]) == pytest.approx(math.log(2))
    assert float(c["simpson"]) == 0.5 and float(c["effective_features"]) == pytest.approx(2)
    ab, ac, bc = tables.rows(out / "distances.tsv")
    assert float(ab["jaccard"]) == float(ab["bray_curtis"]) == 1
    assert float(ac["bray_curtis"]) == float(bc["jaccard"]) == 0.5
    assert float(ab["aitchison"]) == pytest.approx(math.sqrt(2) * math.log(6))
    assert sum(float(r["fraction"]) for r in tables.rows(out / "variance.tsv")) == pytest.approx(1)
    assert sum(float(r["A"]) for r in tables.rows(out / "clr.tsv")) == pytest.approx(0)
    assert [r["samples"] for r in tables.rows(out / "groups.tsv")] == ["1", "2"]
    assert reports.verify(out)["verified"] >= 9


@pytest.mark.parametrize(
    "data",
    [
        "f,A,B\nx,0,1\n",
        "f,A\nx,-1\n",
        "f,A\nx,0.5\n",
        "f,A\nx,1\nx,3\n",
        "f,A\nx,nan\n",
        "f,A\nx,\n",
        "f,A\nx,9007199254740992\n",
        "f,A,A\nx,1,2\n",
        "f\nx\n",
    ],
)
def test_counts_reject_invalid(tmp_path, data):
    path = tmp_path / "data"
    path.write_text(data)
    with pytest.raises(ValueError):
        matrix.analyze(path, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_count_join_and_unknowns(tmp_path):
    sheet = tmp_path / "files.tsv"
    sheet.write_text("Sample\tPath\n001\ta.csv\n002\tb.csv\n")
    (tmp_path / "a.csv").write_text("feature,count\nY,8\nX,1\n")
    (tmp_path / "b.csv").write_text("feature,count\nX,3\n")
    target = tmp_path / "joined.tsv.gz"
    with pytest.raises(ValueError, match="Different"):
        matrix.combine(sheet, target)
    matrix.combine(sheet, target, fill_zero=True)
    assert [r["002"] for r in tables.rows(target)] == ["0", "3"]


def test_report_integrity_and_metadata_escaping(tmp_path):
    inputs, out = tmp_path / "input", tmp_path / "report"
    demo(inputs)
    samples = tmp_path / "labels.csv"
    samples.write_text("Run,Label\nRUN01,</script><script>throw(42)</script>\n")
    reports.study(inputs, out, samples, hash_inputs=True)
    assert "throw(42)</script>" not in (out / "report.html").read_text(encoding="utf8")
    assert len(next(tables.rows(out / "files.tsv"))["sha256"]) == 64
    assert reports.verify(out)["verified"] == 5
    (out / "runs.tsv").write_text("mutated")
    with pytest.raises(ValueError, match="runs.tsv"):
        reports.verify(out)
    (out / "checksums.json").write_text('{"report.json":"","report.html":"","../other":""}')
    with pytest.raises(ValueError, match="flat"):
        reports.verify(out)


def test_audit(tmp_path):
    f = tmp_path / "samples.tsv.bz2"
    f.write_bytes(bz2.compress(b"Run\tday\n a \tNaN\na\t2\n\t\n"))
    out = tmp_path / "audit"
    result = reports.audit(f, out, "Run")
    assert result["summary"] == dict(records=3, columns=2, blank_cells=2, duplicate_keys=1, blank_keys=1)
    assert list(tables.rows(out / "columns.tsv"))[1]["nonfinite"] == "1"


def test_fastp_weighting(tmp_path):
    def stats(n):
        return dict(total_reads=n, total_bases=n * 100, q30_rate=0.9, gc_content=0.41)

    for i, (a, b) in enumerate([(100, 50), (300, 300)]):
        (tmp_path / f"{i}.fastp.json").write_text(
            json.dumps(dict(summary=dict(before_filtering=stats(a), after_filtering=stats(b))))
        )
    assert reports.fastp_summary(tmp_path, tmp_path / "result")["summary"]["retained_fraction"] == 0.875


def test_public_lookup(monkeypatch):
    def fetch(url, params):
        if "esearch" in url:
            return '{"esearchresult":{"idlist":["1"]}}'
        rec = (
            dict(accession="GSE1", title="Study")
            if params["db"] == "gds"
            else dict(
                expxml='<Experiment acc="SRX1"/><Study acc="SRP1"/>',
                runs='<Run acc="SRR1"/><Run acc="SRR2" is_public="false"/>',
            )
        )
        return json.dumps({"result": {"1": rec}})

    monkeypatch.setattr(archives, "fetch", fetch)
    monkeypatch.setattr(archives.time, "sleep", lambda _: None)
    assert list(archives.discover("geo", ["gut"]))[0]["series"] == "GSE1"
    assert list(archives.discover("sra", ["gut"]))[0]["run_accessions"] == "SRR1"

    def ena(url, params):
        assert " AND " in params["query"]
        return params["fields"].replace(",", "\t") + "\nPRJ1\tSRP1\tStudy\t2020\n"

    monkeypatch.setattr(archives, "fetch", ena)
    assert list(archives.search(["gut", "study"]))[0]["study_title"] == "Study"
    with pytest.raises(ValueError):
        list(archives.search(['a" OR']))


@pytest.mark.parametrize(
    "body",
    [
        "{}",
        "[]",
        '{"result":[]}',
        '{"result":{"25":5}}',
        '{"result":{"25":{"title":"x","articleids":null}}}',
    ],
)
def test_bad_pubmed(monkeypatch, body, tmp_path, capsys):
    monkeypatch.setattr(archives, "fetch", lambda *a: body)
    out = tmp_path / "a.csv"
    assert main(["--json", "pubmed", "25", "-o", str(out)]) == 1
    assert not out.exists() and not json.loads(capsys.readouterr().out)["ok"]


def test_atomic_competing_writes(tmp_path):
    target = tmp_path / "result"

    def writer(i):
        try:
            with tables.output(target) as f:
                f.write(str(i) * 1000)
            return i
        except FileExistsError:
            return None

    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        winners = [i for i in pool.map(writer, range(24)) if i is not None]
    assert len(winners) == 1 and target.read_text() == str(winners[0]) * 1000


def test_interrupt_preserves_destination(tmp_path):
    with pytest.raises(KeyboardInterrupt):
        with tables.output(tmp_path / "file") as f:
            f.write("interrupted")
            raise KeyboardInterrupt()
    assert not (tmp_path / "file").exists()


def test_seeded_stats(tmp_path):
    rng = random.Random(614)
    for i in range(80):
        n = rng.randint(1, 200)
        s = "".join(rng.choices("ATGCRN", k=n))
        scores = rng.choices(range(43), k=n)
        raw = f"@x\n{s}\n+\n{''.join(chr(33 + v) for v in scores)}\n".encode()
        path = tmp_path / "random.fq.gz"
        path.write_bytes(gzip.compress(raw))
        result = reads.summarize(path)
        assert result["q30_fraction"] == pytest.approx(sum(v >= 30 for v in scores) / n, abs=1e-6)
        path.write_bytes(gzip.compress(raw)[: -rng.randint(1, 7)])
        with pytest.raises((EOFError, OSError)):
            reads.summarize(path)


def test_catalog_round_trip():
    root = parser()
    for item in automation.catalog(root)["tools"]:
        name = item["name"]
        schema = item["inputSchema"]
        values = {}
        for key in schema["required"]:
            spec = schema["properties"][key]
            values[key] = spec.get(
                "enum",
                ["sample" if spec["type"] == "string" else ["sample"] if spec["type"] == "array" else 1],
            )[0]
        assert automation.prepare(root, dict(command=name, arguments=values)).command == name


@pytest.mark.parametrize(
    "body",
    [
        "null",
        "{}",
        "[]",
        '{"command":"demo","command":"demo","arguments":{}}',
        '{"command":"request","arguments":{}}',
        '{"command":"audit","arguments":{}}',
        '{"command":"demo","arguments":{"output":42}}',
        '{"command":"download","arguments":{"manifest":"data","output":"out","execute":true}}',
        '{"command":"counts","arguments":{"pseudocount":NaN,"path":"x","output":"z"}}',
    ],
)
def test_bad_json_calls(tmp_path, capsys, body):
    p = tmp_path / "request"
    p.write_text(body)
    assert main(["request", str(p)]) == 2
    result = json.loads(capsys.readouterr().out)
    assert result["error"]["code"] == "invalid_arguments"


def test_batch_and_plan(tmp_path, capsys):
    dest = tmp_path / "new"
    calls = [
        dict(command="demo", arguments={"output": str(dest)}),
        dict(command="verify", arguments={"directory": str(dest)}),
        dict(command="inspect", arguments={"path": str(dest / "samples.csv")}),
    ]
    f = tmp_path / "job.json"
    f.write_text(json.dumps(calls))
    assert main(["request", str(f), "--plan"]) == 0 and not dest.exists()
    assert json.loads(capsys.readouterr().out)["result"]["items"][0]["result"]["plan_only"]
    assert main(["request", str(f), "--keep-going"]) == 1
    assert [r["ok"] for r in json.loads(capsys.readouterr().out)["error"]["items"]] == [
        True,
        False,
        True,
    ]


def test_broken_archive_read(tmp_path, monkeypatch):
    from hashlib import md5

    manifest = tmp_path / "a.csv"
    tables.write_rows(
        manifest,
        [
            dict(
                run_accession="SRR1",
                fastq_ftp="ftp.sra.ebi.ac.uk/vol1/fastq/SRR1/SRR1.fastq.gz",
                fastq_md5=md5(b"1234", usedforsecurity=False).hexdigest(),
                fastq_bytes=4,
            )
        ],
    )

    class Broken(io.BytesIO):
        def read(self, size):
            if self.tell():
                raise TimeoutError("timeout")
            return super().read(2)

    monkeypatch.setattr(archives.request, "urlopen", lambda *a, **k: Broken(b"1234"))
    with pytest.raises(TimeoutError):
        archives.download(manifest, tmp_path / "dest", True)
    assert not list((tmp_path / "dest").iterdir())
