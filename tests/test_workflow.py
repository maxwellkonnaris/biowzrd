import gzip
import json
import math
from itertools import combinations

import pytest

from biowzrd import automation, cli, importers, reports, tables, workflow


def read(path):
    return list(tables.rows(path))


def test_demo_integrated(tmp_path):
    out = tmp_path / "result"
    summary = workflow.analyze(out, demo=True, hash_inputs=True)["summary"]
    assert summary["reads"] == 16 and summary["counts"] == 783 and summary["bases"] == 1600
    assert summary["global_p"] == pytest.approx(2 / 70)
    assert reports.verify(out)["verified"] >= 30
    assert all(len(r["sha256"]) == 64 for r in read(out / "files.tsv"))
    assert len(read(out / "distances.tsv")) == 28
    assert len(read(out / "joined.tsv")) == 8
    assert read(out / "global_test.tsv")[0]["assignments"] == "70"
    with pytest.raises(FileExistsError):
        workflow.analyze(out, demo=True)
    with (out / "example-counts.tsv").open("a") as f:
        f.write("changed")
    with pytest.raises(ValueError, match="changed"):
        reports.verify(out)


def test_pairing_and_rng(tmp_path):
    counts, metadata, _ = workflow.example(tmp_path)
    args = dict(
        counts=counts,
        metadata=metadata,
        group="Group",
        case="A",
        control="B",
        pair="Pair",
        pseudocount=0.5,
    )
    workflow.analyze(tmp_path / "paired", **args)
    g = read(tmp_path / "paired/global_test.tsv")[0]
    assert g["assignments"] == "16" and g["design"] == "paired"
    assert float(g["p"]) == pytest.approx(2 / 16)
    for i in range(2):
        workflow.analyze(tmp_path / str(i), permutations=7, **args)
    assert read(tmp_path / "0/contrast.tsv") == read(tmp_path / "1/contrast.tsv")
    assert min(float(row["p"]) for row in read(tmp_path / "0/contrast.tsv")) >= 1 / 8
    bad = tmp_path / "bad.tsv"
    bad.write_text(metadata.read_text().replace("S08\tB\t4", "S08\tB\t1"))
    with pytest.raises(ValueError, match="pair"):
        workflow.analyze(tmp_path / "bad", **{**args, "metadata": bad})
    assert (tmp_path / "bad/INCOMPLETE").exists()


@pytest.mark.parametrize("k", [2, 3, 4])
def test_unbalanced_exact(k):
    values = [-4.0, -2.0, -1.0, 3.0, 4.0, 9.0, 13.0]
    ids = list("abcdefg")
    result, global_test, _ = workflow.compare(
        ["a", "b"],
        ids,
        [[v, -v] for v in values],
        {s: "x" if i < k else "y" for i, s in enumerate(ids)},
        "x",
        "y",
        None,
        999,
        123,
    )

    def difference(subset):
        other = set(values) - set(subset)
        return sum(subset) / k - sum(other) / len(other)

    observed = difference(values[:k])
    p = sum(abs(difference(s)) >= abs(observed) - 1e-10 for s in combinations(values, k)) / math.comb(
        7, k
    )
    assert result[0]["delta_clr"] == pytest.approx(observed)
    assert result[0]["p"] == result[1]["q_bh"] == global_test["p"] == p


@pytest.mark.parametrize(
    "bad",
    [
        {"case": "B"},
        {"pair": "Pair"},
        {"case": "B", "control": "B", "group": "Group", "pseudocount": 0.5},
        {"case": "B", "control": "Z", "group": "Group", "pseudocount": 0.5},
        {"group": "Group", "case": "B", "control": "A", "pseudocount": 0},
        {"group": "Group", "case": "B", "control": "A", "pseudocount": 0.5, "pair": "Sample"},
        {"group": "Group", "case": "B", "control": "A", "pseudocount": 0.5, "permutations": 100001},
        {"demo": True},
        {"pseudocount": float("inf")},
        {"min_samples": 9},
    ],
)
def test_invalid_design(tmp_path, bad):
    counts, metadata, _ = workflow.example(tmp_path)
    with pytest.raises(ValueError):
        workflow.analyze(tmp_path / "result", counts, metadata, **bad)
    assert not (tmp_path / "result/COMPLETE").exists()


def test_mismatch_without_group(tmp_path):
    counts, metadata, _ = workflow.example(tmp_path)
    changed = tmp_path / "other.tsv"
    changed.write_text(metadata.read_text().replace("S01", "other"))
    with pytest.raises(ValueError, match="match"):
        workflow.analyze(tmp_path / "analysis", counts, changed)
    with pytest.raises(ValueError, match="match"):
        workflow.analyze(tmp_path / "other", None, changed, tmp_path)


def test_cli_and_catalog(tmp_path, capsys):
    toolset = automation.catalog(cli.parser())["tools"]
    assert not {"request", "workbench", "schema"} & {t["name"] for t in toolset}
    for tool in toolset:
        if tool["writes"]:
            assert tool["inputSchema"]["properties"]["output"]["format"] == "path"
    out = tmp_path / "example"
    job = tmp_path / "job.json"
    job.write_text(json.dumps({"command": "analyze", "arguments": {"demo": True, "output": str(out)}}))
    assert cli.main(["request", str(job)]) == 0
    assert json.loads(capsys.readouterr().out)["result"]["items"][0]["result"]["summary"]["samples"] == 8
    assert cli.main(["--json", "analyze", "--demo", "-o", str(out)]) == 1
    assert json.loads(capsys.readouterr().out)["error"]["code"] == "output_exists"


def test_import_featurecounts(tmp_path):
    path = tmp_path / "counts.txt.gz"
    hdr = "# Program\nGeneid\tChr\tStart\tEnd\tStrand\tLength\ta.bam\tb.bam\n"
    line = "G1\t1\t1\t8\t+\t8\t12\t3\n"
    path.write_bytes(gzip.compress((hdr + line).encode()))
    out = tmp_path / "out.csv"
    assert importers.featurecounts(path, out)["rows"] == 1
    assert read(out) == [dict(feature="G1", **{"a.bam": "12", "b.bam": "3"})]
    for i, data in enumerate([line, hdr + line * 2, hdr + line.replace("12", "1.2")]):
        bad = tmp_path / f"bad-{i}"
        bad.write_text(data)
        with pytest.raises(ValueError):
            importers.featurecounts(bad, tmp_path / "new.tsv")
        assert not (tmp_path / "new.tsv").exists()


def tenx(tmp_path, entries):
    (tmp_path / "features.tsv").write_text("f1\tfirst\nf2\tsecond\n")
    (tmp_path / "barcodes.tsv.gz").write_bytes(gzip.compress(b"a\nb\nc\n"))
    (tmp_path / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n% test\n2 3 3\n" + entries
    )
    (tmp_path / "meta.csv").write_text("Barcode,Sample\nb,X\na,X\nc,Y\n")


def test_sparse_to_pseudobulk(tmp_path):
    tenx(tmp_path, "1 1 3\n2 1 5\n1 2 4\n")
    out = tmp_path / "out"
    summary = importers.cells(tmp_path, out, tmp_path / "meta.csv")["summary"]
    assert summary == dict(counts=12, barcodes=3, features=2, empty=1, samples=2)
    assert read(out / "pseudobulk.tsv") == [
        dict(feature="f1", X="7", Y="0"),
        dict(feature="f2", X="5", Y="0"),
    ]
    assert reports.verify(out)["verified"] == 5


@pytest.mark.parametrize(
    "entries",
    [
        "1 1 5\n",
        "1 1 2\n1 1 7\n1 3 4\n",
        "3 1 2\n",
        "1 0 8\n",
        "2 1 -1\n",
        "1 2 3\n1 1 2\n1 3 4\n",
        "a b\n",
        "1 1 0\n",
    ],
)
def test_invalid_sparse(tmp_path, entries):
    tenx(tmp_path, entries)
    with pytest.raises(ValueError):
        importers.cells(tmp_path, tmp_path / "result")


def test_enrich(tmp_path):
    a, b, c = [tmp_path / s for s in "abc"]
    a.write_text("A\nB\n")
    b.write_text("A\nB\nC\nD\nE\n")
    c.write_text("first\tinfo\tA\tB\toutside\nsecond\tinfo\tD\tE\nempty\tinfo\tother\n")
    summary = importers.enrich(a, b, c, tmp_path / "out")["summary"]
    assert summary["empty_sets"] == 1
    terms = read(tmp_path / "out/terms.tsv")
    assert float(terms[0]["p"]) == pytest.approx(0.1)
    assert float(terms[0]["q_bh"]) == pytest.approx(0.2)
    assert float(terms[1]["p"]) == 1
    with pytest.raises(ValueError, match="subset"):
        importers.enrich(b, a, c, tmp_path / "bad")


def test_exact_tail_reference():
    for n in range(2, 15):
        for k in range(1, n + 1):
            for m in range(1, n):
                for x in range(min(k, m) + 1):
                    expected = sum(
                        math.comb(k, j) * math.comb(n - k, m - j) for j in range(x, min(k, m) + 1)
                    ) / math.comb(n, m)
                    assert importers.tail(n, k, m, x) == pytest.approx(expected, abs=1e-12)


def test_redirected_catalog_is_portable(capsys):
    assert cli.main(["schema"]) == 0
    text = capsys.readouterr().out
    assert text.isascii()
    assert json.loads(text) == automation.catalog(cli.parser())
