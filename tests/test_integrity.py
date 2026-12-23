import bz2
import gzip

import pytest

from biowzrd import reads, tables


@pytest.mark.parametrize(
    "header,plus,seq",
    [("@x", "+wrong", "AA"), ("@x", "+", "99"), ("@x/1 2:N:0:1", "+", "AA"), ("@ x", "+", "AA")],
)
def test_invalid_record(tmp_path, header, plus, seq):
    path = tmp_path / "reads.fq"
    path.write_text(f"{header}\n{seq}\n{plus}\nII\n")
    with pytest.raises(ValueError):
        reads.summarize(path)


def test_illumina_mates(tmp_path):
    left, right = tmp_path / "left.fq", tmp_path / "right.fq"
    for p in [left, right]:
        p.write_text("@x 1:N:0:ACT\nAC\n+\nII\n")
    with pytest.raises(ValueError, match="Mate"):
        reads.summarize(left, right)
    right.write_text("@x 2:N:0:ACT\nAC\n+\nII\n")
    assert reads.summarize(left, right)["reads"] == 2


@pytest.mark.parametrize("suffix,opener", [(".tsv.gz", gzip.open), (".tsv.bz2", bz2.open)])
def test_table_roundtrip(tmp_path, suffix, opener):
    p = tmp_path / ("result" + suffix)
    records = [{"A": "001", "B": "a,b"}]
    tables.write_rows(p, records)
    with opener(p, "rt") as f:
        assert f.readline() == "A\tB\n"
    assert list(tables.rows(p)) == records


def test_schema_drift(tmp_path):
    p = tmp_path / "result.csv"
    with pytest.raises(ValueError):
        tables.write_rows(p, [{"A": 1, "B": 2}, {"A": 2}])
    assert not p.exists()
