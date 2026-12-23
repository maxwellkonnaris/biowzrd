import gzip
import pytest
from pathlib import Path

pytest.importorskip("fcntl")
from archive.microbiomecounts import python_meta as pm

def make_csv(tmp_path, header, rows, delim=","):
    f = tmp_path / "input_meta.csv"
    with f.open("w") as fh:
        fh.write(header + "\n")
        for row in rows:
            fh.write(delim.join(row) + "\n")
    return f

def make_fastq(tmp_path, name, sequences, qualities):
    fq = tmp_path / name
    with gzip.open(fq, "wt") as fh:
        for seq, qual in zip(sequences, qualities):
            fh.write("@id\n")
            fh.write(seq + "\n")
            fh.write("+\n")
            fh.write(qual + "\n")
    return fq

def test_validate_input_file(tmp_path):
    f = make_csv(tmp_path, "Bioproject,RunAccession,SequencingType", [])
    assert pm.validate_input_file(f) == ","

def test_build_validated_set(tmp_path):
    hdr = "Bioproject,RunAccession,SequencingType,Fastq1,Fastq2,Validated"
    rows = [
        ["BPX","RUN1","meta","","","1"],
        ["BPX","RUN2","meta","","","0"],
        ["BPY","RUN3","meta","","","1"]
    ]
    f = make_csv(tmp_path, hdr, rows)
    vs = pm.build_validated_set(f, ",")
    assert sorted(vs) == ["RUN1","RUN3"]

def test_validate_fastq_and_is_biological(tmp_path):
    seqs = ["TTTT","TTTT"]
    quals = ["IIII","IIII"]
    fq1 = make_fastq(tmp_path, "m1.fastq.gz", seqs, quals)
    assert pm.validate_fastq(fq1)
    assert not pm.is_biological_fastq(fq1)
    seqs2 = ["AAAAAAA","AAAAAA"]  # differing lengths
    quals2 = ["IIIIIII","IIIIII"]
    fq2 = make_fastq(tmp_path, "m2.fastq.gz", seqs2, quals2)
    assert pm.validate_fastq(fq2)
    assert pm.is_biological_fastq(fq2)

def test_validate_fastq_error(tmp_path):
    bad = tmp_path / "bad_meta.fastq.gz"
    bad.write_text("oops")
    assert not pm.validate_fastq(bad)


def test_pair_and_single_rank_estimates(tmp_path, monkeypatch):
    monkeypatch.setattr(pm, "OUTPUT_BASE", tmp_path)
    monkeypatch.setattr(pm, "update_checkpoint", lambda *args: None)
    for key in ("INPUT_FILE", "DELIM", "METAPHLAN_DB"):
        monkeypatch.setenv(key, "placeholder")
    commands = []

    def fake_run(cmd, **kwargs):
        commands.append(cmd)
        out = Path(cmd[cmd.index("-o") + 1])
        out.write_text("#123 reads processed\n#clade_name\tNCBI_tax_id\trelative_abundance\n"
                       "g__A\t1\t100\ng__A|s__B\t2\t25\ng__A|s__B|t__C\t3\t25\n"
                       "UNCLASSIFIED\t0\t75\n")

    monkeypatch.setattr(pm.subprocess, "run", fake_run)
    pm.process_sample("study", "id", "meta", "R1", "R2", "1", "0", "0", "0", "both", 1, 1)
    assert commands[0][1] == "R1,R2"
    assert commands[1][2:6] == ["-f", "R1", "-r", "R2"]
    result = (tmp_path / "study" / "id_MetaPhlAn_estimated_counts.txt").read_text()
    assert result.splitlines() == ["#clade\tabundance\testimated_counts", "g__A|s__B\t25.0\t30.75", "UNCLASSIFIED\t75.0\t92.25"]


def test_gtdb_two_column_species_profile(tmp_path):
    profile = tmp_path / "gtdb.tsv"
    profile.write_text("#clade_name\trelative_abundance\nUNCLASSIFIED\t20\n"
                       "d__A;g__B\t80\nd__A;g__B;s__C\t80\n")
    assert pm.rank_profile(profile) == (None, {"UNCLASSIFIED": 20, "d__A;g__B;s__C": 80})
