"""Path handling for local BLAST+ tools. All sequences here are synthetic."""
import json
import shutil
from pathlib import Path

import pytest

from primerblast_oss import sequence_tools, specificity, tools
from primerblast_oss.parallel_blast import blast_blocks


def test_quote_only_single_database_prefix(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert tools._blast_db_arg("db") == "db"
    for expr in ('"my db"', '"a b" "c d"', 'db1 "my db"'):
        assert tools._blast_db_arg(expr) == expr
    Path("db1.nin").touch()
    Path("db2.nal").touch()
    assert tools._blast_db_arg("db1 db2") == "db1 db2"
    Path("db1 db2.nin").touch()
    assert tools._blast_db_arg("db1 db2") == '"db1 db2"'
    other = tmp_path / "catalog"
    other.mkdir()
    monkeypatch.setenv("BLASTDB", str(other))
    (other / "db3.nin").touch()
    assert tools._blast_db_arg("db1 db3") == "db1 db3"
    (other / "db1 db3.nin").touch()
    assert tools._blast_db_arg("db1 db3") == '"db1 db3"'


def test_spaced_prefix_never_mixes_index_versions(tmp_path):
    prefix = str(tmp_path / "example db")
    existing = Path(prefix + ".ndb")
    existing.write_bytes(b"existing")
    with pytest.raises(RuntimeError, match="new output prefix"):
        tools.make_blastdb("unused.fa", out=prefix, makeblastdb_bin="unused")
    assert existing.read_bytes() == b"existing"


@pytest.mark.skipif(not all(shutil.which(tool) for tool in ("blastn", "blastdbcmd", "makeblastdb")),
                    reason="requires local BLAST+ executables")
@pytest.mark.parametrize("directory,basename", [
    ("data", "reference.v1"), ("with spaces", "reference"), ("with spaces", "my reference"),
])
def test_build_search_and_extract_local_db(tmp_path, monkeypatch, directory, basename):
    monkeypatch.setenv("BLAST_USAGE_REPORT", "false")
    monkeypatch.chdir(tmp_path)
    folder = Path(directory)
    folder.mkdir()
    primer = "ACGTTGCAAGTCCGATCGTA"
    sequence = primer + "GATTACA" * 4 + "CGTAAGCTAGCATACGGTCA"
    fasta = folder / "my input.fa"
    fasta.write_text(">example\n" + sequence + "\n", encoding="ascii")
    db = str(folder / basename)
    assert tools.make_blastdb(str(fasta), out=db) == db
    assert not list(folder.glob("db.tmp.*"))
    metadata = Path(db + ".njs")
    if metadata.exists():
        info = json.loads(metadata.read_text(encoding="utf-8"))
        assert info["dbname"] == basename
        assert all((folder / name).is_file() for name in info["files"])

    params = specificity.SpecParams(num_threads=2)
    found, stats = specificity.priming_sites_with_stats(primer, "P", db, params, "blastn")
    assert stats.priming_sites and any(s.end5 == 1 and s.end3 == len(primer) for s in found)
    primers = {"P": primer, "duplicate": primer}
    _, batch_stats = specificity.screen_primers_with_stats(primers, db, params, "blastn")
    assert batch_stats["P"] == stats
    # Exercise just the parallel BLAST workers. No GPUBLAST process is launched.
    workers = params.with_cuda_realign(blast_processes=2)
    with blast_blocks(primers, db, workers, "blastn", 0) as blocks:
        assert {name for name, rows in blocks if rows} == set(primers)
    search = sequence_tools.nucleotide_search([("test", primer)], [db], task="blastn-short",
                                              num_threads=1)
    assert search["results"][0]["db"] == db
    assert search["results"][0]["hits"][0]["sseqid"] == "example"
    product = {"subject": "example", "start": 2, "end": 12, "size": 11}
    sequence_tools.product_sequence(product, db)
    assert product.get("sequence") == sequence[1:12], product.get("sequence_error")
