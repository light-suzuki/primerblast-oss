"""Bound raw BLAST output per invocation without changing primer evidence."""
import shutil
import subprocess
from types import SimpleNamespace

import pytest

from primerblast_oss import specificity as spec
from primerblast_oss.errors import BlastError, CancelledError

SEQ = "CTGACCGTATGTACGTCCTA"
POOL = dict.fromkeys(["x", "x y", "x/z", "other", "last"], SEQ)


def fake_blast(monkeypatch, fail_on=None):
    calls = []

    def run(cmd, input, **kwargs):
        ids = [line[1:] for line in input.decode().splitlines() if line.startswith(">")]
        calls.append(ids)
        if len(calls) == fail_on:
            return SimpleNamespace(returncode=1, stdout=b"", stderr=b"batch failed")
        assert cmd[cmd.index("-max_target_seqs") + 1] == "2"
        rows = []
        for name in reversed(ids):
            if name.endswith("04"):
                continue
            for subject in ("a", "b", "a"):
                rows.append("\t".join([
                    name, subject, "100", "20", "0", "0", "1", "20",
                    "1", "20", "1e-6", "40", "plus", SEQ, SEQ, "20"]))
            if name.endswith("03"):
                rows.append(name + "\tbad-row")
        return SimpleNamespace(returncode=0, stdout="\n".join(rows).encode(), stderr=b"")

    monkeypatch.setattr(spec.subprocess, "run", run)
    return calls


def screen(**opts):
    return spec.screen_primers_with_stats(
        POOL, "db", spec.SpecParams(max_target_seqs=2, high_copy_hit_threshold=3),
        "blastn", **opts)


def test_chunked_order_limits_and_malformed_rows(monkeypatch):
    calls = fake_blast(monkeypatch)
    expected = screen()
    assert len(calls) == 1
    sites, stats = screen(batch_size=2)
    assert (sites, stats) == expected
    assert list(stats) == list(POOL)
    assert [len(pool) for pool in calls[1:]] == [2, 2, 1]
    assert sum(calls[1:], []) == calls[0]
    assert stats["x"].at_target_limit and stats["x"].high_copy
    assert stats["other"].malformed_rows == 1
    assert stats["last"].raw_blast_hits == 0


@pytest.mark.parametrize("invalid", [0, -1, 1.5, True])
def test_invalid_size_never_starts_blast(monkeypatch, invalid):
    calls = fake_blast(monkeypatch)
    with pytest.raises(ValueError, match="batch_size"):
        screen(batch_size=invalid)
    assert calls == []


def test_error_and_cancellation_do_not_return_partial_evidence(monkeypatch):
    calls = fake_blast(monkeypatch, fail_on=2)
    with pytest.raises(BlastError, match="batch failed"):
        screen(batch_size=2)
    assert len(calls) == 2
    calls.clear()
    with pytest.raises(CancelledError):
        screen(batch_size=2, cancel_check=lambda: bool(calls))
    assert len(calls) == 1


@pytest.mark.skipif(not (shutil.which("blastn") and shutil.which("makeblastdb")),
                    reason="requires BLAST+")
def test_chunked_real_blast_products(tmp_path):
    ref = tmp_path / "reference.fa"
    ref.write_text(">synthetic\n" + SEQ + "G" * 40 + "TGTCAACACTTACCGCGATT\n")
    db = str(tmp_path / "db")
    subprocess.run(["makeblastdb", "-in", str(ref), "-dbtype", "nucl", "-out", db],
                   capture_output=True, check=True)
    primers = {"forward": SEQ, "reverse": "AATCGCGGTAAGTGTTGACA", "copy": SEQ}
    sp = spec.SpecParams(num_threads=1)
    expected = spec.in_silico_pcr(primers, db, sp)
    assert expected["n_products"] >= 1
    assert spec.in_silico_pcr(primers, db, sp, batch_size=1) == expected
