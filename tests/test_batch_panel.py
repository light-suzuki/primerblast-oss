"""Exercise the replay comparator without generating new primer designs."""
import contextlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from benchmarks import replay_batch_panel as replay


def test_database_preflight_detects_content_or_id_changes():
    signature = replay.signatures([b">a description", b"aa", b"cc"])
    assert signature == replay.signatures([b">a", b"AACC"])
    assert signature != replay.signatures([b">a", b"AACG"])
    assert signature != replay.signatures([b">b", b"AACC"])
    with pytest.raises(ValueError):
        replay.signatures([b">a", b"AA", b">a", b"CC"])


def line(identifier, final):
    return "\t".join([identifier] + ["field"] * 14 + [final])


def test_rows_ignore_internal_id_only():
    left = replay.canonical_rows(line("batch", "one") + "\n" + line("batch", "two"), "batch")
    right = replay.canonical_rows(line("single", "one") + "\n" + line("single", "two") + "\n", "single")
    assert left == right
    assert left != replay.canonical_rows(line("single", "two") + "\n" + line("single", "one"), "single")
    assert left != replay.canonical_rows(line("single", "one"), "single")
    with pytest.raises(ValueError):
        replay.canonical_rows(line("other", "one"), "batch")
    with pytest.raises(ValueError):
        replay.canonical_rows("single\tinvalid", "single")


@pytest.mark.parametrize("independent,changed,n_calls", [
    (False, False, 2), (True, False, 4), (False, True, 3),
])
def test_cached_parse_only_when_legacy_input_is_identical(monkeypatch, independent, changed, n_calls):
    panel = json.loads(replay.PANEL.read_text())
    row = panel["rows"][0]
    config = dict(panel, genome="unused", db="unused", threads=2, independent=independent)

    class Fixture:
        def read_session(self):
            return contextlib.nullcontext()

    monkeypatch.setattr(replay, "Genome", lambda _: Fixture())
    monkeypatch.setattr(replay.spec, "_detect_blastn", lambda _: "unused")
    monkeypatch.setattr(replay.spec, "_run_blast_batch", lambda *_: (
        line("PBO00000000", "first") + "\n" + line("PBO00000001", "second"),
        {"PBO00000000": "F", "PBO00000001": "R"}))
    calls = []

    def single(sequence, *_):
        if sequence == row["forward"]:
            return line("primer", "first")
        return line("primer", "different" if changed else "second")

    def parser(sequence, name, output, *_):
        calls.append(name)
        return [], replay.spec.PrimerHitStats(name, 1, 0, int("different" in output), False, False)

    monkeypatch.setattr(replay.spec, "_run_blast", single)
    monkeypatch.setattr(replay.spec, "_priming_sites_from_output", parser)
    result = replay.evaluate((1, row, config))
    assert len(calls) == n_calls
    assert result["identical_primer_inputs"] == (1 if changed else 2)
    assert result["sites_metadata_equal"] == result["pair_result_equal"] == (not changed)
    assert not result["saved_oss_equal"]
