import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from benchmarks import compare_saved_panel as saved


def test_frozen_disagreements_distinguish_multiplicity_from_membership():
    panel = json.loads(saved.PANEL.read_text())
    rows = saved.audit_panel(panel)
    assert len(rows) == len(panel["rows"]) - panel["coord_match"] == 9
    assert [r["panel_row"] for r in rows if not r["oss_only"]] == [6, 9, 13, 39]
    assert [r["panel_row"] for r in rows if not r["ps2_only"]] == [25, 27]
    assert [r["panel_row"] for r in rows if r["oss_repeated"]] == [9, 34]
    assert [r["panel_row"] for r in rows if r["same_length_exclusive_pairs"]] == [15]
    assert [sum(r[k] for r in rows) for k in (
        "shared", "oss_only", "ps2_only", "oss_repeated", "ps2_repeated",
        "exclusive_overlap_pairs", "same_length_exclusive_pairs")] == [39, 18, 27, 2, 0, 0, 6]
    assert all("ps2_only_endpoint_pairs" not in row for row in rows)


def test_invalid_span_and_inconsistent_flag_fail():
    with pytest.raises(ValueError):
        saved.products([[5, "example:1-4"]])
    panel = json.loads(saved.PANEL.read_text())
    panel["rows"][0]["coord_match"] = False
    with pytest.raises(ValueError):
        saved.audit_panel(panel)


def test_furthest_stage_across_multiple_alignments():
    audit = saved.EndpointTrace(None, [], None)
    key = ("subject", "-", 1)
    assert audit.status(key) == "no_window"
    for stage, reason in [("window", "no_exact_endpoint"), ("fit", "terminal_mismatch"),
                          ("terminal", "mismatch_limits"), ("accepted", "thermo"),
                          ("kept", "kept")]:
        audit.stages[key].add(stage)
        assert audit.status(key) == reason
