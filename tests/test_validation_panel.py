"""Synthetic record fixtures only; no biological observations."""
import copy
import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from benchmarks.validation_analysis import (
    compute_metrics, format_summary, load_manifest, main, reconcile, verify_immutability,
)
from benchmarks.validation_bands import GAP, METHOD, compare
from benchmarks.validation_manifest import freeze

PANEL = Path(__file__).resolve().parents[1] / "validation_panel"
EXAMPLE = PANEL / "manifest.example.json"


def draft(n=1):
    # Sentinel values for schema tests, not operating conditions.
    assay = {
        "category": "unique_locus", "variant_class": "none",
        "primers": {"forward": "AAAA", "reverse": "TTTT"},
        "prediction": {
            "expected_band_sizes": [200], "expected_off_target_sizes": [],
            "search_completeness": "complete", "specific": True,
            "rank": "A", "risk_score": 90, "risk_level": "low",
        },
        "protocol": {
            "ladder": "fixture", "replicates_planned": 2, "min_visible_bp": 50,
            "annealing_temperature_c": 1, "magnesium_mm": 1, "cycles": 1, "gel_percent": 1,
        },
    }
    return {
        "schema_version": "1.1", "panel_version": "fixture",
        "provenance": {
            "package_version": "test", "git_revision": "test", "reference_id": "fixture",
            "specificity_parameters": {"profile": "test"},
            "model_versions": dict.fromkeys(("gel", "specificity", "risk", "restriction"), "test"),
        },
        "matching": {"method": METHOD, "min_log10_gap": GAP},
        "assays": [dict(copy.deepcopy(assay), assay_id="S%d" % i) for i in range(n)],
    }


def observe(assay, bands, status="confirmed", **extra):
    assay["observed"] = dict(
        status=status, band_count=len(bands), band_sizes=bands,
        replicate_agreement=True, replicates_completed=2, **extra)


def test_matches_are_band_specific_and_scoreability_is_separate():
    panel = draft(3)
    for assay, off in zip(panel["assays"], ([800], [800], [205])):
        assay["prediction"].update(expected_off_target_sizes=off, specific=False)
    snapshot = freeze(panel)
    first, second, third = snapshot["assays"]
    observe(first, [200, 250], "extra_bands")
    observe(second, [200, 810], "extra_bands")
    observe(third, [200])
    records = reconcile(snapshot)
    miss, separated, mixed = [r["bands"] for r in records]
    assert miss["unmatched"] == [250] and miss["matched_off"] == 0
    assert miss["events"][1]["observed"] is None and not miss["scoreable"]
    assert separated["matched_off"] == 1 and separated["scoreable"]
    assert not separated["clean"]
    assert mixed["mixed_origin"] and mixed["clean"] and not mixed["scoreable"]
    assert mixed["co_migrating"] == [[200, 205]] and mixed["resolvable_off"] == 0
    assert records[2]["specific"] is False and records[2]["predicted_product_count"] == 2
    rates = compute_metrics(records)["rates"]
    for name in ("predicted_off_band_recall", "predicted_off_band_unobserved",
                 "observed_extra_band_explained", "observed_extra_band_unmatched"):
        assert rates[name]["k"] == 1 and rates[name]["n"] == 2
    assert rates["gel_scoreable_pattern"]["rate"] == 1/3
    assert rates["observed_extra_band"]["rate"] == 2/3
    assert rates["single_band_given_specific"]["rate"] is None


def test_multiplicity_visibility_and_ambiguous_assignment():
    result = compare([200], [10, 800, 800], [200, 800, 805], 50)
    assert result["below_visibility"] == [[10, "background"]]
    assert result["matched_off"] == result["resolvable_off"] == 1
    assert result["ambiguous_match"] and result["unmatched"] == [805]
    assert not result["scoreable"]
    assert compare([20], [], [], 50)["intended_recovered"] is None
    result = compare([200], [230], [215], 50)
    assert result["ambiguous_match"] and not result["scoreable"]
    with pytest.raises(ValueError, match="visibility"):
        compare([50], [], [49], 50)


def test_extra_presence_is_one_call_per_assay_independent_of_size_match():
    panel = draft(5)
    for assay, sizes in zip(panel["assays"], ([800, 900], [800], [], [800], [30])):
        assay["prediction"].update(expected_off_target_sizes=sizes, specific=not sizes)
    snapshot = freeze(panel)
    a, b, c, d, e = snapshot["assays"]
    observe(a, [200, 250, 300], "extra_bands")
    observe(b, [200, 800], "extra_bands")
    observe(c, [200, 350], "unexpected_sizes")
    observe(d, [200])
    observe(e, [200])
    records = reconcile(snapshot)
    assert [r["visible_extra_call"] for r in records] == ["TP", "TP", "FN", "FP", "TN"]
    assert all(r["visible_extra_omission"] is None for r in records)
    metrics = compute_metrics(records)
    assert metrics["visible_extra_counts"] == {"TP": 2, "FN": 1, "FP": 1, "TN": 1}
    rates = metrics["rates"]
    sensitivity = rates["assay_visible_extra_sensitivity"]
    assert (sensitivity["k"], sensitivity["n"]) == (2, 3)
    assert sensitivity["ci95"] == pytest.approx([0.20766, 0.93851], abs=1e-5)
    fpr = rates["assay_visible_extra_false_positive_rate"]
    assert (fpr["k"], fpr["n"]) == (1, 2)
    assert fpr["ci95"] == pytest.approx([0.09453, 0.90547], abs=1e-5)
    assert rates["predicted_off_band_recall"]["rate"] == 1/4
    assert rates["observed_extra_band_unmatched"]["rate"] == 3/4


@pytest.mark.parametrize("status,bands,changes,reason", [
    ("pending", [], {}, "pending"),
    ("excluded", [], {}, "excluded"),
    ("failed_amplification", [], {}, "failed_amplification"),
    ("weak_amplification", [200], {}, "weak_amplification"),
    ("confirmed", [200], {"specific": None}, "indeterminate_prediction"),
    ("confirmed", [200], {"rank": "I"}, "indeterminate_prediction"),
    ("confirmed", [200], {"search_completeness": "unknown"}, "incomplete_or_unknown_search"),
    ("confirmed", [200], {"expected_band_sizes": [200, 30]}, "hidden_intended"),
    ("unexpected_sizes", [300], {}, "no_recovered_intended_pattern"),
    ("unexpected_sizes", [200], {"expected_band_sizes": []}, "no_recovered_intended_pattern"),
    ("confirmed", [200], {"expected_off_target_sizes": [205]}, "mixed_origin"),
    ("extra_bands", [200, 205], {}, "ambiguous_assignment"),
])
def test_extra_presence_omissions_are_never_negatives(status, bands, changes, reason):
    panel = draft()
    panel["assays"][0]["prediction"].update(changes)
    snapshot = freeze(panel)
    assay = snapshot["assays"][0]
    if status == "excluded":
        assay["observed"] = {"status": status, "exclusion_reason": "fixture"}
    elif status != "pending":
        observe(assay, bands, status)
    records = reconcile(snapshot)
    assert records[0]["visible_extra_call"] is None
    assert records[0]["visible_extra_omission"] == reason
    rates = compute_metrics(records)["rates"]
    for key in ("assay_visible_extra_sensitivity", "assay_visible_extra_false_positive_rate"):
        assert rates[key] == {"k": 0, "n": 0, "rate": None, "ci95": None}


def test_ambiguous_assignment_does_not_inflate_event_metrics():
    panel = draft()
    panel["assays"][0]["prediction"].update(expected_off_target_sizes=[175], specific=False)
    snapshot = freeze(panel)
    observe(snapshot["assays"][0], [185])
    rates = compute_metrics(reconcile(snapshot))["rates"]
    assert rates["ambiguous_band_assignment"]["rate"] == 1
    assert rates["predicted_off_band_recall"]["n"] == 0
    assert rates["observed_extra_band_explained"]["n"] == 0
    assert rates["gel_scoreable_pattern"]["rate"] == 0


@pytest.mark.parametrize("category", ["caps_marker", "dcaps_marker"])
@pytest.mark.parametrize("background,distinct", [([800], True), ([200], False)])
def test_digest_patterns_include_background_and_hide_small_fragments(category, background, distinct):
    panel = draft()
    assay = panel["assays"][0]
    assay["category"] = category
    assay["prediction"]["caps"] = {
        "enzyme": "fixture", "fragments_a": [200], "fragments_b": [180, 20],
        "background_sizes": background,
    }
    snapshot = freeze(panel)
    observe(snapshot["assays"][0], [200], caps_concordant=True, digest_bands={
        "AA": sorted(set([200] + background)),
        "AB": sorted(set([200, 180] + background)),
        "BB": [155] + background,
    })
    records = reconcile(snapshot)
    digest = records[0]["digest"]
    assert digest["distinguishable"] is distinct
    assert digest["lanes"]["AB"]["below_visibility"] == [[20, "intended"]]
    assert digest["lanes"]["AB"]["scoreable"] is distinct
    assert digest["lanes"]["BB"]["concordant"] is False
    rates = compute_metrics(records)["rates"]
    assert rates["digest_pattern_concordance"]["rate"] == 2/3
    assert rates["digest_scoreable_pattern"]["rate"] == (2/3 if distinct else 0)
    snapshot["assays"][0]["observed"].pop("digest_bands")
    assert compute_metrics(reconcile(snapshot))["rates"]["digest_pattern_concordance"]["n"] == 0


def test_failure_exclusion_strata_and_uncertainty():
    panel = draft(5)
    panel["assays"][1]["prediction"].update(rank="I", risk_level="high", specific=None)
    panel["assays"][1].update(category="repeat", variant_class="indel")
    snapshot = freeze(panel)
    a, b, c, d, _ = snapshot["assays"]
    observe(a, [200])
    observe(b, [], "failed_amplification")
    observe(c, [200])
    d["observed"] = {"status": "excluded", "exclusion_reason": "QC"}
    metrics = compute_metrics(reconcile(snapshot))
    assert metrics["n_pending"] == 1 and metrics["n_assessed"] == 3
    assert metrics["exclusions"] == [{"assay_id": "S3", "reason": "QC"}]
    rates = metrics["rates"]
    assert rates["amplification_failure"]["rate"] == 1/3
    assert rates["amplification_failure"]["ci95"] == pytest.approx([0.06149, 0.79234], abs=1e-5)
    assert rates["single_band_given_specific"]["n"] == 2
    assert rates["confirmed / rank A"]["rate"] == 1
    for label in ("rank I", "category repeat", "risk_level high", "variant_class indel"):
        assert rates["confirmed / " + label]["rate"] == 0
    assert rates["confirmed / rank B"]["ci95"] is None
    assert "failed_amplification" in format_summary(metrics)
    d["observed"]["exclusion_reason"] = " "
    with pytest.raises(ValueError, match="exclusion_reason"):
        reconcile(snapshot)


@pytest.mark.parametrize("field,value", [
    ("replicates_completed", 1), ("replicate_agreement", False),
    ("band_count", 0), ("band_sizes", [0]), ("status", "failed_amplification"),
])
def test_invalid_assessments_block_aggregation(field, value):
    snapshot = freeze(draft())
    assay = snapshot["assays"][0]
    observe(assay, [200])
    assay["observed"][field] = value
    with pytest.raises(ValueError):
        reconcile(snapshot)


@pytest.mark.parametrize("path", [
    "assays.0.prediction.rank", "assays.0.prediction.expected_off_target_sizes",
    "assays.0.prediction.search_completeness", "assays.0.prediction.caps.fragments_a",
    "assays.0.primers.forward", "assays.0.protocol.min_visible_bp",
    "provenance.reference_id", "provenance.specificity_parameters.profile",
    "provenance.model_versions.risk", "matching.method", "assays.0.prediction_sha256",
])
def test_snapshot_integrity(path):
    panel = draft()
    panel["assays"][0]["prediction"]["caps"] = {
        "enzyme": "test", "fragments_a": [200], "fragments_b": [100], "background_sizes": []}
    frozen = freeze(panel)
    snapshot = json.loads(json.dumps(frozen, sort_keys=True))
    observe(snapshot["assays"][0], [200])
    assert verify_immutability(snapshot) == []
    obj = snapshot
    *keys, key = path.split(".")
    for part in keys:
        obj = obj[int(part)] if isinstance(obj, list) else obj[part]
    obj[key] = "changed"
    with pytest.raises(ValueError, match="INTEGRITY"):
        reconcile(snapshot)


def test_freeze_rejects_rewrites_outcomes_and_bad_metadata():
    panel = draft()
    with pytest.raises(ValueError, match="already frozen"):
        freeze(freeze(panel))
    observe(panel["assays"][0], [200])
    with pytest.raises(ValueError, match="pending"):
        freeze(panel)
    panel["assays"][0].pop("observed")
    panel["assays"][0]["protocol"]["ladder"] = ""
    with pytest.raises(ValueError, match="ladder"):
        freeze(panel)


def test_missing_snapshot_or_deleted_assay_blocks_reports():
    snapshot = freeze(draft(2))
    snapshot["assays"].pop()
    with pytest.raises(ValueError, match="INTEGRITY"):
        reconcile(snapshot)
    snapshot["assays"].clear()
    with pytest.raises(ValueError, match="nonempty"):
        reconcile(snapshot)
    with pytest.raises(ValueError, match="INTEGRITY"):
        reconcile(draft())


def test_cli_integrity_before_reports(tmp_path, capsys):
    source = tmp_path / "input.json"
    snapshot = tmp_path / "snapshot.json"
    output = tmp_path / "report.csv"
    source.write_text(json.dumps(draft()))
    assert main(["--manifest", str(source), "--freeze", str(snapshot)]) == 0
    assert main(["--manifest", str(source), "--freeze", str(snapshot)]) != 0
    panel = load_manifest(snapshot)
    observe(panel["assays"][0], [200])
    snapshot.write_text(json.dumps(panel))
    assert main(["--manifest", str(snapshot), "--csv", str(output)]) == 0
    with output.open() as fh:
        row = next(csv.DictReader(fh))
        assert json.loads(row["bands"])["intended_recovered"] is True
    panel["assays"][0]["prediction"]["rank"] = "D"
    snapshot.write_text(json.dumps(panel))
    bad = tmp_path / "invalid.md"
    assert main(["--manifest", str(snapshot), "--markdown", str(bad)]) == 2
    assert "INTEGRITY" in capsys.readouterr().err and not bad.exists()


def test_example_report_and_legacy_hash(tmp_path):
    md = tmp_path / "result.md"
    assert main(["--manifest", str(EXAMPLE), "--markdown", str(md)]) == 0
    report = md.read_text(encoding="utf-8")
    assert report == (PANEL / "RESULTS.md").read_text(encoding="utf-8")
    assert "assays: 8 total, 0 assessed" in report and "EXCLUDED: VP-008" in report
    panel = load_manifest(EXAMPLE)
    assert not verify_immutability(panel)
    observe(panel["assays"][0], [200])
    with pytest.raises(ValueError, match="legacy"):
        reconcile(panel)
    panel["assays"][0]["primers"]["forward"] = "C"
    assert "sequence_sha256" in verify_immutability(panel)[0]
    md.write_text('{"schema_version":"9.9","assays":[]}')
    with pytest.raises(ValueError, match="schema_version"):
        load_manifest(md)
