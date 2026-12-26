"""Validation-panel input checks and deterministic prediction snapshots."""
from __future__ import annotations

import copy
import hashlib
import json
import math

from benchmarks.validation_bands import GAP, METHOD, digest_patterns, sizes

ASSESSED_STATUSES = (
    "confirmed", "weak_amplification", "failed_amplification",
    "extra_bands", "unexpected_sizes",
)
RANK_ORDER = ["A", "B", "C", "D", "I"]
RISK_ORDER = ["low", "medium", "high"]


def load_manifest(path):
    with open(path, encoding="utf-8") as fh:
        manifest = json.load(fh)
    if not isinstance(manifest, dict) or not isinstance(manifest.get("assays"), list):
        raise ValueError("expected an assays list")
    if manifest.get("schema_version") not in ("1.0", "1.1"):
        raise ValueError("unsupported schema_version")
    return manifest


def _sequence_hash(primers):
    joined = primers.get("forward", "") + "|" + primers.get("reverse", "")
    return hashlib.sha256(joined.encode()).hexdigest()


def prediction_hash(manifest, assay):
    panel = {k: v for k, v in manifest.items() if k != "assays"}
    panel["assay_ids"] = sorted(a["assay_id"] for a in manifest["assays"])
    inputs = {k: v for k, v in assay.items() if k not in ("observed", "prediction_sha256")}
    canonical = json.dumps([panel, inputs], sort_keys=True, ensure_ascii=False,
                           separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def verify_immutability(manifest):
    issues = []
    for assay in manifest["assays"]:
        primers = assay["primers"]
        strict = manifest.get("schema_version") == "1.1"
        if strict or "sequence_sha256" in primers:
            if primers.get("sequence_sha256") != _sequence_hash(primers):
                issues.append("%s: sequence_sha256 missing or mismatch" % assay["assay_id"])
        if strict or "prediction_sha256" in assay:
            if assay.get("prediction_sha256") != prediction_hash(manifest, assay):
                issues.append("%s: prediction_sha256 missing or mismatch" % assay["assay_id"])
    return issues


def _require_text(obj, *keys):
    for key in keys:
        if not isinstance(obj.get(key), str) or not obj[key].strip():
            raise ValueError("missing or empty %s" % key)


def _check_prediction(assay):
    _require_text(assay, "category")
    if "variant_class" in assay:
        _require_text(assay, "variant_class")
    _require_text(assay["primers"], "forward", "reverse")
    p = assay["prediction"]
    _require_text(p, "search_completeness")
    if p["rank"] not in RANK_ORDER or p["risk_level"] not in RISK_ORDER:
        raise ValueError("unknown rank or risk")
    if p["specific"] is not None and type(p["specific"]) is not bool:
        raise ValueError("specific must be boolean or null")
    if type(p["risk_score"]) not in (float, int) or not math.isfinite(p["risk_score"]):
        raise ValueError("expected a numeric risk_score")
    sizes(p["expected_band_sizes"])
    sizes(p["expected_off_target_sizes"])
    protocol = assay["protocol"]
    _require_text(protocol, "ladder")
    for field in ("gel_percent", "cycles", "magnesium_mm", "annealing_temperature_c",
                  "min_visible_bp", "replicates_planned"):
        if type(protocol[field]) not in (int, float) or not math.isfinite(protocol[field]):
            raise ValueError("missing or invalid protocol %s" % field)
    sizes([protocol["min_visible_bp"], protocol["replicates_planned"], protocol["cycles"]])
    if protocol["gel_percent"] <= 0 or protocol["magnesium_mm"] < 0:
        raise ValueError("invalid gel percentage or magnesium metadata")
    if "caps" in p or assay["category"] in ("caps_marker", "dcaps_marker"):
        _require_text(p["caps"], "enzyme")
        digest_patterns(p["caps"], {}, protocol["min_visible_bp"])


def validate(manifest):
    if manifest.get("schema_version") not in ("1.0", "1.1"):
        raise ValueError("unsupported schema_version")
    issues = verify_immutability(manifest)
    if issues:
        raise ValueError("INTEGRITY: " + "; ".join(issues))
    strict = manifest["schema_version"] == "1.1"
    if strict:
        if not manifest["assays"] or "assay_ids" in manifest:
            raise ValueError("expected a nonempty panel without reserved assay_ids")
        _require_text(manifest, "panel_version")
        source = manifest["provenance"]
        _require_text(source, "package_version", "git_revision", "reference_id")
        _require_text(source["model_versions"], "specificity", "gel", "risk", "restriction")
        parameters = source["specificity_parameters"]
        if not isinstance(parameters, dict) or not parameters:
            raise ValueError("missing specificity parameters")
        if manifest["matching"] != {"method": METHOD, "min_log10_gap": GAP}:
            raise ValueError("unsupported matching rule")
    seen = set()
    for assay in manifest["assays"]:
        _require_text(assay, "assay_id")
        if assay["assay_id"] in seen:
            raise ValueError("duplicate assay_id")
        seen.add(assay["assay_id"])
        observed = assay.get("observed") or {}
        status = observed.get("status", "pending")
        if status == "excluded":
            _require_text(observed, "exclusion_reason")
        elif status not in ASSESSED_STATUSES + ("pending",):
            raise ValueError("unknown observation status")
        if not strict:
            continue
        _check_prediction(assay)
        if status in ASSESSED_STATUSES:
            count = observed["replicates_completed"]
            if type(count) is not int or count < 2 or observed["replicate_agreement"] is not True:
                raise ValueError("assessment requires at least two agreeing replicates")
            bands = sizes(observed["band_sizes"])
            if type(observed["band_count"]) is not int or observed["band_count"] != len(bands):
                raise ValueError("band_count and band_sizes disagree")
            if (status == "failed_amplification") != (not bands):
                raise ValueError("status and observed bands disagree")
            if observed.get("digest_bands") and "caps" not in assay["prediction"]:
                raise ValueError("digest observations without a digest prediction")


def freeze(manifest):
    """Create a new snapshot; do not bless modified hashes or existing outcomes."""
    result = copy.deepcopy(manifest)
    if result["schema_version"] != "1.1" or not result["assays"]:
        raise ValueError("freeze requires a nonempty schema 1.1 panel")
    for assay in result["assays"]:
        observed = assay.get("observed") or {}
        if observed.get("status", "pending") != "pending" or any(
            value not in (None, [], {}) for key, value in observed.items() if key != "status"
        ):
            raise ValueError("freeze requires pending entries without observations")
        if "prediction_sha256" in assay:
            raise ValueError("already frozen")
        primers = assay["primers"]
        primers.setdefault("sequence_sha256", _sequence_hash(primers))
        assay["prediction_sha256"] = prediction_hash(result, assay)
    validate(result)
    return result
