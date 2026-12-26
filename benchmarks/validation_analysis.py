"""Descriptive validation-panel analysis. See validation_panel/README.md."""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from benchmarks.validation_bands import METHOD, compare, digest_patterns
from benchmarks.validation_manifest import (
    ASSESSED_STATUSES, RANK_ORDER, RISK_ORDER, freeze, load_manifest,
    validate, verify_immutability,
)


def _visible_extra_call(record):
    """Compare presence alone, conditional on interpretable undigested bands."""
    if record["status"] not in ("confirmed", "extra_bands", "unexpected_sizes"):
        return None, record["status"]
    if record["search_completeness"] != "complete":
        return None, "incomplete_or_unknown_search"
    if record["specific"] is None or record["rank"] == "I":
        return None, "indeterminate_prediction"
    bands = record["bands"]
    if bands["ambiguous_match"]:
        return None, "ambiguous_assignment"
    if bands["mixed_origin"]:
        return None, "mixed_origin"
    if any(origin == "intended" for _, origin in bands["below_visibility"]):
        return None, "hidden_intended"
    if bands["intended_recovered"] is not True:
        return None, "no_recovered_intended_pattern"
    # Unmatched observations still count as extras. Requiring scoreable
    # would remove those observations, including all false negatives.
    if bands["extra"]:
        return ("TP" if bands["resolvable_off"] else "FN"), None
    return ("FP" if bands["resolvable_off"] else "TN"), None


def _record(assay):
    observed = assay.get("observed") or {}
    p = assay["prediction"]
    intended = p["expected_band_sizes"]
    background = p["expected_off_target_sizes"]
    status = observed.get("status", "pending")
    record = {
        "assay_id": assay["assay_id"], "category": assay.get("category", "unknown"),
        "variant_class": assay.get("variant_class", "unknown"),
        "status": status, "rank": p.get("rank"), "risk_level": p.get("risk_level"),
        "risk_score": p.get("risk_score"), "specific": p.get("specific"),
        "search_completeness": p.get("search_completeness"),
        "expected_bands": intended, "expected_off_targets": background,
        "predicted_product_count": len(intended) + len(background),
        "observed_bands": observed.get("band_sizes"),
        "replicate_agreement": observed.get("replicate_agreement"),
        "exclusion_reason": observed.get("exclusion_reason"),
        "prediction_sha256": assay.get("prediction_sha256"),
        "bands": None, "digest": None,
    }
    if status in ASSESSED_STATUSES:
        minimum = assay["protocol"]["min_visible_bp"]
        record["bands"] = compare(intended, background, observed["band_sizes"], minimum)
        if "caps" in p:
            record["digest"] = digest_patterns(
                p["caps"], observed.get("digest_bands", {}), minimum)
    record["visible_extra_call"], record["visible_extra_omission"] = _visible_extra_call(record)
    return record


def reconcile(manifest):
    validate(manifest)
    if manifest["schema_version"] == "1.0" and any(
        (a.get("observed") or {}).get("status") in ASSESSED_STATUSES
        for a in manifest["assays"]
    ):
        raise ValueError("legacy 1.0 observations lack prospective prediction locks")
    return [_record(assay) for assay in manifest["assays"]]


def _rate(k, n):
    """Wilson 95% interval, conditional on independent Bernoulli trials."""
    if not n:
        return {"k": 0, "n": 0, "rate": None, "ci95": None}
    p, z = k / n, 1.959963984540054
    center = (k + z*z / 2) / (n + z*z)
    margin = z * math.sqrt(k * (1-p) + z*z / 4) / (n + z*z)
    return {"k": k, "n": n, "rate": p,
            "ci95": [0 if not k else center - margin, 1 if k == n else center + margin]}


def _proportion(values):
    known = [v for v in values if v is not None]
    return _rate(sum(known), len(known))


def compute_metrics(records):
    assessed = [r for r in records if r["status"] in ASSESSED_STATUSES]
    exclusions = [{"assay_id": r["assay_id"], "reason": r["exclusion_reason"]}
                  for r in records if r["status"] == "excluded"]
    intended = [r for r in assessed if r["expected_bands"]]
    bands = [r["bands"] for r in assessed]
    attributable = [b for b in bands if not b["ambiguous_match"]]
    matched = sum(b["matched_off"] for b in attributable)
    predicted = sum(b["resolvable_off"] for b in attributable)
    extras = sum(b["extra"] for b in attributable)
    calls = [r["visible_extra_call"] for r in assessed]
    counts = {key: calls.count(key) for key in ("TP", "FN", "FP", "TN")}
    lanes = [lane for r in assessed if r["digest"]
             for lane in r["digest"]["lanes"].values()]
    rates = {
        "amplification_failure": _proportion(
            r["status"] == "failed_amplification" for r in intended),
        "single_band_given_specific": _proportion(
            len(r["observed_bands"]) == 1 for r in intended if r["specific"] is True),
        "ambiguous_band_assignment": _proportion(b["ambiguous_match"] for b in bands),
        "intended_pattern_recovery": _proportion(b["intended_recovered"] for b in attributable),
        "observed_extra_band": _proportion(b["extra"] > 0 for b in attributable),
        "predicted_off_band_recall": _rate(matched, predicted),
        "predicted_off_band_unobserved": _rate(predicted - matched, predicted),
        "observed_extra_band_explained": _rate(matched, extras),
        "observed_extra_band_unmatched": _rate(extras - matched, extras),
        "assay_visible_extra_sensitivity": _rate(counts["TP"], counts["TP"] + counts["FN"]),
        "assay_visible_extra_false_positive_rate": _rate(counts["FP"], counts["FP"] + counts["TN"]),
        "clean_pattern": _proportion(b["clean"] for b in attributable),
        "gel_scoreable_pattern": _proportion(b["scoreable"] for b in bands),
        "digest_pattern_concordance": _proportion(l["concordant"] for l in lanes),
        "digest_scoreable_pattern": _proportion(l["scoreable"] for l in lanes),
    }
    for field, labels in (
        ("rank", RANK_ORDER), ("risk_level", RISK_ORDER),
        ("category", sorted({r["category"] for r in intended})),
        ("variant_class", sorted({r["variant_class"] for r in intended})),
    ):
        for label in labels:
            rates["confirmed / %s %s" % (field, label)] = _proportion(
                r["status"] == "confirmed" for r in intended if r[field] == label)
    return {
        "n_assays": len(records), "n_assessed": len(assessed),
        "n_pending": sum(r["status"] == "pending" for r in records),
        "visible_extra_counts": counts,
        "n_excluded": len(exclusions), "exclusions": exclusions, "rates": rates,
        "discrepancies": [
            {"assay_id": r["assay_id"], "status": r["status"],
             "observed": r["observed_bands"], "events": r["bands"]["events"],
             "digest": r["digest"]}
            for r in assessed if r["status"] != "confirmed"
            or r["bands"]["concordant"] is False
            or (r["digest"] and any(l["concordant"] is False
                                   for l in r["digest"]["lanes"].values()))
        ],
    }


def format_summary(metrics):
    lines = [
        "# Validation panel summary",
        "",
        "assays: %d total, %d assessed, %d pending, %d excluded"
        % (metrics["n_assays"], metrics["n_assessed"],
           metrics["n_pending"], metrics["n_excluded"]),
        "",
        "Method `%s`. See [definitions and limitations](README.md)." % METHOD,
        "Rates are descriptive. Wilson intervals assume independent trials,",
        "which can fail for bands or lanes from the same assay.",
        "",
    ]
    if not metrics["n_assessed"]:
        lines.extend(["**No assessed assays. No empirical calibration.**", ""])
    counts = metrics["visible_extra_counts"]
    lines.extend([
        "Visible extra bands in undigested assays only (presence, regardless of size match).",
        "%d of %d assessed assays eligible. Product identity remains unverified."
        % (sum(counts.values()), metrics["n_assessed"]),
        "",
        "| Observed | Predicted extra | Predicted no extra |",
        "|---|---:|---:|",
        "| Extra | %(TP)d | %(FN)d |" % counts,
        "| No extra | %(FP)d | %(TN)d |" % counts,
        "",
    ])
    lines.extend(["| Outcome | k/n | Rate | 95% CI |", "|---|---:|---:|---:|"])
    for name, cell in metrics["rates"].items():
        rate = "%.1f%%" % (100 * cell["rate"]) if cell["n"] else "n/a"
        ci = "–".join("%.1f%%" % (100*v) for v in cell["ci95"]) if cell["n"] else "n/a"
        lines.append("| %s | %d/%d | %s | %s |" %
                     (name, cell["k"], cell["n"], rate, ci))
    lines.append("")
    for exclusion in metrics["exclusions"]:
        lines.append("- EXCLUDED: %(assay_id)s (%(reason)s)" % exclusion)
    for item in metrics["discrepancies"]:
        lines.append("- Discrepancy: `%s`" % json.dumps(item, ensure_ascii=False))
    return "\n".join(lines).rstrip() + "\n"


def write_csv(records, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        if not records:
            return
        writer = csv.DictWriter(fh, fieldnames=list(records[0]))
        writer.writeheader()
        for record in records:
            writer.writerow({k: json.dumps(v, ensure_ascii=False)
                             if isinstance(v, (dict, list)) else v for k, v in record.items()})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--freeze", help="write a new pending schema 1.1 snapshot")
    parser.add_argument("--csv", help="per-assay CSV")
    parser.add_argument("--markdown", help="generated Markdown summary")
    args = parser.parse_args(argv)
    try:
        paths = [Path(p).resolve() for p in (args.manifest, args.csv, args.markdown) if p]
        if len(set(paths)) != len(paths):
            raise ValueError("input and output paths must differ")
        manifest = load_manifest(args.manifest)
        if args.freeze:
            if args.csv or args.markdown:
                raise ValueError("freeze and analysis are separate operations")
            snapshot = freeze(manifest)
            with open(args.freeze, "x", encoding="utf-8") as fh:
                json.dump(snapshot, fh, indent=2, ensure_ascii=False, allow_nan=False)
                fh.write("\n")
            return 0
        records = reconcile(manifest)
        report = format_summary(compute_metrics(records))
        if args.csv:
            write_csv(records, args.csv)
        if args.markdown:
            Path(args.markdown).write_text(report, encoding="utf-8")
        print(report, end="")
        return 0
    except (ValueError, KeyError, TypeError, AttributeError, OSError) as error:
        print("Panel error: %s" % error, file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
