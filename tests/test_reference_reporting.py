import csv
import io

import pytest

from primerblast_oss.outputs import html_report, pairs_to_csv
from primerblast_oss.report import assay_to_text
from primerblast_oss.risk import assess_risk
from primerblast_oss.specificity import Amplicon
from primerblast_oss.variants import conservation_from_per_db, reference_labels


def test_repeated_basenames_retain_all_rows_without_exposing_paths():
    dbs = ["one/ref", r"two\ref", "three/#1 ref"]
    labels = reference_labels(dbs)
    assert len(set(labels)) == 3
    assert labels[:2] == ["#1 ref", "#2 ref"]
    assert reference_labels(["one/x", r"two\y"]) == ["x", "y"]
    product = Amplicon("other", 1, 10, 10, "F", "R", 0, 0)
    summary = conservation_from_per_db([
        {"db": dbs[0], "off_target": [product]}, {"db": dbs[1]}, {"db": dbs[2]}
    ], designed_size=10)
    assert summary["basis"] == "product_size_only"
    assert summary["size_compatible_refs"] == summary["conserved_in"] == [labels[0]]
    assert list(summary["per_ref"]) == labels
    assert [row["size_compatible"] for row in summary["per_ref"].values()] == [True, False, False]


def test_reports_distinguish_size_compatibility_from_target_identity():
    pair = dict(name="P", risk="medium", product_size=10, conserved_refs=["ref"],
                conservation={"n_conserved": 1, "n_refs": 2},
                forward="F", reverse="R", tm_f=0, tm_r=0, gc_f=0, gc_r=0,
                forward_pos=[1, 1], reverse_pos=[10, 10],
                n_off_target=1, n_fr_offtarget=1, n_ff=0, n_rr=0)
    target = dict(name="example", chrom="c", start=1, end=10, strand="+", source="fixture")
    context = dict(target=target, template_len=10, databases=["ref", "other"],
                   n_pairs=1, pairs=[pair])
    assert "size-compatible product in 1/2" in assay_to_text(context)
    assert "Size alone cannot confirm" in html_report(context)
    row = next(csv.DictReader(io.StringIO(pairs_to_csv([pair]))))
    assert row["conserved_refs"] == row["size_compatible_refs"] == "ref"
    risk = assess_risk(conserved_fraction=0.5)
    assert risk.signals["size_compatible_fraction"] == risk.signals["conserved_fraction"]
    assert any("size-compatible" in reason for reason in risk.reasons)


@pytest.mark.parametrize("overall, search, off", [
    ("specific", "complete", 0),
    ("non_specific", "complete", 1),
    ("indeterminate", "possibly_truncated", 0),
])
def test_reports_separate_overall_design_and_secondary_status(overall, search, off):
    dbs = ["one/ref", "two/ref"]
    pair = dict(name="P", risk="medium", product_size=10,
                forward="F", reverse="R", tm_f=0, tm_r=0, gc_f=0, gc_r=0,
                forward_pos=[1, 1], reverse_pos=[10, 10],
                n_off_target=0, n_fr_offtarget=0, n_ff=0, n_rr=0,
                specificity_status="specific", specificity_status_all_db=overall,
                search_completeness=search, per_db_products=[
                    dict(db=dbs[0], specificity_status="specific", search_completeness="complete",
                         n_off_target=0),
                    dict(db=dbs[1], specificity_status=overall, search_completeness=search,
                         n_off_target=off)])
    target = dict(name="example", chrom="c", start=1, end=10, strand="+", source="fixture")
    context = dict(target=target, template_len=10, databases=dbs, n_pairs=1, pairs=[pair])
    page = html_report(context)
    summary, details = page.split("<h2>Primer pair details</h2>")
    assert "Specificity (all references)" in summary and "Off-targets (design reference)" in summary
    assert f"<td>{overall}</td><td>{search}</td><td>specific</td><td>0</td>" in summary
    assert f"<td>#2 ref</td><td>{overall}</td><td>{search}</td><td>{off}</td>" in details
    text = assay_to_text(context)
    assert f"all references | specificity: {overall}; search {search}" in text
    assert "design reference | specificity: specific; off-target 0" in text
    assert f"[#2 ref] specificity: {overall}; search {search}; off-target {off}" in text
    assert all(path not in page and path not in text for path in dbs)
