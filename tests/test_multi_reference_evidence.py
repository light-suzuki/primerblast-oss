"""Predicted products only. All reference names and coordinates are synthetic."""
import pytest

from primerblast_oss import specificity, thermo
from primerblast_oss.aspcr import screen_aspcr
from primerblast_oss.assay import _preferred_genotyping_mode, analyze_pair
from primerblast_oss.design import PrimerPair
from primerblast_oss.regions import GenomicRegion, Template
from primerblast_oss.specificity import Amplicon


def template():
    return Template(id="example", seq="A" * 500,
                    region=GenomicRegion("c", 1, 500, "+", "example"),
                    ext_start=1, ext_end=500, anchor_coord=1, anchor_strand="+")


def anchor(subject, start, end, orientation):
    return dict(subject=subject, start=start, end=end, orientation=orientation)


def product(subject, start, end, orientation):
    return Amplicon(subject, start, end, end - start + 1, *orientation.split("/"), 0, 0)


def pair_summary(secondary, mapped=True):
    pair = PrimerPair(0, "example", "A"*20, "T"*20, 0, 20, 219, 20, 220, 60, 60, 50, 50)
    refs = [dict(db="design", off_target=[product("c", 1, 220, "F/R")]),
            dict(db="other", on_target=secondary[:1], off_target=secondary[1:])]
    targets = {"other": {"pair": anchor("mapped", 101, 320, "R/F")}}
    return analyze_pair(pair, refs, "design", template(), [], None,
                        secondary_targets=targets if mapped else None)


def test_size_only_never_increases_target_recovery_or_risk_score():
    paralog = product("elsewhere", 101, 320, "R/F")
    wrong_orientation = product("mapped", 101, 320, "F/R")
    verified = pair_summary([product("mapped", 101, 320, "R/F")])
    assert verified["target_recovered_refs"] == ["design", "other"]
    empty = pair_summary([])
    for summary in [pair_summary([paralog]), pair_summary([wrong_orientation]),
                    pair_summary([paralog], mapped=False)]:
        assert summary["conserved_refs"] == ["design", "other"]
        assert summary["target_recovered_refs"] == ["design"]
        assert summary["conservation"]["target_recovered_fraction"] == 0.5
        assert summary["risk_score"] == empty["risk_score"] < verified["risk_score"]
        row = summary["per_db_products"][1]["target_evidence"]
        assert row["off_locus_same_size_product"] and row["product_present"]
        assert not row["target_recovered"]
        assert row["gel_status"] == "indeterminate"
    assert row["target_status"] == "target_unresolved"


@pytest.mark.parametrize("extra, status", [(None, "gel_clean"), (225, "gel_ambiguous"),
                                            (900, "gel_resolvable")])
def test_parent_pair_gel_evidence(extra, status):
    products = [product("mapped", 101, 320, "R/F")]
    if extra:
        products.append(product("elsewhere", 1, extra, "F/F"))
    row = pair_summary(products)["conservation"]["per_ref"]["other"]
    assert row["target_recovered"] and row["gel_status"] == status
    assert row["additional_offtargets"] == bool(extra)


class Genome:
    def fetch(self, subject, start, end, strand):
        return ("N" if subject == "unknown" else "A") * (end - start + 1)


def screen(monkeypatch, *, background=None, mapped=True, incomplete=False,
           unresolved=False, omit=None, wrong_allele=False, genotype="BB", leak=False,
           design_shift=0, databases=("design", "other"), disable_thermo=False):
    monkeypatch.setattr(thermo, "available", lambda: True)
    classical = dict(role="F", primer_5p=0, product_size=220, primer="A"*20,
                     common_primer="T"*20, common_role="R")
    candidates = dict(best_classical_ref=classical, best_classical_alt=classical,
                      best_tetra=dict(outer_left_start=0, outer_right_start=499,
                                      outer_forward="A"*20, outer_reverse="T"*20,
                                      ref_inner=dict(role="F", primer="C"*20, primer_5p=280),
                                      alt_inner=dict(role="R", primer="G"*20, primer_5p=329),
                                      control_product_size=500, ref_product_size=220,
                                      alt_product_size=330, gel_scorable=True))
    targets = dict(genotype=genotype, tetra_arms={
        "control": anchor("s", 101, 600, "outer_F/outer_R"),
        "ref": anchor("s", 381, 600, "ref_inner_F/outer_R"),
        "alt": anchor("s", 101, 430, "outer_F/alt_inner_R")})
    for role in ("ref", "alt"):
        targets["classical_" + role] = {role: anchor("s", 101, 320, role + "_AS/common_R")}

    def fake(primers, db, **kwargs):
        second = db == "other"
        subject, offset = ("s", 100) if second else ("c", design_shift)
        gt = genotype if second else "AA"
        products = []
        if "outer_F" in primers:
            if omit != "control":
                products.append(product(subject, offset+1, offset+500, "outer_F/outer_R"))
            if gt != "BB" and omit != "ref":
                products.append(product(subject, offset+281, offset+500, "ref_inner_F/outer_R"))
            if (gt != "AA" or wrong_allele) and omit != "alt":
                products.append(product(subject, offset+1, offset+330, "outer_F/alt_inner_R"))
            orientation = "outer_F/outer_R"
        else:
            role = "ref" if "ref_AS" in primers else "alt"
            orientation = role + "_AS/common_R"
            if gt == "AB" or (role == "ref") == (gt == "AA") or leak:
                products.append(product(subject, offset+1, offset+220, orientation))
        if second and background and "ref_AS" not in primers:
            products.append(product("unknown" if background == 901 else "extra",
                                    1, background, orientation))
        limited = incomplete and second
        return dict(products=products, search_complete=not limited,
                    search_completeness="limited" if limited else "complete",
                    thermo_site_stats={"evaluated_per_primer": {k: 1 for k in primers},
                                       "unresolved_per_primer": {"x": int(unresolved and second)}})

    monkeypatch.setattr(specificity, "in_silico_pcr", fake)
    return screen_aspcr(candidates, databases, template=template(), design_db="design",
                        thermo_params=False if disable_thermo else None,
                        genomes_by_db={"design": Genome(), "other": Genome()},
                        secondary_targets={"other": targets} if mapped else None)


@pytest.mark.parametrize("extra, verdict", [(None, "specific_clean"),
                                          (900, "gel_scorable_with_separated_offtargets"),
                                          (225, "gel_ambiguous")])
def test_classical_tubes_and_tetra_patterns(monkeypatch, extra, verdict):
    result = screen(monkeypatch, background=extra)
    sets = result["specificity_screen"]["sets"]
    assert sets["classical_ref"]["gel_verdict"] == "specific_clean"
    for key in ("classical_alt", "tetra_arms"):
        assert sets[key]["gel_verdict"] == verdict
        assert sets[key]["genome_screen_acceptable"] == (extra != 225)
        row = sets[key]["per_db"][1]
        assert row["target_status"] == "target_verified"
        assert row["sequence_specific_clean"] == (extra is None)
    lanes = row["gel_pattern"]["lanes"]
    assert lanes["AB"] == sorted([220, 330, 500] + ([extra] if extra else []), reverse=True)
    assert 330 not in lanes["AA"] and 220 not in lanes["BB"]
    for group in sets.values():
        group["primer_structures"] = {"status": "evaluated", "n_concerning": 0}
    assert _preferred_genotyping_mode({"aspcr": result}) == (None if extra == 225 else "tetra-ARMS")


@pytest.mark.parametrize("options, status", [
    ({"mapped": False}, "target_unresolved_but_screened"),
    ({"incomplete": True}, "search_indeterminate"),
    ({"unresolved": True}, "target_verified"),
    ({"background": 901}, "target_verified"),
    ({"omit": "control"}, "target_missing_or_changed"),
    ({"omit": "alt"}, "target_missing_or_changed"),
    ({"omit": "ref", "genotype": "AB"}, "target_missing_or_changed"),
])
def test_incomplete_or_missing_evidence_blocks_acceptance(monkeypatch, options, status):
    tetra = screen(monkeypatch, **options)["specificity_screen"]["sets"]["tetra_arms"]
    assert tetra["per_db"][1]["target_status"] == status
    assert tetra["gel_verdict"] == "indeterminate"
    assert not tetra["genome_screen_acceptable"]


def test_unexpected_allele_at_correct_locus_is_background(monkeypatch):
    sets = screen(monkeypatch, wrong_allele=True, leak=True)["specificity_screen"]["sets"]
    for name in ("classical_alt", "classical_ref", "tetra_arms"):
        assert sets[name]["gel_verdict"] == "gel_ambiguous"
    assert sets["tetra_arms"]["per_db"][0]["gel_pattern"]["comigrating_background"] == [330]


def test_design_anchor_and_thermo_are_mandatory(monkeypatch):
    single = screen(monkeypatch, databases=["design"])["specificity_screen"]["sets"]
    assert all(group["genome_screen_acceptable"] for group in single.values())
    assert single["classical_alt"]["per_db"][0]["expected_absence"]
    for options in ({"design_shift": 1}, {"databases": ["other"]}, {"disable_thermo": True}):
        groups = screen(monkeypatch, **options)["specificity_screen"]["sets"]
        for key in ("classical_ref", "tetra_arms"):
            assert groups[key]["gel_verdict"] == "indeterminate"
            assert not groups[key]["genome_screen_acceptable"]
