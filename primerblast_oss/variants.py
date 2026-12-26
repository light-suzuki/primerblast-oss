"""Variant-aware checks: primer footprints and product-size compatibility."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence


@dataclass
class PrimerFootprint:
    primer: str
    chrom: str
    start: int
    end: int
    three_prime_coord: int
    strand: str


def footprints_from_amplicon(amp, len_f: int, len_r: int) -> List[PrimerFootprint]:
    """Return genomic footprints for named primers F and R.

    ``Amplicon.fwd_primer`` names the primer on the genomic plus strand (left
    side), while ``rev_primer`` names the primer on the genomic minus strand
    (right side). This may be F/R or R/F depending on target orientation.
    Results remain ordered as F then R for API compatibility.
    """
    lengths = {"F": len_f, "R": len_r}
    if {amp.fwd_primer, amp.rev_primer} != {"F", "R"}:
        raise ValueError("primer footprints require one F and one R site")

    left_len = lengths[amp.fwd_primer]
    right_len = lengths[amp.rev_primer]
    left = PrimerFootprint(
        primer=amp.fwd_primer,
        chrom=amp.subject,
        start=amp.start,
        end=amp.start + left_len - 1,
        three_prime_coord=amp.start + left_len - 1,
        strand="+",
    )
    right = PrimerFootprint(
        primer=amp.rev_primer,
        chrom=amp.subject,
        start=amp.end - right_len + 1,
        end=amp.end,
        three_prime_coord=amp.end - right_len + 1,
        strand="-",
    )
    by_name = {left.primer: left, right.primer: right}
    return [by_name["F"], by_name["R"]]


@dataclass
class SiteVariant:
    primer: str
    chrom: str
    pos: int
    end: int
    ref: str
    alt: List[str]
    kind: str
    in_3prime_5bp: bool
    distance_from_3prime: int


def _variant_end(variant) -> int:
    end = getattr(variant, "end", None)
    if end is not None:
        return int(end)
    return int(variant.pos) + max(1, len(str(variant.ref))) - 1


def variant_kind(variant) -> str:
    """Classify a VCF-like record conservatively from REF and ALT lengths."""
    ref = str(variant.ref)
    alts = [str(a) for a in variant.alt]
    if not alts or any(a.startswith("<") or "[" in a or "]" in a for a in alts):
        return "complex"
    ref_len = len(ref)
    alt_lens = [len(a) for a in alts]
    if ref_len == 1 and all(length == 1 for length in alt_lens):
        return "snp"
    if all(length == ref_len for length in alt_lens):
        return "mnp"
    if all(length > ref_len for length in alt_lens):
        return "insertion"
    if all(length < ref_len for length in alt_lens):
        return "deletion"
    return "complex"


def _distance_to_interval(coord: int, start: int, end: int) -> int:
    if start <= coord <= end:
        return 0
    return min(abs(coord - start), abs(coord - end))


def variants_under_primers(footprints: Sequence[PrimerFootprint],
                           variants: Sequence) -> List[SiteVariant]:
    """Return VCF records whose reference span overlaps a primer footprint.

    Insertions are treated conservatively at their VCF anchor base. For records
    spanning several reference bases, the closest affected base determines
    distance from the primer 3' end.
    """
    out: List[SiteVariant] = []
    for footprint in footprints:
        for variant in variants:
            if variant.chrom != footprint.chrom:
                continue
            start = int(variant.pos)
            end = _variant_end(variant)
            if end < footprint.start or start > footprint.end:
                continue
            distance = _distance_to_interval(footprint.three_prime_coord, start, end)
            out.append(SiteVariant(
                primer=footprint.primer,
                chrom=variant.chrom,
                pos=start,
                end=end,
                ref=variant.ref,
                alt=list(variant.alt),
                kind=variant_kind(variant),
                in_3prime_5bp=distance < 5,
                distance_from_3prime=distance,
            ))
    return out


def snps_under_primers(footprints: Sequence[PrimerFootprint],
                       variants: Sequence) -> List[SiteVariant]:
    """Backward-compatible alias for :func:`variants_under_primers`."""
    return variants_under_primers(footprints, variants)


def amplicon_variants(chrom: str, start: int, end: int,
                      variants: Sequence) -> List:
    """Variants whose reference span overlaps the amplicon."""
    lo, hi = min(start, end), max(start, end)
    return [variant for variant in variants
            if variant.chrom == chrom
            and _variant_end(variant) >= lo
            and int(variant.pos) <= hi]


def reference_labels(databases: Sequence[str]) -> List[str]:
    """Disambiguate repeated basenames by input order without exposing paths."""
    names = [str(db).replace("\\", "/").rstrip("/").split("/")[-1] for db in databases]
    if len(set(names)) == len(names) and all(names):
        return names
    return [f"#{index} {name}" for index, name in enumerate(names, 1)]


def conservation_from_per_db(per_db: Sequence[Dict], designed_size: int,
                             tol: int = 15, *, gel_min_gap: int = 50) -> Dict:
    """Legacy conservation keys describe size matches, including off-targets."""
    conserved: List[str] = []
    recovered: List[str] = []
    details: Dict[str, Dict] = {}
    labels = reference_labels([result["db"] for result in per_db])
    for db, result in zip(labels, per_db):
        products = list(result.get("on_target", [])) + list(result.get("off_target", []))
        compatible = [p for p in products if p.orientation in ("F/R", "R/F")
                      and abs(p.size - designed_size) <= tol]
        hit = compatible[0] if compatible else None
        expected = result.get("expected_amplicon") or {}
        anchored = (expected.get("orientation") in ("F/R", "R/F")
                    and all(expected.get(k) for k in ("subject", "start", "end")))
        matches = [p for p in products if anchored and all(
            getattr(p, k) == expected[k] for k in ("subject", "start", "end", "orientation"))
            and p.size == expected.get("size", expected["end"] - expected["start"] + 1)]
        # Respect the exact anchor classifier's mismatch / ambiguity veto.
        verified = (len(matches) == 1 and result.get("intended_status", "unique") == "unique")
        if verified:
            recovered.append(db)
        extras = [p for p in products if not verified or p is not matches[0]]
        complete = (result.get("search_complete") is not False
                    and result.get("search_completeness", "complete") == "complete")
        gel = "indeterminate"
        if verified and complete:
            if not extras:
                gel = "gel_clean"
            elif any(abs(p.size - matches[0].size) < max(1, gel_min_gap) for p in extras):
                gel = "gel_ambiguous"
            else:
                gel = "gel_resolvable"
        details[db] = {
            "target_recovered": verified,
            "target_status": ("target_recovered" if verified else
                              "target_unresolved" if not anchored or not complete else
                              "target_ambiguous" if len(matches) > 1 else "target_missing_or_changed"),
            "product_present": bool(products),
            "off_locus_same_size_product": any(not verified or p is not matches[0] for p in compatible),
            "additional_offtargets": bool(extras) if anchored else None,
            "gel_status": gel,
            "size_compatible": hit is not None,
            "conserved": hit is not None,
            "size": hit.size if hit else None,
            "fwd_mismatch": hit.fwd_mismatch if hit else None,
            "rev_mismatch": hit.rev_mismatch if hit else None,
        }
        if hit is not None:
            conserved.append(db)
    return {
        "basis": "product_size_only",
        "target_recovered_refs": recovered,
        "target_recovered_fraction": len(recovered) / len(per_db) if per_db else None,
        "size_compatible_refs": list(conserved),
        "conserved_in": conserved,
        "n_conserved": len(conserved),
        "n_refs": len(per_db),
        "fully_conserved": len(conserved) == len(per_db) and len(per_db) > 0,
        "per_ref": details,
    }
