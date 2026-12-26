"""Predeclared visible-band comparisons for the validation panel."""
from __future__ import annotations

import math

from primerblast_oss.gel import genotype_pattern_discrimination

METHOD = "visible-log-gap-v1"
GAP = 0.04


def sizes(values):
    if not isinstance(values, list) or any(
        type(value) is not int or value <= 0 for value in values
    ):
        raise ValueError("band sizes must be a list of positive integer bp")
    return values


def _close(a, b):
    return abs(math.log10(a) - math.log10(b)) < GAP


def compare(intended, background, observed, minimum):
    """Collapse predicted visible events, keeping origin and multiplicity."""
    groups = []
    hidden = []
    products = [(size, "intended") for size in sizes(intended)]
    products.extend((size, "background") for size in sizes(background))
    for size, origin in sorted(products):
        if size < minimum:
            hidden.append([size, origin])
            continue
        if not groups or not _close(groups[-1]["sizes"][-1], size):
            groups.append({"sizes": [], "origins": [], "observed": None})
        groups[-1]["sizes"].append(size)
        groups[-1]["origins"].append(origin)

    # Ordered intervals on the log-size axis. Match the earliest compatible
    # event first for maximum cardinality. Flag non-unique attribution.
    unmatched = []
    ambiguous = False
    for value in sorted(sizes(observed)):
        if value < minimum:
            raise ValueError("observed band below declared visibility limit")
        candidates = [g for g in groups if any(_close(s, value) for s in g["sizes"])]
        available = [g for g in candidates if g["observed"] is None]
        if len(candidates) > 1 or len(available) < len(candidates):
            ambiguous = True
        if available:
            available[0]["observed"] = value
        else:
            unmatched.append(value)

    target = [g for g in groups if "intended" in g["origins"]]
    separate = [g for g in groups if "intended" not in g["origins"]]
    mixed = [g for g in target if "background" in g["origins"]]
    recovered = [g for g in separate if g["observed"] is not None]
    target_seen = all(g["observed"] is not None for g in target)
    extra = len(unmatched) + len(recovered)
    complete = all(g["observed"] is not None for g in groups)
    hidden_target = any(o == "intended" for _, o in hidden)
    scoreable = target_seen and not (mixed or ambiguous or unmatched or hidden_target)
    return {
        "events": groups,
        "below_visibility": hidden,
        "unmatched": unmatched,
        "co_migrating": [g["sizes"] for g in groups if len(g["sizes"]) > 1],
        "mixed_origin": bool(mixed),
        "ambiguous_match": ambiguous,
        "resolvable_off": len(separate),
        "matched_off": len(recovered),
        "extra": extra,
        "intended_recovered": target_seen if target else None,
        "clean": target_seen and not extra if target else None,
        "scoreable": scoreable if target else None,
        "concordant": complete and not unmatched and not ambiguous if target else None,
    }


def digest_patterns(caps, observations, minimum):
    """Compare independently labeled lanes; never infer genotype from the gel."""
    a = sizes(caps["fragments_a"])
    b = sizes(caps["fragments_b"])
    background = sizes(caps["background_sizes"])
    if not a or not b:
        raise ValueError("empty digest prediction")
    visible_a, visible_b, visible_background = (
        [s for s in lane if s >= minimum] for lane in (a, b, background))
    model = genotype_pattern_discrimination(
        visible_a, visible_b, background_sizes=visible_background, min_log10_gap=GAP)
    patterns = {"AA": a, "AB": a + b, "BB": b}
    if not isinstance(observations, dict) or set(observations) - patterns.keys():
        raise ValueError("expected digest lanes keyed by AA, AB or BB")
    lanes = {}
    for name, observed in observations.items():
        result = compare(patterns[name], background, observed, minimum)
        result["observed_sizes"] = observed
        if result["concordant"] is not None:
            result["scoreable"] = result["concordant"] and model["distinguishable"]
        lanes[name] = result
    return {"distinguishable": model["distinguishable"], "lanes": lanes}
