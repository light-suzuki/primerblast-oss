"""Audit the stored PS2 comparison. Output counts and panel row numbers only."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from benchmarks.replay_batch_panel import PANEL, PROVENANCE, verify_reference
from primerblast_oss import specificity as spec, thermo
from primerblast_oss.genome import Genome


def products(values):
    counts = Counter()
    for size, interval in values:
        match = re.fullmatch(r"(.+):(\d+)-(\d+)", interval)
        if not match:
            raise ValueError("invalid stored interval")
        subject, left, right = match.groups()
        start, end = int(left), int(right)
        if start < 1 or end - start + 1 != size:
            raise ValueError("stored size and coordinates disagree")
        counts[subject, start, end] += 1
    return counts


def classify(oss, ps2):
    left, right = set(oss), set(ps2)
    a, b = left - right, right - left
    return {
        "shared": len(left & right), "oss_only": len(a), "ps2_only": len(b),
        "oss_repeated": sum(oss.values()) - len(left),
        "ps2_repeated": sum(ps2.values()) - len(right),
        "exclusive_overlap_pairs": sum(
            s == t and max(i, k) <= min(j, m)
            for s, i, j in a for t, k, m in b),
        "same_length_exclusive_pairs": sum(
            j - i == m - k for _, i, j in a for _, k, m in b),
    }


def endpoints(interval):
    subject, start, end = interval
    return (subject, "+", start), (subject, "-", end)


class EndpointTrace:
    """Observe the unmodified OSS alignment rules only at saved outer endpoints."""

    def __init__(self, genome, intervals, params):
        self.genome = genome
        self.params = params
        self.positions = defaultdict(set)
        for interval in intervals:
            for subject, strand, pos in endpoints(interval):
                self.positions[subject, strand].add(pos)
        self.stages = defaultdict(set)
        self.original = spec._primer_terminal_target_indices

    def __getattr__(self, name):
        return getattr(self.genome, name)

    def fetch(self, subject, low, high, strand):
        # A fit cannot place the primer's 5' end outside this fetched window.
        covered = [p for p in self.positions[subject, strand] if low <= p <= high]
        if not covered:
            return ""
        for p in covered:
            self.stages[subject, strand, p].add("window")
        self.window = subject, low, high, strand
        return self.genome.fetch(subject, low, high, strand)

    def trace_alignment(self, primer, target, offset):
        first, last = self.original(primer, target, offset)
        if first is not None and last is not None:
            subject, low, high, strand = self.window
            pos = low + first if strand == "+" else high - first
            if pos in self.positions[subject, strand]:
                stages = self.stages[subject, strand, pos]
                stages.add("fit")
                _, terminal = spec._count_3prime_mismatch(
                    primer, target, self.params.three_prime_window)
                if terminal:
                    stages.add("terminal")
        return first, last

    def status(self, key):
        reached = self.stages[key]
        for stage, reason in (("window", "no_window"), ("fit", "no_exact_endpoint"),
                              ("terminal", "terminal_mismatch"),
                              ("accepted", "mismatch_limits"), ("kept", "thermo")):
            if stage not in reached:
                return reason
        return "kept"


def trace(row, oss, ps2, genome, db, params):
    primers = {"F": row["forward"], "R": row["reverse"]}
    audit = EndpointTrace(genome, set(oss) | set(ps2), params)
    with genome.read_session(), patch.object(
            spec, "_primer_terminal_target_indices", audit.trace_alignment):
        # Skipped windows are deliberately unresolved in this projection.
        # Its search completeness flags have no genome-wide interpretation.
        sites, stats = spec.screen_primers_with_stats(primers, db, params, "blastn", audit)
    if any(s.malformed_rows for s in stats.values()):
        raise ValueError("malformed BLAST records")
    selected = []
    for site in sites:
        if site.end5 in audit.positions[site.subject, site.strand]:
            audit.stages[site.subject, site.strand, site.end5].add("accepted")
            selected.append(site)
    retained, _, coverage = spec.annotate_thermo(
        selected, primers, genome, thermo.ThermoParams(), True)
    if any(coverage["unresolved_per_primer"].values()):
        raise ValueError("unresolved thermodynamic evaluation")
    for site in retained:
        audit.stages[site.subject, site.strand, site.end5].add("kept")
    recovered = {(p.subject, p.start, p.end) for p in spec.enumerate_amplicons(retained, params)}
    if not set(oss) <= recovered or (set(ps2) - set(oss)) & recovered:
        raise ValueError("endpoint recheck disagrees with saved unique interval membership")
    outcomes = Counter()
    for interval in set(ps2) - set(oss):
        outcomes[" + ".join(sorted(audit.status(k) for k in endpoints(interval)))] += 1
    return dict(sorted(outcomes.items()))


def audit_panel(panel, genome=None, db=None):
    params = spec.spec_params_for_profile(panel["specificity_profile"])
    params.num_threads = json.loads(PROVENANCE.read_text())["threads_per_tool"]
    params.min_product = panel["check_size_min"]
    params.max_product = panel["check_size_max"]
    rows = []
    for i, row in enumerate(panel["rows"], 1):
        oss, ps2 = products(row["oss"]), products(row["ps2"])
        if (oss == ps2) != row["coord_match"]:
            raise ValueError("stored comparison flag disagrees with product lists")
        if oss == ps2:
            continue
        result = dict(panel_row=i, **classify(oss, ps2))
        if genome is not None:
            result["ps2_only_endpoint_pairs"] = trace(row, oss, ps2, genome, db, params)
        rows.append(result)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome")
    ap.add_argument("--db")
    args = ap.parse_args()
    genome = None
    if args.genome or args.db:
        if not (args.genome and args.db and thermo.available()):
            ap.error("endpoint audit requires --genome, --db and primer3-py")
        verify_reference(args.genome, args.db, json.loads(PROVENANCE.read_text()))
        genome = Genome(args.genome)
    print(json.dumps(audit_panel(json.loads(PANEL.read_text()), genome, args.db), indent=2))


if __name__ == "__main__":
    main()
