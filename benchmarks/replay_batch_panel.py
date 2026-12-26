"""Replay the frozen public TAIR10 pairs without redesigning or rerunning PS2."""
import argparse
import copy
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from primerblast_oss import specificity as spec, thermo
from primerblast_oss.genome import Genome


RESULTS = Path(__file__).resolve().parent / "results"
PANEL = RESULTS / "2026-09-27-tair10-40-loci.json"
PROVENANCE = RESULTS / "2026-09-27-tair10-provenance.json"


def signatures(lines):
    """Compare sequences independently of FASTA wrapping and descriptions."""
    records = {}
    for line in lines:
        if line.startswith(b">"):
            key = line[1:].split()[0]
            if key in records:
                raise ValueError("duplicate sequence identifier")
            records[key] = hashlib.sha256()
        elif line.strip():
            if not records:
                raise ValueError("sequence before first header")
            records[key].update(line.strip().upper())
    return {name: digest.digest() for name, digest in records.items()}


def verify_reference(genome, db, provenance):
    digest = hashlib.sha256()
    with open(genome, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
        if digest.hexdigest() != provenance["uncompressed_fasta_sha256"]:
            raise ValueError("FASTA does not match the frozen benchmark")
        handle.seek(0)
        expected = signatures(handle)
    with subprocess.Popen(["blastdbcmd", "-db", db, "-entry", "all"],
                          stdout=subprocess.PIPE) as proc:
        actual = signatures(proc.stdout)
    if proc.returncode or expected != actual:
        raise ValueError("BLAST database and frozen FASTA disagree")


def canonical_rows(text, query_id):
    """Remove only the expected BLAST-generated first column and final newline."""
    lines = text.splitlines()
    prefix = query_id + "\t"
    if not all(line.startswith(prefix) and line.count("\t") == 15 for line in lines):
        raise ValueError("unexpected BLAST row layout or query identifier")
    return "\n".join(line[len(prefix):] for line in lines)


def evaluate(job):
    number, row, config = job
    sp = spec.spec_params_for_profile(config["specificity_profile"])
    sp.num_threads = config["threads"]
    sp.min_product = config["check_size_min"]
    sp.max_product = config["check_size_max"]
    genome = Genome(config["genome"])
    primers = {"F": row["forward"], "R": row["reverse"]}
    parser = spec._priming_sites_from_output
    cached, identical, comparisons = {}, {}, {}

    def parse(sequence, name, output, params, genome):
        if sequence != primers[name] or params != sp:
            raise ValueError("unexpected parser inputs")
        if name not in cached:
            rows = canonical_rows(output, "PBO%08d" % list(primers).index(name))
            result = parser(sequence, name, output, params, genome)
            cached[name] = rows, copy.deepcopy(result)
            return result
        rows, result = cached[name]
        identical[name] = canonical_rows(output, "primer") == rows
        if not identical[name] or config["independent"]:
            replayed = parser(sequence, name, output, params, genome)
            comparisons[name] = replayed == result
            return replayed
        comparisons[name] = True
        return result

    def legacy(pool, db, params, blastn, genome):
        sites, stats = [], {}
        for name, sequence in pool.items():
            found, stats[name] = spec.priming_sites_with_stats(
                sequence, name, db, params, blastn, genome)
            sites.extend(found)
        return sites, stats

    def run():
        return spec.pair_specificity(
            primers["F"], primers["R"], config["db"], sp=sp, genome=genome,
            thermo_params=thermo.ThermoParams(), thermo_gate=True)

    with genome.read_session(), patch.object(spec, "_priming_sites_from_output", parse):
        batch = run()
        with patch.object(spec, "screen_primers_with_stats", legacy):
            single = run()
    if identical.keys() != primers.keys():
        raise RuntimeError("missing primer comparison")
    products = sorted([p.size, f"{p.subject}:{p.start}-{p.end}"]
                      for p in batch["on_target"] + batch["off_target"])
    stats = [value[1][1] for value in cached.values()]
    return {
        "panel_row": number,
        "raw_rows": sum(s.raw_blast_hits for s in stats),
        "identical_primer_inputs": sum(identical.values()),
        "sites": sum(s.priming_sites for s in stats),
        "realignment_failures": sum(s.realignment_failures for s in stats),
        "malformed": sum(s.malformed_rows for s in stats),
        "sites_metadata_equal": all(comparisons.values()),
        "pair_result_equal": batch == single,
        "search_complete": batch["search_complete"],
        "unresolved_thermo": sum(batch["thermo_site_stats"]["unresolved_per_primer"].values()),
        "products": len(products),
        "saved_oss_equal": products == sorted(row["oss"]),
        "saved_oss_unique_intervals_equal": set(map(tuple, products)) == set(map(tuple, row["oss"])),
        "historical_ps2_difference": sorted(row["oss"]) != sorted(row["ps2"]),
    }


def main():
    import primer3
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--db", required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--independent", action="store_true",
                    help="realign both arms even when all routed rows match")
    args = ap.parse_args()
    panel = json.loads(PANEL.read_text())
    provenance = json.loads(PROVENANCE.read_text())
    verify_reference(args.genome, args.db, provenance)
    if not (panel["thermo"] and thermo.available() and len(panel["rows"]) == 40
            and all(r["designed"] for r in panel["rows"])):
        ap.error("expected 40 designed pairs and available thermodynamics")
    config = {k: panel[k] for k in ("specificity_profile", "check_size_min", "check_size_max")}
    config.update(genome=args.genome, db=args.db, independent=args.independent,
                  threads=provenance["threads_per_tool"])
    jobs = [(n, row, config) for n, row in enumerate(panel["rows"], 1)]
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for result in executor.map(evaluate, jobs):
            rows.append(result)
            print(json.dumps(result), file=sys.stderr, flush=True)
    totals = {name: sum(r[name] for r in rows) for name in rows[0] if name != "panel_row"}
    print(json.dumps({
        "pairs": len(rows), "panel_sha256": hashlib.sha256(PANEL.read_text().encode()).hexdigest(),
        "fasta_sha256": provenance["uncompressed_fasta_sha256"],
        "threads_per_blast": config["threads"], "workers": args.workers,
        "independent_realignment": args.independent,
        "primer3_py": primer3.__version__,
        "blastn": subprocess.check_output(["blastn", "-version"], text=True).splitlines()[0],
        "totals": totals,
    }, indent=2))
    return int(not all(r["identical_primer_inputs"] == 2 and r["sites_metadata_equal"]
                       and r["pair_result_equal"] and r["saved_oss_equal"] for r in rows))


if __name__ == "__main__":
    sys.exit(main())
