"""Compare shared CUDA nomination with one complete search per hypothesis."""
import json
from contextlib import contextmanager

import pytest

from primerblast_oss import cli, parallel_blast, specificity as spec, thermo
from primerblast_oss.errors import CudaExecutionError
from primerblast_oss.genome import revcomp
from primerblast_oss.primer_evidence import oligo_hypotheses
from test_cuda_realign import Reference, fake_process, hsp


F, R, PAL = "ACGTTGCA", "TCGATCCC", "ACGTACGT"


@pytest.fixture
def screening(monkeypatch):
    searches, evaluations = [], []
    reference, positions = "", {}
    for seq in (F, R, PAL, revcomp(F), revcomp(R)):
        positions[seq] = len(reference) + 1
        changed = ("C" if seq[0] == "A" else "A") + seq[1:]
        reference += changed + "T"*12 + seq + "T"*40 + revcomp(seq) + "T"*10
    genomes = {db: Reference(reference) for db in ("one", "two")}

    def rows(queries, db):
        searches.append((db, list(queries.values())))
        for i, (name, seq) in reversed(list(enumerate(queries.items()))):
            qid = "PBO%08d" % i
            start = positions[seq]
            lines = [hsp(qid, start+75, start+68), hsp(qid, start, start+7),
                     hsp(qid, start+20, start+27), hsp(qid, start, start+7)]
            if db == "two":
                lines = [] if seq == F else lines[1:2]
            if seq == revcomp(R):
                lines += [qid + "\tbroken", hsp(qid, subject="missing")]
            yield qid, name, lines

    def blast(queries, db, *_):
        groups = list(rows(queries, db))
        return ("\n".join(line for _, _, lines in groups for line in lines),
                {qid: name for qid, name, _ in groups})

    @contextmanager
    def blocks(queries, db, *_):
        yield ((name, [line]) for _, name, lines in rows(queries, db) for line in lines)

    def evaluate(seq, target, _):
        evaluations.append((seq, target))
        # Some evaluations fail after a successful call for the same site.
        i = len(evaluations)
        return None if i % 3 == 0 else thermo.SiteThermo(40+i, -1, -2, i % 4 != 0)

    monkeypatch.setattr(spec, "_detect_blastn", lambda _: "fixture")
    monkeypatch.setattr(spec, "_run_blast_batch", blast)
    monkeypatch.setattr(parallel_blast, "blast_blocks", blocks)
    monkeypatch.setattr(thermo, "available", lambda: True)
    monkeypatch.setattr(thermo, "evaluate", evaluate)
    monkeypatch.setattr(cli, "_thermo_setup", lambda a: (genomes, False if a.no_thermo else None, True))
    return genomes, searches, evaluations, fake_process(monkeypatch)


@pytest.mark.parametrize("fmt,processes", [("json", 1), ("text", 3), ("tsv", 2)])
def test_cli_preserves_bytes_warnings_order_and_thermo(monkeypatch, capsys, screening, fmt, processes):
    _, searches, evaluations, children = screening
    args = ["check", "--forward", F, "--reverse", R, "--input-orientation", "auto",
            "--db", "one", "--db", "two", "--format", fmt, "--show-sequence-forms"]
    sp = spec.SpecParams(high_copy_hit_threshold=4).with_cuda_realign(blast_processes=processes)
    # Keep CUDA options identical while exercising the independent CLI branch.
    monkeypatch.setattr(cli, "_spec_from_args", lambda a: sp)
    assert cli.main(args) == 0
    expected = capsys.readouterr()
    expected_thermo = evaluations[:]
    assert len(searches) == len(children) == 8 and expected_thermo
    searches.clear()
    evaluations.clear()
    children.clear()
    assert cli.main(args + ["--cuda-realign"]) == 0
    actual = capsys.readouterr()
    assert actual == expected and evaluations == expected_thermo
    assert searches == [(db, [F, R, revcomp(R), revcomp(F)]) for db in ("one", "two")]
    assert len(children) == 2
    if fmt == "json":
        rows = json.loads(actual.out)["results"]
        assert [r["db"] for r in rows] == ["one", "two"] * 4
        assert any(r["products"] for r in rows)
        assert any(r["high_copy_primers"] for r in rows)
        assert any(not r["search_complete"] for r in rows)


@pytest.mark.parametrize("primers,distinct", [
    ({"F": F, "R": F}, 4), ({"PBO00000000": F, "copy β": revcomp(F)}, 4),
    ({"F": PAL, "R": R}, 3), ({"R": R}, 2),
])
def test_independent_products_and_diagnostics_for_shared_sequences(screening, primers, distinct):
    genomes, searches, _, _ = screening
    pools = oligo_hypotheses(primers, "auto")
    sp = spec.SpecParams().with_cuda_realign()
    genome = genomes["one"]
    shared = spec._screen_orientations(pools, "one", sp, None, genome)
    assert len(searches) == 1 and len(searches[0][1]) == distinct
    for pool in pools:
        result = spec._orientation_pcr(pool, "one", sp, shared, genome, False, True)
        expected = spec.in_silico_pcr(pool, "one", sp, genome=genome, thermo_params=False)
        assert result == expected
        assert list(result["sites_per_primer"]) == list(primers)
        if pool.get("F") == pool.get("R") == F:
            assert {a.orientation for a in result["products"]} == {"F/F", "F/R", "R/F", "R/R"}


@pytest.mark.parametrize("flag,primer", [("auto", PAL), ("as_supplied", F)])
def test_single_hypothesis_keeps_original_call(monkeypatch, capsys, screening, flag, primer):
    monkeypatch.setattr(spec, "_screen_orientations", lambda *_: pytest.fail("unexpected shared search"))
    assert cli.main(["check", "--primer", primer, "--db", "one", "--cuda-realign",
                     "--input-orientation", flag, "--format", "json"]) == 0
    assert len(json.loads(capsys.readouterr().out)["results"]) == 1


def test_failure_in_second_reference_does_not_emit_partial_results(monkeypatch, capsys, screening):
    def fail(*_):
        raise CudaExecutionError("fixture failure")
    original = spec._screen_orientations
    monkeypatch.setattr(spec, "_screen_orientations",
                        lambda *a: fail() if a[1] == "two" else original(*a))
    with pytest.raises(SystemExit) as stopped:
        cli.main(["check", "--forward", F, "--reverse", R, "--cuda-realign",
                  "--input-orientation", "auto", "--db", "one", "--db", "two"])
    output = capsys.readouterr()
    assert stopped.value.code == 2 and not output.out and "fixture failure" in output.err
