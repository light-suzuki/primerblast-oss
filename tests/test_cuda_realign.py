"""Synthetic windows and a local executable protocol double. No CUDA requirement."""
import io
import sys
from dataclasses import replace

import pytest

from primerblast_oss import CudaRealignError, assay, cli, cuda_realign as cuda, specificity as spec
from primerblast_oss.errors import BlastError, MalformedInputError, ToolMissingError
from primerblast_oss.genome import Genome, revcomp


class Reference:
    def __init__(self, sequence):
        self.sequence = sequence

    def resolve_name(self, name):
        if name == "missing":
            raise KeyError(name)
        return "reference"

    def length(self, name):
        return len(self.sequence)

    def fetch(self, name, low, high, strand):
        assert name == "reference"
        seq = self.sequence[low - 1:high]
        return seq if strand == "+" else revcomp(seq)


def hsp(q, start=5, end=12, subject="alias"):
    return "\t".join([q, subject, "90", "8", "1", "0", "1", "8",
                      str(start), str(end), "0.1", "10", "plus" if start < end else "minus",
                      "ACGTTGCA", "ACGATGCA", "8"])


class Process:
    """Return fixture alignments on each complete input batch."""
    def __init__(self, command, transform, oracle, code=0):
        self.command, self.code = command, code
        self.output = io.BytesIO()
        self.stdin = io.BytesIO()
        self.stdout = self
        self.killed = False
        self.end = False
        self.sizes = []

        def produce():
            data = self.stdin.getvalue()
            if not data:
                return
            self.stdin.seek(0)
            self.stdin.truncate()
            rows = []
            for line in data.decode().splitlines():
                primer, target = line.split("\t")
                fit = oracle(primer, target)
                rows.append("\t".join(map(str, fit)) + "\n")
            self.sizes.append(len(rows))
            self.output = io.BytesIO(transform("".join(rows).encode()))

        self.stdin.flush = produce

    def readline(self, limit):
        return self.output.readline(limit)

    def read(self, n):
        return self.output.read(n)

    def close(self):
        self.output.close()

    def poll(self):
        return self.code if self.end else None

    def wait(self):
        self.end = True
        return self.code

    def kill(self):
        self.killed = True


def fake_process(monkeypatch, transform=lambda payload: payload, code=0):
    children = []
    oracle = spec._fitting_align_primer.__wrapped__

    def spawn(command, **kwargs):
        child = Process(command, transform, oracle, code)
        children.append(child)
        return child

    monkeypatch.setattr(cuda.subprocess, "Popen", spawn)
    monkeypatch.setattr(spec, "_fitting_align_primer",
                        lambda *_: pytest.fail("unexpected host fitting after GPU opt-in"))
    return children


def test_one_child_for_many_primers_keeps_order_aliases_and_limits(monkeypatch):
    primers = {"F": "ACGTTGCA", "R": "ACGTTGCA", "no hits": "AACCTTAA"}
    genome = Reference("TTTTACGATGCA" + "G" * 10 + primers["F"] + "T" * 9 + revcomp("ACGATGCA"))
    sp = spec.SpecParams(three_prime_window=2, high_copy_hit_threshold=3)
    output = "\n".join([hsp("q1", 47, 40), hsp("q0"), hsp("q0", 23, 30),
                         hsp("q0"), hsp("q1", subject="missing"), "q1\tbroken",
                         hsp("q1").replace("\t5\t12", "\tx\t12")])
    mapping = {"q0": "F", "q1": "R", "q2": "no hits"}
    monkeypatch.setattr(spec, "_run_blast_batch", lambda *_: (output, mapping))
    expected = spec.screen_primers_with_stats(primers, "db", sp, "blastn", genome)
    assert len(expected[0]) == 3
    assert expected[1]["F"].high_copy
    assert expected[1]["R"].malformed_rows == 2
    assert expected[1]["R"].realignment_failures == 1
    monkeypatch.setattr(cuda, "BATCH_SIZE", 2)
    children = fake_process(monkeypatch)
    fast = sp.with_cuda_realign("my gpublast", 2)
    actual = spec.screen_primers_with_stats(primers, "db", fast, "blastn", genome)
    assert actual == expected
    assert "gpublast_bin" not in vars(sp)
    assert replace(fast, num_threads=2).cuda_device == 2
    child, = children
    assert child.command == ["my gpublast", "primer-fit", "-q", "-", "--device", "2",
                             "--batch-size", "2"]
    assert child.sizes == [2, 1]
    assert child.end and not child.killed


def test_realignment_disabled_for_nominated_exact_repeat(monkeypatch):
    children = fake_process(monkeypatch)
    found, stats = spec._priming_sites_from_output(
        "ACACACAC", "F", hsp("q", 5, 12), spec.SpecParams().with_cuda_realign(),
        Reference("AC" * 10))
    assert not children
    assert stats.realigned_sites == 1 and found[0].end5 == 5


def test_indexed_reference_is_opened_once_and_closed_on_failure(tmp_path, monkeypatch):
    fasta = tmp_path / "reference.fa"
    fasta.write_bytes(b">alias\nTTTTACGATGCATTTT\n")
    (tmp_path / "reference.fa.fai").write_text("alias\t16\t7\t16\t17\n")
    genome = Genome(str(fasta))
    handles = []

    def counted_open(path, mode):
        handle = open(path, mode)
        handles.append(handle)
        return handle

    monkeypatch.setattr("primerblast_oss.genome.open", counted_open, raising=False)
    fake_process(monkeypatch, code=1)
    with pytest.raises(BlastError, match="unsuccessfully"):
        spec._priming_sites_from_output("ACGTTGCA", "F", "\n".join([hsp("q")] * 7),
                                        spec.SpecParams().with_cuda_realign(), genome)
    assert len(handles) == 1 and handles[0].closed


@pytest.mark.parametrize("thermo", [None, False])
def test_blast_batch_size_bounds_lifetime_and_preserves_products(monkeypatch, thermo):
    seq = "ACGTTGCA"
    genome = Reference("T" * 4 + "ACGATGCA" + "G" * 50 + revcomp("ACGATGCA"))
    primers = {"F": seq, "R": seq}
    calls = []

    def blast(primers, db, sp, executable, offset):
        calls.append((executable, list(primers), offset))
        mapping = {name: name for name in primers}
        return "\n".join(hsp(q) if q == "F" else hsp(q, 70, 63) for q in mapping), mapping

    monkeypatch.setattr(spec, "_run_blast_batch", blast)
    monkeypatch.setattr(spec, "_detect_blastn", lambda *_: "original-blastn")
    sp = spec.SpecParams()
    expected = spec.in_silico_pcr(primers, "db", sp, genome=genome,
                                  thermo_params=thermo, batch_size=1)
    if thermo is False:
        assert expected["n_products"] == 1
    baseline = list(calls)
    calls.clear()
    monkeypatch.setattr(cuda, "BATCH_SIZE", 1)
    children = fake_process(monkeypatch)
    actual = spec.in_silico_pcr(primers, "db", sp.with_cuda_realign(), genome=genome,
                               thermo_params=thermo, batch_size=1)
    assert actual == expected
    assert calls == baseline
    assert [c.sizes for c in children] == [[1], [1]]


@pytest.mark.parametrize("transform", [
    lambda _data: b"",
    lambda data: data + data,
    lambda data: data.rstrip(b"\n"),
    lambda _data: b"bad\trow\n",
    lambda _data: b"x" * 600 + b"\n",
    lambda _data: b"ACGTTGCA\tACGATGCA\t0\t1000\n",
    lambda _data: b"ACGTTGCA\tACGATGCA\t2\t1\n",
    lambda _data: b"ACGTTGCA\tACGTTGCA\t3\t11\n",
    lambda _data: b"ACTTTGCA\tACGATGCA\t3\t11\n",
    lambda _data: b"ACGT-TGCA\tACGA-TGCA\t3\t11\n",
    lambda _data: b"\xff\tA\t0\t1\n",
])
def test_reject_bad_child_output(monkeypatch, transform):
    children = fake_process(monkeypatch, transform=transform)
    with pytest.raises(BlastError, match="primer-fit"):
        spec._priming_sites_from_output("ACGTTGCA", "F", hsp("q"),
                                        spec.SpecParams().with_cuda_realign(),
                                        Reference("T" * 4 + "ACGATGCA" + "T" * 4))
    child, = children
    assert child.end and child.output.closed


def test_nonzero_after_complete_output_is_fatal(monkeypatch):
    fake_process(monkeypatch, code=1)
    with pytest.raises(BlastError, match="unsuccessfully"):
        with cuda.CudaFitter("gpublast", 0) as session:
            session.fit([("ACGT", "ATGT")], final=True)


def test_missing_program_and_reference_are_fatal():
    with pytest.raises(ToolMissingError, match="gpublast") as error:
        with cuda.CudaFitter("missing-gpublast-that-does-not-exist", 0) as session:
            session.fit([("ACGT", "ATGT")], final=True)
    assert isinstance(error.value, CudaRealignError)
    with pytest.raises(MalformedInputError, match="matching genome") as error:
        spec.screen_primers_with_stats({"F": "ACGT"}, "db", spec.SpecParams().with_cuda_realign(),
                                       "blastn", genome=None)
    assert isinstance(error.value, CudaRealignError)


@pytest.mark.parametrize("q,t", [("", "A"), ("A", ""), ("A\tT", "A"), ("漢", "T"),
                                  ("A" * 65, "A"), ("A", "T" * 129)])
def test_invalid_input_before_child(monkeypatch, q, t):
    children = fake_process(monkeypatch)
    with pytest.raises(MalformedInputError):
        with cuda.CudaFitter("gpublast", 0) as session:
            session.fit([(q, t)], final=True)
    assert not children


def test_cli_defaults_and_explicit_request():
    parser = cli.build_parser()
    cmd = ["check", "--db", "db"]
    default = cli._spec_from_args(parser.parse_args(cmd))
    assert type(default) is spec.SpecParams
    assert "cuda_device" not in vars(default)
    args = parser.parse_args(cmd + ["--cuda-realign", "--cuda-device", "3",
                                    "--gpublast-bin", "my gpublast", "--no-thermo"])
    gpu = cli._spec_from_args(args)
    assert gpu.gpublast_bin == "my gpublast" and gpu.cuda_device == 3
    with pytest.raises(ValueError, match="FASTA"):
        cli._thermo_setup(args)
    with pytest.raises(ValueError, match="--cuda-realign"):
        cli._spec_from_args(parser.parse_args(cmd + ["--cuda-device", "2"]))
    for bad in (-1, True, "0"):
        with pytest.raises(MalformedInputError):
            default.with_cuda_realign(device=bad)
    with pytest.raises(CudaRealignError):
        default.with_cuda_realign(gpublast_bin="gpublast\0")


def test_protocol_works_with_a_live_pipe(monkeypatch):
    # Instrument only process creation. A real process verifies flush/EOF
    # across a complete chunk and a short final chunk on both OS families.
    script = (
        "import sys, itertools\n"
        "while True:\n"
        "    rows = list(itertools.islice(sys.stdin, 3))\n"
        "    if not rows: break\n"
        "    for row in rows:\n"
        "        q, t = row.strip().split('\\t')\n"
        "        print(q, t, 0, len(t), sep='\\t')\n"
        "    sys.stdout.flush()\n"
    )
    popen = cuda.subprocess.Popen
    monkeypatch.setattr(cuda.subprocess, "Popen",
                        lambda cmd, **kw: popen([sys.executable, "-c", script], **kw))
    monkeypatch.setattr(cuda, "BATCH_SIZE", 3)
    monkeypatch.setattr(cuda, "_TIMEOUT", 5)
    with cuda.CudaFitter("gpublast", 0) as session:
        pairs = [("A", "C"), ("T", "A"), ("G", "C")]
        assert session.fit(pairs, final=False) == [(q, t, 0, 1) for q, t in pairs]
        assert session.fit([("T", "C")], final=True) == [("T", "C", 0, 1)]


@pytest.mark.parametrize("command", [
    "check", "design", "multiplex-design", "tile", "sequence", "assay", "markers",
])
@pytest.mark.parametrize("failure, message", [
    ("input", "CUDA realignment requires ASCII"),
    ("missing", "CUDA realignment requires gpublast"),
    ("status", "primer-fit exited unsuccessfully"),
    ("response", "malformed gpublast primer-fit"),
])
def test_cuda_failure_exits_the_cli_without_partial_output(
        monkeypatch, tmp_path, capsys, command, failure, message):
    fasta = tmp_path / "reference.fa"
    fasta.write_bytes(b">alias\nTTTTACGATGCATTTT\n")
    (tmp_path / "reference.fa.fai").write_text("alias\t16\t7\t16\t17\n")
    out = tmp_path / "result.json"
    args = [command, "--db", "db", "--cuda-realign", "--no-thermo",
            "--format", "json", "--out", str(out)]
    if command in ("assay", "markers"):
        args.extend(["--interval", "alias:1-16", "--genome", str(fasta)])
        if command == "markers":
            args.extend(["--n-markers", "2"])
    else:
        args.extend(["--db-genome", "db=" + str(fasta),
                     "--primer" if command == "check" else "--template", "ACGTTGCA"])

    def screen(*args, **kwargs):
        sp = kwargs.get("sp") or kwargs["spec_params"]
        primer = "A" * 65 if failure == "input" else "ACGTTGCA"
        return spec._priming_sites_from_output(
            primer, "F", hsp("q"), sp, Genome(str(fasta)))

    def missing(*args, **kwargs):
        raise FileNotFoundError

    children = fake_process(monkeypatch, code=int(failure == "status"),
                            transform=lambda data: b"bad\n" if failure == "response" else data)
    if failure == "missing":
        monkeypatch.setattr(cuda.subprocess, "Popen", missing)
    monkeypatch.setattr("primerblast_oss.dimers.available", lambda: True)
    monkeypatch.setattr(cli, "in_silico_pcr", screen)
    monkeypatch.setattr(cli, "run_pipeline", screen)
    monkeypatch.setattr(cli, "design_tiling", screen)
    monkeypatch.setattr(assay, "run_assay", screen)
    with pytest.raises(SystemExit) as stopped:
        cli.main(args)
    assert stopped.value.code == 2
    assert message in capsys.readouterr().err and not out.exists()
    if failure in ("input", "missing"):
        assert not children
    else:
        assert len(children) == 1 and children[0].end


@pytest.mark.parametrize("markers", [True, False])
def test_batch_propagates_cuda_errors_but_keeps_per_target_errors(monkeypatch, markers):
    interval = assay.GenomicRegion("alias", 1, 16)
    genome = Reference("TTTTACGATGCATTTT")
    sp = spec.SpecParams().with_cuda_realign()

    def run():
        if markers:
            return assay.design_qtl_markers(interval, genome, ["db"], n_markers=2, spec_params=sp)
        return assay.run_batch([interval, interval], genome, ["db"], spec_params=sp)

    def screen(*args, **kwargs):
        return spec._priming_sites_from_output(
            primer, "F", hsp("q"), kwargs["spec_params"], genome)

    monkeypatch.setattr(assay, "run_assay", screen)
    children = fake_process(monkeypatch, transform=lambda _: b"bad\n")
    primer = "A" * 65
    with pytest.raises(MalformedInputError, match="CUDA"):
        run()
    assert not children
    primer = "ACGTTGCA"
    with pytest.raises(BlastError, match="malformed gpublast"):
        run()
    assert len(children) == 1 and children[0].end

    def local_failure(*args, **kwargs):
        raise BlastError("ordinary per-target error")

    monkeypatch.setattr(assay, "run_assay", local_failure)
    assert [r["error"] for r in run()] == ["ordinary per-target error"] * 2
    sp = spec.SpecParams()
    assert [r["error"] for r in run()] == ["ordinary per-target error"] * 2
