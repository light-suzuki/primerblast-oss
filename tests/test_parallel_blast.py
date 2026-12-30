"""Parallel screening with real pipes and synthetic BLAST+/CUDA stand-ins."""
from dataclasses import replace
import math
import queue
import subprocess
import sys
import time
from types import SimpleNamespace

import pytest

from primerblast_oss import assay, cli, cuda_realign as cuda, parallel_blast as parallel
from primerblast_oss import specificity as spec
from primerblast_oss.errors import BlastError, CancelledError, CudaInputError, CudaRealignError
from test_cuda_realign import Process, Reference, hsp


PRIMER = "ACGTTGCA"
REFERENCE = Reference("TTTTACGATGCA" + "G" * 10 + PRIMER + "T" * 9 + "TGCATCGT")
BLAST = "fixture-blastn"
GPU = "fixture-gpu"


def pool(count):
    return {"label %d/β" % i: PRIMER for i in range(count)}


def rows(qid):
    i = int(qid[3:])
    if i == 2:
        return []
    out = [hsp(qid, 47, 40), hsp(qid), hsp(qid, 23, 30), hsp(qid)]
    if i % 3 == 0:
        out.extend([hsp(qid, subject="missing"), qid + "\tbroken"])
    return out


def expected(primers, options):
    mapping = {"PBO%08d" % i: name for i, name in enumerate(primers)}
    return spec._parse_rows(primers, {name: rows(qid) for qid, name in mapping.items()},
                            options, REFERENCE)


class Mocks:
    """Use real pipes for BLAST doubles and a deterministic fitting double."""

    def __init__(self, monkeypatch, tmp_path, mode="normal"):
        self.children = []
        self.queries = []
        self.gpu = []
        self.blast_path = BLAST
        self.gpu_path = GPU
        self.mode = mode
        self.signal = tmp_path / "gpu-started"
        self.popen = subprocess.Popen
        self.oracle = spec._fitting_align_primer.__wrapped__
        monkeypatch.setattr(subprocess, "Popen", self.spawn)
        monkeypatch.setattr(parallel, "_CHUNK", 19)
        monkeypatch.setattr(cuda, "BATCH_SIZE", 3)
        monkeypatch.setattr(spec, "_fitting_align_primer",
                            lambda *_: pytest.fail("silent host fallback"))

    def spawn(self, command, **opts):
        if command[0] == self.gpu_path:
            self.signal.touch()
            transform = (lambda _: b"bad\n") if self.mode == "gpu-error" else (lambda b: b)
            device = Process(command, transform, self.oracle)
            self.gpu.append(device)
            return device
        assert command[0] == self.blast_path
        inp = opts["stdin"]
        query = inp.read().decode().splitlines()
        inp.seek(0)
        assert all(seq == PRIMER for seq in query[1::2])
        names = [name[1:] for name in query[::2]]
        self.queries.append((names, command))
        n = len(self.children)
        if n == 1 and self.mode == "spawn":
            raise FileNotFoundError("missing executable")
        # Reverse the per-shard order and cut CRLF lines even through field names.
        payload = "\r\n".join(line for name in names[::-1] for line in rows(name)).encode()
        script = "import time,sys,pathlib\n"
        script += "assert sys.argv[2:] == " + ascii(command) + "\n"
        if self.mode in ("cancel", "spawn") or (n and self.mode in (
                "wrong", "status", "gpu-error", "invalid", "oversize", "partial")):
            script += "time.sleep(15)\n"
        elif self.mode == "status":
            script += ("sys.stderr.write('warning\\n' * 65536); sys.stderr.flush()\n"
                       "time.sleep(0.12); sys.exit('fixture worker failed')\n")
        elif self.mode == "wrong":
            script += "sys.stdout.buffer.write(b'PBO00000001\\twrong worker\\n')\n"
        elif self.mode == "partial":
            script += "sys.stdout.buffer.write(b'PBO');sys.stdout.buffer.flush();time.sleep(15)\n"
        elif self.mode == "oversize":
            script += "sys.stdout.buffer.write(b'A' * 2048)\n"
        elif self.mode == "invalid":
            script += "sys.stdout.buffer.write(b'PBO00000000\\t\\xff\\n')\n"
        elif self.mode == "flood":
            script += "sys.stdout.buffer.write((sys.stdin.buffer.readline()[1:-1]+b'\\trow\\n')*4096)\n"
        elif self.mode == "empty":
            script += "sys.stderr.write('warning\\n' * 65536)\n"
        else:
            script += f"sys.stdout.buffer.write({payload!r});sys.stdout.buffer.flush()\n"
            if self.mode == "overlap":
                # Exiting requires a CUDA launch before EOF. A collect-all
                # implementation would time out instead of seeing the signal.
                script += ("until=time.monotonic()+8\n"
                           "while not pathlib.Path(sys.argv[1]).is_file():\n"
                           "    if time.monotonic()>until: sys.exit('GPU did not overlap')\n"
                           "    time.sleep(.01)\n")
        child = self.popen([sys.executable, "-B", "-c", script, str(self.signal), *command], **opts)
        self.children.append(child)
        return child

    def check_cleanup(self):
        assert all(child.poll() is not None and child.stdout.closed for child in self.children)
        assert all(child.end and child.output.closed for child in self.gpu)


@pytest.mark.parametrize("procs,threads,count,batch_size", [
    (4, 11, 9, None), (8, 24, 17, None), (8, 3, 11, None), (4, 8, 10, 5), (8, 24, 2, None),
    (8, 1, 5, None), (8, 12, 1, None), (8, 17, 7, 3),
])
def test_parallel_equivalence(monkeypatch, tmp_path, procs, threads, count, batch_size):
    primers = pool(count)
    sp = spec.SpecParams(num_threads=threads, high_copy_hit_threshold=5)
    reference = expected(primers, sp)
    mocks = Mocks(monkeypatch, tmp_path)
    options = sp.with_cuda_realign(GPU, blast_processes=procs)
    sites, stats = spec.screen_primers_with_stats(primers, "db", options, BLAST, REFERENCE,
                                                  batch_size=batch_size)
    assert sites == [s for name in primers for s in reference[name][0]]
    assert list(stats) == list(primers)
    assert stats == {name: reference[name][1] for name in primers}
    assert stats[list(primers)[0]].malformed_rows == 1
    assert stats[list(primers)[0]].realignment_failures == 1
    size = batch_size or count
    workers = min(size, threads, procs)
    assert len(mocks.gpu) == math.ceil(count / size)
    assert len(mocks.queries) == sum(min(workers, count - start) for start in range(0, count, size))
    for i in range(0, len(mocks.queries), workers):
        group = mocks.queries[i:i + workers]
        allocated = [int(cmd[cmd.index("-num_threads") + 1]) for _, cmd in group]
        assert sum(allocated) == threads
        for (_, cmd), n in zip(group, allocated):
            assert cmd == spec._blast_command("db", replace(sp, num_threads=n), BLAST)
        start = i // workers * size
        assert sorted(qid for ids, _ in group for qid in ids) == [
            "PBO%08d" % index for index in range(start, min(count, start + size))]
    mocks.check_cleanup()


def test_fit_can_start_before_any_blast_process_exits(monkeypatch, tmp_path):
    mocks = Mocks(monkeypatch, tmp_path, "overlap")
    options = spec.SpecParams().with_cuda_realign(GPU, blast_processes=4)
    sites, stats = spec.screen_primers_with_stats(pool(8), "db", options, BLAST, REFERENCE)
    assert sites and stats and len(mocks.gpu) == 1
    mocks.check_cleanup()


@pytest.mark.parametrize("mode,kind,detail", [
    ("status", BlastError, "fixture worker failed"),
    ("wrong", BlastError, "unknown query id"),
    ("cancel", CancelledError, "cancelled"),
    ("spawn", BlastError, "unable to start"),
    ("gpu-error", CudaRealignError, "malformed"),
    ("partial", parallel.ParallelBlastError, "timed out"),
    ("invalid", parallel.ParallelBlastError, "UTF-8"),
    ("oversize", parallel.ParallelBlastError, "oversized"),
])
def test_fail_fast_cancels_all_children(monkeypatch, tmp_path, mode, kind, detail):
    mocks = Mocks(monkeypatch, tmp_path, mode)
    if mode == "partial":
        monkeypatch.setattr(parallel, "_IDLE_TIMEOUT", .3)
    if mode == "oversize":
        monkeypatch.setattr(parallel, "_MAX_FRAGMENT", 128)
    options = spec.SpecParams().with_cuda_realign(GPU, blast_processes=4)
    start = time.monotonic()
    with pytest.raises(kind, match=detail):
        spec.screen_primers_with_stats(pool(8), "db", options, BLAST, REFERENCE,
            cancel_check=lambda: mode == "cancel" and len(mocks.children) == 4)
    assert time.monotonic() - start < 8
    mocks.check_cleanup()


def test_cli_and_validation():
    parser = cli.build_parser()
    cmd = ["check", "--db", "db", "--blast-processes", "8"]
    with pytest.raises(ValueError, match="cuda-realign"):
        cli._spec_from_args(parser.parse_args(cmd))
    sp = cli._spec_from_args(parser.parse_args(cmd + ["--cuda-realign"]))
    assert sp.blast_processes == 8
    assert spec.SpecParams().with_cuda_realign().blast_processes == 1
    for bad in (0, 9, -1, True, 1.4):
        with pytest.raises(CudaInputError):
            spec.SpecParams().with_cuda_realign(blast_processes=bad)
    with pytest.raises(CudaInputError):
        spec.SpecParams(num_threads=0).with_cuda_realign(blast_processes=4)


@pytest.mark.parametrize("path", [r"C:\test folder\α & β", "/test folder/α & β"])
def test_opaque_paths_reach_the_subprocess(monkeypatch, tmp_path, path):
    mocks = Mocks(monkeypatch, tmp_path)
    mocks.blast_path = path + "/blastn"
    mocks.gpu_path = path + "/gpublast"
    options = spec.SpecParams().with_cuda_realign(mocks.gpu_path, blast_processes=2)
    spec.screen_primers_with_stats(pool(3), path + "/db", options, mocks.blast_path, REFERENCE)
    assert all(cmd[cmd.index("-db") + 1] == '"' + path + '/db"' for _, cmd in mocks.queries)
    assert mocks.gpu[0].command[0] == mocks.gpu_path
    mocks.check_cleanup()


@pytest.mark.parametrize("bad", ["", "A" * 65, "AC\n>T", "漢", None, "\0"])
@pytest.mark.parametrize("processes", [1, 4])
def test_invalid_sequence_aborts_before_launch(monkeypatch, tmp_path, bad, processes):
    mocks = Mocks(monkeypatch, tmp_path)
    options = spec.SpecParams().with_cuda_realign(GPU, blast_processes=processes)
    with pytest.raises(CudaInputError):
        spec.priming_sites_with_stats(bad, "R", "db", options, BLAST, REFERENCE)
    with pytest.raises(CudaInputError):
        spec.screen_primers_with_stats({"F": PRIMER, "R": bad}, "db", options, BLAST, REFERENCE)
    with pytest.raises(CudaInputError):
        spec.screen_primers_with_stats({"F": PRIMER, "R": bad}, "db", options, BLAST,
                                       REFERENCE, batch_size=1)
    assert not mocks.children and not mocks.gpu


def test_no_hits_does_not_start_gpu_or_block_on_stderr(monkeypatch, tmp_path):
    mocks = Mocks(monkeypatch, tmp_path, "empty")
    options = spec.SpecParams().with_cuda_realign(GPU, blast_processes=4)
    sites, stats = spec.screen_primers_with_stats(pool(8), "db", options, BLAST, REFERENCE)
    assert not sites and all(s.raw_blast_hits == 0 for s in stats.values())
    assert len(stats) == 8 and not mocks.gpu
    mocks.check_cleanup()


@pytest.mark.parametrize("pair", [True, False])
def test_cancel_reaches_nested_parallel_calls(monkeypatch, tmp_path, pair):
    mocks = Mocks(monkeypatch, tmp_path, "cancel")
    monkeypatch.setattr(spec, "_detect_blastn", lambda *_: BLAST)
    options = spec.SpecParams().with_cuda_realign(GPU, blast_processes=2)
    kwargs = dict(sp=options, genome=REFERENCE, cancel_check=lambda: len(mocks.children) == 2)
    with pytest.raises(CancelledError):
        if pair:
            spec.pair_specificity(PRIMER, PRIMER, "db", **kwargs)
        else:
            spec.in_silico_pcr(pool(5), "db", **kwargs)
    assert len(mocks.children) == 2 and not mocks.gpu
    mocks.check_cleanup()


def test_slow_consumer_backpressure_and_cleanup(monkeypatch, tmp_path):
    mocks = Mocks(monkeypatch, tmp_path, "flood")
    monkeypatch.setattr(parallel, "_CHUNK", 512)
    options = spec.SpecParams().with_cuda_realign(GPU, blast_processes=2)
    queues = []
    constructor = queue.Queue

    def observed_queue(*args, **kwargs):
        result = constructor(*args, **kwargs)
        queues.append(result)
        return result

    monkeypatch.setattr(parallel.queue, "Queue", observed_queue)
    clock = SimpleNamespace(monotonic=time.monotonic)
    monkeypatch.setattr(parallel, "time", clock)
    with parallel.blast_blocks(pool(2), "db", options, BLAST, 0) as blocks:
        first = next(blocks)
        deadline = time.monotonic() + 5
        while not queues[0].full() and time.monotonic() < deadline:
            time.sleep(.01)
        assert queues[0].full() and queues[0].maxsize == 4
        clock.monotonic = lambda: time.monotonic() + parallel._IDLE_TIMEOUT + 1
        assert len(first[1]) + sum(len(lines) for _, lines in blocks) == 8192
    mocks.check_cleanup()


def test_failed_shard_is_fatal_even_in_marker_batches(monkeypatch, tmp_path):
    mocks = Mocks(monkeypatch, tmp_path, "status")
    options = spec.SpecParams().with_cuda_realign(GPU, blast_processes=4)

    def screen(*args, **kwargs):
        return spec.screen_primers_with_stats(pool(8), "db", kwargs["spec_params"], BLAST, REFERENCE)

    monkeypatch.setattr(assay, "run_assay", screen)
    with pytest.raises(CudaRealignError, match="fixture worker failed"):
        assay.design_qtl_markers(assay.GenomicRegion("alias", 1, 100), REFERENCE,
                                 ["db"], n_markers=2, spec_params=options)
    assert 1 <= len(mocks.children) <= 4
    mocks.check_cleanup()
