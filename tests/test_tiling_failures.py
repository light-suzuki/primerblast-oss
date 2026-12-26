"""A failed engine must never turn into a successful coverage report."""
import time

import pytest

from primerblast_oss import cli, design, tiling
from primerblast_oss.errors import Primer3Error, ToolMissingError
from primerblast_oss.webapp.server import JobManager


@pytest.mark.parametrize("length,starts", [
    (600, [0]), (800, [0]), (900, [0, 100]), (1250, [0, 200, 400, 450]),
])
def test_zero_pairs_shift_then_stop_at_last_window(monkeypatch, length, starts):
    seen = []

    def empty(_id, _seq, params, _bin):
        start, _ = params.included_region
        if start in seen:
            pytest.fail("retried the same empty window")
        seen.append(start)
        return [], "no candidates"

    monkeypatch.setattr(tiling, "design_primers", empty)
    assert tiling.design_tiling("synthetic", "N" * length, []) == []
    assert seen == starts


def test_missing_executable_aborts_tiling(monkeypatch):
    monkeypatch.setattr(design.shutil, "which", lambda _: None)
    with pytest.raises(ToolMissingError, match="primer3_core"):
        tiling.design_tiling("synthetic", "N" * 400, [])


@pytest.mark.parametrize("error", [OSError, AssertionError])
def test_runtime_failures_escape_tiling(monkeypatch, error):
    def fail(*args):
        raise error("synthetic failure")

    monkeypatch.setattr(tiling, "design_primers", fail)
    with pytest.raises(error, match="synthetic failure"):
        tiling.design_tiling("synthetic", "N" * 400, [])


@pytest.mark.parametrize("output", [
    "", "PRIMER_PAIR_NUM_RETURNED=oops\n=\n", "PRIMER_PAIR_NUM_RETURNED=-1\n=\n",
    "PRIMER_PAIR_NUM_RETURNED=1\n=\n",
])
def test_invalid_boulder_output_is_not_a_design_miss(monkeypatch, output):
    monkeypatch.setattr(design, "run_boulder", lambda *args: output)
    with pytest.raises(Primer3Error):
        tiling.design_tiling("synthetic", "N" * 400, [])


@pytest.mark.parametrize("mode", ["tile", "sequence"])
def test_engine_failure_aborts_cli_json_and_gui_job(monkeypatch, capsys, mode):
    def fail(*args):
        raise Primer3Error("synthetic engine failure")

    monkeypatch.setattr(tiling, "design_primers", fail)
    template = "N" * 500
    with pytest.raises(SystemExit) as exc:
        cli.main([mode, "--template", template, "--db", "synthetic", "--format", "json"])
    assert exc.value.code == 2
    captured = capsys.readouterr()
    assert "synthetic engine failure" in captured.err
    assert not captured.out

    jobs = JobManager()
    job_id = jobs.submit(mode, {"template": template, "db": ["synthetic"]})
    deadline = time.monotonic() + 5
    while jobs.get(job_id)["status"] == "running" and time.monotonic() < deadline:
        time.sleep(0.01)
    job = jobs.get(job_id)
    assert job["status"] == "error"
    assert job["error"] == "synthetic engine failure"
    assert "result" not in job
