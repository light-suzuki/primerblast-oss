"""Bounded local TSV transport for GPUBLAST's CUDA primer-fit command."""
from __future__ import annotations

import subprocess
import tempfile
import threading
from typing import List, Sequence, Tuple

from .errors import CudaExecutionError, CudaInputError, CudaToolMissingError

# The child flushes a complete batch and waits for more input. Close stdin
# before reading a shorter last batch. Each BLAST batch owns one child.
BATCH_SIZE = 16384
_TIMEOUT = 120
_MAX_LINE = 2 * (64 + 128) + 16
Fit = Tuple[str, str, int, int]


def validate_primer(primer: str) -> None:
    if (not isinstance(primer, str) or not 1 <= len(primer) <= 64
            or not primer.isascii() or not primer.isalpha()):
        raise CudaInputError("CUDA realignment requires ASCII letters, primer length 1..64")


def _parse_fit(line: bytes, primer: str, target: str, row: int) -> Fit:
    columns = line.rstrip(b"\r\n").split(b"\t")
    if (len(columns) != 4 or not line.endswith(b"\n") or len(line) > _MAX_LINE
            or not columns[2].isdigit() or not columns[3].isdigit()):
        raise CudaExecutionError("Missing or malformed gpublast primer-fit output at row %d" % row)
    start, end = int(columns[2]), int(columns[3])
    try:
        aq, at = columns[0].decode("ascii"), columns[1].decode("ascii")
    except UnicodeDecodeError:
        raise CudaExecutionError("Non-ASCII gpublast primer-fit output at row %d" % row) from None
    if (not 0 <= start < end <= len(target) or len(aq) != len(at)
            or aq.replace("-", "") != primer.upper()
            or at.replace("-", "") != target[start:end].upper()
            or ("-" in aq and "-" in at and any(x == y == "-" for x, y in zip(aq, at)))):
        raise CudaExecutionError("Inconsistent gpublast primer-fit alignment at row %d" % row)
    return aq, at, start, end


class CudaFitter:
    """Start on the first non-exact candidate. Clean up even on parser errors."""

    def __init__(self, executable: str, device: int):
        self.command = [executable, "primer-fit", "-q", "-", "--device", str(device),
                        "--batch-size", str(BATCH_SIZE)]
        self.process = None
        self.errors = None
        self.count = 0

    def __enter__(self):
        return self

    def _start(self):
        try:
            self.errors = tempfile.TemporaryFile()
        except OSError as error:
            raise CudaExecutionError("Cannot capture gpublast primer-fit diagnostics: %s" % error) from error
        try:
            self.process = subprocess.Popen(
                self.command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=self.errors)
        except FileNotFoundError:
            raise CudaToolMissingError(
                "CUDA realignment requires gpublast. Set --gpublast-bin.") from None
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            raise CudaExecutionError("Cannot start gpublast primer-fit: %s" % error) from error

    def fit(self, pairs: Sequence[Tuple[str, str]], *, final: bool) -> List[Fit]:
        if not pairs and self.process is None:
            return []
        if len(pairs) > BATCH_SIZE or (not final and len(pairs) != BATCH_SIZE):
            raise CudaInputError("Incorrect primer-fit batch size")
        payload = bytearray()
        for primer, target in pairs:
            validate_primer(primer)
            if (not isinstance(target, str) or not 1 <= len(target) <= 128
                    or not target.isascii() or not target.isalpha()):
                raise CudaInputError("CUDA realignment requires ASCII letters, reference window length 1..128")
            payload.extend((primer + "\t" + target + "\n").encode("ascii"))
        if self.process is None:
            self._start()
        child = self.process
        # A stalled or incompatible command must not leave the reader waiting
        # for a row while the child waits for another input batch.
        expired = threading.Event()

        def abort():
            expired.set()
            child.kill()

        watchdog = threading.Timer(_TIMEOUT, abort)
        try:
            watchdog.start()
        except RuntimeError as error:
            raise CudaExecutionError("Cannot start gpublast primer-fit timeout guard") from error
        try:
            if payload:
                child.stdin.write(payload)
                child.stdin.flush()
            if final:
                child.stdin.close()
            results = []
            for primer, target in pairs:
                self.count += 1
                line = child.stdout.readline(_MAX_LINE + 1)
                results.append(_parse_fit(line, primer, target, self.count))
            if final:
                if child.stdout.read(1):
                    raise CudaExecutionError("Unexpected extra gpublast primer-fit output")
                if child.wait() != 0:
                    raise CudaExecutionError("gpublast primer-fit exited unsuccessfully")
            return results
        except (OSError, ValueError, CudaExecutionError) as error:
            if expired.is_set():
                raise CudaExecutionError("gpublast primer-fit timed out") from error
            if child.poll() is not None:
                try:
                    self.errors.seek(0)
                    detail = self.errors.read(512).decode(errors="replace").strip()
                except OSError:
                    detail = ""
                if detail:
                    raise CudaExecutionError("gpublast primer-fit failed: %s" % detail) from error
            if not isinstance(error, CudaExecutionError):
                raise CudaExecutionError("gpublast primer-fit communication failed") from error
            raise
        finally:
            watchdog.cancel()
            watchdog.join()

    def __exit__(self, exc_type, exc, tb):
        try:
            if self.process is not None:
                if self.process.poll() is None:
                    self.process.kill()
                self.process.wait()
                self.process.stdout.close()
                self.process.stdin.close()
        except OSError as error:
            if exc is None:
                raise CudaExecutionError("Cannot close gpublast primer-fit pipes") from error
        finally:
            if self.errors is not None:
                self.errors.close()
