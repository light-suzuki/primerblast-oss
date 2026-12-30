"""Bounded parallel BLAST+ candidate streams for CUDA fitting."""
from __future__ import annotations

from contextlib import contextmanager, ExitStack
from dataclasses import replace
import queue
import subprocess
import tempfile
import threading
import time

from .errors import BlastError, CancelledError, CudaInputError, CudaRealignError

_CHUNK = 256 * 1024
_MAX_FRAGMENT = 1024 * 1024
_IDLE_TIMEOUT = 600


class ParallelBlastError(CudaRealignError, BlastError):
    """A failed parallel search invalidates the entire CUDA batch."""


def _plans(primers, db, sp, blastn, start_index):
    """Distribute global query IDs round-robin and bound total BLAST threads."""
    from .specificity import _blast_command
    if not primers:
        return
    if type(sp.num_threads) is not int or sp.num_threads < 1:
        raise CudaInputError("parallel blastn requires positive num_threads")
    count = min(len(primers), sp.blast_processes, sp.num_threads)
    threads, extra = divmod(sp.num_threads, count)
    shards = [({}, bytearray()) for _ in range(count)]
    for index, (name, sequence) in enumerate(primers.items()):
        names, query = shards[index % count]
        qid = "PBO%08d" % (start_index + index)
        names[qid] = name
        query.extend((">%s\n%s\n" % (qid, sequence)).encode())
    for i, (names, query) in enumerate(shards):
        options = replace(sp, num_threads=threads + (i < extra))
        yield _blast_command(db, options, blastn), names, query


@contextmanager
def blast_blocks(primers, db, sp, blastn, start_index, cancel_check=None):
    """Readers feed one consumer. On any failure, reap just this batch's children."""
    plans = list(_plans(primers, db, sp, blastn, start_index))
    ready = queue.Queue(maxsize=2 * len(plans))
    failed = queue.Queue()
    stop = threading.Event()
    children, readers = [], []

    def abort():
        stop.set()
        for child in tuple(children):
            if child.poll() is None:
                try:
                    child.kill()
                except ProcessLookupError:
                    pass

    def offer(item):
        while not stop.is_set():
            try:
                ready.put(item, timeout=0.05)
                return True
            except queue.Full:
                continue
        return False

    def read(child, names, errors):
        try:
            tail = b""
            while not stop.is_set():
                chunk = child.stdout.read(_CHUNK)
                if not chunk:
                    break
                block = tail + chunk
                boundary = block.rfind(b"\n") + 1
                tail = block[boundary:]
                if (len(tail) > _MAX_FRAGMENT or
                        (boundary > _MAX_FRAGMENT and block.find(b"\n") > _MAX_FRAGMENT)):
                    raise ParallelBlastError("oversized blastn output line")
                if boundary and not offer((names, block[:boundary])):
                    return
            if stop.is_set():
                return
            if child.wait() != 0:
                # Keep the final diagnostic even after a long list of warnings.
                length = errors.seek(0, 2)
                errors.seek(max(0, length - 1024))
                message = errors.read(1024).decode(errors="replace").strip()
                raise ParallelBlastError("parallel blastn exited %d: %s" % (child.returncode, message))
            if tail:
                offer((names, tail))
            offer(None)
        except Exception as error:
            if not stop.is_set():
                failed.put(error)
                abort()

    def receive():
        # Exclude time spent fetching the genome or waiting for CUDA. A
        # deliberately slow consumer can fill the queue and block writers.
        started = time.monotonic()
        while True:
            if not failed.empty():
                error = failed.get_nowait()
                if isinstance(error, ParallelBlastError):
                    raise error
                raise ParallelBlastError("cannot read parallel blastn output: %s" % error) from error
            if cancel_check is not None and cancel_check():
                raise CancelledError("parallel primer screening cancelled by caller")
            try:
                return ready.get(timeout=0.05)
            except queue.Empty:
                if time.monotonic() - started > _IDLE_TIMEOUT:
                    raise ParallelBlastError("timed out waiting for parallel blastn output")

    def blocks():
        active = len(children)
        while active:
            item = receive()
            if item is None:
                active -= 1
                continue
            names, data = item
            grouped = {}
            try:
                lines = data.decode().splitlines()
            except UnicodeDecodeError as error:
                raise ParallelBlastError("invalid UTF-8 in parallel blastn output") from error
            for line in lines:
                if not line.strip():
                    continue
                qid = line.split("\t", 1)[0]
                name = names.get(qid)
                if name is None:
                    raise ParallelBlastError("parallel blastn returned an unknown query id %r" % qid[:64])
                grouped.setdefault(name, []).append(line)
            yield from grouped.items()

    with ExitStack() as files:
        try:
            for command, names, query in plans:
                if stop.is_set():
                    break
                # A stream of query records can exceed pipe capacity. A
                # seekable stdin keeps the reader free to drain stdout.
                try:
                    source = files.enter_context(tempfile.TemporaryFile())
                    errors = files.enter_context(tempfile.TemporaryFile())
                    source.write(query)
                    source.seek(0)
                    process = subprocess.Popen(command, stdin=source, stdout=subprocess.PIPE,
                                               stderr=errors)
                    children.append(process)
                    reader = threading.Thread(target=read, args=(process, names, errors))
                    reader.start()
                    readers.append(reader)
                except (OSError, ValueError, RuntimeError) as error:
                    raise ParallelBlastError("unable to start parallel blastn: %s" % error) from error
            yield blocks()
        finally:
            abort()
            for reader in readers:
                reader.join()
            for process in children:
                process.wait()
                process.stdout.close()
