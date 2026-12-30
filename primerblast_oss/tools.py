"""Helpers for building BLAST databases from FASTA."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from contextlib import ExitStack
from pathlib import Path
from typing import Dict, List, Optional, Tuple

_INDEX_SUFFIXES = (".nhr", ".nin", ".nsq")


def _has_space(path: str) -> bool:
    return any(c.isspace() for c in path)


def _blast_db_arg(database: str) -> str:
    """BLAST+ parses -db as a list even when invoked without a shell."""
    db = os.fspath(database)
    if '"' in db or not _has_space(db):
        return db

    roots = [Path(".")] + [Path(folder) for folder in os.environ.get("BLASTDB", "").split(os.pathsep)
                           if folder]

    def exists(prefix):
        return any((root / (prefix + ext)).is_file()
                   for root in roots for ext in (".nin", ".nal", ".00.nin"))

    # Preserve an explicit BLAST list of existing databases. A single local
    # prefix takes precedence even when its individual words are DB names.
    parts = db.split()
    if len(parts) > 1 and not exists(db) and all(exists(part) for part in parts):
        return db
    return '"%s"' % db


class FaidxError(RuntimeError):
    """Base class for .fai-indexed FASTA access failures.

    Subclasses distinguish unknown contigs from invalid coordinates so
    callers (CLI, GUI, public API) can point at the exact input to fix.
    """


class FaidxContigError(FaidxError):
    """The requested contig is absent from the .fai index."""


class FaidxCoordError(FaidxError):
    """The requested coordinates are invalid (start < 1 or end < start)."""


def _load_fai(fasta: str) -> Dict[str, Tuple[int, int, int, int]]:
    fai = fasta + ".fai"
    if not Path(fai).exists():
        raise RuntimeError(f"FASTA index not found: {fai} (run `samtools faidx {fasta}`)")
    index: Dict[str, Tuple[int, int, int, int]] = {}
    with open(fai) as fh:
        for line in fh:
            name, length, offset, linebases, linewidth = line.split("\t")[:5]
            index[name] = (int(length), int(offset), int(linebases), int(linewidth))
    return index


def faidx_fetch(fasta: str, name: str, start: int, end: int) -> str:
    """Fetch bases [start, end] (1-based inclusive) from an .fai-indexed FASTA
    by seeking, without loading the whole (multi-hundred-Mbp) sequence.

    Inputs are validated with explicit errors instead of a raw KeyError: a
    missing FASTA or .fai names the offending path, an unknown contig raises
    ``FaidxContigError``, and invalid coordinates (``start < 1`` or
    ``end < start``) raise ``FaidxCoordError``. An end beyond the contig
    length is clamped to the contig end (mirroring the clamp of start to 1);
    a range clamped to empty returns "".
    """
    fasta_p = Path(fasta)
    if not fasta_p.exists():
        raise FaidxError(f"FASTA not found: {fasta}")
    fai = fasta + ".fai"
    if not Path(fai).exists():
        raise FaidxError(
            f"FASTA index not found: {fai} (run `samtools faidx {fasta}`)")
    index = _load_fai(fasta)
    if name not in index:
        raise FaidxContigError(f"contig '{name}' not found in {fai}")
    if start < 1:
        raise FaidxCoordError(
            f"invalid start {start} for contig '{name}' (start must be >= 1)")
    if end < start:
        raise FaidxCoordError(
            f"invalid coordinates {start}-{end} for contig '{name}' "
            "(end must be >= start)")
    length, offset, linebases, linewidth = index[name]
    start = max(1, start)
    end = min(length, end)
    want = end - start + 1
    if want <= 0:
        return ""
    start0 = start - 1
    byte_start = offset + (start0 // linebases) * linewidth + (start0 % linebases)
    # bytes to read = wanted bases + the newline bytes interleaved among them
    n_newlines = want // linebases + 2
    with open(fasta, "rb") as fh:
        fh.seek(byte_start)
        raw = fh.read(want + n_newlines * (linewidth - linebases) + 4)
    seq = raw.replace(b"\n", b"").replace(b"\r", b"")[:want]
    return seq.decode().upper()


def _cleanup_temp_files(temp_out: Path) -> List[Path]:
    """Remove every temporary index file; return the ones that could not be."""
    leftovers: List[Path] = []
    for path in temp_out.parent.glob(temp_out.name + ".*"):
        try:
            path.unlink()
        except OSError:
            leftovers.append(path)
    return leftovers


def _raise_cleanup_failed(kind: str, details: str, temp_out: Path,
                          leftovers: List[Path]) -> None:
    message = "makeblastdb %s: %s" % (kind, details)
    if leftovers:
        message += (
            " (could not remove temporary files; leftover temp prefix: %s)"
            % " ".join(str(path) for path in leftovers))
    raise RuntimeError(message)


def make_blastdb(
    fasta: str,
    out: Optional[str] = None,
    title: Optional[str] = None,
    parse_seqids: bool = True,
    makeblastdb_bin: Optional[str] = None,
) -> str:
    """Build a nucleotide BLAST database. Returns the db path prefix.

    Index files are staged beside the final prefix and moved into place
    individually after a successful run and verification of the core files
    (``.nhr``/``.nin``/``.nsq``). A failed build leaves the existing
    database intact. Use a new prefix when a database is in use.

    parse_seqids is on by default so downstream tools can extract subject
    regions by accession; the existing local pea DBs were built without it.
    """
    exe = makeblastdb_bin or shutil.which("makeblastdb")
    if not exe:
        raise RuntimeError("makeblastdb not found. Install BLAST+.")
    fasta_p = Path(fasta)
    out = out or str(fasta_p.with_suffix(""))
    title = title or fasta_p.stem
    out_p = Path(out)
    spaced_name = _has_space(out_p.name)
    if ((spaced_name and Path(str(out_p) + ".ndb").exists())
            or Path(str(out_p) + ".nal").exists() or Path(str(out_p) + ".00.nin").exists()):
        raise RuntimeError("Choose a new output prefix to avoid mixing BLAST DB formats")

    # Format 5 records its basename inside the index. A temporary directory
    # lets us keep the final name. makeblastdb rejects spaces in -out even
    # with literal quotes, so only a spaced basename needs renameable v4.
    with ExitStack() as stack:
        stage = Path(stack.enter_context(
            tempfile.TemporaryDirectory(prefix="db.tmp.", dir=out_p.parent))).absolute()
        build = stage
        if os.name == "nt" and _has_space(str(stage)):
            # Even a relative -out can fail in a Windows working directory
            # containing spaces. Stage completed files locally before replacing.
            build = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix="db.tmp.")))
        temp_out = build / ("index" if spaced_name else out_p.name)
        _build_index(exe, fasta, title, parse_seqids, temp_out, spaced_name)
        if Path(str(temp_out) + ".ndb").is_file() and Path(str(out_p) + ".nsi").exists():
            raise RuntimeError("Choose a new output prefix to avoid mixing BLAST DB formats")
        if build != stage:
            for path in list(build.iterdir()):
                shutil.move(str(path), str(stage / path.name))
        if spaced_name:
            metadata = stage / (temp_out.name + ".njs")
            if metadata.is_file():
                info = json.loads(metadata.read_text(encoding="utf-8"))
                info["dbname"] = out_p.name
                info["files"] = [out_p.name + Path(name).suffix for name in info["files"]]
                metadata.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
        for path in sorted(stage.iterdir()):
            if path.name.startswith(temp_out.name + "."):
                final = out_p.parent / (out_p.name + path.name[len(temp_out.name):])
                try:
                    os.replace(str(path), str(final))
                except OSError as error:
                    raise RuntimeError("makeblastdb failed to move %s to %s: %s"
                                       % (path.name, final, error)) from error
    return out


def _build_index(exe, fasta, title, parse_seqids, temp_out, spaced_name):
    cwd = None
    source = os.fspath(fasta)
    target = str(temp_out)
    if _has_space(target):
        cwd = str(temp_out.parent)
        target = temp_out.name
        if source != "-":
            source = os.path.abspath(source)
        if os.path.dirname(exe):
            exe = os.path.abspath(exe)
    if _has_space(source) and '"' not in source:
        source = '"%s"' % source
    cmd = [exe, "-in", source, "-dbtype", "nucl", "-out", target, "-title", title]
    if spaced_name:
        cmd.extend(["-blastdb_version", "4"])
    if parse_seqids:
        cmd.append("-parse_seqids")
    proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        leftovers = _cleanup_temp_files(temp_out)
        _raise_cleanup_failed(
            "failed", proc.stderr.decode(errors="ignore").strip(), temp_out,
            leftovers)

    missing = [
        suffix for suffix in _INDEX_SUFFIXES
        if not (Path(str(temp_out) + suffix).is_file()
                and Path(str(temp_out) + suffix).stat().st_size > 0)
    ]
    if missing:
        leftovers = _cleanup_temp_files(temp_out)
        _raise_cleanup_failed(
            "finished but did not produce a complete index (missing %s)"
            % ", ".join(missing), "output may be incomplete", temp_out,
            leftovers)
