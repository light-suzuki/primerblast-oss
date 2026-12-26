"""Minimal, dependency-free VCF (v4.x) record parser.

VCF positions are 1-based; a record's span is [POS, POS+len(REF)-1] on the
reference (this module keeps that 1-based inclusive convention). Only the
standard library is needed for plain and gzip-compressed (`.vcf.gz`)
files. Optional pysam enables indexed BGZF queries.
"""
from __future__ import annotations

import gzip
import io
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator, List, Optional, Tuple


def _open_text(path: str) -> io.TextIOBase:
    """Open a possibly gzip-compressed file as UTF-8 text (by extension)."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, "rt", encoding="utf-8", newline="")


@dataclass
class Variant:
    """A single VCF record. POS is 1-based."""

    chrom: str
    pos: int
    id: str
    ref: str
    alt: List[str] = field(default_factory=list)
    qual: Optional[float] = None
    info: str = ""

    @property
    def is_snp(self) -> bool:
        """True when REF and every ALT allele are a single base."""
        return len(self.ref) == 1 and all(len(a) == 1 for a in self.alt)

    @property
    def end(self) -> int:
        """Last reference position spanned, 1-based inclusive."""
        return self.pos + len(self.ref) - 1


Window = Tuple[str, int, int]


def _lines(path: str, region: Optional[Window]) -> Iterator[str]:
    if region is not None and path.endswith(".gz"):
        chrom, start, end = region
        source = Path(path)
        for suffix in (".csi", ".tbi"):
            index = Path(path + suffix)
            if not index.is_file() or not source.is_file():
                continue
            if index.stat().st_mtime_ns < source.stat().st_mtime_ns:
                continue
            try:
                import pysam
                reader = pysam.TabixFile(str(source.resolve()), index=str(index.resolve()))
            except (ImportError, OSError, ValueError):
                continue
            with reader:
                if chrom not in reader.contigs:
                    return
                try:
                    rows = reader.fetch(chrom, start - 1, end)
                except (ValueError, OverflowError):
                    continue
                # A mid-stream read failure must propagate, never replay rows.
                yield from rows
                return
    with _open_text(path) as fh:
        yield from fh


def iter_vcf(path: str, region: Optional[Window] = None) -> Iterator[Variant]:
    """Stream records, optionally overlapping (chrom, start, end), 1-based inclusive.

    `##` meta lines and the `#CHROM` header line are skipped. Each data
    record's first 8 columns (CHROM POS ID REF ALT QUAL FILTER INFO) are
    read; ALT is split on ',' and '.' QUAL becomes None.
    """
    if region is not None:
        chrom, start, end = region
        if start < 1 or end < start:
            raise ValueError("Expected 1 <= start <= end")
    for line in _lines(str(path), region):
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").rstrip("\r").split("\t", 8)
        if len(cols) < 8 or (region is not None and cols[0] != chrom):
            continue
        try:
            pos = int(cols[1])
        except ValueError:
            continue
        # Even indexed hits may span INFO/END beyond the REF span.
        if region is not None and (pos > end or pos + len(cols[3]) - 1 < start):
            continue
        try:
            qual = float(cols[5])
        except ValueError:
            qual = None
        alt = [a for a in cols[4].split(",") if a] if cols[4] != "." else []
        yield Variant(chrom=cols[0], pos=pos, id=cols[2], ref=cols[3],
                      alt=alt, qual=qual, info=cols[7])


def parse_vcf(path: str) -> List[Variant]:
    """Return all records as a list for compatibility with small-file callers."""
    return list(iter_vcf(path))


def variants_in(
    variants: Iterable[Variant], chrom: str, start: int, end: int
) -> List[Variant]:
    """Return variants on `chrom` whose span [pos, end] overlaps the
    1-based inclusive window [start, end]."""
    hits: List[Variant] = []
    for v in variants:
        if v.chrom != chrom:
            continue
        if v.end < start or v.pos > end:
            continue
        hits.append(v)
    return hits


if __name__ == "__main__":
    import os
    import tempfile

    # The on-disk VCF is empty, so exercise the parser on a synthetic file.
    sample = "\n".join(
        [
            "##fileformat=VCFv4.2",
            "##source=synthetic",
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            "chr1\t100\trs1\tA\tG\t60\tPASS\tDP=30",
            "chr1\t150\trs2\tC\tT,A\t45.5\tPASS\tDP=25",
            "chr1\t200\trs3\tGATC\tG\t99\tPASS\tDP=40",  # deletion (indel)
            "chr1\t500\trs4\tT\tC\t.\tPASS\tDP=10",
            "chr2\t100\trs5\tA\tT\t50\tPASS\tDP=20",
        ]
    )
    tmp = os.path.join(tempfile.gettempdir(), "primerblast_oss_demo.vcf")
    with open(tmp, "w") as fh:
        fh.write(sample + "\n")

    variants = parse_vcf(tmp)
    print(f"parsed {len(variants)} variants")
    for v in variants:
        print(f"  {v.chrom}:{v.pos} {v.ref}>{','.join(v.alt)} "
              f"snp={v.is_snp} end={v.end} qual={v.qual}")

    window = variants_in(variants, "chr1", 150, 205)
    print("variants_in chr1:150-205:")
    for v in window:
        print(f"  {v.chrom}:{v.pos} {v.id}")
    os.remove(tmp)
