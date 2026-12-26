import gzip
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from primerblast_oss import vcf


SAMPLE = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
test\t2\toutside\tA\t<DEL>\t.\tPASS\tEND=15
test\t8\tleft\tACT\tA\t.\tPASS\t.
test\t10\tfirst\tC\tT,A\t45.5\tPASS\tDP=7
test\t10\tsecond\tG\t.\t.\tPASS\t.
test\t20\tright\tT\tC\t60\tPASS\t.
test\t21\tafter\tG\tT\t.\tPASS\t.
other\t15\tother\tA\tC\t.\tPASS\t.
"""
WINDOW = ("test", 10, 20)


@pytest.mark.parametrize("compressed", [False, True])
def test_sequential(tmp_path, compressed):
    path = tmp_path / ("example.vcf.gz" if compressed else "example.vcf")
    with (gzip.open if compressed else open)(path, "wt", newline="") as out:
        out.write(SAMPLE.replace("\n", "\r\n"))
        out.write("\nshort\ntest\tbad\t.\tA\t.\t.\t.\t.\n")
        out.write("test\t15\tlast\tA\tG\tbad\t.\tDP=9\tGT\t0/1")
    records = vcf.parse_vcf(str(path))
    assert isinstance(records, list) and len(records) == 8
    hits = list(vcf.iter_vcf(path, WINDOW))
    assert hits == vcf.variants_in(records, *WINDOW)
    assert [v.id for v in hits] == ["left", "first", "second", "right", "last"]
    assert hits[1] == vcf.Variant("test", 10, "first", "C", ["T", "A"], 45.5, "DP=7")
    assert hits[2].alt == []
    assert hits[-1].info == "DP=9" and hits[-1].qual is None


@pytest.mark.parametrize("csi", [False, True])
def test_indexed(tmp_path, monkeypatch, csi):
    pysam = pytest.importorskip("pysam")
    source = tmp_path / "example.vcf"
    source.write_text(SAMPLE)
    expected = vcf.variants_in(vcf.parse_vcf(source), *WINDOW)
    path = pysam.tabix_index(str(source), preset="vcf", csi=csi)
    with monkeypatch.context() as patch:
        patch.setattr(vcf, "_open_text", lambda path: pytest.fail("unexpected full scan"))
        assert list(vcf.iter_vcf(path, WINDOW)) == expected
        assert list(vcf.iter_vcf(path, ("missing", 1, 2))) == []
    index = Path(path + (".csi" if csi else ".tbi"))
    os.utime(index, (1, 1))
    monkeypatch.setattr(pysam, "TabixFile", lambda *a, **kw: pytest.fail("stale index"))
    assert list(vcf.iter_vcf(path, WINDOW)) == expected


def test_index_read_error_never_replays_or_hides_missing_rows(tmp_path, monkeypatch):
    class Reader:
        contigs = ("test",)

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def fetch(self, *args):
            yield "test\t10\tfirst\tC\tT\t.\tPASS\t."
            raise OSError("interrupted index read")

    source = tmp_path / "example.vcf.gz"
    with gzip.open(source, "wt") as stream:
        stream.write(SAMPLE)
    Path(str(source) + ".tbi").touch()
    monkeypatch.setitem(sys.modules, "pysam", SimpleNamespace(TabixFile=lambda *a, **kw: Reader()))
    rows = vcf.iter_vcf(source, WINDOW)
    assert next(rows).id == "first"
    with pytest.raises(OSError, match="interrupted index read"):
        next(rows)


def test_assay_reads_extracted_bounds(monkeypatch):
    from primerblast_oss import assay
    from primerblast_oss.regions import GenomicRegion

    class Stub:
        def length(self, chrom):
            return 20

        def fetch(self, chrom, start, end, strand):
            return "N" * (end - start + 1)

    def capture(path, region):
        assert path == "example.vcf"
        assert region == WINDOW
        raise StopIteration("checked bounds")

    monkeypatch.setattr(vcf, "iter_vcf", capture)
    with pytest.raises(StopIteration, match="checked bounds"):
        assay.run_assay(GenomicRegion("test", 12, 19, "-"), Stub(), ["stub"],
                        flank=2, vcf_path="example.vcf")
