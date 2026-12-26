"""Synthetic VCF file I/O benchmark for Linux with pysam, run from repo root."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from primerblast_oss.vcf import iter_vcf, parse_vcf, variants_in


def measure(path, size, windows, mode):
    start = time.perf_counter()
    records = parse_vcf(path) if mode == "list" else None
    for i in range(1, windows + 1):
        left = 1 + (size - 100) * i // (windows + 1)
        region = ("test", left, left + 99)
        hits = (variants_in(records, *region) if records is not None
                else list(iter_vcf(path, region)))
        assert [v.pos for v in hits] == list(range(left, left + 100))
    elapsed = time.perf_counter() - start
    # ru_maxrss can include the launcher's pre-exec footprint on Linux.
    status = Path("/proc/self/status").read_text().splitlines()
    rss = next(line.split()[1] for line in status if line.startswith("VmHWM:"))
    print(f"{size},{mode},{windows},{elapsed:.4f},{rss}", flush=True)


def benchmark(sizes, windows):
    import pysam
    print("rows,mode,windows,seconds,peak_rss_KiB", flush=True)
    with tempfile.TemporaryDirectory() as directory:
        for size in sizes:
            plain = Path(directory) / "test.vcf"
            with plain.open("w") as out:
                out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                for pos in range(1, size + 1):
                    out.write(f"test\t{pos}\t.\tA\tC\t.\tPASS\t.\n")
            indexed = pysam.tabix_index(str(plain), preset="vcf", keep_original=True, force=True)
            for mode, path in [("list", plain), ("plain", plain), ("tabix", indexed)]:
                if mode == "list" and size > 100_000:
                    continue
                for count in (1, windows):
                    subprocess.run([sys.executable, __file__, "--worker", str(path),
                                    str(size), str(count), mode], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[100_000])
    parser.add_argument("--windows", type=int, default=8)
    parser.add_argument("--worker", nargs=4, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        path, size, count, mode = args.worker
        measure(path, int(size), int(count), mode)
    else:
        benchmark(args.sizes, args.windows)
