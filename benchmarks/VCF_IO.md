# VCF region reads

The CLI and browser retain only records whose REF span overlaps the extracted
template, including flanks. `iter_vcf(path, (chrom, start, end))` uses 1-based
inclusive coordinates. Omit the region to stream all records. `parse_vcf(path)`
still returns the complete list.

Plain VCF and gzip need no additional packages. With optional `pysam`, a
BGZF-compressed `.vcf.gz` can use a matching VCF tabix index (`.csi` or
`.tbi`). Rebuild the index after replacing or editing the input. Older index
timestamps trigger sequential fallback, but timestamps cannot prove identity.
An error while streaming indexed rows interrupts the read to avoid duplicates.

## Synthetic measurements

Run on Linux with Python 3.12.3 and pysam 0.22.0 using
`python benchmarks/vcf_io.py --sizes 100000 1000000 10000000 --windows 8`.
Each cell shows wall seconds / peak RSS in KiB for a fresh process reading
one or eight 100-row windows. The list baseline loads all rows once and
filters repeatedly. Sequential reads scan the file once per window.

| Rows | Method | One window | Eight windows |
|---:|---|---:|---:|
| 100,000 | List | 0.2304 / 47656 | 0.3265 / 47656 |
| 100,000 | Plain stream | 0.0305 / 16868 | 0.2554 / 16960 |
| 100,000 | BGZF + tabix | 0.0645 / 22572 | 0.0574 / 22524 |
| 1,000,000 | Plain stream | 0.3224 / 16840 | 2.9024 / 16972 |
| 1,000,000 | BGZF + tabix | 0.0511 / 22344 | 0.0494 / 22632 |
| 10,000,000 | Plain stream | 3.1311 / 16892 | 24.6769 / 16820 |
| 10,000,000 | BGZF + tabix | 0.0526 / 22520 | 0.0759 / 22488 |

One run per condition on WSL, with a single synthetic contig and no sample
columns. Timings include optional reader import and position checks, exclude
file generation and indexing, and may benefit from OS caching. Peak RSS is
Linux `VmHWM`. Large windows still require space for their selected records.
These measurements cover file reads only.
