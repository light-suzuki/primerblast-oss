# Optional CUDA realignment

`--cuda-realign` keeps the BLAST+ candidate search and uses the local
[GPUBLAST](https://github.com/light-suzuki/gpublast) `primer-fit` command
for full-primer alignment to each nominated reference window. The usual
Python fitter remains the default. This option is useful when BLAST+
returns many short hits. A small result set may take longer because the
GPU process has to start.

## Command line

Install a CUDA build of GPUBLAST that supports `primer-fit --batch-size`.
Use an indexed FASTA that matches the BLAST database. No GPUBLAST
database is needed. For several databases supply a separate
`--db-genome DB=FASTA` for each one.

```sh
primerblast-oss check --primers-fasta pairs.fa --db plants \
  --db-genome plants=genome.fa --cuda-realign --format json --out check.json
```

The command looks for `gpublast` on PATH and selects device 0. Use
`--gpublast-bin /path/to/gpublast` and `--cuda-device 1` to change these.
Use the BLAST+ and GPUBLAST executables directly. Wrappers that spawn
another process with inherited pipes are unsupported. Such a process
can keep stdout open after a timeout stops the direct child.
The same options are available on commands that share the BLAST
specificity arguments. The GUI and local agent keep their defaults.

## Python

```python
from primerblast_oss.api import pool_in_silico_pcr
from primerblast_oss.genome import Genome
from primerblast_oss.specificity import SpecParams

params = SpecParams().with_cuda_realign(gpublast_bin="gpublast", device=0)
result = pool_in_silico_pcr(primers, "plants", sp=params, genome=Genome("genome.fa"))
```

Here `primers` maps names to oligo sequences. The method returns a copy.
Pass it as `sp` to pair and pool screening, or as `spec_params` to
`design_and_screen`.

## Check both input orientations

With `check --cuda-realign --input-orientation auto`, a pair can describe
four distinct reactions. A single BLAST+ batch per database contains only
the distinct combinations of primer name and sequence. The fit results
are reused within that invocation. Each reaction still pairs only its own
oligos. Thermodynamic checks run independently for each reaction. Keeping
site lists until all reactions finish can use more host memory.

Use `--written-3to5 F` or `--written-3to5 R` if an input was written
backwards. This reverses its letters before generating alternative oligos.

## Overlap BLAST+ and CUDA

For a large pool, try `--cuda-realign --blast-processes 4 --num-threads 12`.
This splits the queries across up to four local BLAST+ processes, each
with three BLAST threads when there are at least four queries. The Python
equivalent is `SpecParams(num_threads=12).with_cuda_realign(blast_processes=4)`.

The default is one BLAST invocation per batch. Values from 2 through 8
enable streaming, with the actual process count capped by both the number
of primers and the BLAST thread budget. The sum of the BLAST+ thread
settings stays within `--num-threads`. Each process also has one Python
reader thread. Opening several copies of a database may cost more time
and memory for a small pool.

Readers pass blocks of BLAST output through a bounded queue. Fitting can
start while searches are still in progress. All workers in a batch share
one CUDA subprocess. Primer IDs, output order and per-primer statistics
follow the input even when searches finish out of order. A failed worker,
unknown query ID or 600 seconds waiting for another block stops the batch.
Time spent processing a block or waiting for CUDA is excluded from this
BLAST wait limit.

## What runs on the device

The reference reader still resolves sequence identifiers, accounts for
strand and handles the ends of each contig. If the nominated span matches
the full primer exactly, the original coordinates are preserved even in a
tandem repeat. Other resolved windows go to a single local subprocess per
BLAST batch, in groups of up to 16,384. The protocol accepts primers up to
64 letters and target windows up to 128 letters. It uses tab-separated
ASCII sequences over stdin and returns the two aligned strings and
zero-based, half-open target coordinates over stdout. Original genomic
coordinates in reported sites remain one-based and inclusive.

The program checks row counts, ungapped sequences, alignment lengths and
coordinates. A missing device, failed subprocess, unsupported window or
inconsistent response stops the search. A batch containing only exact
matches or no usable windows needs no subprocess. The existing mismatch
and 3′ checks, treatment of unresolved windows, duplicate removal,
thermodynamics, product enumeration and high-copy warnings still apply.
The GPU transport bounds the number of pending windows. BLAST output
and accepted sites consume additional memory. The lower-level
`in_silico_pcr(..., batch_size=N)` limits primers per batch before splitting.

For an accuracy comparison, run the same inputs with and without
`--cuda-realign`. Keep the BLAST version, database, FASTA and thermodynamic
settings fixed and compare the sites, products and completeness flags.
A faster alignment step cannot repair missing BLAST candidates.
