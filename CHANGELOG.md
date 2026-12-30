# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/), and the project aims to follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.4.0] - 2026-12-30

### Added
- Optional [CUDA realignment](docs/CUDA_REALIGN.md) via `--cuda-realign` or
  `SpecParams.with_cuda_realign()`. BLAST+ still finds candidates. GPUBLAST
  `primer-fit` aligns full primers to windows from a matching indexed FASTA.
  Exact matches retain their nominated coordinates. The Python fitter remains
  the default. CUDA failures stop the search, including marker batches.
- `--blast-processes` can overlap up to eight BLAST+ searches with CUDA
  realignment. They share the `--num-threads` budget and preserve query order.
  The default is one BLAST+ process per batch.
- In `check --cuda-realign --input-orientation auto`, each distinct
  primer name and oligo sequence is screened once per database. Each
  input hypothesis keeps its own thermodynamic tests and product calls.
- `check --written-3to5 NAME` accepts a primer written from 3′ to 5′.
  The letters are reversed before searching and before generating any
  reverse-complement alternatives.
- The `batch_size` keyword limits the number of primers in each BLAST+ batch
  for `screen_primers_with_stats` and `in_silico_pcr`. See the
  [batch regression](docs/BATCH_PANEL.md) for comparisons with individual runs.

### Fixed
- Local BLAST searches and sequence exports accept paths containing spaces.
  Database builds keep the final basename because BLAST format 5 stores it
  in the index. Spaces in a parent folder work with format 5. For a basename
  containing spaces, `makeblastdb` rejects the output name, so the builder
  uses format 4 with a temporary name and renames the finished files.
  Use a fresh prefix to avoid mixing index files. Existing databases are not
  converted. To search format 4 and 5 databases together, repeat `--db` for
  each reference. BLAST+ rejects a single list containing both formats.
- Malformed BLAST strands and inconsistent coordinates mark the search
  incomplete. CUDA screening validates primer lengths and characters before
  starting BLAST+, including queries with no hits.
- Text and HTML assay reports separate specificity across all references from
  the result for the design reference. Each reference now shows its own search
  completeness and off-target count, even when database names coincide.

### Security
- The web GUI refuses requests that another site sends through the browser. It
  checks `Host` (DNS rebinding), `Origin` and `Sec-Fetch-Site`, and accepts POST
  only as `application/json`. Before this, a page open in the same browser could
  start jobs, including database builds that write files. Scripts that POST to
  `/api/run/<mode>` must send `Content-Type: application/json`.

## [0.3.0] - 2026-11-16

Changes since the 2026-07-08 release (the `v0.1.0` tag already contained the
`0.2.0` content listed below).

### Added
- Versioned provenance schema and scientific-model identifiers for specificity, gel, risk and restriction logic; optional `--strong-provenance` streams complete reference and BLAST-index files through SHA-256 without making full hashing the interactive default.
- Fixed `benchmarks/release_acceptance.py` plus a pull-request Actions workflow covering real Primer3/BLAST PCR checks, full-primer indel realignment, incomplete-search handling, CAPS digest geometry, and gel-separated versus co-migrating off-target patterns.
- PCR job stage/count progress, retained server timing, and completed DB/oligo
  hypothesis partial results with unfinished searches explicitly marked pending.
- Visible fragment-length/FASTA actions and copyable reference FASTA text;
  zero-product and extraction-failure states explain unavailable sequences.
- Illustrated English/Japanese GUI walkthroughs, synthetic-only reproducible
  screenshot setup, and an issue-priority guide separating code tasks from
  real-genome acceptance and wet-lab calibration.
- PR #62 benchmark review records with synthetic run provenance, separately
  attributed whole-genome panel measurements, and refreshed English/Japanese
  README summaries distinguishing historical comparisons and open acceptance.
- Explicit ON/OFF labels for reverse-complement alternatives in the GUI and a
  native `check --no-auto-orientation` switch. OFF is the default and retains
  both-strand searches and all combinations of the supplied oligos.
- Native `check` supports separate reverse-complement hypotheses, input-sequence
  evidence, TSV output, optional reference-product FASTA export and per-reference
  GFF3 gene annotation. Existing profiles and thermodynamic options are preserved;
  sequence extraction runs only when requested. CLI streams/files use UTF-8.
- PCR-check evidence distinguishes amplification with the supplied oligos from
  reverse-complement alternatives, shows actual F/R extension directions and
  separates label swaps and single-primer products. Binding-site directions are
  available even without products; incomplete searches and input-error diagnosis
  remain unresolved. Literal and changed inputs have separate result sections;
  comparison tables show input, reverse, complement and reverse complement.
  Site tables include up to 200 candidates with full counts.
- Standalone local BLAST nucleotide search and Primer3 GUI tabs. BLAST reports
  both-strand HSP alignments without PCR filters; Primer3 requires no database
  and labels specificity as not evaluated, with candidate transfer to PCR check.
- Explicit automatic reverse-complement hypotheses for up to two copied
  genomic primer inputs, preserving ordered 5'-3' oligos and separate searches.
- Predicted-product reference FASTA downloads and overlapping GFF3 gene names
  in PCR check. Extraction uses an associated indexed FASTA or `blastdbcmd`;
  missing sequence/annotation remains unresolved. Existing design, sequencing
  and assay maps also export their reference amplification span.
- Allele-specific PCR / ARMS design for SNP assays: ref/alt primers terminate
  at the SNP, optional deliberate -2/-3 mismatches are enumerated, best
  classical AS-PCR and tetra-primer ARMS sets are generated, AA/AB/BB gel
  patterns are scored, and top sets are re-screened against local BLAST
  databases. Allele discrimination and genome-wide off-target evidence remain
  separate outputs.
- Gel-aware CAPS/dCAPS ranking based on digest fragment sizes, log-size
  separation, ladder coverage, agarose size ranges, heterozygote band patterns,
  and deterministic M/AA/AB/BB virtual-gel SVG output. Built-in 100 bp and 1 kb
  ladder presets can be replaced by user-supplied band sizes.
- Target-aware `sequence` workflow for Sanger/amplicon resequencing. It
  reuses the tiling engine, accepts gene/interval/FASTA inputs, exposes
  configurable amplicon length and overlap, reports coverage gaps, maps
  minus-strand targets back to genomic coordinates, and can add M13 tails to
  order oligos without changing specificity evaluation.

### Changed / Fixed
- NCBI nucleotide ID wrappers (`ref|acc|locus`, `gb|`, `emb|`, `dbj|`) and bare
  accessions now resolve to an unambiguous indexed FASTA key during full-length
  realignment; ambiguous aliases fail closed. A source-integrity test rejects
  truncated Python sources containing U+2026. CI test job pinned to
  `ubuntu-24.04` so Python 3.8 remains available.
- Reuse a thread-isolated FASTA handle during PCR checks and a bounded cache
  for identical primer/window alignments, preserving locus and completeness evidence.
- Product extraction uses the resolved matching genome, including references
  discovered for a DB, instead of unnecessarily requiring blastdbcmd.
- The active task-selection tab retains readable white text on its blue
  background instead of inheriting the older blue-text override.
- Genome-verified exact primer loci retain their nominated coordinates instead
  of moving to an equally scoring neighboring repeat. Identical binding
  alignments are counted once; distinct primers, terminal coordinates and
  gapped alignment evidence remain separate. Raw HSP counts and conservative
  search-completeness warnings are preserved.
- BLAST-only gapped primer hits retain their reference 5' footprint instead of
  inferring it from oligo length; product coordinates and size filters now use
  that mapped endpoint on either strand.
- PCR-check candidate-site tables retain thermodynamically rejected sites while
  product predictions remain gated. Failed thermodynamic calculations keep sites
  unresolved. GUI check reports evaluation coverage and excluded-site counts.
- Native `design` / `tile` batch JSON is one document with a `templates` array;
  single-template JSON retains its existing shape.
- The native CLI focuses on integrated PCR workflows; standalone `blast` and
  `primer3` wrappers are removed. Their GUI tabs remain available, along with
  native PCR-check evidence and FASTA/annotation exports. Standalone engine
  operations are also excluded from the JSON agent CLI.
- Primer-dimer / hairpin analysis now runs in **`design` and `tile`** too (not
  only `assay` / `multiplex`), affecting rank, and dimer ΔG/Tm are shown in the
  text, TSV and CSV outputs.
- The **high-copy-primer warning** now triggers on the number of *priming sites*
  (`--high-copy-site-threshold`, default 500) instead of raw BLAST HSP count, so
  a specific primer on a large genome is no longer falsely flagged
  repeat-sensitive.

### Added
- **`multiplex-design` subcommand**: designs primers for several targets (a
  multi-record template FASTA) and picks **one mutually-compatible pair per
  target** so no forward/reverse primer forms a concerning cross-dimer with a
  primer of another target (backtracking selector + greedy partial fallback,
  `--candidates-per-target`, `--require-specific`). NCBI Primer-BLAST designs
  each amplicon independently and does not do this.
- **Primer-dimer / hairpin / multiplex analysis** (`primer3-py`): per-pair
  hairpin, self-dimer and forward×reverse cross-dimer scoring (ΔG + Tm), folded
  into risk. New `multiplex` subcommand checks every-primer-vs-every-primer
  cross-dimers across a pool to pick compatible sets — something NCBI
  Primer-BLAST does not do.
- **NCBI Primer-BLAST head-to-head benchmark** (Arabidopsis TAIR10, published):
  on the same template, primerblast-oss's top de-novo pair and its specificity
  verdict match the live NCBI web service exactly (`benchmarks/RESULTS.md` §8),
  extended to a **six-locus panel** (§8b) run against the live NCBI service and
  both local tools — primerblast-oss stays within the NCBI / PrimerServer2 range
  on all six, matching NCBI in rejecting a non-3'-anchored off-target that
  PrimerServer2 keeps.
- **Automated multi-locus PrimerServer2 benchmark** (`benchmarks/head_to_head_ps2.py`):
  designs a pair in each of N genome windows and compares both tools' predicted
  amplicons under matched parameters. Across 40 TAIR10 loci the tools agree on the
  exact amplicon set for 92% of non-repetitive loci; residual differences are the
  3'-anchor-vs-Tm-window model difference and repeat-copy enumeration, none an
  implementation error (`benchmarks/RESULTS.md` §9).
- **Optional thermodynamic scoring** (`primer3-py`): each priming site gets a
  duplex Tm and 3'-end stability ΔG; thermodynamically non-viable sites are gated
  out of amplicon prediction. Enabled via `--genome-fasta` (automatic in
  `assay`), with `--min-anneal-tm` / `--max-3p-dg` / `--no-thermo` /
  `--no-thermo-gate`. Falls back to the mismatch/3'-anchor model when primer3-py
  is absent. Tm/ΔG are reported per product, and because non-viable sites are
  gated, off-target counts and risk reflect only thermodynamically-plausible
  products.

## [0.2.0] - 2026-07-08

Plant-breeding pipeline: turns the specificity engine into a breeding-oriented
in-silico PCR toolkit addressing the well-known NCBI Primer-BLAST pain points.

### Added
- `assay` subcommand: full pipeline from a **gene (GFF3)**, **interval**, or
  **SNP** — design, multi-reference specificity, SNPs under primers (VCF),
  amplicon conservation, CAPS/dCAPS enzyme scan, and an experimenter
  **risk (low/medium/high)** with reasons.
- `markers` subcommand: evenly spaced markers across a **QTL interval**.
- Local annotation input: **GFF3**, **VCF**, **BED** parsers and a region
  resolver; strand-aware genome fetch via `.fai`.
- **CAPS/dCAPS** module: 40 restriction enzymes, differential digest between two
  alleles, gel-resolvability, enzymes gained/lost.
- Explicit **3'-terminal 5 bp / 10 bp** mismatch counts per priming site.
- **Multi-reference conservation** scoring and **SNP-under-primer** detection
  (with a 3'-end flag).
- Output formats: **CSV**, **BED**, self-contained **HTML report**, oligo
  **order table**, and an **ASCII off-target map**.
- **Provenance manifest** (tool versions, parameters, DB fingerprints) for
  reproducibility.
- `blastn -num_threads` for throughput (design cue from PrimerServer2).

### Fixed
- Anchor-aware reclassification: only the product at the template's own genomic
  locus is "intended"; perfect-match products elsewhere are surfaced as
  **paralog off-targets** (the generic heuristic hid multi-copy genes).
- CAPS assays now target the SNP so every designed amplicon spans it.

## [0.1.0] - 2026-07-08

Initial local Primer-BLAST equivalent.

### Added
- `design`: Primer3 design + BLAST specificity by pairing hits into predicted
  amplicons (F/R, R/F, F/F, R/R) with a 3'-anchored priming model.
- `check`: orientation-free in-silico PCR from pasted primers.
- `tile`: cover a whole region with overlapping amplicons.
- `makedb`: build a BLAST database (with `-parse_seqids`).
- Multi-database screening; gel-resolvability of off-targets; A–D ranking.
