# Benchmark results

Machine: local workstation (WSL2 Ubuntu). Tools: `primer3_core` 2.6.x, BLAST+ 2.12.0+.
Genomes: local pea (*Pisum sativum*) cultivar assemblies, ~3.8–3.9 Gbp each,
built as BLASTDB v5.

## 1. Single-genome self-search (correctness)

Template: `chr1:85,337,500–85,339,200` (1,701 bp) extracted from Cameor v2
(`pisum_v2`). Design: product 300–800 bp. Screen: `pisum_v2` (self).

- Design + specificity for 5 pairs: **58.7 s** (~11.7 s/pair; dominated by
  `blastn-short` against a 3.9 Gbp database).
- Top 3 pairs: **rank A, SPECIFIC** — the intended product is recovered as the
  single predicted amplicon (on-target 1, off-target 0).
- Two deliberately weaker pairs are correctly flagged **NON-SPECIFIC**: they
  keep the intended on-target product but also predict 16 off-target products
  (mostly reverse-primer R/R amplicons at degenerate sites with 4+4 mismatches).
  A per-primer BLAST check would have reported both primers as "found" and
  missed these unintended products entirely.

Coordinate check (independent): the predicted on-target amplicon for pair 1,
`chr1:85,338,374–85,338,741` (368 bp), has a 5′ end equal to the forward primer
and a 3′ end equal to the reverse-complement of the reverse primer — exact
match, confirming the genomic mapping.

## 2. Multi-cultivar screening (local, multiple databases)

Same template, screened simultaneously against three cultivar genomes
(`pisum_v2`, `unpublished_cultivar`, `pisum_zw6`) in a single command. The NCBI web tool does
not cover this case: these are local assemblies and it screens one database at a
time. A machine-readable example report is saved at
`benchmarks/example_report.json`; the summary is below.

Design + specificity for 3 pairs across 3 databases: **106 s** (~35 s/pair,
i.e. ~12 s per pair per database).

Highlighted pair (368 bp, `F=GCACTCTAGAGGTTCAAGGCC`, `R=TGGTACGTGTGGTTCAGTTTCA`):

| Database | Result | Note |
|---|---|---|
| `pisum_v2` (Cameor) | **specific** | single intended product |
| `pisum_zw6` (RefSeq ZW6) | **specific** | perfect ortholog, stored on the opposite strand — correctly recognized (R/F) |
| `unpublished_cultivar` (unpublished assembly) | 1 product, **forward primer over a cultivar-specific SNP** (mm 1+0); coordinates withheld (unpublished genome) | allele-specific behavior |

This is the payoff of local multi-database screening: the same primer pair is
clean in two cultivars but overlaps a cultivar-specific SNP in a third — which
requires screening `unpublished_cultivar`, a local unpublished assembly, directly. The two weaker pairs are again flagged with many off-target products
(R/R and F/R amplicons at degenerate sites) in every genome.

## 3. In-silico PCR (`check` mode)

Pasting the pair 1 primers and screening `pisum_v2` (no design step):

```
# pisum_v2: 1 predicted product(s)   sites/primer: {'F': 2425, 'R': 32}
    size   subject:start-end            primers    mm      Δsize
      368  chr1:85338374-85338741      F/R        0+0     -
```

The forward primer seeds at thousands of loci, but only one pairs with a
convergent reverse site inside the size window — a single 368 bp product at the
same coordinates verified in §1. Orientation is not constrained, so F/F and R/R
products would be listed too if present, each with its size gap to neighbours.

## 4. Whole-region tiling (`tile` mode)

Region `chr1:85,337,500–85,339,200` (1,701 bp, `benchmarks/example_template.fa`),
amplicon 400–600 bp, overlap 60: **4 overlapping amplicons** walk the region,
covering `3..1563` (positions 1-based on the template):

| amplicon | covers | size | rank | overlap w/ prev |
|---|---|---|---|---|
| 1 | 3–405 | 403 | A | — |
| 2 | 377–894 | 518 | B (size-resolvable) | 29 bp |
| 3 | 841–1246 | 406 | A | 54 bp |
| 4 | 1137–1563 | 427 | A | 110 bp |

Ranks come from the per-amplicon specificity check (A = unique product,
B = extra products but resolvable by size). The extreme 3' end is not covered
because a primer needs landing sequence *downstream* of what it amplifies —
extract the target with flanking padding for full CDS coverage. This whole-
region walk complements NCBI Primer-BLAST, which designs one amplicon around a
single target rather than tiling a region.

## 5. Full breeding assay (`assay`) — gene + multi-reference + VCF + risk

Target `Psat.cameor.v2.1g00050` CDS (resolved from `pisum_v2.gff3`,
chr1:5,039–6,385, +), template ±100 bp flank, screened across **3 cultivar
genomes** (pisum_v2 / unpublished_cultivar / pisum_zw6) with a synthetic VCF.

**Finding: this gene is multi-copy.** Every one of the 6 designed pairs is
flagged **risk HIGH** — each amplifies its intended locus *plus* 4–8 additional
**perfect-match, same-size products** at paralogous loci. For the 582 bp pair:

```
INTENDED  chr1:5,721-6,302     582 bp  F/R
off       chr1:26,590-27,171   582 bp  F/R  0+0 mismatch
off       chr1:68,561-69,142   582 bp  F/R  0+0 mismatch
off       chr2:366,172,812-... 581 bp  F/R  0+0 mismatch
off       scaffold1040:...     582 bp  F/R  0+0 mismatch
```

The pipeline (a) resolves the gene from GFF3, (b) uses the template's genomic
anchor to mark **only** the on-locus product as intended — the paralogs are
perfect-match products a size/identity heuristic would mislabel as "the intended
one", (c) confirms the amplicon is conserved in all 3 cultivars, and (d) detects
that one pair's reverse primer sits over the synthetic SNP at chr1:6,000. The
verdict — *no specific primer exists for this gene; it has ≥4 genome-wide
copies* — comes from screening the local assembly directly, and illustrates
pain point #9 (paralogs/duplications).

## 6. CAPS/dCAPS + output formats

A SNP-anchored assay (`--snp chr1:5878 --alt C`) forces the amplicon to span the
SNP (Primer3 target), builds the two allele amplicons, and scans 40 restriction
enzymes for a differential digest. The SNP creates an **MseI** site: the
recommended pair's product cuts to **[293, 137] bp for one allele vs [430] bp
(uncut) for the other** — a clean, gel-scorable CAPS marker. (All pairs here are
flagged risk HIGH because this locus has paralogs — the tool warns rather than
hiding it.)

Every output format renders from a single run:
**text / JSON / CSV / BED / HTML report / oligo order table / ASCII off-target
map**. See `benchmarks/assay_caps.json`, `.csv`, `.bed`, and `.html`.

A note on gel resolution: an earlier candidate SNP (chr1:5608) only shifted a
HinfI band by 23 bp — below the 25 bp default — and was correctly reported as
*not* distinguishable, illustrating that the CAPS scan judges real gel
resolvability rather than just "a site changed".

## 7. Head-to-head vs PrimerServer2

Genome: **Lotus japonicus MG20** (`lotja.MG20.gnm3`, ~455 Mbp, published), fresh
BLAST db. Three primer pairs designed by primerblast-oss on `Lj1:20,000,000+`
were run through **both** tools' specificity check against the same genome.
[PrimerServer2](https://github.com/billzt/PrimerServer2) 2.0.0b19 uses the same
core recipe (`blastn -task blastn-short -evalue 30000 -word_size 7`, then a
primer3 Tm check; off-target if a site's Tm is within `--Tm-diff` 20 °C of the
primer — matching our `--min-anneal-tm 40` floor).

| pair | product | primerblast-oss (+thermo) | PrimerServer2 |
|---|---|---|---|
| 1 | 573 bp | 1 amplicon @ `Lj1:20,000,521-20,001,093` | 1 amplicon @ same |
| 2 | 569 bp | 1 amplicon @ `Lj1:20,000,521-20,001,089` | 1 amplicon @ same |
| 3 | 570 bp | 1 amplicon @ `Lj1:20,000,521-20,001,090` | 1 amplicon @ same |

**Exact concordance** on amplicon count, coordinates and size for all three
pairs. Pair 3 is the informative case: primerblast-oss's *mismatch-only* model
flags 4 candidate off-targets, but **both tools' thermodynamic check drop them**
as non-amplifying — i.e. the optional thermo gate brings primerblast-oss into
agreement with PrimerServer2. Runtime for the check was a few seconds per tool.

primerblast-oss adds, on top of this parity: multi-database screening, CAPS/dCAPS
design, GFF3/VCF/QTL integration, whole-region tiling, experimenter risk scoring,
and — like PrimerServer2 — multiplex primer-dimer checking (`multiplex`) plus a
compatible-set *designer* (`multiplex-design`). PrimerServer2 still has a mature
hosted web server, which this does not.

*Reproducibility note:* PrimerServer2 needs `samtools`; where it was unavailable
we supplied a tiny `samtools faidx` shim backed by the same `.fai` reader. The
BLAST/primer3 computations are PrimerServer2's own.

## 8. Three-way head-to-head — NCBI Primer-BLAST **and** PrimerServer2 (Arabidopsis)

Genome: **Arabidopsis thaliana** (published TAIR10). Template `At1_5Mb`
([`benchmarks/at1_5mb.fa`](at1_5mb.fa)) = a 1,501 bp window at `chr1:5,000,000`.
The **same template / primers** were run through three tools on 2026-07-09:

- the live [NCBI Primer-BLAST](https://www.ncbi.nlm.nih.gov/tools/primer-blast/)
  web service (database *Genomes for selected eukaryotic organisms*, organism
  limited to *Arabidopsis thaliana* — taxid 3702; job `TUeQPRoBF6kwk4eWivajpPDtspbd_qmL3A`),
- [PrimerServer2](https://github.com/billzt/PrimerServer2) 2.0.0b19
  `primertool check` against a local TAIR10 db, and
- primerblast-oss `design` / `check` against the same local TAIR10 db.

**Top de-novo pair — byte-for-byte identical across all three tools:**

| | forward | reverse | product | Tm (F/R) | specificity |
|---|---|---|---|---|---|
| NCBI Primer-BLAST | `GACAAGGAATCAGCGGCTCT` | `GCAGCGTTTTGTAGTGGGTG` | 342 bp | 60.11 / 60.04 | specific (no other targets) |
| PrimerServer2 | `GACAAGGAATCAGCGGCTCT` | `GCAGCGTTTTGTAGTGGGTG` | 342 bp | 60.11 / 60.04 | 1 amplicon `1:5000421-5000762` |
| primerblast-oss | `GACAAGGAATCAGCGGCTCT` | `GCAGCGTTTTGTAGTGGGTG` | 342 bp | 60.1 / 60.0 | rank A, 1 product `1:5000421-5000762` |

**Specificity concordance across three primer pairs** (primerblast-oss `check` vs
PrimerServer2 `check`, same TAIR10 db, both with their thermodynamic model):

| pair | forward / reverse | PrimerServer2 | primerblast-oss |
|---|---|---|---|
| atA | `GACAAGGAATCAGCGGCTCT` / `GCAGCGTTTTGTAGTGGGTG` | 1× 342 bp `1:5000421-5000762` | 1× 342 bp `1:5000421-5000762` |
| atB | `GGACGAAGCAGGAGATGGAG` / `GCAGCGTTTTGTAGTGGGTG` | 1× 317 bp `1:5000446-5000762` | 1× 317 bp `1:5000446-5000762` |
| atC | `GGACGAAGCAGGAGATGGAG` / `TGATCCTCCTTACACGCAGC` | 2× (332 bp `…777`, 356 bp `…801`) | 2× (332 bp `…777`, 356 bp `…801`) |

**Exact concordance** on amplicon count, size, and genomic coordinates for every
pair — including the two-product `atC` case, where both tools independently find
the same pair of co-migrating-ish amplicons (332 / 356 bp). PrimerServer2's Tm
values match NCBI's to the second decimal (both use primer3 `oligotm`); the
predicted amplicon coordinates match primerblast-oss exactly.

- **Design parity:** primerblast-oss's #1 de-novo pair is the pair NCBI returns as
  its Primer pair 1 (template positions 422..441 / 744..763; product 342 bp).
- **Beyond both:** for the same pair primerblast-oss additionally reports the
  forward×reverse primer-dimer / hairpin ΔG (F×R ΔG −2.89 kcal/mol, worst −4.82 —
  OK), and can pick a mutually compatible *multiplex* set across several targets
  (`multiplex-design`) — PrimerServer2 offers multiplex-dimer *checking*, and NCBI
  neither.

On this published Arabidopsis locus primerblast-oss **matches both NCBI
Primer-BLAST and PrimerServer2** on the primer it picks and on the specificity
verdict, while adding dimer thermodynamics and multiplex-set selection on top.

### 8b. Six-locus NCBI Primer-BLAST panel

To go beyond one locus, six pairs drawn from the automated benchmark below
(§9) — three "clean" single-product loci, one duplicated locus, and the two loci
where primerblast-oss and PrimerServer2 disagreed — were each submitted to the
live NCBI Primer-BLAST service (organism *Arabidopsis thaliana*, taxid 3702) and
compared with both local tools on the same primers (2026-07-09):

| locus | product | NCBI Primer-BLAST | PrimerServer2 | primerblast-oss |
|---|---|---|---|---|
| 1_2767379 | 448 bp | specific (1) | 1 | 1 |
| 2_7387233 | 172 bp | specific (1) | 1 | 1 |
| 3_2607814 | 383 bp | specific (1) | 1 | 1 |
| 1_5533258 | 433 bp | specific (1) | 2 | 2 |
| 1_13830895 | 303 bp | specific (1) | 2 (+365) | **1** |
| 4_18583553 | 350 bp | not specific (+3530 Mt) | 2 (+1980) | 1 |

On the three clean loci **all three tools agree exactly**. The other three are the
informative cases, and each disagreement is a *single* off-target sitting on one
tool's acceptance threshold — no tool is a strict superset of another:

- **1_13830895** — PrimerServer2 reports an extra 365 bp off-target; **NCBI and
  primerblast-oss both reject it** (the site's reverse primer is not 3'-anchored).
  Here NCBI confirms primerblast-oss's stricter 3'-end rule against PrimerServer2.
- **1_5533258** — primerblast-oss and PrimerServer2 both report a second 433 bp
  product ~7 kb from the target whose reverse primer anneals weakly (Tm ≈ 45 °C,
  2 mismatches); NCBI drops it. Here the two local tools agree and NCBI is the
  stricter one on a low-Tm site.
- **4_18583553** — NCBI flags a 3,530 bp forward/forward product on the
  *mitochondrion* (primer 3' ends mismatched) that primerblast-oss's 3'-anchor
  rule rejects; PrimerServer2 instead flags a different 1,980 bp nuclear site that
  NCBI does not. All three differ by one borderline product.

So on real Arabidopsis loci primerblast-oss sits **squarely within the NCBI /
PrimerServer2 range** — matching NCBI against PrimerServer2 on one locus and
PrimerServer2 against NCBI on another, with no systematic over- or under-calling.
Remaining differences are borderline off-targets near a Tm or 3'-alignment
threshold, plus the fact that NCBI screens its own *Arabidopsis* representative
assembly rather than the local TAIR10 FASTA — not algorithmic errors.

## 9. Automated multi-locus concordance vs PrimerServer2 (40 Arabidopsis loci)

The head-to-heads above use a handful of hand-checked pairs. To measure
concordance at scale without cherry-picking, `benchmarks/head_to_head_ps2.py`
selects **40 low-N 1,500 bp windows spread across all five TAIR10 chromosomes**,
designs a Primer3 pair in each, and predicts that pair's amplicons with **both**
tools against the same TAIR10 BLAST database. Parameters were matched on both
sides: off-target size window **50–2,000 bp**, PrimerServer2 `--Tm-diff 20`
against primerblast-oss's thermodynamic gate (primer3-py), and PrimerServer2's
amplicon cap raised so neither tool truncates. Concordance is scored on the exact
set of predicted amplicons (count, product size, and genomic coordinates).

| locus set | n | exact-coordinate concordance |
|---|---|---|
| all designed loci | 40 | **33 / 40 (82 %)** |
| non-repetitive loci (≤ 3 predicted amplicons) | 36 | **33 / 36 (92 %)** |
| repetitive / multi-copy loci (> 3 amplicons) | 4 | 0 / 4 (see below) |

The residual disagreements are **understood, not random**, and fall into two
groups:

- **Repetitive / multi-copy loci (4/40).** Both tools agree the primer is
  non-specific (many products); they differ only in *how many* individual repeat
  copies or tandem-repeat "ladder" rungs each enumerates. Any workflow would
  reject these primers regardless, so the exact count is moot.
- **Marginal 3'-end sites (3/36 non-repetitive loci).** In every case
  PrimerServer2 reports **one extra off-target** that primerblast-oss does not,
  and in every case that off-target depends on a primer binding site whose **3'
  end is not fully aligned** — e.g. locus `4_18583553`, where the reverse primer
  aligns only 18 of 20 bases (3'-terminal 2 nt unaligned), or `1_13830895`, where
  the forward primer's 3' end is unaligned (both confirmed by `blastn-short`).
  primerblast-oss's priming model **requires the 3' end to anchor** (terminal
  match + limited 3'-window mismatch), so it treats such sites as non-amplifying;
  PrimerServer2 keeps them because the overall duplex Tm is high enough. This is a
  deliberate model difference, not a defect: primerblast-oss is the stricter side
  on 3'-priming competence (biochemically the dominant factor for extension),
  while PrimerServer2 is more conservative and flags more candidate off-targets.

So on realistic, non-repetitive primers the two tools agree on **92 %** of loci
exactly, and the ~8 % that differ do so for one explainable reason — the 3'-anchor
vs Tm-window priming threshold — with primerblast-oss taking the stricter,
extension-competent-only interpretation. No discordance traced to an
implementation error.

## 10. Live NCBI direct-primer regression

The external service is deliberately not called from CI. Instead,
[`ncbi_live_regression.json`](ncbi_live_regression.json) records one polite,
browser-submitted smoke comparison with fixed public inputs. On 2026-07-10 JST,
the official NCBI Primer-BLAST job
`fXegCnrAd2hQVnJTfzNWYQUoR1MoO1xOKQ` checked
`GGTTCACCGCTCTCACTCAA` / `CTCCCTCAGTTGCAACCCAT` against
`NC_045512.2` with the RefSeq representative-genomes database restricted to
SARS-CoV-2. NCBI reported one specific 258 bp product at `28428-28685`; the
current local `check` run against the same accession FASTA also returned exactly
one 258 bp product at the same coordinates (0+0 mismatches).

This is an external integration regression only, not evidence of plant-genome
or NCBI-wide equivalence. The JSON records the source FASTA SHA-256, inputs,
job ID, and expected comparison result so a future browser run can detect drift.

## 11. TAIR10 rerun and real-genome batch check (2026-09-27)

These are fresh measurements with the current full-length verification engine,
not a reuse of the earlier concordance or synthetic speedup figures. The genome
is Ensembl Plants release 63 `Arabidopsis_thaliana.TAIR10.dna.toplevel.fa`;
the uncompressed SHA-256, versions, compatibility adapter and evidence limits
are in [the provenance record](results/2026-09-27-tair10-provenance.json).
The BLAST DB includes chromosomes 1–5, Mt and Pt. Each tool used two threads.

### Forty-locus PrimerServer2 rerun

[Raw result](results/2026-09-27-tair10-40-loci.json): 40/40 windows yielded a
primer pair. Product-count concordance was **32/40 (80%)**; exact size and
coordinate concordance were both **31/40 (77.5%)**. The historical deterministic
sampler selected 12/9/10/8/1 windows on chromosomes 1/2/3/4/5, respectively;
this is not a balanced or randomly sampled performance estimate.

Nine loci differed: `1_13830895`, `1_16596774`, `1_22128532`, `2_1500`,
`2_4925322`, `3_7820442`, `3_13033070`, `4_5310658`, `4_18583553`.
For example, at `1_16596774` both tools retained the 121-bp product at
`1:16598141-16598261`; OSS additionally reported 1992 bp at
`3:11317267-11319258`, while PS2 reported 247 bp at `2:3014358-3014604`.
At `3_7820442`, only OSS reported 1066 bp at `5:6632497-6633562`.

These observations are not proof that either prediction is biologically correct.
The tools use different binding/thermodynamic models, and their primer3-py
versions differ. No causal attribution of the nine disagreements is claimed.
The new result must not be relabeled as the earlier 33/40 concordance result or
as completed acceptance for Issue #32; external comparisons and disagreement
review remain open.

### Ten real-genome primers: batch versus legacy

Twenty-base primers were sampled deterministically across the five nuclear
chromosomes. Both modes used the same pool, DB and full-length verification.
[Raw result](results/2026-09-27-tair10-batch.json): **16,251 priming sites and
all per-primer metadata matched exactly**, including the canonical evidence hash.
This is site/metadata equality; it is not a separate pair-level amplicon experiment.

| Mode | Screening seconds | Sampled process-tree RSS, MiB |
|---|---:|---:|
| Per-primer legacy | 302.17 | 669.63 |
| Batched | 315.91 | 2476.12 |

Observed legacy/batch time ratio: **0.957×**. This run does **not** demonstrate
real-genome speedup or a memory improvement. Sampling sums the worker and live
descendants' `/proc` VmRSS every 10 ms, includes BLAST and excludes the
supervisor. Shared pages may be counted twice; this is a sampled RSS estimate,
not an exact physical-memory peak. The 40-locus and GUI workloads overlapped
these measurements, so timings should not be treated as isolated performance
estimates. Full-length site evaluation can dominate BLAST startup savings.

The 100/500-primer real-genome runs were deferred under the requested computation
budget after the ten-primer result; the partially started 100-primer worker was
terminated. The earlier synthetic 10/100/500 measurements remain a separate
experiment. Issue #34 stays open for larger-scale acceptance and memory work.

Reproduce the bounded check on Linux/WSL (BLAST DB already built):

```bash
python benchmarks/real_genome_batch.py --genome /path/tair10.fa \
  --db /path/tair10.fa --threads 2 --counts 10 --out batch.json
# Expensive panel: explicitly request --counts 10,100,500
```

No result in this section constitutes Wet validation.

## 12. Exact-locus and duplicate-evidence repair review (2026-10-02)

[PR #62](https://github.com/light-suzuki/primerblast-oss/pull/62) preserves
genome-verified exact primer loci in tandem repeats and coalesces identical
binding alignments. Distinct primer identities, 3' endpoints and gapped
alignment evidence remain separate. See [the identity rules](../docs/priming-site-identity.md).

### Independently rerun small checks

The review pinned baseline `3a8d1931ffec168cfad309521112da4445b86fa8` and
implementation `cdb827a37b3688156f28ab81c912d909f89400de`.
[Machine-readable result](results/2026-10-02-pr62-synthetic-review.json) records
the synthetic checks, timings, versions and commits. Python was 3.12.3,
BLAST+ 2.12.0+, primer3_core 2.6.1 and primer3-py 2.3.1.

| Check | Baseline | PR implementation |
|---|---:|---:|
| New exact-site / identity regressions | 12 passed, 18 failed | 30 passed |
| Full Python suite | Not rerun in this review | 271 passed |
| Real-tool continuous synthetic checks | Not rerun in this review | 20/20 passed |

The new regression's independent substring oracle expects six repeat products
of 130, 132, 134, 136, 138 and 140 bp. Injected complete HSPs isolate
post-BLAST realignment; they do not measure BLAST seed/reporting completeness.
Both strands, partial HSPs, contig edges, indels and distinct evidence are covered.
The old module was loaded in an isolated process against the same new tests;
18 failures were reproduced without changing the reviewed implementation.

The continuous synthetic run exercised actual BLAST+, Primer3, thermodynamics,
F/F and swapped-label products, original/changed-oligo separation, native CLI
exports, reference FASTA and gene annotation. Its timed operations summed to
**2.0626 seconds**. This is one small-fixture run, not process wall time,
an isolated performance comparison or a whole-genome speedup.

Reproduce the fixed small checks (external tools and the `thermo` extra needed
for the second command):

```bash
python -m pytest -q tests/test_realign_site_identity.py
python benchmarks/continuous_benchmark.py --max-seconds 30 --json-out synthetic.json
```

### DoTs whole-genome panel reported in PR #62

The following measurements are transcribed from the
[PR author's report](https://github.com/light-suzuki/primerblast-oss/pull/62).
They were **not rerun in this review**; the underlying bulk HSP/output artifacts
are not committed here. Keep these reported measurements separate from the
independent small checks above.

The reported reference is all seven Ensembl Plants release-63 TAIR10 records,
119,667,750 bp, uncompressed FASTA SHA-256
`85c83b6dd6820769dae5df190adda7ca0762872d61e5634a91f1d14c8f4fd8ce`.
Baseline/fixed commits are the same pins as above. Each literal F/R reaction
used a whole-genome BLAST search, with saved HSPs replayed into both engines.
A bounded cache memoized only an unchanged fitting helper; native-output
parity was reported. These are output comparisons, not native runtime timings.

| Separate panel | Pairs | Evaluation | Baseline rows | Fixed rows | Exact oracle events recovered by both |
|---|---:|---|---:|---:|---:|
| Published experimental-source pairs | 737 | Genome realignment + default thermo gate | 1,258 | 1,215 | 751/751 |
| Published computational Toal markers | 2,072 | HSP-only, no thermo gate | 7,792 | 7,792 | 2,075/2,075 |
| Prior repository controls | 40 | Genome realignment + default thermo gate | 93 | 92 | 56/56 |

The 737 pairs comprise [Liu 2012](https://doi.org/10.1186/1746-4811-8-12)
(327), [Pant 2009](https://doi.org/10.1104/pp.109.139139) (181), and
[Păcurar 2012](https://doi.org/10.1093/jxb/err422) (229).
[Toal 2016](https://doi.org/10.1104/pp.16.00354) contributes the separate 2,072
computational markers. The 2,809 literature reactions were reported unique
after ignoring F/R slot order; an ambiguous additional Liu block was excluded
from those totals. Published experimental provenance does not turn this
sequence comparison into prospective wet-PCR validation.

Product windows were 50–15,000 / 50–2,000 / 50–10,000 bp for
Liu / Pant / Păcurar, and 50–2,000 bp for Toal and historical controls.
The exact oracle enumerated full-length literal matches on the same linear
reference in those windows. Neither panel tests exhaustive imperfect binding.

The reported experimental panel removes 43 identical rows across 14 reactions,
retaining all 1,215 unique product records and 1,213 coordinate footprints.
The two repeated footprints retain distinct primer identities; the historical
case with distinct 3' endpoints also remains separate. Native product-record
sets were reported unchanged except for the derived `nearest_gap`, which is
recomputed after deduplication. For example, one candidate's gap changes from
0 to 370 bp when repeated copies of its own row are removed.

Raw-HSP high-copy warnings remain conservative. The reported seven subjects
are below a 5,000-subject cap; a high-copy warning is not itself evidence that
this subject cap was hit. A 200-site preview can be clipped while enumeration
uses the full accepted list. The repair does not make BLAST exhaustive, resolve
all imperfect alignment ties, prove laboratory amplification, or adjudicate
the nine PrimerServer2 disagreements in section 11.

## 13. PCR progress, bounded reads and FASTA usability (2026-10-02)

The GUI now reports server-side stages and processed counts, retains timing
after completion, and publishes completed DB/oligo-hypothesis units as partial
results. Unfinished searches are explicitly pending; an early BLAST candidate
is not reported as a finished PCR product. Existing CLI engine-result contracts
remain unchanged. Thread-local FASTA read sessions close their handles at the
end of each operation; identical primer/window alignments use a 4096-entry cache.

| Synthetic verification | Result |
|---|---|
| Existing real-tool continuous suite | **20/20**, 1.5831 s summed timed operations |
| 500 independent opens, 26 bases/read, 4000 bp synthetic FASTA | 1.188201 s |
| Same reads in one read session | 0.002629 s; all bases identical |
| Browser fragment/clipboard example | 120 bp shown; copied reference FASTA contains 120 bases |

Artifacts: [continuous suite](results/pcr-progress-20261002.json) and
[read-session measurements](results/read-session-20261002.json). The read test
used Python 3.12.3 in WSL with its temporary synthetic file on a Windows-mounted
workspace. It measures a small repeated-read workload, not an end-to-end PCR
speedup or whole-genome acceptance. Timing varies with filesystem/cache state.
Private local check reports are not included in these public artifacts.

Reproduce from a source checkout:

```bash
PYTHONPATH=. python benchmarks/read_session_benchmark.py --work-dir .local --reads 500
PYTHONPATH=. python benchmarks/continuous_benchmark.py
python scripts/readme_demo.py --port 8880
```

The [screenshot guide](../docs/screenshots/README.md) gives the synthetic primer
inputs. Predicted products expose fragment lengths, per-product FASTA downloads
and text copying. Zero-product results explain why no product FASTA exists;
failed extraction retains a product's coordinates/length and reports the error.

## 14. Batch screening and memory

The 2026-12-26 TAIR10 comparison used Linux on WSL2, BLAST+ 2.12.0,
two BLAST threads and full-length realignment. Each row compares the
same primers and reference across three paths. Both primer digests and
the digests over all ordered sites and per-primer metadata agreed across
all three paths within every row. One invocation per primer is the baseline.
The third path limits the number of queries per BLAST process.

Each timing cell shows **wall seconds / sampled peak MiB**. RSS was
sampled every 10 ms for the worker and its descendants including BLAST.
This excludes the supervisor, may double count shared pages and can miss
short peaks. Jobs overlapped on a shared workstation. Each path ran once.

| Word size | Primers | Sites | Individual | One batch | Bounded batch | Queries per batch |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 10 | 16,028 | 371.34 / 676.9 | 523.45 / 2476.3 | 406.83 / 968.2 | 2 |
| 16 | 10 | 22 | 0.48 / 83.8 | 0.05 / 79.7 | 0.06 / 86.6 | 10 |
| 16 | 100 | 687 | 5.05 / 89.7 | 0.24 / 108.0 | 0.67 / 92.3 | 10 |
| 16 | 500 | 2,660 | 26.65 / 92.7 | 0.75 / 144.5 | 3.72 / 94.2 | 10 |

- [Default word size 7](results/2026-12-26-tair10-batch.json). The
  individual and one-batch measurements preceded the memory patch. The
  two-query run followed it. The latter used about 61% less sampled peak
  RSS than the earlier unbounded run, and still exceeded the individual
  baseline in both time and memory. This comparison cannot isolate
  chunking from other memory changes or machine activity.
- [Word size 16](results/2026-12-26-tair10-w16.json). This is a different,
  lower-output workload, chosen to measure larger pools on the same DB.
  Even on the identical ten inputs the site count fell from 16,028 to
  22. Its speedups do not apply to the default sensitivity settings.
  No full-genome measurement at word size 7 with 100 or 500 primers was
  made here. The application defaults remain unchanged.
- The ten primers match the §11 input digest. Why did the default site
  count change? In a separate diagnostic run, recording sites immediately
  before the [identity check](../docs/priming-site-identity.md) gave
  16,251 occurrences from 1,074,639 HSPs. Exactly 223 sites each had
  support from two HSPs. Keeping every occurrence and restoring the two
  corresponding site-count fields reproduced the §11 evidence digest.
  Deduplicating these occurrences gave 16,028 sites and the current
  digest. This reconstruction used the current parser. It did not run the
  September executable.
- The synthetic continuous benchmark passed all 23 checks, including
  repeated sequences with distinct names, per-query metadata and a
  partial final batch. See the [40-pair regression](../docs/BATCH_PANEL.md)
  for product comparisons, high-copy limitations, the historical duplicate
  and the separate PrimerServer2 comparison.

To reproduce each three-way run on the matching TAIR10 DB and FASTA,
set `DB` and `GENOME` to their respective paths. The original default
baseline can be revisited at revision `183cf0a` without the two new flags.

```sh
python3 benchmarks/real_genome_batch.py --db "$DB" --genome "$GENOME" \
  --reference-label TAIR10 --threads 2 --counts 10 --word-size 7 --batch-size 2
python3 benchmarks/real_genome_batch.py --db "$DB" --genome "$GENOME" \
  --reference-label TAIR10 --threads 2 --counts 10,100,500 --word-size 16 --batch-size 10
python3 benchmarks/continuous_benchmark.py
```

## Reproduce

```bash
DB="$HOME/.codex/blast_databases"
# design (single- and multi-db)
python benchmarks/run_benchmark.py
python benchmarks/run_benchmark.py --db $DB/pisum_v2 --db $DB/unpublished_cultivar --db $DB/pisum_zw6
# in-silico PCR
python -m primerblast_oss check \
  --forward GCACTCTAGAGGTTCAAGGCC --reverse TGGTACGTGTGGTTCAGTTTCA --db $DB/pisum_v2
# whole-region tiling
python -m primerblast_oss tile --template-fasta benchmarks/example_template.fa \
  --amplicon-min 400 --amplicon-max 600 --overlap 60 --candidates-per-tile 4 --db $DB/pisum_v2
# full breeding assay (gene + 3 refs + VCF)
python -m primerblast_oss assay --gene Psat.cameor.v2.1g00050 --gene-feature cds \
  --gff3 $DB/pisum_v2/pisum_v2.gff3 --genome $DB/pisum_v2.fa \
  --db $DB/pisum_v2 --db $DB/unpublished_cultivar --db $DB/pisum_zw6 \
  --vcf benchmarks/synthetic_variants.vcf --flank 100 --product-size 150-600
# CAPS marker across a SNP
python -m primerblast_oss assay --snp chr1:6385 --alt A --genome $DB/pisum_v2.fa \
  --db $DB/pisum_v2 --flank 250 --format text
# NCBI head-to-head (Arabidopsis): de-novo design + specificity vs a local TAIR10 db
python -m primerblast_oss design --template-fasta benchmarks/at1_5mb.fa \
  --template-id At1_5Mb --product-size 300-400 --num-return 5 \
  --db $DB/tair10 --genome-fasta $DB/tair10.fa
# multiplex-set design across several targets (beyond NCBI Primer-BLAST)
python -m primerblast_oss multiplex-design --template-fasta benchmarks/multi_targets.fa \
  --product-size 80-300 --candidates-per-target 5 --require-specific \
  --db $DB/tair10 --genome-fasta $DB/tair10.fa
# PrimerServer2 side of the Arabidopsis head-to-head (section 8), same TAIR10 db:
#   printf "atA GACAAGGAATCAGCGGCTCT GCAGCGTTTTGTAGTGGGTG\n" > q.txt
#   primertool check q.txt $DB/tair10.fa -t q.tsv        # PrimerServer2 2.0.0b19
# Automated 40-locus concordance vs PrimerServer2 (section 9):
python benchmarks/head_to_head_ps2.py \
  --genome $DB/tair10.fa --db $DB/tair10.fa \
  --primertool /path/to/primertool \
  --n-loci 40 --check-size-min 50 --check-size-max 2000 --out h2h.json
```
