# TAIR10 batch regression on 40 existing pairs

This comparison reuses the designed pairs in the
[September panel](../benchmarks/results/2026-09-27-tair10-40-loci.json).
It does not redesign them or rerun PrimerServer2 (PS2). The historical
PS2 and OSS predictions disagreed on exact products in nine of the 40
rows. Neither was an experimental reference standard.

## Measured results

The first replay used the specificity engine at `183cf0a` and shared
realignment of identical inputs. A second run on the bounded-batch code
at `5b907e3` used `--independent` with the default one-batch-per-pair
setting. All counts below were the same. Both used BLAST+ 2.12.0 and
primer3-py 2.2.0. The FASTA
digest matched the original provenance. All seven BLAST subjects matched
the FASTA by identifier and normalized sequence.

| Comparison | Result |
|---|---:|
| Independent BLAST runs, batch / single | 40 / 80 |
| Identical per-primer inputs after routing | 80/80 |
| BLAST rows per path | 4,334,066 |
| Accepted binding sites before thermodynamics | 24,753 |
| Malformed rows / failed realignments / unresolved thermo sites | 0 / 0 / 0 |
| Equal current pair results across paths | 40/40 |
| Current predicted products per path | 92 |
| Exact product multiset agreement with stored OSS | 39/40 |
| Unique size-and-interval agreement with stored OSS | 40/40 |
| Pairs with complete search status | 0/40 |

All pairs triggered the high-copy flag. Even the smallest per-pair raw count
was 44,131, so at least one primer in each pair exceeded the 10,000-hit
threshold. No batch-specific discrepancy was observed. In the second run
the two paths independently realigned the BLAST rows for each of the
80 primers and agreed on every site and per-primer metadata field.
Both runs use the same panel, parser and reference. Neither provides
an independent biological validation set.

**Why the strict check exits with status 1.** One-based panel row 34 has
21 stored products at 20 distinct size-and-interval combinations. Both current
paths reported the same 20 products. A separate rerun through the original
panel's `in_silico_pcr` entry point confirmed the same 20 combinations.
In a process-local diagnostic on that row only, returning a fresh identity
for every occurrence from `_site_identity` disabled [site deduplication](priming-site-identity.md)
at parsing and enumeration. This restored the exact 21-entry multiset.
The diagnostic changed no search thresholds or production code. The strict
comparison retains the multiplicity difference. The nine historical PS2
disagreements remain unadjudicated.

## Comparison

1. Verify the indexed public FASTA against the SHA-256 in the
   [provenance record](../benchmarks/results/2026-09-27-tair10-provenance.json).
   Check every BLAST database subject against the FASTA with `blastdbcmd`,
   comparing sequence identifiers and uppercase bases independent of wrapping.
2. Run the current pair workflow with one two-query `blastn-short` invocation
   per pair. Run the same primers through the legacy single-query path, one
   real BLAST invocation per primer. The 40 batches contain two queries each,
   never one pool of 80.
3. Check each routed query identifier against its expected value. Compare the
   remaining 15 BLAST fields as text, preserving row order and duplicates.
   A malformed row or an unexpected identifier stops the comparison.
4. By default, identical parser inputs reuse a deep copy of the same full-length
   genome realignment and metadata, before thermodynamic annotation. Changed
   inputs trigger independent realignment and fail the raw comparison. Use
   `--independent` to force two separate realignments even for identical inputs.
5. Run thermodynamics, product enumeration and pair classification separately
   on both paths. Compare the complete pair result, including orientations,
   on/off-target lists, specificity and search completeness. As in the original
   panel, no design-coordinate anchor is supplied here. Compare the combined
   product multiset by size and genomic interval against the stored OSS result.
   Also report set equality without multiplicity as a diagnostic. It cannot
   replace the multiset comparison because distinct alignments can yield the
   same outer coordinates. The stored panel lacks per-site metadata, orientations and classifications,
   so those comparisons apply only between the two current paths.

The exit status is nonzero for different routed data, site/metadata or pair
results, or changed saved OSS products. Search limitations and historical PS2
disagreements are reported separately. Equality cannot establish that the
search was exhaustive or that a predicted product occurs experimentally.

## Reproduction

Use a matching local BLAST+ database and indexed FASTA. The defaults use
one worker, two threads per BLAST invocation and the frozen local-strict
profile, 50–2,000 bp product range and thermodynamic gate.

```sh
python3 benchmarks/replay_batch_panel.py --genome /path/tair10.fa --db /path/tair10 --workers 10 --independent
python3 -m pytest -q tests/test_batch_panel.py
```

The script prints a per-pair JSON record to standard error and aggregate JSON
to standard output. It reports panel row numbers instead of primer sequences
or genomic intervals. The panel digest uses LF line endings. The ten concurrent
workers in this run were for regression checking only. No throughput or memory
comparison should be inferred.

## The nine historical PS2 disagreements

The frozen lists contain sizes and outer intervals. Comparing them as
distinct intervals per pair gives four pairs with extra intervals only on
the PS2 side, two only on the OSS side and three with different extras on
both sides. Every pair has at least one shared interval. Removing repeated
entries resolves none of the nine disagreements.

| Panel row (1-based) | Shared | OSS only | PS2 only | Repeated OSS entries beyond first |
|---:|---:|---:|---:|---:|
| 6 | 1 | 0 | 1 | 0 |
| 7 | 1 | 1 | 1 | 0 |
| 9 | 1 | 0 | 8 | 1 |
| 13 | 4 | 0 | 1 | 0 |
| 15 | 15 | 6 | 2 | 0 |
| 25 | 1 | 1 | 0 | 0 |
| 27 | 2 | 3 | 0 | 0 |
| 34 | 13 | 7 | 13 | 1 |
| 39 | 1 | 0 | 1 | 0 |
| **Total** | **39** | **18** | **27** | **2** |

All stored lengths match inclusive interval spans. On row 7, equal product
counts hide different intervals. Within each row, no OSS-only interval
overlaps a PS2-only interval on the same subject. A small shift of the same
interval therefore cannot explain these differences. Row 15 has six
equal-length comparisons between exclusive intervals, counting the Cartesian
product of the two lists. Equal length does not identify the same locus.
The repeated intervals on rows 9 and 34 are counts of stored entries.
Only row 34 lost an entry in the current OSS replay.

### Current OSS checks at PS2-only endpoints

A second, targeted check reran the nine existing pairs with BLAST+ 2.12.0
and primer3-py 2.2.0 against the verified TAIR10 inputs above. It used the
panel's existing local-strict settings. After BLAST, the script only fetches
candidate windows containing a saved outer endpoint on the required strand.
It observes the current full-primer fitting code without changing its return
values. This limited projection reproduced all 57 distinct OSS intervals
across these rows and none of the 27 PS2-only intervals.

Each PS2-only interval contributes two endpoint occurrences, including
repeated use of an endpoint across intervals. OSS requires a plus-strand
5′ start and a minus-strand 5′ end. Either primer is eligible on each side,
as in OSS product enumeration. The table reports the furthest stage reached
at each endpoint across all nominated alignments.

| Furthest stage | Endpoint occurrences |
|---|---:|
| Candidate window covered the endpoint, but no fit with both termini mapped placed the 5′ end there | 15 |
| A fit placed the 5′ end there, but no such fit matched the terminal 3′ base | 9 |
| A terminal match existed, but all such fits exceeded a total or 3′-window mismatch limit | 17 |
| A site passed alignment checks, but none survived the thermodynamic gate | 0 |
| At least one site survived both checks | 13 |
| **Total** | **54** |

Every PS2-only interval lacked at least one qualifying OSS endpoint before
thermodynamic gating. No selected site had unresolved thermodynamic evidence.
These observations explain why the **current OSS pipeline** does not reproduce
the 27 intervals. They cannot identify which alignments PS2 used. In particular,
the nine terminal-mismatch occurrences are endpoint counts, unrelated to the
count of discordant panel rows.

The saved comparison lacks PS2 candidate alignments, gate decisions and
rejected sites. It cannot explain PS2's omission of the 18 OSS-only intervals
or attribute a historical difference to a library version. That attribution
requires corresponding intermediate software evidence. Demonstrating actual
amplification or identifying a band requires experimental observations.
The endpoint projection provides no independent search-completeness estimate.

### Reproduction of the discrepancy audit

The first command needs only the saved panel. The second adds the targeted
endpoint check and reports unordered pairs of endpoint statuses per row.

```sh
python3 benchmarks/compare_saved_panel.py
python3 benchmarks/compare_saved_panel.py --genome /path/tair10.fa --db /path/tair10
python3 -m pytest -q tests/test_saved_panel.py
```
