# L4385-G: S stops helping in GC-rich genomes and starts helping below GC 0.5


*Recorded as **L4385-G**: dcf-math used L4385 for a different round the same day (see the collision note in LEDGER.md).*
**Gary NOMEREMORTAL Mason** · Digital Cosmos Framework · 2 January 2027

**Result: 4 of 7 passed.** Frozen and hashed in LEDGER.md (freeze commit f01176b). The raw output was committed in 155378f before grading. Both quality gates passed (band A 45 scored, band B 64). No genome was dropped; one band-B genome (*Spirosoma linguale*, measured GC 0.502) was reported but not scored. Not for medical use.

## What was tested

- **Leads.** E107 (refit the GC + ln S switch-rate model on the pooled L4337 + L4345 genomes; is a GC × ln S term needed?), E106 (is the error larger below GC 0.67?) and E104 (does the model, or S at all, carry over below GC 0.5?).
- **Frozen models** (development fits on seen rounds), on the ln(rate) scale, rate = `--draft` switches per 1,000 homopolymer runs:
  - A_pool (148 genomes): −0.6733 + 0.2476·GC + 0.7234·ln S
  - A_int: adds a GC × ln S term
  - A_gc: −0.3121 + 4.5410·GC
  - B_low (50 seen genomes with GC < 0.50): −3.3088 + 4.5666·GC + 0.5997·ln S
  - B_gc: −0.6682 + 3.3010·GC
  - the L4345 model, unchanged
- **Data.** 110 complete reference genomes, one per unseen genus, chosen by `dcf_select_v2.py` from the NCBI Datasets API (accession sort): 45 with reported GC 63–76% (band A) and 65 with reported GC 28–50% (band B).
- **Method.** Rates and S from the frozen `analyse()` of `dcf_bands_L4305.py`; paired sign-flip and permutation tests, 20,000 replicates, seed 4385.

## Results

| | prediction | result | verdict |
|---|---|---|---|
| P1 | A: pooled GC + ln S beats GC only (p < 0.05) | MAE 0.226 vs 0.208, p = 0.90 | **FAIL** |
| P2 | A: interaction term improves MAE by no more than 0.01 | 0.229 vs 0.226 | PASS |
| P3 | A: MAE ≤ 0.20 and \|bias\| ≤ 0.10 | MAE 0.226, bias −0.069 | **FAIL** |
| P4 | B: L4345 model bias ≤ −0.80 | −1.348 | PASS |
| P5 | B: GC + ln S beats GC only (p < 0.05) | MAE 0.330 vs 0.369, p = 0.0035 | PASS |
| P6 | B: partial Spearman(S, rate \| GC) > 0, p < 0.05 | +0.272, p = 0.015 | PASS |
| P7 | A: larger error below GC 0.67 (p < 0.10) | +0.009, p = 0.44 | **FAIL** |

- **Expectation.** I expected about 3.75 of 7, with P5 at only 20% and P6 at 35%. The two I rated least likely passed; P1, which I rated 60%, failed.
- **Other graded-run numbers.** Band A: ρ(GC, rate) = +0.47, ρ(S, rate) = +0.32, and GC and S were strongly correlated (ρ = +0.78). The old L4345 model scored MAE 0.223 on band A. Band B: ρ(GC, rate) = +0.62, ρ(S, rate) = +0.26, ρ(GC, S) = +0.07; B_low bias +0.014.

## Development checks after grading (not graded)

- **One cluster explains the band-A failure.** Nine of the 45 band-A genomes are planctomycetes (*Urbifossiella*, *Maioricimonas*, *Mucisphaera*, *Engelhardtia*, *Rohdeia*, *Pirellulimonas*, *Saltatorellus*, *Aquisphaera*, *Limnoglobus*). They sit next to each other in accession order because they come from one large sequencing project. All nine show fewer switches than predicted:

  | group | n | bias, pooled model | MAE, pooled | MAE, GC only | mean S |
  |---|---|---|---|---|---|
  | planctomycetes | 9 | −0.435 | 0.435 | 0.342 | 105.7 |
  | the other 36 | 36 | +0.022 | 0.174 | 0.175 | 92.7 |

  Their high S pushes the S model's prediction up while their rate stays low. Without them the two models tie (0.174 vs 0.175), so even then S added nothing in this round. This grouping was found after grading and is a post-hoc reading, not a result.
- **The largest band-B misses** are spread across groups (*Saprospira*, *Hippea*, *Niabella*, *Pseudopedobacter*, *Photorhabdus*), with no single cluster.

## What it means

- **E107 fails as a blind claim.** The pooled model did not beat GC alone on this set. Across the two blind GC-rich rounds, S helped in L4345 (p = 0.002) and hurt here (p = 0.90). The honest summary is that S's value in GC-rich genomes depends on which lineages are in the sample.
- **E104 reverses the earlier reading.** L4305 (n = 20) said S carries no information below GC 0.5. On 64 unseen genomes, S orders the switch rate with GC held (partial ρ = +0.27) and the S model cuts the error by about 10% (p = 0.0035). In band B, S is nearly independent of GC (ρ = +0.07), which is the setting where it can add information. The gain is small: typical error is still about ±39% (exp 0.33).
- **No interaction is needed** (P2), and **the L4345 model cannot be carried below GC 0.5**: it over-predicts low-GC rates by about 3.8-fold (P4).
- **E106 is not supported.** The error is no larger below GC 0.67 in this set.
- **The accession-sort selector clusters lineages.** Taking the first N unseen genera in accession order let one sequencing project supply a fifth of band A. That is a design weakness of the selector, not of the model, and it needs fixing before the next model round.
- **Limits.** The switch rate measures how the gene finder behaves on a genome. It is not a biological claim about the organism.

## Seen lists

`seen_names.txt` gained 110 names (now 680 lines) and `seen_accessions.txt` gained 110 bare accessions (now 665 lines).

## Record

This round adds 4 of 7 to the running record at the next reconciliation (lead R1). The README record line is not changed here.

## Files

- `preregistrations/PREREGISTERED_L4385_E107_E104.txt`
- `tools_dev/dcf_model_L4385.py` (harness) and `tools_dev/dcf_grade_L4385.py` (grader)
- `rounds_out/L4385_tool_output.txt`, `L4385_selection.json`, `L4385_log.txt`, `L4385_grade_output.txt`

## Summary

On 109 scored new genomes, the pooled GC + ln S model failed to beat GC alone in the GC-rich band (MAE 0.226 vs 0.208), because nine planctomycetes from one sequencing project all switched less than predicted. Below GC 0.5, against my own expectation, S did add information (partial ρ +0.27, p = 0.015; MAE 0.330 vs 0.369, p = 0.0035). No interaction term is needed, the old model cannot be used below GC 0.5, and the low-edge error effect did not appear. 4 of 7 passed; the three failures stand.

## Potential leads for future research

- **[E109 lineage-balanced selector]:** give `dcf_select_v2.py` a seeded random draw, or a cap per family, in place of the first N by accession, so one sequencing project cannot fill a band. Dry-run it on seen data; freeze it before the next model round.
- **[E110 planctomycete offset]:** a blind round on 20 or more unseen planctomycetes (GC 0.55–0.75) and matched non-planctomycetes, testing the pre-stated claim that planctomycetes switch less than the pooled model predicts (bias < −0.2).
- **[E104b low-GC model refit]:** refit B_low on the 50 seen + 64 new genomes, freeze it, and test it on a fresh low-GC set; this is the test E108 needs before any warning goes into `--draft`.
- **[E107 status]:** do not promote a GC-rich S model. Keep GC alone as the default expectation in the GC-rich band until a lineage-balanced round says otherwise.
- **[E79 retire]:** still pending; Δ_median was not used here.
