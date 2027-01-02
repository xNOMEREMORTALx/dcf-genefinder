# L4389-G: the low-GC refit does not replicate; the planctomycete band is void


*Recorded as **L4389-G**: dcf-math used L4389 for a different round the same day (see the collision note in LEDGER.md).*
**Gary NOMEREMORTAL Mason** · Digital Cosmos Framework · 2 January 2027

**Result: 1 of 3 graded passed; 3 void.** Frozen and hashed in LEDGER.md (freeze commit 9dfdc78). The raw output was committed in 47a0ed0 before grading. 90 genomes, none dropped. Band B passed its gate (58 scored; two genomes at measured GC 0.502 were reported, not scored). **The planctomycete band failed its gate** (9 scored, gate 12), so P4–P6 are void and do not enter the record. Not for medical use.

## What was tested

- **E104b.** A GC + ln S model refitted on all 114 seen low-GC genomes (ln r = −4.3367 + 5.6784·GC + 0.7634·ln S) against GC alone (ln r = −1.2602 + 4.8169·GC), on 60 new genomes with reported GC 28–50%.
- **E110.** Do unseen planctomycetes switch less than the L4385 pooled model predicts? 30 Planctomycetota genomes, reported GC 50–76%, scored only at measured GC 0.60–0.76.
- **E109.** First use of `dcf_select_v3.py`: the v2 filters with a seeded random genus order (seed 4389) in place of accession order.

## Results

| | prediction | result | verdict |
|---|---|---|---|
| P1 | B: refit GC + ln S beats GC alone (p < 0.05) | MAE 0.330 vs 0.348, p = 0.12 | **FAIL** |
| P2 | B: partial Spearman(S, rate \| GC) > 0 (p < 0.05) | +0.070, p = 0.30 | **FAIL** |
| P3 | B: \|bias\| ≤ 0.15 and MAE ≤ 0.36 | −0.011, 0.330 | PASS |
| P4–P6 | planctomycetes below the pooled model | 9 scored of 30 | **VOID** (gate) |

- **Expectation.** About 3.35 of 6. Of the three graded, I expected 1.6; 1 passed.
- In band B, S and GC were negatively correlated this time (ρ = −0.48; it was +0.07 in L4385).

## Why the planctomycete band failed its gate

I set the scoring window to measured GC 0.60–0.76, the range of the fitted GC-rich model, without checking how planctomycete GC is distributed. Of the 30 drawn genomes, 21 have GC 0.50–0.58, so only 9 could be scored. This was a design error in the pre-registration. The band is void and stays void.

## Development look at the void band (not graded, not in the record)

All 30 planctomycetes fell below the pooled model: 9 of 9 at GC ≥ 0.60 (bias −0.57) and 21 of 21 below 0.60 (bias −1.32, where the model is out of range and over-predicts for any genome). Together with the 11 seen earlier (11 of 11 below), this is a strong hint of a lineage offset, but it is not a blind result. The 30 are now seen.

## What it means

- **E104 is back to undecided.** L4385 said S helps below GC 0.5 (p = 0.0035); this round, with the model refitted on 114 genomes and a new selector, S added nothing significant (p = 0.12; partial ρ +0.07). One pass and one fail on fresh sets: S's value below GC 0.5 is small at best and not stable.
- **The refit model is well calibrated** (bias −0.01, MAE 0.33), so the GC-only expectation is usable in this band whichever way S goes.
- **E109 ran cleanly.** Selector v3 drew 60 genera from a pool of 644 without clustering by accession.

## Seen lists

`seen_names.txt` and `seen_accessions.txt` gained 90 entries each.

## Record

1 of 3 graded; P4–P6 void. To be added at the next reconciliation (lead R1).

## Summary

The refitted low-GC model stayed calibrated (bias −0.01) but did not beat GC alone (p = 0.12), and S's partial correlation vanished (+0.07), so the L4385 reversal did not replicate. The planctomycete test is void because I chose a GC window that excluded 21 of 30 genomes; development numbers show all 30 below the model, which motivates a correctly specified round.

## Potential leads for future research

- **[E110b planctomycete offset, correctly specified]** Compare unseen planctomycetes with a control model fitted on seen non-planctomycete genomes over the planctomycete GC range (0.50–0.72), so no genome falls outside the window. Only about 14 unseen planctomycete genera remain, so freeze a gate of 10.
- **[E104 status]** S below GC 0.5: one pass (L4385), one fail (L4389). Do not build E108's warning on S; use GC alone.
- **[Pre-registration check]** Before freezing a band's scoring window, state the expected measured-GC spread from seen data for that lineage.
