# L4337: the GC-rich switch rate in 80 new genomes

**Gary NOMEREMORTAL Mason** · Digital Cosmos Framework · 1 January 2027

**Result: 4 of 6 passed.** Frozen and hashed in LEDGER.md (freeze commit 4ae0a5e). The raw output was committed in 4fb89d3 before grading. No quality gate failed and no genome was dropped. Not for medical use.

## What was tested

- **Question.** In GC-rich genomes, does the frame-score gap Δ_median (E79) or the codon-phase strength S (E91) predict the `--draft` switch rate (switches per 1,000 homopolymer runs) once GC is held constant?
- **Data.** 80 complete reference genomes, one per genus. None of the genera or accessions had been seen before. All were chosen by `dcf_select_v2.py` from the NCBI Datasets API with a reported GC of 63–76%, sorted by accession.
- **Scoring band.** Measured GC 0.63–0.76, which kept 79 genomes. *Methyloceanibacter caenitepidi* measured 0.628 and was reported but not scored.
- **Method.** Switch rates come from the frozen `analyse()` in `dcf_bands_L4305.py`. Partial Spearman correlations use 10,000 permutations (seed 4337). The slope comes from a 2,000-draw bootstrap.

## Results

| | prediction | result | verdict |
|---|---|---|---|
| P1 | partial ρ(Δ, rate \| GC) > 0, one-sided p < 0.05 [E79] | +0.100, p = 0.194, n = 79 | **FAIL** |
| P2 | 0.10 ≤ partial ρ(Δ) ≤ 0.55 [E101 pooled size] | +0.1004 | PASS (by 0.0004) |
| P3 | partial ρ(S, rate \| GC) > 0, one-sided p < 0.05 [E91] | **+0.401, p = 0.0002** | PASS |
| P4 | slope of ln rate on ln Δ (GC held), CI inside (0, 1) [E98] | +0.055 [−0.133, +0.258] | **FAIL** |
| P5 | ρ(GC, rate) > +0.30 [E102] | +0.510 | PASS |
| P6 | n ≥ 60 and the v2 accession-skip log is present [E100] | n = 79, log present, 0 skipped | PASS |

Plain Spearman correlations inside the band:

| pair | ρ |
|---|---|
| Δ and rate | −0.025 |
| GC and rate | +0.510 |
| S and rate | +0.615 |
| GC and Δ | −0.214 |

I expected about 3.5 of 6 (P1 60%, P2 55%, P3 35%, P4 40%, P5 70%, P6 85%).

## What it means

**E79 (Δ_median) did not hold up.** In the largest blind set so far, Δ barely adds anything once GC is held constant (+0.10, p = 0.19), and its slope CI includes zero. P2 passed only because +0.1004 sits on the 0.10 floor I had set from the pooled estimate. That pass is not support for E79. The pattern across rounds matters more than any single test:

| round | GC-rich n | partial ρ(Δ) |
|---|---|---|
| L4305 | 20 | +0.534 |
| L4329 | 20 | +0.576 |
| L4333 | 39 | +0.069 |
| L4337 | 79 | +0.100 |

The two small early sets were high and the two large sets are near zero. That is the classic sign of an inflated early estimate. E79 is now weak at best.

**E91 (phase strength S) came through clearly.** The partial ρ of +0.401 (p = 0.0002, n = 79) is the strongest blind confirmation S has had. L4333 (−0.007) is now the outlier for S rather than the rule. Part of the plain S correlation (+0.615) comes from GC: the ten genomes with the highest GC also have the highest S. Even so, S still explains switch rate well after GC is removed.

**GC itself still drives the rate at high GC** (+0.510). This matches L4329 and L4333 (+0.48 and +0.50), so E102 is confirmed.

**The E100 selector worked as designed.** It skipped 1,096 candidates whose genera had been seen before and found no repeated accessions. That is expected, because the seen lists updated after L4333 already held the three repeats L4333 let through.

## Development context (not graded)

I pooled all four GC-rich sets with `tools_dev/dcf_pool_E103.py`, a copy of the E101 script with L4337 added. Output is in `rounds_out/E103_pooled_dev_output.txt`.

| | fixed effect | random effects | I² | stacked, controlling GC and round |
|---|---|---|---|---|
| E79 Δ | +0.208 [0.047, 0.359] | +0.283 [0.010, 0.517] | 58% | +0.238, p = 0.003 |
| E91 S | +0.330 [0.176, 0.467] | +0.331 [0.087, 0.537] | 50% | +0.289, p = 0.0004 |

- **E79.** The pooled Δ effect is held up by the two n = 20 rounds. Leaving out either one drops the fixed estimate to about +0.16.
- **E91.** S is the steadier of the two, with leave-one-out estimates from +0.25 to +0.43.
- **E98.** The pooled slope is +0.190 [0.052, 0.328] with n = 158.
- **Caveat.** These are seen data, and the L4333 set includes three genomes that had been seen before, so none of these numbers enters the record.

## Protocol notes

- Seen lists were updated with 80 names and 80 accessions. They now hold 500 names and 485 accession lines.
- `dcf_pool_E103.py` is a development tool and was not hashed into the LEDGER.

## Summary

L4337 scored 4 of 6 on 79 new GC-rich genomes. Codon-phase strength S predicts the `--draft` switch rate after GC is held constant (+0.40, p = 0.0002). GC still drives the rate (+0.51), and the new selector ran cleanly. The frame-score gap Δ_median failed: +0.10 is not significant, and its slope includes zero. The P2 "pass" sits exactly on its floor. Across four rounds, the Δ effect shrinks as sample size grows, so E79 should be treated as weak and S (E91) taken forward as the working predictor.

## Potential leads for future research

- **[E103 S-only switch-rate model]** Freeze a model of ln(rate) ~ GC + S. Predict each genome's switch rate in a new blind GC-rich set with a pre-registered error bound. This is the practical payoff if S is real.
- **[E104 S below GC 0.5]** S was uninformative below GC 0.5 in L4305 (−0.215, n = 20). Run one large blind AT-rich set (n ≈ 80) to settle whether S works only at high GC.
- **[E105 why L4333 missed S]** Check whether L4333's GC-rich set differed in phylum mix (for example more Actinomycetota) or genome size. This is development only and uses seen data.
- **[E79 retire or narrow]** Pre-register one last test of Δ at n ≥ 80. If the partial ρ is again below 0.15, retire E79.
- **[E98 retire]** The blind Δ slope failed in both L4333 and L4337. Retire it unless E79 revives.
- **[E102 confirmed]** GC drives the switch rate inside the GC-rich band in three rounds (+0.48, +0.50, +0.51). Carry it forward as a standing control rather than a test.
