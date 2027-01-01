# L4333: mid-GC band and a third GC-rich set (E79, E91, E98, E99)

**Gary NOMEREMORTAL Mason** · Digital Cosmos Framework · 1 January 2027

Pre-registration: `preregistrations/PREREGISTERED_L4333_midband.txt` (frozen, hashed and pushed in commit 2ba3142 before any data was fetched). The raw output was committed in 6f859fd before grading. Grader: `tools_dev/dcf_grade_L4333.py`, seed 4333.

## Result: 1 of 7

| | Test | Result | Need | Verdict |
|---|---|---|---|---|
| P1 | MID partial ρ(Δ, rate \| GC) [E99] | +0.247, one-sided p = 0.104, n = 28 | ρ > 0, p < 0.05 | **FAIL** |
| P2 | MID control \|ρ(GC, rate)\| | 0.819 | < 0.5 | **FAIL** |
| P3 | GC-rich partial ρ(Δ, rate \| GC) [E79, third set] | +0.069, p = 0.342, n = 39 | ρ > 0, p < 0.05 | **FAIL** |
| P4 | GC-rich partial ρ(S, rate \| GC) [E91] | −0.007, p = 0.516 | ρ > 0, p < 0.05 | **FAIL** |
| P5 | GC-rich ln–ln slope [E98] | −0.079, CI [−0.310, 0.218] | point > 0, upper CI < 1 | **FAIL** |
| P6 | GC-rich control \|ρ(GC, rate)\| | 0.503 | < 0.5 | **FAIL** (by 0.003) |
| P7 | Selector fills the bands | MID 28, GC-rich 39 | ≥ 10, ≥ 30 | PASS |

No quality gate failed, so the round stands. Under the pre-registered rules, P2's failure means P1 is reported but not interpreted, and P6's failure means P3–P5 are reported but not interpreted. Either way, all four are failures in the record.

Stated odds were P1 40%, P2 50%, P3 75%, P4 60%, P5 65%, P6 55%, P7 85%, for an expected score of about 4.3 of 7. It scored 1.

## What the data say

- **E79 did not replicate a third time.** In L4305 and L4329 the frame gap Δ ordered switch rates within the GC-rich band after controlling for GC (L4329: +0.576, p = 0.004). Here, with 39 new genera, the plain ρ(Δ, rate) is −0.044 and the partial ρ is +0.069. The GC-rich E79 effect now stands at two passes and one clear failure. The likeliest reading is that the earlier two sets overstated it: both were smaller (about 20 genomes each), and L4329's GC-rich band was drawn from the same selector with a different cut.
- **E91 (codon-phase strength S) vanished after GC control.** The plain ρ(S, rate) is +0.378, but the partial is −0.007. S tracks GC, and in this set it adds nothing beyond GC.
- **Within the mid band (45–58% GC), GC itself dominates.** ρ(GC, rate) = +0.819, steeper than in either extreme band. So the mid band is a poor control band, and the switch rate climbs most steeply with GC across the middle of the range.
- **In the GC-rich band, GC still orders rate** (+0.503). In L4329 it was +0.478. The assumption that GC effects flatten out above 63% is weakening.

## Protocol note: three previously seen genomes

When the new genomes were added to the seen lists, three accessions turned out to be on `seen_accessions.txt` already. All three are in the MID band:

- NC_010337, *Heliomicrobium modesticaldum*, which is listed in seen_names.txt as "Heliobacterium (Heliomicrobium) modesticaldum". The selector's genus check did not match the parenthesised form. This is the NCBI genus-rename problem again.
- NC_004337 (*Shigella flexneri*) and NC_007712 (*Sodalis glossinidius*), whose accessions were listed but whose names were not.

The selector checks genus names only, not accessions. That is a selector flaw, and it is now recorded here. A development re-grade without these three (not graded; MID n = 25) gives the same verdicts on every prediction: P1 +0.158, p = 0.226; P2 0.812. The official result stays 1 of 7, with the three genomes included, as scored.

## Record

- L4329: 4 of 6. L4333: 1 of 7.
- Together, the two rounds of this series score 5 of 13.
- The 12 December running total (720 of 1,001 plus 3 split) has not yet been refreshed from both LEDGERs.

## Summary

L4333 tested 70 unseen genomes chosen by measured GC through the NCBI Datasets API (28 mid-GC and 39 GC-rich scored). It scored 1 of 7. The only pass was the method check that the selector fills its bands. The GC-rich frame-gap effect (E79) failed its third replication outright (partial ρ +0.069). Codon-phase strength (E91) carried no signal beyond GC, and the sub-linear slope (E98) came out negative. In the mid band, switch rate is driven mainly by GC (ρ = 0.82). Three MID genomes had been seen before because the selector does not check accessions or parenthesised genus names. Excluding them changes no verdict.

## Potential leads for future research

- **[E100 selector accession check]** Make `dcf_select.py` reject any assembly whose RefSeq sequence accession is in seen_accessions.txt, and normalise "Genus (Alias) species" and "[Genus] species" forms before the genus check. This is a new selector version, so it needs a new hash and a dry run on seen data.
- **[E101 pooled GC-rich meta-check]** Pool the L4305, L4329 and L4333 GC-rich bands (development only, about 80 genomes, all seen) and estimate the E79 partial ρ with a random-effects or leave-one-round-out view. This tells us whether E79 is a small real effect or noise. Any claim from it needs a new blind set.
- **[E102 GC as the main driver]** Given ρ(GC, rate) of 0.82 in the mid band and about 0.5 at high GC, pre-register a blind round that models switch rate as a single smooth function of GC across 30–75%. Test whether residuals from that curve are predicted by anything at all (Δ, S, genome size).
- **[E98 retire or reframe]** The sub-linear slope was positive but crossed zero in L4329, and was negative here. Consider retiring E98 unless E101 shows a pooled positive slope.
- **[E99 mid-band Δ]** The mid-band partial was +0.247 (p = 0.10) at n = 28. It is untestable while the GC control fails. A narrower GC window (for example 50–54%) with n ≥ 40 would make P2-type validity achievable.
