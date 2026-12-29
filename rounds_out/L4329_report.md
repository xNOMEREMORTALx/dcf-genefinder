# L4329 — muscle split of the all-loop K⁺ pore deficit: 3 of 4 (half the round void)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · 28 December 2026 · Not for medical use

## Question

In L4325 the pore-forming K⁺ (KPORE) all-loop deficit failed in three muscle maps, and earlier in heart RV (L4321). Does it fail in muscle and hold in non-muscle tissue? Muscle labels were assigned from ENCODE ontology by code frozen and pushed before any map was listed. Two muscle and two non-muscle maps were taken, largest first.

## Maps chosen

| slot | biosample | file | loops | kept (peaks / ChIA-PET) | QC |
|:--|:--|:--|:-:|:-:|:--|
| MUSCLE1 | heart right ventricle | ENCFF803NGZ | 32,346 | 11,966 / 9,876 | OK |
| MUSCLE2 | esophagus muscularis mucosa | ENCFF205VCR | 25,638 | 10,369 / 8,490 | OK |
| NONMUSCLE1 | breast epithelium | ENCFF130RBO | 30,038 | 2,193 / 2,512 | **VOID** |
| NONMUSCLE2 | posterior vena cava | ENCFF741TCB | 30,206 | 3,392 / 3,599 | **VOID** |

All md5 checksums match ENCODE metadata.

- **Why the two non-muscle maps were void:** both failed the frozen gate clause "ChIA-PET-kept ≤ peak-kept". They also kept only 7–11% of loops under either reference, against about 30% in every other map so far. Their loop anchors evidently overlap the T-cell references poorly (perhaps a different loop-calling resolution). The gate did its job: their predictions (N1, N2, G3, G4 and the contrast C) are not graded.
- **Label edge case:** the frozen rule labels posterior vena cava non-muscle. Veins do contain smooth muscle, but the map was void anyway.

## Results (graded)

| # | prediction | heart RV | esophagus muscularis |
|:--|:--|:--|:--|
| M | deficit ABSENT in muscle, p_lower ≥ 0.05 | −0.133, p = 0.012 **FAIL** | −0.037, p = 0.29 PASS |
| G | gap = excess(ChIA-PET) − excess(peaks) > 0 | +0.079 − +0.025 = +0.054 PASS | +0.101 − +0.077 = +0.023 PASS |

**3 of 4.** N1, N2 and C were not graded (void maps). The muscle-split hypothesis therefore went **untested on its non-muscle side**. On its muscle side it went 1 of 2.

Descriptive (not graded): the ChIA-PET excess sat at the 1.00 and 0.97 percentile of size-matched peak draws.

## Reading

- **The muscle split is weakened.** This heart RV map (ENCFF803NGZ) shows a clear all-loop deficit (p = 0.012), while L4321's heart RV map (ENCFF792PIL) did not (p = 0.19). That is the same organ region in different ENCODE samples, so the earlier muscle pattern may be sample-to-sample variation rather than tissue biology. It should not enter the manuscript.
- **The reference gap keeps replicating:**
  - blind G is now **7 of 8** across L4321, L4325 and L4329;
  - the size-matched percentile was ≥ 0.95 in both graded maps here (descriptive), adding to blind S 2 of 3 in L4325;
  - this is the most consistent new finding of the series.
- **Remaining eligible maps are thin.** The eligible pool has shrunk to 28. Two of the four largest remaining maps overlapped the T-cell references badly, so further blind Hi-C rounds will produce more voids.

## Record

L4329: 4 graded, 3 passed.

| rounds | graded | passed | void |
|:--|:-:|:-:|:--|
| L4305–L4329 | **32** | **20** | L4305, L4313 |

Add at the next reconciliation (R1).

## Summary
- **3 of 4 graded.** Both non-muscle maps (breast epithelium, posterior vena cava) were voided by the QC gate, because their loops barely overlapped the T-cell CTCF references. The muscle-versus-non-muscle comparison could not be graded.
- **Muscle side, 1 of 2:** esophagus muscularis lacked the deficit as predicted, but a second heart right-ventricle map showed it (p = 0.012). Two heart-RV samples now disagree, so the muscle pattern looks like sample variation and is not a finding.
- **Reference gap:** it held in both maps and is now 7 of 8 blind. The K⁺-pore excess at CTCF-anchored loops is carried by ChIA-PET-confirmed loops.

## Potential leads for future research
- **[M3 v3.1 write-up]** This is the main deliverable now. Fold L4305–L4329 into Manuscript 3:
  - the CTCF-anchored excess holds at ChIA-PET-confirmed anchors (gap 7 of 8 blind; size-matched control 2 of 3 blind);
  - with peak-only anchors it is not supported;
  - the all-loop deficit replicated in 8 of 13 blind Hi-C maps and is variable in muscle;
  - the T-cell exception reproduced.
  - Draft it from the four round reports.
- **[Reference-overlap QC lead]** The breast and vena-cava maps kept only 7–11% of loops. Check (development) whether their anchors are wider or narrower than other ENCODE maps; if so, make anchor width a stated eligibility criterion for future rounds.
- **[Pause blind Hi-C rounds]** With 28 eligible maps left and rising void rates, a further blind round is worth running only as a single pre-registered pooled test of the gap on all remaining eligible maps at once. One round, one sign-test claim, not six more small rounds.
- **[R1 reconcile]** L4305 void, L4309 3/6, L4313 void, L4317 4/6, L4321 6/7, L4325 4/9, L4329 3/4.
- **[merge]** Branch `L4305-newcell-hic` holds L4305–L4329.
