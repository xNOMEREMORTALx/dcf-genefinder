# L4325 — is the reference gap about loop count or loop identity? 4 of 9
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · 28 December 2026 · Not for medical use

## Question

L4321 found that the pore-forming K⁺ (KPORE) excess at CTCF-anchored loops is larger with the T-cell ChIA-PET-anchor reference than with the T-cell CTCF-peak reference. The ChIA-PET reference keeps fewer loops, so the gap could simply reflect a smaller, stricter set.

The test: score 100 random subsets of the peak-kept loops, each the same size as the ChIA-PET-kept set. If the ChIA-PET excess lies at or above the 95th percentile of those subsets, *which* loops are kept matters, not *how many*.

## Development (seen maps, not graded)

On the eight already-seen Hi-C maps (HUVEC, Th1, naive CD4⁺ T, chondrocyte, ascending aorta, heart RV, sigmoid colon, prefrontal cortex), the ChIA-PET excess sat at the 0.96–1.00 percentile in 8 of 8. Committed as `L4325_development_seen_maps_NOT_GRADED.txt`.

## Blind round

The selection rule was the L4317/L4321 rule, frozen and pushed first.

| map | biosample (tissue) | file | loops | kept (peaks / ChIA-PET / shared) |
|:--|:--|:--|:-:|:-:|
| MAP1 | cardiac septum | ENCFF196RRU | 38,072 | 12,199 / 10,374 / 8,018 |
| MAP2 | psoas muscle | ENCFF641ZDO | 36,674 | 11,446 / 9,588 / 7,606 |
| MAP3 | aorta | ENCFF956KNN | 31,271 | 10,022 / 8,581 / 6,732 |

All md5 checksums match ENCODE metadata, and QC passed for all three maps. MAP3's term "aorta" is new, but it is the same organ type as L4317's "ascending aorta". The frozen rule allows this; I note it so it is not hidden.

| # | prediction | cardiac septum | psoas muscle | aorta |
|:--|:--|:--|:--|:--|
| S | ChIA-PET excess ≥ 95th pct of size-matched peak draws | +0.093 vs draws +0.055 ± 0.017, pct 1.00 PASS | +0.124 vs +0.051 ± 0.016, pct 1.00 PASS | +0.094 vs +0.083 ± 0.021, pct 0.66 **FAIL** |
| G | gap = excess(ChIA-PET) − excess(peaks) > 0 | +0.093 − +0.062 = +0.031 PASS | +0.124 − +0.055 = +0.069 PASS | +0.094 − +0.097 = −0.003 **FAIL** |
| D | KPORE all-loop deficit, p_lower < 0.05 | −0.082, p = 0.081 **FAIL** | −0.040, p = 0.27 **FAIL** | −0.081, p = 0.089 **FAIL** |

**4 of 9.**

## Reading

1. **Identity, not count.** By the interpretation fixed in advance (S passing in at least 2 of 3 maps), *which* loops the ChIA-PET reference keeps drives the gap. Blind S is 2 of 3; including the seen maps it is 10 of 11, but the seen maps are not counted.
2. **The gap replicated in 2 of 3 maps.** Blind G is now 5 of 6 across L4321 and L4325. The miss is aorta, where the peak-reference excess was itself large (+0.097).
3. **The all-loop deficit failed in all three.** All three are **muscle tissues** (cardiac, skeletal, vascular smooth muscle). Heart RV (L4321) also failed it.
   - The only muscle map where the deficit held is ascending aorta (L4317).
   - Muscle maps also show the largest peak-reference excesses: +0.062, +0.055, +0.097, and heart RV +0.080.
   - Excitable muscle apparently places these genes differently from non-muscle tissue. This is noticed after looking, so it is descriptive only. It fits Manuscript 3's nerve and muscle theme and is the next lead.

## Record

L4325: 9 graded, 4 passed. Running addition from L4305–L4325: **28 graded, 17 passed** (L4305 and L4313 void). Add at the next reconciliation (R1).

## Summary
- **4 of 9 on three unseen muscle-tissue maps** (cardiac septum, psoas, aorta).
- **Size control (S): 2 of 3.** The ChIA-PET-reference excess beat every size-matched random subset of peak-kept loops in septum and psoas, but not in aorta. By the pre-set rule, the reference gap comes from *which* loops are ChIA-PET-confirmed, not from there being fewer.
- **Gap replication (G): 2 of 3.** The gap is now 5 of 6 blind across L4321 and L4325.
- **All-loop deficit (D): 0 of 3.** It failed in all three muscle maps, after holding in 7 of 8 earlier blind maps, so muscle looks like a separate regime.

## Potential leads for future research
- **[L4329 muscle split]** Pre-register predictions for the next unseen maps, using ENCODE ontology to label muscle tissue in advance (organ slims "heart", "musculature of body", "arterial blood vessel", or cell slims "muscle cell"):
  - deficit present (p_lower < 0.05) in non-muscle maps;
  - deficit absent (p_lower ≥ 0.05) in muscle maps;
  - peak-reference excess larger in muscle than in non-muscle.
- **[Which loops?]** Score the ChIA-PET-only loops (kept by ChIA-PET, not by peaks) separately from the shared loops. This locates the identity effect; run on the 11 seen maps as development first.
- **[M3 v3.1]** State that the CTCF-anchored excess is carried by ChIA-PET-confirmed loops, beyond what loop count explains (S 2 of 3 blind). Report the all-loop deficit as tissue-dependent: present in most non-muscle maps, absent in most muscle maps.
- **[R1 reconcile]** L4305 void, L4309 3/6, L4313 void, L4317 4/6, L4321 6/7, L4325 4/9.
- **[merge]** Branch `L4305-newcell-hic` now holds L4305–L4325.
