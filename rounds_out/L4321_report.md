# L4321 — reference-gap test on three unseen tissue Hi-C maps: 6 of 7
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · 28 December 2026 · Not for medical use

## Question

In the five newest blind Hi-C maps, the pore-forming K⁺ (KPORE) excess at CTCF-anchored loops was larger with the T-cell **ChIA-PET-anchor** reference than with the T-cell **CTCF-peak** reference, every time. That pattern was noticed after looking, so it was not counted. This round tested it on three unseen maps, using a rule frozen and pushed before any candidate was listed (the L4317 rule, first three).

## Maps chosen

| map | biosample (tissue) | file | loops | kept (peaks / ChIA-PET) |
|:--|:--|:--|:-:|:-:|
| MAP1 | right ventricle myocardium, inferior (heart) | ENCFF792PIL | 42,566 | 13,128 / 10,947 |
| MAP2 | sigmoid colon | ENCFF894VKQ | 41,336 | 13,199 / 11,002 |
| MAP3 | dorsolateral prefrontal cortex (brain) | ENCFF100GHD | 39,624 | 13,396 / 11,091 |

All three md5 checksums match ENCODE metadata, and QC passed for all three.

## Results

| # | prediction | heart | sigmoid colon | prefrontal cortex |
|:--|:--|:--|:--|:--|
| G | gap = excess(ChIA-PET ref) − excess(peak ref) > 0 | +0.094 − +0.080 = **+0.014** PASS | +0.081 − +0.011 = **+0.070** PASS | +0.061 − +0.003 = **+0.058** PASS |
| D | KPORE all-loop deficit, p_lower < 0.05 | −0.053, p = 0.19 **FAIL** | −0.203, p = 0.0002 PASS | −0.170, p = 0.0013 PASS |
| P | mean gap > 0.02 | **+0.047** PASS (all three maps) | | |

**6 of 7.**

Descriptive (not graded): KPORE excess with the ChIA-PET reference is p = 0.024 (heart), 0.048 (colon) and 0.11 (cortex). With the peak reference it is p = 0.061, 0.45 and 0.52.

## Reading

- **The reference gap is now 3 of 3 blind.** The 5-of-5 earlier maps remain descriptive, so this is not 8 of 8. Taken alone, 3 of 3 has sign-test p = 0.125, so the result is supportive but small.
- **Practical meaning.** The KPORE excess at CTCF-anchored loops depends on which loops count as "CTCF-anchored":
  - with anchors confirmed by CTCF ChIA-PET it appears in two of three tissues;
  - with anchors merely overlapping a CTCF peak it mostly vanishes.
  - The ChIA-PET reference keeps about 17% fewer loops than the peak reference, presumably the stronger, CTCF-mediated ones. This is a hypothesis, not yet tested (lead [L4325]).
- **The all-loop deficit failed for the first time, in heart** (p = 0.19). It held in 7 of the 8 blind Hi-C maps across L4121–L4321. Heart is also where the peak-reference excess came closest to significance (p = 0.061). That fits the carried lead "heart Hi-C / KCNMA1": heart may handle K⁺-channel genes differently.

## Record
L4321: 7 graded, 6 passed. Running addition from L4305–L4321: 19 graded, 13 passed (L4305 and L4313 void). Add at the next reconciliation (R1).

## Summary
- **Six of seven predictions passed** on three unseen tissue Hi-C maps (heart, sigmoid colon, prefrontal cortex).
- **Reference gap, 3 of 3:** the K⁺-pore excess at CTCF-anchored loops was larger with the ChIA-PET-anchor reference than with the CTCF-peak reference in every map. The mean gap was +0.047, and the ChIA-PET-reference excess was nominally significant in heart (p = 0.024) and colon (p = 0.048).
- **All-loop deficit:** it replicated in colon and cortex but failed in heart, its first miss in eight blind Hi-C maps.
- **For Manuscript 3:** the excess claim should be stated as conditional on ChIA-PET-confirmed CTCF anchors.

## Potential leads for future research
- **[L4325 strength or identity?]** Is the gap due to *which* loops (ChIA-PET-confirmed) or *how many* (fewer, stronger)? Pre-register a matched-size control: keep a random subset of peak-reference loops, equal in number to the ChIA-PET-reference loops, 100 draws. Predict that the ChIA-PET excess exceeds the 95th percentile of the size-matched peak excess. Run on the eight seen maps as development first, then blind on the next unseen maps.
- **[Heart / KCNMA1]** Heart broke the deficit and nearly showed a peak-reference excess. Pre-register a heart-only test on the remaining unseen heart-region maps (left ventricle and atria, if eligible), with KCNMA1, KCNH2 and KCNQ1 named in advance.
- **[M3 v3.1]** Restate the anchor claim as "at ChIA-PET-confirmed CTCF loops". Report the all-loop deficit as replicated (7 of 8 blind Hi-C maps), with heart as the exception.
- **[R1 reconcile]** L4305 void, L4309 3/6, L4313 void, L4317 4/6, L4321 6/7.
- **[merge]** Branch `L4305-newcell-hic` now holds L4305–L4321.
