# A4007 — L4121: HUVEC Hi-C (Manuscript 3, P1 lead 2)
**Gary NOMEREMORTAL Mason** · 9 December 2026 · Not for medical use

**Pushed to dcf-genefinder, in order:**
- 9788235: pre-registration, frozen before scoring.
- Next commit: output, committed before grading.
- Then: grade and report.

The gene sets are now frozen as explicit name lists in `genesets/`, the fix for the GRINA error in L4117.

## Data
| file | content | use |
|---|---|---|
| ENCFF174NVV | intact Hi-C, 106,239 loops (juicer) | primary |
| ENCFF108FUH | dilution Hi-C, 842 loops | descriptive only (too few loops) |
| References (neither comes from H1/HFFc6, so neither can import the excess) | T-cell 36 h CTCF peaks; T-cell 36 h ChIA-PET anchors | defines a "CTCF-anchored" loop: both ends on the reference |

Loops kept with both ends on a reference: 27,123 (peaks) and 21,171 (ChIA-PET anchors). The quality gate passed.

## Result: 3 of 6. The round claim fails.
Each row compares pore-forming K⁺ genes, or another set, with 50 matched genes per member.

| # | prediction | HUVEC intact Hi-C | result |
|---|---|---|---|
| H1 | pore K⁺ excess at CTCF-peak-anchored loops | 0.342 vs 0.291 (+0.050), p = 0.19 | **FAIL** |
| H2 | pore K⁺ excess at ChIA-PET-anchored loops | 0.304 vs 0.229 (+0.075), p = 0.070 | **FAIL** |
| H3 | pore K⁺ deficit across all loops | 0.620 vs 0.740, p_lower = 0.011 | PASS |
| H4 | auxiliary K⁺: no excess | p = 0.75 | PASS |
| H5 | pore K⁺ excess > auxiliary K⁺ excess | +0.050 vs −0.041 | PASS |
| H6 | non-Kv excess > Kv excess | +0.034 vs +0.066 | **FAIL** |

## What it means (the reading fixed in advance)
- **HUVEC is a real exception under these references.** H1 failed, so the HUVEC Hi-C map does not reach significance at CTCF-anchored loops, which matches HUVEC's ChIA-PET negative.
- **It is a weak exception, not a reversal.**
  - Pore K⁺ is above its matched null at both references (+0.05 and +0.075).
  - The all-loop deficit reproduces the two-sided pattern seen in H1/HFFc6 and T cells.
  - An underpowered positive can't be told apart from no effect at this size. That stays a failure.
- **Two leads graded on a new map:**
  - **[Pore vs auxiliary]:** passed, so pore minus auxiliary is still positive in every map so far.
  - **[Kv vs non-Kv]:** failed with peaks as the reference. With ChIA-PET anchors as the reference it went the predicted way (+0.113 vs +0.038), but that run was not the graded one.
- **Dilution Hi-C (842 loops)** is too sparse: shares of 1–5%, nothing interpretable.

**Process note:** the grader was written after the output commit, not frozen with the pre-registration. It applies the frozen thresholds literally, and the output was committed first.

## Record
L4121 adds 3 of 6, so the running record is **687 of 964** (plus 3 split).

## Summary
HUVEC intact Hi-C shows pore-forming K⁺ genes above matched genes at CTCF-anchored loops, but not significantly (p = 0.19 and 0.07). The pre-registered claim fails, and HUVEC stays an exception for Manuscript 3. The all-loop deficit and the pore-over-auxiliary pattern both replicate. Both priority-1 experiments are now done, so Manuscript 3 can be frozen at v3.0, with T cells (an assay question) and HUVEC (a weak exception) as its stated limits.

## Potential leads for future research
- **[Freeze Manuscript 3 v3.0]** Priority-1 item 3. Add §3.29 (T-cell 36 h, void but descriptive), §3.30 (HUVEC Hi-C) and the limits paragraph, then write the reader brief.
- **[Pooled power check]** Pre-register a pooled test over all primary-cell Hi-C maps (T-cell ×2 and HUVEC) with peak references. Is the pooled pore-K⁺ excess above zero?
- **[HMEC Hi-C]** The last primary-cell ChIA-PET negative with no Hi-C test yet. It needs an ENCODE HMEC Hi-C loops file.
- **[Endothelial expression]** Check whether the anchored pore-K⁺ genes in HUVEC are the ones expressed there (KCNJ2, KCNN3, KCNMA1). Needs a HUVEC RNA-seq gene-quantification file.
- **[Release v1.4.0 / v1.3.0]** Waits on you pressing Publish.
