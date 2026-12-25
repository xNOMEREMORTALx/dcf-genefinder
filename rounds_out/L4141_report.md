# DCF L4141: the GC-rich `--draft` penalty change scores **8 of 12** and is **NOT promoted** — G4 passes on only one of three genomes, and the failure is concentrated at 75% GC, where the correction costs nearly 9 points
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · 25 December 2026

**Pre-registration:** `PREREGISTERED_L4141_gcrich.txt`, frozen **12 December 2026** — thirteen days before the genomes arrived, and before any of them was downloaded.
**Raw output:** `rounds_out/L4141_tool_output.txt` (committed before grading). **Grade:** `rounds_out/L4141_grade_output.txt`.
**Amendment a (parser only):** the frozen grader takes three files; I ran with one concatenated output, which pooled the nine RUN lines and scored 4 predictions instead of 12. The committed output is unchanged and the split files carry exactly the same lines. **No number was altered.**

**Change under test:** for GC-rich genomes, `--draft` frame-switch penalties **−10 (homopolymer) / −20 (other)** in place of −6 / −16.

**Labels:** **[P]** proved · **[V]** verified · **[B]** passed blind · **[✗]** false.

---

## 1. The genomes, identified by content [V]
All three verified against the pre-registration before anything was run, and all three confirmed absent from `seen_accessions.txt` and `seen_names.txt`:

| | accession | organism | length | GC | CDS |
|---|---|---|---|---|---|
| **H1** | NC_007760.1 | *Anaeromyxobacter dehalogenans* 2CP-C | 5,013,479 bp | **0.7491** | 4,487 |
| **H2** | NC_008254.1 | *Chelativorans* sp. BNC1 | 4,412,446 bp | **0.6107** | 4,150 |
| **H3** | NC_013946.1 | *Meiothermus ruber* DSM 1279 | 3,097,457 bp | **0.6338** | 3,075 |

Species, size and GC all match the frozen specification. **Not void.**

## 2. The grade: 8 of 12, promotion refused [✗][B]
| | H1 (GC 0.749) | H2 (GC 0.611) | H3 (GC 0.634) |
|---|---|---|---|
| **G1** precision ≥ 0.70 | **0.662 FAIL** | 0.756 PASS | 0.804 PASS |
| **G2** recall ≥ 0.25 | 0.585 PASS | 0.332 PASS | 0.494 PASS |
| **G3** native ≤ 200/Mb | **217.6 FAIL** | 89.7 PASS | 109.8 PASS |
| **G4** correction gain ≥ −1 | **−8.92 FAIL** | **−1.84 FAIL** | **+0.64 PASS** |
| | **1 of 4** | **3 of 4** | **4 of 4** |

> **Promotion requires ≥ 10 of 12 *with G4 passing on all three*. We have 8 of 12, and G4 passes on one. The change is NOT promoted. The `-6 / -16` penalties stay in `dcf_genefinder_mobile.py` v2.35.**

## 3. What the failure actually says [P]
**The problem is concentrated at the top of the GC range, not spread across it.** H2 and H3, at 61% and 63% GC, behave acceptably — H3 passes everything, including a **positive** correction gain of +0.64. **H1, at 75% GC, fails three of four**, and its correction gain is **−8.92 points**: running `--draft-correct` there costs nearly nine points of genes found.

**And the development result did not transfer.** On *B. longum* the change lifted precision 0.59 → 0.75 and cut native switches 411 → 121 per Mb. **On H1 the same change leaves precision at 0.662 and native switches at 217.6/Mb** — above the pre-registered ceiling of 200. The gain seen in development was genome-specific.

**So the standing warning in the gene finder is confirmed, not removed:** `--draft-correct` hurts GC-rich genomes, and **penalty tuning at −10/−20 does not fix it at 75% GC.** H1's 3,926 switches against H2's 1,721 on a comparable genome size shows the detector is still firing far too often when GC is extreme.

**One honest note on G2 [D]:** recall passed comfortably everywhere, including H1 at 0.585 — the highest of the three. **The change is not failing to find switches; it is reporting too many.** That is a precision and threshold problem, not a sensitivity one, which is the useful direction for any successor round.

## Summary
- **Three unseen GC-rich genomes verified by content** — *A. dehalogenans* (75% GC), *Chelativorans* BNC1 (61%), *M. ruber* (63%) — against a pre-registration frozen thirteen days earlier.
- **8 of 12. The change is not promoted.** Promotion needed ≥10 with G4 on all three; G4 passed only on *M. ruber*.
- **The failure is concentrated at 75% GC**: H1 fails G1, G3 and G4, with a correction gain of **−8.92 points** and **217.6** native switches per Mb against a 200 ceiling.
- **The development gain on *B. longum* did not transfer** — precision 0.75 there, 0.662 on H1; native 121/Mb there, 217.6/Mb on H1.
- **Recall is fine everywhere** (0.585 on H1, the highest of the three). **The detector over-reports rather than under-detects**, which is where a successor should aim.
- **Amendment a is parser-only** and altered nothing; the pooled 2-of-4 first reading is superseded by the per-genome 12.

## Potential leads for future research
- **[L4141-successor] Threshold, not penalty.** Recall is already high and precision is the binding constraint at extreme GC. **Pre-register a confidence or score threshold on reported switches rather than a further penalty change**, and test it on new genomes — the three used here are now seen.
- **[GC ceiling]** H2 and H3 at 61–63% GC are fine; H1 at 75% is not. **Pre-register where the boundary lies** — a GC cut-off above which `--draft` is simply refused may be more honest than tuning that never reaches 75%.
- **[seen list]** Done: NC_007760, NC_008254, NC_013946 added to `seen_accessions.txt`; *Anaeromyxobacter dehalogenans*, *Chelativorans* sp., *Meiothermus ruber* added to `seen_names.txt`.
