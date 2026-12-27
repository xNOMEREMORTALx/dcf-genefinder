# DCF L4285: the "native" `--draft` switches are **gene-junction artifacts — but only below about GC 0.5**. Masking on the finder's **own predicted** boundaries works, and works *better* than annotation (11.2× at GC 0.29). At **GC 0.675 the effect collapses to 2.4×** and a second, larger population takes over (3 of 4)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 26 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4285_junction.txt`, frozen and pushed **before any genome was downloaded**, and the first round cleared by the new `dcf_preflight.py` guard. **Raw output:** `rounds_out/L4285_tool_output.txt`, committed before grading.
**Three unseen genera**, genus absence re-verified on arrival, all identified by content. **Not for medical use.**

---

## 1. Result — **3 of 4**
| genome (by content) | GC | switches | per Mb | enrich. 25 bp, **annotated** | enrich. 25 bp, **predicted** | median sw / rand |
|---|---|---|---|---|---|---|
| *Borreliella burgdorferi* B31 | 0.286 | 157 | 172.4 | **7.53×** | **11.21×** | 25 / 263 bp |
| *Coxiella burnetii* RSA 493 | 0.427 | 256 | 128.3 | **6.31×** | **7.47×** | 29 / 257 bp |
| *Thermobifida fusca* YX | 0.675 | 1,534 | **421.2** | **2.40×** | 2.51× | **218 / 227 bp** |

| | prediction | verdict |
|---|---|---|
| W1 | enrichment > 2.0× at annotated boundaries, all three | **PASS** |
| W2 | median switch distance below median random, all three | **PASS** |
| W3 | ≥ 25% of switches within 25 bp, all three | **FAIL** — *Thermobifida* 18.8% |
| **W4** | enrichment > 2.0× on **predicted** boundaries, all three | **PASS** |

## 2. W4 was the deciding prediction, and it passed [B]
In real use there is no annotation. **W4 measured distance to the finder's own `pred.gff3` boundaries with the annotation untouched, and it not only passed — it beat the annotated version in all three genomes**, 11.21× against 7.53× in *Borreliella*. The finder's predicted boundaries are a *better* mask than the truth, because the switches are artifacts of where the finder thinks genes end, not of where they actually end.

**A ±25 bp mask covers about 7% of the genome** (0.070, 0.075, 0.078) and captures **81.5%, 61.3% and 19.4%** of reported switches respectively, measured on predicted boundaries alone. In the two low-GC genomes **that is most of the false-positive burden removed for 7% of the sequence.**

## 3. W3's failure is the real finding [✗]
**At GC 0.675 the junction effect nearly vanishes** — median switch distance 218 bp against 227 bp for random positions, a difference of 9 bp — **and the switch count is simultaneously the highest of the three at 421 per Mb**, the very top of the 105–491 range.

> **There are two populations of false switches, not one.** Junction artifacts dominate at low and mid GC. At high GC they are swamped by something else, which is both larger and spatially unstructured.

**And that second population is exactly the L4141 failure.** `--draft-correct` is known to hurt GC-rich genomes; this round locates why. The GC-rich problem is **not** at the junctions, so **the mask will not fix it.** L4281 ruled out a GC-indexed threshold; L4285 now rules out a junction mask *for the GC-rich case specifically*, while establishing it for everything below about GC 0.5.

**I am not proposing a single fix, because the evidence does not support one.** Two mechanisms need two answers.

## 4. What was and was not graded
E. coli K-12 MG1655 is in both seen lists, so the development pass that set these thresholds (745 switches, 160.5 per Mb, 42.3% within 25 bp, 5.04×) **was declared in the pre-registration and is not graded and does not enter the record.** Its GC of 0.508 now looks like the hinge: at 0.286 and 0.427 the effect is 7.5× and 6.3×, at 0.508 it is 5.0×, at 0.675 it is 2.4%. **Setting W3's bar at 25% from a genome sitting at the hinge is why W3 failed, and that is the bar working as intended.**

## Summary
- **Switches concentrate hard at gene junctions below about GC 0.5**: 7.53× and 6.31× enrichment within 25 bp, median distance 25 and 29 bp against ~260 bp for random positions.
- **W4 passed, so the effect is implementable.** Masking on the finder's **own predicted** boundaries is stronger than masking on annotation — **11.21×** in *Borreliella* — and a ±25 bp mask covers ~7% of the genome while capturing **81.5%** of its switches.
- **W3 failed, and that is the result worth keeping.** At GC 0.675 enrichment falls to 2.40×, median distance to 218 bp against 227, while the switch rate *rises* to 421 per Mb.
- **Two populations, two mechanisms.** Junction artifacts below GC 0.5; something larger and unstructured above it — **which is the L4141 GC-rich failure, and the mask will not touch it.**
- Combined with L4281: composition explains ~1%, junctions explain most of the low-GC remainder, **and the GC-rich majority is still unexplained.**
- Three unseen genomes consumed; accessions and names added to the seen lists.

## Potential leads for future research
- **[E76 build the mask, scoped]** Add `--draft-mask-junctions` (default on below GC 0.5, off above, with the measured enrichment printed). **Promotion requires a blind round showing byte-identical output where it does not fire**, per the standing promotion rule. The threshold GC should itself be fitted, not guessed at 0.5.
- **[E77 what is the GC-rich population?]** The open question this round creates and the direct descendant of L4141. Partition *Thermobifida*'s 1,534 switches by homopolymer run length, local GC in a 200 bp window, and codon-phase score. **If they track local GC rather than position, the fix belongs in the coding model, not in any post-filter.**
- **[E78 find the hinge]** Enrichment runs 7.53, 6.31, 5.04, 2.40 at GC 0.286, 0.427, 0.508, 0.675. **Four points suggest a smooth decline, not a cliff.** Five or six more unseen genomes between GC 0.50 and 0.70 would fix its shape and set E76's threshold properly.
- **[E74 rewrite the v2.35 note, now actionable]** The note credits "gene junctions, GC-rich model noise" jointly. **Both halves are now measured and they are not the same phenomenon.** Correct it once E77 reports.
- **[E72 superseded]** The real-structure null floor is no longer the priority: L4285 answered the question it was asked for, with real annotation rather than a shuffle.
