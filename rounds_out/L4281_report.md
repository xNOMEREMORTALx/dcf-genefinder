# DCF L4281: the `--draft` false-positive floor is **0–2.3 switches per Mb**, against the **105–491 per Mb** the tool reports on clean real genomes. **Composition explains essentially none of it** (blind 3 of 3)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 26 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4281_nullfloor.txt`. **Raw output:** `rounds_out/L4281_tool_output.txt`, committed before grading. **Grade:** `rounds_out/L4281_grade_output.txt`.
**No genome was downloaded.** Synthetic sequence only — `seen_accessions.txt` and `seen_names.txt` are untouched. **Not for medical use.**

---

## 1. What was measured
`dcf_genefinder_mobile.py` v2.35 states in its own L4129 note: *native switches 105–491 per Mb in clean genomes (gene junctions, GC-rich model noise)*. **That figure has never been calibrated against a null.** The open lead from L4141 is **"threshold not penalty"**, and a threshold is meaningless without a floor.

So: synthetic sequence, **400 kb per run**, table-11 starts and stops, real ORF length distribution, matched GC, and **zero inserted frame switches**. Every switch reported is a false positive by construction. **Five GC levels × three seeds, blind.**

## 2. Result — **3 of 3** [B]
| GC | switches per Mb (3 seeds) | mean | genes | phase S |
|---|---|---|---|---|
| 0.30 | 0, 0, 0 | **0.0** | 391–399 | 8.3–8.6 |
| 0.40 | 2, 2, 0 | **1.33** | 408–416 | 6.1–6.8 |
| 0.50 | 0, 0, 0 | **0.0** | 485–499 | 4.9–5.2 |
| 0.60 | 2, 0, 0 | **0.67** | 794–852 | 4.1–4.6 |
| 0.70 | 2, 0, 5 | **2.33** | 825–897 | 3.6–3.9 |

| | prediction | result | verdict |
|---|---|---|---|
| **N1** | the floor is not zero everywhere | GC 0.40 and 0.70 nonzero | **PASS** |
| **N2** | the floor rises with GC | 2.33 at GC 0.70 vs 0.0 at GC 0.30 | **PASS** |
| **N3** | the floor does **not** account for 105–491 | every level below 105 | **PASS** |

## 3. What this means for the gene finder
**The gap is 50- to 200-fold.** The composition null tops out at **2.3 per Mb**; the tool reports **105–491 per Mb** on clean finished genomes. **Composition contributes on the order of 1% of the reported native-switch rate, and at GC 0.70 — the regime where `--draft-correct` is known to hurt — it is still only 2.3.**

**Three consequences, stated plainly:**

1. **The code's own note misattributes the cause.** It credits "GC-rich model noise". **GC-rich composition is not the source.** The 105–491 figure must come from genuine gene-structure features — real junctions, real codon-usage shifts, real overlapping reading frames — none of which my synthetic sequence has.
2. **The L4141 successor cannot threshold on GC alone.** That was the natural next design, and this round rules it out before any genome was spent on it. A GC-indexed threshold would be calibrated against a floor of ~1 per Mb and would do nothing about a rate two orders of magnitude higher.
3. **N2 passed but the effect is tiny and should not be promoted.** A rise from 0.0 to 2.3 per Mb across the whole GC range is real but worth **nothing** operationally. **I am recording N2 as passed and simultaneously as not actionable** — exactly the distinction E59 was added to force.

**Declared limitation, carried from the pre-registration.** My synthetic codons carry no usage bias, so phase strength runs **3.6–8.6** against **16–111** for development genomes — and it *falls* with GC, which is an artifact of the generator, not a property of DNA. **The detector therefore had less structure to lock onto than in a real genome. This floor is a lower bound, not an estimate**, and the 50–200× gap is the one number here that is safe to quote.

## Summary
- **The `--draft` false-positive floor on switch-free, composition-matched synthetic sequence is 0 to 2.3 switches per Mb** across GC 0.30–0.70. Blind, **3 of 3**.
- **Against the 105–491 per Mb the tool reports for clean real genomes, that is a 50- to 200-fold gap.** Composition accounts for roughly **1%** of the reported rate.
- **The "GC-rich model noise" attribution in the v2.35 notes is wrong.** The native switches are gene-structure effects.
- **A GC-indexed threshold for the L4141 successor is ruled out** — before spending a genome on it.
- The floor is a **lower bound** (phase strength 3.6–8.6 vs 16–111), so the gap is the quotable number, not the floor itself.
- **No genome consumed, no accession used.**

## Potential leads for future research
- **[E72 the real floor needs real structure]** Build the null from a **real finished genome, shuffled within codons** so usage bias and phase strength survive while every frame switch is destroyed. That gives the floor this round could only bound. **One genome, reusable for every future threshold round** — and it may be a genome already in `seen_names.txt`, since shuffling destroys the gene content that made it seen.
- **[E73 decompose the 105-491]** If composition is ~1%, what are the rest? Partition reported switches by distance to the nearest predicted gene boundary. **If they concentrate at junctions, the fix is a junction mask, not a threshold at all.**
- **[E74 rewrite the v2.35 note]** The `--draft` output line and the L4129 header both credit "GC-rich model noise". **Pending E72, that sentence should be corrected in the code.** Not changed yet: I would rather fix it once, with the real-structure floor in hand.
- **[L4141 successor, carried and now narrowed]** Threshold not penalty — but **not indexed on GC**.
