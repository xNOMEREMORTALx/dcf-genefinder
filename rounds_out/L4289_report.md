# DCF L4289: the GC-rich switch excess is **not opportunity and not the run's base** — the per-run rate spans **13.4×** across GC. **V4 failed backwards**: codon-phase strength correlates **+0.964**, where I predicted below −0.5. And the rate reaches **731.7 per Mb**, well above the documented 105–491 (3 of 4)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 26 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4289_hprate.txt`, frozen and pushed **before any genome was fetched**, cleared by `dcf_preflight.py`. **Raw output:** `rounds_out/L4289_tool_output.txt`, committed before grading.
**Seven unseen genera**, fetched by organism name, accepted only on content checks. **Not for medical use.**

---

## 1. Result — **3 of 4**
| organism | GC | phase **S** | switches/Mb | runs/Mb | **sw per 1,000 runs** | AT-run | GC-run |
|---|---|---|---|---|---|---|---|
| *Leptospira interrogans* | 0.352 | 27.1 | 105.4 | 76,147 | **1.38** | 1.33 | 1.79 |
| *Neisseria meningitidis* | 0.514 | 46.4 | 306.8 | 61,923 | **4.95** | 4.74 | 5.42 |
| *Brucella melitensis* | 0.572 | 49.3 | 334.6 | 44,843 | **7.46** | 7.40 | 7.51 |
| *Bifidobacterium longum* | 0.600 | 82.8 | 397.9 | 32,892 | **12.10** | 9.46 | 13.48 |
| *Paenarthrobacter aurescens* | 0.620 | 61.4 | 392.2 | 44,624 | **8.79** | 8.86 | 8.75 |
| *Kocuria rhizophila* | 0.705 | 117.0 | **731.7** | 47,457 | **15.42** | 12.23 | 15.55 |
| *Saccharopolyspora erythraea* | 0.711 | 106.0 | 708.7 | 38,210 | **18.55** | 12.86 | 18.99 |

| | prediction | verdict |
|---|---|---|
| V1 | AT-run and GC-run rates within 2× inside each genome | **PASS** (1.01–1.48×) |
| V2 | highest GC has **fewer** runs/Mb yet **more** switches/Mb | **PASS** (38,210 vs 76,147; 708.7 vs 105.4) |
| V3 | per-run rate at highest GC ≥ 2× lowest | **PASS** — it is **13.4×** |
| **V4** | Spearman(phase S, per-run rate) **< −0.5** | **FAIL — ρ = +0.964** |

## 2. What V1–V3 settle [B]
**The homopolymer run is where a switch happens, but it is not why.** The run's base is irrelevant — inside every genome the AT-run and GC-run rates agree to within a factor of 1.5, and in *Brucella* and *Paenarthrobacter* to within 2%. And **opportunity runs the wrong way**: *Saccharopolyspora* has **half** the homopolymer density of *Leptospira* and **6.7× the switches per Mb**. The per-run rate climbs from **1.38 to 18.55**, a **13.4-fold** span. **Whatever drives it is a property of the genome, not of the site.**

**A documentation finding falls out of this.** The v2.35 `--draft` note reports 105–491 switches per Mb for clean genomes. **Two of these seven exceed it — 731.7 and 708.7 — and four of seven sit above 300.** *Leptospira*, at 105.4, sits exactly at the bottom of the quoted range. **The range was measured on too narrow a GC span and understates the GC-rich case by about 50%.**

## 3. V4 failed, and it failed in the opposite direction [✗]
I predicted **ρ < −0.5** and got **ρ = +0.964** — a near-perfect monotone relationship with the sign reversed.

**My reasoning was that a GC-rich genome would have a *weaker* coding signal, shrinking the score range so that a fixed −6 homopolymer penalty became relatively cheap. That premise is simply wrong.** Phase strength *rises* with GC across this set, from 27.1 to 117.0. The coding signal in these genomes is not weaker; it is **four times stronger**.

**The honest position: the recalibration idea survives, my stated mechanism does not, and I am not allowed to keep the conclusion after losing the argument for it.** A fixed penalty against a growing score scale would also produce a positive correlation — but **that is a different hypothesis from the one I froze, and reading it off this data is exactly the retrofitting the protocol forbids.** E77 stays open, and **no change to the −6/−16 penalty is proposed on the strength of this round.**

**One development observation worth carrying, clearly labelled as not graded:** *Paenarthrobacter* is the discriminating case. At GC 0.620 it is third-highest in GC but **fourth in S (61.4) and fourth in rate (8.79)**, below *Bifidobacterium* at GC 0.600. **S orders the per-run rate correctly where GC does not.** If that holds under a fresh pre-registration, S is the better predictor and GC is a proxy for it — which would also retire E78's premise that the hinge is a function of GC at all.

## 4. Protocol notes
*Arthrobacter aurescens* returned from NCBI as **Paenarthrobacter aurescens** — the second genus rename in two rounds, after Borrelia → Borreliella. **The content-based genus re-check caught it and verified the new name unseen**; a name-based check would have matched nothing and passed it silently either way, which is luck, not process. Two first-choice records were refused with HTTP 429; the harness fell back to the next record rather than retrying, and both drops are recorded in the output. **All seven genomes survived, so the quality gate did not fire.**

## Summary
- **Not opportunity, not the run's base.** The run base is irrelevant inside every genome (1.01–1.48×), and the highest-GC genome has **half** the homopolymer density of the lowest with **6.7×** the switches per Mb.
- **The per-run switch rate spans 13.4×**, from 1.38 to 18.55 per 1,000 runs. The driver is genome-level.
- **V4 failed backwards: ρ = +0.964 against a predicted −0.5.** Phase strength *rises* with GC, from 27.1 to 117.0 — the coding signal in GC-rich genomes is four times **stronger**, not weaker. **My mechanism was wrong and no penalty change is proposed.**
- **The documented 105–491 per Mb understates the GC-rich case by roughly 50%**: two genomes here exceed 700.
- **Development only:** S orders the per-run rate where GC does not (*Paenarthrobacter*), which may retire the premise that the hinge is a function of GC.
- Seven unseen genomes consumed; one further genus rename caught by content check.

## Potential leads for future research
- **[E79 the reversed mechanism, pre-registered properly]** A fixed −6/−16 penalty against a coding score whose scale **grows** with phase strength would give a positive correlation. **Test it directly rather than inferring it**: instrument the finder to report the score spread it actually trades against, predict the per-run rate from spread alone, and freeze that before running. **This is the only route by which a penalty recalibration may be proposed.**
- **[E80 is S the real variable, or GC?]** *Paenarthrobacter* separates them once. **Pre-register on 8–10 unseen genomes chosen so S and GC are deliberately decorrelated** — high-GC genomes with low S exist among the actinobacteria. If S wins, **E78 is retired**, since the hinge would not be a GC hinge.
- **[E81 correct the documented range]** The `--draft` note's 105–491 per Mb is measurably too narrow. **Fold the correction in with E74's junction/GC wording fix**, once E79 reports, so the note is rewritten once rather than three times.
- **[E76 build the junction mask, carried]** Unaffected by this round: still scoped to below GC 0.5, still requires a blind promotion round.
- **[E77 stays open]** The population is characterised — genome-level, homopolymer-sited, base-indifferent — but **not explained.**
