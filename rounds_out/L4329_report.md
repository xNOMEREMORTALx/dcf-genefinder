# DCF L4329: **[E79] replicates on a fresh set — Δ orders the switch rate after GC control (partial ρ = +0.576, p = 0.004) — but the rate does not scale with Δ the way E79 says (slope 0.26, not 1), and the effect is absent at low GC** (4 of 6)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 31 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4329_partial.txt`, hashed into LEDGER.md and pushed (branch `l4329-partial`) before any genome was selected. **Raw output:** `rounds_out/L4329_tool_output.txt`, committed before grading. **Selector:** `tools_dev/dcf_select.py` (new, lead E90). **Measurement:** imported unmodified from the frozen L4305 harness, hash-checked at run time. **40 of 40 selected genomes analysed, none dropped.** Gene finder unchanged at v2.35. **Not for medical use.**

---

## 1. Result — **4 of 6**

| | prediction | result | verdict |
|---|---|---|---|
| **P1** | GC-rich: partial ρ(Δ, rate \| GC) > 0, one-sided p < 0.05 | **+0.576, p = 0.0036** (n = 20) | **PASS** |
| **P2** | GC-rich: \|ρ(GC, rate)\| < 0.5 (validity) | **+0.478** | **PASS** (narrow) |
| **P3** | GC-rich: partial ρ(S, rate \| GC) two-sided p ≥ 0.05 | **+0.444, p = 0.0527** | **PASS** (narrow) |
| **P4** | GC-rich: ln-ln slope CI above 0 and containing 1 | **0.255, CI [−0.037, 0.604]** | **FAIL** |
| **P5** | AT-rich: partial ρ(Δ, rate \| GC) > 0, one-sided p < 0.05 | **−0.170, p = 0.76** (n = 19) | **FAIL** |
| **P6** | E90 selector fills both bands ≥ 10 | **20 and 19** | **PASS** |

## 2. What holds: Δ carries real information at high GC

**On twenty GC-rich genera never seen before, Δ_median orders the switch rate after removing GC, at partial ρ = +0.576 (one-sided permutation p = 0.0036).** L4305's +0.429 was not a narrow chance result. The negative coupling also replicates: ρ(GC, Δ) = −0.287 inside the band (L4305: −0.362), so the Δ signal still cannot be inherited from GC.

**P2 passed only just (+0.478 against a 0.5 bar).** The band is a weaker control than in L4305 (+0.171). I read P1 as valid because it is a *partial* correlation, which removes GC explicitly rather than relying on the band to do so — but the margin is reported as it is.

## 3. What fails: the mechanism as stated

**E79 says a switch must recoup a fixed −6 penalty at Δ per base, so the rate should go as Δ/6: log-log slope 1.** The fitted slope is **0.255**, with a 95% CI of **[−0.037, 0.604]** — it does not contain 1 and does not clear 0. **P4 fails and the failure stands.** On the L4305 development data the slope was 0.392, CI [0.031, 0.871] — also excluding 1. Two independent sets now agree: **Δ ranks the rate, but the rate is far less than proportional to Δ.** E79 survives as an *ordering* variable and fails as a *quantitative* mechanism.

**At low GC Δ does nothing.** Partial ρ = −0.170 (p = 0.76) in the AT-rich band, as in L4305 (−0.227 development). **P5 fails.** Whatever Δ tracks, it is a high-GC phenomenon only.

## 4. E91: S is borderline, not cleanly redundant

**P3 passed at p = 0.0527, 0.003 above the bar.** Partial ρ(S, rate | GC) = +0.444. On L4305 development data the same statistic was +0.526 (p = 0.020). **I do not read this pass as "S is redundant with GC".** The honest reading is that S probably adds a little beyond GC at high GC and this test was just short of showing it. The pass stands because the rule was frozen; the interpretation is weak.

## 5. E90 works as a library

The selector found **489 unseen GC-rich and 506 unseen AT-rich genera** after dropping 851 and 1,076 seen-genus records. Nothing failed between selection and scoring. One AT-rich pick (*Brachyspira murdochii*, API-reported GC 28.0%) measured 0.2775 from sequence and fell just outside the 0.28 floor — reported, not scored, as the rule says. **No future round needs a name list.**

## Summary
- **[E79/E89] replicated: on 20 unseen GC-rich genera Δ orders the switch rate after GC control (partial ρ = +0.576, p = 0.004).** The L4305 signal was real.
- **[E79 proportionality] failed: ln-ln slope 0.255 (CI −0.04 to 0.60), not 1.** Δ is an ordering variable, not the quantitative recoup mechanism E79 proposed.
- **[E89 generality] failed: no Δ effect at low GC (partial ρ = −0.170).**
- **[E91] passed narrowly (p = 0.053); S is not shown to add to GC, but the margin is too small to call it redundant.**
- **[E90] done: `tools_dev/dcf_select.py` filled both bands; 40 more genera consumed (seen lists now 350 names, 337 accessions).**
- **Round scores 4 of 6. Gene finder unchanged (v2.35).**

## Potential leads for future research
- **[E98 sub-linear mechanism]** The slope is ~0.3 on two sets, not 1. Pre-register a model where the penalty is paid against Δ *only over the homopolymer run length*, predicting slope = mean run length / recoup length. Fix the prediction from first principles before fetching.
- **[E99 why only at high GC]** Δ orders the rate above GC 0.63 and not below 0.43. Test the intermediate band (0.45–0.58) with the E90 selector: predict where the effect switches on.
- **[E91 re-test at n = 40]** Pool not allowed (L4305 is seen). Run a fresh 40-genome GC-rich set; the current borderline p needs more power, not another n = 20 draw.
- **[E88 carried]** *Orientia* repetitive-genome outlier still unexplained; select ≥ 10 repetitive genomes on a measured repeat statistic via `dcf_select.py` plus a post-fetch repeat filter.
- **[Record]** The running total (720 of 1,001 at 12 Dec) still needs a refresh from both LEDGERs; L4329 adds 4 passes of 6.


---
**Erratum (1 January 2027, before L4333).** The two new leads above were first labelled E92 and E93, which were already in use in dcf-math (the E-series is shared across both repos). They are relabelled **E98** and **E99**. No graded content is affected.
