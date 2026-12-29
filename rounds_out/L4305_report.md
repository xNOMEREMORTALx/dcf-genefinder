# DCF L4305: **[E87] works — the GC-rich band filled 20 of 20 instead of 6**, and with a real control band **[E82] finally answered: Δ keeps a signal of its own (ρ = +0.429), so [E79] reopens** (3 of 5)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 29 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4305_bands.txt`, frozen and pushed before any genome was selected or fetched. **P1–P4 copied verbatim from L4297 and L4301 for the third time and not retuned; P5 is new and grades the E87 fix itself.** **Raw output:** `rounds_out/L4305_tool_output.txt`, committed before grading. **40 of 40 selected genomes analysed, none dropped.** Preflight (E71) cleared all three files before hashing. **Not for medical use.**

---

## 1. Result — **3 of 5**

| | prediction | result | verdict |
|---|---|---|---|
| **P1** | \|ρ(Δ_median, rate)\| < 0.4 in the GC-rich band | **+0.429** (n = 20) | **FAIL** |
| **P2** | \|ρ(GC, rate)\| < 0.5 in the GC-rich band | **+0.171** | **PASS** |
| **P3** | \|ρ(S, rate)\| < 0.5 in the AT-rich band | **−0.215** | **PASS** |
| **P4** | rate spans ≥ 3× in the GC-rich band | **2.67×** | **FAIL** |
| **P5** | GC-rich band reaches ≥ 10 scored genomes | **20** | **PASS** |

## 2. P5: [E87] is the right fix, and the scarcity was never real

**L4301 chose 20 organisms by name and got 6. L4305 selected on measured GC and assembly level and got 20 of 20, with nothing dropped at any stage.**

The selection log says why. Of 6,666 complete reference bacterial assemblies, **1,920 sit in the GC-rich band**, and after removing 797 seen genera and 7 table-4 genera there were **509 distinct unseen genera to choose from**. The AT-rich band had 526.

**There was never a shortage of GC-rich genomes. There was a shortage of GC-rich genomes I could name from memory.** That is the same error class the project already forbids for digit positions, and E87 was right to call it out. **The rule is now: select on a measured field, sort deterministically, and let the API tell you what exists.**

Two further checks passed silently: **no genome landed outside its intended band** — the API's reported `gc_percent` and the GC recomputed from the fetched sequence agreed on all 40 — and the genus re-check from the DEFINITION line caught no renames this round.

## 3. P2 holds, so P1 can be read — and P1 says Δ is not GC in disguise

**P2 is the validity check, and it passed well: ρ(GC, rate) = +0.171 inside the GC-rich band**, against +0.805 across the full set. The band is a genuine control.

**So P1 is interpretable, and it failed: ρ(Δ_median, rate) = +0.429, just over the 0.4 bar.** By the consequence written before the round, **a P1 failure means Δ survives GC control and E79 becomes the leading mechanism again.**

The supporting figure makes this stronger rather than weaker. **Inside the band, ρ(GC, Δ_median) = −0.362** — GC and Δ run in *opposite* directions there, while Δ and the rate run together at +0.429. **Δ's correlation with the switch rate inside the band cannot be inherited from GC, because GC is pushing the other way.** E80 closed with "GC is the variable, S is its proxy"; L4305 says that is not the whole account.

**I note the margin honestly: +0.429 against a 0.4 threshold is a narrow fail at n = 20, and I am not treating it as a strong effect.** It is enough to reopen E79, not enough to settle it.

## 4. P3 confirms L4301 at better power

**ρ(S, rate) = −0.215 across twenty AT-rich genomes**, against −0.066 at n = 13 in L4301. **Phase strength remains uninformative below GC 0.5**, now on an independent set of twenty genera drawn by a different rule. [E83] stays answered.

**The asymmetry is the interesting part.** In the same round, **inside the GC-rich band ρ(S, rate) = +0.508** — S still orders the rate at high GC. And ρ(GC, S) = +0.648 inside that band. **S is not a general predictor that happens to fail at low GC; it tracks GC, and below GC 0.5 there is nothing left for it to track.**

## 5. P4 failed, and I am not applying the consequence I wrote for it

**The GC-rich rate spans 2.67×, under the 3× bar. P4 FAILS and the failure stands.**

The pre-registration said a P4 failure "would effectively CLOSE E77 — the GC-rich population would just be 'GC', with no further mechanism to find." **Two results in this same round contradict that reading, and I am not going to pretend otherwise:**

- inside this band GC itself barely orders the rate (**+0.171**), yet
- Δ orders it at **+0.429** and S at **+0.508**.

**A 2.67× spread that is ordered by two measured variables is not "nothing left to explain."** What P4 actually measured is that the *size* of the residual spread is smaller than I guessed, not that the residual is structureless. **The threshold was the wrong instrument for the question.** E77 is **not** closed on this evidence; it needs a prediction about *structure*, not about *range*. That is lead E89.

For the record the AT-rich band spans **3.86×**, and the full 40-genome set spans **22.9×**.

## Summary
- **[E87] confirmed (P5): selecting on measured GC filled the GC-rich band 20 of 20, where selecting by name reached 6.** 509 unseen GC-rich genera were available; the scarcity was an artefact of memory, not of the data.
- **[E82] answered at last, on a valid control band (P2, ρ(GC, rate) = +0.171): Δ_median still orders the switch rate at ρ = +0.429, and inside the band ρ(GC, Δ) = −0.362, so the signal is not inherited from GC. [E79] reopens.** The margin over the 0.4 bar is narrow and is reported as such.
- **[E83] confirmed at n = 20: ρ(S, rate) = −0.215 in the AT-rich band.** In the same round S reaches +0.508 in the GC-rich band and ρ(GC, S) = +0.648 there — **S tracks GC, and below GC 0.5 there is nothing to track.**
- **P4 failed at 2.67× and the failure stands, but its pre-written consequence does not follow.** A spread ordered by Δ (+0.429) and S (+0.508) is not an absence of mechanism. **[E77] stays open**; the threshold tested range when it should have tested structure.
- **Forty unseen genera consumed, none dropped, no renames caught.**

## Potential leads for future research
- **[E89 test structure, not range]** E77 must be re-posed. The question is not *how wide* the residual spread is but *whether anything orders it*: pre-register a prediction on the partial correlation of Δ with the rate controlling for GC and S within a band, with a sign and a threshold. L4305's own figures (+0.429, +0.508, −0.362) are now development data and **must not be used to set that threshold**.
- **[E79 reopened, and now testable]** Δ survives GC control. The mechanism claim — that the frame-score gap sets how much evidence a switch has to overcome — predicts the rate should scale with 6/Δ, not merely correlate. **`recoup_hp_bases` is already in every row; pre-register a slope, not a correlation.**
- **[E90 make E87 the standing rule]** Fold the Datasets-API selector into `tools_dev/` as a reusable chooser (band, count, seen-list, table-4 exclusions, deterministic sort) so no future round picks organisms by name. Two rounds were lost to this; the fix should be structural, not a one-off harness.
- **[E88 carried]** *Orientia* at 4.33 per 1,000 runs is still unexplained, and no repetitive genome entered this round's AT-rich band. Needs n ≥ 10 repetitive genomes selected on a measured repeat statistic — now straightforward under E87.
- **[E91 the S asymmetry]** S correlates +0.508 with the rate at high GC and −0.215 at low GC, while tracking GC at +0.648 within the high band. Pre-register whether S adds anything to GC at high GC, or is fully redundant with it there.
- **[Record]** This round scores **3 of 5**. The running total in the working instructions (720 of 1,001) predates L4149–L4301 and should be refreshed from the ledger rather than carried forward from that file.
