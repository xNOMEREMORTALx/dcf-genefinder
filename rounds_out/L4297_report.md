# DCF L4297: **0 of 4 — the quality gate I had just written fired on the first round that used it.** Both GC bands came in under the sample-size floor, so nothing was tested. The failure stands
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 27 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4297_bands.txt`, frozen before any fetch. **Raw output:** `rounds_out/L4297_tool_output.txt`, committed before grading. **Not for medical use.**

---

## 1. What happened
L4297 was to test **[E82]** — whether Δ has any signal of its own once GC is held still — and **[E83]** — whether phase strength S is unstable at low GC. The design was two narrow GC bands, 14 organisms requested each.

**Fourteen of twenty-eight organisms were lost: 8 to transient esearch failures and 6 to unusable records.** That left bands of **6 and 8** against the floor of **10** that the **[E84]** rule had set one hour earlier.

| | prediction | result | verdict |
|---|---|---|---|
| P1 | \|ρ(Δ, rate)\| < 0.4 within the GC-rich band | **band n = 6, not scored** | **FAIL** |
| P2 | \|ρ(GC, rate)\| < 0.5 within the GC-rich band | band n = 6, not scored | **FAIL** |
| P3 | \|ρ(S, rate)\| < 0.5 within the AT-rich band | **band n = 8, not scored** | **FAIL** |
| P4 | rate spans ≥ 3× within the GC-rich band | band n = 6, not scored | **FAIL** |

**0 of 4.** The pre-registration said in as many words that an undersized band would make its predictions **fail rather than be quietly skipped** — *"I would rather lose the prediction than report a correlation at n = 8 again."* **That is precisely what it cost, and the cost was paid as written.**

## 2. The fourteen genomes are not evidence
Six genomes landed in the GC-rich band (GC 0.697–0.727) and eight in the AT-rich band (0.350–0.413). **I am not reporting their correlations, not even as development.** At n = 6 and n = 8 they are below the threshold that L4289's +0.964 and L4293's +0.000 both turned out to sit beneath, and quoting them would be the exact error E84 exists to prevent — **made one round after writing the rule, which is how these things usually happen.**

**What the round does establish is procedural, and it is worth something:** the E84 gate is not decorative. It fired unprompted, against my own round, and cost four predictions. **A gate that has never refused anything is not yet known to work.**

## 3. The fix, and what it may not touch
L4301 re-runs the same test. **Both fixes are confined to the fetcher:** retry with exponential backoff (2/4/8/16 s) on every NCBI call, and **20 organisms requested per band instead of 14**. Polling interval raised to 1.5 s.

**P1 through P4, their thresholds and their stated probabilities are copied verbatim into L4301 and were not retuned.** The genomes necessarily differ — L4297's fourteen survivors are now in the seen lists and are excluded — but **nothing about what counts as a pass has moved.** Retuning a threshold after seeing a band fail to fill would convert a mechanical failure into a licence to pick an easier test, and that is not available.

## Summary
- **0 of 4.** Both bands fell below the n ≥ 10 floor — 6 and 8 — so every prediction failed unscored. **The failure stands.**
- **Cause: 8 of 28 esearch calls failed transiently and 6 records were unusable.** A fetcher problem, not a scientific one.
- **The [E84] gate written one hour earlier fired on the first round to use it**, which is the only real finding here and not a trivial one: the guard demonstrably refuses.
- **No correlation from these 14 genomes is reported, as development or otherwise.** That is the rule working, not pedantry.
- **L4301 re-runs it with a retrying fetcher and 20 organisms per band. P1-P4 and all thresholds unchanged.**

## Potential leads for future research
- **[E85 make the fetcher a standing tool]** The retry-with-backoff fetcher belongs in `tools_dev/` as a shared helper rather than being patched into each round's harness. **Every genome-fetching round from here will need it**, and a round should not be able to fail for want of it again.
- **[E86 request-to-survivor ratio]** L4289 lost 2 of 12 wanted records but recovered via fallback UIDs; L4293 lost 3 of 12; L4297 lost 14 of 28. **Record the ratio each round and size future requests from it** rather than guessing. Current working figure: request **twice** the band floor.
- **[E82, E83 carried unchanged]** Both go to L4301. Still untested.
