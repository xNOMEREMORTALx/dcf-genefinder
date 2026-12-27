# DCF L4301: **[E83] confirmed — phase strength is uninformative at low GC (ρ = −0.066)**, and so is GC itself inside the band (+0.044). The GC-rich band failed to fill a second time, for a different reason, so **[E82] is still untested** (1 of 4)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 27 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4301_bands.txt`, frozen before any fetch, **P1–P4 and all thresholds copied verbatim from L4297 and not retuned**. **Raw output:** `rounds_out/L4301_tool_output.txt`, committed before grading. **21 unseen genera** survived of 40. **Not for medical use.**

---

## 1. Result — **1 of 4**
| | prediction | result | verdict |
|---|---|---|---|
| P1 | \|ρ(Δ, rate)\| < 0.4 in the GC-rich band | **band n = 6 < 10, not scored** | **FAIL** |
| P2 | \|ρ(GC, rate)\| < 0.5 in the GC-rich band | band n = 6, not scored | **FAIL** |
| **P3** | \|ρ(S, rate)\| < 0.5 in the AT-rich band | **−0.066** (n = 13) | **PASS** |
| P4 | rate spans ≥ 3× in the GC-rich band | band n = 6, not scored | **FAIL** |

## 2. P3 settles E83 [B]
**Within the AT-rich band (GC 0.308–0.427, thirteen genomes), phase strength carries no information about the switch rate at all: ρ = −0.066.** And the band is a valid control by its own measure — **ρ(GC, rate) = +0.044** inside it, so GC is not ordering anything either.

**This is why S collapsed in L4293.** S is not a weak predictor at low GC; it is **not a predictor at all** there. In the AT-rich band S runs from 27.7 to 49.9 — nearly a factor of two — while the per-run rate sits between 1.13 and 2.79 for twelve of the thirteen genomes. **S moves and the rate does not.**

**[E83] is answered as posed, and its proposed cause is not supported.** I had guessed S might be measuring genome degradation in that regime, because L4293's four AT-rich genomes were all reduced obligate intracellular species. **This band is not**: it holds free-living and host-associated *Pasteurellaceae*, gut *Lachnospiraceae* and environmental *Flavobacteriaceae* alongside two intracellular genomes. **S is flat against the rate across all of them, so degradation is not the explanation — S simply has no purchase below GC 0.5.**

**One genome stands apart and is not treated as a finding:** *Orientia tsutsugamushi* at **4.33 per 1,000 runs** against a band median near 1.6. *Orientia* has the most repetitive genome known in bacteria. **n = 1; recorded, not interpreted.**

## 3. The GC-rich band failed again, for a different reason
L4297 lost 14 of 28 organisms, 8 of them to transient esearch failures. **The retry fix worked — not one esearch call failed in L4301.** But the GC-rich band still filled only to **6 of 20**, and every loss now reads *no usable record*.

**That is my selection, not the network.** I chose rare actinobacterial type strains — *Geodermatophilus obscurus*, *Beutenbergia cavernae*, *Xylanimonas cellulosilytica* and the like — which have no RefSeq record titled as a complete genome. **I fixed the failure mode L4297 exposed and walked into the one underneath it.** P1, P2 and P4 fail again, and **[E82] remains untested after two attempts.**

**Development only, below the pre-registered bar and reported as such:** the six GC-rich genomes that did survive (GC 0.672–0.743) span **13.95 to 23.83** per 1,000 runs, a factor of **1.71**, against roughly **22×** across the full GC range. The AT-rich thirteen span 3.8×, or 2.5× without *Orientia*. **Both narrow bands look flat compared with the full range**, which is the direction P4 was built to detect and would, if it held at adequate n, argue for closing **[E77]**. **At n = 6 it is not evidence and I am not scoring it.**

## Summary
- **P3 passed: ρ(S, per-run rate) = −0.066 across thirteen AT-rich genomes.** Phase strength is uninformative below GC 0.5, and GC is too inside the band (+0.044). **[E83] is answered.**
- **The degradation explanation for S is refuted** — the band spans free-living, host-associated and intracellular species alike, and S is flat against the rate in all of them.
- **The GC-rich band failed to fill a second time, now from genome selection rather than transient failures.** The retry fix worked; the organism list was the problem. **[E82] still untested.**
- **Both narrow bands look flat (1.71× and 2.5×) against ~22× across the full range** — development only at n = 6 and n = 13, explicitly not scored.
- Twenty-one unseen genomes consumed. Two renames caught again: *Sphingomonas wittichii* → *Rhizorhabdus wittichii*, *Clostridium eligens* → *Lachnospira eligens*.

## Potential leads for future research
- **[E87 select genomes by measured property, not by name]** Two rounds lost to guessing which organisms have complete genomes. **Query NCBI for assemblies filtered on GC and assembly level directly**, then check the genus against the seen list on arrival. **Stop choosing type strains from memory** — that is the same class of error as quoting a position from memory, which the project already forbids.
- **[E88 why is Orientia four times the band median?]** The most repetitive bacterial genome known, at 4.33 against a median of 1.6. **If repeat content predicts the residual inside a GC band, that is a second variable** — and unlike Δ it would not be GC in disguise. Needs n ≥ 10 repetitive genomes.
- **[E82 carried, third attempt]** Δ under GC control. **Blocked on E87**, not on the science.
- **[E77, E79 both still open]** The narrow-band flatness hints that GC explains most of the GC-rich population, but no adequately powered test has been run.
