# DCF L4293: **GC is the variable and phase strength is the proxy** — ρ = **+0.917** against S's **+0.650**, and over discordant pairs the rate follows **GC 7 times to S's 2**. My own E79 refutation **failed**: Δ went from ρ = 0.000 in development to **+0.517** here. And the documented switch range is wrong at **both** ends (1 of 4)
### Gary NOMEREMORTAL Mason · Digital Cosmos Framework · dcf-genefinder · 27 December 2026

**Pre-registration:** `preregistrations/PREREGISTERED_L4293_sdelta.txt`, frozen and pushed **before any genome was fetched**, cleared by `dcf_preflight.py`. **Raw output:** `rounds_out/L4293_tool_output.txt`, committed before grading.
**Nine unseen genera** survived of twelve attempted; both quality gates passed (≥8 genomes, GC span 0.454). **Not for medical use.**

---

## 1. Result — **1 of 4**
| organism | GC | phase **S** | sw / 1,000 runs | Δ median | recoup (bases) |
|---|---|---|---|---|---|
| *Rickettsia prowazekii* | 0.290 | 45.7 | 1.46 | 0.2274 | 26.4 |
| *Ehrlichia chaffeensis* | 0.301 | 43.7 | **0.98** | 0.2456 | 24.4 |
| *Wolbachia pipientis* | 0.352 | 30.3 | 1.66 | 0.1900 | 31.6 |
| *Anaplasma phagocytophilum* | 0.417 | 31.6 | 1.43 | 0.2518 | 23.8 |
| *Xylella fastidiosa* | 0.522 | 32.6 | 6.27 | 0.2391 | 25.1 |
| *Acidithiobacillus ferrooxidans* | 0.585 | 41.9 | 8.21 | 0.2278 | 26.3 |
| *Methylorubrum extorquens* | 0.683 | 86.7 | 15.45 | 0.3247 | 18.5 |
| *Tsukamurella paurometabola* | 0.711 | 110.5 | 21.88 | 0.2678 | 22.4 |
| *Cellulomonas fimi* | 0.744 | 132.5 | **22.16** | 0.2824 | 21.3 |

| | prediction | result | verdict |
|---|---|---|---|
| U1 | \|ρ(Δ median, rate)\| < 0.4 — **buries E79** | **+0.517** | **FAIL** |
| U2 | ρ(S, rate) > 0.7 | **+0.650** | **FAIL** |
| U3 | ρ(GC, rate) > 0.7 | **+0.917** | **PASS** |
| U4 | over discordant pairs, rate follows **S** more often | **S 2, GC 7** | **FAIL** |

## 2. U4 settles E80, against the direction I was leaning [B]
**GC is the variable. Phase strength S is its proxy, and a poor one below GC 0.5.** Over every genome pair where S and GC rank oppositely, the per-run rate followed **GC seven times and S twice**, and GC's overall correlation beats S's by a wide margin — **+0.917 against +0.650**.

**The AT-rich group is what broke S.** *Rickettsia* at GC 0.290 has S = 45.7 and *Ehrlichia* at 0.301 has S = 43.7, both **higher** than *Wolbachia* (0.352, S = 30.3) and *Anaplasma* (0.417, S = 31.6) — yet *Ehrlichia* has the lowest per-run rate in the set at 0.98. **S is scrambled at low GC while GC itself stays monotone.**

**L4289's hint pointed the other way and I was right not to promote it.** That round's *Paenarthrobacter* case suggested S ordered the rate where GC did not, and I recorded it as development-only and explicitly declined to retire E78 on it. **One data point said S; nine say GC.** **E80 is closed: GC is the variable. E78's premise that the hinge is a GC hinge stands.**

## 3. U1 failed, so I do not get to bury my own mechanism [✗]
Development on the seven L4289 genomes gave **Spearman(Δ median, rate) = exactly +0.000**. On these nine it is **+0.517**. **My pre-registration said in as many words that a U1 failure would mean the development zero was a seven-genome accident and E79 must be reopened. That is what happened, and E79 is reopened.**

**This is the sharpest methodological result of the night.** I built U1 specifically so that a negative finding would be graded rather than asserted — and the grading overturned it. **Had I simply reported "Δ is uncorrelated, mechanism refuted" from development, the record would now carry a false negative.** The 0.000 was not even a weak signal misread; it was a coincidence at n = 7.

**I still cannot claim the recoup mechanism.** ρ = +0.517 is well below GC's +0.917, and Δ is itself GC-dependent, so the correlation may be entirely inherited. **E79 is open, not supported.**

## 4. The documented switch range is wrong at both ends
The v2.35 `--draft` note reports **105–491 per Mb**. Across L4285, L4289 and L4293 — nineteen genomes — the observed range is about **59 to 841 per Mb**:
- *Ehrlichia chaffeensis* at **58.8** sits **below** the quoted floor.
- *Cellulomonas fimi* at **840.8** sits at **1.7× the quoted ceiling**.

L4289 already showed the ceiling understated by ~50%; **this round shows the floor is wrong too.** The quoted range describes neither end of the real distribution.

## 5. Protocol notes
*Methylobacterium extorquens* returned as **Methylorubrum extorquens** — the **third** genus rename in three rounds, after Borrelia → Borreliella and Arthrobacter → Paenarthrobacter. The content-based genus re-check caught it again. **Three for three; this check has earned its place in the protocol.** Three organisms returned no usable record and were **dropped, not swapped**, as the pre-registration required.

## Summary
- **E80 is closed: GC is the variable, S is the proxy.** ρ = **+0.917** for GC against **+0.650** for S, and discordant pairs favour GC **7 to 2**. **E78's GC hinge stands.**
- **S fails below GC 0.5**, where it is scrambled — *Ehrlichia* has near-top S in the AT-rich group and the lowest rate in the whole set.
- **U1 failed and E79 is reopened.** Δ went from **+0.000** at n = 7 to **+0.517** at n = 9. **Pre-registering my own negative is what caught it; reporting the development zero would have put a false refutation in the record.**
- **Δ still cannot be claimed as the mechanism** — it sits far below GC and is itself GC-dependent.
- **The documented 105–491 per Mb is wrong at both ends**: observed range across nineteen genomes is about **59–841**.
- **Third genus rename caught by content check**, three rounds running.
- Nine unseen genomes consumed; three dropped, not swapped.

## Potential leads for future research
- **[E82 decorrelate Δ from GC]** Δ correlates at +0.517 but may inherit all of it from GC. **Pre-register a partial test**: within a narrow GC band, does Δ still order the rate? If not, E79 closes negative properly, with the n = 9 result rather than an n = 7 accident.
- **[E83 what makes S unstable below GC 0.5?]** All four AT-rich genomes here are obligate intracellular with reduced genomes. **S may be measuring genome degradation rather than coding strength in that regime** — which would matter for every use of S in the finder, not just this one.
- **[E81 correct the range, now with both ends]** Replace 105–491 with the measured ~59–841 per Mb and state the GC dependence. **Fold in with E74's wording fix.**
- **[E84 the n = 7 lesson]** L4289's S result and L4293's Δ zero were both artefacts of small-n Spearman. **Add to the protocol: a correlation over fewer than ~10 genomes is development, never a finding**, however clean it looks. +0.964 and +0.000 were both mirages.
- **[E76 junction mask, carried]** Unaffected; still scoped below GC 0.5, still needs a blind promotion round.
