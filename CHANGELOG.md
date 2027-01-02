# Changelog
- **2027-01-02 — L4393-G (E110b): 4 of 4 on 47 new genomes.** All 17 unseen planctomycetes switch less under `--draft` than a frozen control model predicts (mean residual -0.718, about half the expected rate; 17 of 17 below) and sit 0.70 below 30 blind controls (p < 0.0001); controls calibrated (-0.017). Post-hoc: lower gene density (762 vs 932 CDS/Mb) absorbs about 60% of the offset (E111). Seen lists +47. Not for medical use.
- **2027-01-02 — round-number collision:** dcf-math also used L4385, L4389 and L4393 today. This repository's rounds are recorded as L4385-G, L4389-G and L4393-G (note in `preregistrations/LEDGER.md`); hashed files keep their names.
- **2027-01-02 — L4389-G (E104b/E110/E109): 1 of 3 graded, 3 void, 90 new genomes.** The refitted low-GC GC + ln S model stayed calibrated (bias -0.011, MAE 0.330) but did not beat GC alone (p = 0.12); partial rho(S, rate | GC) +0.070, so the L4385 reversal did not replicate. Planctomycete band void: my GC window 0.60-0.76 admitted only 9 of 30 (gate 12); in development all 30 fell below the pooled model. First use of `tools_dev/dcf_select_v3.py` (seeded random genus order, E109). Seen lists +90. Not for medical use.
- **2027-01-02 — L4385-G (E107/E106/E104): 4 of 7 on 110 new genomes.** Below GC 0.5, S adds information after all (partial rho +0.272, p = 0.015; GC + ln S MAE 0.330 vs 0.369, p = 0.0035), reversing L4305's n = 20 reading. In the GC-rich band the pooled model lost to GC alone (0.226 vs 0.208; P1, P3 failed): nine planctomycetes from one sequencing project all switched less than predicted (post-hoc). No GC x ln S term needed; the L4345 model over-predicts low-GC rates about 3.8-fold; no low-edge error effect (P7 failed). Seen lists +110. Not for medical use.
- **2027-01-01 — L4345 (E103): 5 of 5 on 69 new GC-rich genomes.** The GC + ln S switch-rate model frozen on L4337 beat GC alone (MAE 0.155 vs 0.178 on ln rate, sign-flip p = 0.0017); Spearman +0.713, bias -0.025, 94% within +/-0.38. Valid only for GC 0.63-0.76. Seen lists +70. Not for medical use.
- **2027-01-01 — L4337 (E79/E91/E98/E102/E100): 4 of 6 on 79 new GC-rich genomes.** Codon-phase strength S predicts the `--draft` switch rate with GC held (partial rho +0.401, p = 0.0002); GC still drives rate (+0.510); selector v2 ran cleanly. Delta_median failed (+0.100, p = 0.19; slope CI includes 0); P2 passed only on its floor. Across four rounds the Delta effect shrinks with n, so E79 is weak. Seen lists +80. Not for medical use.
- **Documentation only (30 Dec 2026): `docs/gln_verification_pattern_note_20261230.md`** maps the `constantterm/gln` challenge/solution audit checklist onto our round protocol. No code change; gene finder remains v2.35; no round number used; record unchanged.
- **tools_dev/dcf_choose_genomes.py added (L4305, lead E90).** Reusable genome chooser so no future round picks organisms by name: pages the NCBI Datasets API for complete reference assemblies, filters on a measured GC band and length, drops seen genera and table-4 genera, keeps one per genus, sorts by accession and takes N. Deterministic from its arguments. `--resolve` also returns the sequence accession for efetch. Scoring band membership must still be recomputed from the fetched sequence. Not for medical use.
- **L4305 (E87/E82/E79/E77): genome selection moved off organism names.** Candidates now come from the NCBI Datasets API filtered on assembly level and reported GC, one per unseen genus, deterministic accession sort; no organism name appears in the harness. The GC-rich band filled **20 of 20** where L4301's hand-written list reached 6 — 509 unseen GC-rich genera were available. With a valid control band (rho(GC, rate) = +0.171), Delta_median still orders the switch rate at **+0.429** while rho(GC, Delta) = -0.362 inside the band, so the signal is not inherited from GC and **E79 reopens**. S stays uninformative below GC 0.5 (-0.215, n = 20) but reaches +0.508 above it. 3 of 5; P1 and P4 failed and stand. Not for medical use.
- **Unreleased (for v1.3.0): dcf_cryreader.py calls the chain type by the family rule (dcf-math L3809/L3829):** aromatic TrpD = cryptochrome-type chain, non-aromatic = photolyase-type; right for 2,527 of 2,564 PANTHER-classified proteins (98.6%) at any score. Adds `chain_type` to the result and flags disagreement with the nearest reference. Scores and tetrads unchanged.
- **v1.2.0 (17 November 2026): dcf_cryreader.py traceback vectorised (L3813, ~25x faster) and exact-tie rule aligned with the scan; identical on all 63 blind hits (L3785, L3797, L3805).**
- **v1.2.0: dcf_cryreader.py added (L3801).** Reads a protein's cryptochrome/photolyase family (six references: robin CRY4, fly 6-4, fly class II photolyase, zebrafish DASH, *Neurospora* CPD photolyase, diatom DASH), its four-tryptophan electron chain TrpA–D by traceback alignment to robin CRY4, and the aromatic-TrpD marker: blind 31 of 31 confident (score ≥ 900) cryptochrome/6-4 proteins aromatic (L3785 + L3797); weak hits broke it 3 times in 17. Method frozen in dcf-math L3777/L3781; reproduces all 21 L3797 hits exactly. Needs dcf_localalign.py, dcf_align.py and numpy. (see git for hash) Not for medical use.
- **dcf_nerve.py v3 (L3637).** Sodium loop also accepts T-W-K-G-W (the lysine with W in place of F/Y; priapulid channel, L3629). Development (L3633): exactly 1 changed call across every protein set seen; a looser rule ([FYW], any K/R) made 2 false calls and was rejected. Blind test on leech, *Dimorphilus* and rotifer (L3637): 6 of 7 passed; all 6 sodium calls align nearest a mouse Scn. The one miss is a sodium-channel fragment below the 1,500-aa cut. SHA-256 2e5c56fd.... Not for medical use.
- **dcf_redox.py added (L3277).** One-step energy-metal profile after the gene finder: iron 3-3-4 ferredoxin ladder (frozen L3237), C-x-x-C, copper CuA (L3257), zinc ribbon with ladder cysteines masked (L3273), zinc CCHC knuckle (descriptive), and the four-tier energy call (cuts 0.0045 | 0.023 | 0.060; blind record 14 of 16, Spearman 0.96, L3269/L3273). Reproduces the frozen scripts' numbers exactly on all 16 blind_20 genomes (0 mismatches). SHA-256 4aecee5c...a7d1. Not for medical use.
- **v2.32 released (L3229).** The v2.32b candidate passed its blind test on all 6 blind_18 genomes: mean exact-start gain +2.3, no genome lost starts, found/correct changes all < 0.5 (max +0.48). Released logic is identical to the tested candidate (byte-identical output checked on *Nautilia*); research hooks (env vars, dump) dropped. SHA-256 fa30258b...297c.
- **v2.32 candidate blind test (L3213):** exact starts +2.2 points on 13 blind chromosomes (T1 pass), no genome lost starts (T2 pass), but genes found fell by 0.5-0.6 points in 2 of 13 (T3 fail, limit 0.5). **Not released;** v2.31 stays the default until the found loss is understood (lead G-starts c).
- **dcf_secflag.py coding filter (L3197, Sec-3):** optional `--coding T` scores each candidate's read-through part by mean codon log-odds (in-frame vs out-of-frame codon use of the genome's own predicted genes) and keeps scores >= T. Development on blind_14/15 (10 genomes, 28 sites caught): AUC 0.87 (the SECIS hairpin filter reached 0.60-0.69); T = 0.05 kept 28/28 sites and cut candidates by about 55-75% in AT-rich genomes. Default output unchanged. Blind test pre-registered in L3197 (blind_16 + blind_17). SHA-256 46891b35...9388.
- **dcf_metals.py R-floor (L3189):** prints a warning when cysteine is below 0.4% of residues, because R divides by a tiny expected count there (*Leuconostoc*: R = 32 at 0.21% cysteine, L3181). Density and R values are unchanged; SHA-256 now 1850ab53…8ea3. Blind_16 (L3189) is graded with the frozen a640abc9… version, which gives the same numbers.
- **seen_names.txt (L3189):** organism-name list to check alongside `seen_accessions.txt`; *L. plantarum* NC_004567 (used in Note G set 5) added to the accession list.
- **dcf_secflag.py (L3161):** label-free selenocysteine candidate finder (upstream and downstream read-through through TGA). Development recall 45/69 (L3157); reliable only on AT-rich genomes (GC < 0.45). Blind test (L3165): recall 20/35 (57%) on AT-rich genomes (pass), but more than 100 candidates in 4 of 5 (fail); overall recall 34/52.
- **v2.31 (L3149): genome-size prior in genetic-code detection.** When the read-through test says table 11 and the ORF-length ratio says table 4, the ratio no longer overrides for genomes > 2.5 Mb (known table-4 bacteria are at most about 2.2 Mb). Fixes the blind miss on *Gluconobacter oxydans* (L3145). Blind test (L3153): 4 of 4 predictions passed on 6 new genomes; code called correctly in all 6 (blind code record 86 of 89).
- **dcf_metals.py (L3125):** label-free metal-use profile. CxxC (Fe-S) density separates methanogens from aerobes (L3117: 3.4x, p = 6e-5). The C2H2 zinc-finger counter is validated on 8 human proteins (8/8 within +-1 of literature counts; 267x over shuffled); C2H2 is rare in all 18 prokaryotes tested.
- **Blind set 8 (L3093), dcf_pylflag.py gene list:** in 4 new methylamine methanogens, all **21 of 21** pyrrolysine methyltransferases (annotated 'pseudo') were listed as TAG read-through candidates, with 9–20 candidates per genome. The genome-level excess would have flagged only 1 of 4. 3 of 3 predictions passed.
- **Blind set 7 (L3081), dcf_pylflag.py:** pyrrolysine methanogens were flagged (*M. mazei* 5.06, *M. burtonii* 3.72, *M. barkeri* 2.06); the bacterium *Desulfitobacterium hafniense* was missed (1.28); 4 of 4 non-users were not flagged (1.46–1.61). 3 of 4 predictions passed: the groups did not separate fully. Non-users sit at a baseline excess of about 1.5, not 1.
- **dcf_pylflag.py (L3073):** label-free stop read-through flag. In *M. acetivorans* it flags all 7 pyrrolysine methyltransferases (which RefSeq marks as pseudogenes), with 22 TAG joins in total and a TAG excess of 2.90. In 8 of 9 genomes without pyrrolysine the excess is below 2 (*S. pneumoniae* 2.04, from pseudogenes).
- **Fix (L3069), `dcf_grade.py` and `dcf_promoters.py`:** the GenBank reader dropped IUPAC ambiguity letters (R, Y, K, …), shifting every later coordinate in genomes that contain them (e.g. *Vibrio* NC_002505, *H. pylori* NC_000915). They are now kept as N. Grades (found / correct / exact start) were unaffected, because they use coordinates only. Promoter checks re-run on the four affected genomes kept their verdicts. The gene finder's own reader was always correct.
- **v2.30 (L3009/L3013):** learned start window widened from 20 to 30 nt, reaching archaeal promoter elements of leaderless genes (*Sulfolobus* 72.3 → 75.7%). Blind *S. epidermidis*: exact starts 91.2% (v2.29) → 92.0%, with no loss. Regression: mixed (−1.4 to +2.4 points in exact starts); codes, found and precision unchanged.
- **v2.29 (L3001):** learns each genome's start signal (upstream log-odds −20..−1 plus start-codon preferences) in two passes. Development exact starts: *Bacteroides* 52.4 → 70.2%, *E. coli* 79.4 → 85.4%, *Vibrio* 75.5 → 83.1%. 14-genome regression clean.
- **v2.28 (L2993):** the start search extends back to the previous in-frame stop. **Fixes a regression in v2.26–v2.27,** where starts were searched only downstream of the best-start trim (*E. coli* exact starts 81.4% in v2.24 → 63.0% → 79.4%). The 50%-overlap grader could not see this, so exact start is now reported by `dcf_grade.py`.
- **v2.27 (L2973):** best-start scoring for every genome, ORF minimum 240 nt. **Fixes a regression in v2.26:** code detection is restored to v2.25 (*Hodgkinia* had been miscalled as standard code).
- **v2.26 (L2969):** GC > 0.55 genomes are scored from the best start codon, minimum 180 nt. Held-out *Streptomyces* found 74.5 → 94.9%.
- **v2.25 (L2957):** tiny AT-rich genomes (< 300 kb, GC < 0.25) use the length ratio at a 1.45 cut for TGA = Trp.
- **v2.24 (L2921):** dispersed-repeat flag. **Fixes a strand bug** in the v2.22–v2.23 codon-phase strength line.
- **Labelling correction (L2973):** *M. genitalium* NC_000908 and *Deinococcus* NC_001263 had been used in development and were wrongly counted as unseen in blind set 2. Every new genome is now checked against `seen_accessions.txt`.

## v2.35 — 10 December 2026
- **`--draft` direction labels and `--draft-correct` (L4133 part B, blind 6 of 6).** Each frame switch is labelled "extra base" (codon shift +1) or "missing base" (+2): right on 94-98% of matched switches in three unseen genomes. `--draft-correct` edits the homopolymer at each switch and writes `*_draft_corrected.fasta`; at 1 error/kb genes found rose +5.3 (Tropheryma, GC 46%) and +5.4 points (Wolbachia, 35%) but FELL 6.6 points in GC-rich B. adolescentis (59%), as predicted; a warning is printed for GC > 0.5. Edits are unverified suggestions: check against reads.
- Gene calls unchanged from v2.34. The table-4 guard (L4133 part A) stays in `dev/` until its blind test runs.

## v2.34 — 10 December 2026
- **Genetic-code GC prior (L4125, blind 4 of 4).** If read-through says table 11 but the gene-length ratio says table 4, and the genome is > 0.5 Mb with GC > 45%, table 11 is kept and table 4 is barred in the GC-rich rescue. Fixes the L4113 failure (B. longum at 5 errors/kb called table 4). Blind: B. adolescentis at 5 errors/kb now code 11 (correct 82-83% vs 43-63% under v2.33); Tropheryma code 11 at every rate; Mycoplasma capricolum still table 4 at 0-1 errors/kb; byte-identical to v2.33 on all 27 runs where the guard did not fire.
- **`--draft` mode (L4129, blind 12 of 12).** Frameshift-aware Viterbi over the self-trained coding scores, frame switches cheap at homopolymers; writes `*_draft_frameshifts.txt`. At 1 error/kb on three unseen genomes: recall 0.33-0.47 (v2.33 reporter 0.018-0.023), precision 0.51-0.70. On finished genomes it reports 105-491 native switches per Mb (gene junctions, GC-rich model noise): use it on unpolished drafts. Table 11 only.
- **Known limit (L4125, ungraded observation):** a true table-4 genome (M. capricolum) is called table 11 at 5 errors/kb, in v2.33 and v2.34 alike.

## 27 Nov 2026 (rounds L4029-L4053)
- dcf_anchor.py (new): matched-gene loop-anchor test (Manuscript 3 machinery) with balance and effective-control diagnostics, --selftest/--selftest2/--selftest3. Self-test shows ~2x over-rejection on tail gene sets; calibrate on real data before use.
- tools_dev/dcf_visualmic.py: tremor mode (3-15 Hz); phone bundle 6.21 menu 38 in dcf-math.
- Long-read robustness (L4041): no loss at 1e-4 errors, -8 points at 1e-3, -33 at 5e-3; frameshift detector runs only on genomes >= 500 kb.
- v2.33 release candidate (dev/dcf_genefinder_v2.33dev_smallfs.py): frameshift scan from 100 kb (L4073: calibrated, 6/6 precise, ~4% recall on a 154 kb genome).
- dcf_visualmic: rolling mode uses a 31-frame median reference and can calibrate ROW_FRACTION from a known tone (L4065).
- v2.33 adopted (L4085-L4093 report): frameshift scan from 100 kb; gene calls byte-identical to v2.32 on NC_000932 and NC_005816.

## L4281 (26 December 2026)
- **L4281 (3 of 3)**: measured the `--draft` frame-switch false-positive floor on composition-matched synthetic
  sequence containing zero inserted switches. Floor is **0-2.3 per Mb** across GC 0.30-0.70, against the
  **105-491 per Mb** the v2.35 notes report for clean real genomes - a 50-200x gap. **Composition accounts for
  ~1% of the reported native-switch rate, so the "GC-rich model noise" attribution is wrong**, and a GC-indexed
  threshold for the L4141 successor is ruled out. Floor is a lower bound (synthetic phase S 3.6-8.6 vs 16-111).
  No genome downloaded; no accession consumed.
- **L4285 (3 of 4)**: `--draft` switches concentrate at gene junctions below ~GC 0.5 (7.53x at GC 0.286, 6.31x at
  0.427) and the effect is **stronger on the finder's own predicted boundaries than on annotation** (11.21x),
  so a mask is implementable; a +-25 bp mask covers ~7% of the genome and captures up to 81.5% of switches.
  **W3 failed at GC 0.675**: enrichment 2.40x, median distance 218 vs 227 bp, while the rate rises to 421/Mb -
  a second, larger, spatially unstructured population that is the L4141 GC-rich failure and that the mask will
  not fix. Three unseen genomes added to the seen lists. First round cleared by dcf_preflight.py.
- **L4289 (3 of 4)**: the GC-rich `--draft` excess is neither homopolymer opportunity nor the run's base. Run
  base is irrelevant within every genome (1.01-1.48x) and the highest-GC genome has half the run density of the
  lowest with 6.7x the switches/Mb; the per-run rate spans **13.4x** (1.38 to 18.55 per 1,000 runs). **V4 failed
  in the opposite direction: Spearman(phase S, per-run rate) = +0.964 against a predicted -0.5** - phase
  strength RISES with GC (27.1 to 117.0), so the "weaker coding signal" premise is wrong and no penalty change
  is proposed. Also found: the documented 105-491 per Mb understates the GC-rich case by ~50% (two genomes above
  700). Seven unseen genomes added; Arthrobacter -> Paenarthrobacter rename caught by content check.
- **L4293 (1 of 4)**: **E80 closed - GC is the variable and phase strength S is its proxy.** rho(GC, per-run
  rate) = +0.917 against rho(S, rate) = +0.650, and over pairs where S and GC rank oppositely the rate follows
  GC 7 times to S's 2. S is scrambled below GC 0.5 (all four AT-rich genomes are reduced intracellular ones).
  **E78's GC hinge stands.** **U1 failed and E79 is reopened**: Delta_median went from rho = +0.000 in
  development (n=7) to **+0.517** here (n=9) - pre-registering my own negative is what caught it. Delta still
  cannot be claimed as mechanism. Also: the documented 105-491 per Mb is wrong at **both** ends - observed range
  across 19 genomes is ~59-841 (Ehrlichia 58.8, Cellulomonas 840.8). Third genus rename caught by content check
  (Methylobacterium -> Methylorubrum). Nine unseen genomes added; three dropped, not swapped.
- **L4297 (0 of 4, failure stands)**: two-band test of E82/E83 never ran. 8 of 28 esearch calls failed and 6
  records were unusable, leaving bands of 6 and 8 against the n >= 10 floor set by the E84 rule one hour
  earlier, so all four predictions failed unscored. **The gate fired on the first round that used it.** No
  correlation from the 14 survivors is reported, not even as development. Re-run as L4301 with a retrying
  fetcher and 20 organisms per band; P1-P4 and all thresholds copied verbatim and not retuned.
- **L4301 (1 of 4)**: **E83 answered - phase strength S is uninformative below GC 0.5**: rho(S, per-run rate) =
  **-0.066** across 13 AT-rich genomes, with rho(GC, rate) = +0.044 inside the same band, so neither orders the
  rate there. S ranges 27.7-49.9 while the rate stays 1.13-2.79 for 12 of 13. The degradation explanation is
  refuted - the band spans free-living, host-associated and intracellular species alike. **The GC-rich band
  failed to fill a second time (6 of 20), now from genome selection rather than transient failures** - the
  retry fix worked, no esearch call failed - so **E82 remains untested after two attempts**. Narrow-band
  flatness (1.71x and 2.5x against ~22x across the full range) noted as development only, not scored.

## 2026-12-31 — L4329 (diagnostic round, no version change)
- New `tools_dev/dcf_select.py`: the E87 measured-property genome selector as a reusable library (lead E90).
- L4329 scored 4 of 6: Δ orders the switch rate after GC control on a fresh GC-rich set (partial ρ = +0.576), but the rate is not proportional to Δ (slope 0.26) and there is no Δ effect at low GC. Gene finder stays v2.35.

## 2027-01-01 — L4333 (diagnostic round, no version change)
- L4333 scored 1 of 7 on 70 unseen genomes (28 mid-GC and 39 GC-rich scored). E79 (Δ orders the switch rate after GC control) failed its third GC-rich replication (partial ρ = +0.069). E91 (S) showed nothing beyond GC, and the E98 slope was negative. Both control bands failed (ρ(GC, rate) 0.819 mid, 0.503 GC-rich). Only the selector fill check passed.
- Three MID genomes (NC_010337, NC_004337, NC_007712) had been seen before: the selector checks genus names, not accessions, and missed "Heliobacterium (Heliomicrobium)". Excluding them (development, not graded) changes no verdict. Fix proposed as lead E100.
- The L4329 report's leads were relabelled E92 to E98 and E93 to E99 to avoid a collision with dcf-math; an erratum was added.
