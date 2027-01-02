# L4345: a frozen GC + S model predicts the switch rate in 70 new genomes

**Gary NOMEREMORTAL Mason** · Digital Cosmos Framework · 1 January 2027

**Result: 5 of 5 passed.** Frozen and hashed in LEDGER.md (freeze commit dd54d93). The raw output was committed in 487d05b before grading. The quality gate (at least 40 scored) passed with 69. No genome was dropped. Not for medical use.

## What was tested

- **Question (lead E103).** Does a model frozen from the 79 L4337 genomes predict each new genome's `--draft` switch rate (switches per 1,000 homopolymer runs) better than GC alone?
- **Frozen models** (fitted on L4337 only, GC 0.63–0.76):
  - GC + ln S: ln(rate) = −0.1542 + 0.5476·GC + 0.5655·ln(S)
  - GC only: ln(rate) = 0.1362 + 3.8896·GC
- **Data.** 70 complete reference genomes, one per unseen genus, chosen by `dcf_select_v2.py` from the NCBI Datasets API (reported GC 63–76%, accession sort). No accession or genus had been seen. *Sutterella megalosphaeroides* measured GC 0.628 and was reported but not scored, leaving 69.
- **Method.** Rates and S come from the frozen `analyse()` in `dcf_bands_L4305.py`. Errors are on the ln(rate) scale. P1 uses a paired sign-flip test on the absolute errors.

## Results

| | prediction | result | verdict |
|---|---|---|---|
| P1 | GC + ln S MAE below GC-only MAE, one-sided p < 0.05 | 0.155 vs 0.178, p = 0.0017 | PASS |
| P2 | Spearman(predicted, observed) ≥ 0.45 | +0.713 | PASS |
| P3 | MAE ≤ 0.21 | 0.155 | PASS |
| P4 | \|mean bias\| ≤ 0.10 | −0.025 | PASS |
| P5 | ≥ 85% of genomes within ±0.38 | 94.2% | PASS |

- **Expectation.** I expected about 3.5 of 5, giving P1 55%, P2 65% and P3–P5 75% each.
- **Other numbers from the grader (not graded).**
  - Plain ρ(GC, rate) = +0.613 and ρ(S, rate) = +0.713.
  - Median absolute error is 0.146 for GC + ln S and 0.153 for GC only.
  - The S model had the smaller error in 46 of the 69 genomes.

**Largest misses (ln scale).** All four are between GC 0.64 and 0.67, the low end of the band.

| genome | GC | S | rate | error, S model | error, GC only |
|---|---|---|---|---|---|
| *Solilutibacter oculi* | 0.671 | 88.5 | 26.8 | +0.54 | +0.54 |
| *Pacificitalea manganoxidans* | 0.650 | 66.5 | 8.1 | −0.49 | −0.57 |
| *Salinibacter ruber* | 0.659 | 90.1 | 9.7 | −0.48 | −0.43 |
| *Pseudooceanicola algae* | 0.640 | 68.1 | 8.8 | −0.41 | −0.45 |

## What it means

- **E103 holds.** This is the first test of a fixed model, with no refitting, on genomes it never saw. Adding S cut the error by about 13% compared with GC alone, and the gain is significant (p = 0.002).
- **The result fits the earlier rounds.** In development transfer the S model beat GC alone on L4305 and L4329 but not on L4333. On this blind set S again ordered rates better than GC did (+0.71 against +0.61).
- **In plain terms**, a GC-rich genome with strong codon phase shows more `--draft` switches than its GC alone predicts. The model predicts within about ±16% (exp 0.155) for a typical genome.
- **Limits.**
  - The model covers only GC 0.63–0.76 and S from 58 to 139.
  - L4305 suggested that S carries no information below GC 0.5 (E104 is still open).
  - The switch rate measures how the gene finder behaves on a genome. It is not a biological claim about the organism.

## Seen lists

`seen_names.txt` gained 70 names (now 570) and `seen_accessions.txt` gained 70 bare accessions (now 555).

## Files

- `preregistrations/PREREGISTERED_L4345_E103_model.txt`
- `tools_dev/dcf_model_L4345.py` (harness) and `tools_dev/dcf_grade_L4345.py` (grader)
- `rounds_out/L4345_tool_output.txt`, `L4345_selection.json`, `L4345_log.txt`, `L4345_grade_output.txt`

## Summary

The GC + ln S model, frozen on L4337, predicted the switch rate of 69 new GC-rich genomes. It passed all five pre-registered tests: the error is 0.155 against 0.178 for GC alone (p = 0.0017), ρ = +0.71, bias −0.03 and 94% within the tolerance. E103 is supported inside its band.

## Potential leads for future research

- **[E104 S below GC 0.5]:** a blind round on 60 or more AT-rich and mid-GC genomes. It asks whether the same model, or S at all, predicts rate there. L4305 said no (n = 20).
- **[E106 low-edge misses]:** the four largest misses are all at GC 0.64–0.67. Test whether error variance is higher below GC 0.67 with a blind split in the next GC-rich round.
- **[E107 refit on pooled L4337 + L4345]:** fit on 148 genomes, freeze, and test on a fresh set. Also ask whether a GC × ln S term is needed.
- **[E108 warning in the finder]:** if E104 also passes, `--draft` could print an expected switch rate for the genome. That would let users spot unusual genomes. It stays in dev/ until a blind round tests it.
- **[E79 retire]:** Δ_median is not needed once S is in the model. Move it to the retirement register.
