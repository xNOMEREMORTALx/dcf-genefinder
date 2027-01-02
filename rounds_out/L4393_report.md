# L4393-G: planctomycetes switch about half as often as GC and S predict

**Gary NOMEREMORTAL Mason** · Digital Cosmos Framework · 2 January 2027

*Recorded as **L4393-G**: dcf-math used L4393 for a different round the same day (see the collision note in LEDGER.md).*

**Result: 4 of 4 passed.** Frozen and hashed in LEDGER.md (freeze commit a68aad6). The raw output was committed in e08308b before grading. Both quality gates passed (17 planctomycetes, gate 10; 30 controls, gate 20). No genome was dropped or left unscored. Not for medical use.

## What was tested

- **Lead E110b**, the correctly specified version of the planctomycete test that L4389-G left void.
- **Control model** (frozen; fitted on 331 seen non-planctomycete genomes, measured GC 0.45–0.76): ln(rate) = −3.101 + 5.7422·GC + 0.4348·ln S, where rate is `--draft` switches per 1,000 homopolymer runs.
- **Data** (selector v3, seeded random genus order, seed 4393):
  - every one of the **17** unseen Planctomycetota genera with a complete reference genome (reported GC 40–76%);
  - **30** blind controls: unseen bacteria at reported GC 50–70%, with all planctomycete genera excluded.
- Both groups were scored on the same window (measured GC 0.45–0.76).

## Results

| | prediction | result | verdict |
|---|---|---|---|
| P1 | planctomycete mean residual < −0.25 | **−0.718** | PASS |
| P2 | at least 75% of planctomycetes below the model | **17 of 17 (100%)** | PASS |
| P3 | planctomycetes below blind controls by > 0.25, p < 0.05 | −0.701, p < 0.0001 | PASS |
| P4 | blind controls calibrated, \|mean\| ≤ 0.15 | −0.017 | PASS |

- **Expectation.** I expected about 2.6 of 4.
- **Size of the effect.** A residual of −0.70 on the ln scale means planctomycetes have about **half** (exp −0.70 ≈ 0.50) the switch rate of other bacteria with the same GC and S. The GC-only control gives the same picture (−0.79 vs −0.03).

## Development checks after grading (not graded)

| group (medians) | GC | S | rate | switches/Mb | homopolymer runs/Mb | A/T-run rate | G/C-run rate | CDS per Mb | genome size |
|---|---|---|---|---|---|---|---|---|---|
| planctomycetes (17) | 0.551 | 39.2 | 2.02 | 95 | 45,646 | 2.00 | 2.27 | **762** | 7.0 Mb |
| controls (30) | 0.615 | 62.8 | 9.38 | 403 | 44,498 | 7.92 | 9.82 | **932** | 3.9 Mb |

- **Not a homopolymer effect.** Run density is the same in both groups, and switches are lower on A/T runs and on G/C runs alike.
- **Coding density absorbs part of it.** Planctomycete genomes are large and less gene-dense. Adding ln(CDS per Mb) to a model fitted on all seen non-planctomycetes shrinks the residual of the 58 planctomycetes now seen from −0.63 to −0.25, and lowers the control spread from 0.270 to 0.244. This is a post-hoc finding and needs its own blind test.

## What it means

- **E110 holds blind.** The L4385 observation, made after grading, is confirmed on fresh genomes with a design that was checked in advance: all 17 new planctomycetes switch less than predicted, by about a factor of two. Counting the 41 seen earlier, 57 of 58 planctomycetes fall below models fitted on other bacteria.
- **The likely reason is gene density, not the DNA runs themselves.** That is a reading to test, not a result.
- **In practice**, a planctomycete run through `--draft` will show roughly half the switches a GC-based expectation suggests. This describes how the gene finder behaves on these genomes. It is not a biological claim about the organisms.

## Seen lists

`seen_names.txt` and `seen_accessions.txt` gained 47 entries each. Only a handful of Planctomycetota genera with complete reference genomes now remain unseen.

## Files

- `preregistrations/PREREGISTERED_L4393_E110b_planct.txt`
- `tools_dev/dcf_model_L4393.py` (harness) and `tools_dev/dcf_grade_L4393.py` (grader)
- `rounds_out/L4393_tool_output.txt`, `L4393_selection.json`, `L4393_log.txt`, `L4393_grade_output.txt`

## Summary

Every one of 17 unseen planctomycetes showed fewer `--draft` switches than a frozen control model predicts (mean residual −0.72, about half the expected rate), and they sat 0.70 below 30 blind controls drawn at the same time (p < 0.0001). The controls were calibrated (−0.02). 4 of 4 passed. After grading, lower gene density explains roughly 60% of the offset, which is the next thing to test.

## Potential leads for future research

- **[E111 coding-density term]** Freeze a GC + ln S + ln(CDS per Mb) model fitted on seen non-planctomycetes, and test blind whether it (a) beats GC + ln S on fresh bacteria and (b) cuts the planctomycete offset below −0.3.
- **[E112 other low-density lineages]** If gene density is the cause, other large, gene-sparse genomes (for example Streptomyces-sized or myxobacterial genomes) should show an offset too. Pick the lineages from genome statistics, not names, before any run.
- **[E108 warning]** A `--draft` note could now report the expected switch rate with a lineage caveat. It stays in dev/ until E111 is tested.
