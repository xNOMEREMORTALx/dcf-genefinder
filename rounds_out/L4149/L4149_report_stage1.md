# L4149 stage 1: real R10.4.1 long-read-only E. coli assemblies (depths 100 and 90)

**Author:** Gary NOMEREMORTAL Mason · written 18 December 2026 · not for medical use
**Status:** partial. 48 of 216 pairs run (depths 100 and 90). Depths 80 to 20 are not run. Results below stand as stated.

## What was run
- Pre-registration `PREREGISTERED_L4149_ecoli_isolates_real_nanopore.txt` (frozen 14 Dec). Execution note and driver hashed into `LEDGER.md` and pushed (`567c505`) before any assembly was aligned.
- Data: figshare 10.6084/m9.figshare.25472167.v1, `assemblies.tar.gz`, md5 `a21857ea...b12504` matched on arrival. All 12 reference md5 prefixes match the frozen list.
- References: Unicycler/Polypolish hybrids turned into GenBank by the frozen `dcf_fa2gb_L4149.py` (gene finder v2.35 calls, 3,975 to 4,524 CDS each).
- Assemblies: `ecoli_flye_medaka/<depth>/<isolate>_BSA_<pos|neg>.fasta`. Raw outputs and a content manifest (md5, length, contigs, GC) are in `rounds_out/L4149/`, committed (`5ec3030`) before grading.
- Harness and grader: frozen `dcf_realont_L4145.py` and `dcf_grade_L4145.py`, unchanged.
- Run error on my side: the first launch was piped through `head` and stopped after two pairs. Those two finished files are kept; the unfinished one was deleted and re-run. No scoring logic was touched.

## Result (grader output, `L4149_grade_stage1.txt`)
**TOTAL 54 of 64** predictions passed, on 16 assemblies (all class A, 10 or fewer indels per Mb). **32 of 48 pairs are void.**

| Rule | Passed | Detail |
|---|---|---|
| R1 genes found within 1.0 point of reference | 16 of 16 | differences from -0.09 to +0.00 points |
| R2 genetic code 11 on assembly and reference | 16 of 16 | |
| R3 `--draft` precision below 0.10 | 16 of 16 | precision 0.000 to 0.012 |
| R4 `--draft-correct` costs at most 2 points | **6 of 16** | median cost -3.26 points; worst -5.50 |

R4 failures (all with only 0.2 to 3.2 indels per Mb): A_10 pos -3.65; B1_58 neg -5.45 and pos -5.50; D_362 neg and pos -3.24; D_5150 neg -3.36 / -3.32 and pos -3.40 / -3.27. The 6 passes are B1_2599 (-1.66, -1.71) and C_23 (-1.94, both variants, both depths), which pass narrowly.

## Void pairs (frozen rule: longest contig must align with coverage 0.95 or more)
- **B2_646:** assemblies are a single contig of 8,020 bp (pos) and 6,076 bp (neg) against a 5.2 Mb reference. No alignment. The long-read-only assembly failed for this isolate (checked directly).
- **B2_131:** more than 100 contigs each, longest about 170 kb; coverage 0.014 to 0.028 (checked directly).
- **A_48:** coverage 0.015 (not inspected beyond the coverage figure).
- **E_8318, F_624, G_117, B1_58 pos, B1_2599 pos, A_10 neg, D_362 (depth 90):** coverage 0.25 to 0.89. From the coverage alone these look like split or partly assembled chromosomes, but I did not inspect their contig lists.
- Isolates never graded at these two depths: A_48, B2_131, B2_646, E_8318, F_624, G_117. Graded: A_10, B1_2599, B1_58, C_23, D_362 (depth 100 only), D_5150.

## How to read it
- R1, R2 and R3 hold. When an assembly is complete enough to grade, the finder keeps its gene calls (within 0.1 point) and uses code 11.
- R3 passing is close to trivial: assemblies have about 1 indel per Mb against about 180 native switches per Mb, so `--draft` precision is near zero.
- **R4 fails more often than it passes.** `--draft-correct` lowers genes found by 3 to 5 points on 4 of the 6 graded isolates, even at under 1 indel per Mb. This matches the 13 Dec diagnosis (wrong-run edits and native switches, development, not graded). The README wording on `--draft-correct` for real data should say so.
- The 16 graded assemblies are not independent. Depth 100 and 90 give near-identical results for an isolate, and pos/neg are the same library with and without BSA. The effective sample is 6 isolates.
- The coverage gate uses the single longest contig. Multi-contig but near-complete assemblies are voided by it. That is the frozen rule, and it also limits what this round can say.

## Summary
Stage 1 of L4149 ran 48 of 216 pairs: 16 graded (54 of 64 predictions passed, R1 to R3 perfect, R4 6 of 16) and 32 void because the long-read-only assemblies are missing, fragmented or split. The result that matters is R4: `--draft-correct` costs about 3 points of genes found on most real assemblies, at under 1 indel per Mb.

## Potential leads for future research
- **[L4149 stages 2+]** Run depths 80 to 20 (168 pairs, about 2.7 CPU-minutes each, about 5 hours on two cores) with `python3 -I tools_dev/dcf_run_L4149.py REFGB ASM OUT WORK <depth>`, then grade all outputs together. Needs a session that can run for hours.
- **[L4157 multi-contig harness]** Development first: align all contigs of an assembly, not the longest only, so near-complete assemblies are not voided. Pre-register before using it on anything graded.
- **[R4 README wording]** State that `--draft-correct` lowers genes found on real R10.4.1 assemblies. Decide whether to switch it off by default after the full 216.
- **[L4145 real-data run]** NCBI efetch and figshare work from this workspace now (tested 18 Dec: NC_004431.1 downloaded, 5.3 MB). The L4145 references (AE014075, CP000647, NC_002952) can be fetched and verified by length and CDS count.
- **[Record reconcile]** Add L4149 to the README record only when it is complete, or as an explicit "stage 1 only" line. L4153 (3 of 3) is also not yet in the README record line.
- **[Why B2_646 failed]** Check the read depth for that isolate in the paper's supplement. It may explain the 6 to 8 kb assemblies.
