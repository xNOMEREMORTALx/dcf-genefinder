# Why --draft-correct hurts GC-rich drafts - development only (not graded), 13 Dec 2026 - Gary NOMEREMORTAL Mason
Data: L4141 drafts (seen), seed 4041, 1 error/kb, penalties -10/-20.
1. Switch classes by homopolymer length: in 3-runs, 49% of switches are native in Anaeromyxobacter (75% GC), 38% in Chelativorans,
   25% in Meiothermus; in runs >= 4, 10-18% native. Direction labels stay 93-97% right.
2. Wrong site: of switches matched to a true indel, the edited run is NOT the run holding the error in 42% (H1), 45% (H2), 51% (H3).
   GC-rich genomes are dense in GGG/CCC runs, and the switch position is only within 3 nt of the error 51% of the time.
   Picking the longest run within +-10 nt lifts the hit rate by ~6 points; picking by coding score of the edited window by ~2-4.
3. Oracle: fixing a random half of the TRUE indels exactly gives +3.3 points (Meiothermus), so the grading method is sound; the
   losses come from edits at the wrong run (a second error) and edits at native switches.
4. Filter runs >= 4 only: worse (-12.3, Anaeromyxobacter); runs >= 5 only: neutral (+0.1 to +0.2, few edits).
Caveat: the L4041 error model places indels uniformly over runs >= 3, so short GC runs are as error-prone as long ones. Real R10.4.1
errors concentrate in long homopolymers, which would make site choice far easier. L4145 (real assemblies) decides whether this
limit matters in practice.
