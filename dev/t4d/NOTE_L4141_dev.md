# Development note (not graded), 11 Dec 2026 - Gary NOMEREMORTAL Mason
Two ideas for calling table 4 in drafts with 5 errors/kb, both checked on data already scored (L4137):
1. Error-aware cut (TGA lower bound >= +0.03 in AT-rich genomes > 0.5 Mb): would catch 9/12 corrected Mycoplasma drafts, but the
   clean Ehrlichia ruminantium genome (table 11) already has a lower bound of +0.022. Margin of safety ~0.008: rejected as unsafe.
2. --draft correction with table-4 stops: raises Mycoplasma margins a little (lower bounds +0.020..+0.079) but also raises table-11
   controls (E. ruminantium up to +0.028, R. typhi +0.019). No separation gained: rejected.
Conclusion: at 5 errors/kb the TGA read-through signal of table-4 and AT-rich table-11 genomes overlaps. Documented limit:
for raw drafts of Mycoplasma-like genomes, polish first or pass --table 4. At <= 1 error/kb every table-4 call was right (L4137 Q2 16/16).
