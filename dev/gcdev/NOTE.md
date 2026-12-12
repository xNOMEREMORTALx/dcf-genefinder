# GC-rich --draft noise, development only (not graded), 11 Dec 2026 - Gary NOMEREMORTAL Mason
B. longum (L4113 development genome, GC 60%), switch penalties (homopolymer / other):
- switch detection at 1 error/kb: -6/-16 precision 0.59 recall 0.49 native 411/Mb; -10/-20 0.75/0.39/121; -12/-24 0.79/0.34/82.
- correction at 1 error/kb (seed 4041): genes found 84.6 raw -> 84.2 (-10/-20) or 84.0 (-12/-24); v2.35 (-6/-16) had -3.8. Neutral, not a gain.
- correction at 5 errors/kb: found 64.8 -> 57.9 (-10/-20) or 62.2 (-6/-16), but correct calls 54% -> 84% / 80%.
Reading: stronger penalties stop the damage in GC-rich genomes but give no net gain at 1 error/kb (little room: raw loss is only ~7 points);
at 5 errors/kb correction trades found for precision. Candidate rule for a future blind test: GC > 0.5 -> penalties -10/-20.
