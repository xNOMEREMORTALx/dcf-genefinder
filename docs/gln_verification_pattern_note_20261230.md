# What the `constantterm/gln` verification pattern suggests for the gene finder
### Gary NOMEREMORTAL Mason · 30 December 2026 · documentation only: **no code change, gene finder stays v2.35, no round, record unchanged**

The Lean repository `constantterm/gln` (29 headline theorems) is verified by a *challenge/solution* split: a statement file with placeholder proofs, a solution module, published SHA-256 hashes, several independent kernels, and a public audit of whether the statements mean what their names say. Its audit issues turn the second question into a checklist. Mapped to our round protocol:

| gln audit check | gene-finder equivalent (already in the protocol unless marked NEW) |
|---|---|
| statement fixed and hashed before the proofs are run | PREREGISTERED_L####_*.txt hashed in LEDGER.md before any data is downloaded |
| separate checker for the solution | separate grader script, run only after raw output is committed to `rounds_out/` |
| no hidden axioms or placeholders | no regex gene sets: frozen explicit name lists in `genesets/` (GRINA lesson, L4117) |
| definitions not vacuous, structures not empty | quality gates that void a round when a band or set is under its size floor (E84) |
| bridge to the standard definition | **NEW (suggestion):** when a prediction uses a derived quantity (e.g. GC band, window length), name the standard definition it reduces to in the pre-registration |
| "kernel-valid ≠ means what its name says" | a passed prediction shows the pre-registered rule held, not that the biological reading is right; keep "passed" and "interpreted" in separate columns |
| independent re-check by others | **NEW (suggestion):** publish the grader and raw outputs so a second implementation can re-score |

Nothing in the gln repository concerns genomes. This note records a discipline only; the Lean checks of DCF number-theory facts live in `dcf-math/lean/`.
