# The kappa-module paper (draft)

`main.tex` writes up what `kappa_module/` proves and what it only checks. Companion to `paper/`.

**Status (2026-12-27).** First complete draft. Author TBD. The proofs come from the notes below, each refereed once by an AI agent. The draft itself was refereed once by an AI agent ([`review/REFEREE_REPORT.md`](review/REFEREE_REPORT.md)) and repaired; the repairs were not re-refereed. No human expert has checked it. Conjecture K and positivity for all n are open.

Build: `latexmk -pdf main.tex` (build files and the PDF are not committed).

| section | content | source notes in `kappa_module/` |
|---|---|---|
| 1 | question, conjecture, results, what is not proved | `STATUS.md` |
| 2 | the module, finiteness, refined pole sum | `PROOF.md`, `STATUS.md` §1 |
| 3 | range theorem, n <= 3N+3 | `PROOF.md`, `PROOF_RANGE.md`; Lemma 1 of `PROOF_P2.md` |
| 4 | nu = N, N+1, N+2, every n | `PROOF_P2.md` |
| 5 | coinvariants (one theorem for the old Theorems B, B', B'') | `PROOF_ALLP.md`, `PROOF_HOOK.md`, `PROOF_ONEREL.md` |
| 6 | Theorem C | `PROOF_HOOK.md` |
| 7 | Theorem D | `PROOF_ONEREL.md` |
| 8 | one bundle per excess; strata | `BUNDLE.md`, `STRATA.md` |
| 9 | super-Yang-Mills algebra, N=4, evidence, open problems | `SYM.md`, `GRADED.md`, `STATUS.md` §4 |

**New in the draft, not in the notes** (covered by the review of the draft only):
- Section 3: the family count gives the upper bound for every N. The range theorem no longer needs the rational computation at N <= 5/2.
- Section 3: shorter proof of the slot-function lemma, with Laurent polynomials in sqrt(1+4s).
- Section 2: direct proof of normality for the arc spaces.
- Section 5: one theorem with general exponents.
- Section 8: ch H_n = A_n for n <= 12, computer-assisted. The six classes at n = 12 outside excess <= 6 were computed with two programs.

**Checks** (`checks/`, about 1 min together):
- `slot_functions.py`: the lemma of section 3 and the exceptional families, exact.
- `formulas.py`, then `compare_formulas.py`: the printed formulas of Theorems C and D and of T_g, coded from the text, against the pole sum for n <= 12. 0 mismatches.
- `level12_cells.py j` (j = 0..5): the six classes above.
- `level13_14.txt`: rerun of the referee's code (`review/scripts/`), module against pole sum in every class at n = 13, 14, mod a prime. 0 mismatches.

**To do:** exact place in Stanley's paper for the major-index statement; title and author of the companion paper; archived version of the code.
