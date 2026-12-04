# paper/ — preprint draft

Draft write-up of the partial result on Bars' minimal cumulative III.B scheme: a closed-form virtual SO(10) uplift $A_n$, restriction proved at every level, positivity verified for $n\le80$, and the reduction of all-$n$ positivity to two edge series.

Files:
- `main.tex`: the paper (article class, amsmath/amsthm). The author line is a placeholder.
- `refs.bib`: bibliography. It contains only works recorded in the repository, with the data recorded there (titles, arXiv IDs, INSPIRE IDs). Most entries give surnames only, and journal data are marked TODO.
- `README.md`: this file.

## Build

```bash
cd paper && latexmk -pdf main.tex
```

This runs pdflatex and bibtex as needed. The current draft compiles with no errors, no undefined references and no overfull boxes; it is 31 pages including the table of contents and the appendices. To clean up: `latexmk -C`.

## What each section draws on

| section | content | repository sources |
|---|---|---|
| 1 Introduction | scheme, main results, open problem | `STATUS.md`, `pole_sum/SUMMARY.md` §1, `LITERATURE_SEARCH.md` (A1–A3, B1–B2), `so10_uplift/STATUS.md`, `uplift_structure/STATUS.md` S5, S12 |
| 2 Setup | light-cone characters, $r^9_n$, parabolic extraction, branching, kernel $(\delta)$ | `pole_sum/PROOF_A_B.md` §1, `uplift_structure/STATUS.md` S4, S15, `pole_sum/PROOF_Z.md` §2 |
| 3 The uplift | $\mathcal S_k$, heads, truncation, Regge induction, `scs` | `pole_sum/SUMMARY.md` §1, `pole_sum/STATUS.md` (Results), `pole_sum/review/REVIEW.md` §1.1 (L10), `uplift_structure/STATUS.md` S15, S17 |
| 4 Restriction theorem | Theorem A, Cor. A1, Lemma R, Lemma B, Theorem Z (Z1–Z3, Lemma 7.0, Cor. 7.0, Prop. 7.1, $(\Sigma_Z)$, Theorem 7.3), $(\Pi'_j)$, assembly | `pole_sum/PROOF_A_B.md` §2–§4.6, `pole_sum/PROOF_Z.md` §1–§8 |
| 5 Structure of $A_n$ | Prop. 1, Prop. 2, Lemma 3, Cor. 4, Prop. 5, GL(2) swap, Corollary D with full proof | `pole_sum/positivity_proof/PROOF_POS.md` §1–3, §7.1, §7.2a; `pole_sum/complex/NOTE.md` §4(b) |
| 6 Computation | P80, tight series and the CRT caveat with the 4th-prime check, $r^9_n$ vs GMSZ, growth fit, data availability | `pole_sum/data_run/STATUS.md`, `pole_sum/positivity_scan/STATUS.md`, `pole_sum/SUMMARY.md` §3, `audit_followup/hygiene/STATUS.md`, `audit_followup/hygiene/results/tight_spinor_n160_4th_prime.txt` |
| 7 Reduction | (H) ⇒ (E) ⇒ (Edge), equivalence map, Regge tails, Bott rule | `pole_sum/SUMMARY.md` §1, §3, §5; `pole_sum/review/REVIEW.md` §2.1–2.3 |
| 8 No-go catalogue | items 1–7 of SUMMARY §4 (torus_z1 scope as corrected on 2026-12-04), plus the constructive and χ-screen results | `pole_sum/SUMMARY.md` §4, `pole_sum/qstar_filter/review/MINI_REVIEW.md` §3, `constructive/STATUS.md`, `constructive/chi_screen/STATUS.md` and `NOTE.md` §6 |
| 9 Physical remarks | one-sided target, $N_L\ne N_R$, O(10) parity, III.C | `PHYSICS.md` |
| 10 Open problems | | `pole_sum/SUMMARY.md` §6, `STATUS.md` "Open / next" |
| App. A | factor-by-factor proofs (Lemma R, Lemma Z1, Lemma 7.0), analytic continuation in Theorem 7.3 | `PROOF_A_B.md` §2.3, `PROOF_Z.md` §3, §7.0, §7.3 |
| App. B | table of claims, scripts and result files | the check sections of the proof files; `pole_sum/SUMMARY.md` §2–3 |

## Editorial choices (claims weakened, reorganised or left out)

- **Positivity to $n=80$** is stated as a *verified* theorem (exact computation), never as proved. The two tight series ($n\le160$, $n\le130$) are verified too.
- **The reformulation statement** (every reformulation is equivalent at the edge classes or strictly stronger) is labelled *argument*. It summarises the equivalence table and is not a theorem about all possible reformulations.
- **Growth** is an *observation* (a fit). The best-fit exponent 22.5 is not presented as a law.
- **Standard input 2.1 (SO(9) covariance).** The repository defines $r^9_n$ by $[q^n]cP=256\otimes r^9_n$ and takes its SO(9) covariance for granted. The last step of the restriction proof (equal dominant multiplicities imply equal characters) needs it, so the paper states it explicitly as input, with a citation TODO.
- **The assembly of the restriction proof (§4.5)** is written as a direct comparison of $z^j$ coefficients rather than as the "partial fractions in three parts" of `PROOF_A_B.md` §4.2. The content is the same: Lemma B with Lemma R, the restricted Theorem Z, then $(\Pi_j)$. The uplift-side generating function (eq. (45)) was re-derived while writing and agrees with `PROOF_A_B.md` §4.6 item 5.
- **The kernel $(\delta)$ (Prop. 2.4)** is given as a proof sketch with a pointer to `uplift_structure/STATUS.md` S4, where the full argument is.
- **Left out or only mentioned:** the $Q^*$-refined Theorem Z (a proof sketch in the repository; it appears only as a parenthetical remark in no-go item 6); the BBMS graded lift (`bbms_lift/`); the regge-monotonicity theorems S18/S19 and half (a)/(b) (one item in the open problems); the Fl Cousin and $m=2$ concentration evidence (only in the equivalence table); the (S′) data beyond what no-go item 2 needs; the Bourget–Troost telescope; the Euler-triplet literature.
- **Citations missing from the repository** are marked TODO in the text and not invented: standard references for Kostant's theorem / parabolic BGG and for Gelfand–Tsetlin branching; Huang–Pandžić (named in `pole_sum/SUMMARY.md` §6 without a reference); a preferred citation for SO(9) covariance of the light-cone spectrum; journal data for most entries.
- **No names or emails** appear in the files. The acknowledgements are a TODO.

## Issues found

*Orchestrator, 2026-12-04: items 1–4 and 6–9 are now fixed or annotated in the source files. Item 5 was already resolved in commit 3347259 (`pole_sum/data_run/STATUS.md` carries the same-day update). Item 10 is open, for the referee review.*

Inconsistencies between repository documents, noticed while writing. None was resolved in the source files (this session edits only `paper/`); the paper follows the most recent proved or verified statement in each case.

1. `pole_sum/SUMMARY.md` §4 item 2 ends "For $2N\ge1$ this holds modulo Cor. D's sketch". §2 of the same file reports Corollary D as **proved for every $N\ge0$** (`PROOF_POS.md` §7.2a). The caveat is stale.
2. `pole_sum/SUMMARY.md` §7 item 7 says Corollary D "is reported above as a proof sketch". §2 now reports it as proved. The item needs a "superseded 2026-12-04" note.
3. `pole_sum/PROOF_Z.md` §6, remark of 2026-12-02, still says "$Q^*$ fails one-degree concentration (85/109 conditions)". `pole_sum/SUMMARY.md` §4 item 6 and §5 (correction of 2026-12-04) say this was a $K_8$-proxy result and that $Q^*$ passes the honest $E_1$ condition.
4. `pole_sum/positivity_proof/PROOF_POS.md` §7.2 (the Corollary D bullet) still says the sketch "needs $2N\ge1$ for convergence". Only the following sentence is struck through. §7.2a proves the case $N=0$ (Step 2′).
5. `pole_sum/data_run/STATUS.md` (line 225, the audit-hygiene note) still says that for $143\le n\le160$ "there is no independent fourth-prime check". This is superseded by commit 3347259 (`audit_followup/hygiene/results/tight_spinor_n160_4th_prime.txt`: 160/160 levels, the 4-prime CRT equals the 3-prime one). Only `audit_followup/hygiene/STATUS.md` was updated in that commit.
6. `pole_sum/PROOF_A_B.md` §6 lists the output of `lemma_b_check.py` and `bgg_check.py` as "stdout", but committed result files exist and are cited in `SUMMARY.md` §2: `pole_sum/results/lemma_b_check_k16.txt` and `pole_sum/results/bgg_check_n14.txt`.
7. The χ-screen V5 result is described as "χ<0 at $n=8$ at the edge classes" (commit e11041b; `pole_sum/SUMMARY.md` "One-line state"). According to `constructive/chi_screen/NOTE.md` (table and "verified" bullet), $\chi(\mathrm{V5})$ minus the uplift is $-1$ at the singlet and $+1$ at $(\tfrac12;\tfrac12^4)$. Only the singlet entry is negative; the spinor entry is an excess. The paper states it this way.
8. `pole_sum/review/REVIEW.md` §2.2 (the wall table) omits the proviso "if $\mu$ is dominant, otherwise $G=0$". This is already recorded in `PROOF_POS.md` §7.2a and the audit hand-over; REVIEW.md itself is unchanged.
9. The Bott-rule count appears as 58 229/58 230 (`pole_sum/review/REVIEW.md` §3, `pole_sum/complex/NOTE.md`) and as 127 994/127 995 with all table-exact grades (`pole_sum/SUMMARY.md` §3, `audit_followup/hygiene/STATUS.md` §4). These are not contradictory, but REVIEW.md carries only the older number. The paper uses the extended count.
10. Not an inconsistency, but a gap a referee will see: the SO(9) covariance of $[q^n]cP$ (Standard input 2.1) is used but not proved anywhere in the repository. It is the definition of $r^9_n$ in `PROOF_A_B.md` §1.

## Open TODOs in the draft

- Citations: Kostant / parabolic BGG, Gelfand–Tsetlin, SO(9) covariance, Huang–Pandžić; journal data in `refs.bib`.
- Acknowledgements.
- Possibly drop the table of contents to bring the length under 30 pages.
