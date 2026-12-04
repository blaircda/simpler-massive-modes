# paper/ — preprint draft

Draft write-up of the partial result on Bars' minimal cumulative scheme (hep-th/9503228, §III.2). It contains:
- a closed-form virtual Spin(10) lift $A_n$;
- a proof that it restricts correctly at every level;
- exact verification of positivity for $n\le80$;
- the reduction of all-$n$ positivity to two edge series.

Files:
- `main.tex`: the paper (article class, amsmath/amsthm). The author line is a placeholder.
- `refs.bib`: the bibliography. Arxiv-based entries carry authors, titles and journal data from the INSPIRE-HEP API (fetched 2026-12-04) for the arXiv IDs recorded in the repository. Kostant (1961) comes from a secondary source (Wikipedia, with DOI and JSTOR id) and was not checked against the journal.
- `review/REFEREE_REPORT.md`, `review/STATUS.md`: the referee report on the first draft.
- `review/crt_bounds.py` → `review/crt_bounds_output.txt`: the a priori CRT bounds of §6.1 and Prop. 6.2 (revision item R3).
- `review/theta_check.py` → `review/theta_check_output.txt`: a numerical check of Lemma 2.1, in both character and theta form, with controls (R1).
- `README.md`: this file.

## Build

```bash
cd paper && latexmk -pdf main.tex
```

This runs pdflatex and bibtex as needed. The revised draft compiles from clean (`latexmk -C` first) with exit code 0. There are no LaTeX or BibTeX warnings, no undefined references and no overfull boxes. It is 31 pages, including appendices and bibliography (no table of contents).

The check scripts:

```bash
cd paper/review && python3 crt_bounds.py abd > crt_bounds_output.txt
```

```bash
cd paper/review && python3 theta_check.py > theta_check_output.txt
```

`crt_bounds.py` takes about 2 min and needs about 1 GB of memory. Part `d` reads the committed table `data/sk_tables/S80_d0.json.gz`, as a comparison step only. `theta_check.py` needs mpmath and takes about 4 s.

## What each section draws on

| section | content | repository sources |
|---|---|---|
| 1 Introduction | scheme (Bars' own §III.2/§III.3 labels), main results, III.3 corollary (Cor. 1.3), open problem | `STATUS.md`, `pole_sum/SUMMARY.md` §1, `PHYSICS.md` §5, `LITERATURE_SEARCH.md`; Bars' section labels checked against arXiv hep-th/9503228 (HTML of v1) |
| 2 Setup | light-cone characters; Lemma 2.1 (I⁺) and Cor. 2.2 (Spin(9) covariance); parabolic extraction; branching; Remark 2.5 (class level) | `bbms_lift/STATUS.md` B5 (I⁺, I⁻); referee report §3; `pole_sum/PROOF_A_B.md` §1; `uplift_structure/STATUS.md` S4, S15 |
| 3 The virtual lift | $\mathcal S_k$, heads, truncation, Regge induction, integrality, `scs` | `pole_sum/SUMMARY.md` §1, `pole_sum/STATUS.md`, `pole_sum/review/REVIEW.md` §1.1 |
| 4 Restriction theorem | pole expansion, Lemma R, Lemma B, Regge limit (Z1–Z3, closed form, bounds, singlet limit, (Σ_Z), Theorem 4.13), $(\Pi'_j)$, assembly | `pole_sum/PROOF_A_B.md` §2–§4.6, `pole_sum/PROOF_Z.md` §1–§8 |
| 5 Structure of $A_n$ | one series per class; residue expansion; alternating form of the edge heads; parabolic BGG; Corollary D with full proof | `pole_sum/positivity_proof/PROOF_POS.md` §1–3, §7.1, §7.2a; `pole_sum/complex/NOTE.md` §4(b) |
| 6 Computation | the $n\le80$ run and its exactness statement; tight series with Prop. 6.2; $r^9_n$ against GMSZ; growth; data availability | `pole_sum/data_run/STATUS.md`, `pole_sum/positivity_scan/STATUS.md`, `pole_sum/SUMMARY.md` §3, `audit_followup/hygiene/`, `paper/review/crt_bounds.py` |
| 7 Reduction | (H) ⇒ (E) ⇒ (Edge), (S′), Regge tails, Bott rule, Table 1 | `pole_sum/SUMMARY.md` §3, §5; `pole_sum/review/REVIEW.md` §2 |
| 8 What does not work | a half-page summary | `pole_sum/SUMMARY.md` §4 |
| 9 Physical remarks | | `PHYSICS.md` |
| 10 Open problems | | `pole_sum/SUMMARY.md` §6 |
| App. A | factor-by-factor proofs, analytic continuation | `PROOF_A_B.md` §2.3, `PROOF_Z.md` §3, §7.0, §7.3 |
| App. B | claims → scripts → result files | proof files' check sections |
| App. C | the full no-go catalogue | `pole_sum/SUMMARY.md` §4 (torus_z1 scope as corrected 2026-12-04), `constructive/`, `constructive/chi_screen/` |

## Revision log (referee report `review/REFEREE_REPORT.md`)

### Required items

**R1. Close Standard input 2.1. Done, up to one citation.**
- The input is replaced by **Lemma 2.1** (the identity (I⁺) of `bbms_lift/STATUS.md` B5) and **Corollary 2.2**. Cor. 2.2 is the referee's UFD argument: $R(\mathrm{Spin}(8))=\mathbb Z[8_v,28,8_s,8_c]$, $\mathbf s,\mathbf c$ are coprime primes, so $\mathbf s$ divides $\Phi^+_{8_s}-\Phi^-_{8_v}$. σ-invariance then gives $R(\mathrm{Spin}(8))^\sigma=R(\mathrm{Spin}(9))$.
- The proof of Lemma 2.1 rewrites (I⁺) in theta form (eq. (4)), which is the form the referee verified. I re-verified both forms numerically: `review/theta_check.py`, relative error $10^{-37}$ to $10^{-41}$ at three torus points, with both controls failing at $O(1)$. The text also notes that (I⁺) is the triality image of the repository's (I⁻), which is checked against the identity in the B5 entry.
- **Not done:** the classical citation for Riemann's relation *in this three-term form*. I could not confirm a source. A web search reached neither Whittaker–Watson §21.22 nor Mumford's Tata I table of contents. A clear TODO is left in the proof, and the Introduction says that this classical identity is the one external input.
- Spin(9), Spin(10), Spin(8)′ and so on are now used throughout the mathematics. A convention sentence in §2.1 says that "SO(10)" in the title and in physical statements means Spin(10).
- Thm 1.1 and Thm 4.1 are now unconditional, modulo the TODO citation. The last line of the proof of Thm 4.1 and Cor. 4.3 cite Cor. 2.2.

**R2. Make the paper self-standing. Done.**
- Repository paths, repository numbering ("Prop. 1", "Lemma 7.0", S4/S15/S17 and so on) and dated history are removed from theorem headers and running text. Paths now appear only in App. B and in the bracketed source notes of App. C.
- One provenance paragraph (end of §1) gives the repository URL, https://github.com/blaircda/simpler-massive-modes, and a single TODO for "archived version (commit hash / Zenodo DOI) at release". No local commit hashes are cited.
- Prop. 2.4 (kernel $(\delta)$) is demoted to **Remark 2.5**. Its main point is the trivial splitting argument $\mathrm{Res}\,V_\lambda=\mathrm{Res}\,V_{\sigma\lambda}$; the $(\delta)$ statement keeps a short sketch and is marked "not used".
- The author line is "Author TBD". There are no names or emails in any file.

**R3. A priori CRT bounds. Partly done. The obstruction is documented, not patched.**
- New script `review/crt_bounds.py`, with output in `review/crt_bounds_output.txt`.
- **Proved:** for $n\le80$ the spinor and singlet values are exact (**Prop. 6.2**).
  - A priori bounds: $2^{138.4}$ (spinor) and $2^{141.7}$ (singlet). They come from the positive residue expansion (Cor. 5.4, Lemma 5.3) bounded by a universal Fock series $K$.
  - Each value is computed twice, by the $\mathcal S_k$ build (moduli $2^{64}$ and $2^{31}-1$) and by the residue form (three primes). The two agree, so the value is fixed modulo $\mathrm{lcm}\approx2^{157}$, and the bounds are below half of that.
- **Not proved: Thm 6.1 at non-edge classes.**
  - The simple a priori estimate (weight multiplicity, then a two-coordinate projection of a universal Fock space, times $2(k-1)$) gives $2^{105.4}$ against the half-modulus $2^{94}$.
  - The paper states this and says that for these classes the theorem rests on the reconstructed values (max $2^{51.4}$, a 42-bit margin) and the cross-checks.
  - Thm 6.1 is labelled "verified; see the exactness statement below".
- **Not proved: Thm 6.2 beyond $n=80$.**
  - The residue-dimension estimate grows to $2^{204}$ (spinor, $n=160$) and $2^{185}$ (singlet, $n=130$), far above the moduli.
  - Thm 6.3(ii) now says "reconstructed values", and §6.2 lists the consistency evidence: the bit sizes and the 4th-prime agreement.
  - A new open problem (§10 item 6) asks for proper bounds or more moduli.
- §6.2 now says the tight series rely on Cor. 5.4, Lemma 4.10 and Prop. 5.1.
- The comparison range of Thm 6.3(i) is extended from $n\le70$ to $n\le80$. Both series are compared with the $\mathcal S_k$ build at all 80 levels: the singlet in `P80_vs_tight_singlet.txt`, the spinor in `audit_followup/hygiene/results/spinor_merged.txt`.

**R4. Notation. Done.**

Renamed symbols:

| was | now |
|---|---|
| $c_k$ (three meanings) | $\gamma_k$ (Lemma B), $\kappa_k$ (singlet partial sums, also used for $H_1(0)$) |
| $b(\lambda,\mu)$ | $\mathrm{br}(\lambda,\mu)$ |
| $b_{k,s}$ | $\hat a_{k,s}$ |
| $b(m,k)$ | $\beta_{m,k}$ |
| $\alpha_k,\beta_k$ (assembly) | $\xi_k,\eta_k$ |
| $u$ (summation index in (Σ_Z)) | $h$ |
| $u$ ($\rho$-shifted weight) | $\Omega$ (Cor. D), $\omega$ (Prop. 5.5) |
| characters $c,s$ | bold $\mathbf c,\mathbf s$ |
| $T$ (Regge transport) | $\mathcal T$ |
| $T_K$ (tails) | $\Upsilon_a$ |
| $e_k$ (elementary symmetric) | $\mathsf e_i$, $\mathsf f_i$ |
| Euler class | dropped with Prop. 2.4 |
| $E(t)$ | $\mathcal Y(t)$ |
| $E$ (exponent in App. A.4) | $\mathfrak e$ |
| Fock space $P$ | $\mathcal P$ |
| $P_r$ | $\mathcal B_r$ |
| $P_k(w;\mu)$ | $\mathcal L_k(w;\mu)$ |
| $F(q,u)$ | $\Xi(q,u)$ |
| $K_0$ | $C_0$ |
| exhaustion index $K$ | $L$, with sets $\mathcal U_L,\mathcal V_L,\mathcal A,\mathcal B$ |
| $Q$ (compact set) | $D_0$ |
| $A_k$ annuli | $[\cdot]_{(k)}$ |
| $M$ (in App. A.2) | $M_k$ |

Other fixes:
- $E(l;l,\nu)$ is defined: Prop. 5.5(1) now says "$G_l(l,\nu)=\sum_nq^{n-l}E_n(l;l,\nu)$".
- $|b(m,k)|$ is replaced by $(-1)^s\beta_{m,k}$.
- "Position $j$" is defined as the number of entries exceeding $l+3$.
- Table 1 is cut to rows the paper defines. (S′), (RT) and the Bott rule are defined just before it. The rows on (X), $m=2$ Cousin concentration and degree-0 concentration are dropped.
- Cor. 4.11(i) is stated for the unprojected $\zeta_mW_k(q^{-m})$ at both roots, hence for $a_{m,k}$ with either projection.
- Cor. 5.4 now says $V_m$ is $[s+1]_q$ times positive Fock factors.
- Lemma 5.8 (formerly 5.9) is extended to $n\ge0$, with the $n=0$ case proved.
- $H_j$: "$j>-\tfrac12$ (for $j\in\tfrac12\mathbb Z$ this simply means $j\ge0$)". Lemma 5.7 is stated for $j,l\ge0$.

**R5. Done.**
- The paper is retitled "A closed-form virtual SO(10) lift … : restriction at every level, positivity through level 80". "Uplift" (non-negative) and "virtual lift" are defined in §1.1.
- The "Proposition [argument]" is now **Remark 7.1 [argument]**.
- Bars' section labels were checked against the paper itself (the arXiv HTML rendering of hep-th/9503228v1). The minimal scheme is **§III.2 "Non-perturbative states"**; eq. (22) is its state list and eq. (21) the constraint. The higher-multiplicity scheme is **§III.3 "Higher multiplicity scheme"**. Bars says each scheme works "at least up to level 5".
- The paper now uses only Bars' labels. The project labels "III.B/III.C" are gone; the III.3 target is written $R^{(\mathrm{III.3})}_n$.
- Eqs. (46)–(48), cited in `PHYSICS.md`, could not be confirmed from the readable part of the HTML, so the paper does not cite those equation numbers.

**R6. Citations. Partly done.**
- All arXiv entries now have full author names and journal data from INSPIRE.
- The Curtright–Thorn entries now carry page numbers, and Goldstone and Ghandour are listed as co-authors.
- Kostant (1961) is added and cited in Lemma 2.3, with secondary-source data.
- Still TODO, because they could not be confirmed (zbMATH refused, publisher pages were not reachable): Riemann's theta relation in the three-term form (Lemma 2.1), Gelfand–Tsetlin branching (Lemma 2.4), and Huang–Pandžić (§10).
- The physics citation for covariance is no longer needed, since Cor. 2.2 is a proof. HFT and Curtright–Thorn are kept as context only.
- The acknowledgements are still TODO.

### Suggested ("should") items

| item | done? |
|---|---|
| condense §8 into an appendix | done: §8 is a half-page summary; the full catalogue is App. C, cleaned of internal terms ("pre-registered" → "fixed in advance", "V5" → "the eighth variant", "doubled grade $g$" → "at $q^{g/2}$") |
| promote the III.3 corollary | done: Cor. 1.3 |
| integrality remark for $q^{kN'}\mathcal S_k$ | done: Remark 3.1, cited in the assembly |
| Step 6 of Thm 4.2 | done: the valuation $e_k+k-1$ grows uniformly in $g$, giving $q$-adic convergence |
| wording of Lemma 4.8(ii) | done: rephrased in the variable of $T_k=-Z_8W_k$ with $W_k$ bounded on the circles. Also added to (iii)–(iv): the zeros of $H_k$ are cancelled by $Z_8$, and $W_k$ is regular for generic $g$ |
| $\lvert\varphi_{2p}\rvert$ upper bound | done: $\lvert\varphi_{2p}\rvert\le C\lvert q\rvert^{p^2/2+\lvert p\rvert}$ |
| GMSZ independently confirms the input | done: §6.3 |
| update Thm 6.2 comparison range | done (R3) |
| drop the table of contents | done |
| "Weyl integration" half-sentence (Lemma 5.7) | done: $\lvert[\chi_\nu]f\rvert\le\sup_{\mathbb T}\lvert f\rvert$ |

### Optional ("could") items

| item | done? |
|---|---|
| Bailey ${}_6\psi_6$ / Macdonald check | not done; stated as an open literature question (§10, Remark 4.15) |
| light-cone origin remark | kept, shortened, now "Remark (Light-cone meaning)" |
| shorten Obs. 6.4 | done (two sentences) |

### Length

The draft is 31 pages, as before. Dropping the TOC and condensing §8 saved space, but Lemma 2.1, Cor. 2.2, Prop. 6.2 and the exactness paragraphs added about the same.

## Issues found

Inconsistencies between repository documents, noticed while writing or revising. None was resolved in the source files (this session edits only `paper/`).

1. `pole_sum/SUMMARY.md` §4 item 2 ends "For $2N\ge1$ this holds modulo Cor. D's sketch". But §2 of the same file reports Corollary D as proved for every $N\ge0$.
2. `pole_sum/SUMMARY.md` §7 item 7 still says Corollary D "is reported above as a proof sketch".
3. `pole_sum/PROOF_Z.md` §6, remark of 2026-12-02, still says "$Q^*$ fails one-degree concentration (85/109 conditions)". SUMMARY §4 item 6 and §5 call this a $K_8$-proxy result.
4. `pole_sum/positivity_proof/PROOF_POS.md` §7.2, Corollary D bullet, still says the sketch "needs $2N\ge1$ for convergence". §7.2a proves $N=0$.
5. `pole_sum/data_run/STATUS.md` line 225 still says there is "no independent fourth-prime check" for $143\le n\le160$. Commit 3347259 supersedes this.
6. `pole_sum/PROOF_A_B.md` §6 lists stdout for `lemma_b_check.py` and `bgg_check.py`, but committed result files exist.
7. The V5 χ-screen failure is described as "χ<0 at the edge classes". In fact only the singlet entry is negative; the spinor entry is an excess of $+1$.
8. The wall table in `pole_sum/review/REVIEW.md` §2.2 omits the proviso "if $\mu$ is dominant, otherwise $G=0$".
9. `REVIEW.md` carries only the older Bott-rule count (58 229/58 230).
10. *(Resolved in the paper by Cor. 2.2, still open in the repository.)* `PROOF_A_B.md` §1 takes the Spin(9) covariance of $[q^n]cP$ as the definition of $r^9_n$. The repository never derives it from (I⁺).
11. **New.** `pole_sum/PROOF_Z.md` Corollary 7.0(i) has the same slip the referee found in the paper's Cor. 4.11(i). It is stated for $b_{k,s}$ (defined with $\pi_0$), but is used for $|a_{m,k}|\le C$ in the spinor class too: Theorem Z for $l_2\ge\tfrac12$, `PROOF_A_B.md` §4.5 Step 3, and `PROOF_POS.md` §7.2a. The proof bounds the unprojected terms at both roots, so the statement only needs rewording.
12. **New.** `bbms_lift/STATUS.md` B5 says the theta form of (I⁺) "was not checked here". It is now checked (`paper/review/theta_check.py`). Also, (I⁺) is the image of (I⁻) under the triality automorphism that fixes $8_s$ and swaps $8_v\leftrightarrow8_c$, so (I⁺) rests on Riemann's relation exactly as (I⁻) does. B5 does not say this.
13. **New.** The project's `CLAUDE.md` and earlier documents call Bars' schemes "§III.B" and "§III.C". Bars' own labels are §III.2 (minimal scheme, "Non-perturbative states") and §III.3 ("Higher multiplicity scheme"). `PHYSICS.md` already notes the mapping. Its citation of eqs. (46)–(48) for III.3 could not be confirmed from the readable part of the arXiv HTML.
14. **New.** `pole_sum/positivity_scan/STATUS.md` §2 says "$|v|<2^{90}$ is asserted" as if that guaranteed exactness. It is a consistency check, not an a priori bound (see R3). The largest reconstructed value in `S80_d0` is $2^{51.4}$.

## Remaining TODOs in the draft

- The classical citation for Riemann's quartic theta relation in the three-term form (4) (Lemma 2.1).
- A reference for Gelfand–Tsetlin branching (Lemma 2.4).
- Bibliographic data for Huang–Pandžić (§10).
- The archived version of the code (commit hash or Zenodo DOI) at release.
- Acknowledgements.
- Possibly: an a priori CRT bound for the non-edge classes of Thm 6.1 and for the tight series beyond $n=80$. Alternatively, rerun with more moduli.
