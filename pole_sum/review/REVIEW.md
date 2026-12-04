# Step-back review of the pole-sum positivity programme

2026-11-29. Side session of the orchestrator. Read: root `STATUS.md`, `pole_sum/STATUS.md`, `PROOF_A_B.md`, `PROOF_Z.md` (structure and §4.5–4.6, §7), `positivity_proof/{PROOF_POS.md,STATUS.md}`, `data_run/STATUS.md`, `complex/{NOTE.md,STATUS.md}`, `positivity_scan/STATUS.md`, the sibling hand-over notes, and `LITERATURE_SEARCH.md` (pure-spinor/βγ section). The review ran two small checks of its own (§5); nothing else was recomputed.

Notation as in `PROOF_POS.md`:
- $A_n(N;\lambda)$ is the Conjecture-C uplift;
- $E_n=$ heads;
- $H_j(\lambda)=-\sum_{k\ge1}(-1)^kq^{(k-1)j}\widehat{\mathcal S}_k(\lambda)$, with $A_n(N;\lambda)=[q^{n-N}]H_{N+1}(\lambda)$ (Prop. 1);
- $G_N(\lambda)=H_{N+1}(\lambda)-H_N(\lambda)$ is the untruncated pole sum;
- $\Psi_l$ is the full residue sum of Cor. 4.

## 0. Summary

1. **New, and it changes the map: the untruncated pole sum is a table of differences of the uplift (Corollary D, §2.2).** For every class with $l_2'>N$,

   $$G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda'),$$

   where $f_n$ is $A_n$ extended to all SO(10) weights by $W(D_5)$ antisymmetry in $\rho_{10}$-shifted coordinates. The identity follows from Prop. 1, the GL(2) swap and Prop. 5. `review/d5_dictionary_check.py` checks it on **all 375 864 cases of F46** (every exact case with $l_2'>N$, $n\le46$, $N=0$ included): 0 mismatches.
   - On the BGG image the second term is singular, so $(-1)^jG=A_n(\mu)$ at an explicit *dominant* weight $\mu$. So **(S′) is exactly $A_n\ge0$ on three walls of the dominant chamber.** It is a special case of existence, implied by head positivity and already verified to $n=80$ by the P80 scan.
   - The claim in `PROOF_POS.md` §7.2 and `positivity_proof/STATUS.md` that "(S′) is new and is not implied by head positivity" is **false**. The pre-registered F46 (S′) run re-tested a consequence of P80.
   - Off the image, $G$ is a unit-level-step difference of $A$ along one coordinate direction. Hypothesis (X) is strict anti-monotonicity of $A$ in the $\mu_4$ and $|\mu_5|$ directions, and the strip vanishing is a singular weight. The heads are the $\mu_1$ direction.
2. **The analytic route: "only hard" in principle, impractical as the main line (§3, item 3).** The residue margin $\sim e^{-c\sqrt n}$ is a property of the residue expansion (its terms are larger Fock towers), not of the head.
   - Both tight series fit $E_n/\dim R^9_n\sim n^{-22.5}=n^{-\dim SO(10)/2}$ best. That is the generic fixed-weight law, with a positive leading term.
   - In the pole form the cancellation is only polynomial: about $n^{-8.5}=n^{-(45-28)/2}$ asymptotically.
   - But the subleading corrections are huge (a fitted $-190/\sqrt n$ in $\ln E$). An explicit $n_0$ would be far beyond any feasible finite check (the full check at $n=80$ took 10 h, scaling as $n^{5.6}$). Uniformity over weights would be a separate project.
3. **Where things stand.** Every reformulation since 2026-11-27 is either equivalent to positivity at the tight edge classes, or strictly stronger (§2.3). None is weaker *and* still covers the tight classes. The cancellation is the Weyl-dimension cancellation of a Levi-type ($SO(8)'\times SO(2)\subset SO(10)$) alternating formula. Any proof must therefore supply SO(10) structure (a module, a resolution, or a vanishing theorem). Local combinatorics on the terms will not do.
4. **Recommendation (§4).** One session on the Regge differential (the "oscillator map"), starting with a cheap and sharp kill test. Refine the Regge complexes by fermion number. Ask whether single-degree concentration survives for a differential of definite fermion parity (or definite fermion-number shift) under some consistent sector convention. If it does, build explicit maps at small grade. The affine/Sato GKM test is second. The analytic route is third, as a possible side theorem.

## 1. Claim ledger

Tags: **proved** (written proof, checked), **verified ≤ n** (numerical, exact arithmetic), **refuted** (explicit counterexample), **conjectural** (stated, tested on less, or an argument only). "Spot-check" says what this review confirmed in the code. Checks marked "(read)" were confirmed by reading the code path; this review did not re-run them.

### 1.1 Restriction half (Conjecture C, half (b))

| # | claim | tag | support | spot-check |
|---|---|---|---|---|
| L1 | Theorem A: SO(9) pole expansion; Cor. A1 closed form of every $r^9_n(N,\mu)$ | proved | `PROOF_A_B.md` §2; `prop_a_check.py` (645 308 multiplicities) | — |
| L2 | Lemma R: residues are S17's Fock spaces | proved | `PROOF_A_B.md` §2.3 | — |
| L3 | Lemma B: $\mathrm{Res}\,\mathcal S_k=\frac{1-q^k}{1-q}c_kR_k$ | proved | `PROOF_A_B.md` §3; `lemma_b_check.py` ($k\le16$) | — |
| L4 | Theorem Z: $H_{l_2}(\lambda)=\delta_{\lambda,0}\frac q{1-q}$ for every class | proved | `PROOF_Z.md` §6, singlet §7; `regge_limit_check.py`, `z_proof_check.py` | — |
| L5 | $(S_r)$, $r\le4$, hence $(\Sigma_Z)$ | proved | `PROOF_Z.md` §7.3; `sigma_z_proof_check.py` | negative controls present and required to fail (read) |
| L6 | singlet limit by dominated convergence | proved | `PROOF_Z.md` §7.0–7.1; `abel_step_check.py` | — |
| L7 | $(\Pi'_j)$ for $j>-1$ | proved | `PROOF_A_B.md` §4.5; `tail_proof_check.py` | negative control $(1-q^{k-1})$ present (read) |
| L8 | $\mathrm{Res}\,A_n=R^9_n$ at every $n$ | proved | `PROOF_A_B.md` §4.6; numerically `validate_heads.py` ($n\le40$), `positivity_scan/restriction_check.py` ($n\le60$) | `validate_heads.py` asserts $\mathrm{Res}\,A_n=R^9_n$ at every level and logs FAIL on a negative (read) |
| L9 | the truncation $l_2\le N$ is not BGG | refuted (as a hypothesis) | `PROOF_A_B.md` §5; `bgg_check.py` | explained by Cor. D: off the truncation $G$ is a difference of $A$, not a reflected head |
| L10 | the three spinor chiralities (`scs`) are "fitted, not derived" | — | `pole_sum/STATUS.md` | **not a gap for existence.** $A_n$ is *defined* with `scs`, and L8 is proved for that choice. If $A_n\ge0$, existence follows however `scs` was found. The "derive the chiralities" item is about naturalness only |

### 1.2 Positivity evidence

| # | claim | tag | support | spot-check |
|---|---|---|---|---|
| P1 | heads $\ge0$ and restriction exact, with data | verified ≤ 40 | `validate_heads.py` → `results/validate_heads_n40.txt` | (read) |
| P2 | (P): no negative class with $2N\ge1$, singlet line $\ge0$ | verified ≤ 70 (`positivity_scan/scan.py`), ≤ 80 (`data_run/s_rule.py --delta 0`, reusing `scan.level/singlet`) | `positivity_scan/STATUS.md`; `data_run/STATUS.md` | `scan.py` records every negative and reports FAIL, with no early stop (read). P80's $n\le70$ records are compared field by field with `scan_n70.jsonl` (`compare_scan.py`) |
| P3 | tight series: spinor edge head $n\le160$, singlet line $n\le130$, non-negative | verified | `data_run/tight.py` (3 primes, CRT, no $\mathcal S_k$); equals the $n\le70$ reference and the P80 singlet line | `tight.py` imports only `weights.DomTable` and numpy; it reads no data (read) |
| P4 | $r^9_n$ closed form non-negative, equal to the data and to GMSZ | verified ≤ 70 | `data_run/r9_closed.py`, `verify_r9.py`, `gmsz/check_big_closed.py` | — |
| P5 | pole margin $E/\max_k|t_k|\sim n^{-4}$ | observation (local slope at $n\le70$) | `positivity_scan/margin.py` | expected to drift toward $n^{-8.5}$ (§3, item 3); not a stable exponent |
| P6 | residue margin falls faster than any power, $\sim e^{-c\sqrt n}$ | observation | `data_run/STATUS.md` | reinterpreted in §3, item 3: an artefact of the residue expansion |
| P7 | tight series grow like $e^{c\sqrt n}$ | verified (fit) | `review/asymptotic_fit.py` | best fit $E/\dim R^9_n\sim n^{-22.5}$ for both series; local exponent still drifting at $n=160$ |

### 1.3 Reformulations of positivity

| # | claim | tag | support | spot-check |
|---|---|---|---|---|
| R1 | Prop. 1: $A_n=[q^{n-N}]H_{N+1}$; heads $=H_{N+1}-H_N$ | proved | `PROOF_POS.md` §1; `reform_check.py` ($n\le40$) | builds $Z_8$ independently with `sk_fast` recurrences (read) |
| R2 | Prop. 2: residue expansion of $G_{l+\delta}$, $l>0$ | proved | `PROOF_POS.md` §2; `residue_check.py` (1), `debug_b.py` | — |
| R3 | Lemma 3: $(-1)^sb(m,k)$ is a positive product | proved | `PROOF_POS.md` §3; `residue_check.py` (2); independently `complex/fpmatch.py` check (0) | — |
| R4 | Cor. 4: edge head $=\sum_m(-1)^mq^{ml}V_m$, each $V_m\ge0$ | proved | as R2–R3 | — |
| R5 | Prop. 5: $\Psi_l(\nu)=(-1)^jG_l(\lambda')$ off the dominant chamber, with $\det w=(-1)^j$ | proved (corrected 2026-11-29) | `PROOF_POS.md` §7.1; `probe_bgg.py`, `check_bgg_sign.py` | `probe_bgg.py`'s docstring says "$-G$" but the code uses $\det w$; already recorded |
| R6 | GL(2) swap $H_j(l;\nu)=-q^{l-j}H_l(j;\nu)$ | proved for $j,l>0$ (two lines from Prop. 2's Weyl-numerator form, `complex/NOTE.md` §4(b)); checked 4 200/4 200 | `complex/gl2_swap_check.py` | it `exec`s the top of `regge_complex.py` (everything before `RECORDS = []`); the comparison loop is its own and runs (read) |
| **R7** | **Corollary D** (§2.2): every $G^{(n)}_N(\lambda')$ equals $f_n(N;\lambda')-f_{n-1}(N-1;\lambda')$ | **proved for $2N\ge1$** from R1, R5, R6 (sketch in §2.2); **verified 375 864/375 864** ($n\le46$, $N=0$ included) | `review/d5_dictionary_check.py` → `review/results/d5_dictionary_check_n46.txt` | new in this review. $A$ is computed only from truncated heads, and $G$ from F46's untruncated cases |

### 1.4 Sign rules

| # | claim | tag | support | comment |
|---|---|---|---|---|
| S1 | (S): $G_N\le0$ for $l_3>N$ | refuted ($n=19$) | `data_run/verify_n0_case.py` (independent `sk_fast`) | — |
| S2 | (S′): $(-1)^jG\ge0$ on the BGG image | verified ≤ 46 (full ball, pre-registered), ≤ 60 (window) | `positivity_proof/analyze_F46.py`, `data_run/analyze_S.py` | **By Cor. D, (S′) $\Leftrightarrow A_n\ge0$ on three walls**, so it is implied by P2 to $n=80$. **Mismatch:** `PROOF_POS.md` §7.2 says "(S′) is not implied by head positivity", and root `STATUS.md` and `positivity_proof/STATUS.md` repeat it. That is wrong: head positivity $\Rightarrow A\ge0\Rightarrow$ (S′) |
| S3 | (X): $p=2\Rightarrow G>0$, $p=3\Rightarrow G<0$ off the image | verified ≤ 46 | `analyze_F46.py` | by Cor. D, strict anti-monotonicity $A_n(\mu+e_4)<A_{n-1}(\mu)$ and $A_n(\mu+e_5)<A_{n-1}(\mu)$ (1-indexed SO(10) coordinates). Not needed for existence |
| S4 | strip vanishing $G=0$ at $l_2'=l_3'=N+1$ | verified | `involution_check.py` (a) | **proved** by Cor. D: both $\rho$-shifted vectors are singular |
| S5 | $p=1$ positives sit within two steps of the $j=2$ wall | observation | `F46_report.txt` | by Cor. D, failures of anti-monotonicity in the $\mu_3$ direction |

### 1.5 Routes ruled out (all refuted with explicit counterexamples; records exist)

Termwise and paired positivity in $m$ or $s$ (`residue_check.py` (3)). Leibniz in $k$, which fails on a core $2N\lesssim n/6$ (`explore_leibniz.py`). Concavity along trajectories (`explore_concav.py`). Freeness over $\mathrm{Sym}(q\cdot10)$ (`w10_check.py`). Involutions fixing a removed mode, block-local involutions, and $X$-product factorization (`involution_check.py` (b)–(d)). Top-degree concentration (`profile.py`). Parabolic freeness (`parafree.py`). Fixed-point candidates GR2, COV-a, COV-b (`fpmatch.py`).

### 1.6 Complex search

| # | claim | tag | support | comment |
|---|---|---|---|---|
| C1 | concentration at $m=2$ is allowed (rank inequalities) | verified (430/430 at $G\le30$; tight classes to doubled grade ≈230) | `complex/profile.py`, `profile_tight.py` | a necessary condition only |
| C2 | x-freeness on half-integer chains | verified (to doubled grade 319, spinor chain); refuted on the singlet chain | `xfree*.py` | *stronger* than chain positivity ($P_0=\Psi_{l_0}$), so it cannot prove the base |
| C3 | rank-1 Koszul template | proved (standard) + `toy_check.py` | — | — |
| C4 | $b(m,k)=q^{1-(k-1)k'}\mathrm{LC}(k,k')$ | verified ($m\le14$; product normal forms generated to mode 70 and compared through $q^{34}$) | `fpmatch.py` | **Wording:** NOTE calls it an "exact identity of infinite products". It is a finite comparison of normal forms. It is probably provable by inspection, but as it stands it is *verified*, not *proved* |
| C5 | Fl Cousin signs, total-degree and Leray (bigraded) concentration, BWB fibre shifts | verified (454/454, $G\le30$) | `bigraded.py` | necessary conditions only |
| C6 | the $E_1$ column is $q^{(a-1)(l+1)}[\lambda]\widehat{\mathcal S}_a$ | proved (Lemma Z2) + 8 804/8 804 | `regge_tails.py` (1) | — |
| C7 | (RT) Regge tails $\ge0$ | verified ≤ 46 (67 510) | `regge_tails.py` (2) | — |
| C8 | Bott rule: one-degree concentration of every $R(\lambda,j)$ in the SO(10) Bott degree | **signs: proved** (Cor. D: $W(D_5)$ antisymmetry plus dominant positivity); **concentration: verified** 58 229/58 230 ($n\le46$), conjectural beyond | `regge_complex.py` | $\widehat{\mathcal S}_1=Z_8$ is computed *from* Theorem Z (legitimate, since Z is proved) |
|  | *Note 2026-12-04: with all table-exact grades the count is 127 994/127 995; the 58 229/58 230 exception was a grade-range artefact (`../../audit_followup/hygiene/STATUS.md` §4).* | | | |
| C9 | GKM obstruction to an honest sheaf on Fl(1,2;V) | conjectural (an argument about the natural lift; NOTE says so) | `complex/NOTE.md` §9 | — |
| C10 | "sanity: $H_{l_2+1}$ via Theorem Z equals $G_{l_2}$, 18 595/18 595" | **tautological** | `regge_complex.py` main | $\widehat{\mathcal S}_1$ is *defined* by Theorem Z, so $H_{l_2}\equiv0$ by construction, and the comparison is the algebra of Prop. 1(2). It would pass even if Theorem Z were false. It is not evidence (harmless as a code sanity check) |

### 1.7 Integrity spot-checks (CLAUDE.md rules)

- **No circular seeding.** `grep` for baseline files and stored uplifts across `pole_sum/**/*.py` finds only `data_run/gen_manifest_entries.py`, which mentions them as catalogue text. No derivation script imports baseline data. `validate_heads.py` reads $r^9$ only for $\rho_n$ and the assertion.
- **No dead-code claims found.**
  - The cited checks execute their computations: `validate_heads`, `scan`, `s_rule`, `analyze_F46`, `reform_check`, `regge_complex`, `gl2_swap_check`, and the negative controls of `sigma_z_proof_check`/`tail_proof_check`.
  - The only flags are wording or evidential weight: C4 is "exact" but finite, and C10 is tautological. Neither is bypassed code.
- **Stale text.**
  - `pole_sum/STATUS.md`'s header still says "positivity half validated on all data ($n\le40$) … not yet adopted as the main line". The body and the root `STATUS.md` say $n\le80$ and main line.
  - The (S′) sentences noted under S2.

## 2. Equivalence map

### 2.1 The targets

- **(H) head positivity** (Conjecture C as stated): $E_n(N;\lambda)\ge0$ for all $2N\ge1$, $l_2\le N$, and the singlet line $\ge0$.
- **(E) existence via this uplift**: $A_n(\mu)\ge0$ at every dominant SO(10) weight, i.e. $H_j(\lambda)\ge0$ for $j\ge l_2+1$ (Prop. 1). This is all the project goal needs.
- **(Edge)**: $A=E$ at the edge classes $N=l_2$. This contains both tight cases: the $N=\tfrac12$ spinor ($\mu+\rho_{10}=\rho_{10}+\tfrac12(1,1,1,1,1)$) and the singlet line ($\mu+\rho_{10}=\rho_{10}$). These are the two lowest regular weights, i.e. the smallest $\dim V_\mu$, which is why they are tightest.

(H) $\Rightarrow$ (E) $\Rightarrow$ (Edge). Both implications are strict as statements, but the tight cases are in (Edge), so a proof of any of the three has to handle the same two series.

### 2.2 Corollary D (the $D_5$ dictionary)

For an SO(10) weight $(N;\lambda)$ with signed SO(8)′ part $\lambda$, put $v=(N+4,\ l_2+3,\ l_3+2,\ l_4+1,\ l_5)$. If $v$ is $W(D_5)$-regular, let $w$ sort it to dominant form and put $\mu=wv-\rho_{10}$ and $f_n(N;\lambda)=\det(w)\,A_n(\mu)$; otherwise $f_n=0$.

**Corollary D.** For every $n$, every $N\ge0$ and every $\lambda'$ with $l_2'>N$:

$$G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda').$$

*Proof sketch* ($2N\ge1$). Extend $H_j(\lambda)$ by its defining series to every $j>-\tfrac12$ with $j\equiv l_2$. Prop. 1(2) is algebraic, so it holds there.
- At level $n$, $[q^{n-N}]H_{N+1}(\lambda')$ is $f_n(N;\lambda')$. At level $n-1$, $[q^{n-N}]H_N(\lambda')=[q^{(n-1)-(N-1)}]H_{(N-1)+1}(\lambda')$ is $f_{n-1}(N-1;\lambda')$. Both statements need $F_n(j-1;\lambda):=[q^{n-j+1}]H_j(\lambda)$ to be $W(D_5)$-antisymmetric in $\rho_{10}$-shifted coordinates, and equal to $A_n$ at dominant weights (Prop. 1(3)).
- The swap R6, $H_j(l;\nu)=-q^{l-j}H_l(j;\nu)$, says exactly that $F_n$ is odd under $s_{\varepsilon_1-\varepsilon_2}$: the coefficient shift $q^{l-j}$ is the change of $n-N$.
- Prop. 5's Kostant step, $[x^l\chi_\nu]K_8$ applied to the SO(8)′ character $\sum_\lambda H_j(\lambda)\chi_\lambda$, says that $F_n$ is odd under $W(D_4)$ on coordinates 2–5, for each $j$.
- These generate $W(D_5)$. The swap needs $j,l>0$ (convergence in Prop. 2), so the case $N=0$ is outside this sketch, but it is verified numerically. $\square$

The orchestrator may want this written into `PROOF_POS.md` with the convergence details; the review folder cannot edit it.

**Consequences.**
1. **BGG image.** *(Proviso added 2026-12-04: each $\mu$ below is meant when it is dominant; otherwise $G=0$. See `positivity_proof/PROOF_POS.md` §7.2a.)* If $\lambda'$ is in Prop. 5's class $j$, then $v(N-1;\lambda')$ is singular, and $(-1)^jG^{(n)}_N(\lambda')=A_n(\mu)$, with ($l=N$):
   - $j=1$: $\mu=(l_2'-1;\ l+1,\ l+1,\ l_4',\ l_5')$, the wall $\mu_2=\mu_3$;
   - $j=2$: $\mu=(l_2'-1;\ l_3'-1,\ l+2,\ l+2,\ l_5')$, the wall $\mu_3=\mu_4$;
   - $j=3$: $\mu=(l_2'-1;\ l_3'-1,\ l_4'-1,\ l+3,\ \pm(l+3))$, the wall $\mu_4=|\mu_5|$.

   Example: the (S) counterexample $n=19$, $N=\tfrac12$, $\lambda'=(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$, $G=+2$ is $A_{19}$ at the *edge* class $(\tfrac52;\tfrac52,\tfrac52,\tfrac52,\tfrac12)$. So **(S′) $\Leftrightarrow A\ge0$ on those walls**, and $\Psi_l(\nu)=A_n(\mu(\nu))$ at every $\nu$.
2. **Outside the image** ($v(N-1;\lambda')$ regular, with $N+3$ in 0-indexed position $i=1+p$), $\mu(N;\lambda')=\mu(N-1;\lambda')+e_i$ and

   $$G^{(n)}_N(\lambda')=(-1)^i\big[A_n(\mu_0+e_i)-A_{n-1}(\mu_0)\big].$$

   For the heads, $i=0$, and this is Prop. 1 (Regge monotonicity). Hypothesis (X) is $A_n(\mu_0+e_i)<A_{n-1}(\mu_0)$ for $i=3,4$; the $p=1$ ($i=2$) direction is mostly anti-monotone. **The untruncated pole sum is the table of unit-step differences of $A$ along the five coordinate directions; the truncation keeps the $\mu_1$ direction.**
3. **The Bott rule's signs** are this antisymmetry plus positivity at dominant weights. `complex/NOTE.md` §8 says the same for the GL(2) part; Cor. D completes it.

### 2.3 The map

| statement | relation to (E) / (H) | covers the tight classes? | verdict |
|---|---|---|---|
| Conjecture C positivity | = (H) | yes | the target |
| Prop. 1, $H_j\ge0$ | = (E) | yes | weaker than (H), equal at edges; the true goal |
| Cor. 4, alternating residue sum $\ge0$ ($\nu_1\le l$) | = (Edge), $l>0$ | spinor yes; singlet no ($l=0$ outside Prop. 2) | exact restatement |
| (S) | refuted | — | — |
| (S′) | $\Leftrightarrow$ (E) on three walls (Cor. D); implied by (H) and by (E) | no (walls avoid the two lowest weights) | **restatement of a sub-case of (E)**; no new content beyond A ≥ 0 |
| $\Psi_l\ge0$ as a full SO(6) character | $\Leftrightarrow$ (Edge) + (S′) | yes | strictly between (E) and (Edge); **restatement** |
| (X), $p=1$ near-wall pattern | anti-monotonicity of $A$ in $\mu_3,\mu_4,\mu_5$ | — | independent of (E); structural information only |
| (RT), $T_K\ge0$, $K\ge2$, $j\ge l_2+1$ | $K=2$ $\Leftrightarrow H_j\le Z_8$ (A below its Regge limit), implied by (H); $K\ge3$ new | — | stronger-than-needed side conditions |
| Regge-complex degree-0 concentration ($j\ge l_2+1$) | $=$ (E) $\wedge$ (RT) | yes | **strictly stronger than (E)**; at the edge it contains (Edge). "The degree-0 condition is head positivity itself" (`NOTE.md` §9) is right at the edge, imprecise elsewhere |
| Bott rule at all $(\lambda,j)$ | signs = Cor. D; concentration at $j<l_2$ contains (E) at the swapped weights plus rank inequalities | yes (via the swap) | strictly stronger; useful as a **test** for a candidate complex, not as a lever |
| Cousin / $m=2$ concentration on $V_m$ (or the Fl terms) | (Edge) + tail rank inequalities $t_M\ge0$ | spinor yes | strictly stronger than (Edge); the Leray reduction maps it to Regge-complex degree 0 at $j=l+1$ |
| x-freeness on a chain | $\Rightarrow$ positivity of the whole chain, base included | no (fails on the singlet chain; the base is the input) | strictly stronger |
| freeness over $\mathrm{Sym}(q\cdot10)$, Leibniz, concavity, termwise | each $\Rightarrow$ (H) | — | refuted |
| asymptotics at fixed weight | $\Rightarrow$ (E) only for $n\ge n_0(\mu)$ | asymptotically | weaker; needs uniformity and a finite check to $n_0$ |

**Where an approach only restated the problem.**
- (a) The whole (S′) line, including the 1.4 h pre-registered F46 run. It tests $A\ge0$ at wall weights already covered by P80.
- (b) The "$\Psi_l\ge0$ as a full character" target for an involution or cohomology proof. It is (Edge) plus that sub-case, not an extra constraint. So the 2026-11-27/28 conclusion that "an involution must prove (S′) as well" adds no difficulty.
- (c) The Leray reduction of the Cousin search. It correctly isolates the problem in the Regge direction, but the base condition there is (Edge) plus (RT).
- (d) The Bott rule's sign pattern.

**Genuinely new structure.** The fixed-point formula on Fl(1,2;V); the one-degree *concentration* (rank inequalities, not signs) at every weight; (RT); x-freeness; and Cor. D's anti-monotonicities. All of them are stronger than positivity, so they constrain a construction rather than prove anything.

## 3. Ranked next directions

The common diagnosis behind the ranking: every pole-sum quantity is an alternating, Kostant-type formula from the Levi $GL(1)\times SO(8)'$ to SO(10). Its terms exceed the answer by the Weyl-dimension factor ($\sim n^{8.5}$ at fixed weight). Positivity of such formulas is classically proved by exhibiting the representation: global sections with a vanishing theorem, a BGG/Felder resolution, or crystals. It is not proved by bounding the alternation. The obstruction is now located in the Regge ($z$) direction, where the fibres are spectrally flowed Fock spaces (`complex/NOTE.md` §9). That is the setting of free-field resolutions (Felder's BRST complexes, FMS bosonization), where alternating sums over spectral-flow or picture sectors are Euler characteristics of complexes known to be exact. So the ranking favours attacks on the Regge direction with an algebraic kill test.

### 1. The Regge differential (oscillator map), with a fermion-number kill test (recommended)

- **Idea.** Find natural SO(8)′-equivariant, grade-preserving maps $d_k:q^{(k-1)j}\widehat{\mathcal S}_k\to q^{(k-2)j}\widehat{\mathcal S}_{k-1}$ that make $R(\lambda,j)$ exact except in its Bott degree.
  - The $\widehat{\mathcal S}_k$ are explicit modules: up to finite $q$-factors, they are functions on the jet scheme $J_{k-2}(Q_8)$ (a complete intersection by Mustaţă), times free bosons of modes $>k$, times the fermions $\Phi_k$ (`FABLE_ASSESSMENT_NOVEMBER.md` §3.3).
  - So candidate maps are concrete: jet truncation, the spectral-flow zero modes that fill the fermion window, and multiplication by the mode-$k$ Regge oscillator.
- **Leverage: high.** A natural complex whose exactness has a structural reason (a regular sequence, or a Felder-type theorem) proves (E) at all orders, the tight classes included. The Bott rule at 58 229/58 230 weights is the strongest structural evidence the project has.
- **Cost: medium to high.** The kill test is cheap (below). Building the maps is a session or two. A proof of exactness would follow only if the maps come from a recognisable structure.
- **Cheapest kill test (about an hour, $n\le24$).** Refine every $\widehat{\mathcal S}_k$ by fermion number:
  - Put a fugacity $t$ on each fermionic factor, i.e. $\det(1+q^eg)\to\det(1+tq^eg)$, with $[8_v+t\,8_s]$ on the even-$k$ ground states.
  - A natural oscillator differential changes fermion number by a fixed amount, up to a constant offset per sector (the vacuum charge of sector $k$).
  - Test one-degree concentration of $R(\lambda,j)$ with $t$-graded rank inequalities, pairing $(k,F)$ with $(k-1,F+\delta+c_k-c_{k-1})$.
  - Scan small $\delta$ and consistent offsets $c_k$: either a closed form in $k$, or a brute-force scan over $k\le12$. Start with parity ($t=-1$), with sector signs $\varepsilon_k\in\{\pm1\}$ ($2^{10}$ choices).
  - **Kill:** no parity and no shift survive on the spinor class and $(1;0)$ to doubled grade ≈30. Then the differential cannot be built from oscillators of definite type, and the route is unnatural.
  - **Survive:** a refinement holds on every class tested. Concentration is not forced by the dimension counts, so this is new evidence, and it tells you the differential's fermion parity.

### 2. Affine or Sato Grassmannian with spectral flow, plus GKM

- **Idea.** A base whose fixed points are the charge sectors $a=1,2,\dots$, carrying $\widehat{\mathcal S}_a$, with the window as part of an honest bundle (semi-infinite wedge / Sato Grassmannian, or a GL(1)/GL(2) affine Grassmannian, whose quadratic weights fit the bilinear monomial $q^{1-(k-1)k'}$).
- **Leverage: high in principle, slower in practice.** Even a GKM-compatible class needs a vanishing theorem for a *Fock* bundle. Kumar–Mathieu covers line bundles on Kac–Moody flag varieties, not this. The pure-spinor experience is also a warning (`LITERATURE_SEARCH.md`, AABN; Aisaka–Arroyo on quadric cones): on cones, the honest Hilbert space has $H^1$ (non-globally-defined) states. The fermion window and virtual class of NOTE §9 look like the same phenomenon.
- **Cost: medium–high.** It is also underdetermined: the torus and the curve set have to be chosen.
- **Cheapest kill test.** GKM congruences between adjacent sectors under a 2-torus ($q$ plus a fermion-number or SO(2)$_{12}$ fugacity): is $\widehat{\mathcal S}_a-\widehat{\mathcal S}_{a+1}\equiv0$ modulo $(1-\chi_{a,a+1})$ for the sector-change character? This is not decisive unless a specific space is fixed. It shares its fugacity refinement with item 1, so do item 1 first.

### 3. Analytic: saddle point or circle method plus the finite check

- **Honest assessment: hard, not hopeless in principle, impractical as the main line.**
  - *The residue margin is not the relevant margin.* At fixed weight, $A_n(\mu)\approx C\dim V_\mu\,n^{-\beta}\dim R^9_n$ with $C>0$. Boson characters near $g=1$ decay Laplace-like ($\mathrm{Re\,Li}_2(e^{i\phi})$ has a $|\phi|$ term), which suggests $\beta=\dim SO(10)/2=22.5$.
  - `review/asymptotic_fit.py`: with fixed $\beta\in\{11.25,20,22.5,25\}$, $\beta=22.5$ gives the smallest residual for both tight series (max residuals $5\times10^{-5}$ and $6.5\times10^{-5}$). The free local exponent is still drifting ($-15.9$ at $n=160$).
  - Each pole term is a fixed SO(8)′ multiplicity, $\sim n^{-14}\dim$. So the pole-form cancellation is polynomial, about $n^{-8.5}$, and the observed $n^{-4}$ (P5) should keep steepening.
  - The residue terms are larger Fock towers, hence the $e^{-c\sqrt n}$ residue margin. So "faster than any power" does not make the analytic route hopeless.
  - *What makes it impractical.*
    - (i) It needs either an analytic handle on an 8.5-order alternating cancellation in $k$, or a closed form of $\sum_nq^nA_n$ on the SO(10) torus near the identity, which nobody has.
    - (ii) Uniformity over all weights, including the transition region $|\mu|\sim\sqrt n$ to $n$ (cf. S13–S14), is a separate project.
    - (iii) The subleading terms are large. The fixed-$\beta$ fit has $c_1\approx-190$ in $\ln E\supset c_1/\sqrt n$, so an explicit $n_0$ would plausibly be $\gg10^3$. The full finite check reached $n=80$ in 10 h with cost $\sim n^{5.6}$; the tight-series route reached $n=160$ with cost $\sim n^{6.7}$.
- **Leverage:** a fixed-weight (or bounded-weight) asymptotic positivity theorem is a respectable side result, not existence.
- **Cheapest kill test:** done here (the growth law is consistent with a positive leading term). The next test, extracting the pole-margin exponent from the P80 tables, should show the drift toward $-8.5$. If it stabilises near $-4$, the dimension heuristic is wrong and the route should be dropped.

### 4. A module from the pure-spinor / curved-βγ side

- **Idea.** S7 found the SO(10) plethystic pattern $10q+(16-1)q^2+(45-\overline{16})q^3$, the shape of a null 10-vector and a spinor with $\slashed y\theta=0$. AABN's partition function is SO(10)-covariant. Cederwall–Palmkvist encode constrained partition functions by Borcherds superalgebras, whose denominator formulas are exactly alternating sums with a positivity mechanism. A curved-βγ or Borcherds-superalgebra realisation would give the module directly.
- **Leverage:** very high if it matches. **Cost:** high, and conventions (light-cone twist) make even the comparison fiddly.
- **Cheapest kill test:** compare $\sum_nq^nA_n$ ($n\le5$, signed classes, `scs`) with AABN's tabulated SO(10) characters (and with Cederwall–Palmkvist's null-cone/pure-spinor superalgebra) after the obvious twist. A mismatch at level 2–3 that no twist fixes kills it cheaply. Complete-intersection super-arc-space models are already dead (S6–S7).

### 5. Combinatorial / crystal model for the heads

- **Cheap probes.**
  - A positive "fermionic" (Rogers–Ramanujan-type) sum for one tight series. The spinor series has no product form (`euler.py`).
  - An OEIS-type lookup of both series.
  - Use Cor. D's monotonicities ($\mu_1$-monotone; anti-monotone in $\mu_4,|\mu_5|$) as constraints on any crystal.
- **Leverage:** a positive formula for even one tight series would point at the module. **Probability:** low. **Cost:** low.

### 6. The Bott-rule concentration as a lever (asked about): no

By Cor. D its signs are automatic. Its concentration at non-dominant weights contains (E) at the swapped weights, so proving it anywhere is as hard as positivity there. Keep it as the acceptance test for items 1–2.

### Housekeeping (orchestrator, not a session)

- Record Cor. D and correct the (S′) sentences (root `STATUS.md`, `positivity_proof/STATUS.md`, `PROOF_POS.md` §7.2/§8).
- Stop spending compute on (S′) or (P) extensions. They are saturated, and they test (E) or its sub-cases.
- Drop "derive the chiralities" from the existence path (L10).
- Mark C4 as verified, not exact, and C10 as tautological.
- Fix the `pole_sum/STATUS.md` header.

## 4. Recommended next session

**Title:** Regge differential: fermion-graded concentration test, then explicit oscillator maps.

**Brief.**

> Work only in a new folder `pole_sum/regge_diff/` and do not commit. Context: `pole_sum/review/REVIEW.md` (§2.2 Corollary D, §3 item 1) and `pole_sum/complex/NOTE.md` §8–§10 (Regge complexes $R(\lambda,j)$, the Bott rule, the fermion window).
>
> 1. **Fermion-graded $\mathcal S_k$.** Write a builder (new file; copy the formula of `pole_sum/sk_fast.py`, do not import its outputs) that carries a fermion-number fugacity $t$: every fermionic factor $\det(1+q^eg)\to\det(1+tq^eg)$, and $[8_v+8_s]\to[8_v+t\,8_s]$. Validate: at $t=1$ it equals `sk_fast` class by class ($k\le8$, doubled grade $\le24$). Build $\widehat{\mathcal S}_k$ by $t$-degree for $k\le12$ to doubled grade ≈30, and $\widehat{\mathcal S}_1=Z_8$ independently from its product formula (not from Theorem Z), as a check.
> 2. **Pre-register, then test.** Before running, write in `STATUS.md` the families of gradings to scan:
>    - (a) parity: sector signs $\varepsilon_k\in\{\pm1\}$, $k\le12$;
>    - (b) fermion-number shift $\delta\in\{-2,\dots,2\}$ with sector offsets $c_k$ either linear or quadratic in $k$ (list the closed forms), or brute force over a bounded range.
>
>    The test is one-degree concentration in the Bott degree, as in `complex/regge_complex.py`'s `conc_degrees`, applied per $t$-graded piece. Classes: the spinor $(\tfrac12;\tfrac12^4)$, $(1;0)$, $(1;1,0,0,0)$, $(\tfrac32;\tfrac12^4)$, and three non-dominant $(\lambda,j)$ with Bott degree 1, 2, 3. Pass: some grading passes every class at every exact grade. Kill: none does. Report which gradings survive, where each dies, and by how much.
> 3. **Only if a grading survives:** construct explicit SO(8)′-equivariant maps of that type between Fock monomials of sectors $k$ and $k-1$ at doubled grade $\le16$. Candidates: the window zero modes, the mode-$k$ Regge oscillator, jet truncation $J_{k-2}(Q_8)\to J_{k-3}(Q_8)$. Check $d^2=0$ and exactness with exact rational ranks, as `complex/toy_check.py` does for rank 1. A bosonic toy first (drop all fermions; check whether the bosonic analogue of Theorem Z and of concentration even hold) is allowed as a warm-up and is informative either way.
> 4. Deliver `NOTE.md` + `STATUS.md` with the outcome. A kill is a valid outcome: document the obstruction (CLAUDE.md rule 2). Do not launch runs longer than about an hour; scripts read no baseline or uplift data.

## 5. Checks run by this review

| script | what | output |
|---|---|---|
| `d5_dictionary_check.py 46 10000000` | Corollary D on every F46 case. $A_n$ is computed only from truncated heads in `data/large/sk_tables/S46_full.json.gz`; $G$ comes from `positivity_proof/results/F46_cases.tsv.gz` | `results/d5_dictionary_check_n46.txt`: image 93 393/93 393 ($j=1,2,3$, $2N\ge1$ and $N=0$); outside 282 471/282 471 ($p=0..3$); 8 s |
| `asymptotic_fit.py` | growth of the tight series against $\dim R^9_n$ (from the partition function); local exponents; free and fixed-$\beta$ fits | `results/asymptotic_fit.txt` |

Both read only formula-built tables and outputs (no baseline, no stored uplifts) and take seconds.
