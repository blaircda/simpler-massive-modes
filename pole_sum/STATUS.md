# pole_sum — closed-form trajectory heads from the Regge poles

Started 2026-11-10 as the computational part of [`../FABLE_ASSESSMENT_NOVEMBER.md`](../FABLE_ASSESSMENT_NOVEMBER.md). That file has the derivation and the reading; this one records what was run.

Status: **restriction half proved (2026-11-27); positivity verified to $n=80$ (2026-11-29), unproved.** This is the project's main line. Step-back review 2026-11-29: [`review/REVIEW.md`](review/REVIEW.md). **Consolidated state (2026-12-02): [`SUMMARY.md`](SUMMARY.md)**; the SO(10)-structure proof search is paused.

**Proof progress (2026-11-26, [`PROOF_A_B.md`](PROOF_A_B.md)).** Proposition A (the SO(9) pole expansion) and Lemma B are now proved, together with S17's residue formula. A corollary is a closed formula for every $r^9_n(N,\mu)$, checked against all 645 308 multiplicities in the data. Given these, the restriction identity of Conjecture C is equivalent to two SO(8)$'$ identities in the $l_2$-graded $\mathcal S_k$, independent of $n$: (Z), the Regge limit of the uplift is exactly S15's $Z_8$, and ($\Pi'_j$), a tail identity. Both are checked to grade 20–22. The truncation $l_2\le N$ is *not* the BGG rule (contrary to the assessment's §3.6). Positivity is untouched.

**Restriction identity proved (2026-11-27).** The three open items of 2026-11-26 are closed:
- **($\Sigma_Z$)** is proved ([`PROOF_Z.md`](PROOF_Z.md) §7.3, Theorem 7.3). The family ($S_r$), $r\le4$, holds as formal series in $y$ and, for $r=4$, analytically on $|q\,y_1y_2y_3y_4|<1$.
  - The functional $\Lambda$ has two elementary relations, a reflection and a $q$-shift (Lemma 7.2). Applied to $F_r$, they give (Ann$_r$) directly.
  - (Ann$_r$) gives a first-order $q$-difference equation in $y_1$, and uniqueness of its solution finishes the proof.
  - $r=4$ is exactly the last case in which the argument closes. No literature input was needed; the Bailey ${}_6\psi_6$ route is now only a remark.
  - Check: `sigma_z_proof_check.py`.
- **The Abel step** is written out (`PROOF_Z.md` §7.0–7.1). It needs no Abel summation: a closed form of the terms (Lemma 7.0) gives the uniform bound $|b_{k,s}|\le C|q|^{|s|/2}$, with $b_{k,s}\to\alpha_s$. Comparing the exhaustions $\{k\le K\}$ and $\{m\le2K\}$ then gives $D(0)=-\sum_{s\ge0}(s+1)\alpha_s$ by dominated convergence. Check: `abel_step_check.py`.
- **($\Pi'_j$)** is proved for every $j>-1$ ([`PROOF_A_B.md`](PROOF_A_B.md) §4.5).
  - Lemma Z2 turns the $l_2$-tails into residue sums with weights $q^{m(j+1)}/\big((1-q^k)(1-q^{m+1-k})\big)$.
  - These weights are symmetric under $k\leftrightarrow m+1-k$, so Lemma Z3's antisymmetry kills every row.
  - The bound $j>-1$ is sharp: at $j=-1$ the tail contains the singlet line, and the function-level identity fails there numerically, as it must.
  - Check: `tail_proof_check.py`.
- With Theorem A and Lemmas R and B, this proves the restriction identity $\mathrm{Res}\,A_n=R^9_n$ at every level ([`PROOF_A_B.md`](PROOF_A_B.md) §4.6). I re-derived the generating-function translation (I) of §4.1 and its partial-fraction split (§4.2) by hand. The factor $\frac1{1-q}$ is the cumulation.
- **What is left of Conjecture C is positivity** (half (a)) and the derivation of the three fitted chiralities.

**(Z) proved except on the singlet line (2026-11-26, [`PROOF_Z.md`](PROOF_Z.md)); the open items of this paragraph were closed 2026-11-27, above.** The method is a contour argument in the fugacity of $l_2$. The residues cancel in pairs under $k\leftrightarrow m+1-k$. The singlet line ($l_2=0$) is a conditionally convergent boundary term. It reduces to one explicit $q$-series identity ($\Sigma_Z$), which holds to 28 digits and is unproved. So the restriction identity now rests on ($\Pi'_j$) and ($\Sigma_Z$). ($\Sigma_Z$) is the $\prod y=1$ case of an identity ($S_4$) in four free variables (§7.1, checked to 30–40 digits). Its rank-1 analogue is the $q$-binomial theorem, and it reduces by induction to one annihilator identity. Unproved.

## Claim under test

Classes $(N;\lambda_8)$, $N=l_1$, $\lambda_8=(l_2,\dots,l_5)$ an SO(8)$'$ weight, $l_2\le N$. Heads $E_n$ of a Regge induction $A_n=T(A_{n-1})+E_n$:

$$E_n(N;\lambda_8)=\delta_{N,0}+\sum_{k\ge2}(-1)^k\,\mathrm{mult}_{\lambda_8}\,[q^{\,n-kN}]\,\mathcal S_k ,$$

$$\mathcal S_k=q^{\lfloor k/2\rfloor+1}\,\frac{(1-q^{k-1})(1-q^k)}{1-q}\prod_{j\ge1,\ j\ne k}\frac{1}{\det_{8_v}(1-q^jg)}\;\Phi_k,$$

$$\Phi_k=\prod_{1\le m<k/2}\det{}_{8_c}\big(1+q^{k/2-m}g\big)\cdot\big[8_v+8_s\big]_{k\ \mathrm{even}}\cdot\prod_{i\ge1}\det{}_{8_s}\big(1+q^{k/2+i}g\big).$$

$\mathcal S_k$ is the SO(8)$'$ lift of $\frac{1-q^k}{1-q}\,c_kR_k$, with $R_k$ the residue of `../uplift_structure/` S17 at the $\alpha^+_{-k}$ pole.

## Scripts

All of them build $\mathcal S_k$ from the formula. They read $r^9$ (`../uplift_structure/data/r9_to40.json`) only to run the induction and to assert $\mathrm{Res}\,A_n=R^9_n$. They import no baseline files and no stored uplifts.

| script | what | output |
|---|---|---|
| `heads_band1.py` | pole 2 only; heads forced for $3N\ge n-1$ (`--extra 1`: $3N\ge n-\tfrac32$) | `results/heads_band1_*.txt` |
| `heads_band2.py` | poles 2, 3; heads forced for $4N\ge n-2$, $N\ge\tfrac12$ (`--c 1`: one step wider) | `results/heads_band2_*.txt` |
| `heads_all_poles.py` | all poles, every $N\ge\tfrac12$; `--kmax K` uses poles $\le K$ and forces only where pole $K+1$ cannot contribute | `results/heads_all_poles_*.txt`, `results/heads_k4_*.txt` |
| `singlet_line.py` | $N=0$: singlet coefficient of $\sum_k(-1)^k[q^n]\mathcal S_k$; reads no data | `results/singlet_line_n20.txt` |
| `sk_fast.py` | library: dominant-weight construction of every $\mathcal S_k$ (2026-11-26) | — |
| `check_sk_fast.py` | `sk_fast.py` against `heads_all_poles.S_k`, class by class | stdout |
| `validate_heads.py` | the pre-registered test below; no ILP | `results/validate_heads_n40.txt` |
| `singlet_line_fast.py` | $N=0$ prediction to $n=40$ with `sk_fast.py`; reads no data | `results/singlet_line_fast_n40.txt` |
| `prop_a_check.py` | Theorem A of `PROOF_A_B.md` (SO(9) pole expansion): starts in `q_spin_D22.json` and in the data, and every multiplicity in the data | `results/prop_a_check_n40.txt` |
| `lemma_b_check.py` | Lemma B, class by class | `results/lemma_b_check_k16.txt` |
| `bgg_check.py` | is the truncation the BGG rule? (no) | `results/bgg_check_n14.txt` |
| `boundary_check.py` | boundary identity for starts, total and per pole; reads no data | `results/boundary_check_n20.txt` |
| `regge_limit_check.py` | (Z): Regge limit of the uplift $=Z_8$; reads no data | `results/regge_limit_check_G44.txt` |
| `remainder_check.py` | ($\Pi_j$), ($\Pi'_j$); reads no data | `results/remainder_check_G40.txt` |
| `z_proof_check.py` | steps of `PROOF_Z.md` (Lemmas Z1, Z3, identity $\Sigma_Z$), as convergent products at numerical $q$; reads no data | `results/z_proof_check.txt` |
| `sigma_z_check.py` | the family ($S_r$) behind ($\Sigma_Z$) (`PROOF_Z.md` §7.3): exact for $r\le3$, generic $y$ for $r=4$ (numerical, pre-proof); reads no data | `results/sigma_z_check.txt` |
| `sigma_z_proof_check.py` | every step of the proof of ($S_r$), $r\le4$ (`PROOF_Z.md` §7.3), exact in $q$ with formal $y$, plus two negative controls; reads no data | `results/sigma_z_proof_check.txt` |
| `abel_step_check.py` | the singlet limit (`PROOF_Z.md` §7.0–7.1): closed form, bound, limit, region decomposition, partial sums $\to q/(1-q)$; reads no data | `results/abel_step_check.txt` |
| `tail_proof_check.py` | the proof of ($\Pi'_j$) (`PROOF_A_B.md` §4.5): residue expansion of tails, row identity, ($\Pi'_j$) as functions on the torus, $j=-1..2$, negative control; reads no data | `results/tail_proof_check.txt` |

"Forced" means the heads in the region are set equal to the formula before the ILP sees the level. Each output line reports the number of forced heads, the number of other heads, the number of weights of the remainder that lie at forced spins (must be 0), and the number of ILP heads there (must be 0).

## Results (2026-11-10)

| poles | forced region | range | result |
|---|---|---|---|
| 2 | $3N\ge n-1$; also $3N\ge n-\tfrac32$ | $n\le40$ | pass, for either ground-state chirality |
| 2, 3 | $4N\ge n-2$ | $n\le40$ | pass with ground states $8_v+8_s$; $8_v+8_c$ fails at $n=6$ |
| 2, 3 | one step wider | — | fails at $n=5$ (pole 4 needed): the region is sharp |
| 2, 3, 4 | $5N>n-3$ | $n\le40$ | pass (16 358 661 of the 543 600 351 heads at $n=40$) |
| all | $N\ge\tfrac12$ | $n\le20$ | pass; the ILP is left only SO(10) singlets |
| all | $N=0$ | $n\le20$ | singlet heads $=1+{}$pole sum (`results/singlet_line_n20.txt`) |

- Chirality variants of $\Phi_k$ (ground, low, high), all poles: `scs` passes to $n=20$; `sss` fails at $n=8$; `ssc` and `scc` fail at $n=6$.
- Singlet heads, $n=1..20$: 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 4, 1, 4, 3, 10, 8, 20, 20.
- Head counts match the invariant of `../uplift_structure/` S1 at every level (e.g. $24\,122+20=N_{20}-N_{19}$).

## Not done

- ~~All poles beyond $n=20$~~ Done (2026-11-26): passes to $n=40$, see below.
- ~~Positivity beyond the data, $n>40$~~ Done (2026-11-27; extended to $n\le80$ on 2026-11-29 in [`data_run/`](data_run/STATUS.md)): a pre-registered scan passes at every $n\le70$, and restriction is checked against the closed-form $r^9_n$ to $n=60$, with no data read ([`positivity_scan/STATUS.md`](positivity_scan/STATUS.md)). The tightest classes are the $N=\tfrac12$ spinor $(\tfrac12,\tfrac12,\tfrac12,\tfrac12)$ [note 2026-12-04: the chirality-merged class $(\tfrac12;\tfrac12^3,\pm\tfrac12)$, the sum of both signed classes, as in all "spinor" tight series of `data_run/`; both chiralities are separately $\ge0$ for $n\le80$, `../audit_followup/hygiene/results/spinor_merged.txt`] and the singlet line, both sums over every pole. Their cancellation margin shrinks like $n^{-4}$. (Note 2026-12-04, audit hygiene: $n^{-4}$ is the local log-log slope of the pole margin at $n\le70$, not a stable exponent; the residue margin falls faster than any power to $n=160$, and $E$ grows like $e^{c\sqrt n}$, not exponentially. See `SUMMARY.md` §3 and §7.5.)
- ~~A direct check of the SO(9) pole expansion against `q_spin_D22.json`~~ Done, and proved (2026-11-26, `PROOF_A_B.md`).
- ~~The restriction identity~~ Done (2026-11-27): proved, `PROOF_A_B.md` §4.6 with `PROOF_Z.md` §7.
- Any proof of positivity. First attempt 2026-11-27 ([`positivity_proof/STATUS.md`](positivity_proof/STATUS.md)), not proved.
  - Proved: existence needs only $A_n=[q^{n-N}]H_{N+1}\ge0$, which is weaker than head positivity, though the two coincide at the edge $N=l_2$, where both tight classes sit (Prop. 1).
  - Proved: every edge head with $l_2>0$ is $\sum_m(-1)^mq^{ml}V_m$ with each $V_m$ a manifestly positive Fock product (Cor. 4).
  - Ruled out: termwise or paired positivity; band domination, which fails on a small-spin core at every $n$; concavity along trajectories; and freeness over $\mathrm{Sym}(q\cdot10)$.
  - Follow-up (same day): no sign-reversing involution was found.
    - Ruled out: involutions that keep one removed mode fixed, and involutions local in $(m,k)$.
    - Proved (Prop. 5, via parabolic BGG): the full alternating sum $\Psi_l$ equals the heads at $\nu_1\le l$ and $\epsilon(w)G_l(\lambda')$ outside the truncation.
    - Observed: a new sign rule (S), $G_N(\lambda)\le0$ whenever $l_3(\lambda)>N$. It holds on 2 915 cases for $n\le30$, none positive. Any involution or cohomology proof must prove (S) as well.
  - Data run 2026-11-28 ([`data_run/STATUS.md`](data_run/STATUS.md)):
    - **(S) is false.** First counterexample: $n=19$, $N=\tfrac12$, $\lambda=(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$, $G=+2$.
    - Prop. 5's sign is $\epsilon(w)=(-1)^j$, not always $-1$. **(S′), $\epsilon G\ge0$ on the BGG image**, has 0 violations: 100 929 cases with $n\le60$ (window) and 14 352 with $n\le30$ (full). It was found post hoc. (Superseded by Corollary D, review 2026-11-29: (S′) is $A_n\ge0$ at dominant wall weights, implied by head positivity.)
    - The tight series are non-negative and exact to $n=160$ (spinor) and $n=130$ (singlet). **The pre-registered positivity scan passes to $n=80$** (independent streaming builder; $n\le70$ records equal the committed scan; the singlet line equals the residue-form series at all 80 levels). $r^9_n$ from the closed form is verified to $n=70$, including against GMSZ.
    - 2026-11-29: Prop. 5's sign is derived as $\epsilon(w)=(-1)^j$ (`positivity_proof/PROOF_POS.md` §7.1). **(S′) passes a pre-registered full-ball test to $n=46$**: 0 violations among 68 354 image cases, 29 933 of them new ([`positivity_proof/STATUS.md`](positivity_proof/STATUS.md)).
  - Complex search 2026-11-29 ([`complex/STATUS.md`](complex/STATUS.md)): no complex found. Concentration at $m=2$ survives every test; top-degree concentration and parabolic freeness are ruled out. The lead is a Cousin complex on $OG(2,10)$. Second pass (same day): every block is an verified localization on $\mathrm{Fl}(1,2;V)$; the bigraded and Bott-rule tests pass; the obstruction is a fermion window in the Regge ($z$) direction, so no honest sheaf exists on that space.
  - Step-back review 2026-11-29 ([`review/STATUS.md`](review/STATUS.md)): **Corollary D**, $G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda')$ with $f$ the uplift extended by $W(D_5)$ antisymmetry (verified on all 375 864 F46 cases). So (S′) and (X) are statements about $A$, and the untruncated pole sum is the table of unit-step differences of $A$ along the five coordinate directions. The block formula of `complex/fpmatch.py` is verified (factor multisets through $q^{34}$), not an exact identity; `regge_complex.py`'s 18 595 sanity check is tautological. Recommended next: the Regge differential, opening with a fermion-number-graded concentration kill test (REVIEW §4).
  - Regge-differential kill test 2026-11-29 ([`regge_diff/STATUS.md`](regge_diff/STATUS.md)): **KILL**. No fermion-number (or boson-number, per the mini-review [`review_regge_diff/MINI_REVIEW.md`](review_regge_diff/MINI_REVIEW.md)) grading gives one-degree concentration; the decisive deaths are single states at doubled grades 7 and 9. Route 1 is demoted. Next: a torus-level test (Lemma Z1 spectral-flow charge; concentration plus GKM), with the cheap AABN pure-spinor character comparison alongside.
  - 2026-12-02: **torus-level Lemma Z1 test** ([`torus_z1/STATUS.md`](torus_z1/STATUS.md)): KILL; four single states rule out every charge $h\,n_h+\beta N_B+a_2N_2$ (and BGG-generator twists). Only $Q^*=n_h-N_2$ passes GKM; Theorem Z refines by it (remark in `PROOF_Z.md`). **AABN comparison** ([`aabn/STATUS.md`](aabn/STATUS.md)): KILL at every massive level; route 4 dormant. Mini-review ([`review_torus_aabn/MINI_REVIEW.md`](review_torus_aabn/MINI_REVIEW.md)): both sound; recommends pausing the proof search and writing a consolidation `SUMMARY.md`.
- A derivation of the three chiralities, which are fitted at $n\le8$.

## Pre-registered test: all poles, every spin $N\ge\tfrac12$, $n\le40$ (written 2026-11-26, before running)

Script `validate_heads.py` (new). It builds every $\mathcal S_k$ by a dominant-weight implementation (`sk_fast.py`), with the chiralities fixed at `scs`, which were fitted at $n\le8$ and are not re-fitted. It uses no ILP. At each level $n=1,\dots,40$ (data `r9_to40.json`):

1. Every SO(10) class $(N;\lambda_8)$, $N\ge\tfrac12$, of the truncated pole sum is $\ge0$.
2. $\rho_n-\mathrm{Res}(\text{those heads})\ge0$ at every SO(9) weight.
3. That remainder vanishes at every SO(9) weight except the singlet. Its singlet multiplicity is then the number of SO(10) singlet heads.
4. $\mathrm{Res}\,A_n=R^9_n$, asserted.

**Pass**: 1–3 hold at every $n\le40$. **Stop at the first failure** and record which condition failed, where, and by how much. The $N=0$ formula ("$1+{}$pole sum") is not part of the criterion: if 1–3 pass, the singlet heads are whatever the remainder says, which is all existence needs. The singlet counts are recorded and compared with `singlet_line.py` where available.

Before the run, `sk_fast.py` must agree class by class with `heads_band1.py`/`heads_all_poles.py` on $\mathcal S_k$ for $k\le6$ at low grade.

### Result (2026-11-26): **pass at every $n\le40$**

`results/validate_heads_n40.txt`; 20 min, almost all of it building $\mathcal S_k$ for $k=2..39$.
- `check_sk_fast.py 10 7`: `sk_fast.py` agrees class by class with the original construction ($k=2..7$, every doubled grade to $20-k$); the dimension of every grade is also checked against an independent scalar recurrence inside `sk_fast.py`.
- Conditions 1–3 hold at every level $n\le40$. At $n=40$ the pole sum gives 543 570 173 heads with up to 39 poles contributing, and the remainder is exactly 30 178 SO(9) singlets: $543\,570\,173+30\,178=543\,600\,351=N_{40}-N_{39}$.
- This includes $n=34$–40, where the extremal-lift pattern (S11) and the cumulative route (S12) broke, and the low-spin region where up to 39 poles cancel.
- Singlet heads, $n=1..40$: 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 4, 1, 4, 3, 10, 8, 20, 20, 41, 42, 78, 93, 166, 206, 331, 431, 676, 894, 1363, 1846, 2751, 3764, 5509, 7595, 10990, 15198, 21755, 30178.
- **The singlets are predicted too** (`singlet_line_fast.py`, `results/singlet_line_fast_n40.txt`, 50 min, reads no data): $1+\sum_k(-1)^k\,\mathrm{mult}_{\rm singlet}[q^n]\mathcal S_k$ equals the singlet count above at every $n\le40$. At $n=40$ that is 30 178, from an alternating sum over 39 poles.
- So for every $n\le40$ the pole sum, plus a number of singlets read off from the data, is a non-negative uplift of $R^9_n$, obtained with no ILP and no choices; with the singlet line, Conjecture C (including $\delta_{N,0}$) reproduces the whole uplift from the formula alone. The only fitted input is the three chiralities ($n\le8$).

What the pass does and does not show.
- The restriction identity is a mathematical statement (Proposition A, Lemma B, the truncation). The pass verifies it numerically to $n=40$; it is not a proof.
- The substantive new evidence is positivity: every truncated pole sum is $\ge0$ at every $N\ge\tfrac12$, $n\le40$, including where the alternating series has heavy cancellation.
- Nothing here is evidence beyond $n=40$. The project has seen a pattern hold to $n=33$ and break at 34.

## Code notes

- `heads_band1.py` holds the shared helpers (weight arithmetic, D4 decomposition); the other scripts import from it.
- The scripts print to stdout; the files in `results/` are captured output.
