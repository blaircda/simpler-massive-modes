# pole_sum — state of the programme (consolidation, 2026-12-02)

A self-contained summary of what the pole-sum line has proved, verified and ruled out. No new computation was done for it. Every claim points to a proof section or to a script and its result file in this directory (paths relative to `pole_sum/`). Tags: **proved** (written proof, with an executed check), **verified** (exact computation over a stated range), **argument** (reasoning, not computed), **refuted** (explicit counterexample).

**One-line state.** (Independently audited 2026-12-03, `../AUDIT_0312.md`; follow-up 2026-12-04 in `../audit_followup/`.) The restriction half of Conjecture C is proved at every level. Positivity is verified to $n=80$ and unproved. Every proof route that had a cheap falsifier has been killed. The SO(10)-structure proof search is paused. So existence of the III.B uplift is **established for $n\le80$** (restriction proved, $A_n\ge0$ verified) and **open beyond**; the crux is positivity at the edge classes $(0;0)$ and $(\tfrac12;\tfrac12^4)$. The constructive alternative (`../constructive/`, 2026-12-02: manifestly positive SO(10) modules over the null cone) is paused too: the bosonic arc space works, but every fermionic completion died, the best (χ-screen V5) at $n=8$, with χ<0 at the singlet line and an excess (+1) at the spinor class.

## 1. Setup

**The minimal III.B scheme** (Bars, hep-th/9503228, §III.B). Let $r^9_n$ be the SO(9) content of the level-$n$ IIA states, defined by $[q^n]\,cP=256\otimes r^9_n$ for the light-cone Fock space $P$ with ground states $c=8_v+8_c$ (`PROOF_A_B.md` §1). Put $R^9_n=\sum_{i\le n}r^9_i$. **Existence** at level $n$ means that there is a genuine (non-negative) SO(10) character $R^{10}_n$ with

$$R^{10}_n\downarrow_{SO(9)}=R^9_n .$$

The goal is existence for every $n$.

**Conjecture C** (`STATUS.md`, "Claim under test"). An SO(10) weight is $(N;\lambda)$, with $N=l_1$ and $\lambda=(l_2,l_3,l_4,l_5)$ a dominant SO(8)$'$ weight. It is SO(10)-dominant iff $l_2\le N$ (the truncation). For $k\ge2$ put

$$\mathcal S_k=q^{\lfloor k/2\rfloor+1}\,\frac{(1-q^{k-1})(1-q^k)}{1-q}\prod_{j\ge1,\ j\ne k}\frac{1}{\det_{8_v}(1-q^jg)}\;\Phi_k ,$$

$$\Phi_k=\prod_{1\le m<k/2}\det{}_{8_c}\big(1+q^{k/2-m}g\big)\cdot\big[8_v+8_s\big]_{k\ \mathrm{even}}\cdot\prod_{i\ge1}\det{}_{8_s}\big(1+q^{k/2+i}g\big).$$

The three spinor chiralities (ground $8_s$, window $8_c$, high $8_s$; "`scs`") were fitted at $n\le8$. Of the four variants tested, only `scs` passes to $n=20$; `sss` fails at $n=8$, and `ssc` and `scc` at $n=6$ (`STATUS.md`, Results). The **heads** at a dominant class are

$$E_n(N;\lambda)=\delta_{N,0}+\sum_{k\ge2}(-1)^k\,\mathrm{mult}_\lambda\,[q^{\,n-kN}]\,\mathcal S_k ,$$

and the uplift is the Regge induction $A_n=T(A_{n-1})+E_n$, where $T$ moves $(N;\lambda)\to(N+1;\lambda)$. **Conjecture C:** $A_n$ is an uplift of $R^9_n$, i.e. (b) $\mathrm{Res}\,A_n=R^9_n$ and (a) $E_n\ge0$. The fitted chiralities are not a gap for existence: $A_n$ is *defined* with `scs`, and (b) is proved for that choice (`review/REVIEW.md` L10).

**Notation** (`positivity_proof/PROOF_POS.md` §1, `PROOF_Z.md` §1). $\widehat{\mathcal S}_k=\mathcal S_k/(1-q^{k-1})$ and $\widehat{\mathcal S}_1=Z_8=q\prod_{k\ge2}\det_{8_v}(1-q^kg)^{-1}\prod_{k\ge1}\det_{8_s}(1+q^{k+1/2}g)$. Further,

$$H_j(\lambda)=-\sum_{k\ge1}(-1)^k\,q^{(k-1)j}\,\widehat{\mathcal S}_k(\lambda),\qquad G_N(\lambda)=\sum_{k\ge2}(-1)^kq^{(k-1)N}\mathcal S_k(\lambda)=H_{N+1}(\lambda)-H_N(\lambda).$$

Here $G_N$ is the untruncated pole sum, and $E_n(N;\lambda)=[q^{n-N}]G_N(\lambda)$ for $2N\ge1$.

**The reduction.** With restriction proved (§2), the uplift exists at level $n$ as soon as $A_n\ge0$. By Prop. 1, $A_n(N;\lambda)=[q^{n-N}]H_{N+1}(\lambda)$ for every class, singlet included. Three targets (`review/REVIEW.md` §2.1):
- **(H)** head positivity: $E_n\ge0$ at every dominant class (Conjecture C(a));
- **(E)** $A_n\ge0$ at every dominant weight, i.e. $H_j(\lambda)\ge0$ for $j\ge l_2+1$. This is exactly what existence needs from this uplift;
- **(Edge)** $A_n=E_n\ge0$ at the edge classes $N=l_2$.

(H) $\Rightarrow$ (E) $\Rightarrow$ (Edge). Both implications are strict as statements, but both tight classes are edge classes: the $N=\tfrac12$ spinor $(\tfrac12;\tfrac12^4)$ and the singlet line $N=0$. These have the two lowest regular $\rho_{10}$-shifted weights. So a proof of any of the three must handle the same two all-pole alternating sums. (E) is sufficient for existence, not necessary: another uplift might exist where $A_n$ fails.

*Naming.* In Conjecture C, half (a) is positivity and half (b) is restriction. In `../uplift_structure/` S5–S6 the Regge-continuation conjecture uses (a) for $\rho_n=r^9_n-S(\mathrm{top}A_{n-1})\ge0$ and (b) for liftability of $\rho_n$. §6 uses the second meaning.

## 2. Proved

| result | statement | proof | check (script → result) |
|---|---|---|---|
| Theorem A, Cor. A1 | SO(9) pole expansion; closed form $r^9_n(N,\mu)=\sum_{k\ge1}(-1)^{k-1}\mathrm{mult}_\mu[q^{n-kN}]\frac{q^{k(k-1)/2}}{(q;q)_{k-1}}R_k$, with $R_k$ the S17 Fock spaces (Lemma R) | `PROOF_A_B.md` §2, §2.3 | `prop_a_check.py` → `results/prop_a_check_n40.txt` (645 308 multiplicities) |
| Lemma B | $\mathrm{Res}^{SO(8)'}_{SO(7)}\mathcal S_k=\frac{1-q^k}{1-q}c_kR_k$, $c_k=q^{(k-1)(k-2)/2}/(q;q)_{k-2}$ | `PROOF_A_B.md` §3 | `lemma_b_check.py` → `results/lemma_b_check_k16.txt` |
| Theorem Z | $H_{l_2}(\lambda)=\delta_{\lambda,0}\frac q{1-q}$ for every class: the Regge limit of $A$ is $Z_8$ | `PROOF_Z.md` §3–6 (Lemmas Z1–Z3; $l_2>0$); §7 (singlet) | `z_proof_check.py` → `results/z_proof_check.txt`; `regge_limit_check.py` → `results/regge_limit_check_G44.txt` |
| singlet limit | the conditionally convergent double sum at $l_2=0$ equals $-\sum_s(s+1)\alpha_s$, by dominated convergence | `PROOF_Z.md` §7.0–7.1 | `abel_step_check.py` → `results/abel_step_check.txt` |
| ($S_r$), $r\le4$; hence ($\Sigma_Z$) | $\Lambda[F_r]=P_r$ formally; for $r=4$ also on $|q\,y_1y_2y_3y_4|<1$ | `PROOF_Z.md` §7.2–7.3 (Theorem 7.3) | `sigma_z_proof_check.py` → `results/sigma_z_proof_check.txt` (two negative controls fail as required) |
| ($\Pi'_j$), $j>-1$ | the $l_2$-tail identity; sharp at $j=-1$ | `PROOF_A_B.md` §4.5 | `tail_proof_check.py` → `results/tail_proof_check.txt` |
| **restriction** | $\mathrm{Res}\,A_n=R^9_n$ for every $n\ge1$, as virtual characters | `PROOF_A_B.md` §4.6 | §3 below (data to 40, closed form to 60) |
| Prop. 1 | $G_N=H_{N+1}-H_N$; $A_n(N;\lambda)=[q^{n-N}]H_{N+1}(\lambda)$; $H_j\to Z_8$ | `PROOF_POS.md` §1 | `reform_check.py` → `positivity_proof/results/reform_check_n40.txt` |
| Prop. 2, Lemma 3 | residue expansion of $G_{l+\delta}(l,\nu)$, $l>0$; each $(-1)^{m-2k}b(m,k)$ is a positive Fock product | `PROOF_POS.md` §2–3 | `residue_check.py` → `positivity_proof/results/residue_check_G24.txt` |
| Cor. 4 | every edge head with $l_2>0$ is $[q^{n-l}]\sum_{m\ge2}(-1)^mq^{ml}V_m$, each $V_m$ manifestly positive (the singlet, $l=0$, is not covered) | `PROOF_POS.md` §3 | as above |
| Prop. 5 | $\Psi_l(\nu)=E$ for $\nu_1\le l$; $0$ if $v$ singular; else $\Psi_l(\nu)=(-1)^jG_l(\lambda')$, sign $\det w=(-1)^j$ (corrected 2026-11-29; the first version had $-1$) | `PROOF_POS.md` §7.1 | `probe_bgg.py`, `check_bgg_sign.py` → `positivity_proof/results/{probe_bgg_G18,check_bgg_sign}.txt` |
| GL(2) swap | $H_j(l;\nu)=-q^{l-j}H_l(j;\nu)$ for $j,l>0$ | `complex/NOTE.md` §4(b) | `complex/gl2_swap_check.py` → `complex/results/gl2_swap_check.txt` (4 200/4 200) |
| **Corollary D** | $G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda')$ for every $l_2'>N$, with $f_n$ the $W(D_5)$-antisymmetric extension of $A_n$ in $\rho_{10}$-shifted coordinates | **proved** for every $N\ge0$ (2026-12-04: full written proof incl. $N=0$ in `positivity_proof/PROOF_POS.md` §7.2a, from the audit `../AUDIT_0312.md` §3.4, re-derived and checked in `../audit_followup/proofs/`) | `review/d5_dictionary_check.py` → `review/results/d5_dictionary_check_n46.txt`: **375 864/375 864** F46 cases, $n\le46$, $N=0$ included |

Corollary D is in `review/REVIEW.md` §2.2 and `PROOF_POS.md` §7.2. Its content: the untruncated pole sum is the table of unit-step differences of $A$ along the five coordinate directions, and the truncation keeps the $\mu_1$ direction. On the BGG image, $(-1)^jG=A_n(\mu)$ at a dominant weight on the wall $\mu_2=\mu_3$, $\mu_3=\mu_4$ or $\mu_4=|\mu_5|$ ($j=1,2,3$).

Negative result proved alongside: **the truncation is not the BGG rule**. At $n=2$, $U_2(0;8_v)=1$ although $(0;1,0,0,0)+\rho$ is singular (`PROOF_A_B.md` §5; `bgg_check.py` → `results/bgg_check_n14.txt`).

## 3. Verified, not proved

| claim | range | script | result file |
|---|---|---|---|
| heads $\ge0$ and $\mathrm{Res}\,A_n=R^9_n$ against the data; singlet line predicted | $n\le40$ | `validate_heads.py`, `singlet_line_fast.py` | `results/validate_heads_n40.txt`, `results/singlet_line_fast_n40.txt` |
| **(P)** no negative class with $2N\ge1$ (merged or signed $l_5$), singlet line $\ge0$; minimum head 1 at every level | $n\le70$ | `positivity_scan/scan.py` | `positivity_scan/results/scan_n70.{txt,jsonl}` |
| **(P80)** the same, independent streaming builder: 39 128 classes at $n=80$, min 1, singlet $7\,994\,762\,189$; $n\le70$ records identical to the scan; singlet line equal to the residue form at all 80 levels | $n\le80$ | `data_run/s_rule.py --nmax 80 --delta 0` | `data_run/results/P80_P.jsonl`, `P80_compare_scan.txt`, `P80_vs_tight_singlet.txt` |
| restriction with no data read ($r^9_n$ from Cor. A1) | $n\le60$ | `positivity_scan/restriction_check.py` | `positivity_scan/results/restriction_check_n60.txt` |
| Cor. A1 $r^9_n$ non-negative; equal to the data, the partition function, and 315 561 GMSZ entries ($41\le n\le70$) | $n\le70$ | `data_run/r9_closed.py`, `verify_r9.py` | `data_run/results/r9_closed_n70_verify.txt`, `gmsz_big_vs_closed70.txt` |
| **tight series** from the residue form (no $\mathcal S_k$, 3-prime CRT): no negative value; equal to the $n\le70$ reference | spinor $n\le160$, singlet $n\le130$ | `data_run/tight.py` | `data_run/results/tight_n160.json`, `tight_n160_analyze.txt` |
| growth: of $\beta\in\{11.25,20,22.5,25\}$ in $\ln(E/\dim R^9_n)+\beta\ln n=c_0+c_1/\sqrt n+c_2/n$, $\beta=22.5=\dim SO(10)/2$ fits best (max residual $5.0\times10^{-5}$ spinor, $6.5\times10^{-5}$ singlet; $c_1\approx-190$); free local exponent still drifting ($-15.9$ spinor at $n=160$) | as above | `review/asymptotic_fit.py` | `review/results/asymptotic_fit.txt` |
| **Bott rule**: each Regge complex $R(\lambda,j)$ ($\widehat{\mathcal S}_k$ in degree $k-1$) has one-degree concentration at every grade, in the SO(10) Bott degree of $(j-1;\lambda)+\rho_{10}$; exact iff singular. Signs follow from Cor. D; the concentration (rank inequalities) does not | 58 229/58 230 pairs, $n\le46$, $j\le l_2+3$. The exception is a grade-range artefact of the script's loop bound; with all table-exact grades, 127 994/127 995, the one remaining case the next edge class with the same pattern (`../audit_followup/hygiene/STATUS.md` §4) | `complex/regge_complex.py` | `complex/results/regge_complex_n46.txt` |
| **Regge tails** $T_K(j)=\sum_{k\ge K}(-1)^{k-K}q^{(k-1)j}[\lambda]\widehat{\mathcal S}_k\ge0$, $K\ge2$; spinor margin $T_2/(q^j\widehat{\mathcal S}_2)$ falls 0.625→0.259 ($n=8\to44$) | 67 510 tests, $n\le46$ | `complex/regge_tails.py` | `complex/results/regge_tails_n46.txt` |
| cohomology placement at $m=2$ is allowed by the rank inequalities on the Cor. 4 terms | 430/430 pairs; spinor to doubled grade 234, singlet 227 | `complex/profile.py`, `profile_tight.py` | `complex/results/profile_G30.txt`, `profile_tight_*.txt` |
| Fl Cousin signs and total-degree concentration (the block formula $b(m,k)=q^{1-(k-1)k'}\mathrm{LC}(k,k')$ itself is now **proved for all $(m,k)$**, 2026-12-04, `complex/NOTE.md` §6, `../audit_followup/proofs/fpmatch_proof.py`) | block formula originally verified $m\le14$ through $q^{34}$; 454/454 pairs | `complex/fpmatch.py`, `bigraded.py` | `complex/results/fpmatch_M14.txt`, `bigraded_G30.txt` |

Local observations, not laws: the pole margin $E/\max_k|t_k|$ has local log-log slope about $-4$ at $n\le70$ (`positivity_scan/margin.py` → `positivity_scan/results/margin_n70.txt`), and the residue margin falls faster than any power (`tight_n160_analyze.txt`). REVIEW §3 item 3 explains both as properties of the expansions, not of $E$: the dimension heuristic predicts the pole margin drifting toward $n^{-8.5}$.

## 4. No-go results

Each entry states what is excluded, the decisive witness, and what is *not* excluded. Type: **[entry]** a single exact computed value; **[table proof]** a proof from a few table entries, valid for the whole stated family; **[argument]**.

1. **The sign rule (S): refuted** [entry]. (S) claimed $G_N(\lambda)\le0$ whenever $l_3(\lambda)>N$, $2N\ge1$. Witness: $n=19$, $N=\tfrac12$, $\lambda=(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$, $G=+2$, with per-pole terms $+2,-42,+74,-44,+14,-2$ for $k=2..7$ (`data_run/s_rule.py` → `data_run/results/testW20_S.jsonl`; recomputed by `data_run/verify_n0_case.py` with the committed `sk_fast.py`). Cause: Prop. 5's sign is $(-1)^j$, and this class is $j=2$. Excludes any proof that would establish (S). Does not touch (S′).
2. **(S′) is a restatement, not a constraint** (via Cor. D). (S′) says $(-1)^jG_N(\lambda')\ge0$ on the BGG image $I_N$. By Cor. D this is $A_n\ge0$ at dominant weights on three walls. The (S) witness is $A_{19}$ at the edge class $(\tfrac52;\tfrac52,\tfrac52,\tfrac52,\tfrac12)$. So (S′) is implied by (H) and (E), and "an involution must also prove (S′)" adds no difficulty (`review/REVIEW.md` §2.2–2.3). Its 0-violation records (`positivity_proof/results/F46_analyze.txt`, $n\le46$ full ball; `data_run/results/W60_analyze.txt`, $n\le60$ window) re-test a consequence of P80. (Cor. D is now proved for every $N\ge0$, 2026-12-04.)
3. **Local positivity routes** (`PROOF_POS.md` §4, §7.3–7.4).
   - *Termwise/paired positivity of Cor. 4* [table proof]: spinor at $n=5$ (doubled grade 9) has $m=2,3,4$ terms $4,-7,3$; grouping by $s=m-2k$, $P_1>P_0$ from doubled grade 13 (`residue_check.py` (3) → `residue_check_G24.txt`).
   - *Leibniz/band domination in $k$* [entries]: 363 of 23 005 classes fail at $n=70$, all with $2N\le11$, and the failing core grows like $n/6$ (`explore_leibniz.py` → `positivity_proof/results/leibniz_n70.txt`). Band arguments can cover only $N\gtrsim n/12$, never the tight classes.
   - *Concavity along trajectories* [entry]: spinor, $E=1\to4$ at $n=8$; 1 501/23 426 failures for $n\le40$ (`explore_concav.py` → `concavity_n40.txt`).
   - *Freeness over $\mathrm{Sym}(q\cdot10)$* [entries]: $W^{10}_d$ has negative entries at every $d=3..23$, including chirality-independent singlets $-1$ ($d=7$) to $-27$ ($d=23$) (`w10_check.py` → `w10_check_d23.txt`).
   - *Involutions* [table proof]: those fixing one removed boson mode fail on every tested class (spinor: fixed $k'=3$ block $-1$ at doubled grade 7), and block-local ones fail (spinor at grade 9: $(3,1)$ contributes $-4$ to be matched against three different blocks) (`involution_check.py` → `involution_check_G30.txt`).
   - *Complex placements* [entries]: cohomology in the top $m$-degree fails (spinor, doubled grade 11); parabolic freeness fails (spinor, doubled grade 7) (`complex/results/profile_G30.txt`, `parafree_G20.txt`).
   - None of these excludes a non-local or cohomological mechanism.
4. **No honest sheaf on $\mathrm{Fl}(1,2;V)$** [argument] (`complex/NOTE.md` §9; REVIEW C9). The blocks match the light-cone integrand on $\mathrm{Fl}(1,2;V)$ exactly up to a bilinear monomial, but the fermion window does not. Along the T-curve from $(e_k;\langle e_k,e_{k'}\rangle)$ to $(e_j;\langle e_j,e_{k'}\rangle)$ with $t_j=t_k$, the fibres differ by
   $$\prod_{k\le i<j}\big(1+t_it_k^{-1}(t_kt_{k'})^{1/2}y\big)\ne1,$$
   which no line-bundle twist absorbs. So no $T_V$-equivariant K-class has the blocks as localizations in the natural lift. With $\mathbb C^*_q$ alone the class is virtual. Not excluded: an unnatural lift of the window weights, and bases with spectral flow built in (Sato or affine Grassmannian).
5. **regge_diff kill** [table proof] (`regge_diff/STATUS.md`, `NOTE.md` §2–3; mini-review `review_regge_diff/MINI_REVIEW.md`). Excluded: any SO(8)$'$-equivariant, grade-preserving differential on $R(\lambda,j)$ that is homogeneous in a linear charge $a\,n_c+h\,n_h+g\,n_g$ (window, high and ground fermions), with arbitrary universal integer sector offsets, giving one-degree concentration in the Bott degree. Both fermion-number conventions die at doubled grade 9 (`regge_diff/conc_test.py` → `regge_diff/results/conc_test_P30.txt`). Witnesses:
   - spinor A± at $p=7$: one $Z_8$ high-fermion state against the one $8_s$ ground state of $\widehat{\mathcal S}_2$, which forces $b_2=0$;
   - $(\tfrac32,\tfrac12,\tfrac12,\pm\tfrac12)$, $j=\tfrac12$, $p=9$: the two $l_5$ chiralities force $b_3-b_2=-2$ and $0$;
   - linear charges: $h=g$ (A± against C), $a=0$ (E±), $h=0$ (E− at $p=11$).

   Parity is vacuous: fermion parity is fixed by the D4 class (82 872/82 872 entries). Pure boson number and per-mode occupation also die, by hand: C at $p=8$ forces $b_2=1$ while A+ at $p=7$ forces $b_2=0$ (mini-review §3). Class-dependent offsets die only numerically, in the conventions tested. Not excluded: mixed charges with $h=g+\beta$ (no natural map attached), filtered/spectral-sequence differentials, odd maps of mixed charge (Dirac/Clifford type), complexes on modified terms ($W_k$).
6. **torus_z1 kill, scope corrected 2026-12-04** [table proof for $a_2=0$; proxy only for $a_2\ne0$] (`torus_z1/`; `qstar_filter/NOTE.md` §2; `qstar_filter/review/MINI_REVIEW.md` §3). Excluded: any Regge differential homogeneous in an SO(8)$'$-invariant charge $h\,n_h+\beta N_B+c\,\ell$, with any integer offsets. The witnesses are A+ $p=7,11$, C $p=8$ and A− $p=9$ at $a_2=0$, which force $h=\beta=0$ (`torus_z1/results/explain_P30.txt`). For charges that see the spectral-flow charge $N_2$ of Lemma Z1 ($a_2\ne0$), the original four-state proof applied only to the $K_8$-projected (virtual) pieces. Highest-weight vectors are not $Q$-homogeneous, so the honest condition is the $E_1$ pairing (H) of `qstar_filter`, in which equalities become inequalities. That condition is passed to $p=30$ by the homogeneous $Q^*=n_h-N_2$ with $b_k=c(k-1)$ for every even $c\ge4$, and by 12 of the 49 family charges (all with $|a_2|=1$; `qstar_filter/review/review_checks.txt` (3), re-run by the orchestrator). **No homogeneous or filtered $N_2$-graded Regge differential is excluded by counting.** Kept [argument]: only SO(8)$'$-invariant charges (up to $\delta X$) grade the class multiplicity spaces. Not excluded: everything $N_2$-graded; filtered and Dirac-type maps. A falsifier for this route now needs explicit maps (solving for all equivariant $Q^*$-filtered maps at small grade), not counting.
7. **AABN kill and the Cederwall–Palmkvist obstruction** (`aabn/STATUS.md`, `NOTE.md`; mini-review §3–4).
   - *AABN* [entries]: of 1 400 pre-registered (observable, series, chirality, sign, shift, factor) combinations, 0 agree with $A_n$ at any level $h\ge1$ (`aabn/compare_sage.py` → `aabn/results_compare.txt`). Decisive: $Z_h(\pm1)=0$ for $1\le h\le5$, so O1 and O2 vanish while $A_1=1$. O3 and O4 are the $\tau$-symmetric inverse free factor, and O5 is negative virtual. The transcription is checked (0/284 dimension mismatches; AABN's light-cone claim reproduced for $h\le5$, `aabn/results_lc_check.txt`). Reason [argument]: AABN's SO(10) is Wick-rotated 10D Lorentz, not the 11D little group. Its only SO(10)-equivariant invariant, the $t=1$ supertrace, vanishes at massive levels. Not excluded: $t\to q^\alpha$ regradings, and on-shell fixed-mass βγ modules.
   - *Cederwall–Palmkvist superalgebras* [table proof]: a denominator $Z^{-1}=\prod_p(1-t^p)^{(-1)^{p+1}R_p}$ with genuine $R_p$ has $\mathrm{PL}(Z)=\sum_p(-1)^{p+1}R_pt^p$, one sign per degree. Ours has mixed signs:
     $$\mathrm{PL}\Big(\sum_nA_nq^{n-1}\Big)=10\,q+(16-1)\,q^2+(45-\overline{16})\,q^3+\cdots$$
     (`aabn/pl_aside_sage.py` → `aabn/results_pl_aside.txt`). This excludes single-graded realisations with $q$-degree equal to algebra degree. Bigradings are not excluded. Route 4 is dormant: no candidate module, data source or cheap test.

## 5. Side results

**$Q^*$ refines Theorem Z** (the GKM congruence $W_k/W_{m+1-k}=-\tau^{4(k'-k)}$ is now **proved for all $(m,k)$**, 2026-12-04, `PROOF_Z.md` §6 remark; the class-level $Q^*$ Theorem Z remains a proof sketch). With $Q^*=n_h-N_2$ and offsets $b_k=4(k-1)$, the $Q^*$-graded $H_{l_2}=0$ holds on 59/59 singular conditions to doubled grade 30; the control $b_k=-4(k-1)$ fails all 59 (`torus_z1/qstar_check.py` → `torus_z1/results/qstar_check_P30.txt`). $Q^*$ is the unique one of 145 charges satisfying the adjacent-sector GKM congruences (36/36 pairs, $\delta=4$; `gkm_check.py` → `torus_z1/results/gkm_check.txt`). Its \"85/109 concentration failures\" were a $K_8$-proxy result; under the honest $E_1$ condition it passes (correction 2026-12-04, item 6 above). Whether a $Q^*$-graded differential exists is open; counting cannot decide it. Any GKM model must carry $Q^*$, and it cannot supply positivity by itself. Found post hoc. Irrelevant to existence.

**Equivalence map** (condensed from `review/REVIEW.md` §2.3):

| statement | relation to (E)/(H) | covers both tight classes? |
|---|---|---|
| (H) head positivity | target of Conjecture C | yes |
| (E) $H_j\ge0$, $j\ge l_2+1$ | weaker than (H), equal at edges; what existence needs | yes |
| Cor. 4 alternating residue sum $\ge0$ | = (Edge), $l>0$ | spinor only |
| (S′); $\Psi_l\ge0$ as a full character | sub-case of (E) on walls; (Edge)+(S′) | (S′) no; $\Psi_l$ spinor only |
| (RT) Regge tails | $K=2$: $A\le Z_8$, implied by (H); $K\ge3$ new | — |
| Regge-complex degree-0 concentration | = (E) ∧ (RT): strictly stronger | yes |
| Bott rule at all $(\lambda,j)$ | signs = Cor. D; concentration strictly stronger | yes |
| $m=2$ Cousin concentration | (Edge) + rank inequalities: strictly stronger | spinor |
| (X): $p=2\Rightarrow G>0$, $p=3\Rightarrow G<0$ off the image | anti-monotonicity of $A$ in $\mu_4,|\mu_5|$ (Cor. D); independent of (E) | — |
| fixed-weight asymptotics | (E) only for $n\ge n_0(\mu)$ | asymptotically |

Every reformulation since 2026-11-27 is equivalent to positivity at the tight classes or strictly stronger. None is weaker and still covers them. Any proof therefore has to supply SO(10) structure: a module, a resolution or a vanishing theorem.

## 6. Open forms (no promises)

- **Kostant cubic Dirac operator** for $SO(8)'\times SO(2)\subset SO(10)$ (Gross–Kostant–Ramond–Sternberg; Huang–Pandžić). This is the one survivor that fits the Levi-alternating structure of §5, and it is not reached by §4.5–4.6 (odd, mixed charge). It has no cheap kill test, so the first step is a literature search, not a computation (`review_torus_aabn/MINI_REVIEW.md` §5). Acceptance test for any candidate: the Bott rule and (RT) of §3.
- **Crystals** (REVIEW §3 item 5): low prior. Constraints: Cor. D's monotonicities. The spinor series has no product form: its Euler exponents turn negative at order 34 (`positivity_proof/euler.py` → `positivity_proof/results/euler_spinor.txt`).
- **Analytic route** (REVIEW §3 item 3): a side theorem at best. A fixed-weight asymptotic gives (E) only for $n\ge n_0(\mu)$. It needs uniformity over weights, including the transition region, and $c_1\approx-190$ suggests $n_0\gg10^3$, against a finite check that reached $n=80$ (10.2 h, cost $\sim n^{5.6}$).
- **Half (a) fallback** (`../uplift_structure/` S19, S6(i)). If $W_d\ge0$ for all $d\ge8$, with $W=Z_m\,\mathrm{PE}[-q\cdot9]$ an SO(9) series, then per-level Regge monotonicity holds. Then $\rho_n=r^9_n-S(\mathrm{top}A_{n-1})\ge0$ for any rule choosing the heads. $W_d\ge0$ holds for $8\le d\le39$ (all the data), and the bosonic analogue of monotonicity is proved modulo standard results (S6(ii)). **It does not give existence:** half (b), that each $\rho_n$ has a non-negative SO(10) lift, is a separate open problem. Under Conjecture C, half (a) is automatic anyway.

## 7. Discrepancies found

Claims in STATUS/NOTE files that the cited result files or later proofs do not support. They are not repeated above. *Orchestrator, 2026-12-02: items 1–6 have been corrected or annotated in the source files; items 7–8 stand as notes.*

1. `positivity_proof/PROOF_POS.md` §7 "Outcome" (line 150) still says (S′) "is new and is not implied by head positivity". That is contradicted by Cor. D; the same sentence is struck out in §7.2 (and in `positivity_proof/STATUS.md`) but not here.
2. `torus_z1/STATUS.md` says the regge_diff $p=7$/$p=9$ deaths "are lifted by every $N_2$ charge". The pre-registered combined question (A±, C, E± at $p\le9$) has answer "no" for every charge except $(1,1,0)$ (`torus_z1/results/conc_levi_P30.txt`, e.g. "regge_diff p<=9 deaths lifted: no" for $N_2$). The "lifted" statement holds only in the post hoc split (mini-review §1).
3. `torus_z1/{STATUS,NOTE}.md` list "a charge on the BGG generators" as not covered. The four witnesses have Kostant degree 0, so it is covered (mini-review §1).
4. Root `STATUS.md` (complex bullet) and `pole_sum/STATUS.md` call the block formula an "exact" fixed-point formula / "exact localization". `complex/fpmatch.py` compares factor multisets through $q^{34}$ for $m\le14$: verified, not exact (REVIEW C4; `complex/NOTE.md` itself is now worded correctly).
5. `positivity_scan/STATUS.md` says $E$ "grows exponentially", about $1.37\times$ per level, with margin "$\sim n^{-4}$". The later data show a falling ratio (1.274 at $n=150$, `data_run/results/tight_n160_analyze.txt`), consistent with $e^{c\sqrt n}$. The $n^{-4}$ is a local slope at $n\le70$, not a stable exponent (REVIEW P5).
6. `regge_diff/STATUS.md` says the ungraded check "reproduces the Bott rule". It covers 109 conditions on 10 primary and 5 singular classes, not the 58 230 pairs (mini-review §1).
7. `review/REVIEW.md` ledger R7 tags Corollary D "proved for $2N\ge1$". The written support is a proof sketch whose convergence details are not written out (`PROOF_POS.md` §7.2). It is reported above as a proof sketch. *Superseded 2026-12-04: Corollary D is now fully proved (`positivity_proof/PROOF_POS.md` §7.2a).*
8. The Cor. D check reads `data/large/sk_tables/S46_full.json.gz`, which is in the git-ignored `data/large/`. The result file is committed and the table can be regenerated by `data_run/s_rule.py`, but the input is not in the repo. This is a reproducibility note, not a contradiction.
