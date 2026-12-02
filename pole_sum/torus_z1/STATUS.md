# torus_z1 — torus-level (Lemma Z1) kill test for a Regge differential

Side session, 2026-12-02. Writes only in this folder; nothing committed. Details and derivations: [`NOTE.md`](NOTE.md).

## Pre-registration (written 2026-12-02 after the builder/validation and before `conc_levi.py` or `gkm_check.py` (b) ran)

- **Charge (step 1).** $N_2$ = occupation of the Z_8-frame $v\cdot\bar4$ family $G_k$ of Lemma Z1: window $v\bar4$ fermion $+1$, window $v^{-1}4$ fermion $-1$ (+4 per window mode), ground state of doubled $x$-weight $X_2$: $X_2+2$. Equivalently $N_2=X_2(\text{window}+\text{ground})+\text{const}_k$. Lemma Z1 holds with fugacity $\tau_2^{N_2}$ and no $\tau$-monomial (`gkm_check.py a`).
- **Family scanned.** $Q=h\,n_h+\beta N_B+a_2N_2+b_k$, all primitive $(h,\beta,a_2)\in[-2,2]^3$ up to sign (49 vectors; named: $N_2=(0,0,1)$, $F_Z=n_h+N_2=(1,0,1)$; $a_2=0$ are SO(8)′-invariant controls). Universal offsets $b_1=0$, $|b_k-b_{k-1}|\le30$, exhaustive backtracking. Not covered: ~~a charge on the BGG generators ($\equiv$ an $X$-twist)~~ (covered after all: the four decisive states have Kostant degree 0; mini-review 2026-12-02), separate charges for $x$, $x^{-1}$, $6$ bosons or for $v4$ vs $v^{-1}\bar4$ high fermions.
- **Terms.** $m_k(\lambda;Q)=[x^l\chi_\nu]\det_6(1-x^{-1}g)\,\widehat{\mathcal S}_k^{(Q)}$ (the $T_k$ form of PROOF_Z §2; alternating Kostant sum). $N_2$ is not $\mathfrak n$-homogeneous, so these can be negative; a negative entry counts as a failure.
- **Classes** (doubled $\lambda$, $2j$, $d_0$): A± $(1,1,1,\pm1)$,3,0; B $0$,4,0; C $(2,0,0,0)$,4,0; D± $(1,1,1,\pm1)$,5,0; E± $(3,1,1,\pm1)$,1,1; F± $(5,5,1,\pm1)$,1,2; G± $(7,7,7,\pm1)$,1,3. Range: every doubled grade $p\le30$.
- **(i)** Every $Q$-piece of $R(\lambda,j)$ has all cohomology in $d_0$ (rank inequalities of `regge_diff/conc_test.py`). **Pass:** some $(h,\beta,a_2)$ with some universal offsets passes every class with content at every $p\le30$. **Kill:** none does. Report first whether the regge_diff $p=7$ (A±, C) and $p=9$ (E±) single-state deaths are lifted (search on those conditions, $p\le9$).
- **(ii)** (reported separately, does not decide) GKM: $W_k(x_m)/W_{m+1-k}(x_m)=-\tau^\delta$ for one integer $\delta$ at the shared pole $x_m=\sigma^{-1}q^{-m}$ ($\chi=\sigma q^mx$), adjacent pairs $m=2k$, $k\le6$; all $(h,\beta,a_2)\in[-3,3]^3$ primitive; 3 torus points × 2 $q$ × 2 $\tau$ × both roots.
- **Secondary (not deciding):** $\chi$-level version of (i); class-dependent offsets; refined Theorem Z at the singular weights; the nonnegative $E_1$ double complex ($C[\ell]$ in total degree $k-1+\ell$).

## Results (2026-12-02): (i) KILL; (ii) passes for exactly one charge, $Q^*=n_h-N_2$

- **Validation** (`validate.py 24`): the Levi refinement summed over charges equals `sk_t` at $t=1$ (6 398 classes, 5 482 entries, 0 mismatches), and Theorem Z holds (193 classes). Refined Lemma Z1: exact, $7\times10^{-15}$.
- **(i) KILL.** No charge passes. First dead cutoff: $p=8$ for 43 charges, 9 for 5, 11 for 1 (`results/conc_levi_P30.txt`). The $\chi$-level version, class-dependent offsets and the $E_1$ double complex all die too.
  - This is a proof for all integer offsets from four single states (NOTE §4.2): A+ $p=7$ and C $p=8$ force $a_2=\beta-h$; **A− $p=9$** forces $a_2=0$; A+ $p=11$ forces $\beta=0$.
  - **The regge_diff $p=7$/$p=9$ deaths are lifted** by every $N_2$ charge *(post hoc split; orchestrator note 2026-12-02: the pre-registered combined question, A±, C and E± at $p\le9$, has answer **no** for every charge except $n_h+N_B$, see `results/conc_levi_P30.txt`)*. The new decisive death is A− at $p=9$: a $2a_2$ mismatch, the $\mathfrak n$-shift of $N_2$.
- **Structural reason** (NOTE §1.2): a Levi charge refines $\mathrm{SO}(8)'$ multiplicities only if it is $\mathrm{SO}(8)'$-invariant up to $\delta X$. A charge that sees the flow cannot split the class complexes.
- **(ii)** (`results/gkm_check.txt`): only $Q^*=(1,0,-1)$, of 145 charges, satisfies the GKM congruences, for all 36 pairs $m\le12$, with $\delta=4$. Post hoc: Theorem Z refines by $Q^*$ with $b_k=4(k-1)$, 59/59 singular conditions. But $Q^*$ fails concentration on 85/109 conditions (A− $p=9$ is a $\chi$ sign failure). So Theorem Z is local in a torus charge; positivity is not.
- **Next:** demote the merged route 1+2. Optionally state "Theorem Z refines by $Q^*$" as a side lemma (a two-line extension of Lemma Z3). Spend the next session on route 4 (AABN character comparison) or filtered/Dirac-type maps.
- **Files:** commit the scripts and `results/*.txt`/`.log`. `results/levi_P30.pkl` (149 MB) was moved out of the repo; regenerate it with `../../bin/sage-run levi_t.py 30` (2 min) before running `conc_levi.py`, `explain.py` or `qstar_check.py`.
