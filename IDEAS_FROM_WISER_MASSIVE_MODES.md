# Ideas from `wiser-massive-modes`

Written 2026-11-26. A critical reading of the earlier, ChatGPT-led project at `/home/chris/Programming/Projects/wiser-massive-modes` (last updated 2026-10-13). The aim is to pull out what is useful for this project's current position (root `STATUS.md`, `pole_sum/`, `uplift_structure/` S1–S18, `FABLE_ASSESSMENT_NOVEMBER.md`).

**Method.** I read the wiser root `STATUS.md` (1 844 lines), `trajectory_kernel/STATUS.md`, `graded_uplift/STATUS.md`, `archive/README.md`, `PLETHYSTIC_STATUS.md`, `ALL_ORDERS_IMPLEMENTATION_PLAN.md`, and the reports behind the claims that matter here (TK6B.5d, TK6B.5f, TK6B.6, and the summary of TK6B.6a–g). I ran no wiser code. The one data lookup (§3.1) reads this project's stored output `uplift_structure/results/regge_step2_wfactor.txt`.

**Stance.** The name is not a verdict. Wiser's results are of mixed quality:
- it has some real theorems;
- it has finite evidence, mostly to level 11–13 (this project has data to $n=40$ and has seen patterns hold to 33 and break at 34);
- its late phase spends a long time reformulating one scalar inequality.

Each item below says which of these it is.

Notation. Wiser's $Z_m=\sum_N r^9_{N+1}q^N$ is the per-level primary series. Its $J=16_+-16_-$ is this project's $\delta$. Its "virtual remainder" $F$ is this project's $W$ (S5, plethystic factorisation):

$$W(q)=Z_m(q)\,\mathrm{PE}[-q\cdot 9]=Z_m(q)\sum_{j=0}^{9}(-q)^j\Lambda^j9,\qquad Z_m=\mathrm{PE}[q\cdot9]\,W .$$

---

## 0. Summary

| # | Wiser item | What it is | Already here? | Recommendation |
|---|---|---|---|---|
| 3.1 | Stable Pieri translation (TK6B.5d) | theorem (classical type) | no | **Combine with S5's $W$ and S6's crystal lemma: half (a) at all weights except the singlet, conditional on $W_d\ge0$ for $d\ge8$.** Check the argument, extend the $W$ scan to $d\le39$. |
| 3.2 | Cumulative core $\widehat G=W/(1-q)$, positive to degree 20 | finite evidence | $W$ yes, $\widehat G$ no | Cheap scan to $n=40$. All-orders positivity of $\widehat G$ would give cumulative Regge monotonicity directly. |
| 3.3 | $\mathrm{PE}(q\cdot10)$-tower uplift with $-q^3J+A(q)A_0$ (TK6B.6) | construction, positive to level 13 only | no | A second closed-form candidate uplift. Worth one pre-registered test to $n=40$, scalar part first. Lower priority than proving Conjecture C. |
| 3.4 | GMSZ $\ell$-shift equality at all orders (TK6B.5d+e+f) | computer-assisted proof | partly (S16: within 22 of top; Prop. A sketch) | Cite or compare when writing up Prop. A and S15. Not needed for existence. |
| 3.5 | Green–Schwarz telescope for the SUSY division (TK6B.5f) | exact identity | no | Tool for proving Lemma B, Prop. A, or $W\ge0$. |
| 3.6 | Bars III.C positivity follows from III.B | trivial corollary | not stated | Add one line to the write-up. |
| 3.7 | MILP rounding audit | lesson | no | Our negative ILP claims (infeasibility, counts) are GLPK-backed only. |
| 4 | Kernel ideal, starred reps, Möbius section, GMSZ audits, BBMS | duplicates | yes, and here usually further | Nothing to do. |
| 5 | Finite cross-sections, M4 division, plethystic readings, selection rules, circuits, DDF/gamma-trace programme | dead ends or spirals | — | Do not resume. |

---

## 1. Where the two projects stand relative to each other

Wiser finished with existence checked to level 13 (cumulative targets, explicit integral packet witnesses), a set of exact finite-domain results, and a few all-orders theorems:
- the principal kernel ideal $(J)$;
- the universal six-term shell identity;
- the local Möbius section inverse;
- stable Pieri translation;
- an HFT support theorem.

Its final "current objective" was a single scalar sign, $\pi_3(N)\ge\pi_4(N-1)$, reached through about ten successive reformulations (nine-ray index, Plücker vector, bordered determinant, three-hook kernel, DDF Koszul map, relative Dirac, gamma-traceless resolution, spinor-form triangle). None of them proves it, and wiser's own last entries say the resolution "closes back onto the known three-hook shell".

This project is further on in every direct comparison:
- existence to $n=40$;
- kernel $(\delta)$ proved (S4), which wiser also has (TK6A);
- the Regge induction;
- S18, a real theorem on half (a);
- Conjecture C (`pole_sum/`), a closed-form uplift validated to $n=40$.

So the value in wiser is a few specific tools and one construction, not its overall direction.

---

## 2. Notes on how the wiser material is organised

- Superseded reports are in `archive/superseded_reports/` with correction notices; `archive/README.md` indexes them. All of PL_Report_1–3, Direction3 (III.C membranes/Howe), the HFT M3/M4 walkthroughs, the "Strategy A" asymptotic and inductive reports, Candidate_Set_Branching and Linear_Identities are marked superseded. I treated them as dead.
- The withdrawn interpretations (in `PLETHYSTIC_STATUS.md`): the $-126$ as a pure-spinor relation, the negative singlet as an on-shell relation, and generator/syzygy readings of signed PL coefficients.
- Wiser's "protected baseline" is the same level-1–10 data as this project's `baseline_hardcoded_level10_SO10.py`.
- `scratch/bars.tex` is the LaTeX source of Bars hep-th/9503228 itself. Its appendix has his explicit decompositions through level 5. It is a handy local reference.

---

## 3. Ideas worth exploiting

### 3.1 Stable Pieri + $W$ + the crystal lemma: half (a) reduced to positivity of $W$ — **the main new idea**

This combines one proved wiser lemma with two things already in this project. It is a reduction I derived while reading, and neither project had stated it.

> **Update (2026-11-26): checked and proved**, as [`uplift_structure/` S19](uplift_structure/STATUS.md). It also covers the singlet: fixed positive terms in $W_3$ and $W_5$ outweigh the $-1$. Stable Pieri is needed only for $X\in\{1,9,16\}$, where it follows from the classical Pieri rules. $W_d\ge0$ holds for $8\le d\le39$, and $\widehat G_d\ge0$ for $d\le39$. Script: `uplift_structure/regge_wpieri.py`.

**Ingredients.**

1. *Stable Pieri translation* (wiser TK6B.5d; Racah–Speiser; tensorial and spinorial $B_n$, also $D_n$). For dominant $\lambda,\mu$ with $\lambda_1\ge\mu_1$ in orthogonal coordinates, and $V$ the vector:

$$[V_\lambda:V_\mu\otimes\mathrm{Sym}^R V]=[V_{\lambda+e_1}:V_\mu\otimes\mathrm{Sym}^{R+1}V].$$

   It is a standard stable-range statement. I spot-checked it by hand for $\mu=0$ and for $\mu=9$, $\lambda=9$.

2. *Per-level factorisation* (S5): $r^9_n=\sum_{d}\mathrm{Sym}^{\,n-1-d}(9)\otimes W_d$, exact at all orders.

3. *Crystal lemma* (S6(iii)): if a graded character $A$ is Regge-monotone and $M\ge0$, then $A\otimes M$ is Regge-monotone. $\mathrm{Sym}^\bullet(9)$ is Regge-monotone, because $\mathrm{Sym}^k9=\bigoplus_j H_{k-2j}$.

4. *Data* (`results/regge_step2_wfactor.txt`, $d\le31$): $W_d\ge0$ for every $d\ge8$ and for $d=0,1,5,6$. The only negative entries are single irreps with coefficient $-1$:

$$W_2\ni-[0,0,0,0],\qquad W_3\ni-[0,0,0,1]=-16,\qquad W_4\ni-[1,0,0,0]=-9,\qquad W_7\ni-[0,0,0,0].$$

   (Root `STATUS.md` and S5 quote these as "$-1,-16,-9,-1$". Those are the dimensions; each coefficient is $-1$.)

**Argument.** Write the start at $\lambda$ as $s_n(\lambda)=r^9_n(\lambda+e_1)-r^9_{n-1}(\lambda)$, and split each $W_d=W_d^+-W_d^-$. Then $s_n(\lambda)$ is a sum over $d$ of

$$[\lambda+e_1:\mathrm{Sym}^{k+1}9\otimes W_d^{\pm}]-[\lambda:\mathrm{Sym}^{k}9\otimes W_d^{\pm}],\qquad k=n-2-d,$$

plus a top term $[\lambda+e_1:W_{n-1}]$.
- The $W^+$ terms are $\ge0$, by the crystal lemma.
- The $W^-$ terms *vanish* whenever $\lambda_1\ge\mu_1(X)$ for the negative irrep $X$, by stable Pieri.
  - For $X=1$ that is every $\lambda$.
  - For $X=16$ every spinorial $\lambda$ has $\lambda_1\ge\tfrac12$, and tensorial $\lambda$ cannot couple to $X=16$.
  - For $X=9$ it is every $\lambda\ne0$.
- The top term is $\ge0$ once $n-1\ge8$.

**Conditional statement.** If $W_d\ge0$ for all $d\ge8$, then per-level Regge monotonicity $r^9_n(\lambda+e_1)\ge r^9_{n-1}(\lambda)$ holds for every $n\ge9$ at every dominant $\lambda\ne0$. At $\lambda=0$, the only negative contribution is the $-9$ in $W_4$. It contributes $-1$ or $0$ at each $n$, so the singlet start needs one positive contribution of at least 1. The data give much more, and a separate argument should be easy. Levels $n\le8$ are in the data. By S6(i), this gives half (a) of the Regge induction at all orders.

**Why it matters.**
- S18 proves monotonicity unconditionally for spin $\ge(n-1)/3$. The open part is low spin.
- This reduction trades the low-spin *difference* statement for positivity of *one series*, $W=Z_m\,\mathrm{PE}[-q\cdot9]$, at all weights from degree 8.
- S5 was one step away from this ("would follow from … a free $\mathrm{Sym}(q\cdot9)$-module … free-module structure holds only eventually"). Stable Pieri is the missing piece: it confines the four low-degree failures to the singlet.
- Wiser used the same contribution-wise decomposition with stable Pieri to prove an *equality* (3.4). Here the decomposition, plus the crystal lemma, gives the *inequality* everywhere.

**Caveats.**
- Under Conjecture C, half (a) is automatic. So this matters if the pole-sum route stalls at positivity, or as a theorem about $r^9_n$ for its own sake (as the November assessment suggests).
- $W\ge0$ at all orders is itself open. There is no manifestly positive formula. The telescope of 3.5 is signed.

**Next steps (cheap).**
1. Write the argument out carefully. In particular, check the $\lambda_1\ge\mu_1$ hypothesis on both weight cosets, and the indexing of the top term.
2. Extend the $W_d\ge0$ scan to $d\le39$ with `r9_to40.json` (S5's scan took 18 s to $d=31$).
3. Look for a module reason for eventual freeness over the mode-1 vector oscillators (see 3.2).

### 3.2 The cumulative Koszul core $\widehat G=W/(1-q)$ (wiser TK6B.6e)

Wiser defines

$$\widehat G(q)=\frac{\sum_{j=0}^{9}(-q)^j\Lambda^j9}{1-q}\,Z_m(q)=\frac{W(q)}{1-q},\qquad \frac{Z_m}{1-q}=\mathrm{PE}[q\cdot9]\,\widehat G .$$

The numerator vanishes at $q=1$ (the 9 has a zero weight), so $\widehat G=K_9(q)\,Z_m$ with $K_9$ a degree-8 polynomial whose coefficients are characters. Explicitly, $\widehat G_d=\sum_{j=0}^{8}s_j\otimes r^9_{d+1-j}$, with $s_j=\sum_{i\le j}(-1)^i\Lambda^i9$. That is a nine-term stencil on the data.

- **Evidence.** Wiser finds $\widehat G_d$ a non-negative $B_4$ character for every $d\le20$. This is consistent with S5. The cumulative sum absorbs the four $-1$'s, since $W_0=1$ and the low partial sums stay non-negative.
- **Meaning.** On restriction to $D_4$, $\widehat G$ is the light-cone Fock space *with the mode-1 transverse bosons removed*, divided by $8_v+8_s$ (wiser: $G=D_{8_v}(q)\,(Z_m\!\downarrow_{D_4})$). So $\widehat G\ge0$ says the cumulative spectrum is, character-wise, free over $\mathrm{Sym}(q\cdot9)$.
  - Contrast S6(iv). Dividing by the whole bosonic arc-space algebra $B$ fails because of fermion entanglement.
  - Dividing only by the mode-1 vector seems to work.
- **Consequence.** By S6(ii)–(iii), all-orders $\widehat G\ge0$ gives *cumulative* Regge monotonicity, $R^9_n(\lambda+e_1)\ge R^9_{n-1}(\lambda)$, at every weight with no exceptions. This is weaker than the per-level statement half (a) needs: cumulative starts are sums of per-level starts. So 3.1 is the more useful form. $W_d\ge0$ for $d\ge8$, plus the finite low-degree data, implies $\widehat G\ge0$.
- **Wiser's open question** is a good one. Realise nine commuting degree-1 operators on the cumulative physical-state space, show they form a regular sequence, and identify the quotient with $\widehat G$. A per-level version (freeness from degree 8) would prove the hypothesis of 3.1. Wiser's later attempts at this (DDF Koszul map, gamma-trace triangle) did not converge; see §5.
- **Action.** Scan $\widehat G\ge0$ to $d\le39$ alongside the $W$ scan. It is a single tensor-with-$\Lambda^j9$ pass over the stored $r^9_n$.

### 3.3 A second closed-form candidate: the $\mathrm{PE}(q\cdot10)$ tower (wiser TK6B.6)

**Construction.** $\mathrm{Res}\,\mathrm{PE}[q\cdot10]=\mathrm{PE}[q\cdot9]/(1-q)$. So for *any* virtual $D_5$ lift $\widetilde W$ of $W$, the series $X=\mathrm{PE}[q\cdot10]\,\widetilde W$ restricts exactly to the cumulative series $\sum_n R^9_nq^{n-1}$. Wiser takes

$$\widetilde W=S(W)-q^3J+A(q)\,A_0,\qquad A_0=16_-J=210-126_--120+45-10+1,$$

- $S$ is the all-chiral triangular section (the eight-term Möbius inverse; this project's all-full lift $\Delta^4$ at class level).
- $A(q)$ is fixed by the scalar diagonal, $A(q)=-(1+q)\,[\mathbf1]\big(\mathrm{PE}[q\cdot10](S(W)-q^3J)\big)_{\ge9}$.

**Result in wiser.** Positive and integral through physical level 13, with

$$A(q)=q^9+2q^{10}+2q^{11}+3q^{12}+\cdots$$

Wiser also computes the scalar part further: $8q^{13}+18q^{14}+\dots$ (degree 20).

**Assessment.**
- It is another uplift written down with no ILP, structurally different from the pole sum. It is a symmetric-vector tower times a fixed virtual core, not a Regge-$T$ induction.
- The evidence is thin: level 13, against this project's experience of breaks at 34.
- Wiser's own open conditions are (i) $A(q)\ge0$ at all orders and (ii) "one-shell dominance": the single kernel shell $A_0$ fixes every non-scalar deficit.
- It is section-dependent. The other natural section fails at level 6.
- The scalar alone absorbed most of wiser's effort without a proof. So it is not obviously easier to prove than Conjecture C.
- The tight spot is again the singlet / leading trajectory, as in S5 (singlet hoarding), S12 (singlet node drained) and `pole_sum` (singlets read off the remainder). That corroborates where the difficulty sits.

**Action (optional, pre-registered).**
1. Compute the scalar series $A(q)$ to degree 39. It needs only the multiplicities of the forms $1,9,36,84,126$ in six adjacent $r^9$ levels, per wiser's reduction $\Phi=\langle\mathscr C(q),Z_m\rangle_{B_4}$.
2. If $A\ge0$, build $X$ to $n=40$ and test positivity, stopping at the first failure.

A failure would be informative about the structure of uplifts. A pass would give a second closed form, worth comparing with the pole sum (do they agree modulo $(\delta)$?). Priority: below the proof work on Conjecture C.

### 3.4 GMSZ's $\ell$-shift equality at all orders (wiser TK6B.5d + 5e + 5f)

**Claim.** Write $r^9_n=\sum_d\mathrm{Sym}^{n-1-d}9\otimes W_d$ and apply stable Pieri term by term. Every contribution is then Regge-periodic, provided each irrep of $W_d$ that can couple lies in the stable range. TK6B.5f proves this support condition at every degree: $[V_\mu]W_d\ne0\Rightarrow d\ge K(\mu)$, with $K$ a maximum of seven affine walls. Together these give GMSZ's $\ell$-shift *equality* in their chamber, at all orders.

**Quality.**
- The analytic part looks sound:
  - the triality identity (3.5);
  - a componentwise bound for the $D_4\to B_4$ Weyl fold;
  - Lipschitz bounds that make vector modes $\ge4$, spinor modes $\ge5$ and pivots $\ge3$ safe.
- The rest is a finite exact certificate of 323 records, with minimum margin 0.
- I have not re-verified it. It is computer-assisted, and margin 0 leaves no room for a slip.

**Relevance.**
- The chamber equality is where the starts vanish. Half (a) needs the inequality *outside* it, so this is not on the existence path.
- It overlaps S15 (data equal the Regge limit whenever $\ell\ge w$), S16 (proved within 22 of the top) and the assessment's Proposition A.
- If Prop. A plus S15 are written up for GMSZ's open problems (assessment Step 2), wiser's route is an independent proof of the shift relation to compare against or cite.
- The *method* is what carries over, as the inequality version in 3.1.

### 3.5 Tools

- **Green–Schwarz telescope (TK6B.5f §1–2).** On the $D_4$ torus, with $D(u)=\sum(-u)^j\Lambda^j8_v$ and $E(u)=\sum u^j\Lambda^j8_s$, triality gives

$$E(u)-D(u)=u\,(8_v+8_s)\,B(u),\qquad B(u)=1+(8_c-1)u^2+(8_v-8_s)u^3+(8_c-1)u^4+u^6 .$$

  Telescoping on the first mode where the light-cone product differs from 1 gives an exact formula with the SUSY division already done:

$$W(q)=(1-q)\sum_{n\ge1}q^{n-1}B(q^n)\frac{\prod_{m<n}E(q^m)}{\prod_{2\le m\le n}D(q^m)} .$$

  Wiser's $F$ is $W$. This is an all-orders division by $8_v+8_s$ with no peeling, and a candidate tool for Lemma B, Proposition A (which divides by $256(z)=c\,s$), or a proof of $W\ge0$. It is signed through $B(u)$, so it is not a positivity proof by itself. Source: Bourget–Troost arXiv:1512.03649, eqs. (3.31)–(3.35).
- **Relative Weyl fold bound (TK6B.5f §3).** Every dominant $B_4$ term in the Weyl numerator of a $D_4$ irrep $(a,b,c,d)$ satisfies $x_i\le(a,b,c,|d|)_i$. This is useful for any support argument through $D_4\to B_4$.
- **Relative Dirac map (TK6B.6).** $(8_s-8_c)\,\mathrm{Res}^{B_4}_{D_4}X=\mathfrak D^+X-\tau\mathfrak D^+X$ with $\mathfrak D^+[a,b,c,d]=[a,b,c+d+1,c]$ (Gross–Kostant–Ramond–Sternberg). This is speculative here. The three spinor chiralities fitted at $n\le8$ in Conjecture C might be fixed by an index argument of this type, by analogy with $\delta=S^+-S^-$ in S4.
- **Saturation (TK6B.1).** At the level-11 closure the Hilbert basis of the packet semigroup is exactly the packet columns. Rational feasibility then implies integral feasibility, even though the matrix is not totally unimodular. This is relevant only if a proof goes through LP/Farkas certificates. It is consistent with S5's integral per-weight maxima ($n\le18$).
- **No finite circuits (TK6B.5b).** The infinite liftability cone has no finitely supported positive circuit, so any certificate must be a moving boundary tail. This explains, after the fact, S13's "no finite repair pattern". Nothing to do; it supports the assessment's decision to stop describing ILP output.

### 3.6 Bars III.C comes for free

$R^{\rm III.C}_n=\sum_{\ell'}p(\ell')\,r^9_{n-\ell'}=\sum_k\big(p(k)-p(k-1)\big)R^9_{n-k}$, and $p(k)-p(k-1)\ge0$. So $\sum_k(p(k)-p(k-1))A_{n-k}$ is a non-negative uplift of III.C whenever the $A_m$ uplift III.B. An all-orders III.B existence proof therefore gives III.C existence immediately. Wiser states this; this project's STATUS does not. Add one line to any write-up.

### 3.7 ILP certification lesson

Wiser confirmed unchecked floating-point rounding in GLPK MILPs and added exact witness checks. This project also uses GLPK (`uplift_structure/*.py`, `so10_uplift/uplift.py`).
- *Existence* claims are safe: every uplift is verified exactly by restriction.
- *Negative or counting* claims rest on GLPK's floating-point branch-and-bound. Examples: S12's "from $n=34$ no $l_5$-extremal lift exists", uplift counts such as 6 722 076 at $n=11$, and ILP infeasibilities in S13.

None of these is load-bearing for existence now. If one becomes load-bearing, it needs an exact certificate, such as a rational Farkas dual.

---

## 4. Duplicates: already here, usually in stronger form

- **Kernel of restriction** $=(J)$, $J=16_+-16_-$ (TK6A) is S4's $(\delta)$. Wiser's quotient formulas, e.g. $A_\ell/J=\sum_{i\le\ell}[i,0,0,0,1]$, are finite-window only.
- **Branching shift identity** $\mathrm{Res}(\sigma_DV)=\sigma_B\mathrm{Res}V+\partial V$ (TK2) is S5's $\mathrm{Res}\,T(A)=\mathrm{Res}\,A+S(\mathrm{top}\,A)$. Starred representations appear in both, from BBMS eq. 2.13.
- **Eight-term Möbius section inverse** (TK6B.5) is the chirality-resolved version of S12's all-full lift $\Delta^4R$.
- **Positive fibre counts** $1,1,1,1,1,1,2,8,72,6057$ (TK3) are consistent with `so10_uplift` (6057 at $n=10$).
- **GMSZ support and shift audits** (TK5a, to level 11) are covered by S9 (to $n=32$, then 40).
- **Wiser's conjectural support bound $n\ge6a_3-1$** (with $[0,0,3,0]_9$ first at level 17) is GMSZ's support rule at $\ell=m=s=0$ ($\mathrm{cost}(r,0)=6r-1$), already verified in S9.
- **BBMS grading** (GU1–GU3, to level 7: positive, differs from the baseline at level 6 by outer-chirality terms) is superseded by `bbms_lift/`. There, B5 proves graded liftability at all levels, and B6 shows the window normal form fails from $n=19$.
- **Regge factorisation** $Z_m=\mathrm{PE}[q\cdot9]\,F$ is S5's $W$.
- **Fermionic plethystic log** (raised in `PREVIOUS_EFFORTS.md`): wiser has nothing beyond PL_Report_3's remark. This project's S7 already computed the super-plethystic log.

---

## 5. Dead ends and spirals: do not resume

Each was tested properly in wiser. The reasons are the obstructions it recorded.

- **Fixed irreducible-parent cross-sections** (`FINITE_CROSS_SECTION_REPORT.md`): none of the 256 global choices is positive through level 10. Even a fresh choice for level 10 alone fails, forced by $[0,0,0,2]_9$.
- **Direct SO(10) division by the virtual $Z_Q^{10}$** (M4, TK4b/c): obstructed at level 2 by a lift-independent class in $\ker\mathrm{Res}/Z_Q^{10}\ker\mathrm{Res}$. No virtual kernel correction can fix it.
- **"Uplift each chiral half, then tensor"** (TK4d): fails. The positive closed factor $\Lambda^\bullet16$ (restricting to $(44+84+128)^2$) is not $z^2$ or $z\tau(z)$. It is a nice fact for the physics framing, with no use for existence.
- **Selection rules for a unique uplift** (TK4, TK5c, GU2–GU5): corrected-shift priorities, source sparsity, closed outer invariance, and $\ell'$ as interlacing depth (fails from level 5) are all non-unique or cutoff-unstable. This was already set aside here (`PREVIOUS_EFFORTS.md`, S4).
- **Plethystic interpretations** (`PLETHYSTIC_STATUS.md`): $\mathrm{PL}[R]=\mathrm{PL}[r]+q$ is trivial, and the generator/syzygy, pure-spinor and on-shell readings were withdrawn.
- **Legacy negative-tail "proof"** (Strategy A): circular, since it used the known positive answer.
- **Circuit and facet classification** (TK6B.2–B.4): the families keep growing (new ones at levels 12 and 13), coefficient-2 circuits appear at level 13, and there are 162 739 facets at level 13. This is the "aggregating refinements" trap of `PREVIOUS_EFFORTS.md`.
- **The scalar-index programme** (TK6B.6a–g): nine-ray index, Plücker factorisation, bordered determinant, three-hook kernel, DDF Koszul map, relative-Dirac gamma-traceless resolution, spinor-form triangle, and $Q^1$ curvature. Each step is an exact reformulation of $a_N\ge0$ for one scalar series. None gives the sign, and wiser concedes the resolution returns to the same virtual shell. The one durable output is $\widehat G$ (3.2). If the scalar of 3.3 ever matters, compute it directly from the data rather than re-entering this chain.

---

## 6. Suggested actions, in order

1. **(Pen and paper.)** Write out the reduction of 3.1 and check it carefully: stable Pieri on both cosets, the indexing, and the singlet case. If it holds, record it in `uplift_structure/` as the conditional "half (a) $\Leftarrow$ $W_d\ge0$ for $d\ge8$".
2. **(Cheap scan, after the current CPU load.)** Extend the $W_d\ge0$ and $\widehat G_d\ge0$ scans to $d\le39$ with `uplift_structure/data/r9_to40.json`.
3. **(Optional, pre-registered.)** The scalar series $A(q)$ of 3.3 to degree 39, then, if it is non-negative, the full $\mathrm{PE}[q\cdot10]$ construction to $n=40$.
4. Keep 3.5's telescope at hand for the Lemma B / Proposition A proofs. Cite 3.4 and 3.6 in any write-up.
