# Referee report on `PROOF_ALLP.md` and `SYM.md` (2026-12-22)

Fourth referee pass in this folder (earlier: [`REVIEW_RANGE.md`](REVIEW_RANGE.md), [`REVIEW_K3.md`](REVIEW_K3.md), [`REVIEW_P2.md`](REVIEW_P2.md)). Scripts for this report are in `/tmp/claude-1000/s/418623423316/scratchpad/review4/` (scratch, not committed). The referee is an AI agent, not a human expert.

## Overall verdict

- **Theorem B: correct.** It is self-contained. I re-derived every step by hand and found no gap that matters, only two reasons that should be written out (F9). My own code confirms the $S_r$-characters and the key step (∗).
- **Theorem A: correct, given its inputs** from `PROOF.md` and `PROOF_RANGE.md`. The list of inputs in the header is incomplete (F8). It matches the module at 10 pairs $(p,N)$ the author did not run, up to $p=6$, $n=51$.
- **Conjecture S: the evidence on the pole-sum side is correct, and stronger than claimed.** I extended it to $\nu=\frac{15}2$ (171 irreps, 0 mismatches), checked the series for $U(\mathfrak L)$ from generators and relations to degree 5, and closed the "nothing appears later" caveat for $\nu\le6$ (F12). The module side is worded too strongly (F3), and §4 has two logical errors (F1, F2).

No finding affects either theorem. The findings of substance are all in `SYM.md`, except F5.

| part | verdict |
|---|---|
| `PROOF_ALLP.md` header | **overclaimed** in one phrase: "All steps are tested by script" (F5); inputs incomplete (F8) |
| §1, Lemma 1 and the reduction to $(a,b)$ | correct, both directions, all $p$, all $N\ge p$, every pole order |
| §2, duality and "B implies the module half" | correct |
| §3, set-up and Claim (long exact sequence, Nakayama) | correct |
| §3, integrals, items 1 and 2 | correct |
| §3, proof of (∗) | correct; the lattice statement needs its reason (F9) |
| §3, end of the proof | correct |
| §3, remark on arcs in $\mathbb C^d$ | correct |
| §4, pole sum | correct |
| §5, checks | numbers and ranges reproduced |
| `SYM.md` §1 | series correct; last sentence of the section **overclaimed** (F6) |
| `SYM.md` §2 | pole side correct, with an undisclosed filter (F4); module row **overclaimed** (F3) |
| `SYM.md` §3 | correct with repairs: one sign (F7); the $\nu=2$ hand claim is right |
| `SYM.md` §4 | correct with repairs: "Exactness at $E_2$" does not give statement 3 (F1); statement 1 is not sufficient as worded (F2) |
| `SYM.md` §5 | numbers correct; scope and novelty wording (F10, F11) |
| `K3.md` §6, `STATUS.md` State and table | correct with repairs (F4, F10) |

## Findings

### Moderate

**F1. `SYM.md` §4, statement 3: exactness at $E_2$ does not imply $\mathrm{mult}_n\le A_n$.**
- *Claim*: "*Exactness at $E_2$.* $\mathrm{mult}_n\le A_n$ for every $n$."
- *What is wrong*: let $h_k$ be the dimension of the cohomology at $E_k$. Then $A=\mathrm{mult}-h_2+h_3-h_4+\cdots$. With $h_2=0$ this gives $A-\mathrm{mult}=h_3-h_4+\cdots$, which has no sign once $k=4$ contributes. The implication holds only where at most three terms contribute, i.e. the range of `K3.md`.
- *Consequence*: "Statement 3 alone already gives positivity" is true of the inequality, not of the property it is named after. A reader would conclude that exactness at $E_2$ proves $A_n\ge0$ for all $n$. It does not.
- *Fix*: call statement 3 "Upper bound". Say that it follows from (V) and (L), and from exactness at $E_2$ alone only for $n\le4N+5$.

**F2. `SYM.md` §4, statement 1 is not sufficient as worded.**
- *Claim*: if every element of $U(\mathfrak L)_\nu^*$ "has an endpoint-corrected functional with invariant leading term", then $\sum_n\mathrm{mult}_n\ge\dim U(\mathfrak L)_\nu$.
- *What is missing*: leading terms of independent functionals can coincide. One needs the corrected functionals to form a **linear, equivariant and injective** map from $U(\mathfrak L)_\nu^*$ to functions of $t$ on arcs, with the leading term of *every* element invariant. Then the associated graded of the $t$-filtration has the full dimension. Injectivity (no functional vanishes on all null superarcs) is a real condition and is not mentioned.
- *Fix*: state it that way. With this change, 1, 2 and 3 do give Conjecture K at that $\nu$.

**F3. `SYM.md` §2, the module row claims a completeness in $n$ that is not shown.**
- *Claim*: "module $\mathcal H$ itself, $\nu\le4$: equal for every irrep: complete from $n\le12$ for $\nu\le\frac72$; at $\nu=4$ one singlet sits at $n=13$ and was computed separately".
- *What is wrong*:
  - It is the *pole sum* that ends at $n\le12$. That the *module* has nothing at $n\ge13$ is a separate statement, and is neither computed nor argued.
  - The $n=13$ singlet has no script. The last lines of `results/p3_module.txt` ("N=0 p=4 D=12 singlet ...") cannot be produced by `p3_module_check.py`, which only runs $p=3$. This is against rule 3 of `CLAUDE.md`.
- *What is true*: $p\le2$ is covered for all $n$ by `PROOF_P2.md`. At $N=0$, $p=3$ there is no singlet at all (wrong congruence class). What is left:

| class | computed by the author | computed by me | result for $n\ge13$ |
|---|---|---|---|
| $N=\frac12$, $p=3$ ($\nu=\frac72$) | $n\le14$ | $n\le18$ | 0 |
| $N=1$, $p=3$ ($\nu=4$) | $n\le15$ | $n\le18$ | 0 |
| $N=0$, $p=4$ ($\nu=4$) | $n=13$ | $n\le15$ | 1 at $n=13$, then 0 |

- Zeros mod a prime are rigorous (a mod-$p$ kernel can only be too large). So the claim holds as far as computed; "complete" does not.
- *Fix*: "equal for every irrep, with the module computed to $n=18$, 18, 15 in the three classes with $p\ge3$; that it vanishes beyond is not proved". Add the $p=4$ block to a script.

**F4. `sym_match.py` silently drops the non-dominant $(N;\lambda)$, and the sentence on negativity is false without that filter.**
- *Claim*: "In this range no coefficient of the refined pole sum is negative."
- *Failing case*: $N=0$, $\lambda=35_v$, $\nu=2$, $D=3$ ($n=4$): the coefficient is $-1$. For $\nu\le6$, $n\le27$ there are 384 non-zero entries of the right parity with $\lambda_1>N$, 368 of them negative, the lowest $-21$.
- The filter is the line `for N2 in range(l[0],G+1,2)`. Comparing only dominant weights is the right thing to do. It has to be said, in `SYM.md` and in the docstring. This is the same omission as F2 of `REVIEW_P2.md`.

**F5. `PROOF_ALLP.md`, header: "All steps are tested by script (§5)" is false.**
- No script tests (∗), the freeness of $N_m$, the exactness of $\mathcal K^{(m)}$, the independence of the $\psi_c$, or the $S_r$-character in Theorem B. Mode A tests graded *dimensions* for $r\le4$; mode D tests the Hilbert series of $N_m$, which does not by itself give freeness.
- All of this is true: see "What I checked". So it is a wording problem, but `CLAUDE.md` rule 3 applies.
- *Fix*: "The end results and several intermediate claims are tested", or add `star.py` and `thmB_chars.py`.

**F6. `SYM.md` §1, last sentence: "the level $n$ is a filtration on words in $\nabla$ and $\chi$" does not follow from Conjecture S.**
- The conjecture is an isomorphism of Spin(10)-modules after summing over $n$. It says nothing about $n$, and any two modules with equal characters are isomorphic. The sentence needs the map of §3, which is not constructed.
- The same holds for "the SO(10) of the cumulative spectrum is the rotation group of ten-dimensional super-Yang–Mills theory". An equality of characters suggests this and does not establish it.
- *Fix*: mark both as interpretation, conditional on a natural map.

### Minor

**F7. `SYM.md` §3: a sign.**
- With $\{\nabla_\alpha,\nabla_\beta\}=\gamma^m_{\alpha\beta}\nabla_m$ and $\partial W=W(x^m\nabla_m+\partial\theta^\alpha\nabla_\alpha)$, the equation $\delta W=W\,\varepsilon^\alpha\nabla_\alpha$ requires $\delta x^m=+\varepsilon\gamma^m\partial\theta$. The module has $\delta x^m=-(\slashed x\kappa)\gamma^m\partial\theta$ (`STATUS.md` §1).
- Quick check at lowest order: the $\nabla_m$ part of $W$ is $\int(x^m-\frac12\theta\gamma^m\partial\theta)$, whose bulk variation is $\delta x^m-\varepsilon\gamma^m\partial\theta$.
- *Fix*: take $\{\nabla_\alpha,\nabla_\beta\}=-\gamma^m_{\alpha\beta}\nabla_m$ (or rescale $\theta\to i\theta$). The rest is right: the curvature term is proportional to $x^2$, a diffeomorphism gives $\delta W=W\,\xi(\dots)$, and there is no contribution from $t=0$ because $\varepsilon(0)=0$.

**F8. `PROOF_ALLP.md`, header: the list of inputs is incomplete.** Lemma 1 also uses:
- the first paragraph of `PROOF_RANGE.md` §2 (a leading polar coefficient lies in $K$); `PROOF_P2.md` lists it, this file does not;
- `PROOF.md` Lemma 0 (so that $\mathcal H$ is $\mathrm{Diff}_+$-invariant), Lemma 1 (the slice) and Lemma 4 at $k=2$ ($W$ Lagrangian).

Also say that $N$ is an integer.

**F9. Proof of (∗) and item 2: two reasons are missing.**
- "$L$ is an $\mathcal O$-lattice of rank $\rho$" needs finite generation. Reason: if $\psi=\sum_c\alpha_c\psi_c\in L$ and $M$ is the matrix of the $\psi_c$ on a basis, then $\alpha_c\det M\in\mathcal O[t_m]$. With $\varepsilon^e$ the exact power of $\varepsilon$ dividing $\det M$, this gives $\alpha_c\in\varepsilon^{-e}\mathcal O$. So $L\subset\varepsilon^{-e}\bigoplus_c\mathcal O\psi_c$.
- Item 2 shows that the indicator functions are independent. To pass to functionals on *polynomials*, add: a bounded function with compact support that is orthogonal to all polynomials is zero almost everywhere.

**F10. Scope wording outside `PROOF_ALLP.md`.**
- `SYM.md` §5: "$\lambda=(3,0,0,0)$ is proved for all $N$ and $n$" should be "for $N\ge3$, at $\nu$-degree $N+3$, given the inputs of `PROOF_ALLP.md`; not reviewed".
- `STATUS.md` State and `K3.md` §6 say "proved" and "done". They should carry the same condition (as F10 of `REVIEW_P2.md` asked for P2).
- `STATUS.md` State, "equals the enveloping algebra": add "for dominant weights".

**F11. `SYM.md` §5 and `results/p3_module.txt`.**
- "Levels beyond the all-class check where possible": the $N=\frac12$ block starts at $n=5$. All 4 of its non-zero classes lie at $n\le12$ and were already covered. The new content is 28 classes at $n\ge13$, 12 of them non-zero.
- The result file joins several runs. `STATUS.md` gives a command for $N=2$ only. Add the ones for $N=\frac12,1,\frac32$.

**F12. `SYM.md` §2: "That nothing appears later is not proved" can be removed for $\nu\le6$.**
- Each term $k\le p+1$, at fixed $N,\lambda,p$, is a rational function of $q$ whose denominator divides $(q;q)_p$, because it is a product of factors $(q)_{a_i}$ with $\sum a_i\le p$.
- Its degree in $D$ is at most

$$(k-1)(N+1)+\lfloor\tfrac k2\rfloor+8\sum_{1\le m<k/2}(\tfrac k2-m)+U+k\,p'-\tfrac{k(k-1)}2,$$

  where $u$ factors $\nu^2q^n$ are used, $U$ is the largest sum of $u$ distinct numbers in $\{2,\dots,k\}$, and $p'=p-k+1-2u$.
- Beyond that degree the coefficients satisfy the recurrence of $(q;q)_p$. So $\frac{p(p+1)}2$ consecutive zeros imply zero for ever.
- The largest $n$ needed is 24, 34, 47 for $\nu=4,5,6$ and 51 for $\nu=\frac{13}2$ (`bound.py`). I ran the pole sum to $n=47$ for $\nu\le6$ and to $n=51$ for $\nu\le\frac{13}2$. Nothing appears after $n=25$ and $n=28$. The bound is my argument and has not been refereed.

**F13. The label $16'$.** In the text $\chi\in16'$ and $\mathcal H\cong U(\mathfrak L)^*$. In `sym_match.py` the spinor called $S'=16'$ has highest weight $(\frac12)^5$, which is the weight of $\mathcal H$ at $\nu=\frac32$, i.e. the *dual* of $\chi$. So the script compares with $\mathrm{ch}\,U(\mathfrak L)^*$, which is what the conjecture needs, but the docstring and the displayed series call it $\mathrm{ch}\,U(\mathfrak L)$. The choice is visible: the mirror image fails from $\nu=\frac32$, and at $\nu=4$ too. Fix the label.

**F14. The series for $U(\mathfrak L)$ has a derivation.** The text says it was not found written out. The Hilbert series of the pure spinor ring is $P(t)=\frac{1-10t^2+16t^3-16t^5+10t^6-t^8}{(1-t)^{16}}$ (from memory). Given Koszulness, the dual algebra has series $1/P(-t)$. Dividing by $(1+t)^{16}$ for the $\nabla_\alpha$ gives exactly the displayed formula with $y=t^2$. This would replace the parenthesis.

## What I checked, and how

**By hand**
- *Lemma 1.* The weight count for $E_1$; $\Gamma_{j,b}$ has $e_1$-weight at most $b-\frac j2$, including $\Gamma_{3,2},\Gamma_{4,2},\Gamma_{4,3}$. The case $j=b=0$ needs no exclusion here, because a polynomial in $y^{(1)}_m$ does not vanish on the plane. $D_w$ lowers the $T$-degree only through $w\cdot\partial_T$, for every $p$, $N$ and pole order. The plane is stable under $\mathrm{Diff}_+$ and meets the slice in free coordinates.
- *GL$_2$.* Bidegree $(N,p)$; invariance under $b\to b+\varepsilon a$ removes exactly $\hat b_1$; the operator $a\,\partial_b$ is onto for $N\ge p$.
- *§2.* $a(t)\,dt/t$ is a one-form; the $S_r$ action on $\Omega^{\otimes r}$ has no sign; the shift $r+\deg$. In the complex, $\Delta$ on polyvector fields commutes with $S_r$, since the volume form enters only up to sign.
- *§3.* The basis $\zeta_i$; closure; $[\zeta_m,\mathcal D^{(m)}]\subset\mathcal D^{(m)}$; quotient complex and connecting map; Nakayama (graded pieces are finite-dimensional, so infinite rank over $R_{m-1}$ is harmless); the generator count. All facets in items 1 and 2, including $c(l)$ integrated, $c(l)<i$ and $c(l)=s$; the moving facets $t_l=t_m$ give exactly the boundary terms of $\partial_m$. $W_m\to t_m^{m+1}$; the shortest-relation step; the last step. $j>r$ in $Q_r$; the Euler characteristic.
- *§4.* Extremality of every factor, $\lambda=(p,0,0,0)$ as the only irrep seen, the $q$-power $\frac{k(k-1)}2$ for both parities, both $q$-binomial sums.
- *Not trivial.* `PROOF_RANGE.md` covers this family only for $D\le2N+2$ and `PROOF_P2.md` only for $p\le2$. The family reaches $D=p(N+1)$. Nothing is claimed for $A_n$ itself.
- *`SYM.md` §3.* $[t^4]Y^2=-\frac1{12}x_2^2$ on the constraint.

**Own scripts**

| check | result | script |
|---|---|---|
| Theorem B, $S_r$-characters (all Young subgroups), $r=3,4,5$; $r=6$ for $(6),(5,1),(4,2),(4,1,1),(3,3)$; $r=7$ for $(7),(6,1)$ | equal | `thmB_chars.py` |
| Hilbert series of $N_m$ and of $N_m/(s,t_1,\dots,t_m)$, $r=3$ (degree $\le9$), $r=4$ (degree $\le6$), all $m$; together they give freeness in these degrees | as claimed | `star.py` |
| (∗) directly: $\bar\nabla$ injective, $r=3$ (degree $\le9-m$), $r=4$ (degree $\le11-m$), $m\ge1$ | holds | `star.py` |
| module against closed form, new pairs $(p,N)=(1,5),(1,8),(2,5),(2,6),(2,7),(3,6),(4,6),(5,5),(5,6),(6,6)$, every $D$ up to two past the last non-zero one, $n$ up to 51 | all equal | `modA.py` |
| same with $c=0$, $(2,3),(3,3),(3,4)$ (Lemma 1 predicts no dependence on $c$) | equal | `modA.py` |
| full refined formula at $(p,0,0,0)$ against the closed form, $N+p\le6$, $n\le27$ | 9 pairs, 0 wrong | `poles2.py` |
| $U(\mathfrak L)$ from explicit generators and relations, weight by weight, degree $\le5$ | dimensions 304, 1246, 4480, 16969, 62976, 235516; at degree 4, 712 relations of rank 711 (the one identity) | `ul.py` |
| pole sum against $U(\mathfrak L)$ for $\nu\le\frac{15}2$, $n\le38$ | 171 irreps, 0 mismatches; last levels 28, 32, 36 at $\nu=\frac{13}2,7,\frac{15}2$ | `controls.py` |
| stored module data ($n\le12$) against $U(\mathfrak L)$, $\nu\le4$ | equal, except the singlet missing at $\nu=4$ | `dataH.py` |
| that singlet at $n=13$ | 1 | `modnu.py` |
| the $\nu=2$ singlet: $x_2^2$ alone is not annihilated, $x_2^2-c\,(S_1S_2)$ is | hand claim right | `singlet.py` |
| $8_v$, $p=3$, $D-2N=4$, $N=3$ and $N=4$ (new) | 13 and 21, equal to the formula | `misc.py` |

`modA.py` lists only monomials in $x^{(1)}$, which is all the weight allows; it agrees with `kappa_module.monos` where I compared them. In `controls.py` the pole side is the author's `pole_side`; only the algebra side and the controls are mine.

**Controls for Conjecture S** (48 irreps with $\nu\le5$). Each one fails:

| change | first failure | mismatches |
|---|---|---|
| drop the 16 of relations (author's control) | $\nu=\frac52$ | 16 |
| drop the 10 of relations | $\nu=3$ | 10 |
| drop the identity at degree 4 | $\nu=4$ | 2 |
| free algebra on $10+16'$ | $\nu=\frac52$ | 19 |
| wrong chirality of the 16 of relations | $\nu=\frac52$ | 32 (of 64) |
| mirror image | $\nu=\frac32$ | 40 (of 67) |
| no $\chi$ | $\nu=\frac32$ | 35 |

So the author's control is meaningful, and every term of the denominator is tested separately. "Lam $\times$ minuscule = sum of dominant Lam $+\mu$" is valid: the 10 and both 16s of Spin(10) are minuscule. The caps on $p$ and $k$ lose nothing.

**Rerun of the author's scripts**: `allp_family.py` A, B, D and C for $p\le3$, `sym_match.py 12 27` and `sym_match.py 8 16 control` reproduce the stored output exactly; `p3_module_check.py` at $N=2$ reproduces its block. The counts 84, 11, 200, 26/6, 36/16 are right.

## What I did not check

- The inputs: `PROOF.md` Lemmas 0, 1, 4 and Prop. 2, and `PROOF_RANGE.md` §0–§2, beyond what Lemma 1 uses. Their repaired text still has not been refereed again.
- The author's module runs at $p=4$ ($N=4,5$) and `p3_module_check.py` at $N=\frac12,\frac32$ were not rerun as such.
- Theorem B for $r=6$ beyond five Young subgroups, and $r\ge7$ beyond two.
- The two Movshev–Schwarz papers, Witten's transform, Koszulness of the pure spinor ring, and whether Theorem B or the remark on arcs in $\mathbb C^d$ is already in the literature (no web access).
- Module ranks are mod one prime (1048573). A non-zero multiplicity could in principle be too large, never too small.

## Author's response (2026-12-22)

Each finding was checked before any change.
- **F1 accepted.** $A=\mathrm{mult}-h_2+h_3-h_4+\cdots$ has no sign at $h_2=0$ once $k=4$ contributes. Statement 3 is renamed "Upper bound", with a caution.
- **F2 accepted.** Statement 1 now asks for a linear, equivariant, injective map with every leading term invariant.
- **F3 accepted.** New script `nu4_module_check.py`: the three classes to $n=18$, 18, 15, 0 mismatches, one entry after $n=12$ (the singlet at $n=13$). The two unscripted lines are removed from `results/p3_module.txt`. The text says the module's vanishing beyond is not proved.
- **F4 accepted.** I reproduced 384 entries, 368 negative, lowest $-21$, and $-1$ at $N=0$, $35_v$, $n=4$. The filter is stated in `SYM.md`, `STATUS.md` and the docstring.
- **F5 accepted.** Reworded. Your `star.py` and `thmB_chars.py` are kept and were rerun ($r=3,4$; $r=4,5$).
- **F6 accepted.** The interpretation is separated from the conjecture.
- **F7 accepted.** I rederived the sign; the bracket is now $-c\,\gamma^m\nabla_m$.
- **F8, F9 accepted.** Inputs listed, integers stated, both reasons added.
- **F10, F11, F13 accepted.** Wording, counts and commands corrected.
- **F12 accepted.** I rederived the degree bound and tested it term by term (`degree_bound_check.py`: 693 series, none above it, attained for every $k$). The pole sum rerun to $n=47$ for $\nu\le6$ has nothing after $n=25$.
- **F14.** I kept your direct check from generators and relations as the source of the series.
- **Added at the user's request**: `STATUS.md` §0. Existence needs only $\mathrm{Res}\,\mathcal H_n=R^9_n$, not equality with the pole sum.
- **Scripts.** Copied to `review/scripts_allp/` (one absolute path in `dataH.py` made relative); output of the ones rerun is in `output.txt` there. Also rerun: `dataH.py`, `misc.py`, `modA.py` at $(p,N)=(2,5)$ and `poles2.py`. Not rerun by me: `modnu.py`, the other nine pairs of `modA.py`, and the extension to $\nu=\frac{15}2$.
