# Referee report on `PROOF_ONEREL.md` (Theorem D) (2026-12-22)

The referee is an AI agent, not a human expert. All scripts are in `review/scripts_onerel/`. Nothing in the repository was changed.

## Verdict

**I found no fatal error and no gap in the proof of Theorem D.** I re-derived every step by hand. Given its inputs, the theorem follows for every $n$. The findings are missing reasons, two false sentences outside the proof (one in `GRADED.md`, one in §7), wording, and inaccuracies in the table of checks.

| part | verdict |
|---|---|
| reduction, Prop. 1 | **correct with repairs** (F1, F2: the description of the quotient is incomplete). Now tested as a map |
| module, upper bound (§2, §3) | **correct**. Prop. 2 tested as a map; Theorem B″ and $\mathcal K(C)$ tested in all homology degrees |
| module, lower bound (§4) | **correct with repairs** (F9: two short reasons missing). Tested with my own code |
| pole sum (§5), every $g$ | **correct**. Tested for $g\ge1$ up to $\nu=10$, boundary cases $w=(\frac g2)^5$ included |
| framing (Meaning, §6, §7, other files) | **needs corrections** (F3–F8, F10) |

## Findings

No finding is fatal and none is a gap in the proof.

**F1. §1, "Fields" and "Closure": the quotient is not what the text says.** [minor, missing reason]
- *Claim*: after setting to zero the coordinates with $\langle\Lambda,(1,1,1,1,-1)\rangle<\nu$ and $\psi_{45}$, "left are $x^A$ and nine of the ten $\psi_{AB}$".
- *Wrong*: one more coordinate is left, the $\theta$ of weight $h=(\frac12)^5$, call it $\theta_h$. Its degree $\langle\cdot\rangle-\nu$ is $+2$. It is harmless only because elements of degree 0 cannot contain it once the negative coordinates are gone. That argument is missing (`PROOF_HOOK.md` §1 has a table for it).
- *Wrong*: "The remaining five components of $\kappa$ outside $\kappa^{DE}$ act by zero on the quotient." There are six components outside $\kappa^{DE}$.
  - Five (degree $+2$) kill $x^A,\psi_{AB}$ but not $\theta_h$.
  - The sixth, of weight $-h$, does not act on the quotient at all: it maps negative coordinates to non-negative ones.
- *Missing*: why the seven do act. The ideal of negative coordinates is stable because $\kappa^{DE}$ preserves the degree. $\psi_{45}$ is stable because $Q\psi_{45}=\sum\epsilon_{45kij}x^k\kappa^{ij}$ needs a $\kappa^{ij}$. And $x(t)^2$ maps to 0.
- *Repair*: these four sentences. `full_signs.py` finds the dictionary from gamma matrices and confirms all of it, including the displayed formulas for $Q$.

**F2. §1, closure: the weight argument is right, but the result should be written out.** [minor]
- I solved for the parameter and checked it exactly on all generators, $x^4,x^5,\rho$ included (`closure.py`). With $c=2$, $\xi=x\cdot(\kappa_4\times\kappa_5)$ and $\kappa''_D$ as in `PROOF_HOOK.md` §1,
$$Q^2=c\,L_\xi+Q_{\kappa''},\qquad\lambda''=c\big[\epsilon^{BC}(\partial\psi_B\cdot\kappa_C)\,\lambda-\partial\rho\cdot(\kappa_4\times\kappa_5)\big].$$
- With $\lambda''=0$ it fails on $x^4,x^5,\rho^k$. So $\mathrm{Diff}_+$-invariance of $\mathcal A_1^\kappa$ is established.
- *Repair*: put this formula in the note.

**F3. §7: "For $g\ge2$, $\psi_{45}$ and the components $\kappa^{ij}$ no longer drop out" is false.** [wrong statement, outside the proof]
- The proof of Prop. 1 uses $g=1$ only to call the functions linear. The seven symmetries, the closure argument ($\kappa''^{ij}$ still needs $\psi_{45}$), both slices (neither contains $\psi_{45}$) and the pole argument are the same for every $g$. So restriction is an isomorphism $\mathcal H_{g}\to\mathcal A_g^\kappa$ with the same seven symmetries and $\psi_{45}=0$, for every $g$.
- *Numerical support*:
  - as a map (full arc ring) at $w=(0,0,0,1,1)$, $(1,0,0,1,1)$, $(\frac12,\frac12,\frac12,\frac32,\frac12)$. These are $S_5$-images of $g=1$ weights;
  - at the genuine $g=2$ weight $(1,1,1,1,1)$ the kernel of the seven symmetries is $0,1,10,35,60,79,72$ at $n-1=4,\dots,10$, equal to $T_2$ (`g2.py`). This is the reduced model only; as a map from $\mathcal H$ I could check only the lowest non-zero level there, $n-1=5$ (dimension 1, equal).
- *Repair*: replace the sentence. What is open for $g\ge2$ is the counting (products of $g=1$ fields) and the lower bound, not the reduction.

**F4. `GRADED.md` §8, last bullet but one: wrong as worded.** [wrong statement, other file]
- *Claim*: "the rule holds after subtracting $q^3[r+2]_q-q^{2r+5}$ for each way of putting the relation … into a word with $r$ letters."
- There are $r+1$ ways, and the term already counts all of them (its value at $q=1$ is $r+1$). It is subtracted once per word.
- *Failing case*: $\Lambda=(1,1,1,1,0)$, $\nu=4$: one word with $r=1$. Theorem D subtracts $q^3[3]_q-q^7$ times the word's weight once; the sentence says twice.
- *Repair*: "for each word with $r$ letters into which the relation is put".

**F5. "Meaning": Conjecture S is claimed without the argument.** [minor, reason missing]
- Two things are needed.
  - *The sector of $U(\mathfrak L)^*$ is the one-relation algebra.* Grade by $\langle\Lambda,(1,1,1,1,-1)\rangle-\nu$. All letters have degree $\le0$, with 0 exactly for $\nabla_A,\chi^A$. Of the 16 relations at $\nu=\frac52$ exactly one, of weight $h$, has degree 0. The 10 at $\nu=3$ have degree $\le-2$. So the degree-0 part is $T(5+5)/(R)$ for every $\nu$. `PROOF_HOOK.md` §7 only cites a check to $\nu\le9$.
  - *$\dim U_1(w)=T_1(w)|_{q=1}$, not only $\ge$.* This follows from the squeeze at the end of §4, but is not said.
- *Repair*: add both.

**F6. Title, and `STATUS.md`: "the first irreps where a super-Yang–Mills relation acts".** [wording]
- By the note's own "What is new", Theorem P2 already covers irreps where $R$ acts, e.g. $(\frac12,\frac12,\frac12,\frac12,-\frac12)$ at $\nu=\frac52$, for every $n$.
- *Repair*: "irreps where the relation $R$ acts once".

**F7. Theorem D: $\mathrm{Free}_w$ is not defined precisely.** [minor]
- "Counts highest-weight words … by maj" is not a set of words. What is used is the $S_5$-alternating sum of the torus-weight counts of words. The maj convention for equal odd letters (a repeated $\chi$ counts as a descent) is not stated.
- *Repair*: say so. With this reading the displayed formula, including $[r,b]_qf^\alpha f^\beta$, equals the pole sum for all 75 irreps with $g=1$, $\nu\le10$. The author's scripts test only the equivalent alternating sum of $T_1$, not the displayed formula.

**F8. §6, inaccuracies in the text about checks.** [minor]
- *"$\lambda$ is generated by them"* (by $\kappa_4,\kappa_5$) is an observation, not an argument. By F2 the $\lambda''$ that $\kappa_4,\kappa_5$ generate is $\partial\rho\cdot(\kappa_4\times\kappa_5)$. It is nilpotent and has no zero mode. From $Q^2f=0$ one can derive invariance under the modes $\ge1$ of $\lambda$. For the zero mode I have no proof, and that is the mode whose removal changes the count of one-forms. Numerically it holds at every level computed, for the 10 weights with $T_1\ne0$ that I ran. The proof does not use it.
- *"$r=4$ half of them (72)"*: there are 112 distinct twists at $r=4$, so 72 of 112. I ran all 112, in all homology degrees.
- *Reduced model, $w=(1,1,1,1,0)$*: levels $n-1=11,12$ were skipped (predicted zero). The output says so, the table does not.
- *How often the relation is present*: $R$ occurs only if $w-h$ is a weight of a word. That is so in 3 of the 6 weights of the reduced-model test and in 2 of the 5 weights of the families test. The others test the rest of the argument, not $R$. The table should say this.
- *Families, missing control*: nothing shows that $f(vRv')=0$ is needed. I ran it. At $w=h$ and $(\frac32,\frac12,\frac12,\frac12,\frac12)$, dropping the condition gives series that are not invariant.
- *§7, "true in the 7 irreps computed"* (positivity for $g\ge2$): the scripts print a minimum coefficient only for $\nu\le\frac{11}2$, which contains one irrep with $g=2$. The statement is true: I find 35 irreps with $g\ge2$, $\nu\le10$, all with non-negative coefficients.
- *Negative exponents in Theorem B″*: "There the count does fail". In the stored run it fails from $-2$ on, not at $-1$.

**F9. §4: two short reasons.** [minor]
- *(∗∗).* The three listed subspaces do not form a subalgebra; $\mathfrak a=\langle D^{i5},D_k,\nabla_4\rangle$ does. One needs $D^{\cdot5}U+D_kU=\mathfrak aU$, which holds because $\nabla_4\propto\{D_k,D^{k5}\}$. Then PBW for $\mathfrak a\oplus\mathfrak c\oplus\langle D^{i4}\rangle$ gives $U(L)/\nabla_4U(L)$, so exactly $\nabla_4U_0$ is lost.
- *$f(\mathcal W)$.* $\mathcal W$ itself does not exist (logarithm). Define $f(\mathcal W)=\lim_{\eta\to0}f(\mathcal W(\eta,s))$. The invariance argument is then right, with the boundary term $\varepsilon_4(\eta)\log\eta\to0$.

**F10. `SYM.md`, "Progress": "There the relation does come from the diagonals $t_i=t_j$, as expected above."** [overstated]
- In §3 the relation term comes from the contractions with $\lambda$. The quotient lives on the diagonals *and* on $t_m=0$ for the fermion slots, and no map between $R$ and the diagonals is given.
- *Repair*: "the quotient by $\lambda$ is a space of forms on the hyperplanes $t_i=t_j$ and $t_m=0$".

**F11. Notation.** [wording]
- $h$ is the weight $(\frac12)^5$, the components $h_m$, a functional in $U_0^*$ and $\frac k2-m$. $g$ is the grading and a polynomial. $D$ is a derivation and a count. $m$ is a weight, a slot, an induction variable and a window index.
- `onerel_allg.py` says "sec. 7" for a formula that is in §5.

## The seven areas

### Area 1. §1, reduction and Prop. 1
**By hand.** The degree and $g$ of all 26 coordinates and 16 $\kappa$'s; stability of the ideal; closure; both slices.
- *$\psi_{45}$ times two $g=1$ fields*: such terms exist in $B$ and are lost by restriction. Nothing is missed, because injectivity is proved on the slice $x^1=\phi t$, which has no $\psi_{45}$.
- *Slice*: $\rho^1$ is removed by $\lambda$, $\psi_{2B},\psi_{3B}$ by $\kappa_B$, and $x^1_{n\ge2}$ by the generated diffeomorphisms.
- *Surjectivity*: $G|_{\phi=0}\ne0$ stays non-zero where $x^2_1\ne0$ and on the second slice, whose $g=1$, degree-0 functions are functions on the reduced model. Correct.

**By computer.** Prop. 1 as a map: all 16 $\kappa$'s, the constraint, my own gamma matrices, and the note's displayed formulas for the reduced side.

| $w$ | levels $n-1$ | result |
|---|---|---|
| $(\frac12)^5$; $(\frac12,\frac12,\frac12,\frac32,-\frac12)$ | 2–6 | $\dim\mathcal H$ = rank of res = $\dim\mathcal A_1^\kappa=T_1$, same space |
| $(1,1,0,1,0)$ | 2–7 | same |
| $(\frac32,\frac12,\frac12,\frac12,\frac12)$; $(\frac32,\frac32,-\frac12,\frac12,\frac12)$ | 3–8 | same |
| $(1,1,1,1,0)$ | 3–7 (non-zero to 10) | same |

**Not checked.** The inputs `PROOF.md` Lemmas 0, 1, Prop. 2 and `PROOF_RANGE.md` §0. The map at $(1,1,1,1,0)$ for $n-1=8,9,10$ (size).

### Area 2. §1, highest weights
**By hand.** Correct.
- In the basis $w$ the positive roots are $e_A-e_B$ ($A<B$) and all $e_A+e_B$. The second kind raises the degree by 2 at fixed $\nu$, so it kills the degree-0 part. A highest-weight vector of $\mathfrak{gl}_5$ is then one of so(10), and the multiplicity is the alternating sum over $S_5$.
- $\delta_4+\delta_5=1$ is the smallest sum of two entries of $\delta$, so $g(w+\delta-\sigma\delta)\le g(w)$. Every generator of the degree-0 part of $M$ has $g\ge0$, so for $g(w)=1$ only the weight spaces with $g=0,1$ enter.

**By computer.** Only through the comparison of Theorem D with the module (end of this section).

### Area 3. §2, basic one-forms
**By hand.** Every term changes the degree by $\pm1$. $X^B$ and $P$ are invariant under $\kappa_4,\kappa_5$ with the stated sign ($Q$ odd). $Q^-_\lambda X^B=2\epsilon^{BC}\partial(\lambda Y_C)$. Modes: $X^B_1=x^B_1$, $Y_{B,1}=0$, so $X^B_1$ is killed by every contraction. The coefficients are shift-invariant because $Q^-_{\kappa_B}$ kills $\rho$ and $X$.

**By computer** (`reduced.py`), 8 weights with non-zero count and one with zero count, all levels up to two past the last (for $(1,1,1,2,-1)$ only to the last).
- $\dim\mathcal A_1^\kappa=T_1$.
- The lowest part is killed by $Q^-$ and lies in $\mathbb C[x]\otimes\Lambda(Y)\otimes\langle P,X\rangle$. The kernel vectors are killed by $\mathrm{Diff}_+$.
- The graded dimension equals $\sum D(c)$ separately for each number $b$ of $Y$'s, which is finer than the author's test.
- The remark on the filtration by $\psi$-degree is right: 5 instead of 4 at weight $h$, $q^4$ (`psidegree.py`). The note gives no command for it.

### Area 4. §3, counting
**By hand.** The duality and the condition $h_m\in t_m\pi_mR$; injectivity on the hyperplanes (Newton interpolation, divisibility at each step); that $v_1..v_{N-1}$ generate over $R[z]$ acting on $C$; that $C\otimes\Lambda(v)$ embeds in the forms on the hyperplanes and is closed under $d$; the filtration, its stability and both twists; the long exact sequences; the Euler characteristic with sign (the filtration is not symmetric, but only acyclicity is taken from it); every line of the algebra leading to $(\ast)$.
- *Theorem B″*: item 1 holds with $\theta=t_m^{e_m}\prod_{a<m}(t_m-t_a)^{e_{am}}$, because $\Pi_{\le m}$ is constant for fields in $\mathcal D^{(m)}$. The lattice argument uses only that the $\psi_c$ are polynomial and independent. On the special fibre $\theta\to t_m^E$, and $m+1+E>0$ is all that is needed. The factors $t_l-t_a$ cause no problem.

**By computer.**

| check | range | result |
|---|---|---|
| Theorem B″, **all** homology degrees | every twist of the proof for $r=2,3,4$ (16, 44, 112), polynomial degree $\le7,6,6$; 27 random twists: $r=1,2,3,4$ with exponents $\le4,3,2,1$ | homology only in degree 0, equal to $[r]_q!$ |
| $\mathcal K(C)$ as forms on hyperplanes, **all** homology degrees | $N=2,3,4,5$, every $\lvert J\rvert$, degree $\le7,7,10,7$ | $d$ stays in the complex; no higher homology; $H_0$ and $\dim C$ as predicted |
| control | a twist $t_1+t_2$, not tangent | the space is not stable |
| Prop. 3 with its $S_a\times S_b$-character (all contents, any number of flavours) | $N\le4$ complete; $N=5$: 530 of 617 (content, level) pairs | 0 wrong; without $\iota_0$ it fails (25 pairs at $N\le3$) |

### Area 5. §4, lower bound
**By hand.** Brackets and signs, and agreement at $g=0$ with `PROOF_HOOK.md` §4. (∗∗), see F9. The factor $u$ cancels in $Q^sx^4$. All modes are $\ge1$ for every field. Both factors in $Q^sx^4$ have modes $\ge1$, so $Q^sx^4_1=0$. The logarithm, both boundary terms, and $Q^s\mathcal W=-E(0)\mathcal W+\mathcal WE(s)$.
- *Independence*: correct, including $n=1$ against $n\ge2$ for $x^4$, the span of $\frac d{dt}(ut^n)$, the kernel argument at fixed $t$, and the claim that $v\,y\,v'$ spans degree 1 ($\chi^i$ is the bracket of $\nabla_j$ with $D^{ij}$, $j\ne i$).
- *Sums of the two families*: they are covered, because the leading-coefficient argument is applied to the joint space, whose dimension is $\dim U_1(w)$. $\nabla_4\cdot$ is injective on $U_0$ by PBW.

**By computer** (`fam.py`; words, iterated integrals and normal ordering written from scratch). 9 weights: $h$, $(\frac12,\frac12,\frac12,\frac32,-\frac12)$, $(1,0,0,1,0)$, $(1,1,0,1,0)$, $(\frac32,\frac12,\frac12,\frac32,-\frac12)$, $(\frac32,\frac32,-\frac12,\frac12,\frac12)$, $(2,1,0,1,0)$, $(\frac32,\frac12,\frac12,\frac12,\frac12)$, $(1,1,1,1,0)$. The last is the largest: 51 words, one relation removing 2, family I 41, family II 8. Weights 1, 2, 4 and 8 of this list are also in the author's.
- $Q^s$-invariant at every order up to at least the last level of $T_1$; the two families are jointly independent with total $\dim U_1=T_1(1)$; leading terms are invariant and their number per level is $T_1$.
- *Control*: without $f(vRv')=0$ it fails at $h$ and $(\frac32,\frac12,\frac12,\frac12,\frac12)$. $R$ also occurs at $(1,1,1,1,0)$; I stopped the control there for time.

### Area 6. §5, pole sum
**By hand.** Extremality of every factor, both parities of $k$; the split into the $\tau=0$ part and the $\tau$-dependent factor; the Euler expansions; that $q^{ck}$ shifts $w_1$ by $c$; the weights $S+e_i$, $S+h-e_B$, $S$.
- *Continuation*: both sides of the $j$-expansion are polynomials in $q^{n_1}$, so it holds for all $n_1$.
- *Bound*: $p'\ge-n_1+(v_1+v_3)$, and $v_1+v_3\ge w_1+w_3-1$ because two entries of $\delta$ sum to at most 7. $w_3\ge w_4\ge\frac g2$ by dominance, half-integers included. So for $g\ge1$ no case is out of range.

**By computer** (`poles.py`, own code for both sides).

| check | range | result |
|---|---|---|
| pole sum against $T_g$ | all irreps, $\nu\le\frac{13}2$ (50, 17, 3 for $g=0,1,2$); all with $g\ge1$, $\nu\le10$ (75, 28, 6, 1 for $g=1,2,3,4$) | 0 wrong |
| boundary $w=(\frac g2)^5$, $g=1,2,3,4$ | $\nu=\frac52,5,\frac{15}2,10$ | equal |
| full SO(8) pole sum (`sym_match.pole_side`, no truncation to extremal parts) against $T_g$ | $\nu\le\frac{13}2$, $n\le27$, 70 irreps | 0 wrong |
| negative $n_1$ | every case met in these runs | always inside $-p'\le n_1\le-1$ |

### Theorem D as a whole, beyond the author's tables
Module (`kappa_module.block`, mod $p$, from the lowest level) against the displayed formula, 8 irreps not in the author's list: all equal. With the author's 13 this covers every $g=1$ irrep with $\nu\le7$ except $(\frac92,\frac12,\frac12,\frac12,-\frac12)$, which is in Theorem P2.

| $\Lambda$ | $\nu$ | levels $n$ |
|---|---|---|
| $(\frac72,\frac32,\frac12,\frac12,-\frac12)$, $(\frac52,\frac52,\frac12,\frac12,-\frac12)$, $(\frac52,\frac32,\frac32,\frac32,\frac12)$ | $\frac{13}2$ | all, to two past the last |
| $(\frac52,\frac32,\frac32,\frac12,-\frac12)$ | $\frac{13}2$ | to 24 (last non-zero 23) |
| $(3,2,1,1,0)$ | 7 | to 26 (last 25) |
| $(4,1,1,1,0)$ | 7 | to 22 of 23 |
| $(2,2,2,1,0)$ | 7 | to 22 of 26 |
| $(\frac92,\frac32,\frac12,\frac12,-\frac12)$ | $\frac{15}2$ | to 22 of 25 |

### Area 7. Framing
- *"What is new" is right.* 21 irreps with $\nu\le7$; 5 have two variables (Theorem P2). Each of the other 16 has non-zero entries beyond $n=3N+3$ (`newness.py`). Theorems A and C do not meet this family.
- *"What it does not give"* is right.
- *Controls.* The ones for the pole sum (relation inserted like a letter), $Qx=0$, the zero mode of $\lambda$, the wrong sign in the algebra and $f(\nabla_4U_0)\ne0$ can fail and do. Adding $M(c)$ to $D(c)$ is a weak control: it changes the answer trivially. Theorem B″ has no control inside its hypotheses.
- *Stored output.* I reran `onerel_formula.py` (both modes), `onerel_algebra.py`, `onerel_pole.py`, all runs of `onerel_twist.py`, `onerel_forms.py`, `onerel_allg.py 15 48`, four of five runs of `onerel_holonomy.py` and the first run of `onerel_reduced.py`: every line agrees, timings aside.
- *Project rules.* No `onerel_*` script reads stored data, and the two sides of each comparison are computed separately.

## What I did not check, or ran out of time for

- The inputs listed in the note (`PROOF.md`, `PROOF_RANGE.md` §0), and Theorem C and Theorem B beyond rereading the parts used here.
- Prop. 1 as a map at $(1,1,1,1,0)$ for $n-1=8,9,10$, where $\mathcal A_1^\kappa\ne0$, and at any weight with $\nu>4$ except the one level in F3.
- Families I and II at a weight with $\nu\ge\frac92$, and the control without $R$ at $(1,1,1,1,0)$.
- Prop. 3 at $N=5$: 87 of 617 pairs. $\mathcal K(C)$ at $N\ge6$, and at $N=5$ above degree 7.
- Module levels not computed: $(2,2,2,1,0)$ for $n=23..26$, $(\frac92,\frac32,\frac12,\frac12,-\frac12)$ for $n=23..25$, $(4,1,1,1,0)$ at $n=23$, and the author's gap $(2,2,2,2,1)$ for $n=21..24$.
- The author's runs not listed as rerun: `onerel_module.py`, the last four runs of `onerel_reduced.py`, `onerel_holonomy.py 3 1 1 1 1`, `onerel_allg.py` at 13 and 14.
- A proof that $\kappa_4,\kappa_5$ imply the zero mode of $\lambda$ (F8).
- All ranks are modulo one prime, 1048573, also used by the author. Novelty in the literature was not checked.

## Scripts

Run in `review/scripts_onerel/` with `PYTHONDONTWRITEBYTECODE=1` and `PYTHONPATH=../..` (needed only by `modD.py` and `poles.py full`). Build once: `g++ -O3 -march=native -shared -fPIC nla.cpp -o libnla.so`. Weights are doubled. `sp.py` (linear algebra, monomials, derivations) and `model.py` (reduced model, counts) are common code.

| command | what | time |
|---|---|---|
| `full_signs.py` | dictionary $\theta\leftrightarrow\psi$, the 16 $\kappa$'s on the quotient; writes `signs.py` | 1 s |
| `closure.py` | $Q^2=cL_\xi+Q_{\kappa''}$, F2 | 1 s |
| `full.py 2 6 1 1 1 1 1`; `2 6 1 1 1 3 -1`; `2 7 2 2 0 2 0` | Prop. 1 as a map | 2, 1, 8 s |
| `full.py 3 7 3 1 1 1 1`; `3 6 2 2 2 2 0`; `3 6 3 3 -1 1 1` | same | 32, 64, 16 s |
| `full.py 8 8 3 1 1 1 1`; `7 7 2 2 2 2 0`; `7 8 3 3 -1 1 1` | same, upper levels | 134, 95, 38 s |
| `full_g.py 2 7 0 0 0 2 2`; `2 6 2 0 0 2 2`; `2 6 1 1 1 3 1` | the same at $g=2$, F3 | 1, 7, 32 s |
| `full_g.py 5 6 2 2 2 2 2` | same, $(1^5)$; level 5 only | 334 s |
| `g2.py 400 2 2 2 2 2` | seven symmetries at $g=2$ | 238 s |
| `reduced.py 60 1 1 1 1 1 1 1 1 3 -1 2 2 0 2 0 2 2 0 0 2` | Prop. 2 as a map | 9 s |
| `reduced.py 80 3 3 -1 3 -1 3 1 1 3 -1 4 2 0 2 0 2 2 2 4 -2`; `reduced.py 80 2 0 0 2 0` | same | 76, 1 s |
| `psidegree.py`; `lamgen.py` | remark in §2; F8 | 1; 10 s |
| `cplx.py P r deg` for `2 7`, `3 6`, `4 6`; `cplx.py B 1 4 5 6 1`, `B 2 3 12 7 1`, `B 3 2 8 7 5`, `B 4 1 2 6 5` | Theorem B″, all degrees | 11 s at most |
| `cplx.py C N deg` for `2 7`, `3 7`, `4 10`, `5 7` | $\mathcal K(C)$ | 6 s at most |
| `omega.py 90 N`, $N\le4$; `omega.py 560 5` | Prop. 3 with characters | 3; 570 s |
| `fam.py extra w` for 8 weights (`extra`=2 for the first three, 0 otherwise); `fam.py 0 2 2 2 2 0` | families I, II | 0–27 s; 268 s without the control |
| `poles.py all 13 32 0`; `all 17 60 1 14`; `all 20 80 1 18` | pole sum, $T_g$, displayed Theorem D | 1, 6, 34 s |
| `poles.py full 13 27`; `poles.py list 90 3 3 3 3 3 4 4 4 4 4 ...` | full pole sum; boundary cases | 8, 13 s |
| `newness.py` | "What is new" | 1 s |
| `modD.py 170 7 3 1 -1` and similar | Theorem D in the module | 17–75 s each |

## Author's response (2026-12-22)

The findings were checked before any change. I reran most of the short scripts and a part of the long ones; every rerun agreed with the report. Not rerun: `reduced.py`, `omega.py` at $N=5$, `fam.py` at $(1,1,1,1,0)$, the upper levels of `full.py`, `modD.py` beyond one irrep, `poles.py` beyond $\nu=\frac{17}2$ (apart from the boundary cases).

- **F1 accepted.** I had found the extra coordinate $\theta_h$ myself while you were working. §1 has a table of all 26 coordinates and the reasons for the seven symmetries.
- **F2 accepted.** Your formula for $\lambda''$ is in §1, credited to you.
- **F3 accepted.** The sentence was wrong. Prop. 1 is now stated for every $g$, and §7 is rewritten, with the correction marked.
- **F4 accepted.** `GRADED.md` corrected.
- **F5 accepted.** Both arguments added to "Meaning"; $\dim U_1(w)=T_1(w)|_{q=1}$ is stated at the end of §4.
- **F6, F7 accepted.** New title. $\mathrm{Free}_w$ is defined as the alternating sum, with the convention for maj.
- **F8 accepted.** The table of checks is corrected: skipped levels, 72 of 112 twists, where the relation is actually present, the status of "$\lambda$ is generated", the exponent $-1$, positivity. Your control $f(vRv')\ne0$ is listed; I have not added one to my script.
- **F9 accepted.** Both reasons are in §4.
- **F10 accepted.** `SYM.md` corrected.
- **F11 partly.** The functional is now $f'$, the window parameter $\mu$, the polynomial $p$, and the wrong section number is fixed. $D$ and $m$ still have more than one meaning.

**Added by me.**
1. Prop. 3 needs $N\ge1$. At $N=0$ the formula gives $-1/(1-q)$. The case does not occur in the theorem. This was not in your report.
2. Six more weights for families I and II, $\nu\le4$: all as claimed.
3. For $g\ge2$, the upper bound of Prop. 2 extends to basic $g$-forms. Their number equals $T_g$ in the cases computed, three of them at weights that are not permutations of $g\le1$ (§7, `onerel_gforms.py`). Not proved and not refereed.

Your scripts are kept in `review/scripts_onerel/`. The only change is that `sp.py` builds its library. The repaired text has not been refereed again.
