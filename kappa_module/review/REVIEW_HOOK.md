# Referee report on `PROOF_HOOK.md` (Theorem C) (2026-12-22)

Fifth referee pass in this folder (previous: [`REVIEW_ALLP.md`](REVIEW_ALLP.md)). The referee is an AI agent, not a human expert. Scripts for this report are in `/tmp/claude-1000/s/418623423316/scratchpad/review5/` (scratch, not committed).

## Overall verdict

- **Theorem C follows from what is written, given its inputs.** I re-derived every step by hand and found no error in the argument. Both halves (module, pole sum) are correct, for every $n$.
- **There are gaps in the writing, not in the logic.** Several steps are true but their reason is missing (F3, F5–F10). Each one can be closed in one to three lines, given below.
- **Three statements in words go too far or are not argued**: "statements 1–3 are all proved" in `SYM.md` (F1), the title "All representations untouched by the relations" (F2), and "So it proves … Conjecture S" (F3: true, but the argument is not there).
- **The evidence is good, except one control that is empty** (F4). My own code confirms Props. 1 and 2 as statements about maps, the twisted (∗), the $S_a\times S_b$-character, full $\kappa$-invariance of $\Phi_f$, and the theorem at 21 new $\Lambda$.

| part | verdict |
|---|---|
| header, inputs | correct; list incomplete (F7) |
| "Meaning" | true, **reason missing** in two places (F3) |
| "What is new", "What it does not give" | correct |
| §1 table, highest-weight argument, remark on the unitarity bound | correct |
| §1 reduced $\kappa$-action | correct; sign convention not stated (F6) |
| §1 Prop. 1 | correct; reason missing for $\mathrm{Diff}_+$ (F5) and for "generically reduced" (F7) |
| §2 Prop. 2 | correct; same remark on $\mathrm{Diff}_+$ (F5) |
| §3 duality, multiplicity formula, transpose | correct |
| §3 Theorem B′ | correct; one reason missing (F9) |
| §4 algebra, PBW quotient, signs, endpoints, leading terms | correct |
| §4 injectivity | correct; three reasons missing (F8) |
| §4 count, equality level by level | correct |
| §5 extremal part, $q$-powers, summation formula | correct; range of $n_1$ not discussed (F10) |
| §6 checks | numbers reproduced where rerun; one empty control (F4), small points (F12) |
| §7 | correct on the algebra side (checked); module side only asserted |
| `GRADED.md` §8, `STATUS.md` State and table | correct |
| `SYM.md` "Progress" | **overclaimed** (F1) |
| `PROOF_ALLP.md` "Extended" | correct; status not stated (F13) |

## Findings

### Serious

None.

### Moderate

**F1. `SYM.md` §4, "Progress": statement 1 is not proved as worded.** [overclaimed]
- *Claim*: "For the sector untouched by the relations of $\mathfrak L$, statements 1–3 are all proved in `PROOF_HOOK.md`".
- *What is wrong*: statement 1 asks for an **equivariant** injective map. In this sector that means equivariant under $\mathfrak{gl}_3\times\mathfrak{gl}_2$. The map $f\mapsto\Phi_f$ treats $\psi_4$ and $\psi_5$ differently, and so does the quotient $D^{\cdot5}U+UD^{\cdot4}$. It is equivariant under $\mathfrak{gl}_3$ and the torus, not under the $\mathfrak{sl}_2$ that rotates $\chi^4,\chi^5$.
- *Failing case*: apply $\psi_4\to\psi_5$ to $\Phi_f$ at weight $(1,1,1;2)$. The result is not in the span of the $\Phi_{f'}$ at weight $(1,1,1;0)$: the rank goes from 8 to 9 (`gl2.py`). At the level of leading terms it stays 8.
- *Consequence*: none for Theorem C. The count works weight by weight, and characters fix the module. But the natural map that `SYM.md` asks for is still not constructed, even here.
- *Fix*: "statements 2 and 3 are proved, and statement 1 in the weaker form needed for counting (torus-equivariant only)".

**F2. The title of `PROOF_HOOK.md` claims more than the theorem.** [overclaimed]
- *Claim*: "All representations untouched by the relations: $\Lambda=(l_1,l_2,l_3,m,m)$".
- *What is wrong*: `GRADED.md` §8 lists 21 untouched irreps for $\nu\le\frac92$, and only 20 are of this form. The trace, $\Lambda=0$ at $\nu=2$, is untouched and is not covered. That nothing else is untouched at higher $\nu$ is not argued.
- *What I found*: for $\nu\le9$ the trace at $\nu=2$ is the only exception (`untouched.py`).
- *Fix*: a neutral title, for example "$\Lambda=(l_1,l_2,l_3,m,m)$ at lowest $\nu$, every level", and state the converse as checked for $\nu\le9$.

**F3. "Meaning": the conclusion is true, but two steps are not in the note.** [true, reason missing]
- *Claim*: "The sum counts words … graded by $\#\nabla+2\#\chi+\mathrm{maj}$. So it proves the level rule …, Conjecture K and Conjecture S for these $\Lambda$ at this $\nu$."
- *Missing, Conjecture S*: why the multiplicity of $\Lambda$ in $U(\mathfrak L)^*_\nu$ equals the count of free words in five letters. Reason: grade $U(\mathfrak L)^*$ by the $\ell$ of §1. The letters have $\ell\le0$, with $\ell=0$ exactly for $\nabla_{1,2,3},\chi^{4,5}$. The 16 relations at $\nu=\frac52$ have $\Lambda_1+\Lambda_2+\Lambda_3\le\frac32$ and the 10 at $\nu=3$ have it $\le1$, so all have $\ell<0$ and do not act at $\ell=0$. The highest-weight argument of §1 then applies unchanged.
- *Missing, level rule*: the theorem's sum is a highest-weight multiplicity, not a set of words. One needs that words with $n_i$ letters $\nabla_i$ and $b_B$ letters $\chi^B$ have maj-series (descents also at equal odd neighbours)

$$q^{\binom{b_4}2+\binom{b_5}2}\frac{(q)_r}{(q)_{n_1}(q)_{n_2}(q)_{n_3}(q)_{b_4}(q)_{b_5}},$$

  which is the torus-weight formula of §5, and that the rule is meant after extracting highest weights. I checked it by brute force for all 27 irreps with $\nu\le5$, in three letter orders (`words.py`).
- *Also*: what is proved is the $\nu$-refined statement, Conjecture K$_\nu$ of `PROOF.md`, not Conjecture K at these $\Lambda$ (which sums over $\nu$).
- *Fix*: add these two paragraphs.

### Minor

**F4. §6, first row: the control is empty.** [overclaimed]
- *Claim*: "control $(l_1,l_2,l_3,m,-m)$ … control always fails".
- For $m>0$ this weight has $\langle\Lambda,(1,1,1,1,-1)\rangle=\nu+2m>\nu$, so by the remark in §1 its entry is zero. Indeed no such entry occurs for $\nu\le6$. The control compares the formula with nothing, and would "fail" for any formula. It only excludes a global flip of chirality.
- *Fix*: change the formula instead. Against the pole sum, 28 irreps with $l_3>0$, $\nu\le6$ (`ctrl.py`):

| change | wrong |
|---|---|
| none | 0 of 28 |
| weight of $\chi$ 1, or 3, instead of 2 | 28, 28 |
| $\beta$ not transposed | 17 |
| $\binom{a+b}b$ instead of $[a+b,b]_q$ | 23 |
| only the smallest $b$ | 10 |

**F5. $\mathrm{Diff}_+$-invariance of $\mathcal A^\kappa$ is used without a reason.** [reason missing]
- *Claims*: Prop. 1, "the reduced symmetries reach the slice $x^1=\phi t$"; Prop. 2, "diffeomorphisms are squares of $\kappa$-transformations (Lemma 0)".
- Lemma 0 is about $B$ and all 16 components. Here only six act, on $\mathcal A$. In Prop. 1 one cannot yet say that $f\in\mathcal A^\kappa$ comes from $\mathcal H$.
- *Fix*: the reduced algebra closes by itself. For commuting $\kappa_4,\kappa_5$ put $\xi=x\cdot(\kappa_4\times\kappa_5)$. Then

$$Q^2\psi_D=c\,\xi\,\partial\psi_D+x\times\kappa''_D,\qquad\kappa''_D=c\,\big[\epsilon^{BC}(\partial\psi_B\cdot\kappa_C)\,\kappa_D-\partial\psi_D\times(\kappa_4\times\kappa_5)\big],$$

  and on $x$, using $(x\times\kappa_4)\times(x\times\kappa_5)=\xi x$, one gets $Q^2x=c\,\partial(\xi x)$ plus the $\kappa''$-variation. Where $x^1_1\ne0$, polarising gives every $\xi\in t\,\mathbb C[[t]]$.

**F6. §4: "This fixes $c=2$" depends on an unstated convention.** It holds for commuting $\kappa$, so that $\delta$ is an odd derivation (as in Lemma 0). With an anticommuting parameter, $\delta\psi$ is odd and the same calculation gives $c=-2$. Say which one is meant; the control "$c=-2$ fails" is otherwise confusing.

**F7. Inputs.**
- "Generically reduced" is not in `PROOF_RANGE.md` §0. Reason: where $x^-_1\ne0$ the constraint solves for $\phi$, so $\{\phi=0\}$ is there a bundle over the quadric $x_{\perp1}^2=0$ in $\mathbb C^8$, which is reduced and irreducible.
- Add to the list in the header: the refined pole formula of `PROOF.md` §2, taken as the definition of the pole sum, and the proof of Theorem B in `PROOF_ALLP.md` §3, on which Theorem B′ rests.
- The last step of Prop. 1 does not need normality: $F=G/\phi^m$ with $G\notin(\phi)$ is all that is used.

**F8. §4, injectivity: three assertions without a reason.** All three are true.
- *The connection of $W'$ lies in $L$.* $L$ is an ideal of $L_{\rm ext}$, and with $a_4=\psi_4D^4$, $a_5=\psi_5^sD^5$ the only term outside $L$ cancels because $\{D^{\cdot4},D^{\cdot4}\}=\{D^{\cdot5},D^{\cdot5}\}=0$:

$$A'=e^{\mathrm{ad}\,a_4}e^{\mathrm{ad}\,a_5}(x^i\nabla_i)+e^{\mathrm{ad}\,a_4}\sum_{n\ge0}\frac{(\mathrm{ad}\,a_5)^n}{(n+1)!}[a_5,\partial a_4].$$

- *Fewer $\chi$'s than $\psi$'s.* Each $\psi D$ adds one $\psi$. It adds a $\chi$ only when it hits a $\nabla$; on a $\chi$ it removes one, and $[a_5,\partial a_4]$ has two $\psi$ and no $\chi$. A second $D$ on $x^i\nabla_i$ always meets the $\chi$ made by the first.
- *Independence of iterated integrals.* "Free variables" is not enough. Use item 2 of Theorem B: the kernel of $\sum_wf(w)I_w$ is, on the ordered region belonging to the letters, $f(w)$ times a non-zero weight; if it is orthogonal to all polynomials it vanishes almost everywhere, so $f=0$.

**F9. §3: polynomiality is stated for $\mathcal D$ only.** The Claim is about the whole complex $\Lambda^k\mathcal D$. Reason: $\Delta_\pi$ differs from $\Delta$ by contraction with $\sum_{l>a}dt_l/t_l$, which maps $\mathcal D$ to $R$ and hence $\Lambda^k\mathcal D$ to $\Lambda^{k-1}\mathcal D$. The other changes listed in the proof are complete and correct.

**F10. §5: what happens for $n_1<0$ is not said.** The expansion of $(q)_{n_1+p}/(q)_{n_1}$ and the comparison of "the coefficient of $q^{(j+1)l_1}$" treat $l_1$ as free. No wrong term enters. In the highest-weight extraction $w_1\ge l_1\ge l_3\ge w_3$, and the factor $1/(q)_{n_3}$ forces $\frac b2\le w_3$, so $n_1\ge0$. (Also $(q^{n_1+1};q)_p=0$ for $-p\le n_1<0$.) Add one line.

**F11. Notation.** $a$ is a grading parameter, the number of $\nabla$'s and the index of the hyperplanes $t_l=t_a$; $m$ is a weight, a pole order and the induction variable; $b$ is a grading parameter and the number of $\chi$'s. In the proof of Theorem B′ two meanings of $a$ and of $m$ meet in one formula. Rename.

**F12. §6 and the scripts.**
- The commands `hook_module.py`, `reduced_model.py`, `hook_holonomy.py` and `hook_identities.py B` are given without their arguments. `STATUS.md` lists only part of the runs.
- "All levels up to two past the end": the runs start one level below the first non-zero one, not at the lowest level. My runs start at the lowest and find nothing extra.
- `reduced_model.py` silently drops monomials with more than ten $\psi$'s (`if H<=10`). Harmless for the runs shown ($\nu\le\frac92$), wrong without warning for $\nu>5$. Make it an error.
- `hook_poles.py` in mirror mode prints a count that does not belong to the irreps tested ("irreps 1 (with fermion pairs b>=2: 2)").
- "The split is … not shown to be necessary: at the two weights tried" is correct. I ran the unsplit version at four more weights, $(\frac12,\frac12,\frac12;1)$, $(\frac32,\frac12,\frac12;1)$, $(1,1,1;2)$, $(\frac32,\frac32,\frac12;1)$: leading terms invariant each time.

**F13. `PROOF_ALLP.md`, "Extended …"** does not say that Theorem C was unreviewed when the line was written. The other files do. Add the status.

## What I checked, and how

**By hand**
- *§1.* The $\ell$ of all 26 coordinates, with $\theta$ in the spinor with an odd number of minus signs (this matches `kappa_module.py`); all positive roots; $\ell\le0$ on $M$ and $\ell(\phi)=0$, so $\phi^{-1}$ is harmless; the same for $(1,1,1,1,-1)$. Uniqueness of the form of $\delta x^l$. Prop. 1: injectivity, the lift $F$, the pole argument, why $G_0\ne0$ gives a non-zero class in $M'/\phi$, invariance of $\phi$.
- *§2.* Both localisations, the triangular change to $Y$, independence of the $Y$-monomials, intersection.
- *§3.* Duality with one-forms, the shift $q^{r+b}$, sign and transpose for the odd fields. Theorem B′ line by line: all facets with the weight, item 1, the moving facet, independence, lattice, shortest relation, $\epsilon=0,1$, last step, $j>r$, Euler characteristic, invariance of $\pi$ under $S_a\times S_b$ only.
- *§4.* All brackets, the three-$D$ Jacobi identity, PBW ordering $\Lambda(D^5)\,U(L)\,\Lambda(D^4)$, the sign in $\delta W=-E(0)W+WE(s)$, $\varepsilon_5(0)\ne0$, modes $\ge1$ in the $O(s)$ change of $\delta x$, leading coefficients, the count.
- *§5.* Extremality of each factor, the $q$-power of every sum, balance condition, both parities of $k$.
- *§7.* $\ell$-count for $(1,1,1,1,-1)$: letters $5+5$, one relation at $\nu=\frac52$, $\psi\in\Lambda^2\mathbb C^5$. By the same weight count I expect Prop. 1 to carry over.

**Own scripts** (written from the definitions; no import from `hook_*` or `reduced_model.py`, except where named)

| check | result | script |
|---|---|---|
| **Prop. 1 as a map**: arc ring with all 16 components of $\kappa$ and the constraint; kernel, image of res, comparison with $\mathcal A^\kappa$. Weights $(1,1,0,0,0)$, $(\frac12)^5$, $(\frac32,\frac12,\frac12,\frac12,\frac12)$, $(1,1,1,0,0)$, $(1,1,1,1,1)$, $(\frac32,\frac32,\frac12,\frac12,\frac12)$, from at most one level below the first non-zero one to one past the last | res injective, image equal to $\mathcal A^\kappa$ at every level | `maps.py` |
| **Prop. 2 as a map**: lowest $\psi$-part killed by $\psi\to\psi+x\times\kappa$, by $\mathrm{Diff}_+$, and polynomial in $x,Y$; graded dimension for each $b$ separately. The six weights above, $(2,1,1;2)$, and $(\frac32,\frac32,\frac32;1)$ (mixed $b=1,3$) | 0 failures; dimensions as in §3 for each $b$ | `maps.py` |
| Theorem B′ with its $S_a\times S_b$-character (all Young subgroups), all splits of $r=4,5$ with $b\ge1$, some with $r\le3$ | equal | `twB.py` |
| same, $r=6$, $(a,b)=(4,2),(3,3),(2,4)$ | equal for 20 of 29 subgroups; 9 skipped for size | `twB6.py` |
| twisted (∗): $\bar N$ has the stated series and $\bar\nabla$ is injective, $r=2,3,4$, every $a$ and $m$, degree $\le9,11,12$ | holds, 38 cases | `starB.py` |
| **$\delta\Phi_f=0$ to every order in $s$** up to at least the last level (stronger than leading terms), computed from $W'$, 9 weights up to $(\frac32,\frac32,\frac12;1)$ and $(2,1,1;2)$ | 0 failures; $c=-2$ fails | `holo.py` |
| same runs: structure of $W'$, independence of the $\Phi_f$, leading terms per level | as claimed | `holo.py` |
| Theorem C against `kappa_module.block`, 21 $\Lambda$ not in the author's list, $\nu\le\frac{15}2$, from the lowest level to two past the end, $n\le26$; includes $m=l_3$, $m=0$, $(\frac52)^5$ | all equal | `modC.py` |
| Theorem C against `sym_match.pole_side`, $\nu\le8$, $n\le31$ | 92 irreps (with $\Lambda=0$), 0 wrong; no other entry with $l_1+l_2+l_3=\nu$; none violates the bound | `poleC.py` |
| §5 identity as Laurent polynomials in $q^{1/2},u_2,u_3,z$, $j\le14$ | exact | `psum.py I` |
| extremal $k$-sum, own code, against the formula, $\nu\le10$ | 171 irreps (138 with $l_3=m$ or $m=0$), 0 wrong | `psum.py E` |
| own $f^\mu$ from tableaux against `hook_formula.py` | 172 irreps, equal | `myform.py` |
| §7: saturating irreps of $U(\mathfrak L)^*$ against $\mathfrak{gl}_5$ letters with one relation, $\nu\le9$ | 198 irreps, equal | `sec7.py` |

**Rerun of the author's scripts.** `hook_poles.py` (both modes), `hook_algebra.py`, `hook_identities.py` (S, all six B cases), all eight stored cases of `hook_holonomy.py`, five cases of `hook_module.py`, five weights of `reduced_model.py` and its $c=0$ control: every line equals the stored output, apart from timings.

**Rules of `CLAUDE.md`.** None of the `hook_*` scripts, nor `reduced_model.py`, reads stored data. The two sides of each comparison are independent: `hook_formula.py` is imported only for the comparison, for polynomial helpers and to choose the range of levels. Negative controls exist for §1, §4 and §5; there is none for Theorem B′.

## What I did not check

- The inputs: `PROOF.md` Lemmas 0, 1, Prop. 2 and the derivation of the refined pole formula; normality and irreducibility beyond F7.
- The untwisted proof of Theorem B beyond rereading it with the weight inserted.
- The stored runs not listed above, in particular the partial case $(\frac52,\frac52,\frac52,\frac12,\frac12)$ and the 510 s run at weight $(2,1,1;0)$.
- $\Lambda=(\frac72,\frac52,\frac32,\frac32,\frac32)$ in the module: my run stopped at a 1.5 GB memory limit.
- Exactness of the twisted complex in higher degrees and independence of the twisted $\psi_c$ were checked by hand, not by script.
- Ranks are mod one prime (1048573 in the module, 1000003 in my code).
- Novelty of Theorem B′, of the split endpoints or of the formula in the literature (no network access).

## Author's response (2026-12-22)

The findings were checked before any change: rerun of your scripts (all of the short ones, part of the long ones; not `twB6.py`, and one case of `modC.py`), and own code for F5.
- **F1 accepted.** Rank 8 to 9 reproduced. `SYM.md` now says statements 2 and 3 are proved, and statement 1 only in the torus-equivariant form. `PROOF_HOOK.md` §4 says the equivariant map is missing.
- **F2 accepted.** New title. The converse is stated as checked for $\nu\le9$ (rerun to $\nu=\frac{13}2$), with the trace as the one exception.
- **F3 accepted.** Both arguments added. I had found the first gap myself while you were working. For the level rule I use the shuffle theorem of Garsia and Gessel. "Conjecture K" is now K$_\nu$.
- **F4 accepted.** The mirror control is removed. `hook_poles.py ... controls` changes the formula instead, and gives your numbers: 28, 28, 17, 23, 10.
- **F5 accepted.** Your closure formula is in §1. I checked it with separate exact code, now part of `hook_algebra.py`.
- **F6, F7, F8, F9, F10, F11, F13 accepted.** Convention for $\kappa$, inputs, reasons, polynomiality, the case $n_1<0$ and notation repaired. The connection of $W'$ was rederived. The grading is now $\ell=2(\Lambda_1+\Lambda_2+\Lambda_3-\nu)+(\Lambda_4-\Lambda_5)$, without parameters.
- **F12 accepted.** Commands have arguments, the range of levels is stated correctly, `reduced_model.py` stops with an error above ten $\psi$, the mirror mode is gone.
- **Added by me.** (i) §5 now derives the $s$-sum from the word count, which was missing. (ii) A control for Theorem B′: with exponent $e$ in $\pi$ the special-fibre step breaks down exactly for integers $e\le-(a+2)$, and the count fails exactly there in 11 cases. (iii) "What is new" now says that Theorem P2 already covers $l_2+l_3\le2$, fermions included: 12 of the 43 irreps with $\nu\le6$ are new.
- Your scripts are kept in `review/scripts_hook/`. Only paths were changed, and `la.py` now builds its library.
