# Referee report on `PROOF_RANGE.md` (2026-12-22)

## Verdict: correct after listed repairs

I found no error that breaks the theorem. One statement in §5 is false as written, one step of Lemma I skips a case, and the proof of Lemma I⁺ has a missing base case, one wrong constant and three unstated steps. Each repair is short and is given below. None changes the statement of the theorem, of Lemma I or of Lemma I⁺.

"Correct" here covers the range theorem and the in-scope parts of `PROOF.md`. It says nothing about gaps (V), (L) or $n>3N+3$. Limits of this review are at the end.

## A. Findings that need a repair in the proof

**A1. §5 item 1: "kills every other product at every polar level … so they are killed as well" is false.**
A product with no lead is a combination of products with a lead, so $F_g$ takes a non-zero value on it whenever $g$ occurs in that combination.
- Counterexample: two $x$ slots, $D=K=12$, $N=5$ (polar levels $r\le6$), $g=1\otimes e_1$. On $\Delta_{12}$, $e_1\otimes e_1=\frac19(1\otimes e_1+e_1\otimes1)$, so $F_g[e_1\otimes e_1]=\frac19$. This product has level 6 and is polar.
- Repair: replace the claim by "$F_g$ kills all other products that have a lead; a leadless product on which $F_g\ne0$ comes from $g$ by replacing a $1$ with some $e_p$, so its level is strictly higher". The leading term by level is unchanged, and item 3 (order by $\theta$-number, then level) goes through.
- For the functionals of item 2 the claim is true, because they kill every product with a lead.

**A2. §4, Lemma I, "Reduction": the point $\kappa=\kappa_*$ is skipped for leadless products containing $e_p$'s.**
The formula divides by $\kappa_*-\kappa$. The text treats $\kappa=\kappa_*$ only for all-$\delta$ products. If $g''$ contains an even number ($\ge2$) of $e_p$'s, $\kappa_*$ is an integer, and there $g''$ is not reducible.
- Repair: at $\kappa=\kappa_*$ one has $\sum_ig''(e_{p_i}\to1)=0$, a non-trivial relation among distinct products with a lead. If all of them have level $\le\omega$, this contradicts the induction hypothesis at $\kappa_*$, so $\kappa_*$ is not a usable point. If one has level $>\omega$, the coefficient of $g''$ was already shown to vanish at an earlier stage.
- Enumeration over 2499 stages ($d=3,4,5$): no unresolved case.

**A3. §4, Lemma I⁺: no base case, and "$C\ge8.5$" fails for $d=2$.**
- For two $S$ slots, $K=7$, $R=3$: $C=7$, and the zeros $2,3,4$ and $5,4,3$ are only four distinct points, not six.
- Repair: treat $d=2$ by direct count, as in Lemma I. There are at most $2R-2$ functions in each of the cases $xx$, $xS$, $SS$, against $K-3\ge2R-2$ points, with distinct poles and $\delta$'s. For $d\ge3$ the last case has $C\ge10.5$, so the six zeros are distinct.

**A4. §4, Lemma I⁺: the margin for all-$S$, $|B(h)|\ge2$ is $V$, not $V+1$.**
There are $2V-1$ usable points and $V-1$ poles and $\delta$'s from slot $d$. All-$\delta$ exclusions lower it further (8 at $V=9$). Only $\ge2$ is needed, and $V\ge2$ gives it.

**A5. §4, Lemma I⁺: three steps are used but not stated.**
1. The induction hypothesis at $K-\kappa$ needs $K-\kappa\ge2r(h)+1$. This is automatic if an $S$ slot remains. If none remains, then $e\le1$ and $K\ge2R+1$, so it holds for all $\kappa\le2V$.
2. Vanishing at fixed $\kappa$ is only modulo $\sum_{B(h)}k_i=C-\kappa$. One must fix a normal form that eliminates $k_{i_0}$ with $i_0\in B(h)$, $i_0\ne d$, for all $g=h\otimes u$ at once. The coefficients of $k_ih$, $i\ne i_0$, must also be shown to vanish; the same count does it.
3. The last case peels a second slot $i$. That needs the $V=1$ stage to have been run for slot $i$ too. It can be, since that stage uses only $\kappa=2$ and constant coefficients.

## B. Errors of wording or side claims (theorem unaffected)

**B1. §2, last line: "off by one inside the range" is false.** At $D=8$, $N=3$, $\lambda=(1,0,0,0)$ ($n=12$) the $c=0$ module exceeds $A_n$ by 2. The correct statement: the excess is the multiplicity of $\lambda$ in (three missing families)$\,\otimes\,\mathbb C[y,S']$, summed over pole orders. I checked this at $D=7.5$ and $8$: it reproduces every excess (2 and 6 classes) and gives no others. That is also a good end-to-end test of the family count in §5.

**B2. §6: "all classes with $D=7.5,\dots,9$ in the range".** `range_H.py` runs only over $N\le D-2$. Classes with $N\ge D-1$, where the $k=2$ term is absent, are in the range but not tested. The docstring says so; the text and `STATUS.md` do not.

**B3. Claimed checks with no script.**
- Lemma A "separately for $S_1$": `d_algebra_check.py` covers $S_2,S_3,S_6$ only.
- Lemma B at next order: `function_class_check.py` covers the $x$-slot term $T\cdots y_mT$ only, not the $S$-slot terms $TTS_l$, $TTTy_m$, nor the leftover $\slashed y_mT$.
- Both statements are true (section C). Scripts should be added, given rule 3 of `CLAUDE.md`.

**B4. §0 is terse in four places.**
- $\ker\rho$ is the space of $\mathfrak n^+$-invariants of $\mathcal H$, not $\mathcal H$.
- Regularity near $z\ne0$ suffices because $\{\phi=0\}$ is irreducible, which should be said. It is: over $x_1\ne0$ it is a bundle over an irreducible hyperplane section, and $x_1=0$ has codimension 8.
- The slice exists only $\phi$-adically. That is enough, because the order of the pole can be read in the completion.
- At $\phi\ne0$ the residual symmetry is $D_w+O(\phi)$ and moves $x_1$. Only the leading coefficient is $D_w$-invariant.

**B5. §2 item 1** should say why $Z$ restricts to $T=0$: $ZT_a=\frac12\{D_a,D_a\}T_a=0$.

**B6. Low $N$.** This part rests on the formula for $f_b$, which `STATUS.md` states but does not derive. I derived it (section C); a short derivation should be in `PROOF.md`, since the theorem now uses it.

**B7. `PROOF.md`, Lemma 1.** The symmetry algebra closes only with field-dependent parameters, so "orbit" should be "leaf". The argument needs one more sentence: the $\kappa_1$ modes and diffeomorphisms span an involutive distribution on $\phi\ne0$, transverse to the slice, and the gauge-fixing map is polynomial in $\phi^{-1}$.

## C. What I checked

**Re-derived by hand**
- Start of the $k$-th term; $r\le D/2$ from $D\le2N+2$; weights and levels of $z,T,x_1,y_m,S_l$, including half-integer cases; $a\ge N+1$.
- Lemma 0 on $\theta$ and $x$; Prop. 2; Prop. 3 (i)–(ii); codimension 8 of $\{x_1=0\}$; the formula for $f_b$.
- Lemma 5 for $k=2$ directly: $\slashed v\slashed x_1=0$ forces $v\propto x_1$, and the $8_s$ component vanishes.
- $D_w$ with every compensating transformation. $x^+$ keeps only its $t^2$ mode ($\delta x^+\propto w\cdot T\,t^2$), so no shift of $x^+_m$, $m\ge3$, is missing. $T=T_1t$ is restored by $\kappa_1$, $x_{\perp2}=0$ by $\mathfrak n^+$, which also shifts $S_1$ by $\slashed aT$.
- Character of $K$ against the $k=2$ term, including $8_v$ for even and $8_s$ for odd $T$-degree.
- Lemma B for all $m$ by binomial ratios; the two corrected leads.
- Lemmas I and I⁺ line by line, with the repairs above.
- §5: ordered tensors map to $E_1$ and the evaluation formula survives supersymmetrisation; the $\theta$-then-level argument; $\sum_iF[k_ig]=0$; other slots' corrections do not contribute at leading level.

**Independent scripts** (own gamma matrices and code, `/tmp/claude-1000/s/418623423316/scratchpad/review/`)
- `flow.py`: at finite $\phi$, with $y_3,y_4,y_5$ and $S_1,S_2,S_3$, the explicit map to $\hat x_k,\hat S_k$ ($k=2..6$) is exactly invariant under my residual symmetry through the orders that matter. Controls (no $S_1$ shift, wrong sign, $\delta z=0$) fail.
- `part2.py`: Lemma A on $S_1$; the corrected leads; ratios $-3$, $-1$, $-6$ and $1$.
- `classes.py`: all function classes of Lemma B in both slot types, $m,l\le12$, and that the top level is really attained.
- `kb.py`, `kdim2.py`: $\dim K$ by $x_1$-degree. It equals the claimed value at every $N$ tested between $0$ and $3.5$ (a few values skipped), in these sectors: no modes, $b\le2$; one $S_1$, $b=0$; one $y_3$ or $S_2$, $b=0$. At a fixed generic $x_1$ it is also right for one $S_1$, and for one $y_3$ or $S_2$. A control at $N=-1$ fails, as it should. The cutoff $N\ge3$ is safe and looks stronger than needed.
- `lemma.py`: ranks with the basis functions entered directly. Lemma I in 482 of 482 cases, I⁺ in 417 of 417 cases inside its hypothesis ($d=2$, $K\le60$; $d=3$, $K\le36$; $d=4$, $K\le24$; $d=5$, $K\le21$; $d=6$, $K\le20$). For $d=3$ this goes well past $K=18$, where all-$\delta$ exclusions first occur.
- `stages.py`: the counts in the proofs of I and I⁺ at 2499 stages. All margins suffice when an $x$ slot is peeled if there is one, as the text requires.

**Author's scripts**
- Re-run in a scratch copy with identical results: `d_algebra_check`, `function_class_check`, `missing_families_check`, `low_N_exact` (439 classes, 59 non-zero), `range_H` at $D=7.5$, `range_target`.
- `range_target.py` shares no code with the module builder. It agrees with the $A_n$ definition on its 27 classes at $n=12$.
- The parity filter is legitimate. $A_n$ is defined only for $N\equiv l_2$ mod 1, and the $k=2$ term, unlike $k=1$, contains both parities of $\lambda$ at a given $D$.
- New cases, same module code: $D=9.5$, $N=4.5$ and $D=10$, $N=4$ (both $n=15$, at the lower edge of the range): 19 and 23 non-zero classes, 0 mismatches.

## D. What I did not check
- `range_H.py` at $D=8,8.5,9$ was not re-run; I only compared the stored files' class counts.
- $\dim K$ by script beyond the small sectors listed. The general case rests on the hand argument.
- The normality and factoriality theorems (Mustaţă, Grothendieck) are used as cited. For $k=2$ factoriality is not needed.
- `PROOF.md` for general $k$, Prop. 3 (iii), the refined pole formula, and the comparison with S18.
