# Referee report on the draft `paper_module/`

Independent review of `main.tex` and `sections/*.tex`. The reviewer (an AI agent) did not write the draft or the notes. Line numbers are those of the `.tex` files at commit `b3ebb86`. Own scripts are in `scripts/`. They import nothing from `kappa_module/` or `checks/`. Only `t_poles12.py` reads stored data, for a comparison after its own computation.

## Verdict

I found no false theorem. The arguments that are new in the draft (Lemma 2.5 and Propositions 2.6, 2.7; all of Section 3; Theorem 5.1; Lemma 8.3, Theorem 8.4, Corollary 8.5) hold. I followed each one line by line.

- Theorem 3.1 holds by hand for every $N\ge0$, half-integers included. No step needs $N$ large.
- Corollary 8.5 is logically complete. I reproduced both sides with separate code.
- The draft is honest about the main point: Conjecture K, positivity for all $n$ and the edge classes at large $n$ are open.

Two sentences in the abstract and the introduction claim more than the text supports (F1, F2). Two rows of Table 2 are wrong or incomplete (F3, F4). The remaining findings are small gaps, missing conventions and points of presentation. None of them affects a theorem.

## Findings

Severity: *error* (a statement is wrong as printed), *gap*, *overclaim*, *unclear*, *minor*.

### F1. Abstract: the vanishing theorem is not enough, and it was not checked in the stated region. Overclaim.

*Location.* `00_abstract.tex`, line 2: "the conjecture would follow in a large region from a vanishing theorem, which we have checked but cannot prove".

*What is wrong.*

- Vanishing gives multiplicity $=\chi_{E,\nu}$. To get Conjecture K one also needs $A=\chi$ for $\nu>\max(0,E-6)$. That follows from the strata formula (ST), which is Observation 8.6: computed, not proved. Section 9.4, item (1) (`09_outlook.tex`, line 71) says this correctly.
- The vanishing was checked for $E\le6$ (and $E\le7$, $\frac{15}2$ in part), not in the "large region" $\nu>E-6$, which is unbounded in $E$.

*Fix.* For example: "in a large region the conjecture would follow from a vanishing theorem together with an explicit identity between characters. Both have been checked in a finite range; neither is proved."

### F2. Introduction, Theorem 1.6: "$n\le12$" does not follow from what is stated. Gap in the statement.

*Location.* `01_intro.tex`, lines 67-69 and line 71.

*What is wrong.* "$n-1-\nu\le6$ [...] Together with a direct computation for each level, this gives $\mathrm{ch}\,H_n=A_n$ for $n\le12$." This argument stops at $n=11$. At $n=12$ six classes with $A\ne0$ have $E>6$: five with $E=\frac{13}2$, $\nu=\frac92$, and one with $E=7$, $\nu=4$. My own pole sum gives exactly these six. They need the separate cohomology computation in the proof of Corollary 8.5. The direct computation alone gives only upper bounds, because it is done modulo a prime. The introduction does not say so.

*Fix.* "Together with upper bounds from a direct computation at each level, and the cohomology of six further classes at $n=12$, this gives [...]".

### F3. Table 2, row "$3N+3<n\le4N+5$, $13\le n\le15$, $N\ge\frac32$": wrong counts. Error (counting).

*Location.* `09_outlook.tex`, line 57: "176 non-zero classes, 45 with a $k=3$ term".

*What is wrong.* `kappa_module/results/verify_range3.txt` has 176 and 45 only if the block $D=7.5$, $N=1.5$, $n=10$ is included (8 classes, 4 with a $k=3$ term). For the range printed in the table the numbers are 168 and 41. `kappa_module/STATUS.md` (line 89) states the extra block; the draft lost it.

*Fix.* Either 168 and 41, or add "and $(D,N)=(\frac{15}2,\frac32)$, $n=10$".

### F4. Table 2, row "$c=0$ instead of $c\ne0$: fails at $n=5,8,9$". Error (incomplete, reads as a full list).

*Location.* `09_outlook.tex`, line 60.

*What is wrong.* The source (`results/verify_a.txt`, `H_edge_c0_control.json`) is a run on the edge classes only. Over all classes the model with $c=0$ also fails at $n=6$ and $n=7$. My code finds, for $c=0$, a second copy of $(1;0,0,0)$ at $n=6$, $\nu=3$ (module 2, pole sum 1), and two failing classes at $n=7$. It fails at every $n$ from 5 to 9.

*Fix.* "edge classes: fails at $n=5,8,9$; all classes: at every $n$ from 5 to 9".

### F5. Lemma 6.1 is false as printed unless an ordering convention for the odd parameters is added. Unclear (sign).

*Location.* `06_free.tex`, lines 38-50, `lem:closred`.

*What is wrong.* Equations (Qred1), (Qred2) are written "with commuting parameters", with the parameter to the right of $\partial\psi$, $\partial\rho$. The parameters $\kappa''_D,\mu''$ of the lemma are odd. If they are inserted in (Qred2) in the printed order, $Q^2x^A$ has the wrong sign in the $\kappa''$ term. I found this by an exact computation (`scripts/t_closure.py`): with $\kappa''$ to the right the identity fails for $x^1,\dots,x^5$; with $\kappa''$ to the left it holds on all fields for modes $\le4$. The source note (`PROOF_HOOK.md`, line 59) writes the order explicitly. The conclusion (invariance under reparametrisations) is not affected, because it does not depend on the sign.

*Fix.* Add: "odd parameters stand to the left of $\partial\psi$ and $\partial\rho$ in (Qred2)".

### F6. Lemma 3.8, last case ($V=2$): a step of the notes was lost. Gap (small; the statement is true).

*Location.* `03_range.tex`, lines 217-221.

*What is wrong.* "Peeling slot $i$ instead of slot $d$ gives the same function with $\kappa$ replaced by $C-\kappa$." To use the relation at $V=2$ for slot $i$, one must know that the coefficients of higher level vanish in the scheme that peels slot $i$, that is, the stage $V=1$ must have been carried out for slot $i$ as well. `PROOF_RANGE.md` says this. It is harmless here, since all slots are $S$ slots and the stage $V=1$ is the same for each of them.

*Fix.* One sentence: "all slots are of type $S$, so the stage $V=1$ applies to slot $i$ as well".

### F7. Equation (TE): the starting values $T_{1/2}$ and $T_1$ are missing. Unclear.

*Location.* `08_bundle.tex`, lines 132-136.

*What is wrong.* The recursion is stated for $\frac32\le E\le10$ and therefore uses $T_{1/2}$ and $T_1$, which are not given. If one uses (TE) itself to define them, the claim "$T_E$ has no negative coefficient" is false: my computation then gives $T_{3/2}=144\,u^{5/2}-16\,u^{9/2}+\cdots$, and negative coefficients up to $E=\frac92$. The notes put $T_{1/2}=16\,u^{3/2}$ and $T_1=45\,u^2$ by hand and list "extra terms" at $E=0,\frac12,1$ (`BUNDLE.md` line 49, `bundle_numerators.py`). With these values I reproduce $T_{3/2}$, $T_2$ and $T_E\ge0$ for all $E\le10$, $n\le20$.

*Fix.* State the two values and that (TE) does not hold at $E=0,\frac12,1$.

### F8. Section 6.1: "Seven of them act on $\mathcal A$ non-trivially" is not the right statement. Unclear.

*Location.* `06_free.tex`, line 37.

*What is wrong.* The other nine do not act trivially on the quotient. Some do not act on it at all, because they do not preserve the ideal $I$. For example $Q\psi_{45}$ under $\kappa^{ij}$ is a multiple of $x^k\kappa^{ij}$, which is not in $I$. The proof is fine: restriction to $\mathcal B/I$ is used only for the seven, and Proposition 6.2 shows that invariance under the seven suffices. A reader will stop here, because the later sentence "both act trivially modulo $I$" (line 54) concerns only the components of $Q^2$ whose parameters lie in $I$.

*Fix.* "The seven components $\kappa^{iB},\kappa^{45}$ preserve $I$ and act on $\mathcal A$. The others do not preserve $I$. Proposition 6.2 shows that they give no further condition."

### F9. Section 9.2: uniqueness of the graded lift for $n\le10$ has an unstated hypothesis. Unclear.

*Location.* `09_outlook.tex`, line 37: "Since $0\le\nu\le n-1$ at level $n$, a lift with the property (G) is unique for $n\le10$".

*What is wrong.* $0\le\nu\le n-1$ holds for the module and for the pole sum. For an arbitrary lift it is a hypothesis; the notes (`GRADED.md`, Corollary 1) state it as one. Similarly, the equivalence in open problem (2) (line 72) uses (G) for the pole sum, which is computed for $n\le18$, not proved. Say so there.

### F10. Reproducibility of Theorem 8.4. Minor, but it concerns a theorem.

*Location.* `08_bundle.tex`, line 66; `A_scripts.tex`, row "Proposition 8.2, Theorem 8.4".

*What is wrong.* The comparison uses the refined pole sum up to $n=25$. These data are not in the repository, and the row does not list `refined_poles.py 25`, which is needed to regenerate them. `BUNDLE.md` and `STRATA.md` say so; the draft does not.

*Fix.* Add the script and the remark to the appendix. The computation can also be organised by excess, which avoids large $n$: `scripts/t_chi.py` does $E\le6$, all $\nu>0$, in seconds.

### F11. Small corrections. Minor.

1. `03_range.tex`, line 118: "the leads have the constant function 1". After division by $[s^k](s/\omega)$ the lead in an $S$ slot has the function $\frac12$, since $f=\frac12(\frac1\omega-1)$. Equation (leads) and the factors $-4,\pm2,-7$ are correct relative to the lead. Say "after rescaling $T$" or "up to a constant".
2. `03_range.tex`, line 62, `lem:families`: "largest index with $G_a\ne0$" should be "with $G_a|_{\phi=0}\ne0$", or the expansion should be in the free coordinate $v$. The components of $x_{\perp1}$ are not free, because $x_{\perp1}^2=O(\phi^2)$.
3. `05_coinvariants.tex`, second remark: "in degree $r$ they are $\bigoplus V_\mu\otimes f^\mu(q)$". The mode number is $r$ plus the exponent of $q$. The shift by $r$ is missing here; Section 6.3 has it.
4. `08_bundle.tex`, line 16: "for every half-integer $E\ge0$" should be "for every $E\in\frac12\mathbb Z_{\ge0}$". Integers are included.
5. `00_abstract.tex`, item (iv): the condition $\nu>0$ is missing. The statement is true at $\nu=0$ as well, but Theorem 8.4 excludes it.
6. `09_outlook.tex`, line 11: the denominator of (UL) is the pure-spinor numerator up to the sign of the half-integer powers of $u$ (character against supercharacter). Say so.

### F12. Presentation: the worst places. I would write these differently.

1. *Symbols with several meanings.* $\omega$ is $1+2t$ (Section 3.3), $r(h)$ (`03_range.tex` line 193), $(y_2/y_3)^{1/2}$ (Sections 6.6, 7.4) and a top form (Sections 5, 7.1). $c$ is the coupling, the content and a half-integer in 7.4. $h$ is $D-2N$, a product of slot functions, and the components $h_m$ of a vector field. $R$ is the bound on polar levels, a ring in (TE), and $R_k$ is a ring in Section 2 and a residue term in Lemma 8.7. The clash of $\omega=1+2t$ and $\omega=r(h)$ within Section 3 is the one that costs a reader time.
2. *Section 4.2.* The table of functions (lines 64-79) is the core of the proof, but its derivation is three sentences. An example (the sector $xS$: $\mathbf8_c$, showing how $I_1=-3I_2$ gives $\ell$) would make it checkable.
3. *Section 3.4.* The proofs of Lemmas 3.7 and 3.8 are correct but very compressed. A worked case $d=3$ would help, and a sentence that says why the "exceptional values of $\kappa$" have to be discussed at all.
4. *Section 7.4.* "Shifts" (line 190) is one sentence for a computation that produces (Tg). The step from the product at line 186 to (Tg) should be written out for one factor.

## What I verified, and how

"Derivation" means that I redid the argument by hand. "Own code" means scripts written for this review.

| Statement | Method | Range and result |
|---|---|---|
| Lemma 2.1, 2.3, 2.5 (also $d\ge4$), Prop. 2.6, 2.7, Lemmas 2.10, 2.11 | derivation | complete |
| Prop. 2.9 (pole sum at $u=1$) | derivation from the definitions in `paper/main.tex` | the proof there was not reviewed |
| Lemma 2.4 (operators $f_b$) | own code from the printed formulas (`mymodule.py`) | the $f_b$ commute on random monomials; see the next row |
| Module against pole sum, all classes, graded by $\nu$ | own code for both sides (`mymodule.py`, `t_module.py`, `excess.py`) | every dominant $(N;\lambda)$ and every $\nu$, $n\le14$, one prime ($2^{31}-1$): no mismatch. This goes two levels beyond the draft, as upper bounds |
| Stored data, $n\le12$ | own code (`t_poles12.py`) | 507 entries, equal to both stored files |
| Lemmas 3.2-3.6, Props. 3.4, 3.9, Theorem 3.1 | derivation | complete, every $N$; also covered by the row for $n\le14$ |
| Lemmas 3.7, 3.8 | derivation; own code, exact ranks (`t_slots.py`) | $d\le6$, $K\le15$, all $e$: 174 and 168 cases, no failure. Outside the hypotheses independence fails, as it should |
| Lemma 4.3, Prop. 4.4, identity $g_x+g_S=\frac18(D-1)(D-2)$ | own code (`t_relations.py`) | ratios for $k<26$; table for $3\le R\le14$, all $h\ge1$, 1476 cases; identity for $R<40$; no mismatch |
| Prop. 4.4, reduction for $N\le\frac52$ | derivation | degree bounds, counts, linearity in $D$ |
| Theorem 4.1 | own code (`t_p.py`) | $p=1$: $N\le6$, $D\le2N+8$. $p=2$: $N\le\frac92$, $D\le2N+7$: 232 classes, 94 with a $k=3$ term. No mismatch |
| Theorem 5.1 | derivation; own code (`t_thmB.py`) | dimension of $H_0$ for random exponents, $r=2,3,4$ (30, 12, 5 cases), to two degrees above the top: no mismatch. Uses in Sections 6, 7 are inside the hypotheses |
| Lemma 6.1 | own code (`t_closure.py`) | holds with the order of F5, modes $\le4$ |
| Sections 6.1-6.5: Props. 6.2, 6.5, Lemmas 6.3, 6.7, 6.8, count | derivation | complete |
| Section 7: Props. 7.2, 7.3, Lemmas 7.4, 7.5, families I, II | derivation | complete |
| Theorems 6.4 and 7.1, displayed formulas | own code (`t_CD.py`) against own pole sum | all irreps, $n\le16$: 593 and 330 irreps, 679 and 355 non-zero entries, no mismatch |
| Prop. 7.6, eq. (Tg) | own code (`t_Tg.py`) | all irreps of the extremal sector, $n\le18$, $g\le6$: 1914 non-zero entries, no mismatch |
| Lemma 8.3 | derivation; own code | see the next row; both halves hold |
| $A=\chi$ (Theorem 8.4, second half) | own code (`t_chi.py`) | every $\Lambda$ with $N\le E+1$, $0<\nu\le2E+5$. $E\le6$: no mismatch. $\frac{13}2\le E\le\frac{17}2$: mismatches only at $\nu\le E-6$, as (ST) predicts; 12 of them at $E=\frac{13}2$ |
| Prop. 8.2 (vanishing) | reran the earlier referee's code, not my own | $1\le E\le6$, every cell with $\nu>0$ and some $c_i\ne0$, $i\ge1$: $H^i=0$ for $i\ge1$ |
| Corollary 8.5, the six extra classes | own pole sum for the list; reran both cohomology codes | exactly these six; $H^i=0$ for $i\ge1$; $H^0=1,1,1,3,2,1$ $=A$ |
| Lemma 8.7 | derivation of the bookkeeping; own code (`t_glue.py`) | $k,j\le5$, one random torus point, 40 digits, residues cancel to $10^{-39}$ (branch of the proof) |
| Eq. (TE) | own code (`t_sym.py`) | $E\le10$, $n\le20$, with the values of F7 |
| Conjecture S on the pole sum | own code (`t_sym.py`) | $\nu\le5$, all irreps |
| Table 1 | own code (`t_cover.py`) | $n=10,12,15,20$: 75.2, 65.1, 47.8, 23.7 % and 99.3, 98.6, 96.5, 88.3 %. Agrees |
| Numbers in Sections 8, 9 and the tables | compared with notes and result files | agree, except F3, F4 |
| Files named in Appendix A; LaTeX log | checked | all exist; no undefined reference |

## What I did not check

- Vanishing (Prop. 8.2) with code of my own. I reran the independent program of the earlier review and read it, but did not write a third one. The statement for $\nu\le0$ ($H^1=\dots=H^5=0$) I compared with the stored output only.
- Observation 8.6 (ST), Observation 8.8, the counting test (15 704 cells) and the statement on the second stratum: numbers compared with the notes only.
- Table 1 at $n=25$.
- The computations over $\mathbb Q$ for $N\le\frac52$ (198 classes) and the vanishing for $D\le40$ (532 classes) in Section 4.5: not rerun. My check is modulo one prime, $D\le2N+7$.
- The singlet of Prop. 4.5 as an explicit vector: only the identity at the end and the resulting multiplicity.
- The passage in Section 7.4 from the product to (Tg), line by line; the result was checked numerically. The same holds for Section 6.6 (the Saalschuetz step I followed by hand). The identities of Lemma 6.6 (the algebra) I did not redo.
- Lemma 8.7 on the second branch of the square root, and at more than one point.
- Section 9.1: the module side of Conjecture S beyond $n\le14$, and the count 177 against 176. Section 9.2: (G), the comparison with the tables of BBMS and with the $\mathcal N=4$ spectrum.
- The remark on $g\ge2$ (three weights). I checked only that the upper bound extends to every $g$.
- The literature itself. I judged attributions from the draft and found none that looked wrong, but I did not open the cited papers.
- A full comparison with `PROOF_P2.md`, `PROOF_ALLP.md`, `PROOF_HOOK.md`, `PROOF_ONEREL.md` and `K3.md`. I judged Sections 4, 6 and 7 as written and searched these notes only for particular formulas and numbers. So a remark or hypothesis that was lost there, but is not needed for the proof as printed, may have escaped me.
- The companion paper, beyond the definitions used in Prop. 2.9.

## Scripts

All in `scripts/`, plain Python 3 (`t_glue.py` needs `mpmath`). `A.json` is a scratch file written by the first two.

- `t_poles12.py A12.json`; `t_poles16.py 16 A16.json 6,9,12,15,18,22,30` (105 s); `t_poles16.py 20 A20.json 5,7,9,11,13,15,18,22,30,38` (6 min)
- `t_module.py A.json n 14 0/2` (all classes at level 14, part 0 of 2; about 2 min), `t_module.py A.json E 12 0/1` (only $E>6$), a last argument `0` switches the coupling off
- `t_chi.py 12` (6 s), `t_chi.py 17` (42 s)
- `t_slots.py 6 15`, `t_relations.py`, `t_p.py 2 0 9 7 0/2`, `t_thmB.py 3 12 2`, `t_closure.py`, `t_glue.py`
- `t_CD.py A16.json 16` (about 10 min), `t_Tg.py A16.json 14`, `t_sym.py A16.json 16`, `t_cover.py A16.json 10,12,15`

## Author's response (2026-12-27)

All twelve findings accepted. No theorem changed.

| finding | checked how | change |
|---|---|---|
| F1 | read against Section 9.4 | abstract: vanishing *and* an identity between characters, both checked in a finite range only |
| F2 | read | the introduction names both extra computations and says that the first gives upper bounds |
| F3 | from the result file: $176-8=168$, $45-4=41$ | counts corrected |
| F4 | rerun with the author's code, all classes, $c=0$: 1, 1, 2, 6, 9 failing classes at $n=5,\dots,9$ | table corrected |
| F5 | by hand: $Q$ passes the odd $\partial\psi$ with a sign | order of the odd parameters stated in the lemma |
| F6 | by hand | the missing case $V=1$ for slot $i$ added |
| F7 | from the author's script, which sets the two values | $T_{1/2}$, $T_1$ and the exceptions $E=0,\frac12,1$ stated |
| F8 | by hand | text corrected. Some of the other components act by zero, some do not preserve $I$ |
| F9 | against `GRADED.md` | the bound is stated as a hypothesis; the use of the computed (G) is stated |
| F10 | read | script and remark added to the appendix |
| F11 | by hand | all six corrected |
| F12 | | $r(h)$ is now $r_0$ and $(y_2/y_3)^{1/2}$ is $\varpi$; worked examples added in Sections 3.4 and 4.2; the step to (Tg) is written out. The other double uses of letters are in separate sections and stay |

Also rerun here: the referee's module code against the referee's pole sum in every class at $n=13$ and $14$. 0 mismatches in 559 non-zero entries (`../checks/level13_14.txt`). This is now in Table 2.

Not re-refereed: the repaired text. The items of "What I did not check" were not looked at again in this round.
