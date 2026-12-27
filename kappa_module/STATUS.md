# kappa_module — STATUS (opened 2026-12-22)

**Claim under test (Conjecture K).** The closed-form lift $A_n$ is the character of an explicit genuine Spin(10)-module $\mathcal H_n$: the $\kappa$-invariant functions on a chiral Green–Schwarz arc space over the null cone of $\mathbb C^{10}$. If true, $A_n\ge0$ for every $n$.

**State (2026-12-27).** Conjecture K, and positivity at the edge classes, are **not proved**. Nothing here extends the proved range of existence ($n\le80$, by the $\mathcal S_k$ computation).

- *Verified mod $p$, no fitted parameter*: every class for $n\le14$, the edge classes for $n\le16$ (§4). With the bundle vanishing, $\mathrm{ch}\,\mathcal H_n=A_n$ is computer-assisted for $n\le12$ ([`../paper_module/`](../paper_module/README.md), Corollary 8.5).
- *Current line*: [`BUNDLE.md`](BUNDLE.md). For each excess $E=n-1-\nu$, $\mathcal H$ is the space of sections of one finite homogeneous bundle on the quadric $Q^8$, for all $\Lambda$ and all $n$ together, edge classes included. Its higher cohomology vanishes for every $\Lambda$ at $E\le6$, $\nu>0$ (computed), and $H^0$ equals the refined pole sum there ($n\le25$). No proof for all $E$: a first session on one found none (`BUNDLE.md` §4).
- *Locus $x_1=0$*: [`STRATA.md`](STRATA.md). The pole sum equals a sum over the orders of vanishing of $x(t)$, up to a dual term at $\nu\le-4$ (checked to $n=25$ for $\nu>0$; not proved). The cohomology of the bundle is concentrated in degrees 0, 7 and 8 wherever computed with $\nu>-4$ (up to $E=\frac{13}2$, and by the referee's code to $E=\frac{15}2$ except $\nu=0$). The hoped-for recursion over the orders of vanishing fails: the second stratum has $H^1\ne0$, first at $n=14$, $\nu=\frac12$. No argument for the vanishing that is uniform in $E$. Refereed once and corrected ([`review/REVIEW_STRATA.md`](review/REVIEW_STRATA.md)). **Both sessions allowed by the stopping rule are used, so the positivity proof is paused.**
- *Sector theorems* (range theorem, P2, C, D, below): real, but this route is **stopped** after the direction review ([`review/REVIEW_DIRECTION.md`](review/REVIEW_DIRECTION.md)). Theorems C and D treat one $\nu$ for each $\Lambda$. The sector they live in cannot contain the edge classes for $n\ge7$. By themselves these theorems prove no complete level beyond $n=6$; the first gap is $((\frac12)^5)$ at $n=7$, $\nu=\frac72$. Share of $A_n$ they cover:

| $n$ | 10 | 12 | 15 | 20 | 25 |
|---|---|---|---|---|---|
| by multiplicity | 75% | 65% | 48% | 24% | 13% |
| by dimension | 99% | 99% | 97% | 88% | 80% |
| edge classes | 0 | 0 | 0 | 0 | 0 |

**The theorems in detail.** Route 1 is started: see [`PROOF.md`](PROOF.md). It reduces the claim to one exactness statement (V) and one local gap (L). For $n\le3N+3$ there is now a complete argument, [`PROOF_RANGE.md`](PROOF_RANGE.md), reviewed once by a referee agent and repaired (`review/REVIEW_RANGE.md`; its scripts are kept in `review/scripts/`). For $3N+3<n\le4N+5$ (the stratum $k=3$) there is no proof yet; see [`K3.md`](K3.md), refereed once and repaired (`review/REVIEW_K3.md`). It has new evidence to $n=15$, a reduction to a deficit count, and, in two-variable blocks, the §5 lower-bound mechanism reproducing the $k=3$ deficit (40/40 blocks). An "obstruction" claimed in its first version was a coordinate error and is withdrawn. The two-variable part of $\mathcal H$ ($\nu$-degree $N+2$) is settled at every level: [`PROOF_P2.md`](PROOF_P2.md), complete argument, refereed once and repaired (`review/REVIEW_P2.md`). It is a small part of the character. At the edge classes it is zero except for one singlet at $n=5$ and one $8_c$ at $n=6$. One family is proved for every number of variables and every level, $\lambda=(p,0,0,0)$ at $\nu=N+p$: $N\ge p$: [`PROOF_ALLP.md`](PROOF_ALLP.md), complete argument given the inputs listed there, refereed once (`review/REVIEW_ALLP.md`). **Theorem C** ([`PROOF_HOOK.md`](PROOF_HOOK.md), refereed once and repaired, `review/REVIEW_HOOK.md`) extends this to every $\Lambda=(l_1,l_2,l_3,m,m)$ at the single degree $\nu=l_1+l_2+l_3$, every $n$: module = refined pole sum = an explicit positive word count. The new cases are those with $l_3>0$ and $l_2+l_3\ge3$, beyond $n\le3N+3$; the others are in Theorems A and P2 or the range theorem. **Theorem D** ([`PROOF_ONEREL.md`](PROOF_ONEREL.md), complete argument, refereed once and repaired, `review/REVIEW_ONEREL.md`) does irreps where one super-Yang–Mills relation acts once: $\Lambda=(l_1,l_2,l_3,m+1,m)$ at the single degree $\nu=l_1+l_2+l_3+1$, every $n$, module = refined pole sum = explicit count. For all other $\Lambda$ with $\nu=\langle\Lambda,(1,1,1,1,-1)\rangle$ it gives a closed formula for the pole sum, and an upper bound for the module that agrees with it in the cases computed (not proved). New observation: summed over $n$ at fixed $\nu$, the pole sum on dominant weights equals the dual of the enveloping algebra of the 10D super-Yang–Mills algebra, irrep by irrep, for $\nu\le6$ (referee: $\nu\le\frac{15}2$): [`SYM.md`](SYM.md), conjecture with evidence, same review.

**Write-up (2026-12-27).** [`../paper_module/`](../paper_module/README.md), first complete draft, refereed once ([report](../paper_module/review/REFEREE_REPORT.md)) and repaired. It adds one statement: $\mathrm{ch}\,\mathcal H_n=A_n$ for $n\le12$ is now computer-assisted, not only a check mod $p$. The mod-$p$ kernels bound the multiplicities from above. The bundle vanishing fixes them from below at $E\le6$, and at the six classes of $n=12$ with $E>6$, which were computed with two programs. The range theorem there no longer uses the computation at $N\le\frac52$.

## 0. Targets, weakest first

SO(10) uplifts of $R^9_n$ are unique only for $n\le6$ (paper, introduction). So matching one particular uplift is more than existence needs.

1. **Existence at level $n$**: some genuine Spin(10)-module restricts to $R^9_n$. Any positive uplift will do.
2. **$\mathrm{Res}\,\mathcal H_n=R^9_n$.** $\mathcal H_n$ is genuine by construction (`PROOF.md`, Prop. 2), so this implies 1. **This is the main target.** It does not mention the pole sum.
3. **Conjecture K, $\mathcal H_n=A_n$.** It implies 2, because $\mathrm{Res}\,A_n=R^9_n$ is proved for all $n$. It is sufficient, not necessary. If $A_n$ had a negative coefficient at some $n$, 3 would fail there and 2 could still hold.

- *Working policy* (agreed 2026-12-22). We work with 3, because $A_n$ is the only formula for all $n$ whose restriction is known. If $\mathcal H_n\ne A_n$ shows up at some class, the first thing to do is the direct comparison 2 at that level, to see whether $\mathcal H_n$ is a different valid uplift.
- *With the $\nu$-grading the comparison is much sharper* ([`GRADED.md`](GRADED.md)). The refined pole sum is an exact $\Delta$-graded lift in the sense of Beisert et al. for $n\le18$. Graded lifts are unique for $n\le10$, and for $n\le14$ the graded form of 2 already implies 3.
- *The pole sum is not an arbitrary choice.* Put into the conjecture of Beisert et al. that free $\mathcal N=4$ SYM equals the string spectrum, it works to $\Delta=12.5$; the other graded candidate we have (the window lift) fails at once from level 14 (`GRADED.md` §7).
- *How much weaker 2 is.* The kernel of restriction is the principal ideal of $16-16'$ (paper, Remark on the kernel). So if 2 holds and 3 fails, $\mathcal H_n-A_n$ is a non-zero multiple of $16-16'$ and has both signs.
- *The agreement is not forced by the ungraded restriction.* For $7\le n\le12$ other uplifts exist, and the module agrees with $A_n$ in every class.
- *Fallback.* If 2 fails, 1 stays open. Nothing about $\mathcal H$ restricts the other uplifts.

## 1. The module

Fields: $x(t)=\sum_{n\ge1}x_nt^n$ in the vector $10$, $\theta(t)=\sum_{n\ge1}\theta_nt^n$ in a chiral $16$, with $q$-degree the mode number and $\partial=t\,d/dt$. Constraint and gauge symmetry ($\kappa(t)$ regular at $t=0$):

$$x(t)^2=0,\qquad \delta\theta=\slashed x\,\kappa,\qquad \delta x^m=-(\slashed x\kappa)\gamma^m\partial\theta .$$

- $\delta(x^2)=0$ on the constraint. Two $\kappa$'s close on a diffeomorphism $\xi=\kappa_1\slashed x\kappa_2$, so $t$-reparametrisations $t^{j+1}d/dt$, $j\ge1$, are gauged automatically [argument].
- Light-cone slice: $x^+=\phi t$, $\gamma^+\theta=0$. This leaves $M=\mathbb C[\phi^{\pm1},x_n^i,S_n^a]$ with $x_n\in8_v$, $S_n\in8_s$, $n\ge1$.
- so(10) acts on $M$ by derivations. Raising: $\phi\,\partial/\partial x_1^i$. Lowering, for $b\in8_v$, with $\xi=-\phi^{-1}\sum_{n\ge2}(b\cdot x_n)t^{n-1}/n$:

$$f_b\phi=b\cdot x_1$$

$$f_bx=\frac{b\,(x\cdot x)}{2\phi t}+\partial(\xi x)+c\,\langle S,\slashed b\gamma\,\partial S\rangle$$

$$f_bS=-\frac{\slashed x\slashed bS}{2\phi t}+\xi\,\partial S$$

- This is the creation part of the light-cone Lorentz generator $J^{i-}$. Any $c\ne0$ is equivalent to any other (rescale $S$).
- $\mathcal H$ = the so(10)-finite vectors of $M$; $\mathcal H_n$ = its part of $q$-degree $n-1$.
- **Multiplicity formula.** Highest-weight vectors do not depend on $x_1$, so they lie in the Fock space $Z_8$ of Theorem Z. The multiplicity of $(N;\lambda)$ is the dimension of the kernel of $f_{\varepsilon_1-\varepsilon_2}^{\,N-l_2+1}$ on the $Z_8(\lambda)$ highest-weight vectors of depth $n-N$. At an edge class this is the kernel of one operator.

## 2. What Conjecture K would give [argument, given K]

$M$ is a supercommutative algebra, so(10) acts by derivations, so $\mathcal H$ is an algebra.
- $A_n\ge0$: it is a kernel dimension.
- **Head positivity (H)**: $\phi\in\mathcal H$ is a highest-weight vector and invertible in $M$, so multiplying by it embeds $(N-1;\lambda)$ at level $n-1$ into $(N;\lambda)$ at level $n$. Hence $E_n\ge0$.
- **Regge tail, $a=2$**: $A\le Z_8$ along trajectories.
- **Why the sum is cumulative.** The SO(9)-singlet component $X$ of $x_1$ is a non-zero-divisor of degree 1. So $\mathcal H_{n-1}\hookrightarrow\mathcal H_n$ as SO(9)-modules, and $r^9_n$ is the genuine quotient $\mathcal H_n/X\mathcal H_{n-1}$.

## 3. Where the pole terms come from [argument; exponents checked]

At a base point $x(t)=t^ke_+$ of order $k-1$, two pieces of the $16$ matter:
- $\ker\slashed x$: $8_s$ at $q^{k/2+i}$, $i\ge1$. This is the "high" product of $\mathcal S_k$.
- the torsion $8_c\otimes\{q^{m-k/2}:1\le m\le k-1\}$, with a non-degenerate symmetric form pairing $m\leftrightarrow k-m$. Its spinor module is the "window" times $8_v+8_s$ for even $k$.

With the bosonic residue this reproduces $\mathcal S_k$, including $e_k$, because (checked for $k<200$)

$$\lfloor k/2\rfloor+1=1+\frac{k(k-1)}2-4\sum_{1\le m<k/2}\Big(\frac k2-m\Big).$$

So `scs`, the window and the half-integer modding have a reading: $\sum_k$ is a sum over base-point strata. Why the spinor module (not the full Clifford algebra) appears is explained by the pure-spinor line of `PROOF.md`, Lemmas 4–5, up to gap (L).

**Relation to V5** (`../constructive/chi_screen/`). V5's content is the open stratum $k=1$ alone. It fails at $n=8$, at the two edge classes, where base-point strata can first contribute. V5's kill assumed no higher cohomology on the open stratum; here that cohomology is expected.

## 4. Evidence

| check | result | file |
|---|---|---|
| all dominant $(N;\lambda)$, $n\le10$ | 0 mismatches with $A_n$ | `results/verify_a.txt` |
| all dominant $(N;\lambda)$, $n=11,12$ (22 386 classes) | 0 mismatches | `results/verify_b.txt` |
| singlet and both spinor chiralities, $n\le14$ | equal to the stored tight series | `results/verify_a.txt` |
| same, $n=15,16$, second prime | equal (singlet 4, 3; spinor 25, 37) | `results/verify_b.txt` |
| $\nu$-refined pole formula, all classes, $n\le12$ | 507/507 entries, 0 mismatches | `results/verify_refined.txt` |
| module vs two-term formula, all classes with $D=n-1-N\in\{7.5,8,8.5,9\}$ and $\frac D2-1\le N\le D-2$ ($n=12$–$17$) | 238 nonzero classes, 0 mismatches | `results/verify_range.txt` |
| module vs three-term formula, $3N+3<n\le4N+5$, all classes at every $(D,N)$ with $13\le n\le15$, $N\ge1.5$, plus $(7.5,1.5)$ (one prime) | 176 nonzero classes (45 with a $k=3$ term), 0 mismatches | `results/verify_range3.txt` |
| two-variable blocks, singlet and 28 ($N=3,4$) and $8_c$ ($N=3.5,4.5$), up to 3 levels above $D/2$ | module = formula = leading-order model of `PROOF_RANGE.md` §5 (free null coordinate) in 40/40 | `results/two_variable_test.txt` |
| part of $\nu$-degree $N+p$, $p=1,2$: module vs refined formula, all so(8) types | $N\le\frac52$, $D\le10.5$, exact over $\mathbb Q$: 198 classes; $N=3$–$4.5$, mod $p$: 96 classes; 0 mismatches | `results/p2_lowN.txt`, `results/p2_high_a.txt`, `results/p2_high_b.txt` |
| $\nu$-degree $N+3$ (three variables): module vs refined formula | $N=\frac12$–$2$, $n\le15$, mod $p$: 36 classes, 0 mismatches | `results/p3_module.txt` |
| classes with $p\ge3$ at $\nu\le4$, to $n=18$ ($p=3$) and $n=15$ ($p=4$) | 59 classes, non-zero only at $N=0$, $p=4$, $n=9,11,13$; 0 mismatches | `results/nu4_module.txt` |
| refined pole sum is a $\Delta$-graded lift, (G) of `GRADED.md` | $n\le18$, exact; controls fail | `results/graded_lift.txt`, `results/graded_window_compare.txt` |
| $H^i(Q^8,\mathcal W_E(\nu))=0$, $i\ge1$, and $H^0$ = refined pole sum, every $\Lambda$ (`BUNDLE.md`) | $E\le6$, $\nu>0$; pole sum compared for $n\le25$: 5155 classes, 0 mismatches; control $c=0$ fails | `results/bundle_check.txt`, `results/bundle_verify.txt` |
| $n-1-\nu\le6$, $\nu>0$: module = refined pole sum, every $\Lambda$, **every $n$** (`STRATA.md` §3) | computer-assisted, checked by the referee | `results/bundle_check.txt`, `results/bundle_verify.txt` |
| counting test: if $H^0=A$ and $H^1..H^6=0$, all ranks in the BGG complex are fixed and must be $\ge0$ | $\nu>0$, $n\le18$: 15 704 cells, 0 violations | `review/scripts_strata/count.py`, `results/strata.txt` |
| strata sum = pole sum + dual, full characters mod $p$ (`STRATA.md`) | $\nu>0$: $n\le25$, 600 cells; $\nu<0$: 756 cells; 0 mismatches; five controls fail | `results/strata.txt` |
| $H^i$ of the bundle, all $i\ge1$, at $\nu>-4$ | 75 pairs $(E,\nu)$: $H^1..H^6=0$ except the known $E=1$ cell outside this range; $H^7-H^8$ then equals the Euler characteristic, as it must (`STRATA.md` §3) | `results/strata.txt` |
| free $\mathcal N=4$ SYM spectrum = string spectrum with this lift | full SO(10) characters to $\Delta=12.5$; window lift fails | `results/sym_spectrum_check.txt` |
| level rule $n-1=\#\nabla+2\#\chi+\mathrm{maj}$ | $\nu\le\frac92$: exact in 20 of the 21 irreps untouched by relations | `results/maj_rule.txt` |
| Theorem C, $\Lambda=(l_1,l_2,l_3,m,m)$ at lowest $\nu$ | pole sum: 43 irreps, $\nu\le6$; full module: 14 irreps, $n\le23$; 0 mismatches; which steps were tested separately: `PROOF_HOOK.md` §6 | `results/hook_checks.txt` |
| Theorem D, $\Lambda=(l_1,l_2,l_3,m+1,m)$ at $\nu=l_1+l_2+l_3+1$ | pole sum: 28 irreps, $\nu\le\frac{15}2$; full module: 13 irreps, $\nu\le7$, $n\le22$; 0 mismatches; what was tested step by step: `PROOF_ONEREL.md` §6 | `results/onerel_checks.txt` |
| closed pole-sum formula, all $\Lambda$ with $\nu=\langle\Lambda,(1,1,1,1,-1)\rangle$ | 110 irreps, $\nu\le\frac{15}2$, 0 mismatches | `results/onerel_checks.txt` |
| same sector, $g\ge2$: number of basic $g$-forms (upper bound for the module) = pole sum, level by level | 3 weights that are not permutations of $g\le1$, all with $g=2$, two of them only to $n-1=16$; not proved | `onerel_gforms.py`, `PROOF_ONEREL.md` §7 |
| $\lambda=(p,0,0,0)$, $\nu=N+p$: module vs closed form | $p\le4$, 11 pairs $(p,N)$, every $D$, $n$ up to 32: all equal | `results/allp_family.txt` |
| pole sum summed over $n$ vs super-Yang–Mills algebra, dominant weights | $\nu\le6$, $n\le47$: 84 irreps, 0 mismatches; controls fail | `results/sym_match.txt`, `results/sym_match_control.txt` |
| $N\le\frac52$, $n\le3N+3$, exact over $\mathbb Q$ | 59 nonzero classes, 0 mismatches | `results/verify_range.txt` |
| independence lemmas, $d\le6$ | Lemma I 260/260; I⁺ in every case its hypothesis allows | `results/slot_lemma_check.txt` |
| Lagrangian lemma, $k\le7$, with a non-null control | holds; control fails | `results/lagrangian_check.txt` |
| all dominant $(N;\lambda)$, every $\nu$, $n=13,14$, mod one prime (referee's code, rerun) | 559 non-zero entries, 0 mismatches | `../paper_module/checks/level13_14.txt` |
| negative control $c=0$ (split) | edge classes: fails at $n=5,8,9$; all classes: at every $n$ from 5 to 9 (1, 1, 2, 6, 9 classes; `kappa_module.py all 1 9 out.json --c 0`) | `results/verify_a.txt` |
| so(10) relations on random monomials | 0 failures (60 per value of $c$, modes $\le4$) | `results/algebra_check.txt` |

- `pole_sum_target.py` builds $A_n$ from its definition, independently of the module; its dimensions equal $\sum_{i\le n}\dim r^9_i$ for $n\le11$.
- Ranks are mod $p$, so a computed kernel can only be too large.
- $c\ne0$ was forced by the $n=5$ failure of $c=0$ and by the $\kappa$-symmetry; it is not a fit. Levels above that were not used.

**Caveats.** Patterns in this project have held to $n=32$ and failed at $n=34$. The range here is much shorter. A $D=3$ analogue tried in scratch does not match a naive target (excess from $n=3$); there the base locus has codimension 1 and the target itself was not derived, so it says little either way.

## 5. What a proof needs

Current form of the question: [`BUNDLE.md`](BUNDLE.md) §4. Earlier analysis:

Superseded by [`PROOF.md`](PROOF.md) §3. In short: exactness of the strata complex at $k\ge2$ (V), and the local step (L). The direct comparison with the quantum string does not avoid (V). The range $n\le3N+3$, where only $k\le2$ contribute, is done in [`PROOF_RANGE.md`](PROOF_RANGE.md). The stratum $k=3$ is started in [`K3.md`](K3.md). In two-variable blocks the §5 mechanism reproduces the $k=3$ deficit (a correction row falls into the span of the lead rows); for two variables this is proved for every dominant $(N;\lambda)$ and every $n$, given `PROOF.md` and `PROOF_RANGE.md` §0–§2, with the relations equal to the $k=3$ term ([`PROOF_P2.md`](PROOF_P2.md)). Sectors with three or more variables remain open; the first is $8_v$, $p=3$, $D-2N=4$.

Still open from the first plan:
- **Falsifier not yet run**: edge classes at $n=17$–$20$ (needs a sparser builder), then all classes to $n\approx16$.
- Closure of the $\kappa$-algebra is now written out on both $\theta$ and $x$ (`PROOF.md`, Lemma 0).

## Re-run (from this folder)

The `bundle_*.py` commands are in `BUNDLE.md` §5, the `strata/` commands in `STRATA.md` §6.

```
python3 algebra_check.py
python3 pole_sum_target.py 12 results/A_target_n12.json
python3 kappa_module.py edge 1 14 results/H_edge_n1-14.json                      # ~10 s
python3 kappa_module.py edge 1 9 results/H_edge_c0_control.json --c 0
python3 kappa_module.py all 1 10 results/H_all_n1-10.json                        # ~5 s
python3 kappa_module.py all 11 12 results/H_all_n11-12.json                      # ~75 s
KAPPA_PRIME=1048571 python3 kappa_module.py edge 15 16 results/H_edge_n15-16_p2.json --procs 3   # ~90 s
python3 verify.py results/A_target_n12.json results/H_*.json
python3 lagrangian_check.py
python3 refined_poles.py 12 results/refined_poles_n12.json
python3 refined_H.py 1 12 results/refined_H_n12.json 3                           # ~80 s
python3 verify_refined.py results/refined_poles_n12.json results/refined_H_n12.json
python3 d_algebra_check.py; python3 function_class_check.py; python3 missing_families_check.py
python3 slot_lemma_check.py 1 3 20; python3 slot_lemma_check.py 4 4 18; python3 slot_lemma_check.py 5 6 17
python3 low_N_exact.py results/low_N_exact.json 4
for d in 15 16 17 18; do python3 range_H.py $d results/range_H_D2_$d.json 2; done      # up to ~90 s each
python3 range_target.py results/range_target.json 15 16 17 18
python3 verify_range.py results/range_target.json results/range_H_D2_1?.json
python3 range3_target.py results/range3_target.json 15 16 17 18 19 20 21 22 23
for a in "15 3" "18 6" "19 5" "19 7" "20 4" "20 6" "21 5" "21 7" "22 6" "23 5"; do set -- $a; python3 range3_H.py $1 $2 results/range3_H_$1_$2.json 1; done   # up to ~3 min each
python3 verify_range3.py results/range3_target.json results/range3_H_*.json
python3 two_slot_check.py; python3 two_variable_test.py 3                       # ~2 min
for a in "7 3" "7 5" "7 7" "9 7"; do python3 first_level_8c.py $a; done         # pointwise test, ~2 min
(cd review/scripts_k3 && python3 corrected_model.py && python3 normcheck.py)     # referee's checks of K3.md
python3 p2_theorem.py 1247 & python3 p2_theorem.py 3 & python3 p2_theorem.py 56 & wait                   # PROOF_P2.md, ~1 min
python3 p2_module_check.py zero results/p2_zero.txt; python3 p2_module_check.py lowN results/p2_lowN.txt 2
python3 p2_module_check.py high results/p2_high_a.txt 2 6,7 7; python3 p2_module_check.py high results/p2_high_b.txt 1 8,9 5   # a few min
for a in "4 3" "6 3" "6 4" "8 3"; do python3 p2_pointwise.py $a; done
python3 allp_family.py A 4; python3 allp_family.py B 8 14; python3 allp_family.py D 2 6; python3 allp_family.py D 3 7     # PROOF_ALLP.md
python3 allp_family.py C 1 3 2 90; python3 allp_family.py C 4 4 1 90          # module, ~2 min
python3 sym_match.py 12 47; python3 sym_match.py 8 16 control                  # SYM.md, ~40 s
for k in 1 2 3 4 5 6 7; do python3 degree_bound_check.py $k 6 46; done         # SYM.md sec. 2: nothing after n=25 for nu<=6
for a in "1 5 14" "2 13 15" "3 13 14" "4 13 15"; do python3 p3_module_check.py /tmp/p3.txt $a 300; done     # out, 2N, n range, seconds
for a in "1 3 13 18" "2 3 13 18" "0 4 5 13" "0 4 14 15"; do python3 nu4_module_check.py /tmp/nu4.txt $a 300; done   # out, 2N, p, n range, seconds
python3 letters_check.py; python3 abel_check.py; python3 maj_rule.py 9 16      # GRADED.md secs. 5, 6, 8
python3 graded_window_compare.py 18 2 /tmp/diff.json; for s in 1 2; do python3 sym_spectrum_check.py 25 $s; done   # secs. 2, 7
(cd .. && bin/sage-run kappa_module/graded_lift_check.py 1 12 /tmp/g.txt; bin/sage-run kappa_module/graded_kernel_check.py /tmp/diff.json)   # sec. 1
python3 hook_poles.py 12 30; python3 hook_poles.py 12 30 controls; python3 hook_algebra.py; python3 hook_identities.py S 14; python3 hook_identities.py B 4 2; python3 hook_identities.py B 2 1 -3     # PROOF_HOOK.md
python3 hook_module.py 90 3 3 3 1 4 2 2 0 4 4 2 2; python3 reduced_model.py 1 90 2 2 2 0 3 3 1 1; python3 hook_holonomy.py 0 2 2 2 0 2     # doubled weights
python3 onerel_formula.py identity 14; python3 onerel_formula.py poles 14 40; python3 onerel_algebra.py; python3 onerel_allg.py 14 42; python3 onerel_pole.py 11 26; for r in 1 2 3 4; do python3 onerel_twist.py $r; done     # PROOF_ONEREL.md
python3 onerel_forms.py 60 11100 00011 11011 22000; python3 onerel_reduced.py 40 1 1 1 1 1 2 2 0 2 0; python3 onerel_holonomy.py 1 1 1 1 1; python3 onerel_module.py 75 2 2 2 0 3 3 3 1 4 2 2 0     # doubled weights
python3 onerel_gforms.py 2 2 2 2 2 17 60     # PROOF_ONEREL.md sec. 7, g=2
(cd review/scripts_onerel && export PYTHONPATH=../.. && python3 closure.py && python3 full_signs.py && python3 full.py 2 7 2 2 0 2 0 && python3 cplx.py P 4 6 && python3 cplx.py C 4 10 && python3 fam.py 2 1 1 1 1 1 && python3 poles.py all 13 32 0)   # referee of PROOF_ONEREL.md
(cd review/scripts_hook && export PYTHONPATH=../.. && python3 maps.py 2 2 0 0 1 50 && python3 holo.py 2 2 2 0 2 1 && python3 starB.py 3 9 && python3 twB.py 2 2 && python3 psum.py E 14 && python3 gl2.py && python3 untouched.py 13)   # referee of PROOF_HOOK.md
(cd review/scripts_allp && export PYTHONPATH=../.. && python3 star.py 3 9 && python3 thmB_chars.py 4 && python3 controls.py 10 21 && python3 ul.py 8)   # referee's checks
```

`kappa_module.py`, `refined_H.py`, `refined_poles.py`, `pole_sum_target.py` and the `range3_*`, `two_*`, `p2_*`, `p3_*`, `nu4_module_check.py`, `allp_family.py`, `sym_match.py` and `first_level_8c.py` scripts read no data. Only `verify.py` reads the stored series; `verify_refined.py` and `verify_range.py` only compare outputs.
