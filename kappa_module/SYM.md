# $\mathcal H$ and the super-Yang–Mills algebra (2026-12-22)

Tags: **verified** (computation, range stated), **conjecture**, **argument** (gaps named), **hand** (hand computation, no script).

This came out of the three-variable work ([`K3.md`](K3.md) §6). It is an observation with evidence, **not a theorem**. The one family that is proved for every number of variables is in [`PROOF_ALLP.md`](PROOF_ALLP.md).

## 1. The observation

Let $\mathfrak L$ be the 10D super-Yang–Mills algebra of Movshev and Schwarz ([hep-th/0311132](https://arxiv.org/abs/hep-th/0311132), [hep-th/0404183](https://arxiv.org/abs/hep-th/0404183)): generators $\nabla_m$ (the 10) and $\chi$ (a 16-component spinor), with the field equations of the reduced (IKKT) model as relations. Give $\nabla$ degree 1 and $\chi$ degree $\frac32$. The relations are a 16 in degree $\frac52$ (Dirac) and a 10 in degree 3 (Yang–Mills), with one identity in degree 4. So

$$\sum_\nu y^\nu\,\mathrm{ch}\,U(\mathfrak L)^*_\nu=\frac1{1-10\,y-16'\,y^{3/2}+16\,y^{5/2}+10\,y^3-y^4}.$$

Here $16'$ has highest weight $(\frac12)^5$, as in $\mathcal H$ at $\nu=\frac32$. It is the dual of $\chi$, so this is the series of the dual $U(\mathfrak L)^*$, which is what we compare with. The denominator is the function $Z_S$ of Morales and Samtleben, [hep-th/0411246](https://arxiv.org/abs/hep-th/0411246), eq. (3.3), and the numerator of the pure spinor partition function (`../bbms_lift/STATUS.md` B4). The referee confirmed it from explicit generators and relations, weight by weight, to degree 5 (`review/scripts_allp/ul.py`; rerun here to degree 4). In degree 4 there are 712 relations of rank 711, which is the one identity.

> **Conjecture S.** For each $\nu$, $\bigoplus_n\mathcal H_n$ at $\nu$-degree $\nu$ is isomorphic to $U(\mathfrak L)_\nu^*$ as a Spin(10)-module.

*Interpretation, not part of the conjecture.* This suggests that the SO(10) of the cumulative spectrum is the rotation group of ten-dimensional super-Yang–Mills theory, and that $n$ comes from a filtration on words in $\nabla$ and $\chi$. Conjecture S does not imply either: it says nothing about $n$, and equal characters do not give a natural map. That needs the map of §3, which is not constructed.

## 2. Evidence [verified]

| check | result |
|---|---|
| pole sum, summed over $n$, against $U(\mathfrak L)^*_\nu$, dominant irreps, $\nu\le6$ | 84 irreps, 0 mismatches (`sym_match.py 12 47`); the referee went on to $\nu=\frac{15}2$: 171 irreps, 0 mismatches |
| module $\mathcal H$ itself (mod $p$), $\nu\le4$ | equal for every irrep, as far as the module is computed (see below) |
| controls: drop the 16, the 10 or the identity; free algebra; wrong chirality; mirror image; no $\chi$ | all fail (`review/scripts_allp/controls.py`) |

Total dimensions at $\nu=1,\frac32,2,\frac52,3,\frac72,4$: $10,16,100,304,1246,4480,16969$.

- The two sides of `sym_match.py` share no input: one is the pole sum, the other is tensor products with the 10 and the 16.
- *Only dominant $(N;\lambda)$ are compared.* `sym_match.py` leaves out $\lambda_1>N$, where the multiplicity is 0 but the pole sum need not be. For $\nu\le6$, $n\le27$ there are 384 such non-zero entries, 368 of them negative, the lowest $-21$.
- *On dominant weights no coefficient of the refined pole sum is negative for $\nu\le6$*, at any level. The computation goes to $n=47$ and finds nothing after $n=25$. Beyond that there is nothing: each term is a rational function of $q$ with denominator dividing $(q;q)_p$ and bounded degree, so $\frac{p(p+1)}2$ consecutive zeros past that degree imply zero for ever, and $n=47$ is enough for $\nu\le6$ (referee's bound, `review/scripts_allp/bound.py`; I rederived it, and `degree_bound_check.py` finds it respected and attained in all 693 series with $p\le6$, `results/degree_bound.txt`).
- *Module at $\nu\le4$.* For $p\le2$ all $n$ are covered by `PROOF_P2.md`. The classes with $p\ge3$ are computed to $n=18$ ($N=\frac12$ and $N=1$, $p=3$) and $n=15$ ($N=0$, $p=4$): `nu4_module_check.py`, `results/nu4_module.txt`. After $n=12$ the only non-zero entry is a singlet at $n=13$. That the module vanishes at still larger $n$ in these three classes is not proved.

## 3. Why it might be true [argument]

The $\kappa$-symmetry $\delta\theta=\slashed x\kappa$ on null arcs is the symmetry of a superparticle, and a path-ordered exponential along a null superpath is $\kappa$-invariant exactly when the background solves the super-Yang–Mills equations (Witten's twistor-like transform; from memory, not looked up). In algebra:

- Let $\{\nabla_\alpha,\nabla_\beta\}=-c\,\gamma^m_{\alpha\beta}\nabla_m$. The sign matches the module, $\delta x^m=-c\,\varepsilon\gamma^m\partial\theta$ (`STATUS.md` §1, where $c=1$). Then $[\nabla_\alpha,\nabla_m]\propto(\gamma_m\chi)_\alpha$. Solve $\partial W=W\,(x^m\nabla_m+\partial\theta^\alpha\nabla_\alpha)$, $W(0)=1$.
- Under $\kappa$, with $\varepsilon=\slashed x\kappa$: $\delta W=W\,(\varepsilon^\alpha\nabla_\alpha)$, because the only other curvature term is proportional to $x^m\varepsilon\gamma_m\chi=\kappa\,x^2\chi=0$. Under a diffeomorphism $\delta W=W\,\xi(\dots)$. So $W$ is invariant up to an endpoint term.
- So functionals of $W$, taken at leading order in $t$, should give elements of $\mathcal H$, with $n$ given by the order of vanishing.

*Known obstacle* [hand]. The endpoint term matters. For the singlet at $\nu=2$, the coefficient of $t^4$ in $Y^2$ ($Y$ the endpoint position) is not $\kappa$-invariant. An extra $\theta$-dependent endpoint term is needed, and it exists in this case. I have no general argument.

*The bosonic version is a theorem.* For arcs in $\mathbb C^d$ modulo reparametrisation, with no null condition and no $\theta$, the algebra is the free algebra $T(\mathbb C^d)$. Theorem B of `PROOF_ALLP.md` gives the invariants, with total $d^{\,\nu}$ at each $\nu$. Its proof uses integrals over ordered regions, which are iterated integrals.

## 4. How it could be used [argument]

Three statements would finish Conjecture K, one $\nu$-degree at a time:

1. *Lower bound.* There is a linear, Spin(10)-equivariant and injective map from $U(\mathfrak L)_\nu^*$ to functions of $t$ on null superarcs (endpoint-corrected functionals of $W$), such that the leading term in $t$ of every element of the image is invariant. Then the graded space of leading terms has the full dimension, and $\sum_n\mathrm{mult}_n\ge\dim U(\mathfrak L)_\nu$, irrep by irrep.
2. *Identity.* $\sum_nA_n=\mathrm{ch}\,U(\mathfrak L)^*_\nu$ for all $\nu$. This is a statement about the explicit pole sum.
3. *Upper bound.* $\mathrm{mult}_n\le A_n$ for every $n$.

Then $\mathrm{mult}_n=A_n$ for every $n$. Statement 3 alone already gives positivity, so 1 and 2 do not shorten the route to positivity. What they add is a target for the total.

*Caution.* Statement 3 is not the same as exactness at $E_2$. With $h_k$ the cohomology at $E_k$ (and given (L)), $A=\mathrm{mult}-h_2+h_3-h_4+\cdots$. If $h_2=0$, then $A-\mathrm{mult}=h_3-h_4+\cdots$, which has a sign only while $k\ge4$ does not contribute, i.e. for $n\le4N+5$. In general statement 3 needs (V) and (L).

A more direct route is to extend the proof of Theorem B. There, exactness for any number of variables follows because integrals over regions separate points. The supersymmetric version would replace

- polynomial coefficients by the dual of $B$ at $\nu$-degree $\nu$;
- free words by words in $\nabla,\chi$ modulo the relations of $\mathfrak L$, which should come from the diagonals $t_i=t_j$.

If the same argument runs, it gives exactness in all degrees at once, hence Conjecture K, provided the local step (L) also comes out of it. **None of this is done**, and the most direct version fails: with the zero mode $\kappa_0$ dropped, so that the holonomy is invariant without endpoint terms, the count is 177 against the expected 176 at weight $((\frac12)^4,-\frac12)$, $\nu=\frac52$ (reviewer's computation, `review/REVIEW_DIRECTION.md`, not rerun by me). Koszulness of the pure spinor algebra, whose dual is $U(\mathfrak L)$ up to the $\nabla_\alpha$, is the natural input for the second item.

**The target can be weaker than Conjecture K.** Uplifts are unique only for $n\le6$. Existence needs $\mathrm{Res}\,\mathcal H_n=R^9_n$, not $\mathcal H_n=A_n$ (`STATUS.md` §0). A route that does not mention the pole sum:

- Let $X=x_1^{10}$, the SO(9) singlet. `PROOF.md` Prop. 3(iii): $\mathcal H_n/X\mathcal H_{n-1}$ is a genuine SO(9)-module. It should be compared with the level-$n$ string states directly.
- On the algebra side, the ideal $\mathfrak L_0=\ker(\mathfrak L\to\mathbb C\nabla_{10})$ has, as an SO(9) character,

$$\sum_\nu y^\nu\,\mathrm{ch}\,U(\mathfrak L_0)_\nu=\frac{1-y}{1-(9+1)y-16\,y^{3/2}+16\,y^{5/2}+(9+1)\,y^3-y^4}=\frac1{1-9\,y-16\,y^{3/2}-9\,y^2+y^3}.$$

- The last form is what one gets from generators $\nabla_i$ (9), $\chi$ (16), $E_i=[\nabla_{10},\nabla_i]$ (9) with a single relation in degree 3, the Gauss law. The identity of the two fractions is elementary. The presentation is Theorem 8 of Movshev and Schwarz, [hep-th/0404183](https://arxiv.org/abs/hep-th/0404183), stated there up to completion (statement read, proof not checked).
- The sharper form of this comparison keeps the $\nu$-grading: [`GRADED.md`](GRADED.md) §4.
- This is unlikely to avoid (V) by itself: `PROOF.md` §3.

**Progress.** For $\Lambda=(l_1,l_2,l_3,m,m)$ at $\nu=l_1+l_2+l_3$, where the relations of $\mathfrak L$ do not act, statements 2 and 3 are proved in [`PROOF_HOOK.md`](PROOF_HOOK.md) (refereed once). Statement 1 is proved only in the weaker form that the count needs: the map respects the torus and $\mathfrak{gl}_3$, but not the $\mathfrak{sl}_2$ rotating the two fermion flavours, because these get opposite endpoint conditions. This is how the endpoint problem of §3 is avoided there. The equivariant map of statement 1 is still not constructed, even in this sector. [`PROOF_ONEREL.md`](PROOF_ONEREL.md) (refereed once) does the same for $\Lambda=(l_1,l_2,l_3,m+1,m)$ at $\nu=l_1+l_2+l_3+1$, where one relation acts once. There the quotient by the remaining gauge parameter is a space of forms on the hyperplanes $t_i=t_j$ and $t_m=0$. This is in the spirit of what is expected above, but no direct map between the relation and the diagonals is given.

## 5. Three variables

- **Module against the full formula** ($k\le4$), $p=3$ (`p3_module_check.py`, mod $p$): $N=\frac12$, $5\le n\le14$; $N=1$, $13\le n\le15$; $N=\frac32$, $n=13,14$; $N=2$, $13\le n\le15$. All dominant $\lambda$: 36 classes, 16 non-zero, 0 mismatches. Of these, 28 classes (12 non-zero) are new, at $n\ge13$; the rest was already in the all-class check.
- $\lambda=(3,0,0,0)$ is proved for $N\ge3$ and every $n$, given the inputs of `PROOF_ALLP.md`.
- The first case planned, $8_v$ at $D-2N=4$, agrees with the formula at $N=3$ (multiplicity 13) and $N=4$ (21, referee's run, `review/scripts_allp/misc.py`). It is **not proved** for general $N$.
- I did not carry the row-by-row method of `PROOF_P2.md` to $p=3$. The method of `PROOF_ALLP.md` looks better suited, since it does not depend on the number of variables.
