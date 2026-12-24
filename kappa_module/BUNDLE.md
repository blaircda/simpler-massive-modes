# One bundle on the quadric for each excess (opened 2026-12-24)

**Status.** New formulation, checked by computer at small excess. No proof for all excesses. Proposed by the direction review ([`review/REVIEW_DIRECTION.md`](review/REVIEW_DIRECTION.md)). Refereed once by an AI agent ([`review/REVIEW_STRATA.md`](review/REVIEW_STRATA.md)); the vanishing was confirmed with independent code, and two statements in §4 were corrected. Conjecture K and positivity are still open.

Tags: [computed], [argument] (written reasoning, not refereed), [observed] (pattern in data, no reason known).

## 1. Formulation [argument]

Notation: $\nu$ is the degree with $\nu(x)=1$, $\nu(\theta)=\frac12$. The *excess* is $E=n-1-\nu$. $Q^8=SO(10)/P$ is the quadric of null lines $[x_1]$, with Levi factor $L=SO(8)\times\mathbb C^*$ and abelian unipotent part $\mathfrak u\cong\mathbb C^8$.

By `PROOF.md` Prop. 2, $\mathcal H$ is the space of functions on $\{x_1\ne0\}$, modulo $\kappa$ and reparametrisations. These are sections of a homogeneous bundle over $Q^8$:

$$\mathcal H_{n,\nu}=H^0(Q^8,\mathcal W_E(\nu)),\qquad E=n-1-\nu .$$

- The fibre $\mathcal W_E$ is the part of excess $E$ of the Fock space of $x_n$ ($8_v$, $n\ge2$, excess $n-1$) and $S_l$ ($8_s$, $l\ge1$, excess $l-\frac12$). It is finite-dimensional.
- Multiplication by $\phi$ is the twist by $\mathcal O(1)$ and has excess 0. So one bundle covers all $\Lambda$ and all $n$ on the line $n-1-\nu=E$, the edge classes included.
- $\mathfrak u$ acts by the eight commuting operators $f_b$ of `STATUS.md` §1 at $x_1=0$, $\phi=1$.
- The multiplicity of $V_\Lambda$ in $H^i$ is the cohomology of $(\Lambda^i\mathfrak u^*\otimes V_\Lambda^*\otimes\mathcal W_E(\nu))^{so(8)}$. Equivalently, it is the cohomology of the BGG complex $C^i=\mathrm{Hom}_L(F_{w_i\cdot\Lambda},\mathcal W_E(\nu))$, $i=0,\dots,8$. Put $c_i=\dim C^i$.
- *Why the differentials of `bundle_bgg.py` are the right ones* [argument, added after review]. Each arrow is a power $\mathfrak u^d$ projected to one $F_{\mu'}$, and $F_{\mu'}$ occurs exactly once in $S^d(\mathbf 8)\otimes F_\mu$. So it is unique up to scale. In the middle, where two terms sit in degree 4, $d^2=0$ fixes the relative scale.
- The Euler characteristic $\chi=\sum_i(-1)^ic_i$ is a finite Bott sum. If $H^i=0$ for all $i\ge1$, the multiplicity is $\chi$.

**Finite check for each $E$.** For fixed $E$ only finitely many pairs $(\Lambda,\nu)$ have some $c_i\ne0$ with $1\le i\le7$. Everywhere else $H^i=0$ for $1\le i\le7$ automatically. So a finite computation settles all $\Lambda$ and all $\nu$ at that $E$. Vanishing mod $p$ implies vanishing over $\mathbb Q$.

## 2. Result [computed]

| excess | range of $\nu$ | result |
|---|---|---|
| $E\le4$ | all | $H^1=\dots=H^5=0$ for every $\Lambda$; $H^6\neq0$ only at $E=1$, $\nu=-4$, one singlet; $H^7,H^8\ne0$ only at $\nu<0$ |
| $4.5\le E\le6$ | $\nu>0$ | $H^1=\dots=H^8=0$ for every $\Lambda$ |
| $4.5\le E\le6$ | all | $H^1=\dots=H^5=0$ for every $\Lambda$ ($H^6$, $H^7$, $H^8$ not computed at $\nu\le0$) |
| $E\le6$, $n\le25$ | $\nu>0$ | $H^0$ = refined pole sum for every $\Lambda$: 5155 non-zero classes at $1\le E\le6$, 0 mismatches |

- So for $E\le6$ and $\nu>0$, every irrep and every $n$, $\mathcal H_{n,\nu}$ is given by the finite Bott sum. This is a computer-assisted statement with §1 as input.
- Agreement with the pole sum was compared for $n\le25$. On these lines that settles every $n$: for $n\ge3E+5$ the two sides agree trivially ([`STRATA.md`](STRATA.md) §3).
- All classes with $n\le11$ have $E\le6$. These levels were already verified directly (`STATUS.md` §4), so no new complete level comes out of this.
- *Controls.* With $c=0$ (no $\kappa$-coupling between $x$ and $S$) the vanishing fails at every $E$ tried ($1,\frac32,2,\frac52,3$), and $H^0$ disagrees with the pole sum at $E=\frac32,2,\frac52,3$. The BGG complex agrees with a direct cochain computation for $V=1,10,16,\overline{16}$. In every cell $d^2=0$ and the dimensions equal the characters.

**Where it must stop being enough.** For $\nu$ small compared with $E$ the pole sum differs from $\chi$, first at $n=8$ (reviewer, `scripts_direction/bott2.py`). They agree in all 429 cells tested with $\nu>\max(0,\frac{n-7}2)$, $n\le25$. That region contains all of $A_n$ for $n\le16$ and 96% of it (by multiplicity) at $n=25$. The edge classes leave the region at large $n$. There $H^7$ and $H^8$ contribute, and the locus $x_1=0$ has to be treated. This is done, at the level of a checked formula, in [`STRATA.md`](STRATA.md). This fits §2: for $\frac32\le E\le4$ the largest $\nu$ with $H^7\ne0$ is exactly $E-6$ [observed]. If that continues, $H^7$ reaches $\nu=\frac12$ at $E=\frac{13}2$, which is $n=8$.

## 3. A two-term resolution [observed]

Let $R=\mathbb C[x_1]/(x_1^2)$, and let $M_E=\bigoplus_\nu H^0(Q^8,\mathcal W_E(\nu))$, a graded $R$-module. Let $u$ mark one power of $x_1$, so $u^\nu$ marks $\nu$.

- *What vanishing means* [argument, using the standard classification of maximal Cohen–Macaulay modules on a quadric]. $R$ has dimension 9. $H^1=\dots=H^6=0$ for all $\nu$ says that $M_E$ has depth at least 8. Then its first syzygy is a sum of free modules and spinor modules. By §2 this applies for $\frac32\le E\le4$. At $E=1$ the singlet in $H^6$ prevents it.
- *What the characters show.* For $\frac32\le E\le10$, $n\le25$, the refined pole sum satisfies

$$\sum_\nu u^\nu A_{E,\nu}=\mathrm{ch}(R)\,\big(T_E(u)-u^2\,T_{E-1}(u)\big).$$

- Here $T_E=\sum_\nu T_{E,\nu}u^\nu$ has **no negative coefficient** in the computed range (1175 non-zero entries). Its largest $\nu$ is $E+1$. $E=0,\frac12,1$ have extra terms, listed in `bundle_numerators.py`.

| $E$ | $T_E$ (dimensions of SO(10) irreps) |
|---|---|
| $\frac12$ | $16\,u^{3/2}$ |
| $1$ | $45\,u^2$ |
| $\frac32$ | $144\,u^{5/2}$ |
| $2$ | $1\,u^2+(126+320)\,u^3$ |
| $\frac52$ | $\overline{16}\,u^{5/2}+(560+720)\,u^{7/2}$ |
| $3$ | $(10+120)\,u^3+(945+1050+1386)\,u^4$ |

- *Reading* [guess]. $u^2T_{E-1}$ has the degree of the constraint $x_1\cdot x_2=0$. It looks as if the module without that one constraint is free over $R$ on $T_E$, and the constraint is a non-zero-divisor on it.
- *What it would give.* $T_E\ge0$ alone does not imply $A\ge0$, because of the subtraction. One also needs the map $T_{E-1}\otimes R\to T_E\otimes R$ to exist and to be injective.
- Stripping the next field $x_2$ and the constraints at levels 4 and 5 in the same way gives negative entries. So the pattern does not simply repeat.

## 4. Attempt at a proof for all $E$: not found

- *Bosonic arcs, no quotient* [argument]. The jet schemes of the null cone are complete intersections, by Mustaţă's theorem (the cone has rational singularities). The locus $x_1=0$ has codimension 8 in each of them. So $H^i=0$ for $1\le i\le6$, for every excess.
- *This does not carry over directly.* The quotient by reparametrisations alone already has $H^1\ne0$: a singlet at $E=1$, $\nu=0$, from $x_2$. With $c=0$ the pair $S_1S_1$ gives a singlet in $H^2$ at the same place. The $\kappa$-coupling cancels the two. So any proof must use the supersymmetric term, and a filtration by the number of $S$'s loses the result.
- *Ghost complex* [argument]. For $i\le6$, $H^i(Q^8,\mathcal W_E(\nu))$ equals the cohomology of a finite SO(10)-covariant complex over the arc ring, with ghosts for reparametrisations and for the infinitely reducible $\kappa$. This rewrites the question. It does not answer it.
- The $T_E$ pattern of §3 is the best lead: an explicit SO(10)-covariant space of generators for each $E$ would prove the vanishing. I have no construction.

### First session on a uniform proof (2026-12-24): no argument

Scripts in [`bundle_p3/`](bundle_p3/README.md), output in `results/bundle_p3.txt`.

- *A smaller test space* [computed]. Restrict $\mathcal W_E$ to an isotropic $\mathbb P^3\subset Q^8$ (lines in a maximal isotropic $U$, one coordinate fixed). Then $H^1(\mathbb P^3,\mathcal W_E(\nu))=0$ for every weight and twist at $\frac32\le E\le\frac92$, and in the part computed at $E=5,\frac{11}2$. It is non-zero at $E=\frac12,1$. With $c=0$ it fails at $E=1,\frac32,2$. **Not shown:** that this vanishing implies the one on $Q^8$, or follows from it. It is a model, not a reduction.
- *A grading on $\mathbb P^3$* [computed, 3564 terms]. Split the generators by $U$ and $U^*$: $x_n$ into components in $U$ and in $U^*$, and $S_l$ into its two halves of four. The three operators along $\mathbb P^3$ preserve the number of $U^*$ factors. So the $\mathbb P^3$ question splits by that number.
- *The $U$ half alone* [computed]. The part with no $U^*$ factor consists of $x(t)$ in the isotropic $U$, which is null automatically, and four fermions per mode. Its $H^1$ on $\mathbb P^3$ vanishes for $\frac12\le E\le\frac92$. This is the smallest model found that still has the property. It is a GL(4)-covariant system of four bosons and four fermions per mode. That resembles arcs in the supertwistor space $\mathbb P^{3|4}$ of $\mathcal N=4$ super-Yang–Mills [guess, not examined].
- *Initial forms: one small degeneration survives, no useful one found* [computed; corrected after review]. My first version said that about 600 degenerations were tried and none passes beyond $E=2$. That was wrong. The record shows 297, tested only up to $E=2$, and a few pass all of that.
  - The referee found one that works further: give weight 1 to the single mode $O_1$, which drops $Q_n\to O_1o_{n-1}$ and $O_n\to q_nO_1$ (7 of 128 terms). It keeps $H^1(\mathbb P^3)=0$ for $\frac32\le E\le4$ (rerun here to $E=\frac72$).
  - In about 3000 random tries to $E=\frac72$ the referee found no other, and none after removing $O_1$. So no degeneration to a simple (nearly monomial) model is known. This is not a proof that none exists.
- *No contraction of the simplest kind between the two halves* [computed]. The ansatz is an odd derivation from the $U$ half to the $U^*$ half, gl(5)-equivariant, linear on generators, raising the excess by $\frac12$, and commuting with the operators. It has only the zero solution for modes $\le5$. Non-linear maps or other excess shifts were not tried.
- *Unchanged from above*: the bosonic argument does not carry over, and the ghost complex only rewrites the question.

**Verdict on this session.** No argument uniform in $E$. The leads left are the $U$ half on $\mathbb P^3$ and the pattern $T_E$ of §3. Under the stopping rule, one session on the locus $x_1=0$ remains. Then the positivity proof pauses again.

### Session on the locus $x_1=0$ (2026-12-24)

See [`STRATA.md`](STRATA.md). It gives an explicit formula for the contribution of $x_1=0$ for every $E$, checked but not proved, and a duality $(q,\nu)\to(-3-q,-4-\nu)$. It gives no argument uniform in $E$ for the vanishing, and the second stratum does not have the same vanishing as the first. So the stopping rule applies: the positivity proof pauses. The review agrees.

**Stopping rule** (set by the review, accepted). If a further session on §4 and one on the locus $x_1=0$ give no argument uniform in $E$, pause the positivity proof again and write up what is proved. Do not go back to further sectors of the type of Theorems C and D.

## 5. Scripts

No script except the two comparison scripts reads stored data. `bundle_numerators.py` and `bundle_verify.py` read the output of `refined_poles.py`.

```
python3 bundle_direct.py test                                     # d^2=0, so(8) invariance
python3 bundle_bgg.py                                             # BGG complex vs direct cochains, ~25 s
for e in 2 3 4 5 6 7 8; do python3 bundle_check.py $e -20 60 /tmp/f$e.json; done      # doubled E, doubled lowest nu
for e in 9 10 11; do python3 bundle_check.py $e 1 90 /tmp/f$e.json; done
python3 bundle_check.py 12 1 110 /tmp/f12a.json 1 0/2; python3 bundle_check.py 12 1 110 /tmp/f12b.json 1 1/2
for e in 2 3 4 5 6; do python3 bundle_check.py $e -20 60 /tmp/g$e.json 0; done        # control c=0
python3 refined_poles.py 25 /tmp/r25.json                         # several minutes
python3 bundle_verify.py /tmp/r25.json 25 /tmp/f*.json /tmp/g*.json
python3 bundle_numerators.py /tmp/r25.json 25 20 9; python3 bundle_numerators.py /tmp/r25.json 25 16 7 step2
```

Output: `results/bundle_check.txt`, `results/bundle_verify.txt`, `results/bundle_numerators.txt`. The $n\le25$ pole data were produced by the reviewer with `refined_poles.py`. I regenerated them to $n=16$ and they are identical.
