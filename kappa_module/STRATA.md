# The locus $x_1=0$: a sum over orders of vanishing (2026-12-24)

**Status.** Second and last session allowed by the stopping rule of [`BUNDLE.md`](BUNDLE.md) §4. It gives an explicit formula for what the locus $x_1=0$ contributes, for every excess at once. The formula is checked, not proved. It gives **no** argument for the vanishing of cohomology. Conjecture K and positivity for all $n$ are still open. Not refereed.

Tags: [proved] (argument written here, not refereed), [computed], [argument] (gaps named), [observed], [guess].

Notation: $q$ marks $n-1$, $\nu$ as before, $E=q-\nu$ (I write $q$ also for the exponent). $A_{q,\nu}$ is the refined pole sum of [`PROOF.md`](PROOF.md) §2 as a Spin(10) character, dominant weights only.

## 1. The formula

An arc $x(t)$ has an order of vanishing $k\ge1$: $x=x_kt^k+\dots$ with $x_k\ne0$ null. So the arcs of order $k$ lie over a copy of $Q^8$. `BUNDLE.md` treats $k=1$. The locus $x_1=0$ is everything with $k\ge2$.

Let $a_k(N;\lambda)=(\nu q^k)^N\,b_k(\lambda)$ be the $k$-th term of the refined pole sum, including its sign. It makes sense for every $N$, so it defines a virtual homogeneous bundle on $Q^8$.

- In the pole sum, $b_k$ is expanded in the region $|\nu q^j|<1$ for all $j$.
- Here it is expanded in $|\nu q^j|>1$ for $j<k$ and $|\nu q^j|<1$ for $j>k$. This is the expansion for *local cohomology along* $x_1=\dots=x_{k-1}=0$. Call it $\tilde b_k$.

$$\chi^{(k)}(\Lambda)=\sum_{w\in W^L}(-1)^{\ell(w)}\,\tilde a_k(w\cdot\Lambda)\qquad\text{(Bott's rule, ten terms).}$$

$\chi^{(1)}$ is the Euler characteristic $\chi$ of `BUNDLE.md`. The locus has codimension $8(k-1)$, which is even, so all strata enter with sign $+$.

> **Strata formula (ST)** [computed, not proved].
> $$\sum_{k\ge1}\chi^{(k)}_{q,\nu}=A_{q,\nu}+\big(A_{-3-q,\,-4-\nu}\big)^*$$

The second term is non-zero only for $\nu\le-4$. So for $\nu>-4$ the sum over strata is the pole sum, although the two are different expansions with different signs. The pole sum is alternating. Here $\tilde b_2$ is a positive character:

$$\tilde b_2=\nu^{-5}q^{-4}\,\frac{8_v+8_s}{1-q}\,\sum_{a\ge0}(\nu q)^{-a}\,[a,0,0,0]\;\prod_{j\ge3}\frac1{\det_{8_v}(1-\nu q^jg)}\prod_{i\ge1}\det{}_{8_s}(1+\nu q^{1+i}g).$$

**Where stratum $k$ starts** [proved, from the product formula]. It contributes only at $q-k\nu\ge m_k$, with

$$m_k=\tfrac{k^2}2+3k-\tfrac72\ (k\text{ odd}),\qquad m_k=\tfrac{k^2}2+3k-2\ (k\text{ even}),$$

that is $m_k=0,6,10,18,24,34,\dots$ For $k=2$ this is $\nu\le E-6$. So (ST) implies $A=\chi$ for every $\nu>\max(0,E-6)$ and every $E$. That is the region found in `BUNDLE.md` by experiment, and its boundary is now explained.

## 2. What was checked [computed]

All characters are evaluated at a random element of the maximal torus of Spin(10), modulo $2^{61}-1$. One evaluation tests all irreps of a cell together. A false agreement has probability of order $10^{-16}$ or less.

| check | range | result |
|---|---|---|
| (ST), $\nu>0$, against the pole sum | $n\le25$, 600 cells, 427 non-zero, two random points | 0 mismatches; strata up to $k=4$ are needed |
| (ST), $\nu<0$, against the dual pole sum | $-26\le q\le0$, $\nu\ge-14$: 756 cells, 209 non-zero | 0 mismatches; strata up to $k=22$ are needed |
| no pole-sum data: is $\sum_k\chi^{(k)}$ a polynomial in $q$ at fixed $\nu$? | $1\le\nu\le9$, searched to $q=59$ ($\nu\le6$) or $89$ | yes; highest power $\lfloor\nu^2/2+\nu\rfloor$ [observed] |
| no pole-sum data: duality $(q,\nu)\to(-3-q,-4-\nu)$ | $1\le\nu\le9$ | holds |
| no pole-sum data: value at $q=1$ against $U(\mathfrak L)^*_\nu$ of [`SYM.md`](SYM.md) | $1\le\nu\le9$ | equal; wrong chirality fails (except $\nu=1,2$, where it cannot be seen) |
| controls: change one ingredient of $b_k$ | $n\le14$ | all five fail |

The third to fifth rows extend the evidence for Conjecture S from $\nu\le\frac{15}2$ to $\nu\le9$, for the strata sum.

**The duality.**
- *The singlet.* The lone $H^6$ of `BUNDLE.md` at $E=1$, $\nu=-4$ sits at $(q,\nu)=(-3,-4)$. It is the dual of the vacuum.
- *At $q=1$.* The denominator $P(u)=1-10u-16u^{3/2}+16u^{5/2}+10u^3-u^4$ of $U(\mathfrak L)$ satisfies $u^4P(1/u)=-P(u)$. This is the same shift by 4.
- *Zero-point count* [argument, heuristic]. Regularise the weight of the canonical bundle with $z^E$: eight bosons at each excess $0,1,2,\dots$ and eight fermions at $\frac12,\frac32,\dots$. The $\nu$-weight is $-8/(1+z^{1/2})\to-4$. The $E$-weight is $8(\frac1{12}+\frac1{24})=1$. These are the $(E,\nu)=(1,-4)$ of the singlet.

## 3. What it says about the cohomology

Assume $H^1=\dots=H^6=0$ and $H^0=A$ for the first bundle. Then for $\nu>-4$ (ST) says

$$H^7(Q^8,\mathcal W_E(\nu))-H^8(Q^8,\mathcal W_E(\nu))=\sum_{k\ge2}\chi^{(k)}.$$

The left side was computed from the module, with no input from (ST) or the pole sum [computed]:

| range | pairs $(E,\nu)$ | with $\nu\le E-6$ | $H^7$ and $H^8$ against $\sum_{k\ge2}\chi^{(k)}$ |
|---|---|---|---|
| $1\le E\le4$, $\nu>-4$ | 58 | 6 | equal in all |
| $E=\frac92,5,\frac{11}2,6$, $-4<\nu\le0$ | 16 | 14 | equal in all |
| $E=\frac{13}2$, $\nu=\frac12$ | 1 | 1 | equal |

- $E=\frac{13}2$, $\nu=\frac12$ ($n=8$) is the first place with $\nu>0$ where the first bundle has higher cohomology. $H^7$ is one copy each of 12 irreps, exactly those predicted. This is why $A\ne\chi$ there.
- Over these 75 pairs $H^7\ne0$ exactly where stratum 2 contributes (21 pairs), and $H^8\ne0$ exactly where stratum 3 does (6 pairs, all with $\nu\le-2$) [observed]. If that continues, $H^8\ne0$ is to be expected at $\nu>0$ from $E\ge10+2\nu$ on [guess].
- At $E=\frac92$, $\nu=-\frac72$ one finds $\chi^{(2)}=-1$ at $\Lambda=((\frac32)^5)$. There the second bundle has a single Bott piece, in degree 1. So **$H^1$ of the second bundle is non-zero there** [argument, given that $\tilde b_2$ is its fibre].
- Control: with $c=0$ the comparison fails at 6 of 38 pairs. One of these six (doubled $E=9$, $\nu=-5$) has a cell not computed; the other five are complete.
- *Signs of $\chi^{(2)}$* [computed]. For $\nu>0$ no irrep has $\chi^{(2)}<0$: tested for $q-2\nu\le10$ at $\nu\le2$ and $q-2\nu\le8$ at $\nu\le4$. Negative values occur at $\nu\le0$, from $q-2\nu=8$ on.

**A finite check now settles all $n$ on each excess line** [proved]. Let $\nu>0$.
- If $N\ge E$, then $\mathcal H$ and $A$ agree at $(N;\lambda)$ trivially. In the pole sum the $k$-th term has excess at least $(k-1)N+\lfloor k/2\rfloor>E$ for $k\ge2$. In the bundle, a non-zero $c_i$ with $1\le i\le7$ needs a fibre weight $\lambda'_1=N+1$, but $\lambda'_1\le E$. And $c_8\ne0$ needs $p=\nu+N+8$ variables, but $p\le E+4$.
- If $N<E$, then $\nu=N+p<2E+4$, so $n<3E+5$.

With the computations of `BUNDLE.md` §2 (vanishing at $E\le6$, and $H^0=A$ for $n\le25$, where $3E+5\le23$):

> **For $n-1-\nu\le6$ and $\nu>0$: $\mathcal H_{n,\nu}=A_{n,\nu}$ for every $\Lambda$ and every $n$** [computer-assisted, given `PROOF.md` Prop. 2].

This removes the restriction $n\le25$ from `BUNDLE.md`. It completes no new level, because each level $n\ge12$ also needs $E>6$.

## 4. What is proved towards (ST)

Fix $\nu$. Let $R_k(t)$ be the $k$-th term at the fixed point $x=t^ke_1$, as a function on the torus: $\nu=1/(q^kt_1)$, $g=(t_2,\dots,t_5)$, tangent factor $\prod_g(1-g/t_1)^{-1}$ included. Then

$$\sum_k\chi^{(k)}\big|_\nu=\sum_k\sum_{w}w\big[(q^kt_1)^{\nu}R_k(t)\big].$$

**Lemma 1 (the strata glue)** [proved; checked to 40 digits for $k,j\le5$]. $R_k(t_1;t_2,\dots)$ has a simple pole at $t_1=q^{j-k}t_2$ for each $j\ge1$, $j\ne k$. Its residue cancels that of the term $R_j(t_2;t_1,\dots)$ of the fixed point $x=t^je_2$. The same holds at $t_1=q^{j-k}t_i^{\pm1}$ by Weyl symmetry.

*Proof.* On the pole put $\nu=1/(q^kt_1)=1/(q^jt_2)$. The prefactors $(q^kt_1)^\nu=(q^jt_2)^\nu$ agree.
- *Bosons.* The six weights other than $t_2^{\pm1}$ give the same factor in both terms. The weight $t_2$ gives $\prod_{i\ne j}(1-q^{i-j})^{-1}=(-1)^{j-1}q^{j(j-1)/2}/\big((q)_{j-1}(q)_\infty\big)$. The weight $1/t_2$ gives $\prod_{i\ge1}(1-\nu^2q^{i+j})^{-1}$. With the numerator $\prod_{n=2}^k(1-\nu^2q^n)/(q)_{k-1}$ the total is $(-1)^{k+j}q^{j(j-1)/2}$ times
$$\frac{\prod_{n=2}^k(1-\nu^2q^n)\prod_{n=2}^j(1-\nu^2q^n)}{(q)_{k-1}(q)_{j-1}(q)_\infty\prod_{n\ge2}(1-\nu^2q^n)},$$
which is symmetric in $k,j$.
- *Fermions.* Split $8_s=t_2^{1/2}4+t_2^{-1/2}\bar4$ and $8_c=t_2^{1/2}\bar4+t_2^{-1/2}4$. The part $\prod_i\prod_{\bar4}(1+\nu^{3/2}q^{(k+j)/2+i}\bar a)$ is symmetric. For the rest use $\prod_{\bar4}(1+z\bar a)=z^4\prod_4(1+z^{-1}a)$ and, for even $k$, $8_v+8_s=t_2\prod_4(1+t_2^{-1/2}a)$. Everything becomes $\prod_e\prod_4(1+\nu^{1/2}q^ea)$, where $e$ runs over $\frac{k-j}2+i$ ($i\ge1$) and over the $k-1$ values from $\frac{j-k}2+1$ to $\frac{j+k}2-1$. As a multiset this is symmetric in $k,j$. The monomial pulled out is $\nu^{-(k-1)}$ times a power of $q$.
- *Powers.* The factor $\nu^{k-1}$ cancels. The power of $q$ is $\frac{(k-j)^2}2+\frac{k+j}2-1$ for both parities, which is symmetric.
- *Sign.* The pole factor is $(1-q^{j-k}t_2/t_1)^{-1}$ in one term and $(1-q^{k-j}t_1/t_2)^{-1}$ in the other. These are opposite to leading order. $\square$

So the chiralities, the exponent $\lfloor k/2\rfloor$ and the factor $\nu^{k-1}$ in the pole sum are what gluing requires. Each stratum determines its neighbours' residues.

**What is missing for (ST)** [argument]. For $\Lambda+\rho$ with positive entries, deform the contour of each stratum to the pole-sum region $|\nu q|<1$, collecting residues. By Lemma 1 these residues are antisymmetric in the strata. There are $\binom5r$ sets of $r$ residues. Each contributes $(-1)^{r-1}A(\Lambda)$, and $\sum_{r=1}^5(-1)^{r-1}\binom5r=1$. The sets that involve a negative entry have to add up to the dual term. For a single stratum the piece at $|\nu|\to\infty$ vanishes exactly when $\nu+N+k+3>0$, which gives the threshold $\nu>-4$. I have not controlled the infinite sums over $k$ in that part: single terms grow, and only their antisymmetric combinations are bounded. The proof of Corollary D in the paper handles the same difficulty at $\nu=1$, so a proof looks possible [guess].

## 5. No uniform argument for the vanishing

- *Recursion on $k$ does not work as hoped.* The hope was that every stratum has only $H^0$ and $H^7$, with $H^7$ of one cancelling $H^0$ of the next. The second bundle has $H^1\ne0$ at $\nu=-\frac72$ (§3). For $\nu>0$ no violation is known, but nothing excludes one.
- *Reformulation.* Let $\mathcal G$ be the derived $\kappa$-invariants of functions on non-zero arcs. Given (ST), Conjecture K$_\nu$ is equivalent to $\sum_{i\ge1}(-1)^i[H^i(\mathcal G)]=0$ for $\nu>0$ [argument, up to gap (L) of `PROOF.md`]. The stronger statement would be $H^i(\mathcal G)=0$ for all $i\ge1$, $\nu>-4$.
- *What it resembles* [guess]. In §2 the dualising weight is $\nu=-4$. So this is the shape of Kodaira vanishing on a Fano space with $K=\mathcal O(-4)$. It would be uniform in $E$. But Kodaira vanishing is false for general supermanifolds, the space is infinite-dimensional, and I have no proof and no reference.

**Verdict.** The combinatorial half of the problem ($A=\sum_k\chi^{(k)}$) now has an exact form for all $E$ and one proved lemma. The cohomological half has no argument uniform in $E$. By the stopping rule the positivity proof pauses here.

## 6. Scripts (`strata/`)

`strata.py` and `second_stratum.py` are libraries. `strata_poles.py` and `h7_compare.py` are comparison steps; no other script reads stored data.

```
cd strata
python3 gluing.py                                             # Lemma 1, ~10 s
python3 ../refined_poles.py 25 /tmp/r25.json                  # several minutes
for s in 1 2; do python3 strata_poles.py /tmp/r25.json pos 25 $s; done
python3 strata_poles.py /tmp/r25.json dual -26 -14; python3 strata_poles.py /tmp/r25.json controls 14
python3 strata_high.py 12 60 1 2 1; python3 strata_high.py 18 90 2 13 2; python3 strata_high.py 18 90 5 14 2
python3 second_signs.py 2 1 8; python3 second_signs.py 2 -7 0; python3 second_signs.py 4 1 2; python3 second_signs.py 4 3 4
for e in 2 3 4 5 6 7 8; do python3 ../bundle_check.py $e -20 60 /tmp/f$e.json; done
for v in -1 -3 -5 -7; do python3 h7_direct.py 9 $v 50 0/1 > /tmp/h7_9_$v.txt; done       # doubled E and nu; likewise 10, 11, 12
for i in 0 1 2; do python3 h7_direct.py 13 1 50 $i/3 > /tmp/h7_13_1_$i.txt; done
python3 h7_compare.py /tmp/f?.json /tmp/h7_*.txt
```

Output: `results/strata.txt`.
