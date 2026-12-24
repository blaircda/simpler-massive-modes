# The locus $x_1=0$: a sum over orders of vanishing (2026-12-24)

**Status.** Second and last session allowed by the stopping rule of [`BUNDLE.md`](BUNDLE.md) §4. It gives an explicit formula for what the locus $x_1=0$ contributes, for every excess at once. The formula is checked, not proved. It gives **no** argument for the vanishing of cohomology. Conjecture K and positivity for all $n$ are still open. Refereed once by an AI agent and corrected ([`review/REVIEW_STRATA.md`](review/REVIEW_STRATA.md)).

Tags: [proved] (argument written here, refereed once as above), [computed], [argument] (gaps named), [observed], [guess].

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
| (ST), irrep by irrep, referee's independent code | $\nu>0$: $n\le17$, 2720 entries; also $-8\le\nu\le0$ in the ranges of the report | 0 mismatches |
| (ST), $\nu>0$, against the pole sum | $n\le25$, 600 cells, 427 non-zero, two random points | 0 mismatches; strata up to $k=4$ are needed |
| (ST), $\nu<0$, against the dual pole sum | $-26\le q\le0$, $\nu\ge-14$: 756 cells, 209 non-zero | 0 mismatches; strata up to $k=22$ are needed |
| no pole-sum data: is $\sum_k\chi^{(k)}$ a polynomial in $q$ at fixed $\nu$? | $1\le\nu\le9$, searched to $q=59$ ($\nu\le6$) or $89$ | yes; highest power $\lfloor\nu^2/2+\nu\rfloor$ [observed] |
| no pole-sum data: duality $(q,\nu)\to(-3-q,-4-\nu)$ | $1\le\nu\le9$ | holds |
| no pole-sum data: value at $q=1$ against $U(\mathfrak L)^*_\nu$ of [`SYM.md`](SYM.md) | $1\le\nu\le9$ | equal; wrong chirality fails (except $\nu=1,2$, where it cannot be seen) |
| controls: change one ingredient of $b_k$ on the strata side only | $n\le14$ | all five fail (a weak test: any change of a contributing term must fail) |
| controls: the same change on **both** sides (referee) | $n\le15$ | all five fail: 69 to 150 of 210 cells, from $n=3$ to $6$ on. So (ST) is special to this $b_k$ |

The third to fifth rows extend the evidence for Conjecture S from $\nu\le\frac{15}2$ to $\nu\le9$, for the strata sum.

**The duality.**
- *The singlet.* The lone $H^6$ of `BUNDLE.md` at $E=1$, $\nu=-4$ sits at $(q,\nu)=(-3,-4)$. It is the dual of the vacuum.
- *At $q=1$.* The denominator $P(u)=1-10u-16u^{3/2}+16u^{5/2}+10u^3-u^4$ of $U(\mathfrak L)$ satisfies $u^4P(1/u)=-P(u)$. This is the same shift by 4.
- *Zero-point count* [argument, heuristic]. Regularise the weight of the canonical bundle with $z^E$: eight bosons at each excess $0,1,2,\dots$ and eight fermions at $\frac12,\frac32,\dots$. The $\nu$-weight is $-8/(1+z^{1/2})\to-4$. The $E$-weight is $8(\frac1{12}+\frac1{24})=1$. These are the $(E,\nu)=(1,-4)$ of the singlet.

## 3. What it says about the cohomology

The Euler characteristic of the first bundle is $\chi^{(1)}$, whatever its cohomology is. So where $H^1=\dots=H^6=0$ and $H^0=A$, (ST) gives for $\nu>-4$

$$H^7(Q^8,\mathcal W_E(\nu))-H^8(Q^8,\mathcal W_E(\nu))=\sum_{k\ge2}\chi^{(k)}.$$

The cohomology was computed directly from the module [computed]:

| range | pairs $(E,\nu)$ | with a contribution from $k\ge2$ | $H^1..H^6$ (with $H^0=A$) |
|---|---|---|---|
| $1\le E\le4$, $\nu>-4$ | 58 | 6 | 0 in all |
| $E=\frac92,5,\frac{11}2,6$, $-4<\nu\le0$ | 16 | 14 | 0 in all |
| $E=\frac{13}2$, $\nu=\frac12$ | 1 | 1 | 0 |

$H^7-H^8$ equals the right-hand side in all 75.

*What this tests, and what it does not* (corrected after review). Given (ST), the comparison only says that $H^0-H^1+\dots+H^6=A$. In the 21 pairs where $H^7$ or $H^8$ is non-zero, $H^0=A=0$, so there it says that $H^1,\dots,H^6$ cancel. The other 54 pairs compare 0 with 0. It is **not** independent evidence that $H^7$ "comes from" stratum 2. What is new is the vanishing itself:
- $H^1=\dots=H^6=0$ for every $\Lambda$ at $\frac92\le E\le6$, $-4<\nu\le0$, and at $E=\frac{13}2$, $\nu=\frac12$. The referee's own code confirms this and extends it, still with $\nu>-4$, to $E=7$, and to $E=\frac{15}2$ except $\nu=0$.
- $E=\frac{13}2$, $\nu=\frac12$ ($n=8$) is the first place with $\nu>0$ where the first bundle has higher cohomology: $H^7$ is one copy each of 12 irreps. This is why $A\ne\chi$ there.
- Irrep by irrep, $H^7$ is in general not $\chi^{(2)}$. Example: $E=\frac92$, $\nu=-\frac72$, $\Lambda=(\frac32,\frac32,\frac12,\frac12,-\frac12)$ has $H^7=2$ and $\chi^{(2)}=\chi^{(3)}=1$.

**The second bundle has $H^1\ne0$, also at $\nu>0$** [computed; given that $\tilde b_2$ is its fibre]. My first version said that no violation was known for $\nu>0$. That scan stopped at $q-2\nu=10$, and the first failure is at 12 (found by the referee, rerun here):

| $n$, $\nu$, $E$ | $\Lambda$ | $\chi^{(2)}$ | Bott pieces of the second bundle |
|---|---|---|---|
| $14,\frac12,\frac{25}2$ | $(\frac{15}2,(\frac12)^4)$ | $-2$ | 2, all in degree 1 |
| $14,\frac12,\frac{25}2$ | $(\frac{13}2,(\frac32)^3,\frac12)$ | $-2$ | 2, all in degree 1 |
| $14,\frac12,\frac{25}2$ | $(\frac{11}2,(\frac32)^4)$ | $-7$ | 7, all in degree 1 |
| $15,1,13$ | $(7,1,1,1,1)$ | $-1$ | 1, in degree 1 |

- At these four irreps the first bundle has $c_7=0$ and $A=0$, so $H^8\ne0$ is forced, with $\chi^{(3)}=0$. An earlier guess, that $H^8$ comes from stratum 3, is withdrawn.
- For $\nu>0$ there is no negative value at $q-2\nu\le10$ for $\nu\le2$. From $q-2\nu=13$ on there are many. At $\nu\le0$ they start at $q-2\nu=8$.

**A counting test for the first bundle** [computed; referee's idea and code, rerun here]. Suppose $H^0=A$ and $H^1=\dots=H^6=0$. Then the ranks of all maps in the BGG complex are fixed by $A$ and the $c_i$, and they have to be non-negative. For $\nu>0$ this holds in all 15 704 cells with $n\le18$. Beyond that the referee's program runs out of memory (tried $n\le19$ and $21$). It could have failed at many places, and it needs no matrices. It is the cheapest known way to refute Conjecture K$_\nu$ or the vanishing.

**A finite check now settles all $n$ on each excess line** [proved]. Let $\nu>0$.
- If $N\ge E$, then $\mathcal H$ and $A$ agree at $(N;\lambda)$ trivially. In the pole sum the $k$-th term has excess at least $(k-1)N+\lfloor k/2\rfloor>E$ for $k\ge2$. In the bundle, a non-zero $c_i$ with $1\le i\le7$ needs a fibre weight $\lambda'_1=N+1$, but $\lambda'_1\le E$. And $c_8\ne0$ needs $p=\nu+N+8$ variables, but $p\le E+4$.
- If $N<E$, every entry on either side has $\nu<2E+4$, so $n<3E+5$. For the bundle and the term $k=1$ this is $\nu=N+p$ with $p\le E+4$. The terms $k\ge2$ need a separate bound, because the variables $x_1$ cost no excess: they have $\nu\le2E$. *Proof.* The $x_1$'s enter as $[a,0,0,0]$, so $a\le\lambda_1+\mu_1\le N+\mu_1$, where $\mu_1$ is the largest first weight of the remaining factors. Let $p'$ be the $\nu$-degree of the remaining factors and $e$ their excess. Each unit of excess adds at most 2 to $p'+\mu_1$, and $8_v+8_s$ (even $k$) adds 1 more. So $\nu=N+(k-1)+a+p'\le2N+k-1+2e+\delta_{k\,\mathrm{even}}$, while $E\ge(k-1)N+\lfloor k/2\rfloor+e$. Subtracting gives $\nu\le2E$. (In the data to $n=17$ the maximum is $\nu=2E$ for every $k\ge2$.)
- $E=0$ and $E=\frac12$ are not in the computed files. There $N\ge E$ always holds for the classes that occur, so they are trivial.

With the computations of `BUNDLE.md` §2 (vanishing at $E\le6$, and $H^0=A$ for $n\le25$, where $3E+5\le23$):

> **For $n-1-\nu\le6$ and $\nu>0$: $\mathcal H_{n,\nu}=A_{n,\nu}$ for every $\Lambda$ and every $n$** [computer-assisted; checked by the referee].

Here $\mathcal H$ is the space of so(10)-finite vectors of $M$. `PROOF.md` Prop. 2 is needed only to identify it with the $\kappa$-invariants. The ranks are computed mod $p$; vanishing mod $p$ implies vanishing over $\mathbb Q$, and then $H^0=\chi$ in both.

This removes the restriction $n\le25$ from `BUNDLE.md`. It completes no new level, because each level $n\ge12$ also needs $E>6$.

## 4. What is proved towards (ST)

Fix $\nu$. Let $R_k(t)$ be the $k$-th term at the fixed point $x=t^ke_1$, as a function on the torus: $\nu=1/(q^kt_1)$, $g=(t_2,\dots,t_5)$, tangent factor $\prod_g(1-g/t_1)^{-1}$ included. Then

$$\sum_k\chi^{(k)}\big|_\nu=\sum_k\sum_{w}w\big[(q^kt_1)^{\nu}R_k(t)\big],$$

where $R_k$ stands for its projection onto the weights $\lambda$ with $\lambda_i\equiv\nu$ mod 1 (integral or half-integral, as $N\equiv\lambda_i$ and $\nu-N\in\mathbb Z$). The scripts do this projection.

**Lemma 1 (the strata glue)** [proved; checked to 40 digits for $k,j\le5$]. $R_k(t_1;t_2,\dots)$ has a simple pole at $t_1=q^{j-k}t_2$ for each $j\ge1$, $j\ne k$. Its residue cancels that of the term $R_j(t_2;t_1,\dots)$ of the fixed point $x=t^je_2$. The half-integral weights need square roots: the statement is on the branch $t_1^{1/2}=q^{(j-k)/2}t_2^{1/2}$. After the projection above it holds on both branches (referee, $k,j\le6$). The same holds at $t_1=q^{j-k}t_i^{\pm1}$ by Weyl symmetry.

*Proof.* On the pole put $\nu=1/(q^kt_1)=1/(q^jt_2)$. The prefactors $(q^kt_1)^\nu=(q^jt_2)^\nu$ agree.
- *Bosons.* The six weights other than $t_2^{\pm1}$ give the same factor in both terms. The weight $t_2$ gives $\prod_{i\ne j}(1-q^{i-j})^{-1}=(-1)^{j-1}q^{j(j-1)/2}/\big((q)_{j-1}(q)_\infty\big)$. The weight $1/t_2$ gives $\prod_{i\ge1}(1-\nu^2q^{i+j})^{-1}$. With the numerator $\prod_{n=2}^k(1-\nu^2q^n)/(q)_{k-1}$ the total is $(-1)^{k+j}q^{j(j-1)/2}$ times
$$\frac{\prod_{n=2}^k(1-\nu^2q^n)\prod_{n=2}^j(1-\nu^2q^n)}{(q)_{k-1}(q)_{j-1}(q)_\infty\prod_{n\ge2}(1-\nu^2q^n)},$$
which is symmetric in $k,j$.
- *Fermions.* Split $8_s=t_2^{1/2}4+t_2^{-1/2}\bar4$ and $8_c=t_2^{1/2}\bar4+t_2^{-1/2}4$. The part $\prod_i\prod_{\bar4}(1+\nu^{3/2}q^{(k+j)/2+i}\bar a)$ is symmetric. For the rest use $\prod_{\bar4}(1+z\bar a)=z^4\prod_4(1+z^{-1}a)$ and, for even $k$, $8_v+8_s=t_2\prod_4(1+t_2^{-1/2}a)$. Everything becomes $\prod_e\prod_4(1+\nu^{1/2}q^ea)$, where $e$ runs over $\frac{k-j}2+i$ ($i\ge1$) and over the $k-1$ values from $\frac{j-k}2+1$ to $\frac{j+k}2-1$. As a multiset this is symmetric in $k,j$. The monomial pulled out is $\nu^{-(k-1)}$ times a power of $q$.
- *Powers.* The factor $\nu^{k-1}$ cancels. The power of $q$ is $\frac{(k-j)^2}2+\frac{k+j}2-1$ for both parities, which is symmetric.
- *Sign.* The pole factor is $(1-q^{j-k}t_2/t_1)^{-1}$ in one term and $(1-q^{k-j}t_1/t_2)^{-1}$ in the other. These are opposite to leading order. $\square$

So the chiralities, the exponent $\lfloor k/2\rfloor$ and the factor $\nu^{k-1}$ in the pole sum are what gluing requires. Each stratum determines its neighbours' residues.

**What is missing for (ST)** [argument]. For $\Lambda+\rho$ with positive entries, deform the contour of each stratum to the pole-sum region $|\nu q|<1$, collecting residues. By Lemma 1 these residues are antisymmetric in the strata. There are $\binom5r$ sets of $r$ residues. Each contributes $(-1)^{r-1}A(\Lambda)$, and $\sum_{r=1}^5(-1)^{r-1}\binom5r=1$. The antisymmetry this needs, $A(\lambda_1-1;N+1,\dots)=-A(N;\lambda_1,\dots)$ at each $\nu$, holds in 618 cases (referee). The sets that involve a negative entry have to add up to the dual term.

*Corrected after review.* For large $|\nu|$ the function $b_k$ grows like $|\nu|^{5-k}$. The term of stratum $k$ with first entry $-e_i$, where $\Lambda+\rho=(e_1,\dots,e_5)$, vanishes at infinity if and only if $\nu+e_i+k-1>0$. For $e_1=N+4$ and $k=1$ this gives $\nu>-4$ at $N=0$, which I first gave as the reason for the threshold. But for $e_5=0$, $k=1$ it needs $\nu>0$. So for $-4<\nu\le0$ terms at infinity must cancel among themselves, and the threshold $-4$ is not explained by this argument. The sum over $k$ also diverges for positive entries below $\frac52$. A proof would have to treat these cases. The proof of Corollary D in the paper handles a similar difficulty at $\nu=1$, so a proof looks possible [guess].

## 5. No uniform argument for the vanishing

- *Recursion on $k$ fails.* The hope was that every stratum has only $H^0$ and $H^7$, with $H^7$ of one cancelling $H^0$ of the next. The second bundle has $H^1\ne0$, at $\nu>0$ too (§3).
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
python3 second_signs.py 2 1 8; python3 second_signs.py 2 -7 0; python3 second_signs.py 4 1 2; python3 second_signs.py 4 3 4; python3 second_signs.py 6 1 1      # the last one ~1 min
for e in 2 3 4 5 6 7 8; do python3 ../bundle_check.py $e -20 60 /tmp/f$e.json; done
for v in -1 -3 -5 -7; do python3 h7_direct.py 9 $v 50 0/1 > /tmp/h7_9_$v.txt; done       # doubled E and nu; likewise 10, 11, 12
for i in 0 1 2; do python3 h7_direct.py 13 1 50 $i/3 > /tmp/h7_13_1_$i.txt; done
python3 h7_compare.py /tmp/f?.json /tmp/h7_*.txt
```

Output: `results/strata.txt`. The referee's scripts, including the counting test, are in `review/scripts_strata/`. The pole data to $n=25$ are not in the repository; the third line regenerates them.
