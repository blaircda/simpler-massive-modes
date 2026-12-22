# All representations untouched by the relations: $\Lambda=(l_1,l_2,l_3,m,m)$ (2026-12-22)

Notation as in [`PROOF.md`](PROOF.md) and [`PROOF_ALLP.md`](PROOF_ALLP.md). $f^\mu(q)=\sum_Tq^{\mathrm{maj}(T)}$ over standard tableaux of shape $\mu$ (the graded multiplicity of the Specht module $\mu$ in the coinvariant algebra).

> **Theorem C.** Let $l_1\ge l_2\ge l_3\ge m\ge0$ be all integers or all half-integers, and $\nu=l_1+l_2+l_3$. The multiplicity of $\Lambda=(l_1,l_2,l_3,m,m)$ in $\mathcal H_n$ at $\nu$-degree $\nu$, and the coefficient of $q^{n-1}$ in the refined pole sum for $\Lambda$ at that $\nu$, are both equal to the coefficient of $q^{n-1}$ in
> $$\sum_{b}q^{a+2b}\,[a+b,b]_q\,f^\alpha(q)\,f^\beta(q),\qquad\alpha=(l_1-\tfrac b2,\,l_2-\tfrac b2,\,l_3-\tfrac b2),\quad a=|\alpha|,\quad\beta=\big(\tfrac b2+m,\tfrac b2-m\big)^{T},$$
> summed over $b=2m,2m+2,\dots,2l_3$. These coefficients are $\ge0$.

**Status: complete argument, not reviewed.** Finite checks are in §6. Not tested separately: Props. 1 and 2 as statements about maps (only the resulting numbers are compared), and the Stokes argument behind Theorem B′ (only its result). Inputs used as given: `PROOF.md` Lemma 0, Lemma 1 and Prop. 2; `PROOF_RANGE.md` §0 for normality of the arc space and irreducibility of $\{\phi=0\}$. It does not use the family list of `PROOF_P2.md`.

**Meaning.** The sum counts words with $a$ letters $\nabla_1,\nabla_2,\nabla_3$ and $b$ letters $\chi^4,\chi^5$ of the super-Yang–Mills algebra, graded by $\#\nabla+2\#\chi+\mathrm{maj}$. So it proves the level rule of [`GRADED.md`](GRADED.md) §8, Conjecture K and Conjecture S for these $\Lambda$ at this $\nu$. Theorem A is the case $l_3=0$.

**What is new compared with Theorem A.** Three rows, both fermion flavours, half-integer weights, and every $k$ in the pole sum with its spinor window.

**What it does not give.** Only one $\nu$-degree for each $\Lambda$, the lowest one possible. $A_n(\Lambda)$ is a sum over $\nu$-degrees, so its positivity is not proved.

## 1. Reduction to a small free model

**Weights.** For $a>b>0$ grade $B$ by $\ell=a(\Lambda_1+\Lambda_2+\Lambda_3-\nu)+b(\Lambda_4-\Lambda_5)$. As coordinate functions ($\nu(x)=1$, $\nu(\theta)=\frac12$):

| coordinates | weights | $\ell$ |
|---|---|---|
| $x^i$, $i=1,2,3$ | $e_i$ | 0 |
| $\psi_{iB}$, $i=1,2,3$, $B=4,5$ (six of the $\theta$) | $\frac12(1,1,1)-e_i$ and $\pm\frac12(1,1)$ | 0 |
| two of the $\theta$ | $\frac12(1,1,1)$ and $\pm\frac12(1,-1)$ | $a\pm b>0$ |
| the other seven $x$ and eight $\theta$ | | $<0$ |

The slice module $M=\mathbb C[\phi^{\pm1},x_n^i,S_n^a]$ has $\ell\le0$: $\phi,x^2,x^3$ and two of the $S$ (they are $\psi_{1B}$) have $\ell=0$, all other generators have $\ell<0$. Its part with $\ell=0$ is

$$M^0=\mathbb C[\phi^{\pm1},x^2_n,x^3_n,\psi_{1B,n}].$$

*Remark.* The same count with $\langle\Lambda,(1,1,1,1,-1)\rangle-\nu$, which is $\le0$ on every generator of $M$, proves that every weight of $\mathcal H$ satisfies the bound of Beisert et al. (`GRADED.md` §2).

**Highest-weight vectors.** The vectors in the theorem have $\ell=0$. Every positive root outside the Levi factor $\mathfrak l=\mathfrak{gl}_3\times\mathfrak{gl}_2$ (roots $e_i-e_j$ for $i,j\le3$, and $\pm(e_4+e_5)$) has $\ell>0$, so it kills the $\ell=0$ part of $\mathcal H$. So the multiplicity of $\Lambda$ equals that of the $\mathfrak l$-module with the same highest weight in $\mathcal H_{\ell=0}$.

**The reduced model.** Let $\mathcal A=\mathbb C[x^i_n]\otimes\Lambda(\psi_{iB,n})$, $n\ge1$. Setting the coordinates with $\ell<0$ to zero gives a map $\mathrm{res}:B_{\ell=0}\to\mathcal A$. It is well defined, because each term of $x(t)^2$ contains a coordinate with $\ell<0$. The six components of $\kappa$ that preserve $\ell$ act on $\mathcal A$ by

$$\delta\psi_B=x\times\kappa_B,\qquad\delta x^l=c\,\epsilon^{ijl}\epsilon^{BC}\,\partial\psi_{iB}\,\delta\psi_{jC}\quad(c\ne0),\qquad\kappa_B(t)\in\mathbb C^3[[t]],$$

because they map the ideal of the $\ell<0$ coordinates to itself, and by $\mathfrak l$-covariance. The value of $c\neq0$ is a matter of scaling $\psi$.

> **Prop. 1.** $\mathrm{res}:\mathcal H_{\ell=0}\to\mathcal A^\kappa$ is an isomorphism.

*Proof.* Where $\phi=x^1_1\ne0$, the reduced symmetries reach the slice $x^1=\phi t$, $\psi_{2B}=\psi_{3B}=0$, whose functions are $M^0$. So res is injective, and every $f\in\mathcal A^\kappa$ is $\mathrm{res}\,F$ for a unique $F\in M^0\subset B[\phi^{-1}]^\kappa$. We must show $F\in B$.
- Suppose $F$ has a pole of order $m\ge1$, and let $G=\phi^mF$ and $G_0=G|_{\phi=0}\ne0$. The ideal $(\phi)$ is prime in the arc ring: the ring is a normal complete intersection, $\{\phi=0\}$ is irreducible and generically reduced. So $G_0$ stays non-zero where $w=x^2_1\ne0$.
- There use the slice adapted to $x^2$ instead of $x^1$. It exists by the Weyl reflection $e_1\leftrightarrow e_2$, which preserves $\ell$; $\phi$ is invariant and is one of its free coordinates. So $G_0$ is an element with $\ell=0$ of $M'/\phi$, i.e. of $\mathbb C[w^{\pm1},x^1_{n\ge2},x^3_n,\psi_{2B,n}]$. These are functions on the reduced model, so $\mathrm{res}\,G|_{\phi=0}\ne0$.
- But $\mathrm{res}\,G=\phi^mf$ vanishes at $\phi=0$. Contradiction. So $F\in B^\kappa=\mathcal H$. $\square$

## 2. Upper bound

Put $Y_B(t)=x(t)\cdot\psi_B(t)=O(t^2)$, a field of worldsheet weight one, and let $\mathcal A_0=\big(\mathbb C[x^i_n]\otimes\Lambda(Y_{B,n}:n\ge2)\big)^{\mathrm{Diff}_+}$.

> **Prop. 2.** Taking the part of lowest $\psi$-degree embeds the associated graded space of $\mathcal A^\kappa$ into $\mathcal A_0$, compatibly with $\mathfrak l$, $\nu$ and the level.

*Proof.* The variation of $\psi$ lowers the $\psi$-degree by one, that of $x$ raises it by one. So the lowest part is invariant under $\psi_B\to\psi_B+x\times\kappa_B$ with $x$ fixed. It is also $\mathrm{Diff}_+$-invariant, since diffeomorphisms are squares of $\kappa$-transformations (Lemma 0) and preserve the $\psi$-degree.
- Where $x^1_1\ne0$, a shift sets $\psi_{2B}=\psi_{3B}=0$ and $\psi_{1B}=Y_B/x^1$. So such an invariant lies in $\mathbb C[x_n][1/x^1_1]\otimes\Lambda(Y_{B,n})$. In the same way it lies in $\mathbb C[x_n][1/x^2_1]\otimes\Lambda(Y_{B,n})$.
- The monomials in $Y$ are linearly independent over the field of fractions of $\mathbb C[x_n]$. So the coefficients lie in the intersection, which is $\mathbb C[x_n]$. $\square$

## 3. Counting $\mathcal A_0$: Theorem B with a twist

Let $\pi=\prod_{l>a}t_l$ (the last $b$ of $r=a+b$ variables). A field $Y$ with modes $n\ge2$ is dual to one-forms $t\,\mathbb C[t]\,dt$. So the part of $\mathcal A_0$ with $a$ fields $x$ and $b$ fields $Y$ is dual to the $S_a\times S_b$-coinvariants of $(\mathbb C^3)^{\otimes a}\otimes(\mathbb C^2)^{\otimes b}\otimes Q^\pi$, with a sign for $S_b$, where

$$Q^\pi=\pi\,\mathbb C[t]\Big/\sum_{j\ge1}\Big\{\sum_l\partial_l(t_l^{j+1}\pi g)\Big\}.$$

> **Theorem B′.** $\mathrm{ch}\,Q^\pi=q^b\,\mathrm{ch}\,\mathbb C[t]\prod_{i=1}^r(1-q^i)$ as a graded $S_a\times S_b$-module.

*Proof.* Repeat §3 of `PROOF_ALLP.md` with $\Delta_\pi(\eta)=\pi^{-1}\mathrm{div}(\pi\eta)$. This is polynomial, because $\eta\in\mathcal D$ is tangent to $t_l=0$. Changes:
- $\psi_c$ gets the factor $\prod_{l>m,\,l>a}t_l$. Boundary terms vanish as before, and independence is unchanged since the weight is positive on the regions.
- Item 1 becomes $\psi_c(\nabla n)=t_m^{-\epsilon}\partial_m\big(t_m^{\epsilon}W_m(t_m)\psi_c(n)\big)$, with $\epsilon=1$ if $m>a$ and 0 otherwise.
- On the special fibre, $t_m^{-\epsilon}\partial_m(t_m^{m+1+\epsilon}\bar\psi(n))=0$ again forces $\bar\psi(n)=0$. The shortest-relation argument is the same.
- $\pi$ is $S_a\times S_b$-invariant, so the Euler characteristic is the same, times $q^b$ for $\pi$. $\square$

Hence the multiplicity in $\mathcal A_0$ of the $\mathfrak{gl}_3$-module $\alpha$ times the $\mathfrak{gl}_2$-module $\beta^T$, with $|\alpha|=a$, $|\beta|=b$, is

$$q^{r+b}\,(q;q)_r\,\frac{f^\alpha(q)}{(q;q)_a}\frac{f^\beta(q)}{(q;q)_b}=q^{a+2b}[a+b,b]_q\,f^\alpha(q)f^\beta(q).$$

The weight of $\chi^4,\chi^5$ is $\frac12(1,1,1)$ with $\pm\frac12(1,1)$. So $\alpha$, $b$ and $\Lambda$ are related as in the theorem. By Prop. 2 the formula is an upper bound in each degree. Summed over all levels ($q=1$) it is the number of words in $\nabla_i,\chi^B$ of the given weight.

## 4. Lower bound: exponentials with split endpoints

**The algebra.** Let $L$ be the free Lie superalgebra on $\nabla_1,\nabla_2,\nabla_3$ (even) and $\chi^4,\chi^5$ (odd). Define odd derivations

$$D^{jB}\nabla_i=-\delta_i^j\chi^B,\qquad D^{iB}\chi^C=\epsilon^{BC}\epsilon^{ijl}[\nabla_j,\nabla_l].$$

Then $\{D^{iB},D^{jC}\}=\mathrm{ad}\big(2\epsilon^{BC}\epsilon^{ijl}\nabla_l\big)$. On $\nabla$ this is the four-index identity in three dimensions; on $\chi$ it is $\epsilon^{BC}\chi^E+\epsilon^{CE}\chi^B+\epsilon^{EB}\chi^C=0$, which also gives the Jacobi identity for three $D$'s. So $L_{\rm ext}=L\oplus\langle D^{iB}\rangle$ is a Lie superalgebra with

$$\{D^{iB},D^{jC}\}=2\epsilon^{BC}\epsilon^{ijl}\nabla_l,\qquad[\nabla_i,D^{jB}]=\delta_i^j\chi^B.$$

In particular $\{D^{i4},D^{j4}\}=\{D^{i5},D^{j5}\}=0$. By the PBW theorem

$$U(L_{\rm ext})\big/\big(D^{\cdot5}U(L_{\rm ext})+U(L_{\rm ext})D^{\cdot4}\big)\cong U(L).$$

**The functionals.** Let $s$ be a parameter, $\psi^s_4=\psi_4$ and $\psi^s_5(t)=(1-\frac st)\psi_5(t)$. So $\psi_4^s(0)=0$ and $\psi^s_5(s)=0$. Let $W$ be the path-ordered exponential of $x^i\nabla_i+\partial\psi^s_{iB}D^{iB}$ from $t=0$ to $t=s$, with later times to the right. For $f\in U(L)^*$ put $\Phi_f(s)=f(W)$, using the quotient above. At fixed $\nu$ it is a power series in $s$ with coefficients in $\mathcal A$, and the coefficient of $s^k$ has level $n-1=k$.

**Invariance.** Transform with $\kappa^s_4=\kappa_4$, $\kappa_5^s=(1-\frac st)\kappa_5$, and put $\varepsilon_B=x\times\kappa^s_B=\delta\psi^s_B$.
- In the bulk the variation of the connection is $\partial E+[\,\cdot\,,E]$ with $E=\varepsilon_{iB}D^{iB}$: the bracket with $x^i\nabla_i$ is $x\cdot\varepsilon_B\,\chi^B=0$, and the bracket with $\partial\psi D$ is the variation of $x$. This fixes $c=2$ in the normalisation of §1.
- So $\delta W=-E(0)W+W\,E(s)$. Since $\varepsilon_4(0)=0$, $E(0)$ contains only $D^{\cdot5}$. Since $\varepsilon_5(s)=0$, $E(s)$ contains only $D^{\cdot4}$. Hence $\delta\Phi_f=0$.
- On the modes, this transformation is $\delta_\kappa+O(s)$, with coefficients polynomial in $s$: $\delta\psi_B=x\times\kappa_B$ is unchanged, and the change of $\delta x$ is $s$ times terms that still have modes $\ge1$. So **the leading coefficient of $\Phi_f$ in $s$ is $\kappa$-invariant**, for every $\kappa$.

**Injectivity.** Let $h=e^{\psi_4D^4}e^{\psi^s_5D^5}$. Then $W=h(0)^{-1}W'h(s)$, where $h(0)$ contains only $D^{\cdot5}$ and $h(s)$ only $D^{\cdot4}$. So $\Phi_f=f(W')$. The connection of $W'$ lies in $L$ and is $x^i\nabla_i$, plus $Y^s_B\chi^B$ up to sign, plus terms of $\psi$-degree at least 2 that contain fewer $\chi$'s than $\psi$'s.
- Let $f\ne0$, and let $b_0$ be the smallest number of $\chi$'s in a word on which $f$ does not vanish. The part of $\Phi_f$ of $\psi$-degree $b_0$ is a combination of iterated integrals of $x^i$ and $Y^s_B$ only.
- The modes of $x^i$ and $Y_B$ are free variables (§2), so different words give linearly independent iterated integrals. Hence $\Phi_f\ne0$.

**Count.** For each weight, $\{\Phi_f\}$ is a space of power series whose dimension is the number of words. The leading coefficients of a finite-dimensional space of power series span a graded space of the same dimension. So the total multiplicity in $\mathcal A^\kappa$, summed over levels, is at least the number of words of that weight.

By §3 this is also the upper bound for the total. So the inequality of Prop. 2 is an equality in every degree. With Prop. 1 this proves the module half of Theorem C. $\square$

*Why split endpoints.* With both flavours fixed at $t=0$, the term $W\,E(s)$ contains $D^{\cdot5}$ and is not removed. Splitting the two flavours between the two ends removes both boundary terms. This is what replaces the endpoint correction missing in [`SYM.md`](SYM.md) §3. The split is needed for this proof. It is not shown to be necessary: at the two weights tried, the unsplit exponential also has invariant leading terms.

## 5. The pole sum

Put $j=k-1$, $M=\lceil\frac k2\rceil-1$, $Y=(y_2y_3)^{1/2}$ and $w=(y_2/y_3)^{1/2}$. Here $y_2,y_3$ mark $\Lambda_2,\Lambda_3$, and $z^{\pm1}$ marks $\pm\frac12(1,1)$ in $(\Lambda_4,\Lambda_5)$.

**Extremal part of the $k$-th term.** The condition $\ell=0$ says that $F_k$ is needed at $\ell=aj$. The bosons, the fermions $\nu q^{k/2+i}$ and the factors $\nu^2q^n$ have $\ell\le0$. The window has $\ell\le aj$. So every factor is extremal:
- the bosons are $x^2,x^3$, and the fermions are the two with weights $\frac12(1,1),\pm\frac12(1,1)$;
- the factors $1-\nu^2q^n$ contribute 1;
- for each $i<\frac k2$ the window gives $q^{2(k/2-i)}y_2y_3\prod_{\sigma,\tau=\pm}(1+q^{k/2-i}w^\sigma z^\tau)$, and for even $k$ also $y_2+y_3+Y(z+z^{-1})$.

**The formula.** In terms of torus weights, §3 counts words by
$$q^{r+b}q^{\binom{b_4}2+\binom{b_5}2}\frac{(q)_r}{(q)_{n_1}(q)_{n_2}(q)_{n_3}(q)_{b_4}(q)_{b_5}}.$$
Expand $(q)_{n_1+p}/(q)_{n_1}=\sum_j(-1)^jq^{jn_1+j(j+1)/2}[p,j]_q$ with $p=n_2+n_3+b$, and take $\mathfrak{gl}_3$-highest weights with $\prod_{i<j}(1-y_j/y_i)$. The factors with $y_1$ become $(1-q^ky_2)(1-q^ky_3)$: this is the missing mode $j\ne k$ of the bosons. The coefficient of $(-1)^jq^{(j+1)l_1}$ on both sides then agrees if, after dividing by the common infinite products,

$$q^{\frac{j(j+1)}2}(d)_j(e)_j\sum_{s=0}^j\frac{(q^{-j})_s(qy_2)_s(qy_3)_s}{(q)_s(d)_s(e)_s}q^s=q^{j+\lfloor\frac k2\rfloor+2\sum_{i<k/2}(\frac k2-i)}\,Y^{2M}\prod_{i<k/2}\prod_{\sigma,\tau}(1+q^{\frac k2-i}w^\sigma z^\tau)\,\big[y_2+y_3+Y(z+z^{-1})\big]_{k\text{ even}}$$

with $d=-q^{(3-j)/2}Yz$, $e=-q^{(3-j)/2}Y/z$ and $(u)_s=(u;q)_s$.

**Proof.** The sum is balanced: $q\cdot q^{-j}\cdot qy_2\cdot qy_3=de$. By the $q$-Pfaff–Saalschütz formula it is

$$\frac{(d/qy_2)_j\,(d/qy_3)_j}{(d)_j\,(d/q^2y_2y_3)_j},\qquad(d/q^2y_2y_3)_j=(z/Y)^jq^{-j}(e)_j.$$

So the left side is $q^{j(j+1)/2+j}Y^jz^{-j}\prod_{i=0}^{j-1}(1+q^{i+\frac{1-j}2}w^{-1}z)(1+q^{i+\frac{1-j}2}wz)$. The exponents run symmetrically from $-\frac{j-1}2$ to $\frac{j-1}2$. Turn each factor with a negative exponent around, $1+q^{-u}X=q^{-u}X(1+q^uX^{-1})$. This gives the window product. For even $k$ the exponent 0 occurs once and gives $Yz^{-1}(1+wz)(1+w^{-1}z)=y_2+y_3+Y(z+z^{-1})$. The powers of $q$ agree because $4\sum_{i<k/2}(\frac k2-i)=\frac{j(j+1)}2-\lfloor\frac k2\rfloor$. $\square$

So in this sector the spinor window, the extra factor $8_v+8_s$ at even $k$ and the shift $e_k$ all come out of one classical summation formula, separately for each $k$.

## 6. Checks

| step | check | result | command |
|---|---|---|---|
| theorem, pole sum | all $\Lambda$ of this form with $\nu\le6$ (43 irreps, $n\le19$); control $(l_1,l_2,l_3,m,-m)$ | 0 wrong; control always fails | `hook_poles.py 12 30`, `hook_poles.py 9 20 mirror` |
| theorem, full module (mod $p$) | 14 irreps, $\nu\le\frac{13}2$, all levels up to two past the end, $n\le23$ | all equal | `hook_module.py` |
| same, one larger case | $\Lambda=(\frac52,\frac52,\frac52,\frac12,\frac12)$, $13\le n\le23$ only; levels 24–29 not computed (time) | equal | `hook_module.py 100 5 5 5 1` |
| §1–§4, reduced model: kernel of all modes of $\kappa$ | 9 weights, $\nu\le\frac92$, all levels up to two past the end | equal to the word count; $c=0$ fails | `reduced_model.py` |
| §3, Theorem B′ | $r\le4$, six cases | $[r]_q!$, invariants $[r,b]_q$ | `hook_identities.py B` |
| §4, algebra | 180 derivation identities, 216 Jacobi identities | exact; wrong sign fails | `hook_algebra.py` |
| §4, leading terms of $\Phi_f$ | 5 weights: number per level, and invariance under every mode | as claimed; $c=-2$ fails | `hook_holonomy.py` |
| §5 identity | $j\le14$, 60 random rational points | exact; control fails for $j\ge1$ | `hook_identities.py S 14` |

Output: `results/hook_checks.txt`.

## 7. What is left in the bound-saturating sector

All $\Lambda$ with $\nu=\langle\Lambda,(1,1,1,1,-1)\rangle$ reduce in the same way to letters $\nabla_1,\dots,\nabla_5$ and $\chi^1,\dots,\chi^5$ with **one** relation $\sum_A[\nabla_A,\chi^A]=0$. The reduced fields are $x\in\mathbb C^5$ and $\psi\in\Lambda^2\mathbb C^5$. Not done:
- the split of the endpoint conditions used in §4 has no obvious analogue there;
- Theorem B has to be replaced by a count that knows the relation.
