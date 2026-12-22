# $\Lambda=(l_1,l_2,l_3,m,m)$ at the lowest $\nu$, every level (2026-12-22)

Notation as in [`PROOF.md`](PROOF.md) and [`PROOF_ALLP.md`](PROOF_ALLP.md). $f^\mu(q)=\sum_Tq^{\mathrm{maj}(T)}$ over standard tableaux of shape $\mu$ (the graded multiplicity of the Specht module $\mu$ in the coinvariant algebra).

> **Theorem C.** Let $l_1\ge l_2\ge l_3\ge m\ge0$ be all integers or all half-integers, and $\nu=l_1+l_2+l_3$. The multiplicity of $\Lambda=(l_1,l_2,l_3,m,m)$ in $\mathcal H_n$ at $\nu$-degree $\nu$, and the coefficient of $q^{n-1}$ in the refined pole sum for $\Lambda$ at that $\nu$, are both equal to the coefficient of $q^{n-1}$ in
> $$\sum_{b}q^{a+2b}\,[a+b,b]_q\,f^\alpha(q)\,f^\beta(q),\qquad\alpha=(l_1-\tfrac b2,\,l_2-\tfrac b2,\,l_3-\tfrac b2),\quad a=|\alpha|,\quad\beta=\big(\tfrac b2+m,\tfrac b2-m\big)^{T},$$
> summed over $b=2m,2m+2,\dots,2l_3$. These coefficients are $\ge0$.

**Status: complete argument, reviewed once by an independent referee agent** ([`review/REVIEW_HOOK.md`](review/REVIEW_HOOK.md): no error found; missing reasons and overclaims listed). The repairs are made below; the repaired text has not been refereed again, and no human expert has checked it.

**Inputs used as given.**
- `PROOF.md`: Lemma 0, Lemma 1, Prop. 2, and the refined pole formula of §2, which is taken as the definition of the pole sum.
- `PROOF_RANGE.md` §0: the arc ring is a normal complete intersection and $\{\phi=0\}$ is irreducible.
- `PROOF_ALLP.md` §3: the proof of Theorem B, which §3 modifies.

The family list of `PROOF_P2.md` is not used.

**Meaning.** The sum counts words with $a$ letters $\nabla_1,\nabla_2,\nabla_3$ and $b$ letters $\chi^4,\chi^5$ of the super-Yang–Mills algebra $\mathfrak L$, graded by $\#\nabla+2\#\chi+\mathrm{maj}$. For these $\Lambda$ at this $\nu$ it therefore proves three statements.
- *Conjecture K$_\nu$* of `PROOF.md`, the $\nu$-refined form. Conjecture K itself sums over $\nu$ and is not proved for these $\Lambda$.
- *Conjecture S* of [`SYM.md`](SYM.md). Reason: grade $U(\mathfrak L)^*$ by the $\ell$ of §1. All letters have $\ell\le0$, and $\ell=0$ only for $\nabla_{1,2,3},\chi^{4,5}$. All relations have $\ell<0$: the 16 at $\nu=\frac52$ has $\Lambda_1+\Lambda_2+\Lambda_3\le\frac32$, the 10 at $\nu=3$ has it $\le1$. So the $\ell=0$ part is free on five letters, and the highest-weight argument of §1 applies unchanged.
- *The level rule* of [`GRADED.md`](GRADED.md) §8, after highest weights are extracted. Reason: number equal even letters from left to right and equal odd letters from right to left. Words become shuffles of increasing and decreasing blocks, and a decreasing block of length $b$ has maj $\binom b2$. The shuffle theorem of Garsia and Gessel then gives the torus-weight count of §5.

Theorem A is the case $l_3=0$.

**What is new.** Compared with Theorem A: three rows, both fermion flavours, half-integer weights, and every $k$ in the pole sum with its spinor window. Compared with everything proved here before: only the cases $l_2+l_3\ge3$, $l_3>0$ outside the range $n\le3N+3$. Theorem P2 ([`PROOF_P2.md`](PROOF_P2.md)) already covers $l_2+l_3\le2$, fermions included. For $\nu\le6$, 12 of the 43 irreps are not covered by the earlier theorems.

**What it does not give.** Only one $\nu$-degree for each $\Lambda$, the lowest one possible. $A_n(\Lambda)$ is a sum over $\nu$-degrees, so its positivity is not proved.

**Is this everything the relations leave alone?** Every irrep of the theorem has the same multiplicity in $U(\mathfrak L)^*$ and in the free algebra on all letters. For $\nu\le9$ the only other such irrep is the trace, $\Lambda=0$ at $\nu=2$ (referee, `review/scripts_hook/untouched.py`; rerun here to $\nu=\frac{13}2$). In general this is not proved.

## 1. Reduction to a small free model

**Weights.** Grade $B$ by $\ell=2(\Lambda_1+\Lambda_2+\Lambda_3-\nu)+(\Lambda_4-\Lambda_5)$. As coordinate functions ($\nu(x)=1$, $\nu(\theta)=\frac12$):

| coordinates | weights | $\ell$ |
|---|---|---|
| $x^i$, $i=1,2,3$ | $e_i$ | 0 |
| $\psi_{iB}$, $i=1,2,3$, $B=4,5$ (six of the $\theta$) | $\frac12(1,1,1)-e_i$ and $\pm\frac12(1,1)$ | 0 |
| two of the $\theta$ | $\frac12(1,1,1)$ and $\pm\frac12(1,-1)$ | $2\pm1>0$ |
| the other seven $x$ and eight $\theta$ | | $<0$ |

The slice module $M=\mathbb C[\phi^{\pm1},x_n^i,S_n^a]$ has $\ell\le0$: $\phi,x^2,x^3$ and two of the $S$ (they are $\psi_{1B}$) have $\ell=0$, all other generators have $\ell<0$. Its part with $\ell=0$ is

$$M^0=\mathbb C[\phi^{\pm1},x^2_n,x^3_n,\psi_{1B,n}].$$

*Remark.* The same count with $\langle\Lambda,(1,1,1,1,-1)\rangle-\nu$, which is $\le0$ on every generator of $M$, proves that every weight of $\mathcal H$ satisfies the bound of Beisert et al. (`GRADED.md` §2).

**Highest-weight vectors.** The vectors in the theorem have $\ell=0$. Every positive root outside the Levi factor $\mathfrak l=\mathfrak{gl}_3\times\mathfrak{gl}_2$ (roots $e_i-e_j$ for $i,j\le3$, and $\pm(e_4+e_5)$) has $\ell>0$, so it kills the $\ell=0$ part of $\mathcal H$. So the multiplicity of $\Lambda$ equals that of the $\mathfrak l$-module with the same highest weight in $\mathcal H_{\ell=0}$.

**The reduced model.** Let $\mathcal A=\mathbb C[x^i_n]\otimes\Lambda(\psi_{iB,n})$, $n\ge1$. Setting the coordinates with $\ell<0$ to zero gives a map $\mathrm{res}:B_{\ell=0}\to\mathcal A$. It is well defined, because each term of $x(t)^2$ contains a coordinate with $\ell<0$. The six components of $\kappa$ that preserve $\ell$ act on $\mathcal A$ by

$$\delta\psi_B=x\times\kappa_B,\qquad\delta x^l=c\,\epsilon^{ijl}\epsilon^{BC}\,\partial\psi_{iB}\,\delta\psi_{jC}\quad(c\ne0),\qquad\kappa_B(t)\in\mathbb C^3[[t]],$$

because they map the ideal of the $\ell<0$ coordinates to itself, and by $\mathfrak l$-covariance. Here $\kappa$ is commuting, so $\delta=Q$ is an odd derivation, as in Lemma 0. The value of $c\neq0$ is a matter of scaling $\psi$.

**Closure.** The six reduced symmetries close by themselves. Put $\xi=x\cdot(\kappa_4\times\kappa_5)$ and
$$\kappa''_D=c\,\big[\epsilon^{BC}(\partial\psi_B\cdot\kappa_C)\,\kappa_D-\partial\psi_D\times(\kappa_4\times\kappa_5)\big].$$
Then
$$Q^2\psi_D=c\,\xi\,\partial\psi_D+x\times\kappa''_D,\qquad Q^2x^l=c\,\partial(\xi x^l)+c\,\epsilon^{ijl}\epsilon^{BC}(x\times\kappa''_C)_j\,\partial\psi_{iB}.$$
So $Q^2$ is a diffeomorphism plus a reduced $\kappa$-transformation with parameter $\kappa''$. Where $x^1_1\ne0$, the choice $\kappa_4=t^ie_2$, $\kappa_5=e_3$ gives $\xi=t^ix^1(t)$. These span $t\,\mathbb C[[t]]$. **So $\mathcal A^\kappa$ is invariant under $\mathrm{Diff}_+$.**

> **Prop. 1.** $\mathrm{res}:\mathcal H_{\ell=0}\to\mathcal A^\kappa$ is an isomorphism.

*Proof.* Where $\phi=x^1_1\ne0$, the reduced symmetries, with the diffeomorphisms they generate, reach the slice $x^1=\phi t$, $\psi_{2B}=\psi_{3B}=0$, whose functions are $M^0$ (as in Lemma 1). So res is injective, and every $f\in\mathcal A^\kappa$ is $\mathrm{res}\,F$ for a unique $F\in M^0\subset B[\phi^{-1}]^\kappa$. We must show $F\in B$.
- *$\phi$ generates a prime ideal of the arc ring.* The ring is a complete intersection and $\{\phi=0\}$ is irreducible. It is generically reduced: where $x^-_1\ne0$ the constraint solves for $\phi$, and $\{\phi=0\}$ is there a bundle over the quadric $x_{\perp1}^2=0$ in $\mathbb C^8$, which is reduced.
- Suppose $F\notin B$. Then $F=G/\phi^d$ with $d\ge1$ and $G\in B$, $G\notin(\phi)$. So $G_0=G|_{\phi=0}\ne0$, and it stays non-zero where $w=x^2_1\ne0$.
- There use the slice adapted to $x^2$ instead of $x^1$. It exists by the Weyl reflection $e_1\leftrightarrow e_2$, which preserves $\ell$; $\phi$ is invariant and is one of its free coordinates. So $G_0$ is an element with $\ell=0$ of $M'/\phi$, i.e. of $\mathbb C[w^{\pm1},x^1_{n\ge2},x^3_n,\psi_{2B,n}]$. These are functions on the reduced model, so $\mathrm{res}\,G|_{\phi=0}\ne0$.
- But $\mathrm{res}\,G=\phi^df$ vanishes at $\phi=0$. Contradiction. So $F\in B^\kappa=\mathcal H$. $\square$

## 2. Upper bound

Put $Y_B(t)=x(t)\cdot\psi_B(t)=O(t^2)$, a field of worldsheet weight one, and let $\mathcal A_0=\big(\mathbb C[x^i_n]\otimes\Lambda(Y_{B,n}:n\ge2)\big)^{\mathrm{Diff}_+}$.

> **Prop. 2.** Taking the part of lowest $\psi$-degree embeds the associated graded space of $\mathcal A^\kappa$ into $\mathcal A_0$, compatibly with $\mathfrak l$, $\nu$ and the level.

*Proof.* The variation of $\psi$ lowers the $\psi$-degree by one, that of $x$ raises it by one. So the lowest part is invariant under $\psi_B\to\psi_B+x\times\kappa_B$ with $x$ fixed. It is also $\mathrm{Diff}_+$-invariant: $\mathcal A^\kappa$ is (closure, §1), and diffeomorphisms preserve the $\psi$-degree.
- Where $x^1_1\ne0$, a shift sets $\psi_{2B}=\psi_{3B}=0$ and $\psi_{1B}=Y_B/x^1$. So such an invariant lies in $\mathbb C[x_n][1/x^1_1]\otimes\Lambda(Y_{B,n})$. In the same way it lies in $\mathbb C[x_n][1/x^2_1]\otimes\Lambda(Y_{B,n})$.
- The monomials in $Y$ are linearly independent over the field of fractions of $\mathbb C[x_n]$. So the coefficients lie in the intersection, which is $\mathbb C[x_n]$. $\square$

## 3. Counting $\mathcal A_0$: Theorem B with a twist

Let $J=\{a+1,\dots,r\}$, $r=a+b$, and $\pi=\prod_{l\in J}t_l$. A field $Y$ with modes $n\ge2$ is dual to one-forms $t\,\mathbb C[t]\,dt$. So the part of $\mathcal A_0$ with $a$ fields $x$ and $b$ fields $Y$ is dual to the $S_a\times S_b$-coinvariants of $(\mathbb C^3)^{\otimes a}\otimes(\mathbb C^2)^{\otimes b}\otimes Q^\pi$, with a sign for $S_b$, where

$$Q^\pi=\pi\,\mathbb C[t]\Big/\sum_{j\ge1}\Big\{\sum_l\partial_l(t_l^{j+1}\pi g)\Big\}.$$

> **Theorem B′.** $\mathrm{ch}\,Q^\pi=q^b\,\mathrm{ch}\,\mathbb C[t]\prod_{i=1}^r(1-q^i)$ as a graded $S_a\times S_b$-module.

*Proof.* Repeat §3 of `PROOF_ALLP.md` with $\Delta_\pi(\eta)=\pi^{-1}\mathrm{div}(\pi\eta)$. In this proof $m$ is the induction variable of that section, not the weight. Changes:
- *The twisted complex is polynomial.* $\Delta_\pi$ differs from $\Delta$ by contraction with $\sum_{l\in J}dt_l/t_l$. Fields in $\mathcal D$ are tangent to $t_l=0$, so this contraction maps $\mathcal D$ to $R$, and $\Lambda^k\mathcal D$ to $\Lambda^{k-1}\mathcal D$.
- $\psi_c$ gets the factor $\prod_{l>m,\,l\in J}t_l$. Boundary terms vanish as before, and independence is unchanged since the weight is positive on the regions.
- Item 1 becomes $\psi_c(\nabla n)=t_m^{-\epsilon}\partial_m\big(t_m^{\epsilon}W_m(t_m)\psi_c(n)\big)$, with $\epsilon=1$ if $m\in J$ and 0 otherwise.
- On the special fibre, $t_m^{-\epsilon}\partial_m(t_m^{m+1+\epsilon}\bar\psi(n))=0$ again forces $\bar\psi(n)=0$. The shortest-relation argument is the same.
- $\pi$ is $S_a\times S_b$-invariant, so the Euler characteristic is the same, times $q^b$ for $\pi$. $\square$

*Remark (a test of the mechanism).* With $t_l^e$ in place of $t_l$ in $\pi$, the special-fibre step breaks down exactly when $m+1+e\le0$ for some $m\in J$, i.e. for integers $e\le-(a+2)$. The count fails exactly there in the 11 cases tried (§6).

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
- In the bulk the variation of the connection is $\partial E+[\,\cdot\,,E]$ with $E=\varepsilon_{iB}D^{iB}$: the bracket with $x^i\nabla_i$ is $x\cdot\varepsilon_B\,\chi^B=0$, and the bracket with $\partial\psi D$ is the variation of $x$. This fixes $c=2$ in the normalisation of §1. (With anticommuting $\kappa$ the same calculation would give $-2$.)
- So $\delta W=-E(0)W+W\,E(s)$. Since $\varepsilon_4(0)=0$, $E(0)$ contains only $D^{\cdot5}$. Since $\varepsilon_5(s)=0$, $E(s)$ contains only $D^{\cdot4}$. Hence $\delta\Phi_f=0$.
- On the modes, this transformation is $\delta_\kappa+O(s)$, with coefficients polynomial in $s$: $\delta\psi_B=x\times\kappa_B$ is unchanged, and the change of $\delta x$ is $s$ times terms that still have modes $\ge1$. So **the leading coefficient of $\Phi_f$ in $s$ is $\kappa$-invariant**, for every $\kappa$.

**Injectivity.** Put $a_4=\psi_{i4}D^{i4}$, $a_5=\psi^s_{i5}D^{i5}$ and $h=e^{a_4}e^{a_5}$. Then $W=h(0)^{-1}W'h(s)$, where $h(0)$ contains only $D^{\cdot5}$ and $h(s)$ only $D^{\cdot4}$. So $\Phi_f=f(W')$.
- *The connection of $W'$ lies in $L$.* Since $\{D^{i4},D^{j4}\}=\{D^{i5},D^{j5}\}=0$, all terms outside the ideal $L$ cancel, and it is
$$A'=e^{\mathrm{ad}\,a_4}e^{\mathrm{ad}\,a_5}(x^i\nabla_i)+e^{\mathrm{ad}\,a_4}\sum_{n\ge0}\frac{(\mathrm{ad}\,a_5)^n}{(n+1)!}[a_5,\partial a_4].$$
- *Its terms.* $A'$ is $x^i\nabla_i$, plus $Y^s_B\chi^B$ up to sign, plus terms with fewer $\chi$'s than $\psi$'s. Indeed each $\psi D$ brings one $\psi$, and creates a $\chi$ only when it hits a $\nabla$; on a $\chi$ it removes one. A second $\psi D$ acting on $x^i\nabla_i$ always meets the $\chi$ made by the first. And $[a_5,\partial a_4]$ has two $\psi$ and no $\chi$.
- *Lowest part.* Let $f\ne0$, and let $b_0$ be the smallest number of $\chi$'s in a word on which $f$ does not vanish. The part of $\Phi_f$ of $\psi$-degree $b_0$ is the combination $\sum_wf(w)I_w$ of iterated integrals of $x^i$ and $Y^s_B$ over words with $b_0$ letters $\chi$.
- *It is not zero.* The modes of $x^i$ and $Y_B$ are free variables (§2). So $\sum_wf(w)I_w$ is given by a kernel on $(0,s)^r$. On the ordered region that belongs to $w$ the kernel is $\pm f(w)$ times $\prod(1-\frac s{t_l})$ over the $Y_5$ slots, which is not zero there. If the sum vanishes, the kernel is orthogonal to all polynomials, hence zero almost everywhere, so $f=0$ on these words. Contradiction.

**Count.** For each weight, $\{\Phi_f\}$ is a space of power series whose dimension is the number of words. The leading coefficients of a finite-dimensional space of power series span a graded space of the same dimension. So the total multiplicity in $\mathcal A^\kappa$, summed over levels, is at least the number of words of that weight.

By §3 this is also the upper bound for the total. So the inequality of Prop. 2 is an equality in every degree. With Prop. 1 this proves the module half of Theorem C. $\square$

*Why split endpoints.* With both flavours fixed at $t=0$, the term $W\,E(s)$ contains $D^{\cdot5}$ and is not removed. Splitting the two flavours between the two ends removes both boundary terms. This is what replaces the endpoint correction missing in [`SYM.md`](SYM.md) §3. The split is needed for this proof. It is not shown to be necessary: at the six weights tried (two here, four by the referee) the unsplit exponential also has invariant leading terms.

*What is not constructed.* $f\mapsto\Phi_f$ respects $\mathfrak{gl}_3$ and the torus, but not the $\mathfrak{sl}_2$ that rotates $\chi^4,\chi^5$: at weight $(1,1,1;0)$ the rotated functionals raise the rank from 8 to 9 (`review/scripts_hook/gl2.py`). The count needs only torus weights, since characters fix the module. The equivariant map asked for in `SYM.md` §4 is still missing, even here.

## 5. The pole sum

Put $j=k-1$, $K=\lceil\frac k2\rceil-1$, $Y=(y_2y_3)^{1/2}$ and $w=(y_2/y_3)^{1/2}$. Here $y_2,y_3$ mark $\Lambda_2,\Lambda_3$, and $z^{\pm1}$ marks $\pm\frac12(1,1)$ in $(\Lambda_4,\Lambda_5)$.

**Extremal part of the $k$-th term.** The condition $\ell=0$ says that $F_k$ is needed at $\ell=2j$. The bosons, the fermions $\nu q^{k/2+i}$ and the factors $\nu^2q^n$ have $\ell\le0$. The window has $\ell\le2j$. So every factor is extremal:
- the bosons are $x^2,x^3$, and the fermions are the two with weights $\frac12(1,1),\pm\frac12(1,1)$;
- the factors $1-\nu^2q^n$ contribute 1;
- for each $i<\frac k2$ the window gives $q^{2(k/2-i)}y_2y_3\prod_{\sigma,\tau=\pm}(1+q^{k/2-i}w^\sigma z^\tau)$, and for even $k$ also $y_2+y_3+Y(z+z^{-1})$.

**The word count.** In terms of torus weights, §3 counts words with $n_i$ letters $\nabla_i$ and $b_4,b_5$ letters $\chi^4,\chi^5$ by
$$q^{r+b}q^{\binom{b_4}2+\binom{b_5}2}\frac{(q)_r}{(q)_{n_1}(q)_{n_2}(q)_{n_3}(q)_{b_4}(q)_{b_5}},\qquad w_i=n_i+\tfrac b2,$$
where $w_i$ is the weight. Put $p=n_2+n_3+b$, so $r=n_1+p$, and use for $n_1\ge0$
$$\frac{(q)_{n_1+p}}{(q)_{n_1}}=\sum_j(-1)^jq^{jn_1+\frac{j(j+1)}2}\,[p,j]_q,\qquad[p,j]_q=\frac1{(q)_j}\sum_{s=0}^j\frac{(q^{-j})_s}{(q)_s}\,q^{s(p+1)}.$$

With $q^{(j+1)n_1}=q^{(j+1)w_1}q^{-(j+1)b/2}$ the sums over $n_2,n_3,b_4,b_5$ are Euler products. The $j$-th part is
$$(-1)^jq^{(j+1)w_1}\,\frac{q^{\frac{j(j+1)}2}}{(q)_j}\,\frac{(d_+)_\infty(d_-)_\infty}{(qy_2)_\infty(qy_3)_\infty}\,\sum_{s=0}^j\frac{(q^{-j})_s(qy_2)_s(qy_3)_s}{(q)_s(d_+)_s(d_-)_s}q^s,\qquad d_\pm=-q^{(3-j)/2}Yz^{\pm1},$$
with $(u)_s=(u;q)_s$.

**Highest weights.** Multiply by $\prod_{i<i'\le3}(1-y_{i'}/y_i)$ and take the coefficient of $y_1^{l_1}$. The factors with $y_1$ become $(1-q^ky_2)(1-q^ky_3)$: this is the missing mode $n=k$ of the bosons. *No term with $n_1<0$ enters:* the coefficients used have $w_1\ge l_1\ge l_3\ge w_3\ge\frac b2$, the last because $1/(q)_{n_3}$ vanishes for $n_3<0$.

**Comparison.** The $k$-th pole term is $(-1)^jq^{(j+1)l_1}\,q^{j+\lfloor k/2\rfloor}/(q)_j$ times the extremal part of $F_k$. Its fermions are $(d_\pm)_\infty/(d_\pm)_j$. So the $j$-th part and the $k$-th pole term agree if

$$q^{\frac{j(j+1)}2}(d_+)_j(d_-)_j\sum_{s=0}^j\frac{(q^{-j})_s(qy_2)_s(qy_3)_s}{(q)_s(d_+)_s(d_-)_s}q^s=q^{j+\lfloor\frac k2\rfloor+2\sum_{i<k/2}(\frac k2-i)}\,Y^{2K}\prod_{i<k/2}\prod_{\sigma,\tau}(1+q^{\frac k2-i}w^\sigma z^\tau)\,\big[y_2+y_3+Y(z+z^{-1})\big]_{k\text{ even}}.$$

**Proof.** The sum is balanced: $q\cdot q^{-j}\cdot qy_2\cdot qy_3=d_+d_-$. By the $q$-Pfaff–Saalschütz formula it is

$$\frac{(d_+/qy_2)_j\,(d_+/qy_3)_j}{(d_+)_j\,(d_+/q^2y_2y_3)_j},\qquad(d_+/q^2y_2y_3)_j=(z/Y)^jq^{-j}(d_-)_j.$$

So the left side is $q^{j(j+1)/2+j}Y^jz^{-j}\prod_{i=0}^{j-1}(1+q^{i+\frac{1-j}2}w^{-1}z)(1+q^{i+\frac{1-j}2}wz)$. The exponents run symmetrically from $-\frac{j-1}2$ to $\frac{j-1}2$. Turn each factor with a negative exponent around, $1+q^{-u}X=q^{-u}X(1+q^uX^{-1})$. This gives the window product. For even $k$ the exponent 0 occurs once and gives $Yz^{-1}(1+wz)(1+w^{-1}z)=y_2+y_3+Y(z+z^{-1})$. The powers of $q$ agree because $4\sum_{i<k/2}(\frac k2-i)=\frac{j(j+1)}2-\lfloor\frac k2\rfloor$. $\square$

So in this sector the spinor window, the extra factor $8_v+8_s$ at even $k$ and the shift $e_k$ all come out of one classical summation formula, separately for each $k$.

## 6. Checks

Mine, with controls. Weights in the commands are doubled.

| step | check | result | command |
|---|---|---|---|
| theorem, pole sum | all $\Lambda$ of this form with $\nu\le6$ (43 irreps, $n\le19$) | 0 wrong | `hook_poles.py 12 30` |
| controls for this | $\chi$ of weight 1 or 3; $\beta$ not transposed; $\binom{a+b}b$ for $[a+b,b]_q$; smallest $b$ only | 28, 28, 17, 23, 10 of 43 wrong (15 irreps have $l_3=0$ and do not see these changes) | `hook_poles.py 12 30 controls` |
| theorem, full module (mod $p$) | 14 irreps, $\nu\le\frac{13}2$, from one level below the first non-zero one to two past the last, $n\le23$ | all equal | `hook_module.py 90 3 3 3 1 4 2 2 0 ...` |
| same, one larger case | $\Lambda=(\frac52,\frac52,\frac52,\frac12,\frac12)$, $13\le n\le23$ only; levels 24–29 not computed (time) | equal | `hook_module.py 100 5 5 5 1` |
| §1–§4, reduced model: kernel of all modes of $\kappa$ | 9 weights, $\nu\le\frac92$, same range of levels | equal to the word count; $c=0$ fails | `reduced_model.py 1 90 2 2 2 0 ...`, `reduced_model.py 0 90 ...` |
| §1, closure | $Q^2$ on $x$ and $\psi$ at random integer points | exact; without $\kappa''$ it fails | `hook_algebra.py` |
| §3, Theorem B′ | $r\le4$, six cases | $[r]_q!$, invariants $[r,b]_q$ | `hook_identities.py B 4 2` |
| §3, breaking point | exponent $e$ in $\pi$, 11 cases with $r\le4$ on both sides of $e=-(a+2)$ | fails exactly for $e\le-(a+2)$ | `hook_identities.py B 2 1 -3` |
| §4, algebra | 180 derivation identities, 216 Jacobi identities | exact; wrong sign fails | `hook_algebra.py` |
| §4, leading terms of $\Phi_f$ | 5 weights: number per level, and invariance under every mode | as claimed; $c=-2$ fails | `hook_holonomy.py 0 2 2 2 0 2` |
| §5 identity | $j\le14$, 60 random rational points | exact; control fails for $j\ge1$ | `hook_identities.py S 14` |

Output: `results/hook_checks.txt`.

The referee's, with separate code (`review/scripts_hook/`, `review/REVIEW_HOOK.md`). I reran a part of each unless noted.

| check | range (referee) |
|---|---|
| Prop. 1 as a map: all 16 components of $\kappa$ on the arc ring; image of res equals $\mathcal A^\kappa$ | 6 weights |
| Prop. 2 as a map; graded dimension for each $b$ separately | 8 weights |
| Theorem B′ with its $S_a\times S_b$-character | $r=4,5$ complete for $b\ge1$; $r=6$ in 20 of 29 subgroups (not rerun) |
| twisted (∗) on the special fibre | $r\le4$ |
| $\delta\Phi_f=0$ at every order in $s$ computed, not only the leading one | 9 weights |
| theorem against the module, 21 further $\Lambda$ | $\nu\le\frac{15}2$, $n\le26$ (one case rerun) |
| theorem against the pole sum | 92 irreps, $\nu\le8$ |
| §5: identity as Laurent polynomials, and the sum over $k$ | $j\le14$; 171 irreps, $\nu\le10$ |
| words with maj, brute force | $\nu\le5$ |

## 7. What is left in the bound-saturating sector

For all $\Lambda$ with $\nu=\langle\Lambda,(1,1,1,1,-1)\rangle$ the algebra side reduces in the same way to letters $\nabla_1,\dots,\nabla_5$ and $\chi^1,\dots,\chi^5$ with **one** relation $\sum_A[\nabla_A,\chi^A]=0$. (Reason for every $\nu$: `PROOF_ONEREL.md`, "Meaning". Checked against $U(\mathfrak L)^*$ for $\nu\le9$ by the referee.) On the module side the reduced fields are $x\in\mathbb C^5$ and $\psi\in\Lambda^2\mathbb C^5$.

*Done since:* [`PROOF_ONEREL.md`](PROOF_ONEREL.md) proves the case $\Lambda=(l_1,l_2,l_3,m+1,m)$, where the relation acts once, and gives the pole sum in closed form in the whole sector (refereed once). There the split of the endpoint conditions still works, at the cost of the words that begin with $\nabla_4$, and those are replaced by hand. Where the relation can act twice or more, the module is bounded by a count of differential forms that agrees with the pole sum in the cases computed; the proof is open. §4 of that note also has a shorter proof of the injectivity step above.
