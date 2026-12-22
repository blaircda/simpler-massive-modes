# Route 1: what is proved about $\mathcal H$, and what is missing (2026-12-22)

Notation as in `STATUS.md`. $B=\mathbb C[x_n^m,\theta_n^\alpha:n\ge1]/(x(t)^2)$, and $\nu$ grades $x$ by $1$ and $\theta$ by $\tfrac12$. Every relation and symmetry preserves $\nu$, so $\mathcal H$ is graded by $(q,\nu)$. $\phi=x_1^+$.

Tags: **proved** (argument written here; not yet independently reviewed), **verified** (exact mod-$p$ computation over a stated range), **argument** (gaps named).

## 1. The module

**Lemma 0 (closure)** [proved]. Take $\kappa(t)\in16'$ commuting, so that $Q=\delta_\kappa$ is an odd derivation: $Q\theta=\slashed x\kappa$, $Qx^m=-c\,(\slashed x\kappa)\gamma^m\partial\theta$. Put $\xi=\kappa\slashed x\kappa$. Then on $x^2=0$, $Q^2$ is $-c$ times the diffeomorphism $\xi$ (weight 0 on $\theta$, weight 1 on $x$), plus a $\kappa$-transformation with a field-dependent parameter $\kappa''$. Polarising gives closure for two parameters.
- *The constraint is preserved*: $x_mQx^m=-c\,\kappa\slashed x\slashed x\,\partial\theta=0$.
- *On $\theta$*: $Q^2\theta=-c\,(\kappa\slashed x\gamma_m\partial\theta)\gamma^m\kappa$. Write $\slashed x\gamma_m=2x_m-\gamma_m\slashed x$ and apply the cyclic identity $2(\kappa\gamma_m\chi)\gamma^m\kappa=-(\kappa\gamma_m\kappa)\gamma^m\chi$ with $\chi=\slashed x\partial\theta$. The result is $Q^2\theta=-c\,(\xi\,\partial\theta+\slashed x\kappa'')$ with $\kappa''=2\kappa(\kappa\partial\theta)-\frac12(\kappa\gamma_m\kappa)\gamma^m\partial\theta$.
- *On $x$*: with $\lambda=\slashed x\kappa$, $Q^2x^m=-c\,(Q^2\theta)\gamma^m\partial\theta-c\,\lambda\gamma^m\partial\lambda$ (up to the sign convention for moving $Q$ past $\lambda$, which is even). Here $\lambda\gamma^m\partial\lambda=\frac12\partial(\kappa\slashed x\gamma^m\slashed x\kappa)=\partial(\xi x^m)$. In the first term $\xi\,\partial\theta\gamma^m\partial\theta=0$, since $\gamma^m$ is symmetric and $\partial\theta$ is odd, and what is left is the $\kappa''$-transformation of $x^m$.

**Lemma 1 (slice)** [proved]. $B[\phi^{-1}]^\kappa\cong M=\mathbb C[\phi^{\pm1},x_n^i,S_n^a]$.
- If $\kappa=\slashed x\chi$, then $\delta\theta=x^2\chi=0$ and $\delta x=0$. Where $\phi\ne0$, take $\chi=\kappa_2/x^+$ (a simple pole is harmless, since $x_\perp=O(t)$). This removes the component $\kappa_2$, so only the 8-component $\kappa_1$ acts.
- By Lemma 0 the $\kappa$'s and diffeomorphisms close.
- The modes of $\kappa_1$ ($j\ge0$) and of the diffeomorphisms ($j\ge1$) move $T_{j+1}$ and $x^+_{j+1}$ triangularly with unit $\phi$, so every leaf meets $x^+=\phi t$, $T=0$ exactly once. ("Leaf", not "orbit": the algebra closes only with field-dependent parameters. These modes span an involutive distribution on $\phi\ne0$, transverse to the slice, and the gauge-fixing map is polynomial in $\phi^{-1}$.)

so(10) commutes with these symmetries, so it acts on $M$ by derivations. This is the origin of $f_b$, and it implies the relations tested in `algebra_check.py`.

**Lemma 1′ (the lowering operators)** [proved]. $f_b$ is a rotation followed by the transformations that restore the slice. Normalise $x_\perp^2=2x^+x^-$.
- *Rotation*: $\delta x^+=b\cdot x_\perp$, $\delta x_\perp=b\,x^-=b\,\frac{x\cdot x}{2x^+}$, $\delta T=\frac12\slashed bS$, $\delta S=0$.
- *Diffeomorphism* restoring $x^+=\phi t$: $\partial(\xi\phi t)=-\sum_{n\ge2}(b\cdot x_n)t^n$, so $\xi=-\phi^{-1}\sum_{n\ge2}(b\cdot x_n)\frac{t^{n-1}}n$, and $f_b\phi=b\cdot x_1$.
- *$\kappa_1=-\frac{\slashed bS}{2\phi t}$* restoring $T=0$: $\delta S=\slashed x_\perp\kappa_1=-\frac{\slashed x\slashed bS}{2\phi t}$, and $\delta x_\perp^i=-c'\,\delta T\gamma^i\partial S$ with $\delta T=-\frac12\slashed bS$, which is the term $c\langle S,\slashed b\gamma^i\partial S\rangle$.

These add up to the formulas of `STATUS.md` §1.

**Prop. 2** [proved, given Lemma 1]. $B^\kappa$ = the so(10)-finite vectors of $M$ = $\mathcal H$. Each $\mathcal H_n$ is a finite-dimensional genuine Spin(10)-module.
- $\subseteq$: $B$ is locally finite.
- $\supseteq$: a finite vector is regular on the so(10)-translates of $\{\phi\ne0\}$, i.e. where $x_1\ne0$. The complement has codimension 8 in the normal arc space (Mustaţă), so it extends.

**Prop. 3** [proved, given Prop. 2]. (i) $\phi\cdot$ embeds highest-weight vectors $(N-1;\lambda)_{n-1}\hookrightarrow(N;\lambda)_n$. (ii) The multiplicities of $\mathcal H$ are at most those of $Z_8$. (iii) The SO(9)-singlet $X\in x_1$ is a non-zero-divisor, so $\mathcal H_n/X\mathcal H_{n-1}$ is a genuine SO(9)-module.

So: **if $\mathrm{Res}\,\mathcal H_n=R^9_n$ for all $n$, Bars' existence statement holds for all $n$.**

## 2. The strata of $x^+$

Multiplicities live on the quotient by the translations $x_\perp\to x_\perp+a\,x^+$. Let $Y_k$ be the locus $x_1^+=\dots=x_{k-1}^+=0$, $x_k^+\ne0$. Its codimension is $k-1$. On $Y_k$:
- diffeomorphisms set $x^+=x_k^+t^k$, and the translation removes the mode $x_{\perp k}$;
- $x^-$ is solved for, leaving $[t^n]x_\perp^2=0$ for $2\le n\le k$: the jet scheme $J_{k-2}(Q_8)$ of the null cone in $\mathbb C^8$;
- $\kappa_1$ removes $T_m$ for $m\ge k$, leaving $T_1,\dots,T_{k-1}\in8_c$, on which $\kappa_2$ acts by $\delta T=\slashed x_\perp\kappa_2$ mod $t^k$.

Let $V_k=8_c\otimes\langle t,\dots,t^{k-1}\rangle$ with the form $[t^k]\langle T,T'\rangle$, and $W_x=\mathrm{im}(\slashed x_\perp)\subset V_k$.

**Lemma 4** [proved; checked for $k\le7$, `results/lagrangian_check.txt`]. $W_x$ is isotropic, and Lagrangian when $x_{\perp1}\ne0$.
- Isotropic: $[t^k]\langle\slashed x\kappa,\slashed x\kappa'\rangle=[t^k]\langle\kappa,x_\perp^2\kappa'\rangle=0$, because $x_\perp^2=O(t^{k+1})$.
- Dimension: write $x_\perp=ty$ with $y(0)\ne0$. Then $\slashed y^2=0$ mod $t^{k-1}$ and there is $z$ with $\{\slashed y,\slashed z\}=1$. So kernel equals image, and the rank is $4(k-1)=\tfrac12\dim V_k$.

**Lemma 5** [proved]. Let $\mathbb S(V_k)$ be the spinor module: window $\otimes(8_v+8_s)_{k\ \mathrm{even}}$. The module $\{s\in\mathbb S(V_k)\otimes\mathbb C[J_{k-2}(Q_8)]:W_xs=0\}$ is free of rank one, on a generator $\Psi_k$ of weight $(\nu q)^{k-1}$.
- It is a kernel, hence reflexive, and has rank one by Lemma 4.
- $J_{k-2}(Q_8)$ is a complete intersection whose singular locus $\{x_{\perp1}=0\}$ has codimension at least 6. So its coordinate ring is factorial (Grothendieck, codimension $\ge4$), and the module is free.
- Weight: at $x_\perp=x_1t$ with $x_1$ of weight $y$, $W_x$ has weights $y^{1/2}w\,q^{m-k/2}$, with $w$ in a $4$ of Spin(6) and $1\le m\le k-1$. The pure spinor has weight $y^{k-1}$; the $q$-powers cancel. The stabiliser of the point has $y=(\nu q)^{-1}$.

**Refined pole terms** [argument]. Let $\Gamma=\partial_T+cT\partial_{x^+}$ be the $\kappa$-covariant derivative. It satisfies $\{\Gamma_m,\Gamma_l\}\propto(m+l)\,\partial_{x^+_{m+l}}$, a Clifford algebra on $V_k$ once $\partial_{x_k^+}$ is inverted. Then $\Lambda(T)=\mathbb S\otimes\mathbb S^*$, the invariance condition acts on one factor, and Lemma 5 leaves one copy of $\mathbb S(V_k)$. Including the local cohomology of the $k-1$ normal directions, $Y_k$ contributes $(-1)^{k-1}$ times a positive series, and the sum is

$$A(N;\lambda)=(\nu q)^N\sum_{k\ge1}(-1)^{k-1}(\nu q^{N+1})^{k-1}\,q^{\lfloor k/2\rfloor}\,\frac{\prod_{n=2}^k(1-\nu^2q^n)}{(q;q)_{k-1}}\;\mathrm{mult}_\lambda F_k$$

$$F_k=\prod_{j\ne k}\frac1{\det_{8_v}(1-\nu q^jg)}\;\prod_{1\le m<k/2}\det{}_{8_c}(1+q^{k/2-m}g)\,[8_v+8_s]_{k\ \mathrm{even}}\prod_{i\ge1}\det{}_{8_s}(1+\nu q^{k/2+i}g)$$

At $\nu=1$ this is $\sum_nq^{n-1}A_n(N;\lambda)$ of the paper. It explains the spinor (not Clifford) module, the chiralities `scs`, $e_k$, and the shift $N\to N+1$.
*Gap (L):* $\partial_{x_k^+}$ is not invertible on $(x_k^+)^0$, and $\partial_{x_j^+}$ for $j\ne k$ was dropped.

**Conjecture K$_\nu$.** The bigraded character of $\mathcal H$ is $A(N;\lambda;q,\nu)$.
**Verified**: all 507 non-zero entries $(n,N,\lambda,\nu)$ for $n\le12$, with no mismatch at any class (`results/verify_refined.txt`). The formula was written down from the strata before the bigraded comparison, except the power $\nu^{k-1}$: that was fixed by the parity and lowest-degree terms at $k\le4$, then explained by Lemma 5. Control: replacing $1-\nu^2q^n$ by $1-q^n$ fails from $n=6$.

## 3. The gap

**Update (same day):** for $n\le3N+3$ both (V) and (L) are settled, see [`PROOF_RANGE.md`](PROOF_RANGE.md). The text below is about general $n$.

The strata give a complex $E_1\to E_2\to E_3\to\cdots$, with $E_1$ the $Z_8$ term, $\ker(E_1\to E_2)=\mathcal H$ and Euler characteristic $A$ (given (L)). What is missing is

> **(V)** the complex is exact at $E_k$ for $k\ge2$.

(V) and (L) give $\mathrm{ch}\,\mathcal H=A$. With the paper's restriction theorem, that proves existence at every level.

**Status of route 1 as first proposed.** Comparing $\mathcal H/X\mathcal H$ with the quantum string does not avoid (V). Taking leading symbols of physical states should give only the inequality "classical $\ge$ quantum" [argument]; equality needs the first cohomology to vanish. So routes 1 and 2 meet at the same statement.

**What (V) must use.**
- The split model $c=0$ violates it at $n=5$, so filtering away the $S\,\partial S$ term loses it.
- The bosonic string violates it: a vector survives in $H^1$ at $\nu=1$, $q^3$ (functions linear in $x$, modulo diffeomorphisms: $\nu\frac q{1-q}\prod_{j\ge1}(1-q^j)=\nu(q-q^3-q^4-\dots)$ per vector; the $-q^3$ is odd cohomology). So supersymmetry is essential.

**Where to attack it.**
1. The range $n\le3N+3$: **done**, `PROOF_RANGE.md`. The split model alone is not enough even there; it misses three families, which the $S\,\partial S$ term supplies.
2. Freeness of the invariants over the normal coordinates $x_1^+,\dots,x_{k-1}^+$ near $Y_k$ (a Cohen–Macaulay property), then vanishing for the whole space. The model is Braverman–Finkelberg's theorem for quasi-maps into flag varieties; whether it extends to these spinor coefficients is not known to me, and no literature search has been done.
