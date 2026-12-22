# One family for every number of variables: $\lambda=(p,0,0,0)$ (2026-12-22)

Notation as in [`PROOF.md`](PROOF.md) and [`PROOF_P2.md`](PROOF_P2.md). $[a,b]_q$ is the Gaussian binomial and $[r]_q!=\prod_{i=1}^r\frac{1-q^i}{1-q}$.

> **Theorem A.** Let $p\ge1$ and $N\ge p$ be integers. At $\nu$-degree $N+p$ the multiplicity of $(N;(p,0,0,0))$ in $\mathcal H_n$ and the coefficient of $q^{n-1}\nu^{N+p}$ in the refined pole sum are both equal to the coefficient of $q^{n-1}$ in
> $$q^{N+p}\big([N+p,p]_q-[N+p,p-1]_q\big).$$
> These coefficients are $\ge0$.

**Status: complete argument, reviewed once by an independent referee agent** ([`review/REVIEW_ALLP.md`](review/REVIEW_ALLP.md)): Theorem B correct; Theorem A correct given its inputs. Two missing reasons were added since (§3). No human expert has checked it.
- Theorem B is self-contained.
- Theorem A uses as given: `PROOF.md` Lemma 0 ($\mathcal H$ is $\mathrm{Diff}_+$-invariant), Lemma 1 (the slice), Lemma 4 at $k=2$ and Prop. 2; `PROOF_RANGE.md` §0, §1 and the first paragraph of §2 (a leading polar coefficient lies in $K$).
- The end results and the main intermediate claims are tested by script (§5).

**What it gives.** The first result here for every number of variables $p$, with every term $k\le p+1$ of the pole sum present. It holds at every level $n$.

**Extended** to three rows and fermions in [`PROOF_HOOK.md`](PROOF_HOOK.md) (Theorem C, refereed once), with a shorter reduction step.

**What it does not give.** It covers one $\lambda$ for each $p$, and only the lowest $\nu$-degree at which that $\lambda$ occurs. $A_n(N;\lambda)$ itself is a sum over all $\nu$-degrees, so its positivity is not proved, even for these $\lambda$.

## 1. Reduction to two free fields

The highest-weight vectors in question have $p$ variables and weight $p\,e_1$. Each variable has $e_1$-weight at most 1, and exactly 1 only for the component $x^{(1)}$ of $x_\perp$. So in $E_1$ they are $F=\phi^NP(\hat x^{(1)}_\kappa)$, $\kappa\ge2$, with $P$ homogeneous of degree $p$.

Let $a(t)=x^+(t)$ and $b(t)=x^{(1)}(t)$. These two components span an isotropic plane, so on it $x^2=0$ holds identically and $a_n,b_n$ ($n\ge1$) are free variables.

**Lemma 1.** $F\in\mathcal H$ if and only if its restriction $f$ to $\theta=0$, $x\in\langle a,b\rangle$ is a polynomial in $a_n,b_n$.

*Proof.* If $F\in\mathcal H=B^\kappa$, restrict. Conversely let $f$ be a polynomial, and suppose $F$ has a pole at $\phi=0$.
- Let $G$ be its top polar coefficient and $g\ne0$ the part of $G$ of lowest $T$-degree $j$. By the first two steps in the proof of Lemma 1 of `PROOF_P2.md`, which do not depend on $p$, $g\in\bigoplus_b\Gamma_{j,b}\otimes\mathbb C[y,S]$, where $\Gamma_{j,b}$ has highest weight $(b-\frac j2;\Lambda^j4)$.
- With $p=b+\#y+\#S$ variables, the $e_1$-weight of $g$ is at most $(b-\frac j2)+\#y+\frac12\#S=p-\frac j2-\frac12\#S$. It must be $p$. So $j=0$, $\#S=0$, and $g$ is a polynomial in the $e_1$-components of $x_1$ and $y_m$ only.
- Such a $g$ does not vanish on the plane. So $f$ has the same pole, a contradiction. $\square$

Diffeomorphisms act by $\delta a=\partial(\xi a)$, $\delta b=\partial(\xi b)$ with $\xi\in t\,\mathbb C[[t]]$. On the slice $a=\phi t$, the vectors $F$ are exactly the $\mathrm{Diff}_+$-invariants of bidegree $(N,p)$ in $(a,b)$ that are also invariant under $b\to b+\varepsilon a$. So

$$\mathrm{mult}=\dim\ \{\text{GL}_2\text{-highest-weight vectors of weight }(N,p)\text{ in }\mathbb C[a_n,b_n]^{\mathrm{Diff}_+}\},$$

graded by total mode number $n-1=N+D$.

## 2. Invariants and coinvariants

Let $r=N+p$. The dual of $\mathbb C[a_n,b_n]_r$ is $\big((\mathbb C^2)^{\otimes r}\otimes\mathbb C[t_1,\dots,t_r]\,dt_1\cdots dt_r\big)_{S_r}$, because $a_n$ is a coefficient functional on one-forms $t^{m}dt$, $m=n-1\ge0$. The field $t^{j+1}\partial_t$ acts by the Lie derivative. So the invariants are dual to

$$Q_r=\mathbb C[t_1,\dots,t_r]\Big/\sum_{j\ge1}\Big\{\sum_i\partial_i(t_i^{j+1}g):g\in\mathbb C[t]\Big\},$$

with mode number $=r+\deg$.

> **Theorem B.** As a graded $S_r$-module, $Q_r$ has the character of the coinvariant algebra $\mathbb C[t]/(p_1,\dots,p_r)$, i.e. $\mathrm{ch}\,Q_r=\mathrm{ch}\,\mathbb C[t]\cdot\prod_{i=1}^r(1-q^i)$. In particular $\dim Q_r=r!$, with graded dimension $[r]_q!$.

*Theorem B implies the module half of Theorem A.* The part of bidegree $(N,p)$ is dual to the $S_N\times S_p$-invariants in $Q_r$. Their series is

$$\frac{\prod_{i\le r}(1-q^i)}{\prod_{i\le N}(1-q^i)\prod_{i\le p}(1-q^i)}=[N+p,p]_q.$$

Highest-weight vectors of weight $(N,p)$ are counted by the weight space $(N,p)$ minus the weight space $(N+1,p-1)$. That is $q^{N+p}([N+p,p]_q-[N+p,p-1]_q)$. It is a dimension, so it is $\ge0$.

## 3. Proof of Theorem B

**Set-up.** Add a variable $s$ of degree 1. Let $R=\mathbb C[s,t_1,\dots,t_r]$ and $R_m=\mathbb C[s,t_1,\dots,t_m]$. Put

$$W_i(x)=x(x-s)\prod_{a<i}(x-t_a),\qquad\zeta_i=\sum_{l\ge i}W_i(t_l)\,\partial_l\quad(1\le i\le r),\qquad\Delta(\eta)=\mathrm{div}\,\eta.$$

- Let $\mathcal D$ be the $R$-module of fields $\sum w_l\partial_l$ tangent to all hyperplanes $t_l=0$, $t_l=s$, $t_l=t_a$. Then $\mathcal D=\bigoplus_iR\,\zeta_i$: given $\eta\in\mathcal D$, $w_1$ is divisible by $W_1(t_1)$; subtract a multiple of $\zeta_1$; then $w_2$ is divisible by $W_2(t_2)$; and so on.
- $\mathcal D$ is closed under brackets. So $\mathcal K_k=\Lambda^k_R\mathcal D$, mapped to forms by $u\mapsto\iota_u(dt_1\cdots dt_r)$, is a complex under $d$. On $\mathcal K_1$ the differential is $\Delta$.
- $\mathcal D^{(m)}=\bigoplus_{i>m}R\,\zeta_i$ consists of the fields in $\mathcal D$ with no $\partial_l$, $l\le m$. It is closed under brackets, and $[\zeta_m,\mathcal D^{(m)}]\subset\mathcal D^{(m)}$. Let $\mathcal K^{(m)}=\Lambda\mathcal D^{(m)}$ and $N_m=R/\Delta(\mathcal D^{(m)})$, an $R_m$-module.

> **Claim.** For $0\le m\le r$: $\mathcal K^{(m)}$ has homology only in degree 0, and $N_m$ is a free graded $R_m$-module whose generators have degree series $\prod_{i>m}[i]_q$, where $[i]_q=1+\dots+q^{i-1}$. Its rank is $r!/m!$.

For $m=r$ this is trivial. Assume it for $m\ge1$. The quotient $\mathcal K^{(m-1)}/\mathcal K^{(m)}$ is $\mathcal K^{(m)}$ shifted by one, and the connecting map on $H_0$ is, up to sign,

$$\nabla:N_m\to N_m,\qquad\nabla[g]=[\Delta(g\zeta_m)].$$

It is $R_{m-1}$-linear of degree $m$, and $N_{m-1}=\mathrm{coker}\,\nabla$. Suppose

> (∗) $\nabla$ is injective modulo the ideal $(s,t_1,\dots,t_{m-1})$ of $R_{m-1}$.

Since $N_m$ is graded, bounded below and free over $R_{m-1}$, (∗) implies that $\nabla$ is injective and that its cokernel is free. The degree series of the generators over $R_{m-1}$ becomes $\prod_{i>m}[i]_q\cdot\frac{1-q^m}{1-q}$. This is the Claim for $m-1$.

**Integrals.** For $c=(c(l))_{l>m}$ with $c(l)\in\{s,1,\dots,l-1\}$ put

$$\psi_c(g)=\int_{\{0<t_l<t_{c(l)},\ l>m\}}g\ dt_{m+1}\cdots dt_r\in R_m\qquad(t_s:=s),$$

an iterated integral, polynomial in $s,t_1,\dots,t_m$. There are $r!/m!$ of them.

1. *$\psi_c$ vanishes on $\Delta(\mathcal D^{(m)})$, and $\psi_c(\nabla n)=\partial_m\big(W_m(t_m)\,\psi_c(n)\big)$.* All boundary terms vanish. On $t_l=0$ and $t_l=s$ because $W_i(0)=W_i(s)=0$. On $t_l=t_{c(l)}$ because the components for $l$ and $c(l)$ agree there: both are $W_i(t_l)$ if $c(l)\ge i$, and $W_i(t_{c(l)})=0$ if $c(l)<i$.
2. *At real, positive, distinct values of $s,t_1,\dots,t_m$ the $\psi_c$ are linearly independent.* The indicator functions of the regions are: fix $t_{m+1},\dots,t_{r-1}$ generic, use that indicators of distinct intervals $(0,u)$ are independent, and induct. The functionals on polynomials are then independent too, because a bounded function of compact support that is orthogonal to all polynomials is zero almost everywhere. So there they form a basis of the dual of the fibre of $N_m$.

**Proof of (∗).**
- Restrict to the line $t_a=a\varepsilon$ ($a<m$), $s=m\varepsilon$. $N_m$ becomes a free module $N_\varepsilon$ over $\mathbb C[\varepsilon,t_m]$ of rank $\rho=r!/m!$. The $\psi_c$ map it to $\mathbb C[\varepsilon,t_m]$, and by item 2 the matrix of the $\psi_c$ on a basis has non-zero determinant.
- Let $\mathcal O=\mathbb C[\varepsilon]_{(\varepsilon)}$ and let $L$ be the set of $\psi\in\bigoplus_c\mathbb C(\varepsilon)\psi_c$ with $\psi(N_\varepsilon)\subset\mathcal O[t_m]$. It is an $\mathcal O$-lattice of rank $\rho$. It contains $\bigoplus_c\mathcal O\psi_c$. It is finitely generated: let $M$ be the matrix of the $\psi_c$ on a basis and $\varepsilon^e$ the exact power of $\varepsilon$ dividing $\det M$. If $\sum_c\alpha_c\psi_c\in L$, then $\alpha_c\det M\in\mathcal O[t_m]$, so $\alpha_c\in\varepsilon^{-e}\mathcal O$. If $\psi\in L$ has $\psi(N_\varepsilon)\subset\varepsilon\,\mathcal O[t_m]$, then $\psi/\varepsilon\in L$. So $L/\varepsilon L$ is a $\rho$-dimensional space of functionals $\bar\psi:\bar N\to\mathbb C[t_m]$ on the special fibre $\bar N=N_\varepsilon/\varepsilon N_\varepsilon$, and

$$\bar\psi(\bar\nabla n)=\partial_m\big(t_m^{m+1}\,\bar\psi(n)\big).$$

- *They are independent over $\mathbb C(t_m)$.* Take a shortest relation $\sum u_i\bar\psi_i=0$ with $u_1=1$. Applied to $\bar\nabla n$ it gives $\sum u_i'\bar\psi_i=0$, which is shorter. So all $u_i$ are constant, which contradicts independence over $\mathbb C$. Since $\bar N$ is free of rank $\rho$ over $\mathbb C[t_m]$, the $\bar\psi$ separate its points.
- Let $\bar\nabla n=0$. Then $t_m^{m+1}\bar\psi(n)$ is constant for every $\bar\psi$. Since $\bar\psi(n)$ is a polynomial, it is 0. So $n=0$. This proves (∗) and the Claim.

**End of the proof.** For $m=0$: $\mathcal K$ has homology only in degree 0, and $N_0$ is free over $\mathbb C[s]$. So $\mathcal K/s\mathcal K$ also has homology only in degree 0, equal to $N_0/sN_0$.
- $\mathcal D$ also has the $S_r$-invariant basis $\eta_j=\sum_lt_l(t_l-s)t_l^{j-1}\partial_l$, $1\le j\le r$, because $\prod_{a<i}(x-t_a)$ is monic of degree $i-1$ in $x$. At $s=0$, $\eta_j=\sum_lt_l^{j+1}\partial_l$. For $j>r$ reduce $x^{j-1}$ modulo $\prod_l(x-t_l)$. So $N_0/sN_0=Q_r$.
- $\mathcal K/s\mathcal K$ is $\mathbb C[t]\otimes\Lambda(\eta_1,\dots,\eta_r)$ with $\deg\eta_j=j$, and $\Delta$ commutes with $S_r$. The equivariant Euler characteristic is $\mathrm{ch}\,\mathbb C[t]\prod_j(1-q^j)$. $\square$

*Remark.* Replacing $\mathbb C^2$ by $\mathbb C^d$, Theorem B gives the polynomial $\mathrm{Diff}_+$-invariants of formal arcs in $\mathbb C^d$ (invariant jets of all orders): at degree $r$ they are $\bigoplus_\mu V_\mu\otimes f^\mu(q)$, with $f^\mu$ the graded multiplicity of the Specht module $\mu$ in the coinvariant algebra. I have not searched the literature for this.

## 4. The pole sum

At $\nu^{N+p}$ the $k$-th term of $A$ involves $\nu^{p-k+1}$ of $F_k$, with $e_1$-weight $p$. The spinor window has $e_1$-weight at most $2(\lceil\frac k2\rceil-1)+[k\text{ even}]=k-1$. So every factor must be extremal: the variables are all $x^{(1)}_j$, $j\ne k$; the factors $\nu^2q^n$ do not contribute; and the window contributes the single SO(6)-singlet of $e_1$-weight $k-1$, with $q$-power $\sum_{m<k/2}4(\frac k2-m)$. Together with $q^{\lfloor k/2\rfloor}$ this is $q^{k(k-1)/2}$. Put $j=k-1$ and $(q)_m=\prod_{i\le m}(1-q^i)$. In the variable $D=n-1-N$ the pole sum is

$$\sum_{j=0}^p(-1)^j\,\frac{q^{j(N+1)+j(j+1)/2}}{(q)_j}\Big[\frac{q^{p-j}}{(q)_{p-j}}-\frac{q^{p}}{(q)_{p-j-1}}\Big],$$

where the bracket is the series of degree-$(p-j)$ monomials in $x^{(1)}_i$, $i\ge1$, $i\ne j+1$. By the $q$-binomial theorem the two parts are $q^p[N+p,p]_q$ and $q^p[N+p,p-1]_q$. This proves Theorem A. $\square$

## 5. Checks

| check | result | command |
|---|---|---|
| Theorem B, graded dimension, $r\le4$ | equal to $[r]_q!$ | `allp_family.py A 4` |
| §4 identity, $p\le8$, $p\le N\le14$ | 84 cases, 0 wrong, no negative coefficient | `allp_family.py B 8 14` |
| **module** (mod $p$) against the closed form, every $D$ up to two past the last non-zero one: $p\le3$ with $N\le p+2$; $p=4$ with $N=4,5$ | equal in all 11 cases, $n$ up to 32 | `allp_family.py C 1 3 2 90`, `C 4 4 1 90` |
| Claim: graded dimension of $N_m$, $r=2,3$, all $m$, degrees up to 6, 7 | as stated | `allp_family.py D 2 6`, `D 3 7` |
| item 1, all regions, random polynomials, $r=2,3$ | 200 identities, all exact | same |

Output: `results/allp_family.txt`.

*The referee's own checks* (`review/scripts_allp/`; the first three were rerun here, output in `output.txt` there):

| check | result | script |
|---|---|---|
| Theorem B, $S_r$-characters through all Young subgroups, $r=3,4,5$; some for $r=6,7$ | equal | `thmB_chars.py` |
| (∗) directly: injectivity in low degrees, $r=3,4$, all $m\ge1$ | holds | `star.py` |
| $N_m$ free over $R_m$ in low degrees, $r=3,4$ | holds | `star.py` |
| module against the closed form at 10 more pairs, up to $p=6$, $n$ up to 51 | equal | `modA.py` |

Exactness of $\mathcal K^{(m)}$ in higher degrees and independence of the $\psi_c$ are proved but not tested separately.
 For $p=1,2$ the theorem agrees with `PROOF_P2.md`.
