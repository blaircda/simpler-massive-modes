# The two-variable part of $\mathcal H$, at every level (2026-12-22)

Grade $\mathcal H$ by $\nu$ as in [`PROOF.md`](PROOF.md). In a highest-weight vector of $(N;\lambda)$ the $\nu$-degree is $N+p$, where $p$ is the number of $Z_8$ variables. Write $A(N;\lambda;q,\nu)$ for the refined pole sum of `PROOF.md` §2.

> **Theorem P2.** For $p\le2$, every dominant Spin(10) weight $(N;\lambda)$ ($\lambda_1\le N$, $\lambda_i\equiv N$ mod 1) and every $n$, the multiplicity of $(N;\lambda)$ in $\mathcal H_n$ at $\nu$-degree $N+p$ is the coefficient of $q^{n-1}\nu^{N+p}$ in $A(N;\lambda;q,\nu)$. At $p=2$ exactly the terms $k=1,2,3$ contribute.

**Status: complete argument, reviewed once by an independent referee agent** ([`review/REVIEW_P2.md`](review/REVIEW_P2.md): correct with repairs). The repairs are made below; the repaired text has not been refereed again, and no human expert has checked it. It rests on `PROOF.md` (Lemma 1, Props. 2, 3) and on `PROOF_RANGE.md` §0, §1 and the first paragraph of §2 (the slices, the residual symmetry, and that a leading polar coefficient lies in $K$), which are used as given. For $N\le\frac52$ it uses a finite computation over $\mathbb Q$.

For weights that are not dominant the multiplicity is 0 but the coefficient of $A$ need not be: at $p=2$ it is $-1$ for $N=0$, $35_v$, $D=3$.

**What it gives.**
- The first case beyond $n\le3N+3$ in which the stratum $k=3$ enters and the count is proved for all $N$ and $n$.
- The relations that make $\rho$ fail to be onto are found in closed form. They are exactly the $k=3$ term.

**What it does not give.**
- It is a small part of the character: the $p=2$ multiplicities vanish for $n\ge3N+6$ when $N\ge3$. At the edge classes $N=0,\frac12$ the only ones are the singlet at $n=5$ and $8_c$ at $n=6$, one each, so they vanish for $n\ge7$.
- Nothing here bounds $p\ge3$. Positivity of $A_n$ is not advanced directly.

Notation: $D=n-1-N$, $h=D-2N$, $R=D-N-1$ (the largest polar level). $N\ge3$ until §7. At $h\ge1$ this gives $R\ge3$. Everything is normalised to $\phi=1$, $z=2$, so that $s=t+t^2$ and $\tau=-\phi/z=-\frac12$. This loses nothing, since each row below is taken at one fixed pole order.

## 1. The rows

In the slice near $z\ne0$ use the free null coordinate $v=x_\perp(\tau)/\tau$, so $x_\perp(t)=vt+\sum_{m\ge3}y_m(t^m-\tau^{m-1}t)$ with $v^2=0$ (`PROOF_RANGE.md` §0). Write $T_1$ for the mode of $T=T_1t$.

**Lemma 1.** For $F\in E_1$ at $p=2$, $F\in\ker\rho$ if and only if the coefficients of the following monomials in the expansion of $F$ vanish at every level $r\le R$:

| $T$-degree | monomial | so(8) types | level |
|---|---|---|---|
| 0 | $v\,v$ | $35_v$ | 2 |
| 0 | $v\,y_m$ | $1,28,35_v$ | $m+1$ |
| 0 | $v\,S_l$ | $8_c,56$ | $l+2$ |
| 1 | $v\,(\slashed vT_1)$ | $56$ | 2 |
| 1 | $y_m(\slashed vT_1)$ | $8_c,56$ | $m+1$ |
| 1 | $(\slashed vT_1)S_l$ | $1,28,35_s$ | $l+2$ |
| 2, 3, 4 | $\Gamma_{2,2},\Gamma_{3,2},\Gamma_{4,2}$ | $28,\ 8_c,\ 1$ | 2 |

*Proof.* Let $a\ge N+1$ be the top pole order of $F$ and $G$ its coefficient. $G$ is invariant under the residual symmetry: $D_wG=0$ for $w\in W=\mathrm{im}\,\slashed x_1$ (`PROOF_RANGE.md` §1–2). Let $g$ be its part of lowest $T$-degree $f$.
- The $T$-lowering part of $D_w$ is $w\cdot\partial_T$, so $w\cdot\partial_Tg=0$ for all $w\in W$. Since $W$ is Lagrangian in $8_c$, $g$ is a section of $\Lambda^fW$ over the null cone, times a polynomial in $y,S$.
- At $x_1$-degree $b$ these sections form one irrep of highest weight $(b-\frac f2;\Lambda^f4)$. It exists only if dominant: $b\ge0,1,2,2,2$ for $f=0,1,2,3,4$. These are the $\Gamma_{f,b}$.
- $f=b=0$ is excluded. $D_w$ is linear in $x_1$ and does not act on $x_1$ at this order, so $K$ is graded by $b$. If $b=0$, then $D_wG=0$ for every $w\in8_c$, hence $ZG=0$. But on the $T^0$ part $Z$ multiplies a term by a nonzero multiple of $P+\frac12(\text{modes})$ and lowers the power $P$ of $z$ by one (Lemma A of `PROOF_RANGE.md`). By SO(2) weight, $P=a+\frac12\#S\ge N+1>0$. So $ZG\ne0$, a contradiction.

At $p=2$ the table lists every remaining possibility. If the listed coefficients vanish then $g=0$, so $G=0$. Go down in $a$. The converse is clear. $\square$

This proof is the referee's (F5); I rechecked each step against the formulas of `PROOF_RANGE.md` §1. It uses neither $N\ge3$ nor $n\le3N+3$. `PROOF_RANGE.md` §2 states the list of families without an argument.

Two entries need a choice of basis. In $8_c$ and $56$ at $T$-degree 1 there are two structures, $y_m(\slashed vT_1)$ and $v\,(\slashed y_mT_1)$; in $28$ there are $(\slashed vT_1)S_l$ and $v\,(T_1\gamma S_l)$. The row is the coefficient of the first. The second cannot be the lowest part of an element of $K$, so it gives no further condition.

The coefficients are exact, not leading-order. They need the expansion of $\hat x_k,\hat S_k$ to first order in $T$, plus the pure-$v$ terms up to $T^4$.

**Lemma 2 (pure-$v$ terms).** Let $P^{ij}=T_1\gamma^{ij}T_1$. At $y=S=0$ the $\kappa$-flow to $T=0$ gives $x=\sum_nf_nP^nv$ and $S=\sum_ng_n\,\slashed{(P^nv)}\,T_1$. In mode $k$ (with $k'=k+1$ in an $S$ slot), relative to the leads:

$$\frac{f_1}{f_0}=\frac c2(k-1),\qquad\frac{f_2}{f_0}=\frac{c^2}{24}(k-1)(k-2),\qquad\frac{g_1}{g_0}=\frac c6(k'-2).$$

*Proof.* Along the flow $T(\sigma)=(1-\sigma)T$, with $\eta=1/(\phi+zt)$ and $\partial=t\,d/dt$:

$$g_n'=-\eta f_n,\qquad f_{n+1}'=c\,t\,\partial g_n-c\,t(1-\sigma)\,\eta f_n,\qquad f_0=t.$$

With $c=\phi=1$, $z=2$, integrating to $\sigma=1$ gives

$$f_1=-\frac{t^2(1+t)}{(1+2t)^2},\qquad f_2=\frac{t^3(1+t)^2}{2(1+2t)^4},\qquad g_0=-\frac t{1+2t},\qquad g_1=\frac{t^2(3+4t)}{6(1+2t)^3}.$$

An $x$ slot in mode $k$ reads $[s^k]$ of $X_n=f_n\frac{1+t}{1+2t}$, and an $S$ slot reads $[s^k]g_n$. Put $\vartheta=s\,\frac d{ds}=\frac{t(1+t)}{1+2t}\frac d{dt}$, which acts as $k$ on $s^k$. Then

$$X_1=\tfrac12(\vartheta-1)X_0,\qquad X_2=\tfrac1{24}(\vartheta-1)(\vartheta-2)X_0,\qquad g_1=\tfrac16(\vartheta-1)g_0$$

are identities of rational functions of $t$, so the lemma holds for every $k$ (`p2_theorem.py 2`). $\square$

## 2. The slot functions

Divide each slot by its lead. Let $e_p(k)=1/(k-p-\frac12)$ and

$$U_x(M)=\langle e_p\ (3\le2p+1\le M),\ \delta_{k,j}\ (4\le2j\le M)\rangle,\qquad U_S(M)=\langle e_p\ (2\le2p\le M),\ \delta_{k',j}\ (3\le2j-1\le M)\rangle.$$

**Lemma 3.** The functions of $y_3,\dots,y_M$ in an $x$ slot span $U_x(M)$. The functions of $S_1,\dots,S_{M-1}$ in an $S$ slot span $U_S(M)$. **No constant occurs**: every slot function other than the lead vanishes at $k\to\infty$.

*Proof.* Lagrange inversion gives, before the shift by $\tau$,

$$\frac{[s^k]\,t^m}{[s^k]\,t^2}=\frac m2(-1)^m\,\frac{\prod_{i=2}^{m-1}(k-i)}{\prod_{i=3}^{m}(2k-i)},\qquad\text{and in an $S$ slot}\quad l(-1)^l\,\frac{\prod_{i=2}^{l}(k'-i)}{\prod_{i=3}^{l+2}(2k'-i)},$$

- The first ratio is over $[s^k]t^2$. The true lead of an $x$ slot is $-k\,[s^k]t^2$, and the ratio of $y_m$ to it is $-\frac1m$ times the expression shown.
- The value is $0$ where the denominator vanishes. Cancelling the even factors $2k-2j$ leaves simple poles at half-integers and nonzero values at $k=j\le\frac m2$, which the $\delta_{k,j}$ remove.
- Each new level adds one new pole or one new $\delta$ with nonzero coefficient, so the spans are as stated, up to the constant.
- As $k\to\infty$ the $S$ function tends to 0. In the $x$ slot the ratio to the true lead tends to $\tau^{m-1}$, which is exactly what the shift $-\tau^{m-1}t$ subtracts. $\square$

## 3. Relations among the rows

Let $K=D+\frac e2$, with $e$ the number of $S$ slots. The two slot variables satisfy $k_1+k_2=K$, $k_i\ge2$. Statistics fix the symmetry of $F$. In each sector the rows are:

| sector | $F$ | rows |
|---|---|---|
| $xx$: $1$ | sym | $u(k)+u(K-k)$, $u\in U_x(R-1)$ |
| $xx$: $28$ | antisym | $u(k)-u(K-k)$ |
| $xx$: $35_v$ | sym | $1$, $u(k)+u(K-k)$ |
| $xS$: $8_c$ | – | $u(k_x)$, $w(k')$, $\ell=-3(k_x-1)+(k'-2)$, with $w\in U_S(R-1)$ |
| $xS$: $56$ | – | $1$, $u(k_x)$, $w(k')$ |
| $SS$: $1$ | antisym | $w(k)-w(K-k)$, $2k-K$ |
| $SS$: $28$ | sym | $1$, $w(k)+w(K-k)$ |
| $SS$: $35_s$ | antisym | $w(k)-w(K-k)$ |

The lead–lead rows vanish in $8_c$ and in both singlets, because $v^2=0$ and $T_1\cdot T_1=0$. There $\Gamma_{3,2}$ and $\Gamma_{4,2}$ take their place. In $8_c$, $v\cdot Pv=0$ gives $\slashed{(Pv)}\slashed v=-\slashed v\slashed{(Pv)}$, so Lemma 2 gives $-\frac12(k_x-1)+\frac16(k'-2)=\frac16\ell$. In $SS$: $1$ the row is $\frac16(k_1'-k_2')$.

**Prop. 4.** For $R\ge3$ the number of linear relations among the rows is ($\max(0,\cdot)$ understood):

| $xx{:}1$ | $xx{:}28$ | $xx{:}35_v$ | $SS{:}1$ | $SS{:}28$ | $SS{:}35_s$ | $xS{:}56$ | $xS{:}8_c$ |
|---|---|---|---|---|---|---|---|
| $\lfloor\frac{h-5}2\rfloor$ | $\lfloor\frac{h-4}2\rfloor$ | $\lfloor\frac{h-3}2\rfloor$ | $\lfloor\frac{h-1}2\rfloor$ | $\lfloor\frac{h-2}2\rfloor$ | $\lfloor\frac{h-3}2\rfloor$ | $h-\frac72$ | $h-\frac72$, but $1$ at $h=\frac72$ |

*Proof.* Let $P_x=\lfloor\frac{R-2}2\rfloor$, $J_x=\lfloor\frac{R-1}2\rfloor$ be the largest $p$ and $j$ in $U_x(R-1)$, and $P_S=\lfloor\frac{R-1}2\rfloor$, $J_S=\lfloor\frac R2\rfloor$ those in $U_S(R-1)$. Note

$$P_S=J_x,\qquad P_x=J_S-1.$$

- **Set-up.** The $\delta$'s sit at disjoint points near the two ends, and the poles are distinct. So a relation is the same thing as a rational function $G$ of the allowed shape that vanishes on the set $I$ of remaining points; the $\delta$ coefficients are then determined. $|I|$ is at least $N+1$ ($xx$, $SS$) or equals $N+\frac32$ ($xS$).
- **$xx$ and $SS$.** Write $G=\mathrm{Num}/\mathrm{Den}$ with $\mathrm{Den}=\prod_p(k-p-\frac12)(K-k-p-\frac12)$. Then $\mathrm{Num}=q\cdot\prod_{i\in I}(k-i)$, with $q$ an arbitrary polynomial of the right parity and of bounded degree. The bound on $\deg\mathrm{Num}$ is $2P-2$ for symmetric without a constant, $2P-1$ for antisymmetric, $2P$ with the constant, $2P+1$ with $2k-K$. Any such $\mathrm{Num}$ of the right parity gives an allowed $G$. With $|I|=K-2J-1$ the bound on $\deg q$ is:

| $xx{:}1$ | $xx{:}28$ | $xx{:}35_v$ | $SS{:}1$ | $SS{:}28$ | $SS{:}35_s$ |
|---|---|---|---|---|---|
| $h-7$ | $h-6$ | $h-5$ | $h-3$ | $h-4$ | $h-5$ |

  In each case the parity of $q$ is that of its degree bound. Counting gives the table.
- **$xS$: 56.** $\deg\mathrm{Num}\le P_x+P_S=R-2$, and $|I|=K-R$ with $K=2R+\frac52-h$. So $\deg q\le h-\frac92$.
- **$xS$: $8_c$.** Allowing a free linear part, $\deg q\le h-\frac72$. The polynomial part of $G$ must be proportional to $\ell=-4\,(k-\frac{K+1}4)$, which is one linear condition on $q$.
  - For $h\ge\frac92$ the condition is not trivial: $q$ of one degree less gives a nonzero constant at infinity. This leaves $h-\frac72$.
  - For $h=\frac72$, $q$ is constant and $G=C(k-(Z-\Pi)+O(1/k))$, where $Z$ is the sum of the zeros and $\Pi$ the sum of the poles. Using $P_S=J_x$, $P_x=J_S-1$, $J_x+J_S=R-1$ and $K=2R-1$:

$$Z-\Pi=K\Big(\frac{K-1}2-(R-1)\Big)+\frac{J_x+J_S+1}2=\frac R2=\frac{K+1}4.$$

  So the condition holds automatically, and there is exactly one relation, for every $N$. $\square$

## 4. The relations are the $k=3$ term

At $\nu^{N+2}$ only $\nu^0$ of $F_3$ contributes to the $k=3$ term of $A$, so that term is

$$q^{3N+3}\ \frac{\sum_{f=0}^8q^{f/2}\,\Lambda^f(8_c)}{(1-q)(1-q^2)}.$$

- $\Lambda^\bullet(8_c)=1,\ 8_c,\ 28,\ 56,\ 35_v+35_s,\ 56,\ 28,\ 8_c,\ 1$.
- In terms of $h$ this starts at $h=3+\frac f2$. The coefficient of $q^j$ in $\frac1{(1-q)(1-q^2)}$ is $\lfloor\frac{j+2}2\rfloor$.
- The result is the table of Prop. 4, type by type: $1$ at $f=0,8$ is $SS{:}1$ and $xx{:}1$; $28$ at $f=2,6$ is $SS{:}28$ and $xx{:}28$; $35_v+35_s$ at $f=4$; $8_c$ at $f=1,7$; $56$ at $f=3,5$. For example $8_c$: $\max(0,\lfloor\frac{h-3/2}2\rfloor)+\max(0,\lfloor\frac{h-9/2}2\rfloor)$ is $1,1,2,3,\dots$ at $h=\frac72,\frac92,\frac{11}2,\frac{13}2,\dots$

Also $\dim E_1$ is the $k=1$ term by definition, and the number of rows is the $k=2$ term: at $\nu^{N+2}$ the latter is

$$\frac{q^{2N+2}}{1-q}\,(8_v+8_s)\Big(8_v\big(q+\sum_{m\ge3}q^m\big)+8_s\sum_{l\ge1}q^{l+1}\Big),$$

which is Lemma 1's table summed over $r\le R$, using $8_v\otimes(8_v+8_s)=1+28+35_v+8_c+56$ at level 2.

## 5. The multiplicities, away from the singlet at $h=3,4$

Let $m_0=\dim E_1-\#\text{rows}+\#\text{relations}$, sector by sector. By §4 its sum over sectors of a given type is the $p=2$ part of $A$. For $h\ge1$:

| type | $h$ = 1, 2, 3, 4, ≥5 | type | $h$ = 1.5, 2.5, 3.5, ≥4.5 |
|---|---|---|---|
| $1$ | 2, 2, 1, 1, 0 | $8_c$ | 2, 1, 1, 0 |
| $28$ | 3, 1, 1, 0, 0 | $56$ | 2, 1, 0, 0 |
| $35_v$ | 1, 1, 0, 0, 0 | | |
| $35_s$ | 1, 1, 0, 0, 0 | | |

- **$8_c$, $56$, $35_v$, $35_s$** occur in one sector each. The rows there are exact, so the multiplicity is $m_0$.
- **$1$ and $28$** occur in $xx$ and in $SS$. $T$-degree 0 rows see only $F_{xx}$; the others see $F_{SS}$ and possibly $F_{xx}$. So the row matrix is block triangular, its rank is at least the sum of the two block ranks, and the multiplicity is **at most** $m_0$. Equality holds
  - where $m_0=0$;
  - where there are no relations, since then all rows are independent.

  This leaves only the singlet at $h=3$ and $h=4$, where $m_0=1$ and $SS{:}1$ has one relation.
- For $h<1$ there are no relations: the degree bounds of Prop. 4 are negative, and for $R\le2$ there is at most one row per sector.

## 6. The singlet at $h=3,4$

**Prop. 5.** For every $N\ge3$ and $h=3,4$ there is a nonzero singlet in $\ker\rho$ at $p=2$.

Write $F=\sum[F_{xx}(k_1,k_2)\,\hat x_{k_1}\!\cdot\hat x_{k_2}+F_{SS}(k_1,k_2)\,\hat S_{k_1}\!\cdot\hat S_{k_2}]$ over ordered pairs, and multiply $F_{xx},F_{SS}$ by the leads to get a symmetric $a_k$ on $k_1+k_2=D$ and an antisymmetric $b_{k'}$ on $k_1'+k_2'=K=D+1$. Put $c=1$.

**The equations.**
- $v\cdot y_m$: $\sum_ka_k\,u(k)=0$ for $u\in U_x(R-1)$.
- $(\slashed vT_1)\cdot S_l$, $l\le R-2$: here $\hat x$ contributes through its $T\gamma^iS$ term, with slot function $[t^k]\,l\,t^{l+1}(1+t)^{-k}$ over the lead. This lies in $l\tau^l+U_x(l+1)$, by Lemma 3. So **$a$ sees only its value at infinity**, $l\tau^l$. The $S$-slot function $w_l$ of $S_l$ satisfies $\lim_kk\,w_l(k)=l\tau^l$ as well. Writing $[w]_\infty=\lim k\,w(k)$ and $\alpha=\sum_ka_k$, the equations are $\sum_{k'}b_{k'}w(k')=\alpha[w]_\infty$ for all $w\in U_S(R-1)$.
- $\Gamma_{4,2}$: $\sum_ka_kH(k)+\frac13\sum_{k'}b_{k'}k'=0$, where, by Lemma 2 and $v\cdot P^2v=-(Pv)^2$,

$$H=\tfrac14(k_1-1)(k_2-1)-\tfrac1{24}\sum_i(k_i-1)(k_i-2)=\tfrac{(D-2)(D-1)}{24}-\tfrac13\kappa^2,\qquad\kappa=k_1-\tfrac D2.$$

**Solving for $a$.** Let $I$ be the points of $[J_x+1,D-J_x-1]$. Set $a_k=0$ off $I$ and

$$a_k=\kappa^{\varepsilon}\,\frac{\prod_{p\le P_x}(k-p-\frac12)(D-k-p-\frac12)}{\prod_{i\in I,i\ne k}(k-i)}\ (k\in I),\qquad\varepsilon=1\ (h=3),\ 0\ (h=4).$$

This is symmetric. It kills $U_x(R-1)$: the sums are divided differences of polynomials of degree at most $|I|-2$. Expanding at infinity,

$$\alpha=(-1)^{P_x}\ne0,\qquad\sum_ka_k\kappa^2=\alpha\,g_x,\qquad g_x=\sum_{J_x<i<D/2}\big(\tfrac D2-i\big)^2-\sum_{p=1}^{P_x}\big(\tfrac D2-p-\tfrac12\big)^2.$$

**Solvability for $b$.** The rows on $b$ satisfy exactly one relation (Prop. 4), so there is one condition. The relation has the form

$$2\beta\kappa'+w(k')-w(K-k')=0\quad\text{at every }2\le k'\le K-2,\qquad\kappa'=k'-\tfrac K2,\ w\in U_S(R-1).$$

Here $\beta\ne0$, since otherwise it would be a relation in $SS{:}35_s$, which has none for $h<5$. By the proof of Prop. 4, the part without the $\delta_{k',j}$ is

$$G=2\beta\kappa'\,\frac{\prod_{J_S<i<K/2}(\kappa'^2-(\frac K2-i)^2)}{\prod_{p\le P_S}(\kappa'^2-(\frac K2-p-\frac12)^2)}.$$

The $\delta$ terms do not contribute to $[w]_\infty$, so expanding $G$ at infinity gives $[w]_\infty=\beta g_S$ with $g_S=\sum_{p\le P_S}(\frac K2-p-\frac12)^2-\sum_{J_S<i<K/2}(\frac K2-i)^2$. Pairing $b$ with the relation gives the condition $\sum_ka_kH=\frac13\alpha g_S$, that is

$$\boxed{\,g_x+g_S=\tfrac18(D-1)(D-2)\,}$$

**The identity holds.** With $K=D+1$ the terms of $g_S$ are $(\frac D2-p)^2$ and $(\frac{D+1}2-i)^2$. Because $P_S=J_x$ and $P_x=J_S-1$, the poles of one sector continue the zeros of the other:

$$g_x+g_S=\sum_{1\le j<D/2}\big(\tfrac D2-j\big)^2-\sum_{2\le j<(D+1)/2}\big(\tfrac{D+1}2-j\big)^2=\frac14\sum_{i=0}^{D-2}(-1)^i(D-2-i)^2=\frac{(D-2)(D-1)}8.\qquad\square$$

So the multiplicity is 1 at $h=3,4$. This proves the theorem at $p=2$ for $N\ge3$.

## 7. The remaining cases

- **$p=0$**: only $\phi^N$, at $D=0$.
- **$p=1$, $N\ge3$**: $E_1$ is $\hat x_D$ ($8_v$, $D\ge2$) or $\hat S_{D-1/2}$ ($8_s$). The only row is the lead, at level 1. So the multiplicity is 1 if $D\le N+1$ and 0 otherwise, which is $[k{=}1]-[k{=}2]$.
- **$N\le\frac52$, $p=1,2$.** Multiplication by $\phi$ embeds the highest-weight vectors of $(N;\lambda)$ at depth $D$ into those of $(N+1;\lambda)$ at the same $D$ and $p$ (`PROOF.md`, Prop. 3). By the case $N=3,\frac72$ the multiplicity vanishes for $D\ge11$ (integer $N$) or $D\ge\frac{23}2$ (half-integer $N$).
  - *Below that*: all 198 classes computed over $\mathbb Q$, equal to the formula (`results/p2_lowN.txt`).
  - *Above it*: the formula vanishes for $D$ up to 40 (532 classes, `results/p2_zero.txt`). From $D=2N+5$ on, hence from $D=10$ for every $N\le\frac52$, each of the three pole terms is a linear function of $D$ plus a function of period 2 (the last one to settle is $f=8$ in the $k=3$ term). So the formula vanishes for all larger $D$. $\blacksquare$

*Remark.* Lemma 1 holds for every $N\ge0$, and so do the disjointness conditions of Prop. 4 when $R\ge3$. So this computation could probably be replaced by a short treatment of $R\le2$. I have not written that out.

## 8. Checks

| check | result | script |
|---|---|---|
| Lemma 2 | for every $k$, as identities of rational functions | `p2_theorem.py 2` |
| Lemma 3, exact | holds for $k\le33$ and levels up to 12 | `p2_theorem.py 1` |
| Prop. 4: relation counts, all 8 sectors, $N\le10.5$, $h\le12.5$ | 1030 cases, 0 wrong | `p2_theorem.py 3` |
| both identities, $R=3,\dots,59$ | hold | `p2_theorem.py 4` |
| singlet multiplicity from the exact rows with mixing, $N=3,\dots,11$, $h=1,\dots,7$ | $2,2,1,1,0,0,0$ for every $N$ | `p2_theorem.py 5` |
| $(\dim E_1,\#\text{rows},\#\text{relations})$ against the pole terms, $N=3,\dots,6$, $h\le9$, $D\le20$ | 194 cases, 0 wrong | `p2_theorem.py 6` |
| module (mod $p$) against the formula, $N=3,3.5$ ($h\le7$) and $4,4.5$ ($h\le5$), all types, $p=1,2$ | 96 classes, 0 mismatches | `p2_module_check.py high` |
| explicit invariant of §6 against the module's kernel vector, coefficient by coefficient, $(N,h)=(2,3),(3,3),(3,4),(4,3)$ | equal up to scale; $SS$/$xx$ constant $=c$ each time | `p2_pointwise.py` |

*Control.* Dropping or doubling the $f_2$ term of Lemma 2 makes the singlet at $h=3,4$ disappear ($N=3,4,5$; `p2_theorem.py 7`), so the $T^4$ coefficient is tested.

All module checks are for dominant weights only; the scripts skip the others.

*The referee's own checks* (`review/scripts_p2/`, rows written independently, second prime for the module):

| check | result |
|---|---|
| rows against a separate count of the pole terms, $N\le10$, $D\le2N+15$ | 1562 dominant classes, 0 differences |
| rows without a lead lie in the span of the listed rows (Lemma 1), $N\le8$ | 7972 rows, 0 exceptions |
| module at new classes: $N\le\frac52$ up to $D=16.5$; $N=3$–$5.5$, mostly $h<1$; nine single classes at $N=5,5.5,6$ | 203 + 210 + 9 classes, 0 differences |
| every module kernel vector in 14 singlet blocks against every exact row | all rows vanish |

The module data on both sides come from the same builder, `kappa_module.py`.

## 9. What this suggests for $p\ge3$ [argument]

- With $d$ slots, relations are again rational functions on $\sum k_i=K$ with poles at half-integers, prescribed zeros and bounded growth. Prop. 4 says the freedom is a polynomial $q$. At $p=2$ its coefficients count $\mathbb C[\,\cdot\,,\cdot\,]$ with generators of weight $q$ and $q^2$, which are the two normal directions of $Y_3$, and the growth allowed at infinity counts $\Lambda^\bullet(8_c)$.
- The mixing only sees the value at infinity. This made §6 a one-line condition, and Lemma 3 holds in every slot, so the same simplification should be available for $p\ge3$.
- The interleaving $P_S=J_x$, $P_x=J_S-1$ is what makes both identities work. It relates $x$ slots to $S$ slots, so it looks like the place where supersymmetry enters.
- *Not done*: any case with $p\ge3$. The first is $8_v$, $p=3$, $h=4$.
