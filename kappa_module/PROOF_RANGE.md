# Exactness for $n\le3N+3$ (2026-12-22)

> **Theorem.** For every $n$ and every dominant $(N;\lambda)$ with $n\le3N+3$, the multiplicity of $(N;\lambda)$ in the genuine Spin(10)-module $\mathcal H_n$ equals $A_n(N;\lambda)$. In particular $A_n(N;\lambda)\ge0$ there.

**Status: complete argument. Reviewed once by an independent referee agent** ([`review/REVIEW_RANGE.md`](review/REVIEW_RANGE.md): correct after listed repairs). The repairs are made below; the repaired text has not been refereed again, and no human expert has checked it. It uses Lemmas 0, 1, 1′ and Prop. 2 of `PROOF.md`. For $N\le\frac52$ the upper bound (§2) is replaced by a finite computation in exact rational arithmetic.

**What it does not do.** The edge classes have $N=0,\frac12$, so they are covered only for $n\le4$. The hard part of the positivity problem is untouched.

**Overlap with earlier work.** `../uplift_structure/STATUS.md`, S18, already has an unconditional high-spin result for the SO(9) spectrum (monotonicity for $\nu_1\ge(n-1)/3$). So positivity at high spin is not a new kind of statement. What is new is that the multiplicities are those of an explicit module. I have not worked out whether either result implies the other.

## 0. Set-up

Fix $\lambda$ and put $D=n-1-N$. In the pole sum the $k$-th term starts at $n-1=N+(k-1)(N+1)+\lfloor k/2\rfloor$, so for $n\le3N+3$, i.e. $D\le2N+2$, only $k=1,2$ contribute. Let $\rho:E_1\to E_2$ send an $\mathfrak n^+$-invariant function on $\{\phi\ne0\}$ to its polar part along $\phi=0$, near $z=x_2^+\ne0$. The divisor $\{\phi=0\}$ is irreducible: over $x_1\ne0$ it is a bundle over a hyperplane section of the null cone, and $\{x_1=0\}$ has codimension 8. The set $\{\phi=z=0\}$ has codimension 2, and the arc space is normal. So a function regular near $z\ne0$ is regular everywhere, and $\ker\rho=\mathcal H^{\mathfrak n^+}$, the highest-weight vectors for the SO(2) direction. The theorem says: $\mathrm{rank}\,\rho$ is the $k=2$ term.

**Slices.** On $\phi\ne0$: $x^+=\phi s$, $T=0$, $x_{\perp1}=0$. Functions are polynomials in $\hat x_k$ ($k\ge2$) and $\hat S_k$ ($k\ge1$). Near $z\ne0$: $x^+=\phi t+zt^2$, $T=T_1t$, $x_{\perp2}=0$. Coordinates are $\phi,z,\ x_1$ with $x_1^2=O(\phi^2)$, $y_m=x_{\perp m}$ ($m\ge3$), $S_l$ ($l\ge1$), $T\in8_c$.

*Caution: $x_1$ is not null.* The free null coordinate is $v=x_\perp(\tau)/\tau=x_1+\sum_my_m\tau^{m-1}$ with $\tau=-\phi/z$, because $x^-$ regular forces $x_\perp(\tau)^2=0$. Where the text below treats the lead as null (Lemma B, §5 item 2), the error is a sum of products with a lead, for example $x_1^2T=-2\sum_m(v\cdot y_m)\tau^{m-1}T+\dots$. Every functional used in §5 kills every product with a lead, the lead–lead product included (Lemmas I, I⁺), so nothing in the range changes. Beyond the range it does matter: see [`K3.md`](K3.md) §4 and `review/REVIEW_K3.md`, F1, F8.

(The second slice exists only as a power series in $\phi$. That suffices, since pole orders can be read in the completion.)

$x$ has worldsheet weight one and $S$ weight zero, so $s=t+\frac{z}{2\phi}t^2$. An element of $E_1$ expands as $\phi^N\sum_a(z/\phi)^aF_a$, polar when $a\ge N+1$. The *level* is $r=D-a$: $x_1$ has level 1, $y_m$ level $m$, $S_l$ level $l+1$, and $T$ level 0, each made neutral with powers of $z$. So polar levels satisfy $r\le D-N-1$, and **in the range $r\le D/2$**.

## 1. The residual symmetry on the stratum $\phi=0$

What is left of $\kappa$ is its zero mode. At leading order in $\phi$ it acts by $D_w$ with $w=\slashed x_1\kappa\in8_c$, where for any $w\in8_c$

$$D_wT=w,\qquad D_wz=-2c\,w\cdot T,\qquad D_wS_{m-1}=\slashed y_mw/z,$$

$$D_wy_m^i=-c\big[(m-1)\,w\gamma^iS_{m-1}+(\slashed y_mw)\gamma^iT/z\big].$$

For $S_1$: restoring $x_{\perp2}=0$ takes an $\mathfrak n^+$ translation, which shifts $S$ by $\slashed aT$, so $D_wS_1=c\,(w\gamma^iS_1)\gamma^iT/z$.

**Lemma A.** $\{D_a,D_b\}=2\delta_{ab}Z$, and at $T=0$: $Z=-2c\,\big[\partial_z+\tfrac1{2z}\big(\sum m\,N_{y_m}+\sum l\,N_{S_l}\big)\big]$. *Proof*: triality Fierz identity. Checked exactly on all generators, $S_1$ included, for $m=3,4,7$ (`d_algebra_check.py`). $Z$ restricts to $T=0$ because $ZT_a=D_a(D_aT_a)=0$.

## 2. Upper bound: rank $\rho$ is at most the $k=2$ term ($N\ge3$)

$\phi$ is invariant under $\kappa$, the diffeomorphisms and $\mathfrak n^+$. So the leading polar coefficient of an element of $E_2$ is an invariant function on the stratum: it lies in $K=\bigcap_{w\in\mathrm{im}\slashed x_1}\ker D_w$.

1. By Lemma A, $f\mapsto(D_{a_1}\cdots D_{a_j}f)|_{T=0}$ identifies functions of $T$ with a module coinduced from $\langle Z\rangle$. It depends only on $Z$ at $T=0$. This replaces the unjustified step (L) of `PROOF.md` for $k=2$.
2. $Z$ lowers the power of $z$ by one, with coefficient proportional to $P+\frac12(\text{modes})$. The $z$-power at lowest $T$-degree is at least $N+1$ (even $T$-degree) or $N+\frac12$ (odd). At most four consecutive values occur, so for $N\ge3$ none is zero and $Z$ can be scaled to 1.
3. Then $\Lambda(T)=\mathbb S\otimes\mathbb S^*$ with $\mathbb S=8_v+8_s$, and $D_w$ acts on $\mathbb S$. By Lemma 5 with $k=2$, $K\cong\mathbb S^*\otimes\Psi\,\mathbb C[Q_8]\otimes\mathrm{Sym}(y)\otimes\Lambda(S)$, where $\Psi=x_1\in8_v$. Its character, summed over pole orders, is the $k=2$ term.

For $N\le\frac52$, $n\le3N+3$: all 439 classes computed over $\mathbb Q$, equal to $A_n$ (`low_N_exact.py`).

**Families.** (Proof of the list: [`PROOF_P2.md`](PROOF_P2.md), Lemma 1.) By $T$-degree $f$ and $x_1$-degree $b$, $K$ consists of Spin(8)-irreducible families $\Gamma_{f,b}$ times polynomials in $y$ and $S'=S-\slashed yT/z$: $f=0,1$ with $b\ge1$, and $f=2,3,4$ with $b\ge2$. Here $\Gamma_{f,b}$ is spanned by $x_1^{b-f}(\slashed x_1T)^f$ when $b\ge f$. The exceptions are

$$\Gamma_{3,2}=8_c,\qquad\Gamma_{4,2}=1,\qquad\Gamma_{4,3}=8_v.$$

These three, times polynomials in $y$ and $S'$, are what the split model $c=0$ misses inside the range. (The excess is usually 1, but it is 2 at $n=12$, $N=3$, $\lambda=(1,0,0,0)$.)

## 3. One-variable functions

Rescale so that $s=t+t^2$. A monomial of $E_1$ has $d$ slots, of type $x$ (mode $k\ge2$) or $S$ (mode $k'=k+1\ge2$). Let $e$ be the number of $S$ slots and $K=\sum k_i=D+\frac e2$. In each slot, divide by the coefficient of the *lead* ($x_1$, or $\slashed x_1T$). Let

$$V_M=\mathrm{span}\{1,\ e_p=\tfrac1{k-p-1/2}\ (3\le2p+1\le M),\ \delta_{k,j}\ (4\le2j\le M)\}.$$

**Lemma B.** To lowest order in $\theta$: in an $x$ slot, $y_m$ has coefficient in $V_m$. In an $S$ slot, $S'_l$ has coefficient in $V_{l+2}$. The leftover $\slashed y_mT$ has coefficient in $V_m$, which is spanned by strictly lower levels. At the next order in $\theta$, level-$r$ variables have coefficients in the same spaces plus $\mathbb C\,k$. The leads become

$$x_1^i+\tfrac c2(k-1)\,T\gamma^i\slashed x_1T,\qquad \slashed x_1T+\tfrac c6(k'-2)\,\gamma^iT\,(T\gamma^i\slashed x_1T).$$

*Proof.* $t^m=E(s)+(1+2t)O(s)$ with $\deg E\le\frac m2$, $\deg O\le\frac{m-1}2$. Then use $[s^k]\sqrt{1+4s}\propto$ Catalan numbers, and for the next order $t^{m+1}/(1+2t)$, which brings in $(1+4s)^{-1/2}$. Checked in `function_class_check.py`. $\square$

So a basis of slot functions is: $1$ (level 1); $e_p$ (level $2p+1$ in $x$ slots, $2p$ in $S$ slots); $\delta_j$ (level $2j$, resp. $2j-1$). There is at most one per level. For a product $g$, let $r(g)$ be the total level and $B(g)$ the set of slots carrying $1$.

## 4. Independence

Let $\Delta_K=\{k\in\mathbb Z^d:k_i\ge2,\sum k_i=K\}$.

**Lemma I.** The products $g$ with $B(g)\ne\emptyset$ and $2r(g)+\frac e2\le K$ are linearly independent on $\Delta_K$.

**Lemma I⁺.** If also $K\ge2r(g)+1$, they stay independent after adding the functions $(k_i-k_{i'})g$, $i,i'\in B(g)$.

*Proof of I.* Induct on $d$. Fix $k_d=\kappa$ and use independence on $\Delta_{K-\kappa}$.

- **Reduction.** A product $g''$ of $d-1$ slots with no $1$ satisfies $(\kappa_*-\kappa)\,g''=\sum_ig''(e_{p_i}\to1)$ on $\Delta_{K-\kappa}$, with $\kappa_*=K-\frac12(r(g'')+e'')$. If it contains only $\delta$'s it lives at the single value $\kappa=\kappa_*$. Dividing by $\kappa_*-\kappa$ is safe. With one $e_p$, $\kappa_*$ is a half-integer. With two or more, every $g''(e_{p_i}\to1)$ has level $\le\omega$ (next item), so $\omega\ge\frac12r(g'')+1$, and $\kappa_*$ exceeds $K-2\omega-\frac12e''$, the largest $\kappa$ used, by at least $\frac12r(g'')+2$.
- **Stage.** Let $\omega$ be the largest level among the $(d-1)$-slot products $h$ with $B(h)\neq\emptyset$ that still occur, either directly or through the reduction. Let $V$ be the largest level still allowed in slot $d$ next to $h$. The induction hypothesis holds for $2\le\kappa\le2V$ at least, which is $2V-1$ points. So the coefficient of $h$ vanishes there. That coefficient is a combination of slot functions of level $\le V$ and of poles $1/(\kappa_*-\kappa)$, the latter only if $h$ has a single $1$.
- **Count.** There are at most $V-1$ poles and $\delta$'s from slot $d$ ($V-2$ for an $x$ slot, $V\ge2$), and at most $\lfloor V/2\rfloor$ poles from the reduction. All poles are distinct. The number of usable zeros exceeds the degree of the numerator by at least $\lceil V/2\rceil\ge1$. So every coefficient vanishes. Go down in $\omega$.
- **All-$\delta$ products** can interfere only at $\kappa_*$ in range. For $d\ge3$ this excludes at most $\frac V2-\frac52$ points, which the margin absorbs. They are removed at the end by evaluating at their support.
- For $d=2$ the hypothesis on one slot holds for every $\kappa\le K-2$, and a direct count suffices. $\square$

*Proof of I⁺.* Now the coefficient of $h$ may contain $\alpha+\beta\kappa$, so the margin must be at least 2.

- **Base case $d=2$.** There are at most $2R-2$ functions, counting $k_1-k_2$, on $K-3\ge2R-2$ points, with distinct poles and $\delta$'s. A direct count suffices. From here on $d\ge3$.
- **Normal form.** On $\Delta_{K-\kappa}$, $\sum_{B(h)}k_i$ acts on $h$ as a constant plus lower levels. For each $h$ fix $i_0\in B(h)$, $i_0\ne d$, and eliminate $k_{i_0}$ from the coefficients of all $h\otimes g_d$. The coefficients of $k_ih$, $i\ne i_0$, contain only slot functions, so the same count removes them.
- **Hypothesis at the smaller size.** $K-\kappa\ge2r(h)+1$ holds for all $\kappa\le2V$. It is automatic if an $S$ slot remains; otherwise $e\le1$ and $K\ge2R+1$.
- **Top level first.** Let $R$ be the largest allowed level, $r(g)=R$, $|B(g)|\ge2$. Setting $k_i=2$ for each $i\in B(g)$ shows that the affine coefficient of $g$ is a multiple of $k_i-2$ modulo $\sum_Bk_i=C_g$, for every $i\in B$. That forces it to vanish if $|B|\ge3$. If $|B|=2$ it vanishes unless $C_g=4$, which the hypothesis excludes.
- **Then** products with $|B|\ge2$ have level $\le R-1$, so $V\ge2$ at every stage, whichever slot is peeled. Peel an $x$ slot if there is one: the margin is $\ge V+1-\lfloor V/2\rfloor\ge2$. If all slots are $S$, the margin is $\ge V$ when $|B(h)|\ge2$, and $\lceil V/2\rceil\ge2$ when $|B(h)|=1$, $V\ge3$.
- **Last case**: all slots $S$, $|B(h)|=1$, $V=2$. The coefficient is $\alpha+\beta k+y\,e_1(k)+y'e_1(C-k)$. Peeling either of the two slots gives zeros at $k=2,3,4$ and $k=C-2,C-3,C-4$, with $C\ge10.5$ for $d\ge3$. Six distinct zeros against degree 3. Peeling the second slot needs the $V=1$ stage to have been run for that slot too; it can be, since that stage uses only $\kappa=2$ and constant coefficients. $\square$

Checked by exact ranks for $d\le6$, $K\le17$–$20$ (`slot_lemma_check.py`): Lemma I in all 260 cases. The larger set of Lemma I⁺ is independent in every tested case except $e=0$, $K=2d$, which its hypothesis excludes.

## 5. Lower bound: rank $\rho$ is at least the $k=2$ term

Filter by $\theta$-number ($\#S+\#T$); $\rho=\rho_0+\rho_1+\cdots$ with $\rho_1$ raising it by 2. The bound $r\le D/2$ on polar levels is exactly the hypothesis $2r+\frac e2\le K$.

1. **Families with $b\ge\max(1,f)$.** Lemma I gives dual tensors $F_g$. Each one picks out a single product $g$ and kills every other product that has a lead, at every polar level. A product with no lead reduces to products $g''(e_{p_i}\to1)$ of strictly lower level, so $F_g$ can be nonzero on it only if its level is higher than $r(g)$. (If it consists of $\delta$'s only, it would need $K=\frac12(r+e)$, which $K\ge2r+\frac e2$ rules out, so it vanishes.) That does not affect the leading term. Hence $\rho_0(F_g)$ has leading term (leads)$\,\times\,$(chosen $y,S'$ modes), and these span the families with $b\ge\max(1,f)$.
2. **The three missing families.** Contract two or three lead slots: $\hat x\hat S\to8_c$, $\hat S\hat S\to1$, $\hat x\hat S\hat S\to8_v$. The leads then cancel, up to products with a lead (§0, caution), which $F$ kills. Lemma I⁺ (here $e\ge1$, so its hypothesis holds) gives $F$ that kills every product with a lead, hence all of $\rho_0$, but has $F[(k_i-k_{i'})g]\ne0$ for one chosen $g$. By Lemma B, $\rho_1(F)$ starts with $\sum_iF[k_ig]\,I_i$, where $I_i$ is the $k$-linear correction inserted in slot $i$ and $\sum_iF[k_ig]=0$. Corrections in the other slots only enter at higher level. The sum is nonzero because the $I_i$ are not all equal (`missing_families_check.py`, exact, one random null $x_1$):

| target | relation |
|---|---|
| $8_c$, $b=2$ | $I_1=-3I_2$ |
| $1$, $b=2$ | $I_1=-I_2$ |
| $8_v$, $b=3$ | $I_1=-6I_2,\ I_3=I_2$ |

3. **Together.** Order by $\theta$-number, then by level. At each step the leading terms from 1 and 2 lie in different families, so all are independent. They exhaust $K$ at every polar level. With §2, $\mathrm{rank}\,\rho$ equals the $k=2$ term. $\blacksquare$

## 6. Test of the statement itself

`range_H.py` (module, mod $p$) against `range_target.py` (two-term formula), compared in `verify_range.py`: all classes with $D=7.5,8,8.5,9$ and $\frac D2-1\le N\le D-2$, levels $n=12$–$17$. 238 nonzero classes, 211 of them with $n>12$; **0 mismatches**. Classes with $N\ge D-1$ are also in the range, but the $k=2$ term is absent there and they were not run. The referee ran two more cases, both at $n=15$: $D=9.5,N=4.5$ and $D=10,N=4$ (19 and 23 nonzero classes, 0 mismatches).

(A first run showed mismatches. They came from the new target script pairing integer $N$ with spinor $\lambda$, which are not Spin(10) weights. The filter was added; the module data were not changed.)

## 7. Beyond the range

For $n>3N+3$ the stratum $k=3$ enters and $\rho$ need not be onto; one needs exactness at $E_2$. What carries over:
- Lemma A should generalise: the residual operators on $Y_k$ are $D_w$ with $w\in W_x$, and coinduction should remove gap (L) for all $k$. Not checked.
- The slot functions become those of $x^+$ with $k$ colliding zeros.
- Independence fails beyond $r\le D/2$, and it must: the relations should be the image of $E_2\to E_3$.
