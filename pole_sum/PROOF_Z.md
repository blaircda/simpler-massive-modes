# The Regge-limit identity (Z)

2026-11-26. Continues [`PROOF_A_B.md`](PROOF_A_B.md) §4.3, where (Z) was stated and checked to grade 22.

## 0. Summary

- **Theorem Z:** (Z) holds for every SO(8)$'$ class. The Regge limit of the conjectured uplift is exactly $Z_8$.
  - The classes with $l_2\ge\tfrac12$ were proved 2026-11-26 (§6).
  - The singlet line ($l_2=0$) was completed 2026-11-27 (§7).
- **The singlet line** is a conditionally convergent double series. Proposition 7.1 evaluates the difference between the two orders of summation exactly. This is the "Abel step" of the first version, now written out as a partial-sum argument with explicit bounds (Lemma 7.0, Corollary 7.0). The result is equivalent to the $q$-series identity ($\Sigma_Z$) (§7.2).
- **($\Sigma_Z$) is proved (§7.3).** It is the $\prod y=1$ case of the family ($S_r$), $r\le4$ (Theorem 7.3). The proof is elementary:
  - the functional $\Lambda$ satisfies a reflection and a $q$-shift relation (Lemma 7.2);
  - applied to $F_r$, these give the annihilator (Ann$_r$) in two lines;
  - (Ann$_r$) gives a first-order $q$-difference equation in $y_1$, whose solution is unique.
  - $r=4$ is exactly the last case in which the argument closes.
- Consequence: with `PROOF_A_B.md` §4.5 (the tail identity ($\Pi'_j$), proved by the same residue cancellation), **the restriction identity of Conjecture C is proved** (`PROOF_A_B.md` §4.6).

The proof runs the contour argument of Theorem A again, now in the fugacity $x$ of $l_2$. The poles are matched by a finite antisymmetry (Lemma Z3).

## 1. Restatement

Put $\widehat{\mathcal S}_k=\mathcal S_k/(1-q^{k-1})$. This is well defined for every $k\ge1$, since $\mathcal S_k$ contains the factor $1-q^{k-1}$. Explicitly,

$$\widehat{\mathcal S}_k=q^{e_k}\,\frac{1-q^k}{1-q}\prod_{j\ge1,\ j\ne k}\frac1{\det_{8_v}(1-q^jg)}\;\Phi_k .$$

For $k=1$ this is exactly $Z_8=q\prod_{j\ge2}\det_{8_v}(1-q^jg)^{-1}\prod_{i\ge1}\det_{8_s}(1+q^{i+1/2}g)$. So (Z) reads, class by class:

$$\sum_{k\ge1}(-1)^k\,q^{(k-1)l_2}\,\widehat{\mathcal S}_k(\lambda_8)=-\,\delta_{\lambda_8,0}\,\frac{q}{1-q}.\qquad(\mathrm Z)$$

## 2. Setup

Restrict SO(8)$'$ to SO(2)$_x\times$SO(6), where $x$ is the fugacity of the first coordinate (the one carrying $l_2$) and $v=x^{1/2}$. The SO(6) spinor $4$ has weights $y$, with $\prod y=1$, and $\bar4$ has weights $y^{-1}$. Then

$$8_v=x+x^{-1}+6,\qquad 8_s=v\,4+v^{-1}\bar4,\qquad 8_c=v\,\bar4+v^{-1}4,$$

matching `sk_fast.py`.

Let $K_8(\chi)=\det_6(1-x^{-1}g)\,\chi$. For an SO(8) character $\chi$ and a dominant class $(l,\nu)$ ($l\ge\nu_1$), the multiplicity is $[x^l\chi_\nu]K_8(\chi)$: this is parabolic BGG, as in S15. Weighting multiplicities by $q^{(k-1)l}$ is the same as rescaling $x\to q^{k-1}x$. So define

$$T_k(x)=(-1)^k\det{}_6\big(1-q^{1-k}x^{-1}g\big)\,\widehat{\mathcal S}_k(q^{k-1}x).$$

Its Laurent coefficients in the annulus $A_k=\{|q|^{2-k}<|x|<|q|^{-k}\}$ (the image of the annulus of $\mathcal S_k$) are $(-1)^kq^{(k-1)l}[x^l]K_8(\widehat{\mathcal S}_k)$. Note that $T_1=-K_8(Z_8)$. So (Z) is equivalent to:

$$D(l,\nu):=\sum_{k\ge1}[x^l\chi_\nu]_{A_k}T_k=-\delta_{l,0}\delta_{\nu,0}\frac q{1-q}\qquad\text{for dominant }(l,\nu).$$

## 3. Lemma Z1: undoing the spectral flow

**Lemma Z1.** For $k\ge1$, $\ T_k(x)=-Z_8(x)\,W_k(x)$, with

$$W_k(x)=\frac{1-q^k}{1-q}\,\frac{\det_6(1-q^kg)\,\det_6(1-q^{1-k}x^{-1}g)}{\det_6(1-qg)}\,\frac{(1-q^{k-1}x)(1-q^{2k-1}x)}{(1-x)(1-qx)}\,\frac{G_k(v)}{H_k(v)},$$

$$G_k(v)=\prod_{i=0}^{k-2}\prod_{y}\big(1+q^{i+1/2}v\,y^{-1}\big),\qquad H_k(v)=\prod_{i=1}^{k-1}\prod_y\big(1+q^{i+1/2}v\,y\big).$$

In particular $W_1=\det_6(1-x^{-1}g)$. Equivalently, $\mathcal S_k(q^{k-1}x)=Z_8(x)R_k(x)$, with

$$R_k=(-1)^{k-1}\frac{(1-q^{k-1})(1-q^k)}{1-q}\frac{\det_6(1-q^kg)}{\det_6(1-qg)}\frac{(1-q^{k-1}x)(1-q^{2k-1}x)}{(1-x)(1-qx)}\frac{G_k}{H_k}.$$

*Proof.* Substitute $x\to q^{k-1}x$ (so $v\to q^{(k-1)/2}v$) in $\mathcal S_k$ and compare with $Z_8$ factor by factor.
- *$x$-bosons.* Compared with $Z_8$, the rescaled bosons lack $1-q^mx$ for $2\le m\le k-1$ and for $m=2k-1$. They have the extra factors $(1-q^{-i}/x)^{-1}=-q^ix/(1-q^ix)$ for $0\le i\le k-2$. Net factor:

  $$(-1)^{k-1}q^{(k-1)(k-2)/2}x^{k-1}\,\frac{(1-q^{k-1}x)(1-q^{2k-1}x)}{(1-x)(1-qx)}.$$

- *SO(6) bosons.* Net factor $\det_6(1-q^kg)/\det_6(1-qg)$.
- *High fermions.* $\prod_{i\ge1}\det_{8_s}(1+q^{k/2+i}g)$ becomes $\prod_{i\ge1}\prod_y(1+q^{k-1/2+i}vy)(1+q^{i+1/2}v^{-1}y^{-1})$. This is $Z_8$'s fermion product divided by $H_k$.
- *Low fermions and ground states.* Write $M=\lceil k/2\rceil-1$. Each low factor $\det_{8_c}(1+q^{k/2-m}g)$ becomes $q^{2-4m}v^{-4}\prod_y(1+q^{k-m-1/2}vy^{-1})(1+q^{m-1/2}vy^{-1})$. For even $k$, the ground states $8_v+8_s$ become $q^{1-k}x^{-1}\prod_y(1+q^{(k-1)/2}vy^{-1})$. Together the exponents fill $\{\tfrac12,\tfrac32,\dots,k-\tfrac32\}$ exactly once. So this part is

  $$q^{-2M^2}x^{-2M}\,[q^{1-k}x^{-1}]_{k\ \mathrm{even}}\;G_k(v),$$

  and the power of $x$ is $x^{-(k-1)}$ in both parities, which cancels the bosons' $x^{k-1}$.
- *Powers of $q$.* $e_k+\frac{(k-1)(k-2)}2-2M^2-[k-1]_{k\ \mathrm{even}}-1=0$ for both parities.
- *$T_k$.* Multiply by $(-1)^k\det_6(1-q^{1-k}x^{-1}g)/(1-q^{k-1})$. $\square$

So in the variable $x$ the poles $k\ge2$ are $Z_8$ times explicit rational functions. The factors $1-q^{k-1}x$ and $1-q^{2k-1}x$ are what is left of the spectral flow. (Checked numerically: `z_proof_check.py` (a).)

## 4. Lemma Z2: pole expansions

Let $\zeta_m=[(1-q^mx)Z_8(x)]_{x=q^{-m}}$ ($m\ge2$), and let $\pi_{2l}$ be the projection onto the SO(6) conjugation class matching $2l$.

**Lemma Z2.** For every $k\ge1$ and every $l\in\tfrac12\mathbb Z$ with $l>-\tfrac12$:

$$[x^l]_{A_k}T_k=-\sum_{m\ge k}q^{ml}\,\pi_{2l}\big(\zeta_m\,W_k(q^{-m})\big).$$

The residue at $v=-q^{-m/2}$ is folded in by $\pi_{2l}$, exactly as in Theorem A, step 7.

*Proof.* As for Theorem A (`PROOF_A_B.md` §2.1). Fix $0<|q|<1$ and $g$ on the torus.
1. *Growth of $Z_8$.* Write

   $$Z_8=q\,\prod_{m\ge2}\frac1{\det_6(1-q^mg)}\cdot\frac{(1-x)(1-qx)(1-q/x)}{\prod_y(1+q^{-1/2}v^{-1}y^{-1})(1+q^{1/2}v^{-1}y^{-1})}\cdot\Theta'(v),\qquad \Theta'(v)=\frac{\prod_y\vartheta(-q^{3/2}vy)}{\vartheta(x)}.$$

   From $\vartheta(q^{-1}\zeta)=-q^{-1}\zeta\vartheta(\zeta)$ one gets $\Theta'(q^{-1}v)=q^5\,\Theta'(v)$. Hence $|Z_8|\le C|x|^{-1/2}$ on the circles $|v|=|q|^{-n-1/4}$.
2. *Growth of $T_k$.* $\mathcal S_k(x)=Z_8(q^{1-k}x)R_k(q^{1-k}x)$, and $R_k$ is bounded at infinity. So the integral of $x^{-l-1}K_8(\mathcal S_k)$ over large circles tends to 0 for $l>-\tfrac12$.
3. *Poles.* The poles of $K_8(\mathcal S_k)$ outside $|x|=1$ are the boson poles $x=q^{-j}$, $j\ge1$, $j\ne k$, all simple. In the variable of $T_k$ these are $x=q^{-m}$, $m=j+k-1\ge k$, $m\ne2k-1$.
4. *Residues.* At these points $W_k$ is regular: the zeros of $H_k$ are cancelled by $Z_8$'s fermions and lie elsewhere. So the normalized residue of $T_k=-Z_8W_k$ at $q^{-m}$ is $-\zeta_mW_k(q^{-m})$. At $m=2k-1$ the factor $1-q^{2k-1}x$ of $W_k$ vanishes, consistent with the missing pole.
5. *From numbers to formal series.* The passage to formal series is as in Theorem A, step 8. $\square$

## 5. Lemma Z3: the residues cancel

**Lemma Z3.** For $m\ge2$, at $x=q^{-m}$ and either root $v=\pm q^{-m/2}$:

$$W_{m+1-k}(q^{-m})=-W_k(q^{-m})\quad(1\le k\le m),\qquad W_{m+1}(q^{-m})=0.$$

Hence $\sum_{k=1}^{m}W_k(q^{-m})=0$. For odd $m$ the middle term, $k=\frac{m+1}2$, vanishes by the factor $1-q^{2k-1-m}$.

*Proof.* $W_{m+1}(q^{-m})$ contains $1-q^{k-1-m}=0$. The sign $\epsilon$ of $v$ can be absorbed into $y\to\epsilon y$, which leaves every $\det_6$ unchanged ($6=\Lambda^24$), so take $v=q^{-m/2}$. Put $k'=m+1-k$. The factor $\det_6(1-q^kg)\det_6(1-q^{m+1-k}g)$ is symmetric under $k\leftrightarrow k'$. The scalar factors are:
- $(1-q^k)(1-q^{k-1-m})\ \to\ q^{m+1-2k}\times$ itself;
- $1-q^{2k-1-m}\ \to\ -q^{m+1-2k}\times$ itself.

Their product picks up $-q^{2(m+1-2k)}$. For the fermion ratio, write $t=q^{1/2}$, $f(n)=\prod_y(1+t^ny)$ and $\bar f(n)=\prod_y(1+t^ny^{-1})$, so that $\bar f(-n)=t^{-4n}f(n)$ and $f(-n)=t^{-4n}\bar f(n)$. At $v=q^{-m/2}$,

$$\frac{G_k}{H_k}=\frac{\prod_{n\in\{1-m,\,3-m,\dots,\,2k-3-m\}}\bar f(n)}{\prod_{n\in\{3-m,\dots,\,2k-1-m\}}f(n)} .$$

Reflecting $n\to-n$ in $G_{k'}/H_{k'}$ and combining the ranges gives

$$\frac{G_k/H_k}{G_{k'}/H_{k'}}=t^{8(m-k)}\,\frac{\prod_{n=1-m}^{m-3}\bar f(n)}{\prod_{n=3-m}^{m-1}f(n)}=t^{8(m-k)-4(m-1)}=q^{2(m+1-2k)} .$$

Here the middle step reflects once more and uses $\sum_{n=3-m}^{m-1}n=m-1$ (steps of 2). So $W_{k'}=-q^{2(m+1-2k)}\cdot q^{-2(m+1-2k)}\,W_k=-W_k$. $\square$

(Checked numerically for $m\le12$ and both roots: `z_proof_check.py` (b).)

## 6. Theorem Z

**Theorem Z.** (Z) holds for every class $\lambda_8$ with $l_2\ge\tfrac12$, i.e. for every class except the SO(8)$'$ singlet.

*Proof.* Let $a_{m,k}=\pi_{2l}(\zeta_mW_k(q^{-m}))$. By §2 and Lemma Z2,

$$D(l,\nu)=-\sum_{k\ge1}\sum_{m\ge k}q^{ml}\,[\chi_\nu]\,a_{m,k}.$$

*Estimates.* Each factor $1+q^{-c}u$ ($c>0$, $|u|=1$) equals $q^{-c}u(1+q^cu^{-1})$, and products of $1\pm|q|^c$ over half-integers $c\ge\tfrac12$ are bounded above and below. Counting powers of $q$ in the explicit products:
- $|\zeta_m|\le C|q|^{m/2}$;
- $|W_k(q^{-m})|\le C|q|^{1-\min(k,\,m+1-k)}$ (by Lemma Z3 it suffices to take $k\le\frac{m+1}2$).

So $|a_{m,k}|\le C'$ uniformly. These exponents match the numerics.

*Regrouping.* For $\mathrm{Re}\,l>0$ the double series converges absolutely, since $\sum_m m|q|^{m\,\mathrm{Re}\,l}<\infty$. So it may be summed over $k$ first at fixed $m$, and Lemma Z3 gives $D(l,\nu)=0$, for every SO(6) weight $\nu$. The identity holds for $q$ in a punctured disc, hence as formal series. Every class with $l_2\ge\tfrac12$ is a dominant $(l,\nu)$ with $l>0$. $\square$

**Remark (2026-12-02, verified, not part of the proof chain).** Theorem Z refines by the torus charge $Q^*=n_h-N_2$, where $n_h$ counts the high $8_s$ fermions and $N_2$ is the occupation of the $v\cdot\bar4$ family $G_k$ of Lemma Z1 (definitions in `torus_z1/NOTE.md` §1). With sector offsets $b_k=4(k-1)$, the $Q^*$-graded version of $H_{l_2}=0$ holds on 59/59 singular conditions to doubled grade 30, and the control $b_k=-4(k-1)$ fails all 59 (`torus_z1/qstar_check.py`). $Q^*$ is the unique charge of 145 tested whose adjacent-sector GKM congruences hold (36/36 pairs, $\delta=4$; `torus_z1/gkm_check.py`). Proof sketch: Lemma Z1 refines with fugacity $\tau_2^{N_2}$ and no extra monomial; reflecting a factor of $G_k$ cancels a factor of $H_{k'}$ iff $\tau_2=\tau_h^{-1}$; with no new $x$-poles the contour argument of §4–6 carries over, and the class statement follows by linearity of the $K_8$ projection. It does not bear on positivity: $Q^*$ fails one-degree concentration (85/109 conditions; *correction 2026-12-04: that was a $K_8$-proxy result; under the honest $E_1$ pairing condition $Q^*$ passes, `qstar_filter/review/MINI_REVIEW.md` §3*).

*The GKM congruence (proved 2026-12-04, audit follow-up; `AUDIT_0312.md` §3.5).* Take the refined $W_k$ of `torus_z1/NOTE.md` §1.1 at $\sigma=1$, with $\tau_h=\tau$ and $\tau_2=\tau^{-1}$. This is Lemma Z1's $W_k$ with $G_k\to G_k(\tau^{-1})$ and $H_k\to H_k(\tau)$. Then for every $m\ge2$, every $1\le k<k'=m+1-k$ and both roots $v=\pm q^{-m/2}$,

$$\frac{W_k(q^{-m})}{W_{k'}(q^{-m})}=-\tau^{4(k'-k)},\qquad\text{so}\qquad \tau^{4(k-1)}W_k(q^{-m})+\tau^{4(k'-1)}W_{k'}(q^{-m})=0 .$$

*Proof.*
- *The factors without $\tau$.* They are those of Lemma Z3, which give $W_k/W_{k'}=-q^{-2(k'-k)}$ on them ($k'-k=m+1-2k$).
- *The fermion ratio.* Write $v=\epsilon q^{-m/2}$; $\epsilon$ is absorbed by $y\to\epsilon y$, since $\prod_y\epsilon=1$. Then

  $$\frac{G_{k'}}{G_k}=\prod_{i=k-1}^{k'-2}\prod_y\big(1+\tau^{-1}q^{e_i}y^{-1}\big),\qquad e_i=i+\tfrac12-\tfrac m2 .$$

- *Reflection.* Write each factor as $1+\tau^{-1}q^{e_i}y^{-1}=\tau^{-1}q^{e_i}y^{-1}\big(1+\tau q^{-e_i}y\big)$. Here $-e_i=j+\tfrac12-\tfrac m2$ with $j=m-1-i$, and $i\mapsto j$ maps $[k-1,k'-2]$ onto $[k,k'-1]$, which is exactly the range of

  $$\frac{H_{k'}}{H_k}=\prod_{j=k}^{k'-1}\prod_y\big(1+\tau q^{\,j+1/2-m/2}y\big).$$

- *The prefactors.* Use $\prod_yy^{-1}=1$. There are $k'-k$ values of $i$, and $\sum_ie_i=-\tfrac{k'-k}2$. Hence

  $$\frac{G_{k'}}{G_k}=\tau^{-4(k'-k)}q^{-2(k'-k)}\,\frac{H_{k'}}{H_k},\qquad\text{i.e.}\qquad\frac{G_k/H_k}{G_{k'}/H_{k'}}=\tau^{4(k'-k)}q^{2(k'-k)}.$$

- *Conclusion.* Multiplying by the non-fermion ratio gives $-\tau^{4(k'-k)}$. $\square$

The same computation with general $(\tau_h,\tau_2)=(\tau^h,\tau^{a_2})$ at $\sigma=1$ reflects $G_{k'}/G_k$ onto $\prod(1+\tau_2^{-1}q^{\cdots}y)$. So the ratio is a monomial in $\tau$ exactly when $\tau_2=\tau_h^{-1}$, i.e. $a_2=-h$. Among the boson-free charges, $Q^*$ (up to scale) is therefore the only one; the scan in `gkm_check.py` also covered $\sigma\ne1$.

*What is proved and what is not.* The residue congruence is proved, and so is $b_k=4(k-1)$. The refined Lemma Z1 is derived by factor tracking in `torus_z1/NOTE.md` §1.1 and checked numerically. The class-level $Q^*$-refined Theorem Z (59/59) remains a **proof sketch**: the contour estimates of §4–6 have not been redone with $\tau$.

*Checks.* `../audit_followup/proofs/qstar_gkm_proof.py` (`results/qstar_gkm_proof.txt`):
- the index bookkeeping, symbolically in $(m,k)$;
- the full ratio in exact rational arithmetic for all 64 pairs with $m\le16$, 3 points, both roots: 384/384;
- the rational-function identity symbolically for $m\le8$.

Controls: $\tau_2=\tau$ is never a monomial (384/384), and the offsets $b_k=-4(k-1)$ never cancel (384/384).

## 7. The singlet line (proved 2026-11-27)

At $l=0$ the terms $a_{m,k}$ are bounded but do not decay. The region $k\approx m/2$ contributes $O(1)$ for every $m$, so the double series converges only conditionally.
- (Z) sums it over $m$ first at fixed $k$: that is what the coefficients of the separate $T_k$ are.
- Summing over $k$ first would give 0.
- The difference is the $\delta$ term.

§7.1 evaluates the difference exactly (this was "the Abel step", sketched in the first version of this note). §7.2 reduces the result to ($\Sigma_Z$), and §7.3 proves ($\Sigma_Z$).

Only $\nu=0$ occurs at $l=0$, since $(0,\nu)$ is dominant only for $\nu=0$. Below, $a_{m,k}=\pi_0(\zeta_mW_k(q^{-m}))$ is treated as a function on the SO(6) torus, and $\chi_0$ is projected out at the end. Write $s=m-2k$ and $b_{k,s}=a_{2k+s,k}$, defined for $k\ge1$, $s\ge-k$, $2k+s\ge2$.

### 7.0 Lemma 7.0 (closed form of the terms)

For $m\ge2$, $1\le k\le m$, $s=m-2k$, $\epsilon=\pm1$, at $v=\epsilon q^{-m/2}$:

$$\zeta_mW_k(q^{-m})=(-1)^{s+1}\frac{q^{(s^2+3s+4)/2}-q^{(s^2+s+2)/2}}{(1-q)\,(q;q)_{m-2}\,(q;q)_\infty\,(q^{m+2};q)_\infty\prod_{j\ge1}\det_6(1-q^jg)}\cdot\frac{(1-q^k)(1-q^{m+1-k})}{(1-q^m)(1-q^{m-1})}$$

$$\times\ \det{}_6(1-q^kg)\,\det{}_6(1-q^{m+1-k}g)\prod_{y\in4}\big(-\epsilon y\,q^{(1-s)/2};q\big)_\infty\,\big(-\epsilon y\,q^{(s+3)/2};q\big)_{k-1}\prod_{i\ge1}\big(1+\epsilon\,q^{i+(m+1)/2}y^{-1}\big).$$

*Proof.* Multiply the products for $\zeta_m$ (from $Z_8$) and $W_k$ (Lemma Z1) at $x=q^{-m}$, factor by factor.
- *$x$-bosons.* They give $(-1)^mq^{(m-2)(m-1)/2}/\big((q;q)_{m-2}(q;q)_\infty(q^{m+2};q)_\infty\big)$.
- *Fermions.* $Z_8$'s low fermions $\prod_{i\ge1}\prod_y(1+q^{i+1/2}vy)$ divided by $H_k$ leave $\prod_y(-\epsilon yq^{k+1/2-m/2};q)_\infty$, and $k+\tfrac12-\tfrac m2=\tfrac{1-s}2$.
- *$G_k$.* Its exponents are $e=i+\tfrac12-\tfrac m2$, $0\le i\le k-2$. Write $1+q^e\epsilon y^{-1}=q^e\epsilon y^{-1}(1+q^{-e}\epsilon y)$ and use $\prod_y\epsilon y^{-1}=1$. This gives $q^{4\sum e}=q^{-2(k-1)(k+s+1)}\prod_y(-\epsilon yq^{(s+3)/2};q)_{k-1}$.
- *Scalar factor of $W_k$.* Write $1-q^{-n}=-q^{-n}(1-q^n)$ in $(1-q^{k-1-m})$, $(1-q^{-m})$ and $(1-q^{1-m})$. This gives $-q^{k+m-2}(1-q^{-s-1})(1-q^{m+1-k})/\big((1-q^m)(1-q^{m-1})\big)$.
- *Powers of $q$.* $1+\tfrac{(m-2)(m-1)}2+(k+m-2)-2(k-1)(k+s+1)=\tfrac{s^2+3s+4}2$, for every $k$. Then $(1-q^{-s-1})\,q^{(s^2+3s+4)/2}$ is the stated difference.
- *Sign.* $(-1)^m\cdot(-1)=(-1)^{s+1}$. $\square$

(Checked against the products of `z_proof_check.py` to $4\times10^{-40}$: `abel_step_check.py` (1).)

**Corollary 7.0.** Fix a compact set $Q$ in $0<|q|<1$. There is a constant $C$ such that, for all $q\in Q$, $g$ on the torus, $k\ge1$ and $s\ge-k$:
- (i) $|b_{k,s}|\le C|q|^{|s|/2}$, and $b_{k,-1}=0$;
- (ii) for fixed $s$, $b_{k,s}\to\alpha_s$ as $k\to\infty$, uniformly on $Q\times$torus, where

$$\alpha_s=\frac{(-1)^{s+1}\big(q^{(s^2+3s+4)/2}-q^{(s^2+s+2)/2}\big)}{(1-q)\,(q;q)_\infty^2\prod_{j\ge1}\det_6(1-q^jg)}\ \pi_0\!\prod_y\big(-yq^{(1-s)/2};q\big)_\infty\big(-yq^{(3+s)/2};q\big)_\infty ;$$

- (iii) $\alpha_{-s-2}=-\alpha_s$ and $\alpha_{-1}=0$.

*Proof.*
- (ii): in Lemma 7.0 only the factors $(q;q)_{m-2}$, $(q^{m+2};q)_\infty$, the ratio $\frac{(1-q^k)(1-q^{m+1-k})}{(1-q^m)(1-q^{m-1})}$, the two $\det_6$, the finite product $(\cdot)_{k-1}$ and the last product depend on $k$ at fixed $s$. Each converges uniformly ($m+1-k=k+s+1$).
- (iii): this is Lemma Z3 in the limit. Also, $(1-q^{-s-1})$ vanishes at $s=-1$, and at $s=-1$ Lemma Z3 gives $b_{k,-1}=0$ exactly.
- (i), case $s\ge0$. Use $|1+q^eu|\le|q|^{\min(e,0)}(1+|q|^{|e|})$ for $|u|=1$; products of $1+|q|^{|e|}$ over distinct $|e|\in\frac12\mathbb Z_{>0}$ are bounded. The only unbounded factor is $\prod_y(-\epsilon yq^{(1-s)/2};q)_\infty$. Its negative exponents $e\in\frac{1-s}2+\mathbb N$, $e<0$, contribute $|q|^{4\sum e}=|q|^{-s^2/2}$ ($s$ even) or $|q|^{-(s^2-1)/2}$ ($s$ odd). Against the prefactor $|q|^{(s^2+s+2)/2}$ (the smaller of the two powers) this leaves $|q|^{1+s/2}$ or $|q|^{3/2+s/2}$. The other factors are bounded above uniformly; the denominators are bounded below by $(|q|;|q|)_\infty^3(1-|q|)^3\prod_j(1-|q|^j)^6$.
- (i), case $s\le-2$. Use $b_{k,s}=-b_{k',s'}$ with $k'=m+1-k\ge1$, $s'=-s-2\ge0$ (Lemma Z3); then $|q|^{1+s'/2}=|q|^{|s|/2}$. $\square$

Corollary 7.0(i) is the estimate the proof of Theorem Z uses: there it is quoted as a bound for each factor, $|\zeta_m|\le C|q|^{m/2}$ and $|W_k(q^{-m})|\le C|q|^{1-\min(k,m+1-k)}$. Here it is written out for the product, which is all that is needed. It also gives $|a_{m,k}|\le C$ uniformly, used in Theorem Z and in `PROOF_A_B.md` §4.5.

### 7.1 Proposition 7.1 (the singlet limit)

**Proposition 7.1.** Let $c_k=\sum_{m\ge\max(k,2)}a_{m,k}$; this is $-[x^0]_{A_k}T_k$ by Lemma Z2. Then $\sum_kc_k$ converges, locally uniformly in $q$, and

$$\sum_{k\ge1}c_k=\sum_{s\ge0}(s+1)\,\alpha_s=\tfrac12\sum_{s\in\mathbb Z}s\,\alpha_s,\qquad\text{so}\qquad D(0)=-\tfrac12\sum_ss\,\alpha_s .$$

*Proof.* No Abel summation is needed: compare two exhaustions of the index set $\{(m,k):m\ge\max(k,2),\ k\ge1\}$ directly.
- For fixed $k$, $|a_{m,k}|\le C_k|q|^{m/2}$, so each $c_k$ converges absolutely.
- Let $R_K=\{k\le K\}$ and $S_K=\{m\le2K\}$. Lemma Z3 gives $\sum_{k\le m}a_{m,k}=0$ for every $m\ge2$, so the sum over $S_K$ vanishes, and

$$\sum_{k\le K}c_k=\Sigma_A-\Sigma_B,\qquad A=R_K\setminus S_K=\{k\le K,\ m>2K\},\quad B=S_K\setminus R_K=\{K<k\le m\le2K\}.$$

- On $A$ put $k=K-j$ ($j\ge0$); then $s=m-2k>2j$. On $B$ put $k=K+i$ ($i\ge1$); then $s\le-2i$.
- By Corollary 7.0(i) both sums are dominated, uniformly in $K$, by the convergent sums $\sum_{j\ge0,\ s>2j}C|q|^{s/2}$ and $\sum_{i\ge1,\ s\le-2i}C|q|^{|s|/2}$.
- For fixed $(j,s)$ or $(i,s)$ the terms converge to $\alpha_s$ as $K\to\infty$ (Corollary 7.0(ii)).
- By dominated convergence,

$$\lim_{K\to\infty}\sum_{k\le K}c_k=\sum_{s\ge1}\Big\lceil\frac s2\Big\rceil\alpha_s-\sum_{s\le-2}\Big\lfloor\frac{|s|}2\Big\rfloor\alpha_s .$$

- Substitute $s=-t-2$ in the second sum and use $\alpha_{-t-2}=-\alpha_t$. The coefficient of $\alpha_s$, $s\ge0$, becomes $\lceil s/2\rceil+\lfloor s/2\rfloor+1=s+1$.
- The same antisymmetry gives $\tfrac12\sum_ss\alpha_s=\sum_{s\ge0}(s+1)\alpha_s$.
- Uniformity: the partial sums are analytic in $q$ and bounded on compacts uniformly in $K$ (by the same dominating sums), and they converge pointwise. So by Vitali's theorem the convergence is locally uniform and the limit is analytic.
- Hence the Laurent coefficients of the limit are the (finite) sums of those of the $c_k$. That is the formal statement (Z) at the singlet class, after projecting onto $\chi_0$. $\square$

(Checked by `abel_step_check.py` (2)–(5):
- the bound;
- the convergence $b_{k,s}\to\alpha_s$;
- the exact identity $\sum_{k\le K}c_k=\Sigma_A-\Sigma_B$;
- convergence of the partial sums to $\sum_{s\ge0}(s+1)\alpha_s$, and that this equals $q/(1-q)$, which is ($\Sigma_Z$) in the form of §7.2.)

### 7.2 Reduction to ($\Sigma_Z$)

With $u=s+1$, $q^{(s^2+3s+4)/2}-q^{(s^2+s+2)/2}=q\cdot q^{u^2/2}(q^{u/2}-q^{-u/2})$ and $(-1)^{s+1}=(-1)^u$. Since $\sum_u\alpha_{u-1}=0$,

$$\tfrac12\sum_ss\,\alpha_s=\frac{q}{2(1-q)(q;q)^2_\infty\prod_j\det_6(1-q^jg)}\sum_{u\in\mathbb Z}(-1)^u\,u\,q^{u^2/2}\big(q^{u/2}-q^{-u/2}\big)\,\pi_0\prod_{y\in4}\big(-yq^{1+u/2};q\big)_\infty\big(-yq^{1-u/2};q\big)_\infty .$$

So $D(0)=-\frac q{1-q}$, which is the singlet line of (Z), is equivalent to

$$\sum_{u\in\mathbb Z}(-1)^u\,u\,q^{u^2/2}\big(q^{u/2}-q^{-u/2}\big)\,\pi_0\prod_{y\in4}\big(-yq^{1+u/2};q\big)_\infty\big(-yq^{1-u/2};q\big)_\infty=2\,(q;q)_\infty^2\prod_{j\ge1}\det{}_6(1-q^jg).\qquad(\Sigma_Z)$$

Here $\pi_0$ is the average over $y\to\pm y$. ($\Sigma_Z$) holds as an identity of functions on the torus (§7.3), which is more than the $\chi_0$ projection needed.

### 7.3 Proof of ($\Sigma_Z$)

Notation: $E(t)=\prod_{y\in4}(1+yt)$, $F(w)=\prod_{n\ge1}E(q^nw)E(q^n/w)$ (the product in ($\Sigma_Z$)), $\varphi_n=[w^n]F$. The linear functional is

$$\Lambda[G]=\sum_{p\in\mathbb Z}(-1)^p\,q^{-p(p+1)/2}\,[w^{2p}]G .$$

**Step 1: ($\Sigma_Z$) is a statement about $\Lambda[F]$.** (Proved in the first version.)
- Let $A(c)=\sum_u(-1)^u\,u\,q^{u^2/2+cu/2}$, a derivative of the Jacobi theta function. At its zeros, $A(2m+1)=(-1)^mq^{-m(m+1)/2}(q;q)_\infty^3$.
- An odd power of $w$ in $F$ comes with odd degree in $y$, so $\pi_0$ removes it.
- $\varphi_{-2p}=\varphi_{2p}$.

The two sums may be exchanged, since $|\varphi_{2p}|\asymp|q|^{p^2/2+p}$ against the $|q|^{-p^2/2}$ growth of the $u$-sum. So the left side of ($\Sigma_Z$) is

$$\sum_p\varphi_{2p}\big[A(2p+1)-A(2p-1)\big]=(q;q)^3_\infty\sum_p(-1)^pq^{-p(p+1)/2}(1+q^p)\varphi_{2p}=2(q;q)_\infty^3\,\Lambda[F],$$

and ($\Sigma_Z$) reads $\Lambda[F]=\prod_{n\ge1}\det_6(1-q^ng)/(q;q)_\infty$.

**Step 2: the family ($S_r$).** For $r$ species $y_1,\dots,y_r$ (unconstrained) let

$$F_r(w)=\prod_{n\ge1}\prod_{i=1}^r(1+y_iq^nw)(1+y_iq^n/w),\qquad P_r=\prod_{n\ge1}\frac{\prod_{i<j}(1-q^ny_iy_j)}{1-q^n\,e_4},$$

with $e_k$ the elementary symmetric functions of $y_1,\dots,y_r$ ($e_k=0$ for $k>r$).

**Theorem 7.3.** For $r\le4$, $\Lambda[F_r]=P_r$:
- as formal power series in $y_1,\dots,y_r$ with coefficients in $\mathbb Z((q))$;
- for $r=4$, also as analytic functions on $\{y\in\mathbb C^4:|q\,y_1y_2y_3y_4|<1\}$, for each fixed $0<|q|<1$.

At $y_1y_2y_3y_4=1$, $y$ on the SO(6) torus, $P_4=\prod_n\det_6(1-q^ng)/(1-q^n)$. So Theorem 7.3 with Step 1 proves ($\Sigma_Z$), and with §7.1–7.2 the singlet line of (Z).

*The formal setting.* For fixed $y$-degree $d$, $[y^d]F_r$ is a Laurent polynomial in $w$ (degree $\le|d|$) with coefficients in $\mathbb Z[[q]]$ (expand each $(-qy_iw;q)_\infty$ by Euler). So $\mu_k:=\Lambda[w^kF_r]$ is a well-defined element of $\mathbb Z((q))[[y]]$ for every $k\in\mathbb Z$, with a finite sum for each $y$-monomial. There is no convergence question.

**Lemma 7.2.** For every $G$ in $\mathbb Z((q))[[y]][w,w^{-1}]$:
- (i) $\Lambda[G(w^{-1})]=-\Lambda[w^{-2}G(w)]$;
- (ii) $\Lambda[G(qw)]=q\,\Lambda[w^{-4}G(w)]$.

*Proof.* By linearity it suffices to take $G=w^{2p}$; odd powers give 0 on both sides.
- (i): $(-1)^pq^{-p(p-1)/2}=-(-1)^{p-1}q^{-(p-1)p/2}$.
- (ii): $q^{2p}(-1)^pq^{-p(p+1)/2}=q(-1)^{p-2}q^{-(p-2)(p-1)/2}$, since both exponents equal $(3p-p^2)/2$. $\square$

*Proof of Theorem 7.3 (formal).* $F=F_r$ has two properties: $F(w^{-1})=F(w)$, and

$$F(qw)\prod_i(1+qy_iw)=F(w)\prod_i(1+y_i/w).$$

1. *Reflection.* Lemma 7.2(i) with $G=w^kF$ gives $\mu_{-k}=-\mu_{k-2}$. In particular $\mu_{-1}=0$, $\mu_{-2}=-\mu_0$, $\mu_{-3}=-\mu_1$.
2. *Shift.* Take $G=w\prod_i(1+y_iw)F$. Then $G(qw)=q\,w\prod_i(1+y_i/w)F(w)$. Lemma 7.2(ii), with $\prod_i(1+y_i/w)=\sum_ke_kw^{-k}$ and $\prod_i(1+y_iw)=\sum_ke_kw^k$, gives

   $$\sum_ke_k\,\mu_{1-k}=\sum_ke_k\,\mu_{k-3}.$$

   By step 1, $\mu_{k-3}=-\mu_{1-k}$. So both sides vanish:

   $$\Lambda\Big[w\prod_i(1+y_i/w)\,F_r\Big]=\sum_{k=0}^re_k\,\mu_{1-k}=0\qquad\text{for every }r.$$

3. *Annihilator.* For $r\le4$ the indices $1-k$ stay in $\{1,0,-1,-2,-3\}$, and step 1 turns this into

   $$(\mathrm{Ann}_r)\qquad(1-e_4)\,\mu_1+(e_1-e_3)\,\mu_0=0 .$$

   This is the annihilator of the first version of this note (there written $\Lambda[((1-e_4)(w+w^{-1})+e_1-e_3)F_r]=0$, the same thing since $\mu_{-1}=0$).
4. *$q$-difference in $y_1$.* $F_r(w;y_1/q)=(1+y_1w)(1+y_1/w)F_r(w;y_1)$. So $L:=\mu_0$ satisfies $L(y_1/q)=(1+y_1^2)\mu_0+y_1\mu_1$. By (Ann$_r$),

   $$L(y_1/q)=\frac{(1+y_1^2)(1-e_4)-y_1(e_1-e_3)}{1-e_4}\,L(y_1)=\frac{\prod_{j\ge2}(1-y_1y_j)}{1-e_4}\,L(y_1).$$

   The numerator identity uses $e_1=y_1+\sigma_1$, $e_3=y_1\sigma_2+\sigma_3$, $e_4=y_1\sigma_3$, with $\sigma$ the elementary symmetric functions of $y_2,\dots,y_r$.
5. *Uniqueness.* $P_r$ satisfies the same equation: its $n=1$ factors produce exactly $\prod_{j\ge2}(1-y_1y_j)/(1-e_4)$.
   - $P_r$ is invertible in $\mathbb Z((q))[[y]]$ (constant term 1). So $R=L/P_r$ satisfies $R(y_1/q)=R(y_1)$.
   - Writing $R=\sum_nR_ny_1^n$, this says $(q^{-n}-1)R_n=0$, so $R=R_0=R|_{y_1=0}$.
   - At $y_1=0$, $F_r$ becomes $F_{r-1}$ in $y_2,\dots,y_r$ and $P_r$ becomes $P_{r-1}$. Induction on $r$, from $\Lambda[F_0]=\Lambda[1]=1=P_0$, gives $R=1$. $\square$

*Analytic continuation ($r=4$).* Expand $(-qy_iw;q)_\infty=\sum_aq^{a(a+1)/2}(y_iw)^a/(q;q)_a$. Then $\Lambda[F_4]$ is the multiple series over $a,b\in\mathbb N^4$ with $A=\sum a_i$, $B=\sum b_i$, $A-B=2p$ even:

$$\sum(-1)^pq^{E}\prod_i\frac{y_i^{a_i+b_i}}{(q;q)_{a_i}(q;q)_{b_i}},\qquad E=\frac{AB}4+\frac{|\alpha|^2+|\beta|^2}2+\frac A4+\frac{3B}4,$$

where $\alpha_i=a_i-A/4$ and $\beta_i=b_i-B/4$. The formula for $E$ is a direct computation from $\sum_i[a_i(a_i+1)+b_i(b_i+1)]/2-p(p+1)/2$.
- Near a point of $D=\{|qy_1y_2y_3y_4|<1\}$, choose $\rho_i>0$ with $|y_i|\le\rho_i$ and $|q|\rho_1\rho_2\rho_3\rho_4<1$.
- Then $\prod|y_i|^{a_i+b_i}\le(\prod\rho_i)^{(A+B)/4}\prod_i\rho_i^{\alpha_i+\beta_i}$.
- The Gaussian sums $\sum_{t\in c+\mathbb Z}\rho^t|q|^{t^2/2}$ are bounded uniformly in the shift $c$.
- So the series is dominated by $C\sum_{A,B\ge0}(|q|\prod\rho_i)^{A/4}(|q|^3\prod\rho_i)^{B/4}<\infty$.

Hence it converges absolutely and locally uniformly on $D$. Grouped by $p$ it is $\sum_p(-1)^pq^{-p(p+1)/2}\varphi_{2p}$, the number $\Lambda[F_4]$ of Step 1. Grouped by $y$-monomials it is the formal series. $P_4$ is analytic on $D$ ($|q^ne_4|<1$). Both sides agree near $y=0$, and $D$ is connected (star-shaped), so they agree on $D$. The torus with $\prod y=1$ lies in $D$. $\square$

(Checked: `sigma_z_proof_check.py` computes every step exactly in $q$ with formal $y$: reflection, the shift relations, (Ann$_r$), the $q$-difference equation and ($S_r$), for $r\le4$, $y$-degree $\le12$, to $q^{16}$. Negative controls: dropping the factor $1/(1-q^ne_4)$, or the $e_4$ term of (Ann$_4$), makes the check fail. The earlier numerical checks, `sigma_z_check.py` and `z_proof_check.py` (c), are consistent with this.)

*Remarks.*
- *Why $r\le4$.* The identity $\sum_ke_k\mu_{1-k}=0$ holds for every $r$. For $r\ge5$ it involves $\mu_2,\mu_3,\dots$, which reflection does not reduce to $\mu_0,\mu_1$, so the argument does not close. Analytically, $r=4$ is also the last case in which the quadratic part of $E$ is positive semidefinite on the cone $a,b\ge0$: along the ray $a_i=t$ it is $rt^2(4-r)/8$. ($\Sigma_Z$) needs exactly this critical case, and at $\prod y=1$ the factor $1/(1-q^ne_4)$ becomes the $1/(q;q)_\infty$ of its right side.
- *The Bailey route* (first version, Step 3) is no longer needed. The sampling sum is a parity-averaged, $s$-weighted pair of Bailey ${}_6\psi_6$ sums at the balancing point ($a=1$ and $a=q$), and Theorem 7.3 therefore evaluates that weighted combination. I have not looked for this evaluation in the literature.
- *The proof is elementary:* a functional equation of $\Lambda$ (Lemma 7.2) plus uniqueness of solutions of a first-order $q$-difference equation, as in the standard proof of the $q$-binomial theorem. ($S_1$) is the $q$-binomial case.

## 8. What this does to the restriction identity

`PROOF_A_B.md` §4: given Theorem A and Lemmas R and B, the restriction identity is equivalent to the Regge part plus ($\Pi_j$).
- The Regge part at $\mu$ is $\mathrm{Res}_\mu A_\infty=Z_{\rm Regge}(\mu)$. By Theorem Z and §7, $A_\infty=Z_8$ at every class. Since $\mathrm{Res}\,Z_8=Z_{\rm Regge}$ (S15), the Regge part holds for every $\mu$, including $\mu=0$.
- ($\Pi_j$) follows from ($\Pi'_j$), which is proved in `PROOF_A_B.md` §4.5 by the residue expansion of §4 and the antisymmetry of Lemma Z3.

So the restriction identity of Conjecture C holds (`PROOF_A_B.md` §4.6). Positivity of the truncated pole sums is not addressed.

## 9. Checks

`z_proof_check.py` (`results/z_proof_check.txt`) evaluates everything as convergent products at $|q|=0.21$ and random torus points:
- (a) Lemma Z1 for $k\le8$;
- (b) Lemma Z3 and the vanishing sums for $m\le12$, both roots;
- (c) ($\Sigma_Z$) at two torus points.

The class-level statement of Theorem Z is also covered by `regge_limit_check.py` (signed classes, grade $\le22$).

`sigma_z_check.py` (`results/sigma_z_check.txt`) checks the family ($S_r$) of §7.3 numerically: exactly in $q$ for $r\le3$, and at generic complex $y$ for $r=4$. It was written before the proof and is kept as an independent check.

`sigma_z_proof_check.py` (`results/sigma_z_proof_check.txt`) executes each step of the proof of Theorem 7.3 exactly in $q$ with formal $y$, for $r\le4$, $y$-degree $\le12$, to $q^{16}$:
- the reflection $\mu_{-k}=-\mu_{k-2}$;
- the shift relations;
- (Ann$_r$);
- the $q$-difference equation;
- ($S_r$).

Two negative controls must fail, and do.

`abel_step_check.py` (`results/abel_step_check.txt`) checks §7.0–7.1 at $|q|=0.21$ and a torus point:
- the closed form of Lemma 7.0 against the products;
- the bound of Corollary 7.0;
- $b_{k,s}\to\alpha_s$;
- the region decomposition;
- convergence of the partial sums $\sum_{k\le K}c_k$ to $\sum_{s\ge0}(s+1)\alpha_s=q/(1-q)$.
