# The Regge-limit identity (Z)

2026-11-26. Continues [`PROOF_A_B.md`](PROOF_A_B.md) §4.3, where (Z) was stated and checked to grade 22.

## 0. Summary

- **Theorem Z (proved):** (Z) holds for every SO(8)$'$ class with $l_2\ge\tfrac12$, that is, for every class except the singlet. The Regge limit of the conjectured uplift agrees with $Z_8$ there.
- **The singlet line** ($l_2=0$) is reduced (§6) to one explicit $q$-series identity ($\Sigma_Z$) in SO(6) characters. It holds to 28 digits at random torus points. It is not proved.
- Consequence for the restriction identity: its Regge part (part 2 of `PROOF_A_B.md` §4.2) now holds for every SO(7) weight $\mu\ne0$. At $\mu=0$ it is equivalent to the singlet line. The tail identity ($\Pi'_j$) is untouched.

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

## 7. The singlet line

At $l=0$ the terms $a_{m,k}$ are bounded but do not decay. The region $k\approx m/2$ contributes $O(1)$ for every $m$. The double series is only conditionally convergent, and (Z) sums it over $m$ first at fixed $k$ (that is what the coefficients of the separate $T_k$ are). Summing over $k$ first would give 0. The difference is the $\delta$ term.

**Reduction.** Abel-regularize: $D(0)=-\lim_{\lambda\to0^+}\sum_k\sum_m(1-q^{m\lambda})a_{m,k}$, since the regularized sum vanishes for $\lambda>0$. Fixed $k$ contributes nothing in the limit.
- The central terms converge: $a_{2k+s,k}\to\alpha_s$ as $k\to\infty$, geometrically, by the same product estimates. Lemma Z3 gives $\alpha_{-s-2}=-\alpha_s$ and $\alpha_{-1}=0$, so $\sum_s\alpha_s=0$.
- The limit then becomes $D(0)=-\tfrac12\sum_s s\,\alpha_s$. Taking the limit $k\to\infty$ in the explicit products,

  $$\alpha_s=\frac{(-1)^{s+1}\big(q^{(s^2+3s+4)/2}-q^{(s^2+s+2)/2}\big)}{(1-q)\,(q;q)_\infty^2\prod_{j\ge1}\det_6(1-q^jg)}\ \pi_0\!\prod_y\big(-yq^{(1-s)/2};q\big)_\infty\big(-yq^{(3+s)/2};q\big)_\infty .$$

With $u=s+1$, the singlet line of (Z) becomes the identity

$$\sum_{u\in\mathbb Z}(-1)^u\,u\,q^{u^2/2}\big(q^{u/2}-q^{-u/2}\big)\,\pi_0\prod_{y\in4}\big(-yq^{1+u/2};q\big)_\infty\big(-yq^{1-u/2};q\big)_\infty=2\,(q;q)_\infty^2\prod_{j\ge1}\det{}_6(1-q^jg).\qquad(\Sigma_Z)$$

Here $\pi_0$ is the average over $y\to\pm y$. Only the SO(6)-singlet part of ($\Sigma_Z$) is needed. Numerically it holds as an identity of functions on the torus: relative error $4\times10^{-28}$ with $|u|\le90$, decreasing like $|q|^{|u|/2}$ as the truncation grows (`z_proof_check.py` (c), and a scratch run to $|u|\le90$).

**Status.**
- The Abel step is sketched. It needs the geometric convergence $a_{2k+s,k}\to\alpha_s$ with summable tails in $s$. This follows from the same estimates but is not written out.
- ($\Sigma_Z$) is unproved. Its shape suggests a denominator identity: fermions in $4\otimes(w+w^{-1})$, the $(4,2)$ of SU(4)$\times$SU(2), against the bosonic product $\prod\det_{8_v}(1-q^jg)|_{x=1}$, with $\sum_u(-1)^uu\,q^{u^2/2}$ weights. That suggests the denominator identities of affine Lie superalgebras (Kac–Wakimoto) as a place to look. This is a guess; I have not searched the literature.

## 8. What this does to the restriction identity

`PROOF_A_B.md` §4: given Theorem A and Lemmas R and B, the restriction identity is equivalent to the Regge part plus ($\Pi_j$).
- The Regge part at $\mu$ is $\mathrm{Res}_\mu A_\infty=Z_{\rm Regge}(\mu)$. By Theorem Z, $A_\infty$ and $Z_8$ differ at most in the singlet class, which restricts only to $\mu=0$. Since $\mathrm{Res}\,Z_8=Z_{\rm Regge}$ (S15), the Regge part holds for every $\mu\ne0$.
- At $\mu=0$ the Regge part is equivalent to the singlet line, hence to ($\Sigma_Z$) given the Abel step.

So the restriction identity of Conjecture C now rests on ($\Pi'_j$) and ($\Sigma_Z$).

## 9. Checks

`z_proof_check.py` (`results/z_proof_check.txt`) evaluates everything as convergent products at $|q|=0.21$ and random torus points:
- (a) Lemma Z1 for $k\le8$;
- (b) Lemma Z3 and the vanishing sums for $m\le12$, both roots;
- (c) ($\Sigma_Z$) at two torus points.

The class-level statement of Theorem Z is also covered by `regge_limit_check.py` (signed classes, grade $\le22$).
