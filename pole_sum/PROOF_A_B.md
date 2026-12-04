# Proposition A and Lemma B: proofs, and what remains of the restriction identity

2026-11-26. This note supersedes the sketches in [`../FABLE_ASSESSMENT_NOVEMBER.md`](../FABLE_ASSESSMENT_NOVEMBER.md) §3.2–3.3.

## 0. Summary

| statement | status | checks (scripts in this directory) |
|---|---|---|
| **Theorem A** (SO(9) pole expansion): every $r^9_n(N,\mu)$ is a finite alternating sum of the Fock spaces $R_k$ over the Regge poles $k\ge1$ | **proved** (§2) | `prop_a_check.py`: every start of `q_spin_D22.json` (156 888, all levels, $D\le22$); every start in the data (599 564, $n\le40$); every multiplicity in the data (645 308, $n\le40$, of which 32 756 non-zero, 3 210 non-zero edge values) |
| **Lemma R** (the residues are S17's Fock spaces) | **proved** (§2.3). S17 had only a derivation sketch and a check for $k\le5$ | through Theorem A's checks |
| **Lemma B** ($\mathrm{Res}\,\mathcal S_k=\frac{1-q^k}{1-q}c_kR_k$) | **proved** (§3) | `lemma_b_check.py`: class by class, $k\le16$, grade $\le18$ |
| **Restriction identity** of Conjecture C | **proved** (2026-11-27, §4.6): reduced (§4) to (Z) and ($\Pi'_j$), both now proved | holds on the data to $n=40$ (`validate_heads.py`) |
| (Z) the Regge limit of the conjectured uplift is S15's $Z_8$ | **proved for every class** ([`PROOF_Z.md`](PROOF_Z.md)); the singlet line via ($\Sigma_Z$), proved 2026-11-27 (`PROOF_Z.md` §7) | `regge_limit_check.py`: signed classes, to grade 22; `z_proof_check.py`, `sigma_z_proof_check.py`, `abel_step_check.py` |
| ($\Pi'_j$) a tail identity in $l_2$ | **proved** (2026-11-27, §4.5), for every $j>-1$ | `remainder_check.py`, to grade 20; `tail_proof_check.py` (the proof's steps) |
| The truncation $l_2\le N$ is BGG | **false** (§5) | `bgg_check.py` |

Positivity of the truncated pole sums (half (a) of the conjecture) is not addressed here.

## 1. Setup

On the common torus, $z$ is the SO(2) fugacity and $g$ an element of the SO(6) torus, which is also the SO(7) torus. The SO(6) spinor $4$ has weights $x^w$, with $\prod_wx^w=1$. Write $u=z^{1/2}$. The light-cone characters are:
- bosons $8_v=z+z^{-1}+6$;
- fermions $8_s=u\,4+u^{-1}\bar4$;
- ground states $c=8_v+8_c=z^{-1}\prod_w(1+u\,x^w)$;
- and $s=8_v+8_s=u^{-2}\prod_w(1+u\,x^{-w})$, so that $c\,s=256$.

The oscillator Fock space is

$$P(q,u)=\prod_{j\ge1}\frac{\prod_w(1+q^ju\,x^w)(1+q^ju^{-1}x^{-w})}{(1-q^jz)(1-q^j/z)\det_6(1-q^jg)} .$$

The level-$n$ light-cone states are $[q^n]\,cP$, and for $n\ge1$ they are $256\otimes r^9_n$ (this is how $r^9_n$ is defined; `../so10_uplift/derive_r9.py`). Level 0 is $c$. So, exactly,

$$\sum_{n\ge1}q^n\,r^9_n=\frac{cP-c}{256}=\frac{P-1}{s}.$$

The Koszul transform of S15 is $K(\chi)=\det_7(1-z^{-1}g)\,\chi$. For a dominant SO(9) weight $(N,\mu)$, the multiplicity $r^9_n(N,\mu)$ is the coefficient of $z^N\chi_\mu$ in $K(r^9_n)$ (parabolic BGG, S15). Set

$$F(q,u)=\sum_{n\ge1}q^n K(r^9_n)=\det{}_7(1-u^{-2}g)\,\frac{P-1}{s}=\mathcal M-\mathcal C,\qquad \mathcal M=\frac{\det_7(1-u^{-2}g)\,P}{s},\quad \mathcal C=\frac{\det_7(1-u^{-2}g)}{s}.$$

For a virtual SO(7) character $\chi$, write $\pi_{0}\chi$ for its tensor part and $\pi_1\chi$ for its spinor part. On the torus they are the even and odd parts under $x^w\to-x^w$.

## 2. Theorem A

**Theorem A.** For every $N\in\tfrac12\mathbb Z$ with $N\ge0$,

$$\sum_{n\ge1}q^n\,[z^N]\,K(r^9_n)=\sum_{k\ge1}q^{kN}\,\pi_{2N\bmod2}\,\widetilde M_k,\qquad \widetilde M_k=(-1)^{k-1}\,\frac{q^{k(k-1)/2}}{(1-q)\cdots(1-q^{k-1})}\,R_k,$$

with $R_k$ the Fock space of S17 (Lemma R below). At each order in $q$ the sum is finite: $\widetilde M_k$ starts at $q^{e_k+k-1}$, with $e_k=\lfloor k/2\rfloor+1$.

**Corollary A1 (closed form for the SO(9) content).** For every level $n\ge1$ and every dominant SO(9) weight $(N,\mu)$, edges included,

$$r^9_n(N,\mu)=\sum_{k\ge1}(-1)^{k-1}\,\mathrm{mult}_\mu\,[q^{\,n-kN}]\;\frac{q^{k(k-1)/2}}{(1-q)\cdots(1-q^{k-1})}\,R_k .$$

The $k=1$ term is S15's Regge limit $[q^{n-N}]Z_{\rm Regge}$ ($R_1=Z_{\rm Regge}$). The parity projection is automatic here, because $(N,\mu)$ is an SO(9) weight.

**Corollary A2 (starts).** For $N>\mu_1$, with $D=n-N$:

$$r^9_n(N,\mu)-r^9_{n-1}(N-1,\mu)=\sum_{k\ge2}(-1)^k\,\mathrm{mult}_\mu\,[q^{\,D-(k-1)N}]\,c_kR_k,\qquad c_k=\frac{q^{(k-1)(k-2)/2}}{(1-q)\cdots(1-q^{k-2})}.$$

This is Proposition A of the assessment, now proved, with the parity rule made explicit. It follows from A1, since the pole-$k$ term of the difference is $(1-q^{1-k})\widetilde M_k=(-1)^kc_kR_k$, and this vanishes for $k=1$.

### 2.1 Proof of Theorem A: analytic setting

Fix $q\in\mathbb C$ with $0<|q|<1$, a branch of $q^{1/2}$, and $g$ on the torus with every $x^w$ of modulus 1.

1. *$F$ is the Taylor series of a function.* For $|u|>1$ the zeros of $s$ (at $u=-x^{w}$, $|u|=1$) are avoided. The product $P$ converges for $|q||u|^2<1$. So $q\mapsto F(q,u)$ is analytic for $|q|<|u|^{-2}$. Its Taylor coefficients are $K(r^9_n)(u)$, since $s$ does not depend on $q$. So $\sum_nq^nK(r^9_n)(u)$ converges to $F$ there, locally uniformly in $(q,u)$.
2. *Coefficient extraction.* Take the circle $|u|=\rho_0:=|q|^{-1/4}$. Then $\rho_0>1$ and $|q|<\rho_0^{-2}$. Integrating term by term,

   $$\sum_nq^n\,[u^{2N}]K(r^9_n)=\frac1{2\pi i}\oint_{|u|=\rho_0}u^{-2N-1}F\,du .$$

3. *$\mathcal C$ contributes nothing.* $1/s=u^{-2}\prod_w(1+u^{-1}x^w)^{-1}$ (using $\prod_wx^{-w}=1$), and $\det_7(1-u^{-2}g)=1+O(u^{-2})$. So for $|u|>1$, $\mathcal C$ is $u^{-2}$ times a power series in $u^{-1}$, and $[u^{2N}]\mathcal C=0$ for $2N\ge-1$.
4. *Poles of $\mathcal M$ outside the circle.* $\mathcal M$ is meromorphic on $\mathbb C^*$. In $|u|>1$ its only poles are at $u=\pm q^{-k/2}$, $k\ge1$, from the factors $1-q^ku^2$. The factors $1-q^j/u^2$ vanish only at $|u|<1$, and $s$ only on $|u|=1$. The numerators are entire on $\mathbb C^*$. Since $0<|q|<1$, the points $\pm q^{-k/2}$ are distinct, and the poles are at most simple.
5. *Growth: quasi-periodicity.* Let $\vartheta(\zeta)=\prod_{k\ge1}(1-q^{k-1}\zeta)(1-q^k/\zeta)$ and

   $$\Theta(u)=\prod_{j\ge1}\frac{1}{\det_6(1-q^jg)}\cdot\frac{\prod_w\vartheta(-u\,x^w)}{\vartheta(u^2)} .$$

   Expanding the products gives $P=(1-u^2)\,\Theta/(u^2c)$, so $\mathcal M=\det_7(1-u^{-2}g)\,(1-u^2)\,\Theta(u)/(u^2\cdot256(u))$.
   - From $\vartheta(q\zeta)=-\zeta^{-1}\vartheta(\zeta)$ follows $\vartheta(q^{-1}\zeta)=-q^{-1}\zeta\,\vartheta(\zeta)$.
   - So the numerator of $\Theta$ picks up $q^{-4}u^4$ under $u\to q^{-1}u$ (using $\prod_wx^w=1$), and the denominator picks up $\vartheta(q^{-2}u^2)/\vartheta(u^2)=q^{-3}u^4$. Hence

   $$\Theta(q^{-1}u)=q^{-1}\,\Theta(u).$$

   - On the circles $|u|=\rho_m:=|q|^{-m-1/4}$ ($m\ge0$), write $u=q^{-m}v$ with $|v|=\rho_0$. Then $|\Theta(u)|=|q|^{-m}|\Theta(v)|\le(\rho_m/\rho_0)K_0$, where $K_0=\max_{|v|=\rho_0}|\Theta|$ is finite: the poles of $\Theta$ have moduli $|q|^{-(k-1)/2}$ and $|q|^{k/2}$, never $|q|^{-1/4}$.
   - For $|u|\ge2$: $|\det_7(1-u^{-2}g)|\le2^7$ and $|1-u^2|\le2|u|^2$. Also $|c(u)|,|s(u)|\ge(|u|-1)^4/|u|^2\ge|u|^2/16$, so $|256(u)|\ge|u|^4/256$.
   - Hence $|\mathcal M|\le C|u|^{-3}$ on these circles, and

   $$\Big|\oint_{|u|=\rho_m}u^{-2N-1}\mathcal M\,du\Big|\le2\pi C\,\rho_m^{-2N-3}\longrightarrow0\qquad(2N>-3).$$

6. *Residue theorem.* Between $|u|=\rho_0$ and $|u|=\rho_m$ lie the poles with $k=1,\dots,2m$. Letting $m\to\infty$, for $N\ge0$:

   $$\sum_nq^n[u^{2N}]K(r^9_n)=-\sum_{k\ge1}\ \sum_{\epsilon=\pm1}\mathrm{Res}_{u=\epsilon q^{-k/2}}\,u^{-2N-1}\mathcal M(u).$$

7. *The two square roots give the parity rule.* Let $\mathcal N_k(u)=(1-q^ku^2)\,\mathcal M(u)$. At $u_0=\epsilon q^{-k/2}$:

   $$\mathrm{Res}\,u^{-2N-1}\mathcal M=\frac{u_0^{-2N-1}\mathcal N_k(u_0)}{-2q^ku_0}=-\tfrac12\,\epsilon^{2N}q^{kN}\,\mathcal N_k(u_0).$$

   Every factor of $\mathcal M$ is invariant under $(u,x^w)\to(-u,-x^w)$: the fermions pair $u$ with $x^w$, while the bosons, $\det_6$, $\det_7$ and $s$ are even in both. So $\mathcal N_k(-q^{-k/2};x)=\mathcal N_k(q^{-k/2};-x)$. The two residues therefore add up to $-q^{kN}\,\pi_{2N\bmod2}\widetilde M_k$, with $\widetilde M_k:=\mathcal N_k(q^{-k/2})$.
8. *From numbers to formal series.* Each $\widetilde M_k$ is analytic in $0<|q|<1$ with a finite-order zero at $q=0$. The bound in step 5 is uniform for $q$ on a circle $|q|=$ const. So the residue sum converges uniformly there, and its Laurent coefficients are the sums of those of the terms. These sums are finite, since the valuation of $\widetilde M_k$ grows with $k$. The resulting identity of formal series holds for all $g$ on the torus, hence as SO(7) characters. $\square$

### 2.2 Remark on the range

The proof gives the $z^N$ coefficient for every $N\ge-\tfrac12$. The $\mathcal C$ term is what fails below that. The starts at spin $N\ge\tfrac12$ and all dominant multiplicities need only $N\ge0$.

### 2.3 Lemma R: the residues are the S17 Fock spaces

**Lemma R.** $\widetilde M_k=(-1)^{k-1}\,q^{k(k-1)/2}/((1-q)\cdots(1-q^{k-1}))\cdot R_k$, where

$$R_k=q^{p_k}\prod_{1\le m<k/2}\det{}_8\big(1+q^{k/2-m}g\big)\,\big[1+7+8\big]_{k\ \mathrm{even}}\prod_{j=1}^{k-1}\frac{1}{\det_7(1-q^jg)}\prod_{j\ge k+1}\frac{1}{(1-q^j)\det_7(1-q^jg)}\prod_{i\ge1}\det{}_8\big(1+q^{k/2+i}g\big),$$

$$p_k=k-4\sum_{1\le m<k/2}\big(k/2-m\big),$$

exactly as in S17 (there the high modes are written $\prod_{j\ge k/2+1}\det_8(1+q^jg)$).

*Proof.* Evaluate $\mathcal N_k$ at $u=q^{-k/2}$ (so $z=q^{-k}$), factor by factor.
- $\det_7(1-q^kg)=(1-q^k)\det_6(1-q^kg)$.
- *Bosons.* With $1-q^kz$ removed, they give

  $$\prod_{j\ne k}(1-q^{j-k})^{-1}\prod_{j\ge1}(1-q^{j+k})^{-1}\prod_{j\ge1}\det{}_6(1-q^jg)^{-1}.$$

  Here $\prod_{1\le j<k}(1-q^{j-k})^{-1}=(-1)^{k-1}q^{k(k-1)/2}/\prod_{i=1}^{k-1}(1-q^i)$ and $\prod_{j>k}(1-q^{j-k})=\prod_{i\ge1}(1-q^i)$. Together with $(1-q^k)\det_6(1-q^kg)$ and $\det_7=(1-q^j)\det_6$, the bosons become

  $$\frac{(-1)^{k-1}q^{k(k-1)/2}}{\prod_{i=1}^{k-1}(1-q^i)}\prod_{j\ne k}\frac1{\det_7(1-q^jg)}\prod_{j\ge k+1}\frac1{1-q^j}.$$

- *The 256 cancels.* $1/s(q^{-k/2})=q^{k}/\prod_w(1+q^{k/2}x^w)$, which cancels the $j=k$ fermion factor $\prod_w(1+q^{j-k/2}x^w)$.
- *High modes.* The factors $(1+q^{j-k/2}x^w)$ with $j>k$ pair with $(1+q^{j'+k/2}x^{-w})$, $j'\ge1$, into $\prod_{i\ge1}\det_8(1+q^{k/2+i}g)$, since $8=4+\bar4$ under SO(6).
- *Low modes.* For $1\le j<k/2$: $\prod_w(1+q^{j-k/2}x^w)=q^{-4(k/2-j)}\prod_w(1+q^{k/2-j}x^{-w})$. This pairs with the factor $\prod_w(1+q^{j''-k/2}x^w)$ of $j''=k-j$ into $\det_8(1+q^{k/2-j}g)$; this is the $m=j$ factor of $R_k$. For even $k$, $j=k/2$ leaves $\prod_w(1+x^w)=2+4+\bar4+6=\mathrm{Res}^{SO(7)}_{SO(6)}(1+7+8)$.
- Collecting powers of $q$: $q^k\cdot q^{-4\sum_j(k/2-j)}=q^{p_k}$. $\square$

So every residue is manifestly an SO(7) character, although $\mathcal M$ and $\mathcal C$ are separately only SO(6)-covariant (only their difference is SO(7)-covariant). The lowest term of $\widetilde M_k$ is at $q^{k(k-1)/2+p_k}=q^{e_k+k-1}$.

*Arithmetic used.* $e_k-p_k=(k-1)(k-2)/2$.
- For $k=2a$: $p_k=2a-2a(a-1)$ and $e_k=a+1$, so $e_k-p_k=(2a-1)(a-1)$.
- For $k=2a+1$: $p_k=2a+1-2a^2$ and $e_k=a+1$, so $e_k-p_k=a(2a-1)$.

## 3. Lemma B

**Lemma B.** For $k\ge2$, $\ \mathrm{Res}^{SO(8)'}_{SO(7)}\mathcal S_k=\dfrac{1-q^k}{1-q}\,c_kR_k$. Also $\mathcal S_1=0$.

*Proof.* Use $8_v\to7+1$, $8_s\to8$, $8_c\to8$, so $8_v+8_s\to1+7+8$. Then:
- $\mathrm{Res}\prod_{j\ne k}\det_{8_v}(1-q^jg)^{-1}=\prod_{j\ne k}[(1-q^j)\det_7(1-q^jg)]^{-1}$;
- $\mathrm{Res}\,\Phi_k$ is exactly the fermion and ground-state part of $R_k$.

Comparing with $R_k$, the ratio is

$$\frac{\mathrm{Res}\,\mathcal S_k}{R_k}=q^{e_k-p_k}\,\frac{(1-q^{k-1})(1-q^k)}{1-q}\prod_{j=1}^{k-1}\frac1{1-q^j}=\frac{1-q^k}{1-q}\cdot\frac{q^{(k-1)(k-2)/2}}{\prod_{j=1}^{k-2}(1-q^j)} .$$

For $k=1$ the factor $1-q^{k-1}$ vanishes. $\square$

The SO(8)$'$ factor that turns S17's lone 7's into vectors is $\frac{1-q^k}{1-q}$, i.e. $(1-y)(1-z^{-1})$ at $y=q^{1-k}$ (restriction and cumulation), exactly as the assessment said.

## 4. What remains of the restriction identity

### 4.1 Generating functions

Restriction to SO(9) is $\mathrm{Res}\,V_{(N;\lambda_8)}=\bigoplus_{M=l_2}^N(M,\mathrm{Res}\,\lambda_8)$, i.e. $\sum_Mz^M[\cdot]=\frac{z^{l_2}-z^{N+1}}{1-z}\,b(\lambda_8,\mu)$, with $b$ the SO(8)$'\to$SO(7) branching multiplicity.

Conjecture C has one singlet head at $N=0$ on every level, plus the truncated pole sum. Grade the heads by $q^Dy^N$ with $D=n-N$. The truncation $l_2\le N$ then becomes a weight factor:

$$\mathcal E(q,y;\lambda_8)=\delta_{\lambda_8,0}\,\frac q{1-q}+\sum_{k\ge2}(-1)^k\,\mathcal S_k(\lambda_8)\,\frac{(q^{k-1}y)^{l_2}}{1-q^{k-1}y},\qquad \mathcal A=\frac{\mathcal E}{1-y}.$$

Fix an SO(7) weight $\mu$. Let $w_k=q^kz$, and let $P_k(w;\mu)=\sum_{\lambda_8}b(\lambda_8,\mu)\,\mathcal S_k(\lambda_8)\,w^{l_2}$ be the $l_2$-graded restriction, with $P_k(1;\mu)=\mathrm{mult}_\mu\mathrm{Res}\,\mathcal S_k$. Compute $\sum_{n,M}q^nz^M\,\mathrm{Res}A_n(M,\mu)$ from $\mathcal A$, and $\sum_{n,M\ge\mu_1}q^nz^MR^9_n(M,\mu)$ from Corollary A1. The restriction identity $\mathrm{Res}\,A_n=R^9_n$, for all $n$ and all dominant $(M,\mu)$, then becomes

$$\sum_{k\ge1}\widetilde M_k(\mu)\,\frac{w_k^{\mu_1}}{1-w_k}=\delta_{\mu,0}\,\frac{q}{(1-q)(1-qz)}+\sum_{k\ge2}(-1)^k\,\frac{(1-q\,w_k)\,P_k(w_k;\mu)}{(1-q^k)(1-q^{1-k}w_k)(1-w_k)}\qquad\text{(I)}$$

as formal series in $q$ with polynomial coefficients in $z$. (A factor $1-z$ cancels in each pole term.)

### 4.2 Partial fractions

Use $\frac{1-qw}{(1-q^{1-k}w)(1-w)}=\frac{1-q}{1-q^{1-k}}\frac1{1-w}+\frac{1-q^k}{1-q^{k-1}}\frac1{1-q^{1-k}w}$ and $\frac{w^{l}}{1-w}=\frac{w^{\mu_1}}{1-w}-\sum_{j=\mu_1}^{l-1}w^j$. Identity (I) then splits into three parts.

1. **Poles $z=q^{-k}$, $k\ge2$.** These require $\widetilde M_k(\mu)=(-1)^k\frac{1-q}{(1-q^k)(1-q^{1-k})}P_k(1;\mu)$. This is exactly Lemma B combined with Lemma R. **Proved.**
2. **Pole $z=q^{-1}$** (the Regge limit, $N\to\infty$ at fixed $D$). This requires

   $$Z_{\rm Regge}(\mu)=\delta_{\mu,0}\frac q{1-q}+\sum_{k\ge2}\frac{(-1)^k}{1-q^{k-1}}P_k(q^{k-1};\mu).$$

   The right side is the restriction of the Regge limit of the conjectured uplift,

   $$A_\infty(\lambda_8)=\delta_{\lambda_8,0}\frac q{1-q}+\sum_{k\ge2}(-1)^k\frac{q^{(k-1)l_2}}{1-q^{k-1}}\,\mathcal S_k(\lambda_8).$$

3. **The non-polar remainder.** Compare coefficients of $z^j$. For $j<\mu_1$ they hold given part 2. For $j\ge\mu_1$, the remainders have valuation growing faster than $q^j$, which separates parts 2 and 3. Using (Z) below, part 3 is the family ($\Pi_j$), for all $j\ge\mu_1$ with $j\equiv\mu_1$:

   $$\mathrm{Res}_\mu\big[Z_8|_{l_2>j}\big]=(1-q)\sum_{k\ge2}(-1)^k\,\frac{q^{(k-1)(j+1)}}{(1-q^k)(1-q^{k-1})}\,\mathrm{Res}_\mu\big[\mathcal S_k|_{l_2>j}\big].$$

   Here $|_{l_2>j}$ keeps the SO(8)$'$ classes with $l_2>j$. For $\mu_1\le j<l_2$, interlacing does not involve $l_2$. So ($\Pi_j$) is equivalent, by inclusion–exclusion over the lower rows, to an identity in SO(8)$'$ alone. For every lower part $(l_3,l_4,l_5)$ with $l_3\le j$:

   $$\sum_{l_2>j}Z_8(l_2,l_3,l_4,l_5)=(1-q)\sum_{k\ge2}(-1)^k\,\frac{q^{(k-1)(j+1)}}{(1-q^k)(1-q^{k-1})}\sum_{l_2>j}\mathcal S_k(l_2,l_3,l_4,l_5).\qquad(\Pi'_j)$$

### 4.3 The two open identities

**(Z) The Regge limit of the conjectured uplift is $Z_8$.** (Update 2026-11-27: proved for every class, see [`PROOF_Z.md`](PROOF_Z.md).) Class by class, signed $l_5$:

$$\delta_{\lambda_8,0}\frac q{1-q}+\sum_{k\ge2}(-1)^k\frac{q^{(k-1)l_2}}{1-q^{k-1}}\mathcal S_k(\lambda_8)=Z_8(\lambda_8),\qquad Z_8=q\prod_{k\ge2}\frac1{\det_{8_v}(1-q^kg)}\prod_{k\ge1}\det{}_{8_s}\big(1+q^{k+1/2}g\big).$$

- Checked to grade 22 (`regge_limit_check.py`, 1 704 non-zero (grade, class) entries). It fails with $8_c$ in place of $8_s$ unless conjugation classes are merged.
- Since $\mathrm{Res}\,Z_8=Z_{\rm Regge}$ (S15), (Z) implies part 2.
- (Z) also answers a question S15 left open: of the many SO(8) lifts of the Regge slices, the pole-sum uplift selects exactly the Fock space $Z_8$ in the limit.
- It is an alternating sum of Fock spaces equal to a positive one, evaluated at the $l_2$-dependent point $w=q^{k-1}$.

**($\Pi'_j$).** Checked to grade 20 (`remainder_check.py`, test 2; test 1 checks the restricted form ($\Pi_j$)). (Update 2026-11-27: proved, §4.5.)

So, given Theorem A, Lemma R and Lemma B, **the restriction identity of Conjecture C is equivalent to (Z)'s restriction plus ($\Pi_j$), and is implied by (Z) plus ($\Pi'_j$).** Both are identities about the $l_2$-graded characters $\mathcal S_k$, independent of $n$.
- The data confirm the restriction identity to $n=40$ (`validate_heads.py`). With the three lemmas proved, this is equivalent to (Z)'s restriction and ($\Pi_j$) at the corresponding orders.
- The direct checks above confirm them without data.

A second, equivalent form of part 3 (the boundary identity for starts at spin $M\ge\tfrac12$) is tested by `boundary_check.py`. It holds for $n\le20$, but not pole by pole.

### 4.4 Where a proof might come from

Theorem A is a contour argument on the SO(2)$_{12}$ variable $z$. In (Z) and ($\Pi'_j$), the poles are instead evaluated at points $w=q^{k-1}$ that depend on $l_2$, the first SO(8)$'$ coordinate. That suggests the same kind of argument one rank up: a function on the SO(10) torus whose expansion in $z$ and in $x_2=e^{l_2}$ are related by the Weyl reflection $z\leftrightarrow x_2$ ($s_1$ of $D_5$). Its residues would be the $\mathcal S_k$, and its expansion at $z\to\infty$ would give the tails. Nothing here constructs that function. §5 shows it cannot be one whose $K_{10}$ transform is the untruncated pole sum.

### 4.5 Proof of ($\Pi'_j$) (2026-11-27)

**Theorem $\Pi'$.** ($\Pi'_j$) holds for every $j\in\tfrac12\mathbb Z$ with $j>-1$ and every lower part $(l_3,l_4,l_5)$ with $l_3\le j$. In fact it holds as an identity of functions on the SO(6) torus, separately in each conjugation class $2l_2\bmod 2$.

The proof reuses the residue expansion of `PROOF_Z.md` (Lemmas Z1–Z3). Notation from there: $\widehat{\mathcal S}_k=\mathcal S_k/(1-q^{k-1})$, $\widehat{\mathcal S}_1=Z_8$, $K_8(\chi)=\det_6(1-x^{-1}g)\chi$, $T_k(x)=(-1)^k\det_6(1-q^{1-k}x^{-1}g)\,\widehat{\mathcal S}_k(q^{k-1}x)$, and

$$a^{(l)}_{m,k}=\pi_{2l}\big(\zeta_m\,W_k(q^{-m})\big),\qquad m\ge2,\ 1\le k\le m .$$

*Step 1 (tails as residue sums).* For a dominant class $(l,\nu)$, the multiplicity in a character $\chi$ is $[x^l\chi_\nu]K_8(\chi)$. In ($\Pi'_j$) every class has $l_2>j\ge l_3=\nu_1$, so it is dominant. Since $l_2\equiv l_3\equiv j$ (the interlacing of §4.2), $l_2$ runs over $j+1,j+2,\dots$. By §2 of `PROOF_Z.md`, $[x^l]K_8(\widehat{\mathcal S}_k)=(-1)^kq^{-(k-1)l}[x^l]_{A_k}T_k$. Lemma Z2 then gives, for every $l>-\tfrac12$ and $k\ge1$:

$$[x^l]K_8(\widehat{\mathcal S}_k)=(-1)^{k+1}\sum_{m\ge \max(k,2)}q^{(m+1-k)l}\,a^{(l)}_{m,k}.$$

All $l$ in the tail have the same parity, so $a^{(l)}_{m,k}=:a_{m,k}$ does not depend on $l$. Summing the geometric series over $l=j+1,j+2,\dots$ (allowed by Step 3) gives

$$\sum_{l>j}[x^l]K_8(\widehat{\mathcal S}_k)=(-1)^{k+1}\sum_{m}\frac{q^{(m+1-k)(j+1)}}{1-q^{m+1-k}}\,a_{m,k}.$$

*Step 2 (the identity).* Write ($\Pi'_j$) as

$$\sum_{l_2>j}Z_8=(1-q)\sum_{k\ge2}\frac{(-1)^kq^{(k-1)(j+1)}}{1-q^k}\sum_{l_2>j}\widehat{\mathcal S}_k ,$$

and insert Step 1 on both sides.
- The left side is the case $k=1$: $\sum_m q^{m(j+1)}a_{m,1}/(1-q^m)$.
- The $k$-th term on the right is $-(1-q)\sum_mq^{m(j+1)}a_{m,k}/\big((1-q^k)(1-q^{m+1-k})\big)$.

At $k=1$ the right-side weight $(1-q)/\big((1-q^k)(1-q^{m+1-k})\big)$ reduces to $1/(1-q^m)$, the left-side weight. So ($\Pi'_j$) is equivalent to

$$\sum_{m\ge2}q^{m(j+1)}\sum_{k=1}^{m}\frac{a_{m,k}}{(1-q^k)(1-q^{m+1-k})}=0 .$$

The weight is symmetric under $k\leftrightarrow m+1-k$, and $a_{m,m+1-k}=-a_{m,k}$ by Lemma Z3. So every inner sum vanishes. $\square$

*Step 3 (convergence).* By the estimates of Theorem Z, made explicit in `PROOF_Z.md` Lemma 7.0 and Corollary 7.0(i), $|a_{m,k}|\le C$ uniformly in $m$ and $k$, for $q$ in a compact subset of the punctured disc and $g$ on the torus. The bound holds for each root $v=\pm q^{-m/2}$ separately, hence for either parity projection $\pi_{2l}$.
- Since $j+1>0$, the double series $\sum_{m,k}|q|^{m(j+1)}|a_{m,k}|/|(1-q^k)(1-q^{m+1-k})|\le C'\sum_m m|q|^{m(j+1)}$ converges.
- So does the sum over $l$ and $m$ in Step 1 at fixed $k$, and every rearrangement above is justified.
- The identity therefore holds for $q$ in the punctured disc, uniformly on circles. As in Theorem A, step 8, it then holds as formal series, and its $\chi_\nu$ coefficient is ($\Pi'_j$) for the lower part $\nu$.

*Remarks.*
- The condition $j>-1$ is sharp for this argument. At $j=-1$ the tail contains $l_2=0$, where $q^{m(j+1)}=1$ and the double series converges only conditionally. That is the singlet line of (Z), which needs the separate argument of `PROOF_Z.md` §7. `tail_proof_check.py` confirms that the function-level identity holds at $j=-\tfrac12,0,\dots,2$ (to $10^{-11}$–$10^{-15}$) and fails at $j=-1$.
- The proof is the cancellation of Theorem Z, with the weights $q^{ml}$ replaced by $q^{m(j+1)}/\big((1-q^k)(1-q^{m+1-k})\big)$. The factor $(1-q)/(1-q^k)$ in ($\Pi'_j$) is exactly what makes the weight symmetric.

### 4.6 The restriction identity is proved

The chain of implications:
1. Theorem A, Lemma R and Lemma B give part 1 of §4.2.
2. (Z) at every class gives part 2, since $\mathrm{Res}\,Z_8=Z_{\rm Regge}$ (S15). (Z) is Theorem Z of `PROOF_Z.md`, completed on the singlet line by `PROOF_Z.md` §7.
3. ($\Pi'_j$) (§4.5) implies ($\Pi_j$) by summing over the lower parts that interlace with $\mu$. For $l_2>j\ge\mu_1$ the branching coefficient does not depend on $l_2$, and every such lower part has $l_3\le\mu_1\le j$.
4. Given parts 1 and 2, the coefficient of $z^j$ in (I) is equivalent to ($\Pi_j$) for $j\ge\mu_1$. For $j<\mu_1$ both sides vanish, since $b(\lambda_8,\mu)=0$ for $l_2<\mu_1$. In detail:
   - Use part 1 to replace $\widetilde M_k$, $k\ge2$, on the left of (I). The $\frac1{1-w}$ pieces then cancel, except for the classes with $l_2>j$.
   - Subtract $q^j$ times part 2 from the $\frac1{1-q^{1-k}w}$ pieces and from $\widetilde M_1q^j$.
   - Rewrite $\frac{1-q}{(1-q^k)(1-q^{1-k})}=-q^{k-1}\frac{1-q}{(1-q^k)(1-q^{k-1})}$ and use (Z) on the classes with $l_2>j$. What is left is $-q^j$ times ($\Pi_j$).
5. (I) is the generating-function form of $\mathrm{Res}\,A_n=R^9_n$ (§4.1). I re-derived the uplift side and found $\sum_{n,M}q^nz^M\,\mathrm{Res}A_n(M,\mu)=\frac1{1-q}\times$ (right side of (I)).
   - The pole-$k$ term is $(-1)^kS_kw_k^{l_2}(1-qw_k)/\big((1-q^k)(1-q)(1-w_k)(1-qz)\big)$. This uses $(1-w_k)(1-qz)-z(1-q^k)(1-q)=(1-z)(1-qw_k)$.
   - The singlet line gives $\frac{q}{(1-q)^2(1-qz)}$.
   - The extra $\frac1{1-q}$ is the cumulation $R^9_n=\sum_{m\le n}r^9_m$. It matches the left side, which Corollary A1 gives for $r^9$.

**So the restriction half of Conjecture C holds at every level $n$.** For every $n\ge1$, the Regge induction with heads $E_n$ restricts exactly to $R^9_n$, as virtual characters. Half (a) is not proved: the positivity of the truncated pole sums, which is what makes $A_n$ an actual (non-negative) uplift.

## 5. Negative results

- **The truncation is not the BGG rule.** If the untruncated pole sum $U_n$ were the $K_{10}$ transform of the heads (for $M\ge0$), its values at non-dominant $(M;\lambda_8)$ ($l_2>M$) would be the $W^P$-images of the dominant ones, and it would vanish where $\lambda+\rho$ is singular.
  - It does not. At $n=2$, $U_2(0;8_v)=1$, though $(0;1,0,0,0)+\rho$ is singular.
  - It fails at every $n=2,\dots,14$ checked, at every spin, for the full sum and for each pole separately (`bgg_check.py`).
  - So the assessment's suggestion (§3.6: "the dropped terms should be the BGG reflections of the kept ones") is wrong. What replaces it is §4.
- **The boundary identity is not pole by pole.** It is a cancellation between poles (`boundary_check.py` (b)).

## 6. Scripts

| script | checks | result file |
|---|---|---|
| `prop_a_check.py` | Theorem A, A1, A2 against `q_spin_D22.json` and the data. Builds $c_kR_k$ from the S17 product on B3 weights; does not use $\mathcal S_k$ | `results/prop_a_check_n40.txt` |
| `lemma_b_check.py` | Lemma B class by class | stdout (all agree, $k\le16$, grade $\le18$); committed as `results/lemma_b_check_k16.txt` |
| `bgg_check.py` | §5 | stdout; committed as `results/bgg_check_n14.txt` |
| `boundary_check.py` | boundary identity, total and per pole | `results/boundary_check_n20.txt` |
| `regge_limit_check.py` | (Z), its restriction, positivity of $A_\infty$ | `results/regge_limit_check_G44.txt` |
| `remainder_check.py` | ($\Pi_j$) and ($\Pi'_j$) | `results/remainder_check_G40.txt` |
| `tail_proof_check.py` | the steps of §4.5: residue expansion of the tails, the row identity, ($\Pi'_j$) as functions on the torus, $j=-1,\dots,2$, with a negative control | `results/tail_proof_check.txt` |

None of these reads stored uplifts. `prop_a_check.py` reads $r^9$ data and `q_spin_D22.json` only to compare. The others read no data.
