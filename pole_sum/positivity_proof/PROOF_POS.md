# Positivity of the pole-sum heads: reformulations, a positive-term expansion, and obstructions

2026-11-27. Side session of the orchestrator. Notation from [`../STATUS.md`](../STATUS.md), [`../PROOF_A_B.md`](../PROOF_A_B.md) and [`../PROOF_Z.md`](../PROOF_Z.md). Every claim below has an executed check, listed in [`STATUS.md`](STATUS.md).

**Positivity is not proved here.** What is proved:
- an exact reformulation in terms of one series per class (Proposition 1);
- an exact residue expansion of every head with $l_2>0$ (Proposition 2);
- the sign of every residue term (Lemma 3). So each edge head is an alternating sum $\sum_m(-1)^m q^{ml}V_m$ whose terms $V_m$ are manifestly positive SO(6) Fock-type series (Corollary 4).

Four natural routes to positivity are ruled out by explicit counterexamples (§4).

A follow-up session (§7) searched for a sign-reversing involution for Corollary 4. None was found.
- *Ruled out:* involutions that keep a removed mode fixed, and block-local involutions.
- *Proved (Proposition 5):* the alternating sum $\Psi_l$, as a full SO(6) character, equals the edge heads at dominant $\nu$ and $\pm$ the untruncated pole sum outside the truncation elsewhere.
- *Observed:* a new sign rule (S), $G_N(\lambda)\le0$ for $l_3>N$, which any involution proof would have to prove too.

Notation:
- A class is $\lambda=(l_2;\nu)$, where $l=l_2$ is the $x$-weight and $\nu$ is the SO(6) part, as in `PROOF_Z.md` §2.
- $N\ge l$ is the SO(10) spin, $\delta=N-l\in\mathbb Z_{\ge0}$, and $D=n-N$.
- $\widehat{\mathcal S}_k=\mathcal S_k/(1-q^{k-1})$ and $\widehat{\mathcal S}_1=Z_8$.
- $G_N(\lambda)=\sum_{k\ge2}(-1)^kq^{(k-1)N}\mathcal S_k(\lambda)$, so that $E_n(N;\lambda)=[q^{D}]\,G_N(\lambda)$ for $2N\ge1$.

## 1. Proposition 1 (one series per class)

For a class $\lambda$ and $j\in l_2+\mathbb Z_{\ge0}$ put

$$H_j(\lambda)=Z_8(\lambda)-\sum_{k\ge2}(-1)^k\,q^{(k-1)j}\,\widehat{\mathcal S}_k(\lambda)=-\sum_{k\ge1}(-1)^k q^{(k-1)j}\widehat{\mathcal S}_k(\lambda).$$

This is a formal power series in $q^{1/2}$, since $\widehat{\mathcal S}_k$ has valuation $e_k\to\infty$.

**Proposition 1.**
1. $H_{l_2}(\lambda)=\delta_{\lambda,0}\,\frac q{1-q}$. This is (Z), Theorem Z of `PROOF_Z.md`.
2. $G_N(\lambda)=H_{N+1}(\lambda)-H_N(\lambda)$ for every $N\ge l_2$.
3. For **every** class, singlet included, and every $N\ge l_2$, the Conjecture-C uplift has multiplicity

   $$A_n(N;\lambda)=[q^{\,n-N}]\,H_{N+1}(\lambda).$$

4. $H_j(\lambda)\to Z_8(\lambda)$ $q$-adically as $j\to\infty$.

*Proof.*
- (2): $\mathcal S_k=\widehat{\mathcal S}_k-q^{k-1}\widehat{\mathcal S}_k$, so $(-1)^kq^{(k-1)N}\mathcal S_k$ summed over $k\ge2$ is $(Z_8-H_N)-(Z_8-H_{N+1})$.
- (3): the transport $T$ keeps $D$ fixed, so $A_n(N;\lambda)=\sum_{N'=l_2}^{N}E_{n-N+N'}(N';\lambda)$.
  - For $\lambda\ne0$ the heads are $H_{N'+1}-H_{N'}$, and the sum telescopes from $H_{l_2}=0$.
  - For $\lambda=0$, the head at $N'=0$ is $1+{}$pole sum. Its generating function is $\frac q{1-q}+H_1(0)-H_0(0)=H_1(0)$ by (1). The rest telescopes as before.
- (4): every $k\ge2$ term carries $q^{(k-1)j}$. $\square$

**Consequences.**
- *Existence needs less than head positivity.* $A_n\ge0$ for all $n$ is equivalent to $H_j(\lambda)\ge0$ coefficientwise for all $j\ge l_2+1$. Head positivity is the stronger statement that $j\mapsto H_j(\lambda)$ is non-decreasing on $l_2,l_2+1,\dots$, with $H_{l_2}$ replaced by $0$.
  - So positivity of the heads says that along every trajectory (fixed $D$ and $\lambda$), the uplift increases monotonically from 0 to its Regge limit $Z_8(\lambda)$ (S15).
- *The tight cases gain nothing.* At the edge $N=l_2$ we have $A=E$. Both tight cases of the scan are edge classes: the $N=\tfrac12$ spinor $(\tfrac12;\tfrac12,\tfrac12,\tfrac12,\pm\tfrac12)$, and the singlet line $N=l_2=0$.
- *The singlet line is not special.* It is the $l=0$ member of the edge family $E=[q^D]H_{l_2+1}(\lambda)$. The $\delta_{N,0}$ of Conjecture C is exactly what makes $H_{l_2}$ vanish in the bookkeeping.

Check: `reform_check.py` builds $Z_8$ independently, with the dominant-weight recurrences of `../sk_fast.py`. Then:
- it confirms (1) on every class present;
- it confirms that $A_n(N;\lambda)$ from the Regge induction (pole-sum heads plus singlet line) equals $[q^{n-N}]H_{N+1}(\lambda)$ in both directions, for every class and every $n\le40$.

## 2. Proposition 2 (residue expansion of the heads)

Let $b(m,k)=\zeta_mW_k(q^{-m})$ at $v=+q^{-m/2}$. These are the terms of Lemma Z2, before the parity projection. $\pi_{2l}$ is the projection onto SO(6) tensor weights ($2l$ even) or spinor weights ($2l$ odd).

**Proposition 2.** For $l=l_2>0$, $\nu$ dominant with $\nu_1\le l$, and $\delta\ge0$:

$$G_{l+\delta}(l,\nu)=\sum_{m\ge2}q^{ml}\,[\chi_\nu]\,\pi_{2l}\,U_m^{(\delta)},\qquad U^{(\delta)}_m=\sum_{k=1}^{m}\big(q^{(k-1)(\delta+1)}-q^{(k-1)\delta}\big)\,b(m,k),$$

as formal series in $q^{1/2}$. Only finitely many $m$ contribute at each order.

*Proof.*
- By `PROOF_Z.md` §2 and Lemma Z2,

  $$[\lambda]\widehat{\mathcal S}_k=[x^l\chi_\nu]K_8\widehat{\mathcal S}_k=(-1)^kq^{-(k-1)l}[x^l]_{A_k}T_k,\qquad [x^l]_{A_k}T_k=-\sum_{m\ge\max(k,2)}q^{ml}\,a_{m,k}.$$

  For $k=1$ this is $Z_8$, since $T_1=-K_8Z_8$.
- Hence $H_{l+p}(l,\nu)=\sum_{k\ge1}q^{(k-1)p}\sum_{m\ge\max(k,2)}q^{ml}a_{m,k}$.
- For $l>0$ the double series converges absolutely: $|a_{m,k}|\le C$ (`PROOF_Z.md` Corollary 7.0) and $\sum_m m|q|^{ml}<\infty$. So it can be summed over $k\le m$ first.
- Then Proposition 1(2) gives $G_{l+\delta}=H_{l+\delta+1}-H_{l+\delta}$.
- *Formal series.* The $q$-valuation of $b(m,k)$ is $1+\tfrac s2$ ($s$ even) or $\tfrac{3+s}2$ ($s$ odd), with $s=m-2k\ge0$ (Lemma 3 below; Lemma Z3 for $s<0$). So the $m$-th term has valuation $\ge ml+1$. The identity of analytic functions on the punctured disc then gives the identity of coefficients, as in Theorem A, step 8. $\square$

The terms with $k>m/2$ come from Lemma Z3, $b(m,m+1-k)=-b(m,k)$. In practice

$$U_m^{(\delta)}=\sum_{1\le k\le m/2}\big(f_\delta(k)-f_\delta(m+1-k)\big)\,b(m,k),\qquad f_\delta(k)=q^{(k-1)(\delta+1)}-q^{(k-1)\delta}.$$

Check: `residue_check.py` (1). The expansion reproduces the pole-sum heads from the $\mathcal S_k$ cache for 9 classes and $\delta=0,1,2$, at every level the grade allows ($G=24$ doubled).
- The classes are $(\tfrac12;\tfrac12^3)$, $(1;0)$, $(1;1,0,0)$, $(1;1,1,\pm1)$, $(\tfrac32;\tfrac12^3)$, $(\tfrac32;\tfrac32,\tfrac12,\tfrac12)$, $(2;0)$, $(2;1,1,0)$ and $(\tfrac52;\tfrac12^3)$.
- `debug_b.py` checks the series $b(m,k)$ against the defining products $\zeta_m(v)W_k(v)$ at $q=0.03$ to 12 digits.

## 3. Lemma 3 (the sign of every residue term) and Corollary 4

**Lemma 3.** Let $s=m-2k\ge0$. Then $(-1)^s\,b(m,k)$ is a power series in $q^{1/2}$ whose coefficients are SO(6) characters with non-negative multiplicities. Explicitly,

$$(-1)^s b(m,k)=\frac{q^{(s^2+s+2)/2}\,[s+1]_q}{\prod_{1\le j\le m,\ j\ne k,\,m+1-k}(1-q^j)\cdot(q;q)_\infty\,(q^{m+2};q)_\infty}\ \prod_{j\ge1,\ j\ne k,\,m+1-k}\frac1{\det_6(1-q^jg)}$$

$$\times\ \prod_{y\in4}\big(-y\,q^{(1-s)/2};q\big)_\infty\big(-y\,q^{(s+3)/2};q\big)_{k-1}\ \prod_{i\ge1}\prod_{y\in4}\big(1+q^{\,i+(m+1)/2}y^{-1}\big),$$

with $[s+1]_q=(1-q^{s+1})/(1-q)$. The factors $1+yq^{e}$ with $e<0$ are read as $q^{e}y\,(1+y^{-1}q^{-e})$, and their product over $y\in4$ is $q^{4e}\prod_{y'\in\bar4}(1+y'q^{-e})$.

*Proof.* Start from Lemma 7.0 of `PROOF_Z.md` with $\epsilon=+1$, and write $(-1)^{s+1}(q^{(s^2+3s+4)/2}-q^{(s^2+s+2)/2})=(-1)^sq^{(s^2+s+2)/2}(1-q^{s+1})$.
- For $s\ge0$, both $k$ and $m+1-k=k+s+1$ lie in $[1,m]$ and are distinct. So

  $$\frac{(1-q^k)(1-q^{m+1-k})}{(q;q)_{m-2}(1-q^{m-1})(1-q^m)}=\prod_{j\le m,\ j\ne k,m+1-k}(1-q^j)^{-1}.$$

- Likewise $\det_6(1-q^kg)\det_6(1-q^{m+1-k}g)/\prod_j\det_6(1-q^jg)=\prod_{j\ne k,m+1-k}\det_6(1-q^jg)^{-1}$.
- Every remaining factor is a product of $1/(1-q^j)$, $1/\det_6$ or $\prod(1+wq^e)$ with $e\ge0$: each has non-negative coefficients. The negative exponents are handled as stated, using $\prod_{y\in4}y=1$.
- The projection $\pi$ keeps a subset of the weights. $\square$

Check: `residue_check.py` (2). On every computed $(m,k)$ (all $m\le24$), every dominant $\nu$ with $\nu_1\le3$ and both projections, $(-1)^s[\chi_\nu]b(m,k)\ge0$ at every grade.

**Corollary 4 (edge heads as alternating sums of positive terms).** For an edge class ($\delta=0$, $l>0$), $f_0(k)-f_0(m+1-k)=q^{k-1}(1-q^{s+1})$. The factor $1-q^{s+1}$ cancels against the factor $j=s+1$ of $(q;q)_\infty$ in Lemma 3. So

$$E_n(l;l,\nu)=[q^{n-l}]\sum_{m\ge2}(-1)^m\,q^{ml}\,V_m(\nu),\qquad V_m=[\chi_\nu]\pi_{2l}\sum_{1\le k\le m/2}q^{k-1}\,(1-q^{s+1})\,(-1)^s b(m,k),$$

and **every $V_m$ is a manifestly positive series**: a product of Fock-space factors with the $j=s+1$ mode removed from one $(q;q)_\infty$.

So both tight families have a closed alternating form whose terms are explicit products: the spinor, and every edge class with $l>0$. The singlet line ($l=0$) is the conditionally convergent case of `PROOF_Z.md` §7, and Proposition 2 does not cover it as stated. Positivity of the edge heads is therefore equivalent to a statement about one explicit alternating sum of products. The natural tool would be a sign-reversing involution on the Fock states counted by $\bigsqcup_mV_m$, with the even-$m$ states as fixed points. I have not found one; §4 shows that the simple pairings fail.

Check: `residue_check.py` (3) confirms $(-1)^mq^{ml}U^{(0)}_m\ge0$ for the spinor class, for every $m\le24$.

## 4. What was ruled out

Each item is a route that would have given positivity if a simple domination held. Each fails at an explicit place.

1. **Termwise positivity of the residue expansion.** The $m$-terms alternate exactly as $(-1)^m$ (Corollary 4). The leading coefficients for the spinor are $(-1)^m(m-1)$, summing to $q^{5/2}/(1+q)^2$ at lowest order.
   - Pairing $m$ with $m+1$ fails. For the spinor at $n=5$ (doubled grade 9), the terms from $m=2,3,4$ are $4,-7,3$.
   - Grouping by $s=m-2k$ instead gives $E=\sum_s(-1)^s(1-q^{s+1})P_s$ with $P_s\ge0$. But $P_{s+1}\le P_s$ fails (e.g. $P_1>P_0$ from doubled grade 13 on).
   - `residue_check.py` (3) records both failures.
2. **Leibniz in the pole index $k$** (i.e. $|t_k|$ non-increasing for $k\ge2$, which would give $E\ge t_2+t_3\ge0$). This holds for most classes but fails in a core region: 363 of 23 005 classes at $n=70$, all with $2N\le11$.
   - The largest failing $2N$ grows roughly like $n/6$–$n/7$ (`explore_leibniz.py`, `results/leibniz_n70.txt`).
   - So Leibniz/band arguments can cover only $N\gtrsim n/12$, never the core. In the tight classes the $|t_k|$ rise from $k=2$ to a peak near $k\approx7$ and then decay geometrically. At $n=60$ the spinor terms peak at $3.4\times10^{12}$ against $E=2.6\times10^8$.
3. **Heads decreasing along trajectories** ($E_n(N;\lambda)\ge E_{n+1}(N+1;\lambda)$, i.e. concavity of $A$ in $N$, which would give $E\ge\lim=0$). This fails at 1 501 of 23 426 comparisons for $n\le40$, e.g. the spinor class at $n=8$: $E=1\to4$ (`explore_concav.py`, `results/concavity_n40.txt`).
   - Structurally, complete monotonicity in $N$ would need the masses $(-1)^{k-1}\widehat{\mathcal S}_k$ in $H_j=\sum_k(-q^{j})^{k-1}\widehat{\mathcal S}_k$ to be positive. They alternate.
4. **Freeness over $\mathrm{Sym}(q\cdot10)$ (the SO(10) analogue of S19).** If $W^{10}=\big(\sum_nq^nA_n\big)\mathrm{PE}[-q\cdot10]$ were $\ge0$ outside finitely many defects, head positivity would follow from Pieri, as in S19. Note $\mathrm{Res}\,W^{10}_d=W^9_d$.
   - It is not. $W^{10}_d$ has negative entries at every $d$ from 3 to 23. They include the singlet, whose entry does not depend on the chirality choice: $-1,-1,-1,-1,-4,-5,-13,-14,-27$ at $d=7,13,14,15,19,20,21,22,23$, growing.
   - So the Conjecture-C uplift is not free over the mode-1 SO(10) vector (`w10_check.py`, `results/w10_check_d23.txt`).

## 5. Relations between the two tight cases (numerical only)

- Both are edge classes, i.e. series $H_{l+1}(\lambda)$, at $l=\tfrac12$ and $l=0$ (Proposition 1).
- Their ratio $E_{\rm spinor}/E_{\rm singlet}$ is $9.98, 11.06, 12.16, 13.15, 14.03$ at $n=30,40,50,60,70$, roughly linear in $n$. So they share the exponential growth and differ by about one power of $n$.
- The spinor series ($1,0,0,1,1,1,2,3,5,7,10,15,25,\dots$ from $n=3$) has no product form: its Euler exponents turn negative at order 34 (`euler.py`).
- No exact identity between the two was found.

## 6. Next step as stated on 2026-11-27 (first session)

A sign-reversing involution for Corollary 4, matching states of $V_m$ and $V_{m\pm1}$. It was attempted in a follow-up session (§7). The current next step is in §8.

## 7. The search for a sign-reversing involution (follow-up, 2026-11-27)

**Outcome.** No involution was found.
- What was ruled out: every involution that keeps one of the two removed boson modes fixed (§7.3), and every involution that is local in the block index $(m,k)$ (§7.4).
- What was found: $\Psi_l$, the whole alternating sum taken as an SO(6) character, is an SO(6) character that is non-negative (numerically, at every weight tested). Its components off the heads are, by parabolic BGG, minus the untruncated pole sum outside the truncation (§7.1–7.2). So equivariance gives no obstruction. But a proof by involution must also prove a second sign rule (S), which is new and is not implied by head positivity.

Notation: $V_m^{\rm full}=\pi_{2l}\sum_{k\le m/2}q^{k-1}(1-q^{s+1})|b(m,k)|$, the SO(6) character before $[\chi_\nu]$, and

$$\Psi_l=\sum_{m\ge2}(-1)^mq^{ml}\,V_m^{\rm full}=\sum_\nu\Psi_l(\nu)\,\chi_\nu .$$

### 7.1 Proposition 5 (what $\Psi_l$ is, at every SO(6) weight)

For $l>0$ and every dominant SO(6) weight $\nu$ of the parity of $l$:
- if $\nu_1\le l$, then $\Psi_l(\nu)=E(l;l,\nu)$, the edge head (Proposition 2, Corollary 4);
- if $\nu_1>l$, then $\Psi_l(\nu)=\epsilon(w)\,G_l(\lambda')$, where $\lambda'+\rho_8=w^{-1}\big((l,\nu)+\rho_8\big)$ is the dominant $D_4$ rearrangement. If that rearrangement is singular, $\Psi_l(\nu)=0$.

*Proof.* Proposition 2's derivation never used $\nu_1\le l$. It computes $[x^l\chi_\nu]K_8\big(\sum_k(-1)^kq^{(k-1)l}\mathcal S_k\big)$ for every $\nu$. For an SO(8) character $\chi$ and non-dominant $(l,\nu)$, Kostant's parabolic BGG formula $K_8\chi_\lambda=\sum_{w\in W^P}\epsilon(w)\,x^{(w\cdot\lambda)_1}\chi_{(w\cdot\lambda)'}$ gives $[x^l\chi_\nu]K_8\chi=\epsilon(w)\,m_{\lambda'}(\chi)$, with exactly one $w$ when $(l,\nu)+\rho_8$ is regular. Here $m_{\lambda'}$ of the alternating sum at exponent $l$ is $G_l(\lambda')$. $\square$

When $\nu_1\ge l+2$ and $\nu_2+1<l+3$, the rearrangement is $\lambda'=(\nu_1-1;\,l+1,\nu_2,\nu_3)$ with $\epsilon=-1$. So $l_2(\lambda')>l$ and $l_3(\lambda')=l+1$: $\lambda'$ is outside the truncation, with $N=l<l_3$.

Check: `probe_bgg.py 18 18` → `results/probe_bgg_G18.txt`. For $2l=1,2,3$ and every non-dominant $\nu$ with $\nu_1\le5$, the residue-side $\Psi_l(\nu)$ equals $\epsilon(w)G_l(\lambda')$, computed from the $\mathcal S_k$ cache in its exact region, at every doubled grade $\le18$: **216 of 216 agree**. Examples: $2l=1$, $\nu=(\tfrac72,\tfrac12,\pm\tfrac12)$ and $(\tfrac92,\tfrac12,\tfrac12)$ are non-zero ($1,2$ at doubled grades 15, 17).

### 7.2 Observed sign rule (S) outside the truncation, and the support of $\Psi_l$

**(S), observed.** The untruncated pole sum is never positive on classes with $l_3(\lambda)>N$:

$$G_N(\lambda)\le0\qquad\text{whenever } l_3(\lambda)>N,\ 2N\ge1.\qquad(\mathrm S)$$

- `probe_l3.py 70 30` (`results/probe_l3_n30.txt`): for $n\le30$ and every $(n,N,\lambda)$ whose coefficients all lie in the exact region of the cache, there are 2 915 cases. Of these, 1 819 are negative, **0 positive**, and the rest 0.
- For comparison, on $l_3\le N<l_2$ (also outside the truncation) the sum has both signs: 8 789 positive, 318 negative.
- By Proposition 5, (S) is equivalent to $\Psi_l(\nu)\ge0$ at the non-dominant $\nu$ whose partner has $l_3=l+1$.
- So **$\Psi_l$ is non-negative in full** wherever tested. A weight-level, SO(6)-equivariant sign-reversing involution is therefore not excluded by any sign.
- But its fixed points would also carry the out-of-truncation part $-G_l(\lambda')$. **An involution proof would prove head positivity and (S) together.**
- (The first version of `probe_l3.py` read classes with $l_2>N$ outside the cache's exact region and reported non-zero values of both signs. That was a region artifact; the script now filters to the exact region.)

**Vanishing in a strip.** For $l<\nu_1\le l+2$ the partner has $l_2(\lambda')=l_3(\lambda')=l+1$ or is singular, and there $\Psi_l(\nu)=0$ exactly.
- `involution_check.py 30 14` (a) checks this for $2l=1..4$, every non-dominant $\nu$ with $\nu_1\le3$ (71 weights), at every doubled grade $\le30$. It also checks that all 29 dominant $\nu$ give $\Psi_l\ge0$.
- Beyond the strip $\Psi_l$ is non-zero (§7.1). So the strip vanishing is the statement $G_N(\lambda)=0$ on $l_2=l_3=N+1$, not a general support property.

### 7.3 Involutions that keep one removed boson mode fixed are impossible

Changing $m$ by one changes $k+k'=m+1$ by one, where $k'=k+s+1$. The two canonical toggles each keep one removed mode fixed:
- (i) $k$ fixed, $k'\to k'\pm1$ (i.e. $s\to s\pm1$);
- (ii) $k'$ fixed, $k\to k\pm1$.

An involution of type (i) needs every fixed-$k$ block $\sum_{s\ge0}(-1)^sq^{(2k+s)l+k-1}(1-q^{s+1})|b_{k,s}|(\nu)$ to be $\ge0$; type (ii) needs the same for fixed-$k'$ blocks. Both fail, `involution_check.py 30 14` (b):

| class | fixed $k$: first negative block (doubled grade, value) | fixed $k'$ |
|---|---|---|
| spinor $(\tfrac12;\tfrac12,\tfrac12,\tfrac12)$ | $k=1$: (9, −1) | $k'=3$: (7, −1) |
| spinor $(\tfrac12;\tfrac12,\tfrac12,-\tfrac12)$ | $k=1$: (13, −2) | $k'=3$: (7, −1) |
| $(1;0,0,0)$ | $k=1$: (12, −1) | $k'=3$: (10, −2) |
| $(1;1,0,0)$ | $k=1$: (14, −2) | $k'=3$: (10, −1) |
| $(\tfrac32;\tfrac12,\tfrac12,\tfrac12)$ | $k=1$: (25, −4) | $k'=3$: (13, −1) |
| $(\tfrac32;\tfrac32,\tfrac12,\tfrac12)$ | $k=1$: (23, −2) | $k'=3$: (15, −1) |
| $(2;0,0,0)$ | none to grade 30 | $k'=3$: (16, −2) |

So type (i) fails for six of the seven classes, and type (ii) fails for all seven.

### 7.4 Any involution must be non-local in $(m,k)$

`involution_check.py` (c) lists the spinor $\nu=(\tfrac12,\tfrac12,\tfrac12)$ block by block. At doubled grade 9 ($n=5$, head 0) the contributions are $(2,1){:}\,2$, $(3,1){:}\,-4$, $(4,1){:}\,1$, $(4,2){:}\,1$.
- The four negative states, all from block $(3,1)$ ($k=1$, $k'=3$), must be matched with $(2,1)$ ($k'$ moves down), with $(4,1)$ ($k'$ moves up) and with $(4,2)$ ($k$ moves up, $k'$ fixed).
- So the matching uses both toggle types inside a single block, chosen state by state.
- At higher grades the column sums over $k$ form a unimodal profile in $m$, e.g. $364,-1264,1997,-1951,1357,-728,311,-106,23,-5$ at doubled grade 23. This is $(1-1)^N$-like cancellation spread over all $m$.

**Product factorization in $X$ (ruled out).** With $X$ counting $m$, $F_\nu(X)=\sum_m(-X)^mV_m(\nu)$. Multiplying by $(-Xq^{1/2};q)_\infty^4$ removed every negative coefficient for $\nu=(\tfrac12,\tfrac12,\tfrac12)$ up to doubled grade 24. At grade 30 three negatives appear, and other $\nu$ never worked (`involution_check.py` (d)). Not pursued.

### 7.5 What this means

- The cancellation in Corollary 4 is not a local sign-reversing involution compatible with the product structure.
- It is an Euler-characteristic-type cancellation: $\Psi_l$ is the $x^l$-slice of $K_8$ (a parabolic BGG transform) applied to the alternating pole sum.
- The natural framework is therefore cohomological: a complex whose terms are the products $V_m^{\rm full}$, whose Euler characteristic is $\Psi_l$, and whose cohomology sits in one degree. That would give head positivity and (S) at once. Nothing here constructs it.

## 8. Most promising next step (after §7)

1. **Prove or break (S) further out.** (S) is a single-sign statement on an explicit region. Check it to $n=70$ with a cache whose exact region covers $l_2>N$; `positivity_scan/sk_region.py` would need the region widened. A counterexample would also rule out every involution or cohomology proof of the kind in §7.5, because the fixed points must carry $-G_l(\lambda')$.
2. **Look for the complex.** The $V_m^{\rm full}$ are products of Koszul-type factors: removed bosons and fermion windows. A Koszul or BGG complex on the SO(8) side whose $x^l$-slice reproduces $\sum_m(-1)^mq^{ml}V_m^{\rm full}$ would be the right object. `PROOF_A_B.md` §4.4 already suggested a rank-up contour argument with an SO(10) Weyl reflection.
3. The singlet line ($l\to0$) and the heads with $\delta\ge1$ were **not attempted**, since the brief made them conditional on step 1 succeeding.
