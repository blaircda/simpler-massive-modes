# Positivity of the pole-sum heads: reformulations, a positive-term expansion, and obstructions

2026-11-27. Side session of the orchestrator. Notation from [`../STATUS.md`](../STATUS.md), [`../PROOF_A_B.md`](../PROOF_A_B.md) and [`../PROOF_Z.md`](../PROOF_Z.md). Every claim below has an executed check, listed in [`STATUS.md`](STATUS.md).

**Positivity is not proved here.** What is proved:
- an exact reformulation in terms of one series per class (Proposition 1);
- an exact residue expansion of every head with $l_2>0$ (Proposition 2);
- the sign of every residue term (Lemma 3). So each edge head is an alternating sum $\sum_m(-1)^m q^{ml}V_m$ whose terms $V_m$ are manifestly positive SO(6) Fock-type series (Corollary 4).

Four natural routes to positivity are ruled out by explicit counterexamples (§4).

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

## 6. Most promising next step

**Corollary 4 turns edge positivity into a combinatorial statement.** $\sum_m(-1)^mq^{ml}V_m\ge0$, where every $V_m$ is an explicit product of Fock factors: SO(6) bosons with two modes removed, $4$ and $\bar4$ fermions on explicit mode sets, and scalar $1/(1-q^j)$ with explicit omissions.
- A sign-reversing involution would prove positivity of every edge head with $l>0$. It would match the states of $V_{m}$ and $V_{m\pm1}$, whose mode sets differ by shifting $k$ or $s$ by one. Edge positivity is necessary for existence, and it covers the spinor.
- The analogous statement for $\delta\ge1$ needs the sign of $f_\delta(k)-f_\delta(m+1-k)$, which is mixed. Proposition 1 offers a fallback for existence: only $H_{l+\delta+1}\ge0$ is needed, which is a sum of heads.
- The singlet line needs the $l\to0$ limit of the same expansion, presumably via the diagonal regrouping of `PROOF_Z.md` §7.1.
