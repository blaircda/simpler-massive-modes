# Positivity of the pole-sum heads: reformulations, a positive-term expansion, and obstructions

2026-11-27. Side session of the orchestrator. Notation from [`../STATUS.md`](../STATUS.md), [`../PROOF_A_B.md`](../PROOF_A_B.md) and [`../PROOF_Z.md`](../PROOF_Z.md). Every claim below has an executed check, listed in [`STATUS.md`](STATUS.md).

**Positivity is not proved here.** What is proved:
- an exact reformulation in terms of one series per class (Proposition 1);
- an exact residue expansion of every head with $l_2>0$ (Proposition 2);
- the sign of every residue term (Lemma 3). So each edge head is an alternating sum $\sum_m(-1)^m q^{ml}V_m$ whose terms $V_m$ are manifestly positive SO(6) Fock-type series (Corollary 4).

Four natural routes to positivity are ruled out by explicit counterexamples (§4).

A follow-up session (§7) searched for a sign-reversing involution for Corollary 4. None was found.
- *Ruled out:* involutions that keep a removed mode fixed, and block-local involutions.
- *Proved (Proposition 5):* the alternating sum $\Psi_l$, as a full SO(6) character, equals the edge heads at dominant $\nu$, and $\epsilon(w)=(-1)^j$ times the untruncated pole sum outside the truncation elsewhere. Here $j\in\{1,2,3\}$ is the position that the $x$-coordinate takes in the dominant rearrangement (corrected 2026-11-29; the first version had $\epsilon=-1$ throughout).
- *Refuted:* the sign rule (S), $G_N(\lambda)\le0$ for $l_3>N$, fails at $n=19$ (data run, 2026-11-28).
- *Observed, post hoc:* (S′), $\epsilon(w)G_N(\lambda')\ge0$ on the BGG image, i.e. $\Psi_l\ge0$ as a full SO(6) character. (Correction 2026-11-29: by Corollary D, §7.2 below, (S′) is $A_n\ge0$ at dominant wall weights and so is implied by head positivity.)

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
- What was found: $\Psi_l$, the whole alternating sum taken as an SO(6) character, is an SO(6) character that is non-negative (numerically, at every weight tested). Its components off the heads are, by parabolic BGG, $(-1)^j$ times the untruncated pole sum outside the truncation (§7.1–7.2). So equivariance gives no obstruction. But a proof by involution must also prove a second sign statement (S′). ~~It is new and is not implied by head positivity.~~ (Correction 2026-11-29: by Corollary D, §7.2, (S′) is $A_n\ge0$ at dominant wall weights, so head positivity implies it.)
- Correction 2026-11-29: the first version of this section took $\epsilon(w)=-1$ and stated the sign rule as (S), $G_N\le0$ on $l_3>N$. (S) is false (§7.2). The sign is $\epsilon(w)=(-1)^j$ (§7.1), and the statement an involution needs is (S′).

Notation: $V_m^{\rm full}=\pi_{2l}\sum_{k\le m/2}q^{k-1}(1-q^{s+1})|b(m,k)|$, the SO(6) character before $[\chi_\nu]$, and

$$\Psi_l=\sum_{m\ge2}(-1)^mq^{ml}\,V_m^{\rm full}=\sum_\nu\Psi_l(\nu)\,\chi_\nu .$$

### 7.1 Proposition 5 (what $\Psi_l$ is, at every SO(6) weight)

*Corrected 2026-11-29.* The first version stated $\epsilon(w)=-1$ "in the main case". That is the $j=1$ case below only. The sign is $\epsilon(w)=(-1)^j$.

For $l>0$ and a dominant SO(6) weight $\nu$ of the parity of $l$, put

$$v=(l,\nu)+\rho_8=(l+3,\ \nu_1+2,\ \nu_2+1,\ \nu_3).$$

Since $\nu$ is dominant, $\nu_1+2>\nu_2+1>|\nu_3|$.

**Proposition 5.**
1. If $\nu_1\le l$, then $\Psi_l(\nu)=E(l;l,\nu)$, the edge head (Proposition 2, Corollary 4).
2. If $\nu_1>l$ and $l+3\in\{\nu_1+2,\ \nu_2+1,\ |\nu_3|\}$ ($v$ singular), then $\Psi_l(\nu)=0$.
3. Otherwise there is exactly one $j\in\{1,2,3\}$ such that $l+3$ sits in position $j$ of the decreasing rearrangement of $|v|$:
   - $j=1$: $\nu_1+2>l+3>\nu_2+1$;
   - $j=2$: $\nu_2+1>l+3>|\nu_3|$;
   - $j=3$: $|\nu_3|>l+3$.

   Then

   $$\Psi_l(\nu)=(-1)^j\,G_l(\lambda'),$$

   where $\lambda'+\rho_8$ is the dominant $W(D_4)$-rearrangement of $v$:
   - $j=1$: $\lambda'=(\nu_1-1;\ l+1,\ \nu_2,\ \nu_3)$;
   - $j=2$: $\lambda'=(\nu_1-1;\ \nu_2-1,\ l+2,\ \nu_3)$;
   - $j=3$: $\lambda'=(\nu_1-1;\ \nu_2-1,\ |\nu_3|-1,\ \mathrm{sgn}(\nu_3)(l+3))$.
4. The map $\nu\mapsto\lambda'$ is a bijection from the regular $\nu$ with $\nu_1>l$ onto the **BGG image**

   $$I_l=\{\lambda':\ l_2'>l\ \text{and}\ (l_3'=l+1\ \text{or}\ l_4'=l+2\ \text{or}\ |l_5'|=l+3)\}.$$

   Classes with $l_2'>l$ outside $I_l$, in particular every class with $l_3'\le l$, receive no component of $\Psi_l$.

*Proof.*
- *Step 1 (no dominance needed).* Proposition 2's derivation never used $\nu_1\le l$. For every $\nu$ it computes $\Psi_l(\nu)=[x^l\chi_\nu]\,K_8\,\mathcal G_l$, where

  $$\mathcal G_l=\sum_{k\ge2}(-1)^kq^{(k-1)l}\mathcal S_k=\sum_{\lambda'}G_l(\lambda')\,\chi_{\lambda'},$$

  the sum running over SO(8) dominant $\lambda'$. Part 1 is Corollary 4.
- *Step 2 (Kostant).* By the parabolic BGG (Kostant) formula, for an SO(8) dominant $\lambda'$,

  $$K_8\chi_{\lambda'}=\sum_{w\in W^P}\det(w)\,x^{(w(\lambda'+\rho_8)-\rho_8)_0}\,\chi^{(6)}_{(w(\lambda'+\rho_8)-\rho_8)'}.$$

  Here $W^P$ is the set of $w\in W(D_4)$ for which $w(\lambda'+\rho_8)$ is $D_3$-dominant in coordinates $1,2,3$, and $\det(w)=(-1)^{\ell(w)}$.
  - Since $\rho_8$ restricted to coordinates $1,2,3$ is $\rho_6=(2,1,0)$, the monomial $x^l\chi_\nu$ occurs in $K_8\chi_{\lambda'}$ iff $v=w(\lambda'+\rho_8)$ for some $w$. Its coefficient is then $\det(w)$.
  - $W(D_4)$ acts simply transitively on the regular elements of an orbit. So if $v$ is regular, $\lambda'+\rho_8$ is the unique dominant element of $W(D_4)v$, and $w$ is unique.
  - If $v$ is singular, no $\lambda'$ contributes. This is part 2. Otherwise $\Psi_l(\nu)=\det(w)\,G_l(\lambda')$.
- *Step 3 (the sign).* $W(D_4)$ is the group of signed permutations of the four coordinates with an even number of sign changes. Its reflections are $s_{e_a-e_b}$ (a transposition, determinant $-1$) and $s_{e_a+e_b}$ (a transposition composed with negating both coordinates, determinant $-1$). Hence $\det(w)$ is the determinant of $w$ as a signed permutation matrix.
  - Coordinates $0,1,2$ of $v$ are positive, and $|v_3|=|\nu_3|<\nu_2+1$. Making $v$ dominant means inserting $l+3$ into the decreasing sequence $(\nu_1+2,\nu_2+1,|\nu_3|)$ at position $j$.
  - $j=1,2$: $w^{-1}$ is the $(j+1)$-cycle that moves coordinate 0 to position $j$ and shifts positions $1,\dots,j$ down by one. The last coordinate, $\nu_3$, is untouched and keeps its sign. Its determinant is $(-1)^j$.
  - $j=3$: the 4-cycle gives $(\nu_1+2,\nu_2+1,\nu_3,l+3)$. If $\nu_3\ge0$ this is dominant. If $\nu_3<0$ it is not, since coordinate 2 is negative. One then composes with the sign change of coordinates 2 and 3, giving $(\nu_1+2,\nu_2+1,|\nu_3|,-(l+3))$. That sign change is $s_{e_2-e_3}s_{e_2+e_3}$, with determinant $+1$. Either way $\det(w)=(-1)^3=-1$.
  - Subtracting $\rho_8=(3,2,1,0)$ gives the three formulas for $\lambda'$. This is part 3.
- *Step 4 (the image).* Let $l_2'>l$ and $y=\lambda'+\rho_8$. Then $y_0=l_2'+3>l+3$, so $\lambda'$ comes from a non-dominant $\nu$ iff $l+3=|y_j|$ for some $j\in\{1,2,3\}$. That $j$ is unique, because $y_1>y_2>|y_3|$, and $\nu$ is recovered by inverting step 3.
  - If $l_3'\le l$, then $|y_j|\le y_1=l_3'+2<l+3$ for every $j\ge1$, so $\lambda'\notin I_l$. This is part 4. $\square$

**What the first version got wrong.** For $\nu_2+1<l+3$ (e.g. every $\nu$ with $\nu_2\le l+1$), the class is $j=1$ and $\epsilon=-1$. The text called this "the main case" and then used $\epsilon=-1$ for all $l_3'>l$, which led to (S) in §7.2. The check script `probe_bgg.py` computed the sign as the parity of the sorting permutation, ignoring paired sign changes. That is $\det(w)$, so its 216/216 agreement stands. All of its non-zero cases were $j=1$, which is why the slip went unnoticed. Its docstring says "$-G$"; the code uses $\det(w)$.

**Checks.**
- `probe_bgg.py 18 18` → `results/probe_bgg_G18.txt`. For $2l=1,2,3$ and every non-dominant $\nu$ with $\nu_1\le5$, the residue-side $\Psi_l(\nu)$ equals $\det(w)G_l(\lambda')$, computed from the $\mathcal S_k$ cache in its exact region, at every doubled grade $\le18$: **216 of 216 agree** (non-zero cases: $j=1$ only).
- `check_bgg_sign.py` → `results/check_bgg_sign.txt` (2026-11-29). This covers every class $j=1,2,3$ at $2l=1,2,3$, with both signs of $\nu_3$ for $j=3$.
  - It constructs $w$ explicitly as a signed permutation matrix and checks $\det(w)=(-1)^j$.
  - It compares the residue route ($\Psi_l(\nu)$ from `../data_run/tight.py --which custom`, no $\mathcal S_k$) with the pole route ($G_l(\lambda')$ from the $\mathcal S_k$ builds of the data run and of F46) at every common level.
  - Examples: $j=2$, $\Psi_{1/2}(\tfrac92,\tfrac92,\tfrac12)=2,6,14,28=+G$ at $n=19..22$; $j=3$, $\Psi_{1/2}(\tfrac{11}2,\tfrac{11}2,\tfrac{11}2)=1,6,12=-G(\tfrac92,\tfrac92,\tfrac92,\tfrac72)$ at $n=35..37$.

### 7.2 The sign rule (S) is false; the corrected statement (S′)

**(S), as first stated: refuted.** The first version of this section claimed

$$G_N(\lambda)\le0\qquad\text{whenever } l_3(\lambda)>N,\ 2N\ge1.\qquad(\mathrm S)$$

- Its evidence was `probe_l3.py 70 30` (`results/probe_l3_n30.txt`): 2 915 cases, 1 819 negative, 0 positive. All were in the exact region of the $n_{\max}=70$ cache. That region allows only small $l_2$ at given $N$; for $2N=1$ at $n=19$ it allows doubled $l_2\le3$.
- **Counterexample** (data run 2026-11-28, pre-registered test, `../data_run/STATUS.md`): $n=19$, $N=\tfrac12$, $\lambda=(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$, $G=+2$. Per pole, $k=2..7$: $+2,-42,+74,-44,+14,-2$. It was recomputed independently with `../sk_fast.py`.
  - This $\lambda$ has $l_4=N+2$, so it is $j=2$. Proposition 5 gives $\Psi_{1/2}(\tfrac92,\tfrac92,\tfrac12)=+G=+2\ge0$, and the residue route gives the same value (`check_bgg_sign.py`).
- **Why (S) was the wrong statement.** It was read off Proposition 5 with $\epsilon=-1$ throughout. With the correct sign, (S) lumps together three different things:
  - on $j=1,3$ it is the sign $\Psi_l\ge0$ needs;
  - on $j=2$ it is the opposite sign;
  - on $l_3>N$ outside $I_N$ it constrains classes that do not enter $\Psi_l$ at all.

  The data run found positives on $j=2$ (from $n=19$) and outside the image (from $n=20$).

**(S′), post hoc** (data run 2026-11-28; pre-registered test on a new region in `STATUS.md`):

$$(-1)^j\,G_N(\lambda')\ge0\qquad\text{for every }\lambda'\in I_N,\ 2N\ge1.\qquad(\mathrm S')$$

- By Proposition 5, (S′) says exactly that $\Psi_l(\nu)\ge0$ at every non-dominant $\nu$. Together with head positivity, it says $\Psi_l\ge0$ as a full SO(6) character.
- Evidence:
  - data run Tier W ($n\le60$, $\Delta=16$): 0 violations among 100 929 exact image cases;
  - data run Tier F ($n\le30$, full ball): 0 among 14 352;
  - data run (P80) build, $\Delta=0$ region: 0 violations;
  - pre-registered Tier F to $n=46$ (full ball, 2026-11-29): 0 violations among 68 354 image cases, 29 933 of them in a region not examined before. $j=3$ is non-trivial there for the first time: 246 negatives, 0 positives. Details are in `STATUS.md`.
- So a weight-level, SO(6)-equivariant sign-reversing involution is not excluded by any sign. But its fixed points would also carry the out-of-truncation part $(-1)^jG_l(\lambda')$. **An involution or cohomology proof would prove head positivity and (S′) together.** ~~(S′) is not implied by head positivity.~~
- **Correction 2026-11-29 (Corollary D, [`../review/REVIEW.md`](../review/REVIEW.md) §2.2).** Extend $A_n$ to all SO(10) weights by $W(D_5)$ antisymmetry in $\rho_{10}$-shifted coordinates, calling the extension $f_n$. Then $G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda')$ for every $l_2'>N$. The proof sketch combines Prop. 1, the GL(2) swap $H_j(l;\nu)=-q^{l-j}H_l(j;\nu)$ (odd under $s_{\varepsilon_1-\varepsilon_2}$) and Prop. 5's Kostant step (odd under $W(D_4)$); it needs $2N\ge1$ for convergence. *(Superseded 2026-12-04: §7.2a proves the case $N=0$ too, Step 2′.)* It is verified on all 375 864 F46 cases, $N=0$ included (`../review/d5_dictionary_check.py`). On the image the second term is singular, so $(-1)^jG=A_n(\mu)$ at a dominant weight on the wall $\mu_2=\mu_3$, $\mu_3=\mu_4$ or $\mu_4=|\mu_5|$ ($j=1,2,3$). **So (S′) is implied by head positivity**, and so is $\Psi_l\ge0$ as a full character, which reduces to the edge heads plus that sub-case. ~~Writing out the convergence details is still to do.~~ (2026-12-04: full proof, $N=0$ included, in §7.2a below.)
- Classes with $l_2>N$ outside $I_N$ have both signs. They are irrelevant to Corollary 4.
- The $N=0$ family ($l=0$, outside Propositions 2 and 5, which assume $l>0$) shows the same pattern in the data run: $(-1)^jG\ge0$ on its image, both signs outside it.

**Vanishing in a strip.** For $l<\nu_1\le l+2$ the partner has $l_2(\lambda')=l_3(\lambda')=l+1$ or is singular, and there $\Psi_l(\nu)=0$ exactly.
- `involution_check.py 30 14` (a) checks this for $2l=1..4$, every non-dominant $\nu$ with $\nu_1\le3$ (71 weights), at every doubled grade $\le30$. It also checks that all 29 dominant $\nu$ give $\Psi_l\ge0$.
- Beyond the strip $\Psi_l$ is non-zero (§7.1). So the strip vanishing is the statement $G_N(\lambda)=0$ on $l_2=l_3=N+1$, not a general support property.

### 7.2a Corollary D: full proof (2026-12-04, audit follow-up)

**Status: proved, for every $N\ge0$ ($N=0$ included).** This writes out the sketch of [`../review/REVIEW.md`](../review/REVIEW.md) §2.2, following the gap list of `AUDIT_0312.md` §3.4. Checks are in [`../../audit_followup/proofs/`](../../audit_followup/proofs/STATUS.md).

*Notation.* For an SO(10) weight $(N;\lambda)$ put $u=(N+4,\ l_2+3,\ l_3+2,\ l_4+1,\ l_5)=(N;\lambda)+\rho_{10}$. If $u$ is $W(D_5)$-regular, let $w$ sort it to dominant form and put $f_n(N;\lambda)=\det(w)\,A_n(wu-\rho_{10})$; otherwise $f_n(N;\lambda)=0$. As in §7.1, $\det(w)$ is the determinant of $w$ as a signed permutation matrix. $G^{(n)}_N(\lambda')=[q^{n-N}]\,G_N(\lambda')$.

**Corollary D.** For every $n$, every $N\ge0$ and every SO(8)′-dominant $\lambda'$ with $l_2'>N$ and $l_2'\equiv N\pmod 1$:

$$G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda').$$

**Definitions.** Fix $j>-\tfrac12$.
- For a class $\lambda$ with $l_2\equiv j\pmod1$, let $H_j(\lambda)=-\sum_{k\ge1}(-1)^kq^{(k-1)j}\widehat{\mathcal S}_k(\lambda)$, the series of §1, now for every such $j$, including $j<l_2$. It is a formal series, since $\widehat{\mathcal S}_k$ has valuation $\ge e_k\ge k/2$ and $(k-1)j+k/2\to\infty$.
- Prop. 1(2) is algebraic, so $G_N=H_{N+1}-H_N$ for every $N\ge0$.
- Let $\mathcal H_j=\sum_\lambda H_j(\lambda)\chi_\lambda$, the sum over the SO(8)′ classes with $l_2\equiv j$. For $l\equiv j$, $l>-\tfrac12$ and $\nu$ SO(6)-dominant (no condition $\nu_1\le l$), put

$$\mathbb H_j(l,\nu)=[x^l\chi_\nu]\,K_8\,\mathcal H_j .$$

- At SO(8)-dominant $(l,\nu)$, parabolic BGG gives $\mathbb H_j(l,\nu)=H_j(l,\nu)$.

**Step 0 (residue form; no dominance needed).** For $l>-\tfrac12$ and every $\nu$,

$$\mathbb H_j(l,\nu)=\sum_{k\ge1}\ \sum_{m\ge\max(k,2)}q^{(k-1)j+(m-k+1)l}\,[\chi_\nu]\,a_{m,k},\qquad a_{m,k}=\pi_{2l}\big(\zeta_mW_k(q^{-m})\big),$$

with $k$ summed outside. This is the computation in the proof of Prop. 2, which, as Prop. 5 step 1 notes, never used $\nu_1\le l$. By §2 of `PROOF_Z.md` and Lemma Z2 (valid for every $l>-\tfrac12$ and every SO(6) weight),

$$[x^l\chi_\nu]K_8\widehat{\mathcal S}_k=-(-1)^kq^{-(k-1)l}\sum_mq^{ml}[\chi_\nu]a_{m,k}.$$

Multiply by $-(-1)^kq^{(k-1)j}$ and sum over $k$.

**Step 1 (Kostant step on $\mathcal H_j$).** This is Prop. 5 step 2 with $\mathcal G_l$ replaced by the SO(8)′ character $\mathcal H_j$, at fixed $j$. Let $v=(l+3,\nu_1+2,\nu_2+1,\nu_3)$.
- If $v$ is $W(D_4)$-singular, then $\mathbb H_j(l,\nu)=0$.
- Otherwise $\mathbb H_j(l,\nu)=\det(w')\,H_j(\lambda'')$, where $\lambda''+\rho_8=w'v$ is dominant.

All entries of $\lambda''$ have the integrality of $l$, so $l_2''\equiv j$.

**Step 2 (GL(2) swap, $j,l>0$, unrestricted $\nu$).** For $j,l>0$ with $j\equiv l$ and every $\nu$,

$$\mathbb H_j(l,\nu)=-q^{\,l-j}\,\mathbb H_l(j,\nu).$$

This is `../complex/NOTE.md` §4(b). Prop. 2 itself covers only $j\ge l>0$, $\nu_1\le l$.

*Proof.* Write $k'=m+1-k$, so the exponent in Step 0 is $(k-1)j+k'l$.
- *Convergence.* Fix a compact set of $q$ in $0<|q|<1$. Corollary 7.0 gives $|a_{m,k}|\le C$ on the torus, so $|[\chi_\nu]a_{m,k}|\le C$ (Weyl integration against $\bar\chi_\nu$, with $\int|\chi_\nu|^2=1$). For $1\le k\le m$, $(k-1)j+(k'-1)l\ge(m-1)\min(j,l)$. Hence

  $$\sum_{m\ge2}\sum_{k=1}^m|q|^{(k-1)j+k'l}\,|[\chi_\nu]a_{m,k}|\le C\sum_m m\,|q|^{\,l+(m-1)\min(j,l)}<\infty .$$

  The same bound with $j\leftrightarrow l$ holds for $\mathbb H_l(j,\nu)$.
- *Reordering.* Both double series converge absolutely. So each equals its $m$-outer sum.
- *Reflection.* At fixed $m$, substitute $k\to k'$ (a bijection of $\{1,\dots,m\}$) and use Lemma Z3, $a_{m,k'}=-a_{m,k}$ (it holds at both roots, hence after $\pi_{2l}$):

  $$\sum_kq^{(k-1)j+k'l}a_{m,k}=-q^{\,l-j}\sum_kq^{(k-1)l+k'j}a_{m,k}.$$

- *Conclusion.* The right side, summed over $m$, is $-q^{l-j}$ times the residue form of $\mathbb H_l(j,\nu)$. The projection is the same, because $j\equiv l$. The identity of analytic functions on a punctured disc gives the identity of formal series, as in Theorem A step 8. $\square$

**Step 2′ (the swap at $j=0$).** For integer $l\ge1$ and every tensor $\nu$,

$$\mathbb H_0(l,\nu)=-q^{\,l}\,\mathbb H_l(0,\nu).$$

*Proof.* Here $|a_{m,k}|\le C$ is not enough, since there is no decay in $m$ at $j=0$. Use the sharper bound of Corollary 7.0(i), $|a_{m,k}|=|b_{k,m-2k}|\le C|q|^{|m-2k|/2}$.
- *Left side.* The exponent is $k'l=(m-k+1)l$. For $l\ge1$, $(m-k)l+\tfrac{|m-2k|}2\ge\tfrac m2$, so the terms are $\le C|q|^{l+m/2}$.
- *Right side.* The exponent is $(k-1)l$, and $(k-1)l+\tfrac{|m-2k|}2\ge\tfrac m2-1$, so the terms are $\le C|q|^{m/2-1}$.
- Both double series therefore converge absolutely, since $\sum_m m|q|^{m/2}<\infty$. The reflection step is then the same as in Step 2. $\square$

At $\nu=0$, Step 2′ reads $H_0(l;0)=-q^lH_l(0)$, so $[q^n]H_0(l;0)=-A_{n-1}(l-1;0)$ by Prop. 1(3).

*Where it stops.* At $(j,l)=(0,0)$ neither bound decays. This is the singlet line, where the order of summation matters (`PROOF_Z.md` §7: the $k$-outer sum is $\sum_s(s+1)\alpha_s$ and the $m$-outer sum is 0).

**Lemma D′.** Take $n\ge1$, an SO(8)′-dominant $\lambda$, and $j>-\tfrac12$ with $j\equiv l_2$ and $(j,\lambda)\ne(0,0)$. Then

$$[q^{\,n-j+1}]\,H_j(\lambda)=f_n(j-1;\lambda).$$

*Proof.* Put $N=j-1$, so $u=(j+3,l_2+3,l_3+2,l_4+1,l_5)$.
- *(i) $j\ge l_2+1$.* $(N;\lambda)$ is SO(10)-dominant, $f_n=A_n$, and this is Prop. 1(3).
- *(ii) $j=l_2$.* Then $\lambda\ne0$. By Prop. 1(1) (Theorem Z), $H_{l_2}(\lambda)=0$. Also $u_1=u_2$, so $u$ is singular and $f_n=0$.
- *(iii) $j<l_2$.* Then $l_2>0$, and $j\ge0$ or $j\ge\tfrac12$. The steps:
  - By Step 2 ($j>0$) or Step 2′ ($j=0$, which forces $l_2\ge1$), $H_j(\lambda)=\mathbb H_j(l_2,\nu)=-q^{l_2-j}\,\mathbb H_{l_2}(j,\nu)$, with $\nu=(l_3,l_4,l_5)$.
  - By Step 1, $\mathbb H_{l_2}(j,\nu)=\det(w')H_{l_2}(\lambda'')$, where $\lambda''+\rho_8$ is the $W(D_4)$-sort of $(j+3,l_3+2,l_4+1,l_5)$; or it is $0$ if that vector is singular.
  - So $[q^{n-j+1}]H_j(\lambda)=-\det(w')\,[q^{\,n-l_2+1}]H_{l_2}(\lambda'')$.
  - Now $l_2''+3=\max(j+3,\,l_3+2)\le l_2+2$, so $(l_2-1;\lambda'')$ is SO(10)-dominant. By (i) the coefficient is $-\det(w')\,A_n(l_2-1;\lambda'')$.
  - *The $W(D_5)$ sorting.* Sorting $u$ means first applying $s_{\varepsilon_1-\varepsilon_2}$, giving $(l_2+3,\,j+3,\,l_3+2,\,l_4+1,\,l_5)$, then $w'$ on coordinates 2–5. The first entry, $l_2+3$, already exceeds every other entry. So $w=w's_{\varepsilon_1-\varepsilon_2}$, $\det(w)=-\det(w')$, and $wu-\rho_{10}=(l_2-1;\lambda'')$.
  - If the tail is singular, so is $u$, and both sides vanish. Hence the coefficient is $f_n(j-1;\lambda)$. $\square$

*Proof of Corollary D.* By Prop. 1(2), $G_N(\lambda')=H_{N+1}(\lambda')-H_N(\lambda')$.
- *First term.* Lemma D′ with $j=N+1\ge1$ gives $[q^{n-N}]H_{N+1}(\lambda')=f_n(N;\lambda')$.
- *Second term: the shift $n\to n-1$.* Write $[q^{n-N}]H_N(\lambda')=[q^{(n-1)-N+1}]H_N(\lambda')$. This is Lemma D′ at level $n-1$ with $j=N$, which is allowed because $\lambda'\ne0$. It gives $f_{n-1}(N-1;\lambda')$.
- For $2N\ge1$ only Step 2 is used. For $N=0$ the second term needs Step 2′. $\square$

**The BGG image, refined.** Let $l=N$ and let $\lambda'$ be in Prop. 5's class $j$. Then $u(N-1;\lambda')$ is singular, and $(-1)^jG^{(n)}_N(\lambda')=A_n(\mu)$ with $\mu$ as in `REVIEW.md` §2.2:
- $j=1$: $\mu=(l_2'-1;\,l+1,l+1,l_4',l_5')$;
- $j=2$: $\mu=(l_2'-1;\,l_3'-1,l+2,l+2,l_5')$;
- $j=3$: $\mu=(l_2'-1;\,l_3'-1,l_4'-1,l+3,\pm(l+3))$.

This holds **provided $\mu$ is dominant**. If it is not ($l_2'=l_3'=l+1$; $l_3'=l_4'=l+2$; $l_4'=|l_5'|=l+3$), then $u(N;\lambda')$ is singular too, and $G=0$. This is the strip vanishing above. `REVIEW.md` §2.2 omits this proviso; the statement (S′) $\Leftrightarrow A\ge0$ on the walls is unaffected.

**Checks** (in `../../audit_followup/proofs/`):
- `../review/d5_dictionary_check.py` (re-run 2026-12-04, output identical) confirms Corollary D on all 375 864 F46 cases: 93 393 in the image and 282 471 outside; 62 840 have $N=0$.
- `cor_d_sorting.py` (`results/cor_d_sorting.txt`): on 33 427 weights with $j<l_2$ ($2N\le12$), the route "swap, then $D_4$ Kostant" equals the direct $W(D_5)$ sort, with the same representative, $\det(w)=-\det(w')$, and Prop. 1(3) applicable. On the 4 879 image weights it checks the wall table, with the proviso. Control: dropping the swap sign fails on every regular case.
- `cor_d_n0_convergence.py` (`results/cor_d_n0_convergence.txt`): Step 2′ as an identity of functions on the SO(6) torus, at $|q|=0.3$, with $a_{m,k}$ built from the defining products. Both sides are summed $k$-outer, the defining order.
  - For $l=1,2,3$ the residual falls like $|q|^{K/2}$, to $8.9\times10^{-9}$ at $K=28$ ($9.9\times10^{-8}$ at $K=24$ for $l=1$; the audit reports $6.2\times10^{-8}$ at its own sample point).
  - Control $l=0$ (singlet line): the residual stays at $0.80$.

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
- The natural framework is therefore cohomological: a complex whose terms are the products $V_m^{\rm full}$, whose Euler characteristic is $\Psi_l$, and whose cohomology sits in one degree. That would give head positivity and (S′) at once. Nothing here constructs it.

## 8. Most promising next step (after §7)

1. **(S) is settled; test (S′) further out.** (S) was refuted at $n=19$ by the data run (§7.2). The data run tested the corrected (S′) post hoc to $n=60$ ($\Delta=16$) and $n=30$ (full ball), and the pre-registered full-ball test to $n=46$ is in `STATUS.md`. A counterexample to (S′) would rule out every involution or cohomology proof of the kind in §7.5, because the fixed points must carry $(-1)^jG_l(\lambda')$. Status as of 2026-11-29 (after the corrected Prop. 5): this item is the record of what was done. The live next step is item 2.
2. **Look for the complex.** The $V_m^{\rm full}$ are products of Koszul-type factors: removed bosons and fermion windows. A Koszul or BGG complex on the SO(8) side whose $x^l$-slice reproduces $\sum_m(-1)^mq^{ml}V_m^{\rm full}$ would be the right object. `PROOF_A_B.md` §4.4 already suggested a rank-up contour argument with an SO(10) Weyl reflection.
3. The singlet line ($l\to0$) and the heads with $\delta\ge1$ were **not attempted**, since the brief made them conditional on step 1 succeeding.
