# Looking for the complex behind Cor. 4: candidates, tests, and a structural lead

2026-11-29. Side session of the orchestrator. Notation from [`../positivity_proof/PROOF_POS.md`](../positivity_proof/PROOF_POS.md) (Cor. 4, Lemma 3, Prop. 5, §7) and [`../PROOF_Z.md`](../PROOF_Z.md) (Lemmas Z1–Z3, Lemma 7.0). All scripts are in this folder, read no data, and are listed in [`STATUS.md`](STATUS.md) with their outputs.

**No complex was constructed, and positivity is still unproved.**

What this note establishes:

1. **A necessary condition holds robustly.** Cohomology concentrated at $m=2$ is not excluded at any tested grade or irrep (§2.1). This means the edge head could be the cokernel of a resolution $\cdots\to V_4\to V_3\to V_2$, or dually the kernel of $V_2\to V_3\to\cdots$.
   - It holds for every class with $2l\le4$ and every irrep with $\nu_1\le3$, to doubled grade 30. It holds for the two tight classes to doubled grade ≈230.
   - The higher tails have a margin of about 9% that decays only slowly. All the tight cancellation sits in the last step, $\Psi=c_2-t_3$.
   - Concentration in the top degree is excluded.
2. **New observation, x-freeness.** Along every half-integer chain $l=\tfrac12,\tfrac32,\dots$ (fixed $\nu$), the edge heads are free over the x-boson modes $m\ge2$: $\Psi(y)\prod_{m\ge2}(1-q^my)\ge0$ (§2.2).
   - Tested: every $\nu$ with $\nu_1\le3$ to doubled grade 30, and the merged $N=\tfrac12$ spinor chain to doubled grade 319 (16 chain members).
   - It fails on the singlet chain.
   - It does not reach the base of the chain, which is the tight spinor itself.
3. **Two candidates are falsified.**
   - Cohomology in the top degree.
   - Parabolic freeness over all positive-$x$-charge oscillators: x-bosons plus the $v\cdot4$ fermions. This would have tied the spinor to the singlet line; it fails at doubled grade 7 (§2.3).
4. **A structural lead (§4), with its checkable pieces verified.**
   - **Positions.** The block $(m,k)$ of Cor. 4 is a double residue at $(z,x)=(q^{-k},q^{-k'})$, with $k'=m+1-k$.
   - **Lemma Z3.** It is the Weyl antisymmetry $s_{e_1-e_2}$ of the $\mathfrak{gl}(2)$ Levi of SO(10) that contains $z$ and $x$.
   - **Tangent weights.** The factor $(1-q^{s+1})^2$ and the sign $(-1)^m$ of each block are exactly the tangent weights at the fixed point $\{k,k'\}$ of $\mathrm{Gr}(2,\text{modes})$. The number of flipped weights is $k+k'-3=m-2$, which is the Cousin degree.
   - **Weyl numerators.** Prop. 1's $H_j$ are Weyl numerators of GL(2) weight $(j,l)$. Theorem Z is their vanishing at the singular weight $j=l$.
   - **Proposed complex.** The Cousin (Kempf–BGG) complex of a stratification indexed by $\{k,k'\}$, whose open cell is $V_2$. This matches item 1 exactly.
   - **Rank 1 is proved.** For one x-boson, the residue expansion is literally the Cousin complex of $\mathcal O(l)$ on $\mathbb P(\text{modes}\ge2)$, i.e. a Koszul complex. This was checked with an explicit differential (§3).

## 1. The target

For $l>0$ write $B_{m,k}=q^{ml}q^{k-1}(1-q^{s+1})|b(m,k)|$, with $s=m-2k\ge0$ and $k'=k+s+1=m+1-k$. These are the positive blocks of Cor. 4. Put $V_m^{\rm full}=\pi_{2l}\sum_{k\le m/2}q^{k-1}(1-q^{s+1})|b(m,k)|$, so that

$$\Psi_l=\sum_{m\ge2}(-1)^mq^{ml}V^{\rm full}_m .$$

By Prop. 5 and (S′), $\Psi_l(\nu)$ is the edge head for $\nu_1\le l$, and $\epsilon(w)G_l(\lambda')\ge0$ elsewhere.

A complex $C_\bullet$ is wanted with the following properties:
- it is SO(6)-equivariant and preserves the $q$-grade;
- its terms are $C_m=q^{ml}V_m^{\rm full}$, or a refinement into blocks;
- its cohomology is concentrated in one degree.

For the singlet line ($l=0$) the same formula is summed over $k$ first (`../data_run/tight.py`). `xfree.py` checks that this equals the singlet series of `../positivity_proof/results/tight_series_n70.json` to doubled grade 30.

## 2. Candidates tested

### 2.1 Where can the cohomology sit? (`profile.py`, `profile_tight.py`)

**Test.** Fix a doubled grade $d$ and an irrep $\nu$, and let $c_m\ge0$ be the dimension of $[\chi_\nu][t^d]C_m$. If a complex with these terms has cohomology only in degree $m_0$ (necessarily even, since $\Psi\ge0$), then exactness elsewhere forces two families of inequalities:

$$h_M=\sum_{m\le M}(-1)^{M-m}c_m\ge0\quad(M<m_0),$$

$$t_M=\sum_{m\ge M}(-1)^{m-M}c_m\ge0\quad(M>m_0).$$

These are the ranks of the differential. The test does not depend on the direction of the differential. A violation excludes *every* complex with these terms and that concentration degree. The same test was run with the blocks regraded by $s=m-2k$, which has the parity of $m$.

**Results.**

| data | classes / grades | $m_0=2$ (bottom) | $m_0=$ top | some $m_0$ |
|---|---|---|---|---|
| `profile.py 30 14`: $2l=1..4$, all dominant $\nu$ with $\nu_1\le3$, doubled grade $\le30$, $m$-grading | 430 (class, grade) pairs | **430/430** | 380/430 | 430/430 |
| same, $s$-grading | 430 | **430/430** | 354/430 | 430/430 |
| `profile_tight.py spinor 160`: merged $N=\tfrac12$ spinor, doubled grade $\le234$ (CRT-trusted prefix) | 117 grades | **all** | fails at 108 | all |
| `profile_tight.py singlet 130`: singlet line, doubled grade $\le227$ | 114 grades | **all** | fails at 94 | all |

- *Concentration at the top is excluded.* The first failure is for the spinor at doubled grade 11.
- *Concentration at $m=2$ is allowed everywhere, with a robust margin.* The tightest tail is always $M=3$. The ratio $t_3/c_3$ falls slowly: 0.30, 0.20, 0.13, 0.097, 0.092 at doubled grades 21, 41, 101, 201, 233 for the spinor, and 0.21, 0.11, 0.084, 0.081 at 20, 100, 200, 226 for the singlet. That is roughly $d^{-0.4}$ to $d^{-0.5}$, with the exponent decreasing. By contrast $\Psi/c_2$ falls from $10^{-2}$ to $5\times10^{-6}$.

So, *if* a resolution $\cdots\to C_4\to C_3\to C_2\to\Psi\to0$ exists, its higher part is far from tight. All the delicacy is in $\Psi=c_2-t_3$, i.e. in $V_3\to V_2$ being almost onto.

- The CRT guard rejects grades where a single $m$-term exceeds 1/1000 of the three-prime modulus, or where $\sum_mc_m$ differs from the CRT of $E$. Beyond the trusted prefix, the individual spinor terms ($\sim10^{27}$) overflow the three primes stored by `tight.py`.

### 2.2 x-freeness (`xfree.py`, `xfree_tight.py`, `xfree_quot.py`)

$V_m^{\rm full}$ depends on $l$ only through the parity projection. So along a chain $l=l_0+j$ ($j\ge0$, $\nu$ fixed),

$$\sum_jy^j\Psi_{l_0+j}=\sum_m\frac{(-1)^mq^{ml_0}V_m}{1-q^my},$$

which is a partial-fraction expansion with poles at the x-boson modes. The candidate is the Koszul complex over $\mathrm{Sym}(a_m:m\ge2)$ of a free module. It requires

$$P(y)=\Psi(y)\prod_{m\ge2}(1-q^my)\ \ge0 .$$

**Results.**
- **Half-integer chains.** No negative coefficient for any of the 20 spinor-class $\nu$ with $\nu_1\le\tfrac52$, $l\le$ the grade limit, doubled grade $\le30$. For the merged $N=\tfrac12$ spinor chain, none to doubled grade 319 ($n\le160$), for the 16 non-empty chain members $l=\tfrac12..\tfrac{31}2$, with $\max|P|=3.4\times10^{22}$, far below the CRT modulus.
  - $P_j$ has valuation $(j^2+5j+5)/2$, the same as $q^{5/2}\prod_{r\ge3}(1+yq^r)$.
  - But $P/\prod_{r\ge r_0}(1+yq^r)$ has negatives for $r_0=2,3$ (from $j=1$, resp. $j=3$). So $P$ is not that fermion product.
- **Integer chains, $\nu\ne0$.** No negatives from $l=1$ (29 irreps, doubled grade $\le30$).
- **Singlet chain: fails.**
  - Started at $l=1$: $P_2=-1$ at doubled grade 12, and $P_4=-1$ at grade 30.
  - Started at $l=0$ (singlet line included): $P_1=-1$ at grades 8, 10, 12, caused by the vacuum term $q$ of the singlet line. With $l=0$ included, four $\nu$ with $\nu_1=3$ also fail.
- **What it gives.** $P_0=\Psi_{l_0}$. So x-freeness proves nothing about the base of a chain, and the base is exactly the tight spinor. It is a positive structural property of the higher edge heads, and a constraint on any complex: the complex should be one of free $\mathrm{Sym}(a_{\ge2})$-modules on the half-integer chains.

### 2.3 Parabolic freeness (`parafree.py 20 14`): falsified

Candidate: $\bigoplus_{l\in\frac12\mathbb Z_{\ge0}}\Psi_l$, as full SO(6) characters (BGG part included), is free over all the positive-$x$-charge oscillators of the SO(8) Fock space. These are the x-bosons $a_m$ ($m\ge2$, charge 1) and the $v\cdot4$ fermions ($r\ge r_0$, charge ½). This would link the spinor ($l=\tfrac12$) to the singlet line ($l=0$).

- With $r_0=\tfrac32$: **fails at doubled grade 7**, with $P_{1/2}(\tfrac12,\tfrac12,\tfrac12)=-1$. The fermion $\psi_{-5/2}$ acting on the vacuum term $q$ of the singlet line would predict a spinor head at $n=4$, but the head there is 0. There are 58 negative entries to grade 20.
- With $r_0=\tfrac12$: fails at grade 3.
- Without fermions: the integer-chain failures of §2.2.

Side check in the same run: every full SO(6) character $\Psi_l$, $l\le10$, has no negative irrep to doubled grade 20. This is (S′) once more.

### 2.4 Ruled out earlier (not repeated)

- Sign-reversing involutions that fix a removed mode, or that are local in the block index $(m,k)$ (`PROOF_POS.md` §7.3–7.4).
- Termwise and paired domination (`PROOF_POS.md` §4).

A complex is not an involution. But a complex compatible with a filtration by $k$ or by $k'$ has to absorb the negative fixed-$k$ Euler characteristics through later differentials of its spectral sequence. Such complexes are not excluded by those results, only constrained.

## 3. The rank-1 template: the residue expansion is a Cousin (Koszul) complex

Take one x-boson with modes $j\ge2$. Then

$$[x^l]\prod_{j\ge2}\frac1{1-q^jx}=\frac{q^{2l}}{(q;q)_l}=\sum_{m\ge2}(-1)^m\,q^{ml}\,\frac{q^{\binom{m-1}2}}{(q;q)_{m-2}\,(q;q)_\infty},$$

where the right-hand side is the residue sum over the poles $x=q^{-m}$. The $m$-th term is exactly

$$q^{2l}\,\mathrm{ch}\big[\Lambda^{m-2}(\xi_{l+1},\xi_{l+2},\dots)\otimes\mathrm{Sym}(c_1,c_2,\dots)\big]$$

($\xi_i$ odd, $c_i$ even, both of degree $i$). This is the Koszul complex of the regular sequence $c_{l+1},c_{l+2},\dots$, with $d\xi_i=c_i$. Its homology is $\mathrm{Sym}(c_1..c_l)$, in degree 0 only.

Geometrically, this is the Cousin complex of $\mathcal O(l)$ on $\mathbb P(\text{modes}\ge2)$:
- the fixed point $e_m$ has $m-2$ negative tangent weights;
- the Białynicki-Birula cell of codimension $m-2$ contributes the local cohomology $\Lambda^{m-2}$;
- the open cell is $m=2$;
- $H^{>0}(\mathcal O(l))=0$ for $l\ge0$ gives concentration in degree 0.

`toy_check.py 24` checks the identity, the termwise equality, and the homology. For the homology it builds the explicit Koszul differential, with exact rational ranks at every grade $\le14$ and $l\le3$; the homology is concentrated in degree 0 and equals $\mathrm{Sym}(c_1..c_l)$.

In Lemma 7.0 the x-bosons give exactly this factor, $q^{\binom{m-1}2}/(q;q)_{m-2}$. Together with the $x^{-1}$-bosons it collapses to $(1-q^{m+1})/(q;q)_\infty$ (`../data_run/tight.py` docstring). This is the abelian GIT picture: $\mathrm{Tot}\,\mathcal O(-1)^{\oplus\infty}$ over $\mathbb P(\text{x-modes})$. The residue index $m$ is the Cousin degree $+2$, as in the template.

## 4. Structural lead: a GL(2)×SO(6) Weyl / Cousin structure (OG(2,10))

All of this follows from results already proved; only (d) needed a new check.

**(a) The blocks are double residues at $(z,x)=(q^{-k},q^{-k'})$.**
- $\mathcal S_k$ is the residue at the $z$-pole $z=q^{-k}$ (Theorem A, $u=\pm q^{-k/2}$).
- $b(m,k)$ is the residue of $T_k(x)\propto\widehat{\mathcal S}_k(q^{k-1}x)$ at $x=q^{-m}$ (Lemma Z2). In the original variable this is $x=q^{k-1-m}=q^{-k'}$.
- So the block $(m,k)$ sits at the pair of modes $(k,k')$ of the $z$- and $x$-bosons, with $k+k'=m+1$.

**(b) Lemma Z3 is a Weyl antisymmetry.** $b(m,k')=-b(m,k)$ is the antisymmetry under $k\leftrightarrow k'$, i.e. under $z\leftrightarrow x$. This is the reflection $s_{e_1-e_2}$ of $D_5$ already suggested in `../PROOF_A_B.md` §4.4. The diagonal $k=k'$ ($s=-1$) vanishes, as a singular weight must.
- Prop. 2 / Prop. 1 in this language:

  $$H_{l+p}(l,\nu)=q^l\sum_m\sum_{k<k'}\big(X_1^{\,l+p}X_2^{\,l}-X_1^{\,l}X_2^{\,l+p}\big)\big|_{X_1=q^{k-1},\,X_2=q^{k'-1}}\,a_{m,k}.$$

  This is a GL(2) Weyl numerator at the $\rho$-shifted weight $(l+p,l)$.
  - At $p=0$ the weight is singular, and the sum over $k$ at fixed $m$ vanishes. That is precisely the proof of Theorem Z.
  - Edge heads ($\Psi_l=H_{l+1}$) correspond to $\lambda=(l,l)$, i.e. $\det^l$.
  - A head with $N=l+\delta$ is $\chi_{(N,l)}-\chi_{(N-1,l)}$, consistent with the Regge transport raising $e_1$.

**(c) The SO(6) part is Prop. 5** (parabolic BGG for $Q^6=SO(8)/P$, sign $\epsilon(w)=(-1)^{\ell(w)}$, with (S′)). Together, the Levi is $\mathfrak{gl}(2)\oplus\mathfrak{so}(6)\subset\mathfrak{so}(10)$ and the flag variety is $SO(10)/P=OG(2,10)$.

**(d) The block factors are Grassmannian tangent weights** (`toy_check.py` (2), checked for $k\le5$, $k'\le8$). At the torus-fixed point $\{k,k'\}$ of $\mathrm{Gr}(2,\text{modes}\ge1)$ the tangent weights are $q^{j-k}$ and $q^{j-k'}$ ($j\ne k,k'$). They give

$$\prod_w(1-w)^{-1}=(-1)^{k+k'-1}q^{-e}\,\frac{(1-q^{s+1})^2}{(q;q)_\infty^2\,(q;q)_{k-1}(q;q)_{k'-1}} .$$

- The sign is $(-1)^m$, the sign of the residue term.
- The factor $(1-q^{s+1})^2/(q;q)_\infty^2$ is exactly the pair of scalar bosons of the block (`tight.py`: $(1-q^{s+1})^2/((1-q)(q;q)_\infty^2)$ times finite factors). It is $\prod_{\alpha=\pm(e_1-e_2)}(1-e^\alpha)$, Martin's Weyl factor from $\mathbb P\times\mathbb P$ to $\mathrm{Gr}(2)$, and it is what made Cor. 4 positive.
- The number of flipped weights is $(k-1)+(k'-2)=m-2$. This is the codimension of the Białynicki-Birula cell of $\{k,k'\}$.
- The finite $(q;q)_{k-1}(q;q)_{k'-1}$ are *not* in the blocks. There they are replaced by the finite factors $(1-q^k)(1-q^{k'})(1-q^{m+1})/(1-q)$ and by the fermion windows. So the bundle (or the space) is not plain $\mathcal O(l)$ on $\mathrm{Gr}(2)$; identifying it is the open step.

**Proposed complex.** The Cousin complex, i.e. the Kempf form of BGG, of a $T$-equivariant sheaf $\mathcal E_l$ on an (infinite-dimensional) space $\mathfrak X$. It is stratified by Białynicki-Birula cells indexed by $\{k,k'\}$ (codimension $m-2$) and, in the SO(6) direction, by the Schubert cells of $Q^6$ (Prop. 5).
- Its degree-$c$ term is $\bigoplus_{\text{codim }c}H^c_{\rm cell}(\mathcal E_l)$, and its characters are the fixed-point contributions expanded along the cells. So the terms would be $V_{c+2}$ (refined by $\nu$), with $V_2$ the open cell.
- Cohomology concentrated in degree 0 is a vanishing theorem: $H^{>0}(\mathfrak X,\mathcal E_l)=0$ ("quantization commutes with reduction", Teleman; BWB on $OG(2,10)$). It would give, at once:
  - head positivity, including the tight spinor;
  - (S′), with the sign $(-1)^{\ell(w)}$ that Kostant/Bott predict;
  - Prop. 1's $H_j\ge0$.
- Consistency so far:
  - it has exactly the concentration degree allowed by §2.1 (bottom, $m_0=2$; top is excluded);
  - it reproduces Theorem Z as Weyl vanishing at a singular weight;
  - the rank-1 analogue (§3) is literally of this form.
- What is missing: $\mathfrak X$ and $\mathcal E_l$, whose fixed-point contributions must reproduce the full blocks (6-bosons with modes $k,k'$ removed, the fermion windows, and the finite factors in (d)). The natural guess is an arc- or Fock-space bundle over $OG(2,10)$, or a GL(2) GIT quotient of the light-cone Fock space in the $(z,x)$ plane. It was not constructed here.

## 5. Next steps

1. **Identify $\mathfrak X,\mathcal E_l$.** Start from the abelian case.
   - Compute the $\mathbb C^*_z\times\mathbb C^*_x$ fixed-point contribution of a candidate (e.g. $T^*$- or $\mathcal O(-1)$-type bundles over $\mathbb P(z\text{-modes})\times\mathbb P(x\text{-modes})$, with the SO(6) and fermion Fock fibres).
   - Compare it with the double-residue term $\zeta_mW_k(q^{-m})$ of Lemma Z1 *before* Weyl antisymmetrization; Lemma Z1 gives it as an explicit product.
   - Then check that Martin's Weyl factor turns it into the block $B_{m,k}$.
   - The finite factors listed in §4(d) are the first discriminating test.
2. **Sharpen the necessary test.** Compute the bigraded profile in $(k,k')$, i.e. a Cousin double complex with $d_z:(k,k')\to(k+1,k')$ and $d_x:(k,k')\to(k,k'+1)$, using the $E_1$ spectral-sequence inequalities. Use the $(m,k)$ split that `tight.py` already accumulates per $m$ (it would need storing per $(m,k)$).
3. **Explicit maps on small grades.** Once a candidate $\mathfrak X$ exists, the differential is the Cousin coboundary. Build it on the Fock monomials of $V_2,V_3,V_4$ at doubled grades $\le15$ and compute ranks exactly, as in `toy_check.py` (1′).
