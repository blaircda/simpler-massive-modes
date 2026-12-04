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

**Second pass (same day, §6–§9): the lead made concrete, and where it stops.** Still no complex, and positivity is still unproved.

5. **Exact fixed-point formula for every block (§6, `fpmatch.py`).** ~~For all $s\ge0$, $m\le14$, as a match of factor multisets through $q^{34}$ (verified, not proved; see §6):~~ For all $m\ge2$, $1\le k\le m/2$ (**proved** 2026-12-04, §6; previously verified for $m\le14$ through $q^{34}$):

   $$b(m,k)=q^{\,1-(k-1)k'}\;\mathrm{LC}(k,k').$$

   Here $\mathrm{LC}(k,k')$ (whose normal form carries the sign $(-1)^m$: ~~of its $m-2$ flipped bosonic directions~~ $m-1$ flipped boson modes and the flipped kernel factor $1-q^{k-k'}$; correction 2026-12-04) is the abelian fixed-point value at $(z,x)=(q^{-k},q^{-k'})$ of an explicit "light-cone gauge-fixed covariant SO(10)" integrand.
   - **Bosons.** The covariant 10-boson Fock space ($10=z+z^{-1}+x+x^{-1}+6$, modes $\ge1$), times the Kostant kernel $(1-x/z)(1-1/(zx))\det_6(1-g/z)\det_6(1-g/x)$, times $(q;q)_\infty^2/(1-q)$. The residual of the bosonic sector is exactly $1/(1-q)$ for every $(m,k)$.
   - **This resolves NOTE §4(d).** The "unmatched finite factors" are the conjugate $2̄$-bosons ($z^{-1},x^{-1}$), which cancel the $(q;q)_{k-1}(q;q)_{k'-1}$, and the kernel factors: $(1-1/(zx))\to1-q^{m+1}$, $\det_6$ at modes $k,k'$, and $(1-x/z)\to$ Martin's factor.
   - **Fermions.** 12 of the 16 components of an SO(10) spinor at integer modes (the $(zx)^{+1/2}\bar4$ family dropped), divided by a fermionic "ghost" $\prod_{t\ge0}\prod_y(1+q^t(zx)^{-1/2}y)$. At each fixed point this equals a finite **window** $\Lambda^\bullet(N^-_z\otimes M)$, $M=(zx)^{-1/2}\otimes4$, on the repelling $z$-directions, times two cell-independent families.
   - The plain covariant 16 (integer or half-integer modes) fails, with explicit infinite residual families.
6. **The space is $\mathrm{Fl}(1,2;V)$, not $\mathrm{Gr}(2)$ (§7).** The bosonic flipped weights of $b(m,k)$ are those of the partial flag variety $\{\ell_z\subset P\subset V\}$ at the *ordered* pair ($z$-line $e_k$, plane $\langle e_k,e_{k'}\rangle$). The kernel $(1-x/z)$ removes exactly the $x$-direction $j=k$.
   - Writing the Weyl numerator as a sum over ordered pairs, every ordered term has sign $(-1)^{c}$, with $c$ the Fl Cousin degree (454/454).
   - The Fl Cousin complex passes the degree-0 concentration test everywhere.
   - **Sharper bigraded test (NOTE §5 item 2): Leray for $\mathrm{Fl}\to\mathbb P(V)$.** Every fibre (column) complex can have its cohomology in one fibre degree, the same for all columns, and the $E_1$ page can be concentrated: 454/454 (class, grade) pairs at doubled grade $\le30$.
   - The fibre degree follows Borel–Weil–Bott exactly: $f=0$ for heads ($\nu_1\le l$), every column vanishing identically for $\nu_1=l+1$, and $f=1$ for $\nu_1=l+2$.
7. **The $E_1$ page is the Regge-pole expansion, and it satisfies a Bott rule (§8).** Column $a$ has Euler characteristic $q^{(a-1)(l+1)}[\lambda]\widehat{\mathcal S}_a$. This follows from Lemma Z2 and was checked 8804/8804. So the base complex is the **Regge complex** $R(\lambda,j)$: $\widehat{\mathcal S}_1\leftarrow q^j\widehat{\mathcal S}_2\leftarrow q^{2j}\widehat{\mathcal S}_3\leftarrow\cdots$, with Euler characteristic $H_j(\lambda)$ (Prop. 1).
   - From the full-ball $\mathcal S_k$ tables to $n=46$: **every** $R(\lambda,j)$ ($l_2>0$; 58 230 pairs $(\lambda,j)$) can have its cohomology in a single degree, the same at every grade.
   - That degree is the SO(10) Bott length of $(j-1;\lambda)+\rho_{10}$, the number of coordinates exceeding the first, and the complex is exact iff that weight is singular. Agreement: 58 229/58 230; the exception is a class whose $H_j$ vanishes throughout the table's range.
   - At $j\ge l_2+1$ (existence and heads, 6 600 pairs) the degree is 0, so the alternating Regge tails are $\ge0$ (67 510 (class, $N$, $n$) tests). On the BGG image it is Prop. 5's position $p$. At $j=l_2$ it reproduces Theorem Z.
   - The sign pattern is *implied* by proved antisymmetries plus dominant positivity: the GL(2) swap $H_j(l;\nu)=-q^{l-j}H_l(j;\nu)$, checked 4200/4200, and Prop. 5. The single-degree concentration is new.
8. **Documented obstruction (§9).** The fermionic window $\Lambda^\bullet(N^-_z\otimes M)$ is cell-dependent.
   - For the mode torus $T_V$ it violates the GKM condition along every $z$-direction T-curve. The explicit factor is $\prod_{k\le i<j}(1+t_it_k^{-1}M)$.
   - So no $T_V$-equivariant K-class on $\mathrm{Fl}(1,2;V)$ has these local contributions. For the energy torus $\mathbb C^*_q$ alone the integrand is a *virtual* class, because of the fermionic denominator. The Cousin positivity argument therefore does not apply as it stands.
   - The difficulty sits entirely in the base (Regge, $z$) direction, where the fibres are spectrally flowed. The fibre ($x$) direction is an honest abelian quotient whose $H^0$ is a genuine SO(8)′ multiplicity.
   - The base complex's degree-0 condition is head positivity itself, so the Leray reduction isolates the difficulty but does not remove it.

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
- *Resolved in §6.* The finite factors are the conjugate bosons plus the Kostant kernel. The bosonic sector is exactly the Fl(1,2;V) fixed-point formula of the covariant 10-boson Fock space, with ghosts. What remains unmatched by any honest bundle is the fermion window (§9).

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

## 5. Next steps (as stated after the first pass; items 1–2 done in §6–§8, item 3 blocked by §9)

1. **Identify $\mathfrak X,\mathcal E_l$.** Start from the abelian case.
   - Compute the $\mathbb C^*_z\times\mathbb C^*_x$ fixed-point contribution of a candidate (e.g. $T^*$- or $\mathcal O(-1)$-type bundles over $\mathbb P(z\text{-modes})\times\mathbb P(x\text{-modes})$, with the SO(6) and fermion Fock fibres).
   - Compare it with the double-residue term $\zeta_mW_k(q^{-m})$ of Lemma Z1 *before* Weyl antisymmetrization; Lemma Z1 gives it as an explicit product.
   - Then check that Martin's Weyl factor turns it into the block $B_{m,k}$.
   - The finite factors listed in §4(d) are the first discriminating test.
2. **Sharpen the necessary test.** Compute the bigraded profile in $(k,k')$, i.e. a Cousin double complex with $d_z:(k,k')\to(k+1,k')$ and $d_x:(k,k')\to(k,k'+1)$, using the $E_1$ spectral-sequence inequalities. Use the $(m,k)$ split that `tight.py` already accumulates per $m$ (it would need storing per $(m,k)$).
3. **Explicit maps on small grades.** Once a candidate $\mathfrak X$ exists, the differential is the Cousin coboundary. Build it on the Fock monomials of $V_2,V_3,V_4$ at doubled grades $\le15$ and compute ranks exactly, as in `toy_check.py` (1′).

## 6. Fixed-point match of the blocks (`fpmatch.py`, `wprod.py`)

**Method.** Every factor is written as $(1-q^eg^w)^{\mp1}$ or $(1+q^eg^w)^{\pm1}$, with $g^w$ an SO(6) torus weight. Every factor with $e<0$ is flipped: $1/(1-W)=-W^{-1}/(1-W^{-1})$, $(1+W)=W(1+W^{-1})$. The multiplicities are collected (`wprod.P`).
- Two products are equal iff these normal forms agree. Infinite families are generated to mode 70 and compared on $q$-exponents $\le34$.
- "Residual = 1" is therefore a match of factor multisets, which is stronger than a truncated series check. ~~But the infinite families are compared only through $q$-exponent 34, so the block formula is *verified*, not proved (correction 2026-11-29, `../review/REVIEW.md` C4). A proof by inspection looks feasible.~~ (2026-12-04: **proved for all $(m,k)$**, see "Proof of the block formula" below the table. Until then it was verified through $q$-exponent 34 only.)
- **Check (0).** $\zeta_mW_k(q^{-m})$ built from the defining products ($Z_8$ of `PROOF_Z.md` §1, $W_k$ of Lemma Z1, $v=+q^{-m/2}$) equals $(-1)^s\times$ the closed form of Lemma 3, for every $s\ge0$, $m\le14$. This independently re-confirms Lemma 7.0 / Lemma 3.

**Candidates.** All are evaluated at $(z,x)=(q^{-k},q^{-k'})$ with the pole factors removed. Output: `results/fpmatch_M14.txt`.

| candidate | definition | residual $b/C$ (or $B/C$) | outcome |
|---|---|---|---|
| GR2 | $\mathrm{Gr}(2,\text{modes}\ge1)$ tangent weights at $\{k,k'\}$, plain $\mathcal O(l)$ | e.g. $B/C$ at $(m,k,k')=(4,2,3)$: $(1-q)(1-q^2)^2(1-q^3)(1-q^5)\times\prod_{j\ne2,3}\det_6^{-1}\times$ all the fermions. In general $(q;q)_{k-1}(q;q)_{k'-1}(1-q^k)(1-q^{k'})(1-q^{m+1})/(1-q)$ | **fails** (as in §4(d)) |
| COV-0 | covariant bosons $10=z+z^{-1}+x+x^{-1}+6$ at modes $\ge1$; Kostant kernel $(1-x/z)(1-1/(zx))\det_6(1-g/z)\det_6(1-g/x)$ (Borel of GL(2) and the $OG(2,10)$ nilradical); ghosts $(q;q)_\infty^2$; no fermions | **bosonic residual exactly $1/(1-q)$** for every $(m,k)$; the rest is just the fermions of Lemma 3 | **bosons match** |
| COV-a | COV-0 plus the 16 of SO(10), $q^rz^{\pm1/2}x^{\pm1/2}\{4,\bar4\}$, integer $r\ge1$ (Green–Schwarz moding of $P$, `PROOF_A_B.md` §1) | infinite excess, e.g. at $(2,1)$: $q^{3}\,[(1+q^{1/2}\bar4)(1+q^{3/2}\bar4)]^{-2}\prod_{r\ge5/2}(1+q^r\,8)^{-1}$ (8 fermions too many, plus a low-mode mismatch) | **fails** |
| COV-b | the same with half-integer $r\ge\tfrac12$ | infinite residual families of both chiralities, sign changes | **fails** |
| **COV-LC** | COV-0 $\times\,1/(1-q)$ $\times$ the fermions $\prod_{r\ge1}\prod_y(1+q^r(zx)^{-1/2}y^{-1})(1+q^rz^{-1/2}x^{1/2}y)(1+q^rz^{1/2}x^{-1/2}y)\big/\prod_{t\ge0}\prod_y(1+q^t(zx)^{-1/2}y)$ | **exactly $q^{1-(k-1)k'}$**, for every $(m,k)$ with $m\le14$ | **matches, up to the monomial** |

With the ghost started at $t=1$ instead of $t=0$, a factor $(1+q^{3/2}4)^{-1}$ is left over: the $t=0$ mode is needed.

**Proof of the block formula (2026-12-04, audit follow-up; status: proved).**

**Claim.** For every $m\ge2$ and $1\le k\le m/2$,

$$b(m,k)=q^{1-(k-1)k'}\,\mathrm{LC}(k,k'),$$

with $s=m-2k\ge0$, $k'=m+1-k=k+s+1$ and $b(m,k)=\zeta_mW_k(q^{-m})$ at $v=+q^{-m/2}$. The route is $b=(-1)^s\cdot\mathrm{L3}$, where L3 is the right side of Lemma 3 of `PROOF_POS.md` (proved from Lemma 7.0 of `PROOF_Z.md`). So it suffices to show $\mathrm{L3}=(-1)^mq^{1-(k-1)k'}\,\mathrm{LC}$, since $(-1)^{s+m}=+1$. The argument follows `AUDIT_0312.md` §3.5; every step was re-derived here.

1. **Bosons.** Evaluate COV-LC at $z=q^{-k}$, $x=q^{-k'}$.
   - *Flipped modes.* The $z$-modes $j<k$ have negative exponent $j-k$. Flipping them gives $(-1)^{k-1}q^{\binom k2}/(q;q)_{k-1}$. The $x$-modes $j<k'$ give $(-1)^{k'-1}q^{\binom{k'}2}/(q;q)_{k'-1}$.
   - *Conjugate bosons.* With the remaining $z$-modes $j>k$ and the conjugate $z^{-1}$-modes, $1/\big[(q;q)_{k-1}(q^{k+1};q)_\infty\big]=(1-q^k)/(q;q)_\infty$. Likewise for $x$.
   - *Ghosts.* $(q;q)_\infty^2$ cancels two of the four $(q;q)_\infty$.
   - *Kostant kernel.* Its scalar part is $(1-q^{k-k'})(1-q^{k+k'})=-q^{-(s+1)}(1-q^{s+1})(1-q^{m+1})$, and it removes the SO(6) modes $k,k'$.
   - *Result.* The bosonic part of LC is

     $$(-1)^m\,q^{\binom k2+\binom{k'}2-(s+1)}\,\frac{(1-q^{s+1})(1-q^{m+1})(1-q^k)(1-q^{k'})}{(1-q)\,(q;q)_\infty^2}\prod_{j\ne k,k'}\det{}_6(1-q^jg)^{-1}.$$

     The sign is $(-1)^{(k-1)+(k'-1)+1}=(-1)^m$.
   - *Matching L3.* In L3, $1\le k<k'\le m$ (indeed $k'-k=s+1>0$ and $m-k'=k-1\ge0$), so

     $$\prod_{j\le m,\,j\ne k,k'}(1-q^j)\cdot(q^{m+2};q)_\infty=\frac{(q;q)_\infty}{(1-q^k)(1-q^{k'})(1-q^{m+1})}.$$

     Hence L3's bosonic part is the same expression with prefactor $q^{(s^2+s+2)/2}$ and no sign.
2. **Fermions.** At the fixed point, $(zx)^{-1/2}=q^{(m+1)/2}$ and $(z/x)^{1/2}=q^{-(s+1)/2}$.
   - $\prod_{r\ge1}(1+q^r(zx)^{-1/2}y^{-1})$ is L3's last product, $\prod_{i\ge1}(1+q^{i+(m+1)/2}y^{-1})$.
   - $\prod_{r\ge1}(1+q^rz^{-1/2}x^{1/2}y)$ has exponents $r-\tfrac{s+1}2=\tfrac{1-s}2+(r-1)$. So it is $(-yq^{(1-s)/2};q)_\infty$.
   - Since $\tfrac{m+1}2=\tfrac{s+1}2+k$, the ghost mode $t\ge0$ equals the $z^{1/2}x^{-1/2}$ mode $r=t+k$. The quotient $\prod_{r\ge1}(1+q^{r+(s+1)/2}y)/\prod_{t\ge0}(1+q^{t+(m+1)/2}y)$ is therefore $\prod_{r=1}^{k-1}(1+q^{r+(s+1)/2}y)=(-yq^{(s+3)/2};q)_{k-1}$.
   - These are L3's fermions, factor by factor.
3. **Monomial.** Substituting $s=k'-k-1$ gives the identity

   $$\tfrac{s^2+s+2}2-\big[\tbinom k2+\tbinom{k'}2-(s+1)\big]=1-(k-1)k'.$$

   So $\mathrm{L3}=(-1)^mq^{1-(k-1)k'}\,\mathrm{LC}$. $\square$

**Checks.** `../../audit_followup/proofs/fpmatch_proof.py` (`results/fpmatch_proof.txt`):
- (a) Every step above, symbolically in general $(k,s)$ (sympy): flip counts and powers, kernel factor, multiset identity, fermion alignments, monomial, sign.
- (b) An exact, **untruncated** comparison of the infinite products, for all 400 blocks with $m\le40$. Each infinite family is compared by its tail class, not cut at a $q$-exponent.
  - The defining product of $b(m,k)$ equals $(-1)^s$L3 on 400/400 blocks.
  - It equals $q^{1-(k-1)k'}$LC on 400/400 blocks.
- Controls (all 400 must differ, and do): the ghost started at $t=1$; the monomial $q^{-(k-1)k'}$; LC without $1/(1-q)$.

**Reading the match.**
- *Bosons.* The block's bosons are the covariant ones with two directions removed by $(q;q)_\infty^2$, as in light-cone gauge (10 → 8 transverse).
  - The conjugate $2̄$-bosons ($z^{-1},x^{-1}$ at all modes) cancel the flipped-direction denominators $(q;q)_{k-1}(q;q)_{k'-1}$ of the $2$-bosons, leaving $(1-q^k)(1-q^{k'})/(q;q)_\infty^4$.
  - The Kostant kernel supplies $1-q^{m+1}$ (from $\wedge^22$), the removed SO(6) modes $k,k'$ (from $2\otimes6$), and $(1-q^{-(s+1)})$, Martin's factor (from $e_1-e_2$).
  - This is what NOTE §4(d) could not match with $\mathcal O(l)$ on $\mathrm{Gr}(2)$.
- *Fermions.* Of the 16 (in the convention $(zx)^{\pm1/2}\leftrightarrow\bar4$, doublet $\leftrightarrow4$) the block keeps:
  - $(zx)^{-1/2}\bar4$ at all $r\ge1$;
  - $z^{-1/2}x^{1/2}4$ at all $r\ge1$; this is $\mathrm{Hom}(\ell_x,V)\otimes M$ with $M=(zx)^{-1/2}\otimes4$;
  - $z^{1/2}x^{-1/2}4$ **only for $r=1,\dots,k-1$**.

  Since $zq^k=1$ at the fixed point, the missing $r\ge k$ part of the last family coincides with the ghost family $q^t(zx)^{-1/2}4$, $t\ge0$. The surviving window has weights $q^{j}z\cdot(zx)^{-1/2}y$ with $j<k$: exactly the repelling $z$-directions tensored with $M$,

  $$\text{window}=\Lambda^\bullet\big(N^-_z\otimes M\big),\qquad N^-_z=\mathrm{Hom}(\ell_z,\langle e_1,\dots,e_{k-1}\rangle).$$

  Net fermion count: $16-4-4=8$, the analogue of the bosonic ghosts.
- *Monomial.* $q^{1-(k-1)k'}$ is bilinear in $(k,k')$. Relative to the COV-LC families it is not the weight of a line bundle on $\mathrm{Gr}(2,V)$ or $\mathrm{Fl}(1,2;V)$: there all Schubert T-lines are homologous, so the GKM degree $d$ would have to be constant, but here $d=-k'$, resp. $-(k-1)$. It can, however, be traded for theta-function factors ($\Theta(q^{-k}X)$ is a monomial times $\Theta(X)$), so it is not by itself an obstruction.

## 7. The flag variety $\mathrm{Fl}(1,2;V)$ and the bigraded profile (`bigraded.py`)

**Which space.** COV-0 shows the bosonic flipped weights of $b(m,k)$ are:
- $z$: $q^{j-k}$, $j\ne k$. This is $T\,\mathbb P(V)$ at $\ell_z=e_k$.
- $x$: $q^{j-k'}$, $j\ne k,k'$. This is $T\,\mathbb P(V/\ell_z)$; the kernel $(1-x/z)$ cancels exactly the $x$-direction $j=k$.

That is the tangent space of $\mathrm{Fl}(1,2;V)=\{\ell_z\subset P\subset V\}$ at the *ordered* fixed point $(e_k;\langle e_k,e_{k'}\rangle)$. Its Cousin (BB) degree is

$$c(k,k')=(k-1)+(k'-1-[k<k']) .$$

NOTE §4(b)'s Weyl numerator writes $\Psi_l$ as a sum over ordered pairs:
- $O(k,k')=q^{ml}q^{k-1}a_{m,k}$ for $k<k'$, in degree $m-2$;
- $O(k',k)=q^{ml}q^{k'-1}a_{m,k'}=-q^{ml}q^{k'-1}a_{m,k}$, in degree $m-1$.

This is the localization sum of $\mathrm{Fl}(1,2;V)$ with GL(2) weight $(l+1,l)$. Pushing forward along the $\mathbb P^1$-fibration $\mathrm{Fl}\to\mathrm{Gr}(2)$ gives the blocks $B_{m,k}=|O(k,k')|-|O(k',k)|$.

**Tests** (`bigraded.py 30 14` → `results/bigraded_G30.txt`): 454 (class, grade) pairs, $2l\le4$, doubled $\nu_1\le6$, doubled grade $\le30$.

| test | statement | result |
|---|---|---|
| sign | every ordered term has sign $(-1)^{c}$ | **454/454** |
| Fl0 | the Fl Cousin complex (total degree $c$) can have its cohomology in degree 0 | **454/454** |
| Gr0 | the same for the Gr(2) blocks (= `profile.py`) | **454/454** |
| fib0 | Leray for $\mathrm{Fl}\to\mathbb P(V)$ ($\ell_z=e_a$): each column (fibre complex over $x$-lines $b$, fibre degree $b-1-[a<b]$) concentrated in fibre degree 0 | 378/454; **the 76 failures are exactly $\nu_1=l+2$** |
| fibU | each column concentrated in one fibre degree $f\in\{0,1\}$, common to all columns | **454/454** |
| E1 | for that $f$, the $E_1$ page ($|\chi_a|$ in total degree $a-1+f$) can be concentrated in one degree | **454/454** |

**Borel–Weil–Bott pattern in the fibre.**
- For $\nu_1\le l$ (heads): $f=0$, $E_1$ concentrated in degree 0.
- For $\nu_1=l+1$: **every column Euler characteristic vanishes identically**.
- For $\nu_1=l+2$: every column is uniformly negative, i.e. $f=1$. For example $2l=1$, $\nu=(\tfrac52,\tfrac12,\tfrac12)$, doubled grade 29: $e=-(258,619,541,223,48,5)$, total 0.

This is $H^\bullet(\mathbb P^1,\mathcal O(l-\nu_1))$ (for $n=l-\nu_1$: $H^0$ if $n\ge0$, nothing at $n=-1$, $H^1$ at $n=-2$). It is the $j=1$ reflection of Prop. 5 seen fibre by fibre.

A higher-grade run (`bigraded.py 56 10`) was started and stopped: building the per-$(m,k)$ table at doubled grade 56 costs about a minute per block (≈13 h in all). The $E_1$ part at high grade is covered by (RT) to $n=46$ (§8). The fibre-wise part at high grade is next step 4.

## 8. The $E_1$ page is the Regge expansion; a Bott rule for Regge complexes (`regge_tails.py`, `regge_complex.py`, `gl2_swap_check.py`)

**Identification (proved).** By Lemma Z2 (proof of Prop. 2), the column of $\ell_z=e_a$ sums to

$$\sum_bO(a,b)=q^{a-1}\sum_mq^{ml}a_{m,a}=(-1)^{a+1}q^{(a-1)(l+1)}[\lambda]\widehat{\mathcal S}_a .$$

So $\chi_a=q^{(a-1)(l+1)}[\lambda]\widehat{\mathcal S}_a$, and the $E_1$ page of the Leray spectral sequence is the **Regge complex**

$$R(\lambda,j):\qquad\widehat{\mathcal S}_1\leftarrow q^{j}\widehat{\mathcal S}_2\leftarrow q^{2j}\widehat{\mathcal S}_3\leftarrow\cdots\qquad(\widehat{\mathcal S}_k\text{ in degree }k-1),$$

with Euler characteristic $H_j(\lambda)$ (Prop. 1), at $j=l+1$.
- Checked: `regge_tails.py` (1) compares the residue-route columns with the $\mathcal S_k$ class tables. **8804/8804 agree.**
- Fibre $H^0$ is then a genuine SO(8)′ multiplicity $[\lambda]\widehat{\mathcal S}_a\ge0$. So the fibre direction carries no positivity problem: it is the abelian $\mathbb C^*_x$ quotient of a Fock space, the rank-1 template of §3 with coefficients.

**Data.** `../../data/large/sk_tables/S46_full.json.gz`: full-ball $\mathcal S_k$ class tables to $n=46$, written by `../data_run/s_rule.py` / `sk_stream.py`, which read no data. $\widehat{\mathcal S}_1=Z_8$ is never read: for $l_2>0$ it is obtained from Theorem Z, $\widehat{\mathcal S}_1=\sum_{k\ge2}(-1)^kq^{(k-1)l_2}\widehat{\mathcal S}_k$. Sanity check: $H_{l_2+1}$ computed this way equals the head series $G_{l_2}$ from the $\mathcal S_k$, 18 595/18 595. (This check is tautological, since $\widehat{\mathcal S}_1$ is defined via Theorem Z; it is a code sanity check, not evidence. Review 2026-11-29, C10.)

**(RT) Regge tails** (`regge_tails.py` → `results/regge_tails_n46.txt`):

$$T_K(j)=\sum_{k\ge K}(-1)^{k-K}q^{(k-1)j}[\lambda]\widehat{\mathcal S}_k\ \ge0\qquad(K\ge2).$$

- Tested for every class with $\nu_1\le l_2$, every $N\ge l_2$ ($j=N+1$), every level $n\le46$: **67 510 tests, 0 failures**.
- In the seven edge classes and three $N=l+1$ classes listed in the output, the minimum over $K$ of $T_K/(q^{(K-1)j}\widehat{\mathcal S}_K)$ is at $K=2$, apart from exact zeros on the singlet line.
- Margin $T_2/(q^j\widehat{\mathcal S}_2)$, tight spinor $(\tfrac12;\tfrac12^3)$: 0.625, 0.495, 0.424, 0.377, 0.344, 0.319, 0.299, 0.283, 0.270, 0.259 at $n=8,12,\dots,44$, roughly $n^{-1/2}$. For $l=1$ classes the margin is ≈0.30 at $n=44$, and larger for larger $l$.
- Leibniz monotonicity fails (`PROOF_POS.md` §4.2), so (RT) is strictly weaker than Leibniz; but (RT) holds.

**Bott rule** (`regge_complex.py` → `results/regge_complex_n46.txt`). For every class with $l_2>0$ in the tables and every $j\equiv l_2\pmod1$, $\tfrac12\le j\le l_2+3$ (58 230 pairs), at all exact grades: in which degrees can $R(\lambda,j)$ have all its cohomology?

| region | pairs | outcome |
|---|---|---|
| $j\ge l_2+1$ (existence / heads) | 6 600 | **one degree, 0**, at every grade |
| $j=l_2$ | 2 200 | **exact** at every grade (Theorem Z) |
| $j<l_2$, BGG image $p=1$ ($l_3=j$) | 3 934 | 3 933: **degree 1**; 1 exact |
| $j<l_2$, image $p=2$ ($l_4=j+1$) | 5 002 | 3 929: **degree 2**; 1 073 exact |
| $j<l_2$, image $p=3$ ($|l_5|=j+2$) | 1 295 | 634: **degree 3**; 661 exact |
| $j<l_2$, outside the image | 39 199 | one degree each: 1 (20 498), 2 (9 590), 3 (2 710), 4 (53); 6 348 exact |

**The rule.** Put $\Lambda=(j-1;\lambda)$ and $\Lambda+\rho_{10}=(j+3,\,l_2+3,\,l_3+2,\,l_4+1,\,l_5)$. Then the degree is

$$d_0=\#\{i\ge1:\ (\Lambda+\rho_{10})_i>j+3\},$$

and the complex is exact iff $\Lambda+\rho_{10}$ is singular. Agreement: **58 229/58 230**. The one exception, $\lambda=(\tfrac{85}2;\tfrac12,\tfrac12,-\tfrac12)$ at $j=\tfrac12$, is a class whose $H_j$ vanishes at every grade the table covers.

**What is implied and what is new.**
- The *sign* $(-1)^{d_0}$ of $H_j(\lambda)$ off the dominant chamber is implied by proved antisymmetries plus positivity at dominant weights:
  - the GL(2) swap $H_j(l;\nu)=-q^{l-j}H_l(j;\nu)$ (Prop. 2's Weyl-numerator form with Lemma Z3; `gl2_swap_check.py`: 4200/4200);
  - the SO(8)′ Kostant step of Prop. 5.
- What is not implied is the **concentration**: rank inequalities among the Regge terms $\widehat{\mathcal S}_k(\lambda)$ themselves.
  - For example, degree 2 needs $q^j\widehat{\mathcal S}_2\ge\widehat{\mathcal S}_1$ termwise.
  - The swap relates Euler characteristics, not terms.
- So the Regge complexes behave like the $E_1$ page of a Borel–Weil–Bott computation on an SO(10) flag-type space at **every** weight, not only on the dominant chamber.
- As always with graded vector spaces, an exact complex with given term dimensions exists iff the rank inequalities hold. The content lies in a *natural* construction of the maps, which is still missing.

## 9. The obstruction, and what it means

**The fermion window is not a K-class on $\mathrm{Fl}(1,2;V)$ for the mode torus.** Let $T_V$ scale each mode $e_j$ by $t_j$; this is the torus for which $\mathrm{Fl}(1,2;V)$ is a GKM space. The lift of the window compatible with the Fl tangent weights is $\Lambda^\bullet(N^-_z\otimes M)$, with weights $t_it_k^{-1}\,(t_kt_{k'})^{1/2}y$, $i<k$. The other two fermion families are homogeneous ($\mathrm{Hom}(\ell_x,V)\otimes M$ and $V\otimes\det^{1/2}\otimes\bar4$).
- Along the T-curve from $(e_k;\langle e_k,e_{k'}\rangle)$ to $(e_j;\langle e_j,e_{k'}\rangle)$, $j>k$, specialize $t_j=t_k$. The fermion fibres differ by the factor

  $$\prod_{k\le i<j}\big(1+t_it_k^{-1}(t_kt_{k'})^{1/2}y\big)\ne1 .$$

  This is not a monomial, so no line-bundle twist can absorb it. The GKM congruence fails.
- Hence no $T_V$-equivariant K-class on $\mathrm{Fl}(1,2;V)$, and in particular no GL$(V)$-homogeneous Fock bundle, has the blocks as its localizations.
- For the energy torus $\mathbb C^*_q$ alone, the window *is* the restriction of a global expression: $\Lambda(\mathrm{Hom}(\ell_z,V)\otimes M)/\Lambda(\det(S)^{-1/2}\otimes W\otimes4)$, with $W$ the trivial bundle with weights $q^t$, $t\ge0$. That is COV-LC. But it is a *virtual* class (fermionic denominator), and a Cousin complex of a virtual class gives no positivity.
- This is an argument about the natural lift, not a computation. A different, unnatural lift of the window weights is not excluded by it.

**Where the difficulty sits.** In the Leray picture for $\mathrm{Fl}\to\mathbb P(V)$:
- *Fibre ($x$).* An honest abelian GIT quotient (no window in $x$). Its $H^0$ is the genuine multiplicity $[\lambda]\widehat{\mathcal S}_a$, and its BWB shifts ($\nu_1=l+1,l+2$) are seen exactly (§7). A proof of fibre vanishing should be the Koszul argument of §3 with coefficients in a free $\mathrm{Sym}(x\text{-modes})$-module. *Not written out.*
- *Base ($z$, Regge poles).* The fibre over $\ell_z=e_a$ is the spectrally flowed Fock space $\widehat{\mathcal S}_a$. The window is precisely this spectral flow (the Dirac sea filled to level $a$). So the base is not $\mathbb P(V)$ with a homogeneous bundle.
  - The base complex is the Regge complex, whose degree-0 condition $H=\widehat{\mathcal S}_1-T_2\ge0$ **is** head positivity (Prop. 1).
  - The Leray reduction isolates the difficulty in one direction, and (RT) and the Bott rule show that direction behaves like BWB. It does not remove the difficulty.

**Conclusion of the search so far.**
- No candidate $(\mathfrak X,\mathcal E)$ realizes the blocks as an honest Cousin complex.
- The best candidate, the Fl(1,2;V) light-cone integrand, matches every factor exactly, up to a bilinear monomial. It passes every necessary test: $m$-grading, Fl total degree, fibre-wise Leray with BWB shifts, and $E_1$. It fails only on being an honest K-class in the $z$ direction.
- The structure points to a base with spectral flow built in: fixed points carrying shifted fermionic Fock spaces, and quadratic weights. Examples are the semi-infinite (Sato) Grassmannian with its Fock/determinant bundle, or a Kac–Moody flag variety, where Kumar–Mathieu vanishing is the relevant theorem. This is a lead, not a test.

## 10. Next steps

1. **Base with spectral flow.** Find a space whose $\mathbb C^*_q$-fixed points $a=1,2,\dots$ carry the Fock spaces $\widehat{\mathcal S}_a$, i.e. the window $\Lambda^\bullet(N^-_z\otimes M)$ as part of an honest bundle. Test it with the GKM congruence of §9 under a torus finer than $\mathbb C^*_q$.
   - Candidates: the charge sectors of the semi-infinite wedge $\Lambda^{\infty/2}(V\otimes M)$ over the Sato Grassmannian; an affine Grassmannian of GL(1)/GL(2) (fixed points = coweights, quadratic weights as in §6's monomial).
2. **A natural Regge differential.** Look for SO(8)′-equivariant, grade-preserving maps $q^{(k-1)j}\widehat{\mathcal S}_k\to q^{(k-2)j}\widehat{\mathcal S}_{k-1}$ built from the oscillators (spectral-flow / zero-mode operators). Test exactness at $K\ge2$ on small grades with exact linear algebra; (RT) says the dimensions allow it.
3. **Fibre vanishing, written out.** The rank-1 Koszul proof of §3 with the full $x$-dependent Fock fibre of $\widehat{\mathcal S}_a$ (including the $K_8$ kernel and the $v^{\pm1}$ fermions). It should reproduce the $\nu_1=l+1$ vanishing and the $\nu_1=l+2$ shift.
4. **Push (RT) and the Bott rule further.** The S60/P80 tables of the data run (window-truncated) would extend (RT) to $n=60$–$80$ in their exact regions. Per-$(m,k)$ storage in `tight.py` would extend `bigraded.py` to the tight classes at high grade.
