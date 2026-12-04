# complex — looking for a complex whose Euler characteristic is $\Psi_l$ (Cor. 4)

Started 2026-11-29 as a side session of the orchestrator. Parent: [`../STATUS.md`](../STATUS.md) (Conjecture C). Input: [`../positivity_proof/PROOF_POS.md`](../positivity_proof/PROOF_POS.md) (Cor. 4, Lemma 3, Prop. 5, §7) and the (S′) rule of [`../data_run/STATUS.md`](../data_run/STATUS.md). The full write-up is [`NOTE.md`](NOTE.md). Files are written only in this folder, and nothing is committed.

**Status: no complex constructed; positivity is still unproved.** Second pass, 2026-11-29: the OG(2,10)/GL(2) lead is made concrete (exact fixed-point formula [note 2026-12-04, audit hygiene: verified, not proved: factor multisets match through $q^{34}$ for $m\le14$, `fpmatch.py`; see `NOTE.md` §6 and `../SUMMARY.md` §7.4; the parallel proofs session may upgrade this to proved in `NOTE.md`], flag variety $\mathrm{Fl}(1,2;V)$, a Bott rule for Regge complexes), and the obstruction is located (NOTE §6–§10).

Second pass, in one paragraph:
- **Exact formula.** Every block is a fixed-point formula: $b(m,k)=q^{1-(k-1)k'}\,\mathrm{LC}(k,k')$. (Note 2026-12-04: verified for $m\le14$ through $q^{34}$, not proved; see the note above.)
  - The bosonic part is the covariant 10-boson Fock space × the OG(2,10) Kostant kernel × $(q;q)^2_\infty/(1-q)$, on $\mathrm{Fl}(1,2;V)$. This resolves the "finite factors" of NOTE §4(d).
  - The fermionic part is 12 of the 16 divided by a fermionic ghost. At each fixed point this is the window $\Lambda^\bullet(N^-_z\otimes M)$.
- **Necessary tests on $\mathrm{Fl}$.** The Fl Cousin complex and the sharper Leray (bigraded) test pass everywhere tested. The fibre shows exact BWB shifts.
- **The $E_1$ page.** It is the Regge-pole expansion. Every Regge complex $R(\lambda,j)$ admits cohomology in the single SO(10) Bott degree of $(j-1;\lambda)+\rho_{10}$ (58 229/58 230 pairs, $n\le46$). Its degree-0 case gives non-negative Regge tails (67 510/67 510).
  - (Note 2026-12-04, audit hygiene: the one exception, $\lambda=(\tfrac{85}2;\tfrac12,\tfrac12,-\tfrac12)$ at $j=\tfrac12$, is a range artefact, as AUDIT_0312 says. Within the grades `regge_complex.py` scans, $p_2\le2\cdot46$, its only non-empty grade is $p_2=91$: the complex $(0,1,1)$ with $\chi=0$, so it is classified 'exact'. One correction to the audit: the grade $p_2=93$ is still computable from exact entries of the same S46 table (the scan stops there only because of its loop bound $p_2\le2N_{\max}$). There the complex is $(0,3,3,1)$ with $\chi=-1$ and admits a single degree in $\{1,3\}$, so the pair agrees with the Bott degree 1. Re-running the fit with every pair scanned over all table-exact grades gives **127 994/127 995** pairs. The one mismatch is the analogous edge class $(\tfrac{87}2;\tfrac12,\tfrac12,-\tfrac12)$, $j=\tfrac12$: its only exact grade is $p_2=93$ with $(0,1,1)$, $\chi=0$; settling it needs a bigger table. Scripts and outputs: `../../audit_followup/hygiene/check_bott_exception.py`, `bott_extended_range.py`, `results/bott_*.txt`.)
- **Obstruction.** The window violates the GKM condition for the mode torus, so it is not an honest bundle on Fl. With $\mathbb C^*_q$ alone the integrand is virtual.
- **Where the difficulty is.** It is now isolated in the base (Regge/spectral-flow) direction. There the degree-0 condition is head positivity itself.

The aim is a complex with terms $V_m^{\rm full}$, Euler characteristic $\Psi_l=\sum_m(-1)^mq^{ml}V_m^{\rm full}$, and cohomology in one degree. Such a complex would prove head positivity (including the tight $N=\tfrac12$ spinor) and (S′) together.

What was found:
- **Necessary condition.** Concentration at $m=2$ (a resolution of the head by $V_2\leftarrow V_3\leftarrow\cdots$, or the dual Cousin form) passes everywhere it was tested, with a robust margin. Concentration at the top is excluded.
- **New observation.** The edge heads on half-integer chains are free over the x-boson modes.
- **Two candidates falsified.** Cohomology at the top, and parabolic freeness over the positive-charge oscillators.
- **Structural lead (GL(2)×SO(6), i.e. OG(2,10)).**
  - The residue blocks are Weyl-antisymmetrized double residues at the mode pair $(k,k')$, Lemma Z3 being the Weyl antisymmetry.
  - The block factors match the Grassmannian tangent weights.
  - This points to a Cousin (Kempf–BGG) complex, which is consistent with every test above. The rank-1 analogue is verified with an explicit differential.

## Candidates and tests

| # | candidate | test (script → output) | outcome |
|---|---|---|---|
| 1 | cohomology concentrated at $m_0=2$ (bottom: a resolution of the head, or Cousin with $V_2$ the open cell), $m$-grading | rank inequalities $t_M\ge0$ ($M>2$) per (class, irrep, grade). `profile.py 30 14` → `results/profile_G30.txt`; `profile_tight.py spinor 160` / `singlet 130` → `results/profile_tight_*.txt` | **not excluded anywhere**: 430/430 (class, grade) pairs ($2l\le4$, $\nu_1\le3$, doubled grade $\le30$); merged spinor to doubled grade 234; singlet line to 227. Tightest tail always at $M=3$, with $t_3/c_3\approx0.09$ at grade 230, decaying slowly ($\sim d^{-0.4}$); in contrast $\Psi/c_2\approx5\times10^{-6}$ |
| 1s | same, blocks graded by $s=m-2k$ | `profile.py` | not excluded: 430/430 |
| 2 | cohomology concentrated in the top degree | same scripts | **excluded**: spinor at doubled grade 11 (50/430 failures at $G=30$; 108 tight-spinor grades) |
| 3 | x-freeness: $P(y)=\Psi(y)\prod_{m\ge2}(1-q^my)\ge0$ along a chain $l_0+j$ (Koszul complex of free $\mathrm{Sym}(a_{\ge2})$-modules) | `xfree.py 30 14` → `results/xfree_G30.txt`; `xfree_tight.py spinor 160 41` → `results/xfree_spinor_n160.{txt,json}`; `xfree_quot.py` | **holds** on all half-integer chains (20 irreps, grade $\le30$; merged spinor chain, 16 members, to doubled grade 319) and on integer chains with $\nu\ne0$ from $l=1$. **Fails** on the singlet chain: $P_2=-1$ at grade 12, or $P_1=-1$ at grade 8 if $l=0$ is included. Since $P_0=\Psi_{l_0}$, this gives nothing for the base of a chain (the tight spinor). $P$ is not $q^{5/2}\prod(1+yq^r)\times$(positive) |
| 4 | parabolic freeness over all positive-$x$-charge oscillators (x-bosons $m\ge2$ and $v\cdot4$ fermions $r\ge r_0$), full SO(6) characters | `parafree.py 20 14 2 3 2 1 2 99` → `results/parafree_G20.txt` | **falsified**: $r_0=\tfrac32$ fails at doubled grade 7 (spinor, $-1$); $r_0=\tfrac12$ at grade 3. Side check: every full $\Psi_l$ ($l\le10$) has no negative irrep to grade 20 ((S′)) |
| 5 | rank-1 template: residue expansion of one x-boson = Cousin complex of $\mathcal O(l)$ on $\mathbb P(\text{modes}\ge2)$ = Koszul complex | `toy_check.py 24` → `results/toy_check_Q24.txt` | **verified**: identity and termwise equality; explicit Koszul differential, exact ranks, homology only in degree 0 (grades $\le14$, $l\le3$) |
| 6 | GL(2) fixed-point structure of the blocks (Gr(2) tangent weights at $\{k,k'\}$) | `toy_check.py` (2) | **verified** ($k\le5$, $k'\le8$): $(1-q^{s+1})^2/(q;q)_\infty^2$, sign $(-1)^m$, $m-2$ flipped weights. The finite factors differ (the bundle is not plain $\mathcal O(l)$; NOTE §4(d)) |
| 7 | fixed-point candidates for $b(m,k)$, exact product identities (NOTE §6) | `fpmatch.py 14 70 34` → `results/fpmatch_M14.txt` (check (0): Z1 products = Lemma 3, all $m\le14$) | GR2 (Gr(2), $\mathcal O(l)$): **fails**, residual $(q;q)_{k-1}(q;q)_{k'-1}(1-q^k)(1-q^{k'})(1-q^{m+1})/(1-q)$ × fermions. COV-0 (covariant bosons + Kostant kernel + ghosts): **bosons match**, residual $1/(1-q)$. COV-a/COV-b (plain 16, integer / half-integer modes): **fail**, infinite residual families. **COV-LC** (12 of 16 / fermionic ghost): **matches exactly** up to $q^{1-(k-1)k'}$, every $(m,k)$, $m\le14$ |
| 8 | Cousin complex on $\mathrm{Fl}(1,2;V)$, ordered pairs, degree $c=(k-1)+(k'-1-[k<k'])$ (NOTE §7) | `bigraded.py 30 14` → `results/bigraded_G30.txt` | **passes**: signs $(-1)^c$ 454/454; total-degree concentration at 0: 454/454 |
| 9 | bigraded (Leray for $\mathrm{Fl}\to\mathbb P(V)$): fibre-wise concentration in one common fibre degree, then $E_1$ concentration (NOTE §5 item 2) | same (a $G=56$ run was stopped: ≈13 h of table building) | **passes** 454/454 at $G=30$, with BWB fibre degrees: $f=0$ for $\nu_1\le l$, all columns $\equiv0$ at $\nu_1=l+1$, $f=1$ at $\nu_1=l+2$ (fibre degree 0 alone fails exactly there: 76 pairs). The $E_1$ part at high grade is test 10 |
| 10 | $E_1$ = Regge expansion: column $=q^{(a-1)(l+1)}[\lambda]\widehat{\mathcal S}_a$; Regge tails $T_K\ge0$, $K\ge2$ (RT) | `regge_tails.py` → `results/regge_tails_n46.txt` (input: $\mathcal S_k$ tables `S46_full`) | identification **8804/8804**; (RT) **67 510/67 510** (all classes with $\nu_1\le l_2$, all $N\ge l_2$, $n\le46$); spinor margin $T_2/\tau_2$: 0.62 → 0.26 ($n=8\to44$) |
| 11 | Bott rule for Regge complexes $R(\lambda,j)$, all $j\le l_2+3$ (NOTE §8) | `regge_complex.py` → `results/regge_complex_n46.txt`; `gl2_swap_check.py` → `results/gl2_swap_check.txt` | **single-degree concentration at every grade, degree = SO(10) Bott length of $(j-1;\lambda)+\rho_{10}$, exact iff singular: 58 229/58 230** (the exception: $H_j\equiv0$ in range). Signs are implied by the GL(2) swap (4200/4200) + Prop. 5 + dominant positivity; the concentration is new |
| 12 | honest $T_V$-equivariant K-class on $\mathrm{Fl}(1,2;V)$ with these localizations (NOTE §9) | argument (GKM along $z$-direction T-curves) | **obstructed** in the natural lift: the factor $\prod_{k\le i<j}(1+t_it_k^{-1}(t_kt_{k'})^{1/2}y)$. With $\mathbb C^*_q$ only the integrand is virtual |

## Structural lead (NOTE §4)

- $b(m,k)$ is a double residue at $(z,x)=(q^{-k},q^{-k'})$, with $k'=m+1-k$ (Theorem A combined with Lemma Z2).
- Lemma Z3 is the Weyl antisymmetry $s_{e_1-e_2}$ of the $\mathfrak{gl}(2)$ Levi.
- $H_{l+p}$ is a GL(2) Weyl numerator at the $\rho$-shifted weight $(l+p,l)$. Theorem Z is its vanishing at the singular weight $p=0$. The edge heads correspond to $\det^l$.
- Prop. 5 supplies the SO(6) part, so the flag variety is $OG(2,10)$.
- Proposed: the Cousin complex of an equivariant sheaf on a space stratified by the cells $\{k,k'\}$ (codimension $m-2$), with the open cell $V_2$. A vanishing theorem would give positivity, (S′) and $H_j\ge0$ at once.
- The open step is to identify the space and the sheaf whose fixed-point contributions are the full blocks.

## Next steps

NOTE §10 (items 1–2 of the old list are done; item 3, the explicit Cousin coboundary, is blocked: no candidate is an honest sheaf).
1. A base space with spectral flow built in, whose fixed points carry the Fock spaces $\widehat{\mathcal S}_a$; test it by GKM under a torus finer than $\mathbb C^*_q$. Candidates: Sato Grassmannian with the Fock/determinant bundle; affine Grassmannian; Kac–Moody BWB of Kumar–Mathieu type.
2. A natural SO(8)′-equivariant Regge differential $q^{(k-1)j}\widehat{\mathcal S}_k\to q^{(k-2)j}\widehat{\mathcal S}_{k-1}$ from the oscillators; test exactness at $K\ge2$ on small grades.
3. Write out fibre vanishing (rank-1 Koszul with the full $x$-dependent Fock fibre).
4. Extend (RT) and the Bott rule with the S60/P80 tables (exact regions), and `bigraded.py` to the tight classes (needs per-$(m,k)$ storage in `tight.py`).

## Files

| file | what |
|---|---|
| `NOTE.md` | candidates, tests, outcomes; template; structural lead; next steps |
| `profile.py` | admissible concentration degrees, $m$- and $s$-grading, from `../positivity_proof/vtable.py` (its existing cache is read) |
| `profile_tight.py` | the same at high grade for the two tight classes, from the per-$m$ series saved by `../data_run/tight.py` (CRT with guard) |
| `xfree.py`, `xfree_show.py` | x-freeness on all chains ($G=30$); singlet-line cross-check against `tight_series_n70.json` |
| `xfree_tight.py`, `xfree_quot.py` | x-freeness of the merged spinor chain to doubled grade 319; quotient by fermion products |
| `parafree.py` | parabolic freeness with full SO(6) weight arrays (`../positivity_proof/residue.py`) |
| `toy_check.py` | rank-1 template (identity and explicit Koszul homology) and the Gr(2) tangent-weight check |
| `wprod.py` | exact normal-form bookkeeping of infinite products (flip negative exponents, collect multiplicities) |
| `fpmatch.py` | fixed-point candidates for $b(m,k)$ (GR2, COV-0, COV-a, COV-b, COV-LC); check (0) Z1 products = Lemma 3 |
| `bigraded.py` | ordered-pair (Fl) Cousin terms; signs, total-degree, fibre-wise Leray and $E_1$ tests (writes its table cache to `cache/` if the positivity_proof cache lacks it) |
| `regge_tails.py` | column = Regge term identification; (RT) tails; margins |
| `regge_complex.py` | Regge complexes $R(\lambda,j)$ at all $j\le l_2+3$; Bott-rule fit |
| `gl2_swap_check.py` | $H_j(l;\nu)=-q^{l-j}H_l(j;\nu)$ on the tables |
| `results/` | outputs of the above |

Inputs read: the scripts import `../positivity_proof/{vtable,residue,so6ser}.py` and read the cached table `../positivity_proof/cache/vtab_G30_c14.pkl`, the per-$m$ arrays `../data_run/results/tight_{spinor_n160,singlet_n130}_p*.npz` (outputs of `tight.py`, which reads no data) and `../positivity_proof/results/tight_series_n70.json` (cross-check only). No baseline or uplift data is read. Second pass: `regge_tails.py`, `regge_complex.py` and `gl2_swap_check.py` read the full-ball $\mathcal S_k$ class tables `../../data/large/sk_tables/S46_full.json.gz`, written by `../data_run/s_rule.py` (via `sk_stream.py`, which reads no data); $Z_8$ is not read but derived from Theorem Z. `fpmatch.py` reads nothing.
