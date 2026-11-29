# complex — looking for a complex whose Euler characteristic is $\Psi_l$ (Cor. 4)

Started 2026-11-29 as a side session of the orchestrator. Parent: [`../STATUS.md`](../STATUS.md) (Conjecture C). Input: [`../positivity_proof/PROOF_POS.md`](../positivity_proof/PROOF_POS.md) (Cor. 4, Lemma 3, Prop. 5, §7) and the (S′) rule of [`../data_run/STATUS.md`](../data_run/STATUS.md). The full write-up is [`NOTE.md`](NOTE.md). Files are written only in this folder, and nothing is committed.

**Status: no complex constructed; positivity is still unproved.**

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

## Structural lead (NOTE §4)

- $b(m,k)$ is a double residue at $(z,x)=(q^{-k},q^{-k'})$, with $k'=m+1-k$ (Theorem A combined with Lemma Z2).
- Lemma Z3 is the Weyl antisymmetry $s_{e_1-e_2}$ of the $\mathfrak{gl}(2)$ Levi.
- $H_{l+p}$ is a GL(2) Weyl numerator at the $\rho$-shifted weight $(l+p,l)$. Theorem Z is its vanishing at the singular weight $p=0$. The edge heads correspond to $\det^l$.
- Prop. 5 supplies the SO(6) part, so the flag variety is $OG(2,10)$.
- Proposed: the Cousin complex of an equivariant sheaf on a space stratified by the cells $\{k,k'\}$ (codimension $m-2$), with the open cell $V_2$. A vanishing theorem would give positivity, (S′) and $H_j\ge0$ at once.
- The open step is to identify the space and the sheaf whose fixed-point contributions are the full blocks.

## Next steps

See NOTE §5.
1. Match the abelian double residue $\zeta_mW_k(q^{-m})$ (Lemma Z1) with a candidate $\mathbb C^*_z\times\mathbb C^*_x$ fixed-point formula. The finite factors of NOTE §4(d) are the first test.
2. Bigraded $(k,k')$ profile (Cousin double complex, $E_1$ inequalities).
3. The explicit Cousin coboundary on small grades, once a candidate exists.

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
| `results/` | outputs of the above |

Inputs read: the scripts import `../positivity_proof/{vtable,residue,so6ser}.py` and read the cached table `../positivity_proof/cache/vtab_G30_c14.pkl`, the per-$m$ arrays `../data_run/results/tight_{spinor_n160,singlet_n130}_p*.npz` (outputs of `tight.py`, which reads no data) and `../positivity_proof/results/tight_series_n70.json` (cross-check only). No baseline or uplift data is read.
