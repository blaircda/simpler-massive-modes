# constructive/ — STATUS

Inverse strategy: guess a manifestly positive SO(10) module, check only its restriction to $R^9_n$. Details in `NOTE.md`.

## Pre-registration (written 2026-12-02, after design-stage comparisons at q-degree ≤ 4 only, before any comparison beyond)

**Family.** Graded Levi ($SO(8)\times GL_1$) Fock algebras $F$ over the null cone of $\mathbb C^{10}$ with the Theorem-Z oscillator content: $x_m$ ($8_v$, boson, depth $m+1$) and $\theta_m$ ($8_s$, fermion, depth $m+\tfrac12$). The candidate module is $\Gamma(Q_{10}\setminus0,\,F\otimes\mathrm{Sym}\,O(1))$, pushed to SO(10) by Borel–Weil: $V_{(c+t;\lambda)}$, $t\ge0$, $c+t\ge l_2$. Its positivity is manifest. Charges: $c_x(m)=\alpha(m-1)$, $c_\theta(m)=\tfrac12+\beta(m-1)$.

**Candidates (fixed; no relations will be added after this point):**

| id | α | β | relations ($8_c$ part of $\slashed x_i\theta_j$) |
|---|---|---|---|
| C1 | 2 | 1 | all $(i,j)$ |
| C2 | 3 | 1 | all $(i,j)$ |
| C3 | 2 | 1 | $(1,1)$ only |
| C4 | $x_1$ only | 1 | all $(1,j)$ |

Design-stage kills (n ≤ 5, recorded, not candidates): split Fock with any additive charges (exhaustive, `design_charges.py`), including the physical light-cone boost weights (0, ½) and the finite superparticle.

**Computation.** Exact Levi character by linear algebra over GF(32003): monomials minus rank of the relation span, per (degree, charge, fermion number, dominant weight) (`levi_quot.py`). Then SO(8) decomposition and Borel–Weil. No product formula is claimed. Reach: the largest degree that runs in ≤ 1 h per candidate (target ≥ 12).

**Target.** $R^9_n$ for $n\le 40$ from `uplift_structure/data/r9_to40.json` (= Cor. A1 closed form, `pole_sum/data_run/results/r9_closed_n70_verify.txt`). Compared in `verify.py`, which no builder imports; restriction by Gelfand–Tsetlin interlacing.

**Criteria.** Survive = $\mathrm{Res}=R^9_n$ at every computed level. Kill = first mismatch. Report the level, excess and deficit (irreps, dimensions). If any candidate survives past $n=13$: extend toward $n=40$/70 and state what a proof needs.

## Results (2026-12-02)

- **Anchor verified to degree 30.** $\mathrm{Res}\,\mathrm{Hilb}\,\mathbb C[J_\infty(Q_{10})]=\mathrm{PE}[9\sum q^m]/(1-q)$ irrep by irrep. The Borel–Weil engine is calibrated on $\mathbb C[Q_{10}]$. Finding: the *split* (associated-graded) arc bundle overcounts from degree 4. Non-split $P$-modules delay trajectory starts (`results/anchor_D30.txt`).
- **Design stage:**
  - Physical boost weights die at n=4 (+16).
  - The superparticle predicts the full super-PL through $q^4$ except one 144, so it dies at n=5.
  - Split Fock with additive charges: **0 admissible assignments at n≤5** (exhaustive, explicit contradiction, NOTE §3).
- **Pre-registered C1–C4: all killed at n=6**, deficit only, no excess. C1 and C3 are missing 144+16+126 (SO(9) dim 286); C2 and C4 additionally miss 320 (dim 606) (`results/verify_C1-C4.txt`). The data need component-dependent *shifts of trajectory starts*. Relations can only delete trajectories, and additive charges cannot shift them predictively (NOTE §4).
- No survivor, so step 4 (proof requirements) does not apply. Next: honest non-split $P$-module bundles, with n≤8 as the kill test (NOTE §6).
