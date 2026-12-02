# constructive/chi_screen — STATUS

Bott-signed χ screen of Levi-graded contents over $Q_{10}$ (brief: `constructive/review/MINI_REVIEW.md` §3). Details in `NOTE.md`.

## Calibration (before registration; NOTE §2–3)
- `calibrate.py 16`: arc χ = Hilb C[J∞Q10] to degree 16 (reviewer's result); bosonic CI elimination χ-transparent; odd arc-κ in CI form is not (fails from degree 5). The six `bott_fock` rules die as the review found.
- `design.py` (target capped at n≤5): of 60 combinations only X=T, θ=Q survives n≤5.

## Pre-registration (2026-12-02, written before any candidate χ beyond degree 4)

**Content** (`variants.content`; c = GL₁ charge, d = fibre degree, m ≥ 1, no zero modes):
- $x_m$: T = $y^\perp/y$ = $8_v(0)$ at $d=m+1$; P = $y^\perp$ = $8_v(0)+1(+1)$ at $d=m+1$.
- $\theta_m$:
  - S = ker ẏ = $8_s(+\tfrac12)$ at $m+1$;
  - 16A = $8_s(+\tfrac12)+8_c(-\tfrac12)$ at $m+1$, minus the arc-κ relation $8_c(+\tfrac12)$ at $m+2$ (CI);
  - Q = 16/ker ẏ = $8_c(-\tfrac12)$ at $m$ (the κ-gauge quotient).
- Transverse κ (CI, per pair, at $d(x_i)+d(\theta_j)$, charge additive): κ_s = $8_s$ part of $\slashed x_i\theta_j^{8_c}$.
- Twist C1: $x_m\otimes O(2(m-1))$, $\theta_m\otimes O(m-1)$.

**Variants (frozen):**

| id | X | θ | κ | twist | motivation |
|---|---|---|---|---|---|
| V1 | T | S | – | – | Theorem-Z content, split (κ-constraint gauge) |
| V2 | P | S | – | – | honest super-arc of $\{Y^2=0,\slashed Y\Theta=0\}$, θ₀=0 |
| V3 | P | 16A | – | – | review's literal content (θ∈16, x∈y^⊥, κ) |
| V4 | T | 16A | – | – | as V3, Theorem-Z x |
| V5 | T | Q | – | – | Theorem-Z depths, θ in κ-gauge quotient |
| V6 | P | Q | – | – | V5 with x∈y^⊥ |
| V7 | T | Q | κ_s | – | V5 + P-equivariant transverse κ |
| V8 | T | Q | – | C1 | V5 with the C1 Regge twists |

**Test.** `run_variants.py` (builder: imports no data) computes $\chi=\sum_{t\ge0}\mathrm{BWB}$ of PE[content] to q-degree 11, i.e. n ≤ 12. `verify_chi.py` (separate) restricts to SO(9) and compares with $R^9_n$ from `uplift_structure/data/r9_to40.json`.

**Criteria.**
- Kill: a mismatch at 9≤n≤12, or a negative SO(10) coefficient at n≤12.
- Survive: exact match on 9≤n≤12 and χ≥0.
- n≤8 is reported separately (seen; non-deciding).
- No variant is changed after its result. A survivor is extended to n≈20–24.

## Results (2026-12-02; `results/verify_V1-V8_n12.txt`, NOTE §4–5)
- **All eight killed** — but, per the mini-review (`review/MINI_REVIEW.md`), V1–V4 and V6–V8 were already dead in the $n\le5$ design scan (V2, V3, V6 at $n=3$; V1, V4 at $n=4$; V7, V8 at $n=5$), so this is **one genuine out-of-sample test (V5) and seven controls**. First deciding failures:
  - V1, V2, V3, V6: mismatch at n=9 (excess only).
  - V4: χ<0 at n=7 (SO(10) 45).
  - V5: χ<0 at n=8 (singlet −1, 16 +1; confirmed by an independent localization check, `review/loc_check.py`), a mismatch at n=9, and χ<0 again at the singlet at n=10.
  - V7: χ<0 at n=5 (16). V8: χ<0 at n=5 (45).
- **V5 near-miss.** It equals the unique uplift through n=7, beyond its n≤5 design window. It fails at n=8, exactly at the two tight edge classes (0;0) and (½;½⁴).
- No survivor, so step 3 does not apply. **Recommendation: pause the constructive route.**
