# constructive/chi_screen — Bott-signed χ screen (2026-12-02)

Question (brief: `../review/MINI_REVIEW.md` §3). Is there a Levi-graded content over the null cone $Q_{10}$ whose Bott-signed Euler characteristic χ restricts to $R^9_n$ and is non-negative? Such a content would be a candidate for an honest module: a non-split $P$-algebra with that Levi character and $H^{>0}=0$.

**Answer: no, for all eight pre-registered variants.** One variant, V5, matches the unique uplift exactly through n=7, beyond its design window (n≤5). It then fails at n=8 with χ<0. Tags: **proved**, **verified** (exact computation, stated range), **argument**.

## 1. Method

The content is a list of signed generators $(d,c,\text{stat},\lambda)$: fibre degree, GL₁ charge, statistics, and an SO(8) irrep $\lambda$. Relations carry sign −1.

- The fibre algebra's Levi character is taken as PE[gens − rels]. This is the complete-intersection (CI) convention.
- Then $\chi=\sum_{t\ge0}\mathrm{BWB}_{D_5}$ at degree $d+t$ (`chi_engine.py`; the Bott rule is copied from `../review/bott_chi.py`).
- χ depends only on the Levi character. So one χ covers every $P$-equivariant extension of that content. It equals $H^0$ exactly when $H^{>0}=0$.
- If χ is negative anywhere, no such extension has vanishing higher cohomology. If χ is non-negative but its restriction is wrong, any extension with $H^{>0}=0$ has the wrong restriction.
- Conventions are those of `../NOTE.md` §0: q-degree $d$ ↔ level $n=d+1$, and no fermion zero modes.

## 2. Calibration (`calibrate.py 16` → `results/calibrate_D16.txt`, `results/calibrate_six_n6.txt`)

- **(a) verified, degrees 0–16.** χ(split arc bundle, $y_k\in y^\perp=1(+1)\oplus8_v(0)$ at degree $k+1$) $=\mathrm{Hilb}\,\mathbb C[J_\infty Q_{10}]$, irrep by irrep. This reproduces the reviewer's result, which `../review/bott_chi.py 14` also re-runs as PASS.
- **(b) verified, degrees 0–16.** The same holds with $y_k$ in the full 10 and the arc relations $(Y\cdot Y)_k$, Levi content $1(0)$ at degree $k+2$, entered as CI. So bosonic elimination through the base coordinate $y_0$ is χ-transparent, as expected for a regular sequence in a domain.
- **(c) verified, fails from degree 5.** For fermions the analogue fails. Take $\theta_m\in16$ with the arc-κ relation $8_c(+\tfrac12)$ at degree $m+2$ (the $\slashed y_0\theta_m$ term) in CI form; its χ differs from simply deleting $\theta_m^{8_c}$.
  - [argument] The order-1 relation $y_0\theta_1^{8_c}$ is an odd monomial, hence not regular: $\theta_1^{8_c}$ survives as $y_0$-torsion.
  - So CI is the wrong χ for odd relations that are linear through $y_0$. The honest super-arc space eliminates $\theta^{8_c}$ instead; V2 does this.
- **(d) verified.** The six linear split-Fock rules of `../review/bott_fock.py` give the same per-level failure counts at n≤6 through `verify_chi.py`. This includes the negative 45 at n=5 for α=2. The screen kills what it should.

## 3. Design stage and the Regge constraint

`design.py` scanned 60 combinations to q-degree 4 (n≤5), with the target hard-capped at n=5 → `results/design_n5.txt`.
- Every content with $x\in y^\perp$ dies at n=3, with an extra SO(9) 9+1.
- Every content with θ at degree $m+1$ (S, 16, 16A) dies at n=4 or 5.
- The full 16 at degree $m$ (16Q) dies at n=2.
- Only X=T, θ=Q, untwisted and without κ_s, passes. κ_c is vacuous for Q, since Q has no $8_s$.

[argument] This is the Regge limit. At large $N$, SO(10)→SO(9) branching is triangular up to $l_5\to-l_5$. So for every uplift the Regge limit is forced to equal Theorem Z's $Z_8$, up to chirality.
- Since the limit of χ is PE over depths $d-c$, a content must have $8_v$ at depths $m+1$ and one spinor at depths $m+\tfrac12$.
- The singlet in $y^\perp$ (depth $m$) is extra; this explains the n=3 deaths.
- $\theta\in16$ at degree $m+1$ carries an extra $8_c$ at depth $m+\tfrac32$.
- The κ-gauge quotient $16/\ker\slashed y=8_c(-\tfrac12)$ at degree $m$ is exactly Regge-consistent (chirality-flipped $Z_8$).

## 4. Pre-registered variants and results (`STATUS.md`; `run_variants.py 11`, `verify_chi.py` → `results/verify_V1-V8_n12.txt`)

| id | content | n≤8 (seen, diagnostic) | deciding failure | first failing irreps |
|---|---|---|---|---|
| V1 | $8_v(0)$@$m{+}1$; $8_s(+\tfrac12)$@$m{+}1$ (split Theorem Z) | dev. n=4: +16 | n=9 mismatch | excess only, dim 9688: +9·1, +9·9, +19·16, … |
| V2 | $y^\perp$@$m{+}1$; $8_s(+\tfrac12)$@$m{+}1$ (super-arc) | dev. n=3: +1+9 | n=9 mismatch | excess only, dim 237 621 |
| V3 | $y^\perp$; 16 + arc-κ (CI) | dev. n=3: +1+9 | n=9 mismatch | excess only, dim 237 617 |
| V4 | $8_v(0)$; 16 + arc-κ (CI) | dev. n=4: +16 | **n=7: χ<0** | SO(10) 45: −1 |
| V5 | $8_v(0)$@$m{+}1$; $8_c(-\tfrac12)$@$m$ (κ-gauge quotient) | **match n≤7**; n=8 χ<0 | **n=8: χ<0**; n=9 mismatch | n=8: SO(10) 1: −1, 16: +1 |
| V6 | $y^\perp$; $8_c(-\tfrac12)$@$m$ | dev. n=3: +1+9 | n=9 mismatch | excess only, dim 237 714 |
| V7 | V5 + κ_s ($8_s$ part of $\slashed x\theta$, CI) | n=5 χ<0 | **n=5: χ<0** | SO(10) 16: −1 |
| V8 | V5 with C1 twists | n=5 χ<0 | **n=5: χ<0** | SO(10) 45: −1 |

V5's n=9 mismatch: −1 singlet, +9, +2·16, +36 (excess dim 77, deficit 1).

**All eight are killed.** No variant was changed after its result.

## 5. V5, the near-miss (`explain_V5.py` → `results/explain_V5_n8.txt`; seen data, diagnostic)

- **verified.** χ(V5) equals the stored uplift class by class at n=6 and n=7, where the uplift is unique up to class. That uplift was not used in the design, which looked only at n≤5.
  - At n=6 this supplies exactly the 144+126+16 that killed C1–C4 (`../NOTE.md` §4).
  - It does so through Bott-negative bottoms. Example (checked by hand): $(x_1\theta_1)_{56}$ at charge $-\tfrac12$ gives $-\overline{16}$ at n=4, which cancels $\theta_2$'s premature 16bar.
  - So the review's mechanism (Bott cancellation removes trajectory bottoms) is real for the superstring content too.
- **verified.** At n=8, χ(V5) − uplift is $-1$ at the singlet $(0;0)$ and $+1$ at $(\tfrac12;\tfrac12^4)$. These are exactly the two tight edge classes of `../../pole_sum/SUMMARY.md` §1, the lowest regular $\rho_{10}$-shifted weights.
  - The Levi sources are a distributed cancellation (18 terms, $t=0,1,2$), with no single culprit.
- [argument, not tested] V5 has a single spinor chirality, $8_c$ for every mode. The canonical uplift needs mixed chiralities `scs`, and the single-chirality `sss` fails at n=8 (SUMMARY §1). The coincidence of level suggests V5 fails for the same reason. A mode-dependent chirality rule would have to be fitted on seen data (n≤8), so it was not tried.

## 6. Scope

**Excluded:** for each of V1–V8, every $P$-equivariant algebra over $Q_{10}$ with that Levi character and $H^{>0}=0$, whose $H^0$ would restrict to $R^9_n$, n≤12.
- For V5, V7 and V8 the exclusion is stronger: χ<0, so higher cohomology cannot vanish for any extension.

**Caveats:**
- V3, V4 and V7 use CI for odd relations. Calibration (c) shows this is not the χ of the honest quotient when the relation is not regular. Their χ is the χ of the stated virtual content, not of an algebra.
- V2 (elimination) is the honest super-arc version of V3.

**Stronger exclusion for V5: $H^{\ge2}=0$ is also impossible (2026-12-04, audit follow-up, `AUDIT_0312.md` §3.5; status: proved, given the stated χ).** This allows $H^1\ne0$.

*Argument.* For a $P$-equivariant extension $\mathcal E$ of V5's content, $\chi=\sum_i(-1)^iH^i(\mathcal E)$ as SO(10) characters (§1). V5 has no relations, so its χ is that of the honest content.
- If $H^{\ge2}(\mathcal E)=0$, then $H^0=\chi+H^1$ with $H^1$ a genuine module.
- Restriction to SO(9) preserves non-negativity, so $\mathrm{Res}\,H^0-\mathrm{Res}\,\chi\ge0$.
- If $\mathrm{Res}\,H^0=R^9_n$, the difference $D_n=\mathrm{Res}\,\chi-R^9_n$ must be $\le0$ at every SO(9) irrep. A single positive entry excludes the extension.
- If only $H^{\ge3}=0$ is assumed, then $\mathrm{Res}\,H^2=\mathrm{Res}\,H^1+D_n\ge D_n^+$, so $\dim H^2\ge\dim D_n^+$.

*Data* (`../../audit_followup/proofs/v5_h1_obstruction.py` on χ(V5) regenerated to $n=16$ → `results/v5_h1_obstruction_n16.txt`; the $n\le12$ part reproduces `results/verify_V1-V8_n12.txt` exactly):

| $n$ | positive part $D_n^+$ (SO(9)) | $\dim D_n^+$ |
|---|---|---|
| 8 | $16$ | 16 |
| 9 | $9+2\cdot16+36$ | 77 |
| 10 | $2\cdot9+5\cdot16+2\cdot36+128$ | 298 |
| 11 | $1+6\cdot9+10\cdot16+5\cdot36+44+2\cdot128+231$ | 926 |
| 12–16 | — | 2 523, 6 025, 12 922, 24 083, 41 343 |

- **Every level $8\le n\le16$ excludes $H^{\ge2}=0$.** The audit cites $n=8,9,11$; $n=10$ and $n\ge12$ exclude it too.
- Its dimension bounds $16,77,298,926,2\,523,6\,025,12\,922$ for $n=8..14$ are confirmed.
- Control: $D_n=0$ for $n\le7$, so the test excludes nothing there.

So a V5-type extension would need $H^2\ne0$, and $\dim H^2$ would have to grow at least as fast as the table.

**Not excluded:**
- contents with non-vanishing $H^{>0}$ (the screen is silent there; for V5, only $H^{\ge2}\ne0$ remains open, see above);
- other per-mode twists;
- mode-dependent chiralities;
- non-bundle modules.

Step 3 of the brief (extension and vanishing theorem) does not apply, since there is no survivor.

## 7. Recommendation

Pause the constructive route, as agreed in advance. What it adds to the record:
- the χ-transparency calibrations (b)/(c);
- the Regge-forced content (§3);
- V5's exact match through n=7, followed by its failure at exactly the two tight edge classes. Any future positivity mechanism has to handle these same two classes.

## Re-run (from the repo root; each run takes seconds)

```
bin/sage-run constructive/chi_screen/calibrate.py 16 $SCRATCH        # results/calibrate_D16.txt
for f in $SCRATCH/six_*.json; do bin/sage-run constructive/chi_screen/verify_chi.py $f 6; done   # results/calibrate_six_n6.txt
bin/sage-run constructive/review/bott_chi.py 14; bin/sage-run constructive/review/bott_fock.py 5
bin/sage-run constructive/chi_screen/design.py                       # results/design_n5.txt (target capped n<=5)
bin/sage-run constructive/chi_screen/run_variants.py 11 $SCRATCH     # chi of V1..V8 to n=12
for v in V1 V2 V3 V4 V5 V6 V7 V8; do bin/sage-run constructive/chi_screen/verify_chi.py $SCRATCH/${v}_D11.json 12; done   # results/verify_V1-V8_n12.txt
bin/sage-run constructive/chi_screen/explain_V5.py $SCRATCH/V5_D11.json   # results/explain_V5_n8.txt
```

**Integrity.**
- Builders (`chi_engine.py`, `variants.py`, `run_variants.py`, `calibrate.py`) import only `../chars.py` (machinery). They read no data.
- Data readers: `verify_chi.py` (target $R^9$), `design.py` (capped at n≤5) and `explain_V5.py` (stored uplift, n≤8, run after the verdict). No builder imports any of them.
- No χ files are stored; they regenerate in seconds.
