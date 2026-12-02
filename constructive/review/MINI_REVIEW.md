# constructive/ — mini-review (2026-12-02)

Scope: `STATUS.md`, `NOTE.md`, all scripts and `results/`; context `pole_sum/SUMMARY.md` §1, §6 and `uplift_structure/STATUS.md` S6–S8. Re-runs were made on a scratch copy, so nothing under `results/` was touched. Reviewer probes: `review/bott_chi.py`, `review/bott_fock.py`.

## 1. Soundness: **sound; every kill reproduces**

**Re-runs.** Each of these is identical to the stored output (diffed):
- `design_charges` (0 admissible, 2.7 min), `design_low`, `design_witness`, `design_kappa` (K1–K4, Kx–Kz rebuilt at degree 4);
- the D1 kill (+16 at n=4) and the D2 kill (−128 at n=5);
- C1–C4, rebuilt with `levi_quot` at degree 6, through `verify.py` and `explain_kill.py`;
- `lc0_vs_unique_n8`, and `lc0_vs_canonical` for n≤8;
- `anchor.py` at degree 14 rather than 30: (A) and (B1) PASS, and (B2) shows the same +45 at degree 4.

**Calibrations.** The two calibrations claimed in NOTE §4 are opt-in, and their outputs are not in `results/`. I re-ran both:
- `CHECKW=6`: 525 non-dominant spaces, 0 mismatches;
- `levi_quot … none` equals `levi_fock` to degree 8.

**n=6 deficit, checked independently** (by hand, plus my own Weyl-dimension and partition-function code, not the engine).
- To fibre degree 5, C1's Levi module is $\{1, x_1, \theta_1, x_1^2, (x_1\theta_1)_{56}, \Lambda^2\theta_1, \theta_2, x_2\}$. The κ relation removes only the $8_c$ of $x_1\theta_1$.
- Borel–Weil at degree 5 gives 8 irreps, dim 8363. From $\prod((1+q^k)/(1-q^k))^8/16$, $\dim R^9_6=8649$. The difference, 286, equals 16+126+144.
- C1's heads at n=6 are $320+560$. S8's unique $E_6$ is $16+126+144+320+560$, so the missing classes are forced.
- C2 and C4 lose 320 because $x_2$ (charge 4) sits at fibre degree 7. On restriction, 320 → 231+44+36+9.

**Bookkeeping is right.** A slip here would make every kill spurious, so I checked it directly.
- $\dim r^9_n=1,9,60,329,1566,6684$.
- $R^9_2=10$ is the SO(10) 10 at degree 1, and $R^9_3=70=54+16$. So the offset $n=d+1$, the vacuum $=r^9_1$, and the 256/zero-mode stripping agree on both sides.
- Borel–Weil starts each trajectory at $N=\max(c,l_2)$ with $t\ge0$, and it is calibrated by (B1).
- The 16 vs $\overline{16}$ convention cannot matter, because restriction sees only $|l_5|$.

**Integrity.**
- *Builders.* `chars`, `levi_fock`, `levi_quot` and `anchor` import only `so10_uplift/weights.py`, which is machinery and reads no data.
- *Data readers.* Only `verify`, `explain_kill`, `upper_bound` and `design_*` read data, and `design_*` are hard-capped at CAP=4.
- *Dead code.* None found. Every claimed result is produced by an executed path.

**Overstatement: the anchor.** (A) is a one-line identity on the torus once regularity is known: $10\to9+1$ turns $\mathrm{PE}[10\sum q^m]\prod_{m\ge2}(1-q^m)$ into $\mathrm{PE}[9\sum q^m]/(1-q)$. Regularity (Mustaţă) is cited, as in S6(ii). So the degree-30 run tests the engine, not the physics. Tag it "proved (one line)".

**Cosmetic: two depth conventions.** NOTE §4 uses "depth" $=n-N$ (builder depth + 1), while §2 uses fibre degree − charge. So §4 lists $x_1\theta_1$ at depth 9/2, though its §2 depth is 7/2.

**Pre-registration timing: harmless for the kills.**
- A kill does not depend on when the candidate was registered; registration timing matters only for a survival.
- The n=6–8 heads were already public in S8(i), and $E_6$ is listed there. So the n=6 test was never blind.

## 2. Scope

**The additive no-go is exhaustive, and stronger than stated.** I checked each witness's source list by hand; each depends only on which sources reach a given depth. The five witnesses are pure inequalities:
- $a\le1$, $b\le\tfrac12$, $b'\ge\tfrac32$ and $a+b\ge\tfrac32$ force $a=1$ and $b=\tfrac12$;
- the n=5 singlet then needs $2a\le0$ or $b'\le-\tfrac12$, and both are false.

So the contradiction holds for all real charges, and the scan window is irrelevant. The family it covers: split, one charge per mode, Theorem-Z oscillator content, no relations.

**What C1–C4 exclude.** Only four linear rules.
- Mode-by-mode charges with κ survive. For example, n=6 asks for $c(\theta_1)=-\tfrac12$, $c(\theta_3)=\tfrac32$ and $c(\theta_4)\le\tfrac12$.
- The design stage had left $c(\theta_1)\in\{-\tfrac12,\tfrac12\}$ open, and the linear rule fixed it at ½. So part of the n=6 kill (the 126) comes from that rule choice, not from structure. NOTE §4 states this honestly.
- Left open: non-split P-modules, other fermion content (θ in the full 16), super-arc algebras, and non-bundle modules.

**The "starts must shift" diagnosis is right, and it fits S8.**
- C1 already realises $T_2$ as "next mode, charge +1". $x_2$ at N=2 gives the 320 $=T_2(45)$, and that needs α=2. $\theta_2$ gives the 144 at n=5 $=T_2(16)$.
- The missing 144 at n=6 is S8(i)'s $16\otimes45\supset144$. In bundle terms, it is the $t=1$ section of the $(x_1\theta_1)_{8_c}$ trajectory whose $t=0$ bottom (a 16 at n=5) must be absent.
- That is the removal of a *bottom*, not of a trajectory. Levi relations cannot do it; NOTE is right there.

**The two unscheduled files.** Both compare LC0 (D1 rebuilt with `levi_quot`, no relations) against `so10_uplift/data/R10.json`: the canonical uplift, unique for n≤8.
- Only verification-side scripts read it, and no builder imports it, so rule 1 is respected.
- But the n≤8 uplift has now been looked at in this folder (and was in S8 already). **n≤8 is not an out-of-sample window for the next candidate.**
- `lc0_vs_canonical_n24` compares against a non-unique uplift past n=8 and, by NOTE's own account, proves nothing. That is bloat.

## 3. Relation to goals

**Reviewer probe (not pre-registered; `review/bott_chi.py`).** Bott-signed Euler characteristic: χ of the *split* associated-graded arc bundle, with Bott signs on $(c+t;\lambda)$ for $c+t<l_2$.
- χ equals $\mathrm{Hilb}\,\mathbb C[J_\infty Q_{10}]$ irrep by irrep through degree 14.
- So §1 (B2)'s "non-splitness delays starts" is exactly Bott cancellation, with $H^{>0}=0$.
- Consequence: when higher cohomology vanishes, the $H^0$ of a non-split bundle is a Bott alternating sum over its *Levi-graded* content. It can be computed without building any non-split module.
- `review/bott_fock.py`: the same χ for six linear rules of the split Fock family fails at n≤5, and for α=2 it is sometimes negative. Bott signs do not rescue the existing family.

**Is the next step worth a session?**
- *As written* (construct non-split P-modules, kill at n≤8): **no.** The window has been seen, and building the modules is the expensive half.
- *As a χ-screen:* **yes, one short session.**
  - Pre-register the Levi content: θ in $16=8_s(+\tfrac12)\oplus8_c(-\tfrac12)$, x in $y^\perp=8_v(0)\oplus1(1)$, plus κ.
  - Compute the Bott-signed χ, and kill on restriction at $9\le n\le12$.
  - One χ run covers every non-split extension of that graded content with $H^{>0}=0$.
  - Only a survivor justifies building the module and seeking a vanishing theorem.
- What this route could add that the others cannot: a χ is a $W(D_5)$-alternating sum, the same shape as Cor. D. So a survivor would recast (E) as a cohomology-vanishing statement. That is a new positivity *mechanism*, not a new formula.
- If the χ-screen dies, pause constructive/ with the rest.

**Bloat.** Drop or footnote `lc0_vs_canonical_n24.txt` and the NOTE §4 side diagnostic. Retag anchor (A). Unify "depth". Store both calibration outputs in `results/`. Otherwise the folder is lean (about 1000 lines, 10 small results).

## Verdict

1. Computationally sound. Every kill reproduces exactly, the n=6 deficit (286 = 16+126+144) checks out independently, and the target series and bookkeeping are right. There is no circular seeding.
2. The additive no-go is a clean argument valid for all real charges. C1–C4 kill only four linear rules: the 126 deficit comes partly from the rule's $c(\theta_1)=\tfrac12$.
3. The diagnosis (bottoms must be removed, not trajectories) is correct, and it matches S8's $T_2$ and $16\otimes45$ heads.
4. New: Bott-signed χ of the split arc bundle equals the arc space through degree 14 (unregistered probe). The non-split mechanism is therefore Bott cancellation, which can be screened cheaply on Levi characters.
5. Run at most one short χ-screen session, pre-registered, killed at 9≤n≤12 (n≤8 is already seen). If nothing survives, pause the constructive route.
