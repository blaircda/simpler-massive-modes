# constructive/chi_screen — mini-review (2026-12-02)

Scope: `STATUS.md`, `NOTE.md`, all scripts, `results/`. Context: `../../review/MINI_REVIEW.md`, `../../../pole_sum/SUMMARY.md` §1. All re-runs wrote to a scratch directory, so `results/` was not touched. Reviewer probes are in this folder: `loc_check.py` and `edge_diff.py`.

## 1. Soundness: **sound; every claim reproduces**

**Re-runs.** These match the stored outputs exactly (diffed): `calibrate.py 16` for (a)–(d); `run_variants.py 11` followed by `verify_chi.py` on V1–V8; `design.py`; `explain_V5.py`. All of them run in seconds. `results/calibrate_six_n6.txt` also carries six lines of `bott_fock` output below the `verify_chi` output, and the per-level counts agree.

**Bott rule** (`chi_engine.bott`): correct.
- The shift is the doubled $\rho_{D_5}=(4,3,2,1,0)$. A weight is singular iff $|v_i|=|v_j|$ for some $i\neq j$, two zeros included. The sign is the parity of the sorting permutation, since paired sign flips have determinant $+1$. With an odd number of negatives, the last entry is flipped only if it is non-zero.
- Hand-checked: $(d,c,\lambda,t)=(6,-3,(1,1,0,0),1)$ gives $+1\cdot\mathbf 1$, and $(7,-1,(1,0,0,0),0)$ gives $-1\cdot\mathbf 1$ (×10).

**Independent check (`loc_check.py`).** This probe shares no code with the engine. It computes the χ of V5 as a $W(D_5)$ localization sum, $\frac1{192}\sum_{w}w\big[\mathrm{PE}_L/((1-qe^{\epsilon_1})\prod_{\Phi(\mathfrak u)}(1-e^{-\alpha}))\big]$, in exact rationals at generic torus points, and compares it with the Weyl characters of the engine's output.
- Degree 7 (n=8): equal at 2 points.
- Degree 8 (n=9): equal.
- Negative control: dropping the singlet −1 from the n=8 output makes the comparison fail, as it should.

So V5's n=8 result is confirmed independently: χ has singlet −1, and the spinor class has net +1 against the uplift. In the 18 Levi sources, the singlet terms add to $+1-1+2+5-10+2=-1$. In the spinor class the 16 terms cancel to 0 and the $\overline{16}$ terms add to +2, against 1 in the uplift.

**Excess-only at n=9 (V1, V2, V3, V6): confirmed.** The deficit dimension is 0 in each case. These contents are too large already at n=3–4, so only extra relations or $H^{>0}\neq0$ could repair them, and both are outside the screen.

**V5's kill is the cleanest of the eight.**
- V5 has no relations, so the CI caveat about odd relations (calibration (c)) does not apply to it.
- χ<0 does not depend on the target, so it does not matter that n=8 was in the seen window.
- Missing from NOTE: χ(V5)<0 at the singlet recurs at n=10 (shown in the `results` n=10 line).

**Integrity.**
- No circular seeding. The builders import only `chars.py`. The data readers are verification-side, and no builder imports them. `design.py` is capped at n≤5.
- No dead code. Every reported number comes from an executed path.

**Pre-registration.**
- Timing cannot be checked independently. The folder is untracked, and `STATUS.md` was edited after the results (mtime 15:13). The frozen `VARIANTS` dict (15:10) is older than the verify output (15:12), and that is consistent with the claim.
- **Overstatement.** `results/design_n5.txt` already shows 7 of the 8 "pre-registered" variants dead at n≤5: V2, V3, V6 at n=3; V1, V4 at n=4; V7, V8 at n=5. Their "deciding" n=9 kills are formally correct but redundant: a restriction mismatch at n=3 is just as fatal as one at n=9.
- So the screen made **one** genuine out-of-sample test (V5), plus seven controls.
- The selection on seen data does not *weaken* the list, because the discarded combinations really are dead. But "all 8 pre-registered variants killed" overstates the breadth. What is actually excluded is a 60-point discrete grid (2 X × 5 θ × 3 κ × 2 twists), and the n≤5 data alone kills 58 of those points.

## 2. The V5 near-miss

**How much is the n=6,7 match worth?**
- Through n≈8 the uplift is unique up to class. So "χ = the uplift" is equivalent to "restriction matches and χ≥0"; it is not extra evidence.
- The content was Regge-forced (NOTE §3) and then selected at n≤5. So at each level the large-N classes are fixed by Theorem Z, and the new information is in the low-N heads.
- Even so, two unseen levels match with zero continuous parameters. The match includes $E_6=16+126+144+\dots$, reached through Bott-negative bottoms.
- That is **moderate, real evidence** that Bott cancellation reproduces the first heads. It is not evidence that the content is right.

**Is the edge-class failure structural?** Only in the generic sense.
- `edge_diff.py` compares χ(V5) with the stored canonical uplift by class. At n=8 the difference is supported only on the two edge classes. From n=9 on it spreads to non-edge classes: 7, 25, 45 and 62 differing classes at n=9–12.
- Beyond n=8 the uplift is non-unique, so those class-level differences are partly gauge. But the restriction excess grows independently of the uplift choice: 77, 298, 926, 2523.
- In any $W(D_5)$-alternating sum, Bott cancellation is densest at the lowest regular $\rho_{10}$-shifted weights. So a content that is right at large N will **first** fail exactly at $(0;0)$ and $(\tfrac12;\tfrac12^4)$.
- The coincidence with the inductive route's tight classes is therefore the shared Cor. D / Weyl-alternating shape, not a shared obstruction. The link to `sss` failing at n=8 is untested and should stay tagged [argument].

**Is there an honest next test?** No.
- Every repair would have to be fitted on seen data: mode-dependent chirality, per-mode twists, extra relations.
- n=9–12 is now also seen for V5's direction, because its mismatches there have been printed.
- A new candidate would need its rule fixed by principle *before* looking, and a deciding window at n≥13. No such principle has been identified; translating `scs` into a per-mode Levi content is not canonical. I would not schedule this.

## 3. Relation to goals

**Pause the constructive route? Yes**, as agreed in advance. One real candidate was tested cleanly and failed with χ<0, which is the strongest kind of kill.

**Honest state of the existence question.** Restriction $\mathrm{Res}\,A_n=R^9_n$ is proved at every level for the explicit pole-sum uplift $A_n$, and $A_n\ge0$ is verified to n=80, so existence of the III.B uplift is established through n=80. Existence at all levels is unproved: both proof routes stall at the same two Weyl-tight edge classes, and neither has produced a positivity mechanism that survives its own falsifier.

**Next step.** Pause the whole proof search. Record the result as "existence verified to n=80, restriction proved for all n, positivity open", with the edge classes $(0;0)$ and $(\tfrac12;\tfrac12^4)$ named as the crux. Do not open a new route without a new idea that fixes those two classes a priori.

**Bloat and edits.**
- Reword "all eight pre-registered variants killed" to "one genuine candidate (V5) and seven controls already dead at n≤5".
- Add V5's χ<0 at n=10.
- Retag the `sss` link [argument, untested]; NOTE already does.
- Otherwise the folder is lean (about 640 lines, 5 small results).

## Verdict

1. Computationally sound. All outputs reproduce exactly, the Bott rule is correct, and V5's n=8 χ is confirmed by an independent localization formula with a passing negative control. There is no circular seeding or dead code.
2. The screen is narrower than advertised. 7 of the 8 variants were already dead in the n≤5 design scan, so V5 was the only genuine test. Its χ<0 kill is target-independent and clean.
3. V5's match through n=7 is moderate evidence that Bott cancellation produces the first heads. Its first failure at the edge classes is what any Weyl-alternating sum would show; from n=9 on the errors spread.
4. No non-post-hoc repair exists. Pause the constructive route.
5. Pause the whole proof search: restriction is proved for all n, existence is verified to n=80, and positivity at the two edge classes is the open crux.
