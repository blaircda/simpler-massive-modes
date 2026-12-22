# Referee report on `K3.md` (2026-12-22)

Second referee pass in this folder (first: [`REVIEW_RANGE.md`](REVIEW_RANGE.md)). Scripts for this report are in `/tmp/claude-1000/s/418623423316/scratchpad/review2/` (scratch, not committed; the key ones are named below).

## Verdicts

| section | claim | verdict |
|---|---|---|
| §1 | module = three-term formula at the seven blocks | **correct with repairs**: the data are right, the sentence "these are the seven $(D,N)$ in the range with $n\le15$" is false (two $n=15$ blocks were missing). I ran them: 0 mismatches. |
| §2 | deficit identity, $\delta\ge0$, $\mathrm{mult}\ge[k{=}1]-[k{=}2]$ for $N\ge3$ | **correct** as a conditional statement (given `PROOF_RANGE.md` §0, §2). The per-$\nu$ version needs one more sentence. |
| §3 | table of lowest $k=3$ terms; $p$ = number of $Z_8$ variables | **correct** |
| §4 | the §5 model fails in two $8_c$ blocks, hence an obstruction | **wrong**. The model is mis-specified. Its $(y_m,\text{lead}_S)$ rows are not the true leading rows, in every $8_c$ and singlet block, inside the range too. Corrected, model = module in 40/40 blocks, and the module's invariant function annihilates every corrected row pointwise. The two "failures" are reproduced by §5 itself: the $\Gamma_{3,2}$ family drops out at $D-2N=3.5$. "Obstruction" and "inconclusive" should both be withdrawn. |

## Findings

### Major

**F1. §4: the "obstruction" is a coordinate error in the model, not a failure of §5.**

*Claim* (K3 §4, "What this shows"; `STATUS.md` State line, §4 table, §5): in the $8_c$ block at $D-2N=3.5$ the module has an invariant function that the §5 mechanism says cannot exist, so a step of §5 fails beyond $r\le D/2$, and $\delta\le[k{=}3]$ cannot be proved by counting coranks.

*What is wrong.* `two_slot_check.py` expands the slots in the slice coordinates $(x_1,y_m)$ of `PROOF_RANGE.md` §0. But $x_1$ is not null on that slice: $x_1^2=O(\phi^2)$. The model then treats the lead–lead product as zero in $8_c$ ($\slashed x_1\slashed x_1T=x_1^2T$) and in the $xx$ singlet ($x_1\cdot x_1$). In fact:
- $x^-$ regular forces $x_\perp(t)^2$ to be divisible by $x^+=t(\phi+zt)$, i.e. $x_\perp(\tau)^2=0$ at $\tau=-\phi/z$. The free null coordinate on the stratum is $v=x_\perp(\tau)/\tau=x_1+\sum_m y_m\tau^{m-1}$. (This is how `review/scripts/flow.py` already solves the constraint.)
- So $x_1^2T=-2\sum_m(v\cdot y_m)\tau^{m-1}T+O(y^2)$. Each term carries $\tau^{m-1}\propto(\phi/z)^{m-1}$, so it lands at level $m+1$, exactly where the $(y_m,\text{lead}_S)$ targets sit.
- Equivalently, in the free coordinates the $y_m$ coefficient of $\hat x_k$ is $[t^k](t^m-\tau^{m-1}t)(1+t)^{-k}$, not $[t^k]t^m(1+t)^{-k}$. In the normalisation of `two_slot_check.py` ($s=t+t^2$, $\tau=-\frac12$) the slot function changes from `fx(m,k)` to `fx(m,k)` $+\,m(-\frac12)^{m-1}$: shifts $+\frac34,-\frac12,+\frac5{16}$ for $m=3,4,5$.
- $S$-slot functions do not involve $x_1$, and antisymmetric $xx$ rows (the 28) are blind to a constant shift. So only the $xS$-$8_c$ rows $(y_m,\text{lead}_S)$ and the $xx$-singlet rows change.

*Failing case.* $8_c$, $N=3.5$, $D=10.5$ ($n=15$), two-variable block, 8 points $k_x=2,\dots,9$.
- Author's rows: $(\text{lead}_x,S'_l)$, $l=1..4$; $(y_m,\text{lead}_S)$, $m=3,4,5$; $\Gamma_{3,2}$ (`ell`). Rank 8, so the model gives multiplicity 0.
- Corrected rows (shifted $y_m$ functions, rest unchanged): rank 7, multiplicity 1, equal to the module and the formula.
- Mechanism, in the language of §5: the seven $\theta^1$ lead rows stay independent, and the $\Gamma_{3,2}$ row falls into their span. The unique functional that kills the seven lead rows also kills `ell`. So the $\Gamma_{3,2}$ family is not reached, and $\delta=1=[k{=}3]$. This is the author's candidate 1, once the rows are right.
- Same at $N=4.5,5.5,6.5$ (rank 9 of 10, 11 of 12, 13 of 14; module 1 each, `more8c.py`).

*Pointwise confirmation* (`rows8c.py`, `modcheck8c.py`). I took the module's kernel vectors (`kappa_module`, mod $p$) and paired them with exact rows built from the free-coordinate expansion. The per-point normalisation is the true lead product, with the weight-one Jacobian (finding F2). Blocks: $8_c$ at $(N,D-2N)=(3.5,1.5),(3.5,2.5),(3.5,3.5),(4.5,3.5)$.
- The kernel annihilates all rows at polar levels: $(v,S'_l)$; $(y_m,\slashed vT)$; $(v,\slashed y_mT)$ (the $S$-slot leftover); $(y_m,S'_l)$; $(y_m,\slashed y_{m'}T)$; and $\Gamma_{3,2}$. That is 5–22 rows per block.
- It does **not** annihilate the author's $(y_m,\text{lead}_S)$ rows, in any of the four blocks, including $D-2N=1.5$ inside the range.
- Same pattern in the five singlet blocks that have such rows (`modcheck_singlet.py`, $N=3$, $D-2N=2,3,4$ and $N=4$, $D-2N=3,4$): it annihilates $v\cdot y_m$ in free coordinates and $y_m\cdot y_{m'}$, and not the author's $xx$ rows.
- So the model's rows are wrong everywhere in these two classes. In range they happen to have the same rank.

*All 40 blocks* (`corrected_model.py`). With the shift, model = module in 40/40.
- A second repair also gives 40/40: keep the author's rows, but require the $\Gamma_{3,2}$ functional to kill the lead–lead function $1$ as well. That is literally what `PROOF_RANGE.md` §5 item 2 says ("kills every product with a lead"), and Lemma I⁺'s set contains $(1,1)$. `two_slot_check.py` leaves $(1,1)$ out of the $8_c$ list because its $8_c$ part "vanishes", but it vanishes only on the null cone.
- So the model is not a faithful leading-order version of §5. §5 applied as written gives the right answer in both failing blocks.

*Fix.*
- Withdraw "obstruction", "a step of §5 fails beyond $r\le D/2$" and "cannot be proved by counting coranks" (K3 header, §4, §5; `STATUS.md` State line, §4 table row, §5).
- Rewrite §4: the model with free-coordinate slot functions (or with $(1,1)$ in every kill list) reproduces the module in 40/40. At the first $k=3$ level for $8_c$, the deficit is the $\Gamma_{3,2}$ row falling into the span of the lead rows.
- In `two_slot_check.py`, use the free-coordinate $y_m$ functions for the $xS$-$8_c$ and $xx$-singlet sectors.
- The open problem in K3 §5 becomes: show that the corrected leading rows have at most $[k{=}3]$ relations in general.

**F2. `first_level_8c.py` and K3 §4: the "inconclusive" verdict and its reasons.**

*Claim.* The pointwise test fails even inside the range ($D-2N=2.5$), where module and model must agree. So the per-point factor is wrong, probably a missing Jacobian.

*What is wrong.*
- (a) The Jacobian diagnosis is right but incomplete. The true $x$-lead coefficient is $[t^k]\,t(1+t)^{-k}=-k\,[s^k]t^2$. The script uses $[s^k]t^2$ (`lead=pw[2][kx]*lS[kp-1]`), so it is off by the factor $k_x$ (checked: ratio $-2,-3,\dots,-9$ for $k=2..9$; the $S$-lead ratio is the constant $-2$; `normcheck.py`).
- (b) $D-2N=2.5$ at $N=3.5$ is $n=14>3N+3=13.5$. It is outside the range, one level above $D/2$ (the script's own column says so). Nothing in `PROOF_RANGE.md` says module and model must agree pointwise there.
- (c) Even with the factor fixed, the comparison fails, inside the range too, because the model's $(y_m,\text{lead}_S)$ functions are wrong (F1).
- (d) A correctly normalised pointwise test is **conclusive**, not inconclusive. `modcheck8c.py` is that test. It identifies the cause.

*Fix.* Replace the verdict with the result of F1. In the script, multiply `lead` by $-k_x$, use the shifted $y_m$ functions, and drop the "inside the range" wording.

### Moderate

**F3. §1: "These are the seven $(D,N)$ in the range with $n\le15$ and $N\ge1.5$" is false.**
- In the range with $N\ge1.5$ and $13\le n\le15$ there are eight blocks:
  - $n=13$: $(10,2)$, $(9.5,2.5)$, $(9,3)$;
  - $n=14$: $(10.5,2.5)$, $(10,3)$;
  - $n=15$: $(11.5,2.5)$, $(11,3)$, $(10.5,3.5)$.
- Only $(10.5,3.5)$ was run at $n=15$. The seventh block run, $(7.5,1.5)$, is $n=10$, already covered by the all-class check $n\le12$. So were the other range blocks with $n\le12$ that `range3_H.py` did not run.
- I ran the two missing $n=15$ blocks with the author's scripts (`range3_target.py 22 23`, `range3_H.py 22 6` and `23 5`, `verify_range3.py`; one prime): $D=11,N=3$ gives 24 nonzero classes, 7 with a $k=3$ term; $D=11.5,N=2.5$ gives 19 nonzero, 9 with a $k=3$ term. **0 mismatches.** Files: `r3t_22_23.json`, `r3H_22_6.json`, `r3H_23_5.json` in the scratch folder.
- *Fix.* Say "every $(D,N)$ of the range with $13\le n\le15$, $N\ge1.5$, plus $(7.5,1.5)$". Add the two blocks: 158 nonzero classes, 45 with a $k=3$ term. Correct the `STATUS.md` row the same way.

**F4. Coverage gap at $n=3N+\frac72$ for half-integer $N$.**
- `PROOF_RANGE.md` covers $n\le3N+3$, i.e. $n\le3N+\frac52$ for half-integer $N$. K$_3$ starts at $n\ge3N+4$, i.e. $n\ge3N+\frac92$.
- The level $n=3N+\frac72$ ($D=2N+\frac52$) is in neither. There $[k{=}3]=0$, but the top polar level exceeds $D/2$, so `PROOF_RANGE.md` does not apply.
- Example: $N=3.5$, $n=14$. §1 has no data there (`range3_target.py` requires $D\ge2N+3$), and §4 only the two-variable $8_c$ blocks.
- I ran the full block $D=9.5$, $N=3.5$ (`gap_target.py`, `range3_H.py 19 7`): 70 classes, 18 nonzero, 0 mismatches with $[k{=}1]-[k{=}2]$.
- *Fix.* State K$_3$ for $3N+3<n\le4N+5$, i.e. $2N+2<D\le3N+4$. Note that at its first level for half-integer $N$ the claim is the two-term formula.

**F5. Overclaims that follow from F1** (beyond those listed under F1).
- K3 §4 is tagged [verified] but contains the [argument] conclusion.
- "Model = module in 38. Inside the range this is expected": only 10 of the 40 blocks are inside $n\le3N+3$. That is $D-2N=1,2$ for singlet and 28, and $D-2N=1.5$ for $8_c$.
- "fails in two ($8_c$, first level beyond the range)": for half-integer $N$, $D-2N=3.5$ is the first level of the K$_3$ range. It is the *second* level beyond $n\le3N+3$, and at the first ($2.5$) the model agreed. The `two_slot_check.py` docstring has the same off-by-one ("one and two levels beyond").
- K3 §5 asks for "a mechanism … that explains the $8_c$ block of §4". After F1 that block is explained.

### Minor

**F6. §2, per-$\nu$ version.**
- "All of this holds separately in each $\nu$-degree, because $\rho$ preserves $\nu$" also needs $\sum_a\dim K_{a,\nu}=[k{=}2]_\nu$, the refined count.
- `PROOF_RANGE.md` §2 item 3 states the character identity only summed over $\nu$. The refined identity is supported by the 507-entry refined check and by the $p=2$ blocks, e.g. $[k{=}2]_{p=2}=8$ $K$-elements in the $8_c$ block above.
- *Fix.* Add the sentence, with this evidence, or prove it.

**F7. §2 is hard to test beyond the K$_3$ range.**
- In blocks with $p\le2$ the $k=4$ term never appears: its lowest $\nu$-offset is 3. Beyond $D\ge2N+5$, $[k{=}1]-[k{=}2]\le0$ there, so the bound is trivial.
- I ran 33 blocks with $N=3,3.5,4$ up to $n=20$ (`far_beyond.py`). All satisfy the bound, and module = formula in all of them, including two new $p=3$ blocks: $(3;8_v)$ at $n=15,16$ (module 11 and 9).
- Nontrivial instances with $k=4$ present need $p\ge4$, e.g. $N=3$, $D=15$, singlet, $p=4$, $(k_1,\dots,k_4)=(120,119,25,1)$. That is too large here.
- On the formula side: if K$_\nu$ and the deficit identity both hold, then $\delta_\nu=[k{=}3]_\nu-[k{=}4]_\nu\ge0$. A scan of all 4242 nonzero entries with $N\ge3$, $D>2N+2$, doubled $D\le34$ finds no violation (`scan_delta.py`).

**F8. `PROOF_RANGE.md`: wording that F1 exposes (no error in the range).**
- §0 lists $x_1$ with $x_1^2=O(\phi^2)$ as a coordinate. Lemma B normalises by "the coefficient of the lead". §5 item 2 says "the leads then cancel".
- In the range this is harmless, because every functional of §5 kills every product with a lead, $(1,1)$ included (Lemmas I, I⁺).
- The text should say so, or use the free null coordinate $v$. Otherwise the next reader repeats F1.

**F9. Secondary target: repairs of A1–A5.**
- A1: repaired as suggested.
- A2: repaired by a *different* argument. A leadless product with $\ge2$ factors $e_p$ has $\kappa_*$ beyond the largest $\kappa$ used. That follows from $\omega\ge\frac12r(g'')+1$ and $2V\le K-2\omega-\frac12e''$, which I checked. It is valid as written; it rests on $\omega$ being the maximum over products that occur "through the reduction".
- A3: repaired as suggested.
- A4: repaired as suggested.
- A5.1, A5.2: added.
- A5.3 is only implicit. The last case peels a second slot, which needs the $V=1$ stage run for that slot too. One sentence is missing.
- No new error introduced in §4–§5.

## What I checked, and how

- **By hand.**
  - §2 step by step: $\ker\rho$ (normality, codimension 2, no range used); the filtration identity $\mathrm{rank}\,\rho=\sum_a\dim L_a$; $L_a\subseteq K_a$; the $N\ge3$ invertibility of $Z$ for any pole order $\ge N+1$; that $[k{=}2]$ counts $K$ at levels $r\le D-N-1$ whatever $D$ is.
  - The start of the $k$-th term and the range condition in `range3_target.py`.
  - The symmetry types (statistics) and target lists in `two_slot_check.py`; the $\nu$-offset `p0-(k-1)` and the depth index in `two_variable_test.py`; the polar bound $R=\lfloor D-N-1\rfloor$.
  - The free-coordinate expansion behind F1, and the coverage gap F4.
- **Own scripts** (scratch folder `/tmp/claude-1000/s/418623423316/scratchpad/review2/`).
  - `rows8c.py`: exact rows in free coordinates, conventions of `review/scripts/flow.py`.
  - `modcheck8c.py`, `modcheck_singlet.py`: pointwise kernel tests, 4 + 5 blocks.
  - `normcheck.py`: lead factors and slot-function ratios.
  - `corrected_model.py`: 40 blocks, both repairs; `more8c.py`: $N=5.5,6.5$.
  - `sec3.py`: §3 table, reproduced exactly.
  - `scan_delta.py`; `far_beyond.py`; `gap_target.py`.
  - A cross-check of `range3_target.py` against the independent $A_n$ definition (`results/A_target_n12.json`) on all 56 rows with $n\le12$: 0 mismatches.
- **Author's scripts re-run** (scratch outputs only): `range3_target.py`, `range3_H.py`, `verify_range3.py` on three new blocks (F3, F4).
- **Independence.** `range3_target.py` uses `refined_poles`/`pole_sum_core` only. `range3_H.py` uses `kappa_module` only. `verify_range3.py` compares by $\lambda$ at fixed $(D,N)$. `range3_H.py` runs every dominant $\lambda$ with $\lambda_1\le N$ and every $p_0\le D_2/3$.

## What I did not check

- The $\theta^3$ rows other than $\Gamma_{3,2}$ in the $8_c$ block. They are not needed: the $\theta^1$ rows plus $\Gamma_{3,2}$ already have the module's rank in all blocks tested.
- The $SS$-singlet rows pointwise. They mix with $\theta^2$ terms of the $xx$ sector, which I did not derive.
- The general hand argument for $\sum_a\dim K_a=[k{=}2]$ beyond what `REVIEW_RANGE.md` checked.
- Module ranks at a second prime for the new blocks.
- §2 in blocks where $k=4$ makes the bound nontrivial (F7).
- Anything about the upper bound $\delta\ge[k{=}3]$ or the local model at $Y_3$.

## Author's response (2026-12-22)

Each finding was checked independently before any change.
- **F1 accepted.** I rederived the shift: the lead is $-k[s^k]t^2$, and the $y_m$ function in free coordinates is `fx(m,k)` $+\,m(-\frac12)^{m-1}$. Exact for $k\le24$, $m\le8$.
  - With the shifted rows, the model gives 1 in the $8_c$ blocks at $D-2N=3.5$ ($N=3.5,4.5,5.5$). So does the second repair, $(1,1)$ in the kill list.
  - `two_slot_check.py` now uses the free coordinate. `two_variable_test.py`: 40/40.
  - K3.md §4, §5, the header and `STATUS.md` are rewritten, and "obstruction" is withdrawn.
- **F2 accepted.** `first_level_8c.py` now normalises by the true leads and tests the free-coordinate rows. In all four $8_c$ blocks the module's invariant function is killed by every row. The dead functional-extraction code is removed.
- **F3 accepted.** $(22,6)$ and $(23,5)$ were rerun here: 0 mismatches. Totals are now 176 / 45, including F4's block.
- **F4 accepted.** The statement now starts at $3N+3<n$. `range3_target.py` covers $2N+2<D$. The block $(19,7)$ was rerun here: 0 mismatches.
- **F5 accepted.** The tags, the level counts and the 10-of-40 count are corrected.
- **F6 accepted.** The refined count is stated as unproved, with the evidence.
- **F7.** Your evidence is recorded in K3.md §2.
- **F8 accepted.** A caution about $x_1$ not being null was added to `PROOF_RANGE.md` §0, and §5 item 2 was adjusted.
- **F9.** The A5.3 sentence was added to the last case of Lemma I⁺.
- **Scripts.** Your key scripts are copied to `review/scripts_k3/`. `corrected_model.py` and `normcheck.py` were rerun from there, with the same results.
