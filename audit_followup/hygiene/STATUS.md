# audit_followup/hygiene — technical debt from AUDIT_0312.md (§4.5, §5, §6a.4)

Session "1b: housekeeping", 2026-12-04. Side session of the orchestrator; nothing is committed here. This file logs every change: the file, the change, and how it was verified. Not touched: root `STATUS.md`, `pole_sum/SUMMARY.md`, `PROOF_POS.md`, and the files of sessions 1a (proofs) and 2a (`pole_sum/qstar_filter/`).

**Summary.** All listed code bugs are fixed and every affected script was re-run; every check that passed before still passes, and none newly fails. Two checks are stronger than before: `verify_R10.py` now tests 119 D5 irreps instead of 105, and `s_rule.py`'s RESULT (P) line now also fails on chirality-resolved negatives. `data/MANIFEST.md` is regenerated: 59 entries, the 57 old sizes and sha256 unchanged. The Bott-rule exception is confirmed as a range artefact, with one correction to the audit (below). `r9_to44.json` is regenerated and reproduces the committed `*_44` outputs.

## 1. Code bugs

| File | Change | Verification |
|---|---|---|
| `pole_sum/data_run/s_rule.py` (l. 139) | `if neg or s < 0` → `if neg or negs or s < 0`, so RESULT (P) also fails on a chirality-resolved (signed) negative; the PASS text says "merged and chirality-resolved" | Every committed `*_P.jsonl` (F30, P80, W60, test14, testF16, testW20) has `signed_negatives == []` at every level, and also no merged negatives and no negative singlet, so all recorded verdicts, P80 included, are unchanged. Re-ran `s_rule.py --nmax 16 --delta 0 --noS` to scratch (22 s): RESULT (P) PASS, and its 16 records equal the first 16 of `results/P80_P.jsonl` on all value fields. The 10 h scan was not re-run. |
| `baseline_SO8_to_SO10.py` | `{i+1}` → `{n}` in the two assertion messages (l. 64, 88; `i` was undefined there, so a failure would have raised NameError); stray `}` removed from two banners (l. 56, 96); `sum(R_list[:n])` → `sum(R_list[:n], B4(0))` | `bin/sage-run baseline_SO8_to_SO10.py`: exit 0, all assertions pass. Its output differs from the original script's only in the two banner lines. |
| `so10_uplift/verify_R10.py` (l. 61–62) | step 1 loop now covers doubled $2l_5\in[-6,6]$ (it was $[-3,3]$, which missed $\lvert l_5\rvert\in\{2,\tfrac52,3\}$), matching the docstring's "all $l_1\le3$" | Re-run: step 1 checks **119** D5 irreps (was 105; an independent count gives 119, of which 14 have $\lvert 2l_5\rvert\ge4$). All agree with Sage's branching; steps 2–4 unchanged; ALL OK (`results/verify_R10_rerun.txt`). No new mismatch. |
| `bbms_lift/level_stats.py` (l. 66) | label `#classes {len(R)}` → `#irreps {len(R)}` (R is chirality-resolved) | Re-ran it (0.6 s). `bbms_lift/results/level_stats.txt` changes only in that label on all 24 lines (diffed after substituting the label). |
| `pole_sum/data_run/gmsz/check_small.py` (l. 180) | removed a dead `extra = …` assignment that line 189 overwrote | Re-ran with the original arguments (small zip, `r9_to40.json`, `super_level_225.tsv.gz`, `r9_closed_n60.json.gz`): PASS, identical to `results/gmsz_checks.txt` (3) and `results/gmsz_check_small_closed60.txt` (`results/gmsz_check_small_rerun.txt`). |
| `pole_sum/data_run/gmsz/check_big.py` (`overlap`, l. 65) | an empty file A used to leave `la` unbound (UnboundLocalError); it now reports "empty" and returns FAIL. Removed the dead `La = None` | Synthetic gz files: prefix → PASS, non-prefix → FAIL, empty A → FAIL, where the old code crashed with UnboundLocalError; the first two match the old code. `check_big.py dims` re-run on the super_225 and ordinary_201 summaries: PASS (the 200 ⊂ 225 overlap cannot be re-run, because `super_level_200.tsv.gz` was deleted as documented). |
| `so10_uplift/uplift.py` `canonical_uplift` (optional) | after each `b.solve()`, assert that the variable value is within 1e-6 of the integer it is rounded to, before fixing the bound. Sage's GLPK `solve()` already raises on infeasibility and returns 0 otherwise, and no limits are set, so a status check on its return value would be a no-op; the rounding was the unguarded step | `check_canonical_uplift.py 24`: the canonical uplift re-derived from the stored $R^9_n$ equals the stored canonical $R^{10}_n$ in `R10.json` for every $n\le24$ (`results/canonical_uplift_rerun.txt`). |
| `so10_uplift/uplift.py` `count_uplifts` (optional) | docstring only, no logic change. The cap memoisation is in fact safe: a truncated memo value is $>$ cap, which forces every parent over cap too, so the result is exact when the true count is $\le$ cap and otherwise some value $>$ cap. `uplift_so10.py` never passes a cap. | Same script: uncapped counts equal the stored `num_uplifts_mod_chirality` for $n\le11$ (up to 6 722 076); with cap = count/2 the result is always $>$ cap. |

## 2. `data/MANIFEST.md`

The manifest is generated, so the source was edited and the file regenerated: `pole_sum/data_run/manifest_entries.json` and `manifest_header.md`, then `make_manifest.py manifest_entries.json ../../data/MANIFEST.md`.
- **Before editing:** regenerating from the unchanged entries reproduced `data/MANIFEST.md` byte for byte, so all 57 sizes and sha256 still match the files on disk.
- **Commit labels:** the 40 labels "uncommitted (`pole_sum/data_run/`)" now read `script 2890f73; file <commit>|git-ignored`. `git log` shows that every `pole_sum/data_run/` producer (tight, tight_analyze, s_rule, sk_stream, r9_closed, gmsz/*) has exactly one commit, `2890f73`; `9fee67e` changed none of them. The data files were added in `2890f73` (n100, n160, S30, S60, F30/W60 cases) or `9fee67e` (S80_d0, P80_cases), or are git-ignored. Thirty-seven entries produced from the working tree before `2890f73` (2026-11-28 21:12) are marked "(run predates commit)", because the exact script state of those runs is not recorded.
- **Dates:** set to the file modification date. S80_d0, P80_cases and r9_closed_n70 now read 2026-11-29 (they were finished after midnight).
- **New entries** (section "Added 2026-12-04 (audit hygiene)"): `data/large/sk_tables/S46_full.json.gz` (13 511 920 bytes, `6cd8d664…7848b`, script `9082172`, git-ignored) and `pole_sum/positivity_proof/results/F46_cases.tsv.gz` (1 781 230 bytes, `0befeff6…cb8b`, file `9082172`). Checked independently with `sha256sum` and `stat`.
- **After:** 59 entries, 0 MISSING; the 57 old Size/sha256 lines are identical to the pre-edit regeneration. The header explains the labels and records this change.
- Note: `s_rule.py` now differs from `2890f73` by the RESULT (P) fix above. It changes only the summary line, not the data it writes.

## 3. Stale doc lines (dated notes appended; nothing rewritten)

| File | Note |
|---|---|
| `pole_sum/STATUS.md` l. 84 | $n^{-4}$ is a local slope at $n\le70$, not a stable exponent; residue margin falls faster than any power; $E\sim e^{c\sqrt n}$ (refs `SUMMARY.md` §3, §7.5). Also: the "spinor" $(\tfrac12,\tfrac12,\tfrac12,\tfrac12)$ is the chirality-merged class. |
| `pole_sum/positivity_scan/STATUS.md` l. 125 | same correction; the l. 91–92 passage already had a 2026-12-02 note, l. 125 did not. |
| `pole_sum/complex/STATUS.md` l. 5 and l. 8 | "exact fixed-point formula" → verified, not proved ($m\le14$, through $q^{34}$, `fpmatch.py`); session 1a may upgrade it to proved in `NOTE.md`. |
| `pole_sum/data_run/STATUS.md` l. 224 | the spinor values exceed the 2-prime signed limit (61 bits) for $n\ge143$ (62 bits at 143, 67 at 160; recomputed: 18 levels, the first at $n=143$), so the 3 primes there carry no redundancy. Since filled in by the 4th-prime run, which passes (§7). |
| `pole_sum/data_run/STATUS.md` l. 53 | "spinor" throughout `data_run/` = chirality-merged $(\tfrac12;\tfrac12^3,\pm\tfrac12)$. |

The merged-spinor claim was checked rather than assumed: `check_spinor_merged.py` evaluates the unmodified `scan.level` on `data/sk_tables/S80_d0.json.gz`, signed and merged. For every $n\le80$: the signed classes $(\tfrac12;\tfrac12^4)$ and $(\tfrac12;\tfrac12^3,-\tfrac12)$ are both $\ge0$, and their sum equals the merged class and the `tight_series_n160.json` spinor value (e.g. $n=12$: $4+3=7$; $n=80$: 59 209 604 313 + 59 197 459 575 = 118 407 063 888). Output: `results/spinor_merged.txt`. Root `STATUS.md` and `SUMMARY.md` use the same shorthand; they are the orchestrator's to annotate.

## 4. Bott-rule exception: confirmed, with a correction

`check_bott_exception.py` and `bott_extended_range.py` import `pole_sum/complex/regge_complex.py` unmodified and use its `hatS`, `hatS1`, `conc_degrees` and `bott_rule` on the same `S46_full.json.gz`.
- **Confirmed.** Within the grades `regge_complex.py` scans ($p_2\le2N_{\max}=92$), the class $(85,1,1,-1)$ at $2j=1$ has a single non-empty grade, $p_2=91$, with complex $(\hat S_1,\hat S_2,\hat S_3)=(0,1,1)$ and $\chi=0$. So the classifier calls it 'exact', while the Bott rule predicts degree 1, a regular weight. The weight is not singular, so this is not a genuine counterexample.
- **Correction to the audit.** $p_2=93$ is not outside the exact table: every $S_k$ entry it needs has $D_2\le92$. It is skipped only because of the loop bound `range(…, 2*NMAX+1, 2)`. There the complex is $(0,3,3,1)$, $\chi=-1$, with admissible single degrees $\{1,3\}$. So with all exact grades the pair is classified as degree 1 and agrees with the rule (`results/bott_exception.txt`).
- **Extended fit.** Scanning every pair over all table-exact grades (until the `hatS` guards stop it) gives **127 994/127 995** pairs, against 58 229/58 230 with the original bound (reproduced exactly). The one remaining mismatch is the next edge class, $(87,1,1,-1)$ at $2j=1$: its only exact grade is $p_2=93$, with $(0,1,1)$ and $\chi=0$. Same pattern; not settled, since that needs a bigger table (`results/bott_extended_range.txt`; 5 min).
- A dated note was added to `pole_sum/complex/STATUS.md` (under the $E_1$-page bullet). `regge_complex.py` itself is unchanged; whether to widen its grade loop is left to the orchestrator.

## 5. `r9_to44.json`

- `make_r9_to44.py` writes `uplift_structure/data/r9_to44.json` (3 434 369 bytes, so it goes in the repo next to `r9_to40.json`, not in `data/large/`). It holds the first 44 levels of `data/large/r9/r9_closed_n70.json.gz` (Cor. A1), with $r^9_n$ only and no $r^8$. The schema is the same as `r9_to40.json`, written compactly. It reads only the closed-form file.
- Separate check, `verify_r9_to44.py` (`results/verify_r9_to44.txt`), PASS: levels 1–40 are identical to `r9_to40.json` entry by entry, in the same order, with the same level dims; all 44 levels pass the partition-function dimension check; every entry is dominant with correct Dynkin labels and positive multiplicity; 15 724 irreps at $41\le n\le44$. (The closed form at $41\le n\le70$ equals GMSZ: `pole_sum/data_run/results/gmsz_big_vs_closed70.txt`.)
- Re-runs with `--data data/r9_to44.json`: `regge_scaling.py` (3 s), `transition_region.py` (1 s) and `repair_asymptotics.py` (21 s) rewrite `results/regge_scaling_44.txt`, `transition_region_44.txt` and `repair_asymptotics_44.txt` **byte-identically** (`git status` clean). `bin/sage-run repair_levels.py --data data/r9_to44.json --nmin 33 --rules max-height` (~7 min): identical to the committed `results/repair_levels_44.txt` except for the elapsed-time stamps (diffed with the `[Ns]` stamps stripped). The committed file was restored to avoid timing-only churn; the re-run is kept as `results/repair_levels_44_rerun.txt`. **All four `*_44` outputs are reproduced.**
- A dated note was added to `uplift_structure/STATUS.md` S13 ("The map").
- Not added to MANIFEST, which lists `data/` and large files; `r9_to40.json` is not listed either. The orchestrator can add it if wanted.

## 6. GLPK caveat

A dated blockquote at the top of `uplift_structure/STATUS.md` S11, covering S11–S13, with a one-line pointer under S13. The infeasibility verdicts ($n=34..40$ with no $l_5$-extremal lift; the infeasibility at $K-1$ behind the minimal $K_L$, $K_J$) and the min/max repair counts are floating-point GLPK results with no rational Farkas or optimality certificate. The explicit lifts are exact-checked (`assert restrict(sol) == m` in `repair_levels.py` and `beyond32.py`; `half_b.py:205`; `cumulative_lift.py:209`). Not re-certified.

## 7. Fourth prime for the spinor head to $n=160$: PASS

- Run: `pole_sum/data_run/tight.py --which spinor --nmax 160 --primes 3 --out results/tight_spinor_n160_p3.npz`, with PRIMES[3] = 2147483579. Run from scratch under a memory guard, 09:52–11:12, 4 806 s, peak RSS 1 388 MB. The output was copied to `pole_sum/data_run/results/tight_spinor_n160_p3.npz` (67 KB, next to p0–p2; not committed); log in `results/tight_spinor_n160_p3.log`.
- Each stored spinor value in `data/tight_series_n160.json`, reduced mod PRIMES[3], equals the independent run's residue at **160/160** levels.
- `tight_combine.py` on p0, p1, p2 and p3: no unstable grade (the 4-prime CRT equals the 3-prime CRT), and the 4-prime series equals the stored series at 160/160 levels.
- So the levels $143\le n\le160$, which exceed the 2-prime signed limit, now carry a redundant prime, matching the redundancy standard of $n\le130$. Output: `results/tight_spinor_n160_4th_prime.txt`. The dated note in `pole_sum/data_run/STATUS.md` (l. 224) records this update.

## Files written in this folder

`check_spinor_merged.py`, `check_bott_exception.py`, `bott_extended_range.py`, `make_r9_to44.py`, `verify_r9_to44.py`, `check_canonical_uplift.py`; `results/`: `spinor_merged.txt`, `bott_exception.txt`, `bott_extended_range.txt`, `verify_r9_to44.txt`, `verify_R10_rerun.txt`, `gmsz_check_small_rerun.txt`, `canonical_uplift_rerun.txt`, `repair_levels_44_rerun.txt`, `tight_spinor_n160_4th_prime.txt`, `tight_spinor_n160_p3.log`.

## Deliberately left alone

- `PROOF_POS.md` l. 138 (margin wording): owned by session 1a.
- Root `STATUS.md` l. 15 and `pole_sum/SUMMARY.md` l. 38 (merged-spinor shorthand) and §7 items: orchestrator-owned.
- `regge_complex.py` grade bound: not changed, because that would alter a committed result. The extended fit is in §4.
- No GLPK re-certification (as instructed); the P80 10 h scan was not re-run.
