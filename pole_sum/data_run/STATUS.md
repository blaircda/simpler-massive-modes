# data_run — day-long data push (2026-11-28)

Side session of the orchestrator. Parent: [`../STATUS.md`](../STATUS.md) (Conjecture C); evidence in [`../positivity_scan/`](../positivity_scan/STATUS.md), proof attempts in [`../positivity_proof/`](../positivity_proof/STATUS.md). Files are written only in this folder, in `../../data/`, and in new files. Nothing is committed from here.

## Summary (final, 2026-11-29 00:50)

| task | outcome |
|---|---|
| (S) sign rule, pre-registered | **FAILS** at $n=19$: $N=\frac12$, $\lambda=(\frac72,\frac72,\frac52,\frac12)$, $G=+2$, recomputed independently. Tier W ran to $n=60$ ($\Delta=16$), Tier F to $n=30$ (full ball). |
| (S′), post hoc: $\epsilon(w)G\ge0$ on the BGG image, $\epsilon=(-1)^j$ | **0 violations** among 100 929 exact image cases ($n\le60$, window) and 14 352 ($n\le30$, full), for both $2N\ge1$ and $N=0$ |
| (P80) scan | **PASS to $n=80$** (10.24 h, peak 1.1 GB). $n\le70$ equals `scan_n70`, and the singlet line equals the residue-form series at all 80 levels |
| tight series (residue form) | spinor head to $n=160$ and singlet line to $n=130$: **no negatives**, equal to the $n\le70$ reference. The growth ratio falls (1.274 at $n=150$). The residue margin falls faster than any power |
| $r^9_n$ closed form | **all weights to $n=70$**: equal to `r9_to40` (32 756 irreps), to the partition function (70 levels) and to GMSZ at every irrep for $41\le n\le70$ (315 561 entries) |
| GMSZ (Zenodo 21628613) | both zips decoded with our own decoder; 1.2 GB of gzip tables (super to $n=226$, ordinary to 201); big zip deleted; **every cross-check passes** |

Data: `data/` holds 20 MB of S_k tables (S30_full, S60_d16, S80_d0) and the tight series json. `data/large/` (git-ignored, 1.2 GB) holds the GMSZ tables and r9 closed form. Everything is catalogued in `data/MANIFEST.md`. Disk free is 14 GB.

## Pre-registrations (written 2026-11-28, before any of the runs below)

### (S) — the sign rule outside the truncation

**Object.** For a level $n$, a spin $2N\in\mathbb Z_{\ge0}$ and a *signed* SO(8)$'$ dominant weight $\lambda=(l_2,l_3,l_4,l_5)$ (doubled coordinates $c=(c_0,c_1,c_2,c_3)$, $c_0\ge c_1\ge c_2\ge|c_3|$, $c_0\equiv 2N \bmod 2$), the untruncated pole sum

$$G^{(n)}_N(\lambda)=\sum_{k\ge2}(-1)^k\,\mathrm{mult}_\lambda\,[q^{\,n-kN}]\,\mathcal S_k ,$$

with $\mathcal S_k$ exactly the formula of `../sk_fast.py` (chiralities `scs`, not re-fitted), built by `sk_stream.py` (below).

**Statement (S).** For every $n$, every $2N\ge1$ and every signed $\lambda$ with $l_3>N$ (i.e. $c_1>2N$; this forces $l_2>N$): $G^{(n)}_N(\lambda)\le0$.

**Regions** (an evaluated case counts only if every $\mathcal S_k$ coefficient it needs lies in the exact region of the build):
- **Tier F (full):** every class, no window. Build with no cube cut (`delta=None`, the whole exact ball), $n\le n_F$, target $n_F=46$ (lowered if the cost profile demands; the maximum reached is recorded).
- **Tier W (window):** every case with doubled excess $c_0-2N\le\Delta$, all $n\le n_W$, target $n_W=60$. $\Delta$ is fixed from the cost profile *before* the run and written here (below). Cases outside the uniform window that are exact by the build's region (`c0 <= (2 nmax - D2)//k + Delta` for every contributing $k$) are counted separately as "extra exact".

**Counterexample.** Any case in a region above with $l_3>N$, $2N\ge1$ and $G>0$. If one is found, the task stops and the case is characterised: every positive case at that level, its per-pole contributions, whether it persists at the next levels, and an independent recomputation (the other tier, or `../sk_fast.py` where the size allows).

**Reported:** per tier and per level, the number of cases, negative / zero / positive counts, min and max of $G$ (exact integers), argmax.

**Secondary records (not part of the pass criterion):**
1. $N=0$, $l_3>0$ (the $l=0$ member of Prop. 5's family): the same sign test, reported separately.
2. $l_2>N\ge l_3$ (no prediction): counts and signs only, as in `../positivity_proof/probe_l3.py`.
3. Consistency: Tier F and Tier W agree on every common case; the old probe statistics (`../positivity_proof/results/probe_l3_n30.txt`, region of the $n_{\max}=70$ cache) are reproduced when restricted to that region; the (P) records and the singlet line at $n\le n_W$ equal `../positivity_scan/results/scan_n70.jsonl` (separate verification step, `compare_scan.py`).

### (P80) — positivity scan to $n=80$

Exactly the criterion (P) of `../positivity_scan/STATUS.md`: at every level $n\le80$ every chirality-merged class $(N;l_2,l_3,l_4,|l_5|)$, $2N\ge1$, $l_2\le N$, of the truncated pole sum has $E_n\ge0$; the signed-$l_5$ sum is recorded alongside; **the singlet line** $1+\sum_k(-1)^k\mathrm{mult}_{\rm singlet}[q^n]\mathcal S_k\ge0$ is part of this pre-registration (a negative value is a failure of Conjecture C on the singlet line). Records per level in the format of `../positivity_scan/scan.py` (its `level` and `singlet` functions are reused unmodified).
- Memory: `sk_stream.py` (prefix-ordered table, per-grade prefix arrays) must keep peak RSS below about 3.5 GB; profiled at $n=50$ and $60$ before $n=80$ is launched.
- Consistency (separate step): the $n\le70$ records must equal `../positivity_scan/results/scan_n70.jsonl` field by field.
- The $\mathcal S_k$ class tables are saved compressed under `../../data/`.
- Not reaching 80 for cost reasons is "not reached", with the scaling.

### Tight series (light track)

The $N=\tfrac12$ spinor edge head and the singlet line, as far as practical (note 2026-12-04, audit hygiene: throughout this file and its outputs, "spinor" is the **chirality-merged** class $(\tfrac12;\tfrac12^3,\pm\tfrac12)$, i.e. the sum of the signed classes $(\tfrac12;\tfrac12^4)$ and $(\tfrac12;\tfrac12^3,-\tfrac12)$; at $n=12$, $7=4+3$. Both chiralities are separately $\ge0$ for $n\le80$: `../../audit_followup/hygiene/results/spinor_merged.txt`) (target $n\approx150$–$200$), from the residue forms (`../positivity_proof/PROOF_POS.md` Cor. 4; `../PROOF_Z.md` Lemma 7.0). Validation (separate step): equal to `../positivity_proof/results/tight_series_n70.json` for $n\le70$. A negative value at any $n$ is reported as a failure of Conjecture C. Margin and asymptotic trend recorded.

### GMSZ cross-checks (light track)

- Level offset established from the data first (expected: their super level key $L$ = our $n=L+1$; their first massive level is $N=0$).
- Per-rep series of the small zip and every rep of `Super/level_200.m`, `level_225.m` at levels $\le40$ against `../../uplift_structure/data/r9_to40.json`; beyond 40 against the closed form (Corollary A1) where computed. Any mismatch is reported, not patched.
- Per-level dimension check of the big tables against $\dim r^9_n=[q^n]\prod_m\big(\tfrac{1+q^m}{1-q^m}\big)^8/16$ (independent of our data).

## Δ for Tier W

**$\Delta=16$ (doubled), i.e. excess $l_2-N\le8$.** Fixed 2026-11-28 10:35, before the Tier W run, from the cost profile only: at $n_{\max}=50$, $\mathcal S_2$ took 111 s for $\Delta=0$ and 395 s for $\Delta=24$ (`logs/prof_50_*.log`). $\Delta=16$ keeps the $n=60$ run at an estimated 3–4 h. Tier W is run with `twoNmin=0`, so it also yields the $N=0$ secondary record, (P) and the singlet line for $n\le60$.

Note added before the Tier W run: the $n\le14$ smoke test (`results/test14_S.jsonl`, $\Delta=6$) already shows a positive case in the **secondary** $N=0$ record (n=14, $\lambda=(3,3,2,1)$, $G=+1$), while (S) itself ($2N\ge1$) had none. This is reported as a secondary result after an independent recomputation (below); it does not change the pre-registered criterion.

## Method (scripts in this folder)

| script | what | reads |
|---|---|---|
| `sk_stream.py` | library: $\mathcal S_k$ builder. Same formula, factor order, region logic and two-ring CRT arithmetic as `../positivity_scan/sk_region.py`, plus a region parameter `delta` (excess window; `None` = whole exact ball) and memory reductions (table ordered so that every grade needs only a prefix; per-grade prefix arrays; int32 gathers; alternation gathers not cached) | nothing |
| `check_sk_stream.py` | verification of `sk_stream` against `sk_region` (`delta=0`) and against `../sk_fast.py` untruncated (`delta=None`, and `delta=D` = truncated full) | nothing |
| `s_rule.py` | (S) and (P) from one build; writes `results/<tag>_S.jsonl`, `_P.jsonl`, `_cases.tsv.gz`, and the $\mathcal S_k$ class tables to `data/large/sk_tables/` | its own cache |
| `verify_n0_case.py` | independent recomputation of single $G$ values with `../sk_fast.py` (full ball, int64) | nothing |
| `compare_scan.py` | separate step: (P) records against `../positivity_scan/results/scan_n70.jsonl` | the two jsonl |
| `tight.py`, `tight_combine.py` | tight series from the residue form (Cor. 4 / Lemma 7.0), mod primes, then CRT | nothing |
| `r9_closed.py`, `verify_r9.py` | $r^9_n$ at every weight from Corollary A1 (`ckrk_crt`); separate comparison with `r9_to40.json` and the partition function | nothing / `r9_to40.json` |
| `gmsz/mdecode.py` | decoder for Mathematica `Uncompress["1:…"]` payloads (`!boR` tagged binary: f, s, S, i, I, R; InputForm text parser) | the given file |
| `gmsz/convert_small.py` | small zip → `data/large/gmsz/converted_small/**.json.gz` + `index.json` | downloads |
| `gmsz/gmsz_big.py` | streaming converter: zip entry → base64 → zlib → tokenizer → gzip TSV `L a b c d mult`, constant memory | the zip |
| `gmsz/check_big.py`, `check_small.py`, `check_ordinary.py`, `regge_check.py` | verification steps (dimensions vs partition function; 200 ⊂ 225; vs `r9_to40`; vs closed form / S15 Regge limit) | converted tables, `r9_to40.json` |
| `monitor.sh` | logs available memory, free disk and python RSS every 60 s to `logs/monitor.log` | — |

## Results

### (S): FAILS — first counterexample at $n=19$ (pre-registered criterion); the (S) task stopped there and became a characterisation

**Counterexample.** $n=19$, $N=\tfrac12$, $\lambda=(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$ (doubled $(7,7,5,1)$; $l_3=\tfrac72>N$): $G=+2$, per pole $k=2..7$: $+2,-42,+74,-44,+14,-2$. Found by `s_rule.py --nmax 20 --delta 6` (`results/testW20_S.jsonl`). **Recomputed independently** with the committed `../sk_fast.py` (full ball, int64, no `sk_stream` code; `verify_n0_case.py 19 1 7 7 5 1`): same value, same per-pole terms.
- At $n=19$ the positive cases are $(7,7,5,1)$ ($G=2$) and $(7,7,5,3)$ ($G=1$). At $n=20$ there are five: $(7,7,5,\pm1)$ (6 and 2), $(7,7,5,3)$ (3), $(7,7,7,1)$ (2), and $(7,7,7,3)$ (1). The last is a single positive pole term ($k=4$, $+1$).
- Why the old probe missed it: `../positivity_proof/probe_l3.py` only counted classes inside the $n_{\max}=70$ cache region. For $2N=1$ at $n=19$ that region allows doubled $l_2\le3$ only (the pole $k=37$ forces $c_0\le\lfloor139/37\rfloor$).
- **The $N=0$ extension also fails, earlier:** $n=14$, $\lambda=(3,3,2,1)$, $G=+1$ (per pole $+1,-18,+40,-37,+22,-10,+4,-1$). It too was recomputed independently with `sk_fast`.

**Characterisation (post hoc, not pre-registered).** PROOF_POS Prop. 5 identifies the full residue sum $\Psi_l$ at a non-dominant SO(6) weight $\nu$ with $\epsilon(w)\,G_l(\lambda')$. The Weyl element $w$ maps $(l,\nu)+\rho_8$ to $\lambda'+\rho_8$; it moves the $x$-coordinate $N+3$ from position 0 to position $j$, so $\epsilon(w)=(-1)^j$ (`analyze_S.py`). This gives four kinds of class with $l_2>N$:
- $j=1$: $l_3=N+1$, $\epsilon=-1$;
- $j=2$: $l_4=N+2$, $\epsilon=+1$;
- $j=3$: $|l_5|=N+3$, $\epsilon=-1$;
- no match: not in the BGG image, so $\Psi_l$ has no component there. Every $l_3\le N$ class is of this kind.

The PROOF_POS note took $\epsilon=-1$ ("the main case"). That holds for $j=1,3$ only.
- **Every positive case found so far is either a $j=2$ class, where Prop. 5 gives $\Psi_l(\nu)=+G\ge0$, or outside the BGG image.** The counterexample is $j=2$.
- **Direct check with the residue route** (`tight.py --which custom`, the generalised Cor. 4 sum at a non-dominant $\nu$; no $\mathcal S_k$ involved):
  - $\Psi_{1/2}$ at $\nu=(\tfrac92,\tfrac92,\tfrac12)$ is $2,6,14,28$ at $n=19..22$, which is $+G(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$ at $n=19,20$.
  - $\Psi_{1/2}$ at $\nu=(\tfrac92,\tfrac92,-\tfrac12)$ is $2,9,23$ at $n=20..22$, which is $+G(\tfrac72,\tfrac72,\tfrac52,-\tfrac12)=+2$ at $n=20$.
  - $\Psi_0$ at $\nu=(4,4,1)$ is $1,2,4,6,13$ at $n=14..18$, which is $+G(3,3,2,1)$ at $n=14,15,16$.

  So Prop. 5 holds with $\epsilon=+1$ there, and $\Psi_l$ stays **non-negative** at these $\nu$.
- **Post-hoc statement (S′):** $\epsilon(w)\,G_N(\lambda')\ge0$ on the BGG image, i.e. $\Psi_l\ge0$ as a full SO(6) character. This is what an involution or cohomology proof of Cor. 4 actually needs, rather than (S). It holds on every case of the $n\le20$ test, with 0 violations among 1 047 image cases:

| class ($n\le20$, excess $\le3$) | count | $G<0$ | $G=0$ | $G>0$ |
|---|---|---|---|---|
| $2N\ge1$, $j=1$ ($\epsilon=-1$) | 629 | 314 | 315 | 0 |
| $2N\ge1$, $j=2$ ($\epsilon=+1$) | 75 | 0 | 70 | 5 |
| $2N\ge1$, $l_3>N$, not in image | 337 | 332 | 3 | 2 |
| $N=0$, $j=1$ / $j=2$ / $j=3$ | 196 / 145 / 2 | 106 / 0 / 0 | 90 / 120 / 2 | 0 / 25 / 0 |
| $N=0$, $l_3>0$, not in image | 177 | 137 | 20 | 20 |

#### Tier W: $n\le60$, window $\Delta=16$ (run finished 14:10, 13 369 s, peak RSS 1 040 MB)

`results/W60_S.jsonl.gz` (per level and category), `results/W60_cases.tsv.gz` (every exact case with $l_2>N$, 765 k lines), `results/W60_analyze.txt` (all exact cases) and `results/W60_analyze_win16.txt` (uniform window only). **RESULT (S): FAIL** (56 352 positive cases with $2N\ge1$, $l_3>N$; first at $n=19$ as above). Exact counts over all exact cases, $n\le60$:

| class | count | $G<0$ | $G=0$ | $G>0$ | min $G$ | max $G$ |
|---|---|---|---|---|---|---|
| $2N\ge1$, $l_3\le N$ (no prediction) | 251 072 | 19 165 | 198 | 231 709 | $-12\,934\,105\,438$ | $8\,151\,083\,875$ |
| $2N\ge1$, $j=1$ ($\epsilon=-1$) | 53 218 | 42 834 | 10 384 | **0** | $-16\,552\,332\,417$ | 0 |
| $2N\ge1$, $j=2$ ($\epsilon=+1$) | 31 988 | **0** | 12 873 | 19 115 | 0 | $6\,910\,684\,526$ |
| $2N\ge1$, $j=3$ ($\epsilon=-1$) | 4 730 | 1 619 | 3 111 | **0** | $-16\,285\,532$ | 0 |
| $2N\ge1$, $l_3>N$, not in image | 157 042 | 119 802 | 3 | 37 237 | $-11\,432\,891\,338$ | $5\,901\,879\,276$ |
| $N=0$, $l_3\le0$ | 457 | 377 | 17 | 63 | $-1\,899\,162\,133$ | $14\,713\,653$ |
| $N=0$, $j=1$ | 1 749 | 1 465 | 284 | **0** | $-6\,545\,517\,834$ | 0 |
| $N=0$, $j=2$ | 6 052 | **0** | 2 006 | 4 046 | 0 | $13\,959\,600\,833$ |
| $N=0$, $j=3$ | 3 192 | 1 470 | 1 722 | **0** | $-140\,401\,601$ | 0 |
| $N=0$, $l_3>0$, not in image | 16 451 | 4 453 | 427 | 11 571 | $-4\,597\,192\,650$ | $11\,929\,120\,838$ |

- **(S′) holds on every one of the 100 929 exact image cases with $n\le60$ (0 violations), for $2N\ge1$ and for $N=0$:** the sign of $G$ on the BGG image is exactly $\epsilon(w)=(-1)^j$ or zero. The same holds restricted to the uniform window (`W60_analyze_win16.txt`).
- Positives with $2N\ge1$, $l_3>N$ grow with $n$: $j=2$: 2, 5, 51, 156, 428, 746, 1 133 at $n=19,20,25,30,40,50,60$; not in image: first at $n=20$ ($(7,7,7,1)$, $G=2$), then 35, 155, 698, 1 564, 2 589 at $n=25,30,40,50,60$. Classes outside the image carry no $\Psi_l$ component, so their sign is irrelevant to Cor. 4.
- (P) and the singlet line from the same build: `compare_scan.py results/W60_P.jsonl` — 60 common levels, **0 differences** with `scan_n70.jsonl` (`results/W60_compare_scan.txt`).

#### Tier F: $n\le30$, full exact ball (run finished 14:20, 391 s, peak RSS 230 MB)

The target was lowered from $n_F=46$ to 30 once (S) had failed at $n=19$, so that the heavy core could move on to (P80). `results/F30_analyze.txt` has the analysis. **RESULT (S): FAIL**, with 1 380 positive cases, the first at $n=19$ (the same case).

| class ($n\le30$, all classes) | count | $G<0$ | $G=0$ | $G>0$ | min | max |
|---|---|---|---|---|---|---|
| $2N\ge1$, $l_3\le N$ | 17 119 | 2 843 | 365 | 13 911 | $-52\,652$ | $31\,008$ |
| $2N\ge1$, $j=1$ / $j=2$ / $j=3$ | 6 687 / 2 468 / 19 | 5 032 / **0** / 0 | 1 655 / 1 713 / 19 | **0** / 755 / **0** | $-66\,616$ / 0 / 0 | 0 / $5\,209$ / 0 |
| $2N\ge1$, $l_3>N$, not in image | 10 392 | 9 764 | 3 | 625 | $-42\,479$ | $2\,898$ |
| $N=0$, $l_3\le0$ | 435 | 350 | 33 | 52 | $-23\,829$ | 676 |
| $N=0$, $j=1$ / $j=2$ / $j=3$ | 1 513 / 3 383 / 282 | 1 245 / **0** / 6 | 268 / 1 944 / 276 | **0** / 1 439 / **0** | $-57\,660$ / 0 / $-8$ | 0 / $22\,159$ / 0 |
| $N=0$, $l_3>0$, not in image | 5 673 | 3 391 | 452 | 1 830 | $-37\,225$ | $13\,426$ |

- **(S′): 0 violations among the 14 352 image cases** (full ball, $n\le30$).
- Consistency, as secondary record 3 (`compare_tiers.py`, `results/compare_tiers_F30_W60.txt`, **PASS**):
  - (a) Tier W ($n\le30$, 36 940 cases including the extra exact ones) agrees with Tier F case by case, and none of the 33 158 Tier-F cases inside the window is missing from W.
  - (b) Restricted to the old probe's region, Tier F reproduces `probe_l3_n30.txt` exactly: $[9179, 8789, 318]$ and $[2915, 0, 1819]$.
  - (P) from Tier F equals `scan_n70.jsonl` at $n\le30$ (0 differences).
- Cost: the full-ball build scales like about $n^{5.6}$ (the $\mathcal S_2$ step took 34 s at $n=30$ and 171 s at $n=40$). Tier F to $n=46$ would take roughly 1.2 h; it is deferred until after (P80).


### (P80): PASS — no negative class and singlet line $\ge0$ for every $n\le80$ (finished 00:40, 2026-11-29)

`s_rule.py --nmax 80 --delta 0 --twoNmin 0` took 36 863 s (10.24 h) with a peak RSS of **1 109 MB**. The old scan peaked at 3.2 GB at $n=70$, so the memory target is met with a wide margin. Records are in `results/P80_P.jsonl`, in the format of `../positivity_scan/scan.py`, whose `level`/`singlet` are reused unmodified. The $\mathcal S_k$ class tables are in `data/sk_tables/S80_d0.json.gz` (2.8 MB).
- **RESULT (P): PASS.** At every $n\le80$ every chirality-merged class with $2N\ge1$, $l_2\le N$ has $E_n\ge0$, the signed-$l_5$ sum has no negatives either, and the singlet line is $\ge0$.
- At $n=71..80$ the minimum class value is 1 at every level, and no class cancels to 0.

| $n$ | classes | min | argmin $(2N;c_0..c_3)$ | singlet line |
|---|---|---|---|---|
| 71 | 24 334 | 1 | (13,13,13,11,11) | 570 747 953 |
| 72 | 25 712 | 1 | (15,13,13,13,9) | 768 397 030 |
| 74 | 28 659 | 1 | (15,15,13,11,11) | 1 388 587 126 |
| 76 | 31 871 | 1 | (15,15,15,13,9) | 2 498 865 683 |
| 78 | 35 355 | 1 | (15,15,13,13,11) | 4 478 571 193 |
| 80 | 39 128 | 1 | (13,13,13,13,13) | 7 994 762 189 |

- Separate verification:
  - `compare_scan.py` (`results/P80_compare_scan.txt`): the records at $n\le70$ equal `scan_n70.jsonl` field by field, with **0 differences**.
  - `compare_p80_tight.py` (`results/P80_vs_tight_singlet.txt`): the singlet line at all 80 levels equals the residue-form singlet series (`data/tight_series_n160.json`), with **0 differences**. That is an independent cross-check of the two routes, the $\mathcal S_k$ pole sum against the residue form, at $71\le n\le80$, where no earlier data existed.
- The same build gives (S) on its $\Delta=0$ region (`results/P80_analyze.txt`): 90 positive cases (56 with $j=2$, 34 outside the image) and **0 (S′) violations**.
- Cost: the gate's memory prediction (×3.7 from $n=60$, 1.5 GB) was close to the actual 1.1 GB. The time prediction was badly off: the $\mathcal S_k$ steps at depth near $2n$ fall off slowly in $k$. At 21:10 the run was detached from the 10 h timeout of `heavy_queue.sh` and put under `p80_watchdog.sh` (deadline 10:00, memory guard). The old timeout would have killed it at 36 000 s, 14 minutes before the end. Going to $n=90$ with this builder would probably take more than a day (an extrapolation, not measured).

### Tight series: non-negative through $n=100$ (spinor and singlet line), exact

`tight.py` evaluates the residue form of Cor. 4. All arithmetic is exact mod 3 primes (93 bits), combined by CRT; the largest value has 45 bits. No $\mathcal S_k$ build is involved.
- Each term is $(-1)^s q^{v}\,(\text{5 binomials})\,[\chi_\nu](C\,D_kD_{k+s+1}Z_s\,Y_s(k))$, times one global $1/((1-q)(q;q)_\infty^2)$.
- $Y_s(k)$ is updated by one fermion factor in and one out per step in $k$, and likewise per step $s\to s+2$.
- The two $\det_6$ factors and the fermion zero mode enter through Brauer–Klimyk coefficients on about 40–60 small SO(6) irreps.
- The singlet line is the $l=0$ member of the same formula. $H_1(0)=\sum_kq^{k-1}c_k$ converges absolutely, so it may be summed over $k\le m$ first, and the singlet head is $A_n(0;0)=[q^n]H_1(0)$ by Prop. 1(3).

Validation, as separate steps:
- `tight_analyze.py` compares both series with `../positivity_proof/results/tight_series_n70.json` (built from the scan's $\mathcal S_k$ cache, a different route): **equal at every common level** (70 for the spinor, 71 for the singlet).
- An independent dense-box check at $n\le15$: equal.

| $n$ | spinor head $E$ | singlet line | spinor $E_n/E_{n-1}$ | singlet $E_n/E_{n-1}$ | spinor/singlet | singlet residue margin |
|---|---|---|---|---|---|---|
| 40 | 333 714 | 30 178 | 1.4225 | 1.3872 | 11.06 | $4.89\times10^{-8}$ |
| 60 | 264 127 141 | 20 078 430 | 1.3753 | 1.3646 | 13.15 | $2.30\times10^{-9}$ |
| 80 | 118 407 063 888 | 7 994 762 189 | 1.3421 | 1.3354 | 14.81 | $2.09\times10^{-10}$ |
| 100 | 34 717 078 471 159 | 2 150 465 832 987 | 1.3172 | 1.3122 | 16.14 | $2.86\times10^{-11}$ |

- **No negative value at any $n\le100$ in either series.**
- The growth ratio keeps falling (spinor 1.42 → 1.317 over $n=40..100$). That is sub-exponential growth, as for a partition function ($\ln E\sim c\sqrt n$), not a constant factor.
- The spinor/singlet ratio grows slowly: 9.98, 12.17, 14.03, 15.51, 16.14 at $n=30,50,70,90,100$.
- *Residue margin* means $E/\max_m|{\rm term}_m|$ over the residue terms $(-1)^mq^{ml}V_m$. It is not the pole margin of `../positivity_scan/` (pole terms $t_k$). Its local log-log exponent drifts from $-6.7$ ($n=40$) to $-9.0$ ($n=100$), so it is faster than any fixed power and roughly $e^{-c\sqrt n}$ with $c\approx2.4$–$2.7$. The residue terms themselves grow faster than $E$. The spinor margin will come from the $n=130$ runs (the $n=100$ spinor run predates the per-$m$ output).
- Cost: spinor $n=100$, 1 969 s, 613 MB; singlet $n=100$, 2 971 s, 674 MB (3 primes in parallel). Cost scales about as $n^4$; memory about as $n^4$ too. Data: `results/tight_n100.json`, copied to `data/tight_series_n100.json`.

#### Spinor head to $n=130$ (added 14:30)

The three runs `tight.py --which spinor --nmax 130 --primes p` (one prime each) took 1 182–1 316 s at 800–823 MB peak each. The result is `results/tight_n130.json`, and `results/tight_n130_analyze.txt` has the analysis. The largest value has 57 bits against a 93-bit modulus: a wrong residue would give a CRT value near 93 bits, so the third prime serves as a consistency check. The series equals `tight_series_n70.json` at all 70 common levels, and **no value is negative for $n\le130$.**

| $n$ | spinor $E$ | $E_n/E_{n-1}$ | spinor residue margin | local exponent |
|---|---|---|---|---|
| 70 | $5.940\times10^{9}$ | 1.3574 | $3.63\times10^{-8}$ | $-7.79$ |
| 100 | $3.472\times10^{13}$ | 1.3172 | $1.84\times10^{-9}$ | $-8.62$ |
| 110 | $5.221\times10^{14}$ | 1.3068 | $7.93\times10^{-10}$ | $-8.83$ |
| 120 | $7.285\times10^{15}$ | 1.2974 | $3.58\times10^{-10}$ | $-9.14$ |
| 130 | $9.495\times10^{16}$ | 1.2890 | $1.71\times10^{-10}$ | $-9.27$ |

The growth ratio keeps falling. The slope $\Delta\ln E/\Delta\sqrt n$ is 4.79, 5.31 and 5.65 over $[40,70]$, $[70,100]$ and $[100,130]$. It is still rising and still well below $2\pi\sqrt2\approx8.89$, the slope of $\dim r^9_n$, so the series is not yet in its asymptotic regime. The spinor residue margin falls like the singlet's, faster than any fixed power, so positivity arises from an ever finer cancellation between residue terms. Superseded by the runs below.

#### Spinor head to $n=160$, singlet line to $n=130$ (added 21:10)

`light_queue3.sh` ran one prime per run. The spinor runs at $n=160$ took 5 005–5 075 s each with a peak RSS of 1.64–1.69 GB. The singlet runs at $n=130$ took 2 922–2 948 s each at 840–857 MB. The output is `results/tight_n160.json`, with the analysis in `results/tight_n160_analyze.txt`.
- **No negative value in either series** (spinor $n\le160$, singlet $n\le130$).
- Both series equal `tight_series_n70.json` at every common level.
- The largest values need 67 bits (spinor) and 53 bits (singlet), well inside the 93-bit modulus.
  - (Note 2026-12-04, audit hygiene: the spinor values exceed the 2-prime signed limit, $M_2/2$ with 61 bits, for $n\ge143$ (62 bits at $n=143$, 67 at $n=160$). So for $143\le n\le160$ the three primes carry no redundancy: there is no independent fourth-prime check at these levels, unlike the $n\le130$ runs. A $\pm kM_3$ wrap is implausible given the smooth growth ratios and 25 bits of headroom, but it is not excluded by a check. Recomputed in `../../audit_followup/hygiene/STATUS.md`. **Update, same day:** a fourth-prime run, `tight.py --which spinor --nmax 160 --primes 3` (4 806 s, 1.39 GB; `results/tight_spinor_n160_p3.npz`), agrees with the stored series mod PRIMES[3] at all 160 levels, and the 4-prime CRT equals the 3-prime CRT at every grade. So $143\le n\le160$ is now checked with a redundant prime (`../../audit_followup/hygiene/results/tight_spinor_n160_4th_prime.txt`).)

| $n$ | spinor $E$ | spinor $E_n/E_{n-1}$ | singlet | singlet $E_n/E_{n-1}$ | singlet residue margin |
|---|---|---|---|---|---|
| 110 | $5.221\times10^{14}$ | 1.3068 | $3.123\times10^{13}$ | 1.3025 | $1.18\times10^{-11}$ |
| 120 | $7.285\times10^{15}$ | 1.2974 | $4.223\times10^{14}$ | 1.2936 | $5.18\times10^{-12}$ |
| 130 | $9.495\times10^{16}$ | 1.2890 | $5\,353\,708\,204\,081\,502$ | 1.2856 | $2.39\times10^{-12}$ |
| 140 | $1.163\times10^{18}$ | 1.2813 | | | |
| 150 | $1.345\times10^{19}$ | 1.2742 | | | |
| 160 | $147\,509\,496\,540\,775\,325\,044$ | | | | |

- The singlet residue margin keeps falling faster than any fixed power: its local exponent goes $-9.04$ ($n=100$), $-9.27$, $-9.48$, $-9.66$ ($n=130$).
- **Residue margins at $n\ge137$ (spinor) are artefacts and are not reported.** The largest residue term reaches half the 93-bit CRT modulus there: $\log_2$ of the term is 92.0 from $n=137$ on, so the per-$m$ terms wrap and the computed margin turns upward. The values $E$ themselves are unaffected (67 bits). Valid spinor margins stop at $n=136$; they would need more primes beyond that.
- Data: `data/tight_series_n160.json`, the exact values plus margins, with the margins at $n\ge137$ set to null and the reason recorded in the file.
- Cost: time about $n^{6.7}$ per prime between 130 and 160 (1 250 s → 5 030 s; the earlier $n^4$ estimate was too optimistic), memory about $n^{3.4}$ (0.81 → 1.66 GB). $n=200$ would take about 6 h per prime and about 3.5 GB, so it would have to run alone.

### GMSZ data (Zenodo 21628613): converted and cross-checked — all checks pass

Record of every check: `results/gmsz_checks.txt`, `results/gmsz_regge_check_D40.txt`.

**Downloads.** Both files were downloaded, with md5 equal to the record's: `so9-partition-functions.zip` (18.7 MB) and `BigDataFiles.zip` (1.62 GB). They went into `data/large/gmsz/raw/`. No code from them was run, and every reader ran with `python3 -I`.

**Format.** Each `.m` file is `ToExpression[Uncompress["1:…"]]`, or a bare `"1:…"` string with `\`-newline continuations. The payload is base64 → zlib → `!boR` plus one tagged expression, with tags f (head + argc), s (symbol), S (string), i (int32), I (big integer as digits) and R (double). The per-level tables (the three big files, and the small files `rep_*`, `level_1000_50low`) are an `S` string holding InputForm text `<|L-><|{a,b,c,d}->m,…|>,…|>`. The coefficient and t-function files are symbolic `f` trees (Rademacher-sum coefficients with `Pi`, `Complex`, `Rational`, `Sec`, …), converted as nested `[head, args…]` lists. `graphing200/225.m` are lists of integer triples (975 273 and 1 518 465 of them), plot data for their §3, converted as is; their meaning was not determined.

**Conversions** (`data/large/gmsz/`):
- `converted_small/`: all 23 `.m` files of the small zip, as gzip JSON plus `index.json`. Every one round-trips.
- `converted_big/super_level_225.tsv.gz`: 73 126 890 entries, levels $L=1..225$, 708 MB.
- `converted_big/ordinary_level_201.tsv.gz`: 50 523 336 entries, $L=1..201$, 493 MB.
- `super_level_200` (42 056 676 entries) was converted and verified. It is line for line the first 42 056 676 lines of the 225 table, so it was deleted to save 387 MB; its summary and uncompressed sha256 are kept, and `raw/bigdata_zip/DELETED.txt` gives the one-line regeneration.
- Every conversion streamed straight from the zip: base64, an incremental zlib object and a tokenizer. Memory stayed flat at about 200–350 MB RSS, and 225 s–520 s per entry. Built-in integrity checks: the declared string length equals the decoded text length; every `{` is a parsed entry; level keys are consecutive; the zlib stream ends exactly at the payload end.
- The zip was deleted after verification (`raw/bigdata_zip/DELETED.txt`).

**Level offset.** Their super key $L$ is our $n=L+1$. Their ordinary key $L$ is our $n=L$, and "ordinary" means the full SO(9) content $r^9_n\otimes(44+84+128)$. Both were established by exact agreement, with the other offset failing at almost every entry.

**Cross-checks.**

| check | compared | result |
|---|---|---|
| per-level $\sum m\cdot\dim$ vs $[q^n]\prod_m(\frac{1+q^m}{1-q^m})^8/16$ (super) or $\times16$ (ordinary); independent of our data | super 200 and 225 (all levels), ordinary 201 (all levels) | 200/200, 225/225, 201/201 equal |
| super table vs `r9_to40.json`, $n\le40$ | 32 755 entries | 0 mismatches, 0 irreps missing |
| ordinary table vs $r^9_n\otimes256$ (Brauer–Klimyk), $n\le40$ | 58 964 irreps | 0 differences |
| small-zip super per-rep series (fundamentals and $[0000]$, $[2000]$ to 1000; 50 lowest to 500) vs `r9_to40`, $n\le40$ | 1 895 entries | 0 mismatches |
| small-zip ordinary 50 lowest vs $r^9_n\otimes256$, $n\le40$ | 1 876 entries | 0 mismatches |
| small-zip per-rep files vs big super 225 table ($L\le225$), both directions | 11 163 entries | 0 mismatches, 0 missing |
| small-zip ordinary 50 lowest vs big ordinary table ($L\le201$) | 10 087 entries | 0 mismatches, 0 missing |
| super 200 vs 225 on $L\le200$ | 42 056 676 lines | identical |
| top levels vs the closed form (Cor. A1) at depth $D=n-N\le40$, where every pole $k\ge2$ vanishes identically (asserted), so $r^9_n=\mathrm{mult}_\mu[q^D]R_1$, which is S15's Regge-limit SO(7) Fock space (`gmsz/regge_check.py`) | $n=201$: 5 829 irreps; $n=226$: 5 829 irreps | 0 differences |

So GMSZ's tables agree exactly with our light-cone $r^9_n$ wherever we can compare: every irrep to $n=40$, and the top 40 depths at $n=201$ and 226 through the closed form. Their 50-lowest and fundamental series are internally consistent with their full tables. **Closed form, $40<n\le60$ (added 14:40):** every entry of `super_level_225` with $41\le n\le60$ (146 256 entries) equals the closed-form $r^9_n$ below, and every closed-form irrep occurs (`gmsz/check_big_closed.py`, `results/gmsz_big_vs_closed60.txt`). The small zip's per-rep series agree with it as well, check (4) of `check_small.py`, with 1 140 comparisons at $41\le n\le60$ and 0 mismatches (`results/gmsz_check_small_closed60.txt`).

### $r^9_n$ at every weight to $n=60$ from the closed form (heavy task 3, run on the light core)

`r9_closed.py 60` uses Corollary A1 via `ckrk_crt.build` and `restriction_check.r9_mult` (imported unmodified, no baseline file read). It wrote `data/large/r9/r9_closed_n60.json.gz` (1.0 MB, Dynkin labels; 12 427 irreps at $n=60$, total multiplicity $80\,875\,892\,310\,510$). That took 4 466 s with a peak RSS of 525 MB, and it gives no negative multiplicities.
- Separate verification (`verify_r9.py`, `results/r9_closed_n60_verify.txt`): the table equals `r9_to40.json` at all 32 756 irreps of $n\le40$, and $\sum\mathrm{mult}\cdot\dim=[q^n]\prod((1+q^m)/(1-q^m))^8/16$ at all 60 levels. **PASS.**
- It also agrees with GMSZ at every irrep for $41\le n\le60$ (above). The light-cone $r^9$ to $n=60$ is now confirmed by an independent computation.

#### Extension to $n=70$ (added 00:35, 2026-11-29)

`light_queue4.sh` ran `r9_closed.py 70` and wrote `data/large/r9/r9_closed_n70.json.gz` (2.1 MB; 21 124 irreps at $n=70$, total multiplicity $4\,980\,422\,974\,888\,493$). The run took 12 230 s with a peak RSS of 979 MB and gave no negative multiplicities. Separate steps:
- `verify_r9.py` (`results/r9_closed_n70_verify.txt`): equal to `r9_to40` at all 32 756 irreps, and the partition-function dimension holds at all 70 levels. **PASS.**
- `gmsz/check_big_closed.py … 41 70` (`results/gmsz_big_vs_closed70.txt`): all 315 561 GMSZ entries at $41\le n\le70$ equal the closed form, and no irrep is missing. **PASS.**

