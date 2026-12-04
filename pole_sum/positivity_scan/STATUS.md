# positivity_scan — are the pole-sum heads non-negative beyond the data?

Started 2026-11-27 as a side session of the orchestrator. Parent direction: [`../STATUS.md`](../STATUS.md) (Conjecture C). Files are written only in this folder.

## Pre-registered test (written 2026-11-27, before running anything)

**Object.** The truncated pole sum of Conjecture C, for every class $(N;\lambda_8)$, $N=l_1$, $2N\ge1$, $\lambda_8=(l_2,\dots,l_5)$ with $l_2\le N$:

$$E_n(N;\lambda_8)=\sum_{k\ge2}(-1)^k\,\mathrm{mult}_{\lambda_8}\,[q^{\,n-kN}]\,\mathcal S_k .$$

$\mathcal S_k$ is exactly the formula in `../STATUS.md` / `../sk_fast.py`, with chiralities fixed at `scs` (fitted at $n\le8$). They are **not re-fitted**. The truncation is $l_2\le N$, as in `../validate_heads.py`.

**Classes.** As in `../validate_heads.py` and `../sk_fast.py`, a class merges the chirality partners $\pm l_5$: its key is $(N;l_2,l_3,l_4,|l_5|)$. For existence this is the right object, because chirality can then be assigned freely. The same sum over *signed* $\lambda_8$ is also recorded. It is not part of (P). (Clarification added 2026-11-27, before any scan was run.)

**Primary criterion (P).** At every level $n$ in the range, every class with $2N\ge1$ that occurs in the truncated pole sum has $E_n(N;\lambda_8)\ge0$.

**Secondary record (S), not part of the pass criterion.** The singlet line $N=0$: $1+\sum_{k\ge2}(-1)^k\,\mathrm{mult}_{\rm singlet}[q^n]\mathcal S_k$, the formula of `../singlet_line_fast.py`. It is recorded at every level. A negative value would be reported as a separate failure of Conjecture C on the singlet line.

**Range.**
- First, $n\le40$ as a consistency check. The per-level head totals and largest contributing pole must reproduce `../results/validate_heads_n40.txt`, and the singlet line must reproduce `../results/singlet_line_fast_n40.txt`.
- Then the target is $41\le n\le60$, in the order $n\le50$, then $n\le60$, then beyond if the cost allows. The maximum $n$ actually reached is recorded below, whatever it is.

**Failure.** Any class $(N;\lambda_8)$ with $2N\ge1$ and $E_n<0$, at any $n$ in the range reached. If this happens, the scan records every negative class at that level: its value and the per-pole contributions. It then characterises the failure: which pole or poles drive it, at which classes, and how the deficit grows with $n$. Nothing is re-fitted or patched.

**What is not a failure.** Failing to reach a target $n$ for cost reasons is not a failure. It is reported as "not reached", with the cost scaling.

**Data.** The scan reads no $r^9$ data and imports no baseline files and no stored uplifts. The $n\le40$ comparison only reads the two text logs above, in a separate step after the computation.

**Optional, separate.** A restriction check $\mathrm{Res}\,A_n=R^9_n$ beyond $n=40$, with $r^9_n$ from the closed formula of `../PROOF_A_B.md`. It goes in its own script and is not part of (P).

## Method

| script | what | reads |
|---|---|---|
| `sk_region.py` | library: every $\mathcal S_k$, class by class, signed $l_5$. It imports `../sk_fast.py` (unmodified) for the formula pieces (exterior powers, $e_k$, depth, scalar dimension recurrence) and runs the same factor sequence on a smaller weight region, in exact arithmetic | nothing |
| `scan.py` | the pre-registered scan: every class $2N\ge1$ (merged and signed $l_5$), the singlet line, per level | nothing (an $\mathcal S_k$ cache it wrote itself) |
| `compare_n40.py` | separate verification: `scan.py` output against `../results/validate_heads_n40.txt` and `../results/singlet_line_fast_n40.txt` | those two logs |
| `restriction_check.py` | optional, separate: $\mathrm{Res}\,A_n=R^9_n$, with $A_n=T(A_{n-1})+{}$pole-sum heads$+{}$singlet line, and $r^9_n$ from Corollary A1 of `../PROOF_A_B.md` (via `ckrk_crt.py`) | nothing |
| `ckrk_crt.py` | `../prop_a_check.build` (unmodified B3 construction of $c_kR_k$) run in two residue rings and combined by CRT, because its int64 dimension sum overflows at $n_{\max}=50$ | nothing |
| `margin.py` | cancellation margin $E/\max_k|t_k|$ per level, from the scan's own $\mathcal S_k$ cache | nothing |

Two changes relative to `sk_fast.py`, both needed past $n\approx45$:

1. **Region.** At internal doubled grade $d$, only classes with doubled $l_2\le\ell_d=\lfloor(2n_{\max}-d-2e_k)/k\rfloor$ are kept. So the final weight multiplicities are needed only on the cube $\max_i|w_i|\le\ell_d+12$, since the Weyl alternation reads $\lambda+\rho-w\rho$. Every step of the construction moves grade $d'\to d$ through weights of max-coordinate $\le d-d'$, plus 2 for the ground states. So the cube $R'_d=\max_{d''\ge d}(\ell_{d''}+12+d''-d)+2$ at grade $d$ depends only on the cubes $R'_{d'}$ at lower grades. Each grade is computed only on that cube intersected with `sk_fast`'s exact norm ball $|w|\le d+10$, outside which every multiplicity is zero. This is exact: it is not a truncation of the answer.
2. **Exact arithmetic.** Weight multiplicities of $\mathcal S_2$ grow by about one bit per level: $2^{31}$ at $n=28$, about $2^{41}$ at $n=40$, about $2^{58}$ projected at $n=60$. `sk_fast`'s int64 headroom guard ($2^{53}$) would stop near $n\approx50$. The construction is $\mathbb Z$-linear, so it is run twice, once in int64 with wrap-around (exact mod $2^{64}$) and once mod $P=2^{31}-1$. Each class multiplicity is reconstructed by CRT, and $|v|<2^{90}$ is asserted.

Built-in checks:
- Every grade where the region is the whole ball has its orbit-weighted dimension compared with `sk_fast.scalar_dims`, in both rings. That is about half the grades of each $\mathcal S_k$.
- Every class multiplicity of $\mathcal S_k$ must be $>0$.

External checks:
- `sk_region` equals `sk_fast` class by class (merged keys) for every $k$ at $n_{\max}=14$ and $n_{\max}=26$. At 26 the times were 41 s versus 212 s.
- `scan.py --nmax 40` reproduces the head total and the singlet line of the earlier runs at every $n\le40$ (`compare_n40.py`).

One build at depth $2n_{\max}-2e_k$ (the `twoNmin=0` depth) serves every $n\le n_{\max}$, both the $2N\ge1$ classes and the singlet line.

## Results (2026-11-27)

### (P) passes at every $n\le70$ (maximum $n$ reached: 70)

| run | levels | (P) | negatives (merged / signed $l_5$) | singlet line | time | peak RSS |
|---|---|---|---|---|---|---|
| `results/scan_n40.txt` | $n\le40$ | pass | 0 / 0 | $\ge0$ at every level | 443 s | — |
| `results/scan_n50.txt` | $n\le50$ | pass | 0 / 0 | $\ge0$ at every level | 2 126 s | 1.27 GB |
| `results/scan_n60.txt` | $n\le60$ | pass | 0 / 0 | $\ge0$ at every level | 4 574 s | 2.28 GB |
| `results/scan_n70.txt` | $n\le70$ | pass | 0 / 0 | $\ge0$ at every level | 9 260 s | 3.20 GB |

Per-level records, with class counts, minimum, argmin, every negative and the singlet line, are in `results/scan_n*.jsonl`.
- **Consistency at $n\le40$** (`compare_n40.py`): the head total and the singlet-line value equal those of `../results/validate_heads_n40.txt` and `../results/singlet_line_fast_n40.txt` at every level. The largest contributing pole also agrees. Those runs were independent: `sk_fast.py`, int64, full weight ball.
- The $n\le50$ records of the $n_{\max}=60$ run are identical to those of the $n_{\max}=50$ run, and the $n\le60$ records of the $n_{\max}=70$ run are identical to those of the $n_{\max}=60$ run. `compare_n40.py` also agrees on the $n_{\max}=70$ run.
- **No negative class at any $n\le70$**, in either the merged or the signed-$l_5$ count. The minimum non-zero coefficient is exactly 1 at every level, at a class near the edge $l_2=N$; it never gets close to 0.
- Classes that cancel to exactly 0: 1–3 per level, only at $n\in\{4,\dots,9,11,12,16\}$. None after $n=16$.
- The singlet line is non-negative at every level: 0 at $n=2,3,4,6,7,8,10,12$, then positive. Values: 30 178 at $n=40$, 838 828 at $n=50$, 20 078 430 at $n=60$, 423 383 816 at $n=70$.
- Selected levels:

| $n$ | classes | heads | largest pole | singlet line |
|---|---|---|---|---|
| 40 | 2 775 | 543 570 173 | 39 | 30 178 |
| 45 | 4 266 | 5 165 935 752 | 44 | 163 345 |
| 50 | 6 306 | 45 451 336 528 | 49 | 838 828 |
| 55 | 9 043 | 373 271 890 694 | 54 | 4 179 573 |
| 60 | 12 616 | 2 881 036 528 935 | 59 | 20 078 430 |
| 65 | 17 207 | 21 018 811 176 782 | 64 | 93 592 702 |
| 70 | 23 005 | 145 653 591 582 431 | 69 | 423 383 816 |

### Where it is tightest (`margin.py`, `results/margin_n60.txt`, `results/margin_n70.txt`)

For each class, ratio $=E/\max_k|t_k|$, with $t_k$ the pole terms. A ratio of 1 means no cancellation against the largest pole; a ratio near 0 means close to failure.
- **The tightest class with $2N\ge1$ is the same at every $n\ge18$: $N=\tfrac12$, $\lambda_8=(\tfrac12,\tfrac12,\tfrac12,\tfrac12)$.** This is the deep-Regge corner, where every pole $k=2,\dots,2n-1$ contributes, at grade $2n-k$. At $n=50$ the 49-term alternating sum is $E=10\,204\,148$, against terms up to $6.2\times10^{10}$.
- The singlet line ($N=0$) is the other tight spot. Its ratio is about 7 times smaller, with the same trend.
- The ratio decays like a **power law, about $n^{-4}$, not exponentially.** The per-level factor rises steadily: 0.921 at $n=51$, 0.934 at $n=60$, 0.938 at $n=70$. That is roughly what $(1-1/n)^4$ predicts. The log-log slope between $n=60$ and $70$ is $-4.2$.
- Meanwhile $E$ itself grows by about $1.37\times$ per level ($2.64\times10^8$ at $n=60$, $5.94\times10^9$ at $n=70$, still $\approx1.36\times$ per level). (Note 2026-12-02: the ratio keeps falling, to 1.274 at $n=150$ (`../data_run/results/tight_n160_analyze.txt`), consistent with $e^{c\sqrt n}$ growth, not exponential; and the $n^{-4}$ above is a local slope at $n\le70$, not a stable exponent. See `../SUMMARY.md` §3.) So the cancellation is a structured, subleading one, not a drift toward a sign change.

| $n$ | ratio at $N=\tfrac12$ spinor | $E$ there | singlet-line ratio |
|---|---|---|---|
| 20 | $4.12\times10^{-3}$ | 185 | $5.68\times10^{-4}$ |
| 30 | $1.08\times10^{-3}$ | 8 923 | $1.58\times10^{-4}$ |
| 40 | $3.82\times10^{-4}$ | 333 714 | $5.47\times10^{-5}$ |
| 50 | $1.64\times10^{-4}$ | 10 204 148 | $2.22\times10^{-5}$ |
| 60 | $7.74\times10^{-5}$ | 264 127 141 | $1.02\times10^{-5}$ |
| 70 | $4.04\times10^{-5}$ | 5 940 391 914 | $5.11\times10^{-6}$ |

This suggests where a proof of positivity has to work hardest: the $N=\tfrac12$ spinor class and the singlet line, both sums over all poles. Everywhere else only a few poles contribute.

### Restriction identity beyond the data (optional part)

`restriction_check.py` builds $A_n=T(A_{n-1})+E_n$ entirely from the formula: the pole-sum heads plus the singlet line, with nothing read from a remainder. It compares $\mathrm{Res}\,A_n$ with $R^9_n$ from Corollary A1 of `../PROOF_A_B.md`. No data is read anywhere.
- `results/restriction_check_n40.txt`: $\mathrm{Res}\,A_n=R^9_n$ for every $n\le40$. $|A_{40}|=5\,321$ classes, as in `../results/validate_heads_n40.txt`.
- `results/restriction_check_n50.txt`: **$\mathrm{Res}\,A_n=R^9_n$ for every $n\le50$.** $|A_{50}|=12\,172$ classes, all with positive multiplicity; $R^9_{50}$ has 6 714 SO(9) weights. The closed-form $r^9_n$ is never negative.
- `results/restriction_check_n60.txt`: **$\mathrm{Res}\,A_n=R^9_n$ for every $n\le60$.** $|A_{60}|=24\,461$ classes, all with positive multiplicity (minimum 1); $R^9_{60}$ has 12 428 SO(9) weights. The closed-form $r^9_n$ is never negative. It took 76 min, run concurrently with the $n=70$ scan.
- `../prop_a_check.build` fails its own dimension assertion at $n_{\max}=50$, because its int64 dimension sum overflows. `ckrk_crt.py` runs the same unmodified B3 construction in two residue rings and combines them by CRT. It equals `prop_a_check.build` at $n_{\max}=24$.

So, at every $n\le60$, Conjecture C (with $\delta_{N,0}$) gives a genuine non-negative SO(10) character restricting to $R^9_n$, with no data and no choices. That is twenty levels beyond the $r^9$ data. The only fitted input is still the three chiralities ($n\le8$).

### Cost

- The scan's cost is dominated by building $\mathcal S_k$ for small $k$. $\mathcal S_2$ took 52 s at $n=40$, 292 s at $n=50$, 648 s at $n=60$ and 682 s at $n=70$. At $n=70$, $\mathcal S_2,\dots,\mathcal S_9$ each took 370–680 s, about half the total. The level loop and the pole sums take seconds; `margin.py` takes 2 s.
- Total time: 443 s ($n=40$), 2 126 s ($n=50$), 4 574 s ($n=60$), 9 260 s ($n=70$). That is about $n^{5.8}$ over 40–60 and $n^{4.6}$ over 60–70. Wall times are inflated by concurrency: the $n=50$ and $n=60$ runs overlapped, and the $n=70$ run shared the machine with the restriction check for its first 76 minutes.
- Memory: the gather-map fixes in `sk_region.py` (int32, no duplicate `DomTable` cache, row-restricted alternation gathers) brought $n=40$ down to 160 MB. Peak RSS was still 3.2 GB at $n=70$ (table radius 106, 463 454 dominant weights), on a 7 GB machine.
- **Why the scan stopped at 70.** By the same scaling, $n=80$ would need about 5 h and roughly 5 GB. That is at the edge of this machine's memory, so it was not attempted. The next step would be streaming the grades of each $\mathcal S_k$ instead of holding every grade at once.
- The restriction check took about 25 min to $n=50$ and 76 min to $n=60$, concurrent with the $n=70$ scan. It is dominated by `ckrk_crt` (the B3 construction, run twice on the full ball).

## Summary

**(P) passes at every $n\le70$.** There are no negative classes, merged or signed, and the singlet line is $\ge0$ throughout. The tightest point is the $N=\tfrac12$ spinor class, whose margin shrinks like $n^{-4}$ while $E$ grows exponentially. (Note 2026-12-04, audit hygiene: superseded wording, as in the 2026-12-02 note above. $n^{-4}$ is a local slope at $n\le70$, not a stable exponent, and the growth ratio keeps falling (1.274 at $n=150$), consistent with $e^{c\sqrt n}$, not exponential growth. See `../SUMMARY.md` §3 and §7.5.) The restriction identity $\mathrm{Res}\,A_n=R^9_n$ holds, with no data read, for every $n\le60$.
