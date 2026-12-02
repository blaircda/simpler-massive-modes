# regge_diff — fermion-graded kill test for a Regge differential

Started 2026-11-29 as a side session of the orchestrator (brief: `../review/REVIEW.md` §4). Files are written only in this folder; nothing is committed. Scripts read no baseline and no stored-uplift data.

## Pre-registration (written 2026-11-29 before `conc_test.py` existed or was run)

Already done at this point: the builder `sk_t.py` and its verification `validate_t1.py` (output `results/validate_t1.txt`, all pass). No concentration test had been run.

### Objects

- $\widehat{\mathcal S}_k(t)$, $k\ge1$, from `sk_t.py`: the formula of `../sk_fast.py` divided by $1-q^{k-1}$, with fugacity $t$ on every fermionic factor and $[8_v+t\,8_s]$ on the even-$k$ ground states. $\widehat{\mathcal S}_1=Z_8$ comes from its product formula.
- Two fermion-number conventions:
  - **plus**: every fermion has charge $+1$ (the brief's grading);
  - **hole**: the window fermions $8_c$ have charge $-1$; the high $8_s$ fermions and the $8_s$ ground state have charge $+1$.
  - The two agree mod 2.
- Signed SO(8)′ classes (the sign of $l_5$ is kept, not merged).
- Regge complex $R(\lambda,j)$ at doubled $H$-grade $p$: degree $k-1$ term $[\lambda]\widehat{\mathcal S}_k$ at doubled grade $p-(k-1)\cdot2j$. Every sector $k$ that is nonzero at that grade is included (no cutoff in $k$).
- Range: every doubled grade $p\le30$. The tables are exact there.

### Gradings

A grading assigns each sector $k$ an offset $b_k$ (with $b_1=0$). The differential maps $(k,F)\to(k-1,F')$ with $F'+b_{k-1}=F+b_k$. In the brief's notation, $b_k=\delta k+c_k$ up to a constant, so the pair $(k,F)$ is paired with $(k-1,F+\delta+c_k-c_{k-1})$. Only $b_k$ is identifiable: $\delta$ and a linear part of $c_k$ cannot be separated. The complex splits into subcomplexes of fixed $Q=F+b_k$.

- **(a) Parity.** $Q\in\mathbb Z/2$, i.e. sector signs $\varepsilon_k=(-1)^{b_k}\in\{\pm1\}$ for every sector that occurs ($\varepsilon_1=+1$ fixed). Exhaustive. Identical for plus and hole.
- **(b) Integer shifts**, for each convention:
  - **(b0) brute force:** every $b$ with $D_k=b_k-b_{k-1}\in[-30,30]$ for every occurring sector. Exhaustive by backtracking. The fermion-number span of any sector at $p\le30$ is below 30.
  - **(b1) closed forms**, each reported individually with where it dies:
    - linear: $b_k=A(k-1)$, $A\in[-12,12]$ (this is $\delta+\alpha$ for $c_k=\alpha k$);
    - quadratic: $b_k=A(k-1)+B\binom k2$, $A\in[-12,12]$, $B\in[-4,4]$ (this covers $c_k=\alpha k+\beta k^2$);
    - window-filling: $b_k=A(k-1)+\sigma\,w_k+\tau\,[k\text{ even}]$, with $w_k=8(\lceil k/2\rceil-1)$ the number of window fermion slots, $\sigma\in\{-1,-\tfrac12,\tfrac12,1\}$, $\tau\in\{-1,0,1\}$, $A\in[-12,12]$.
  - The closed forms with $|D_k|\le30$ are contained in (b0). They are listed separately so that each one's death is visible.

### Classes and test

Primary classes, with $j$ and the SO(10) Bott degree $d_0$ of $(j-1;\lambda)+\rho_{10}$. Doubled signed $\lambda$; both signs of $l_5$ when $l_5\ne0$.

| label | SO(10) weight | $\lambda$ (doubled) | $2j$ | $d_0$ |
|---|---|---|---|---|
| A± | $(\tfrac12;\tfrac12^4)$ | $(1,1,1,\pm1)$ | 3 | 0 |
| B | $(1;0)$ | $(0,0,0,0)$ | 4 | 0 |
| C | $(1;1,0,0,0)$ | $(2,0,0,0)$ | 4 | 0 |
| D± | $(\tfrac32;\tfrac12^4)$ | $(1,1,1,\pm1)$ | 5 | 0 |
| E± | non-dominant | $(3,1,1,\pm1)$ | 1 | 1 |
| F± | non-dominant | $(5,5,1,\pm1)$ | 1 | 2 |
| G± | non-dominant | $(7,7,7,\pm1)$ | 1 | 3 |

- **Test.** For each $Q$-subcomplex, at every doubled grade $p\le30$, all cohomology must sit in degree $d_0$. These are the rank inequalities of `complex/regge_complex.py`'s `conc_degrees`, evaluated at the fixed degree $d_0$:
  - the partial alternating sums from below are $\ge0$ up to $d_0-1$;
  - those from above are $\ge0$ down to $d_0+1$;
  - the remainder at $d_0$ is $\ge0$.
- **Pass:** some grading passes every primary class at every $p\le30$. A universal grading is one $b$ for all classes.
- **Kill:** no grading of (a) or (b) passes.
- Reported for each family: survivors; for each closed form and each parity, the first failing grade, the class, $Q$, the degree and the deficit; and the largest cutoff $p^*$ at which some grading of the family still survives everything up to $p^*$.

Secondary diagnostics, which do not enter the pass/kill decision:
1. **Per-class gradings** ($b$ may depend on $(\lambda,j)$). This covers spectral-flow-type offsets such as $(k-1)\alpha l_2$ or $(k-1)\alpha j$. If a class has no surviving grading of its own, every family dies on it.
2. **Singular weights / t-refined Theorem Z.** $R(\lambda,l_2)$ for $\lambda\in\{(1,1,1,\pm1),(2,0,0,0),(3,1,1,\pm1)\}$ must be exact in every $Q$-piece.
3. **Ungraded sanity** ($t=1$): every primary class passes at $d_0$. This reproduces the Bott rule from independently built tables (on 109 conditions over 10 primary and 5 singular classes, not the 58 230 pairs of `complex/regge_complex.py`; mini-review 2026-11-29).

## Results (2026-11-29): KILL

Full write-up: [`NOTE.md`](NOTE.md).

**Outcome against the pre-registered criterion: kill.** No grading of (a) or (b) passes the primary classes.
- **(a) Parity:** the unique survivor is $\varepsilon\equiv+1$. This is **vacuous**: fermion parity is fixed by the D4 conjugacy class of $\lambda$ (82 872/82 872 table entries), so (a) is identical to the ungraded test. Every nontrivial sign vector dies by construction.
- **(b0) Brute force, plus and hole:** 0 survivors; all die at doubled grade 9 ($p^*=8$).
  - At $p=7$ the spinor $(\tfrac12;\tfrac12^4)$ forces $D_2=0$.
  - At $p=9$ the two $l_5$ chiralities of $\lambda=(\tfrac32,\tfrac12,\tfrac12,\pm\tfrac12)$, $j=\tfrac12$, force $b_3-b_2=-2$ and $0$.
  - Single states decide this, so it holds for unbounded offsets.
- **(b1) Closed forms:** all 525 die in each convention, 504 at $p=7$ and 21 at $p=9$. Deficit $-1$ every time.
- **Secondary 1 (class-dependent $b$):** every class with content dies.
  - Per-class $p^*$, plus: A+ 16, A− 14, B 15, C 11, D+ 22, D− 20, E+ 10, E− 12, F± 22.
  - Hole: 14, 14, 15, 11, 18, 20, 10, 12, 20, 20.
  - The deaths are numerical shortfalls, e.g. A+ at $p=17$: $(7,13,5)$, $H^0=-1$.
- **Secondary 2 ($t$-refined Theorem Z):** false for every singular class tested ($p^*=10$–14).
- **Secondary 3 (ungraded):** passes everywhere. This reproduces the Bott rule from independent tables, on the 109 conditions tested.
- **Deviation from the pre-registration:** class G± (degree 3) has no content up to doubled grade 36, so the degree-3 test is vacuous. Any degree-3 class needs $l_4>j+2$, and G is already the smallest. The kill does not use G.

**Beyond the pre-registration** (each labelled in NOTE):
- **Euler-characteristic level** (`chi_refine.py`): the per-class $p^*$ values are identical. The obstruction is a sign failure of $t$-graded characters, not of rank inequalities.
- **Linear charges** $F=a\,n_c+h\,n_h+g\,n_g$ (NOTE §3): every nonzero $(a,h,g)$ dies by doubled grade 11 with universal offsets. This is a proof from table entries:
  - $h=g$ from A± against C;
  - $a=0$ from E±;
  - $h=0$ from E− at $p=11$.
- **Post-hoc scan of 17 charge vectors** (`explore.py`, P26): no universal survivor, and no single class survives in any of them.
- **Bosonic toy** (`bos_toy.py`): bosonic Theorem Z fails for 30 of 98 classes with $l_2>0$; concentration fails for 41 of 99 dominant pairs.
- **Step 3 (explicit maps):** not started, because no grading survived. The brief permits it only in that case.

**Next (recommended):** add a boson-number fugacity, and per-mode occupation gradings, to `sk_t.py`. Then rerun `conc_test.py` and `chi_refine.py`. If those die too, demote the Regge-differential route: a natural complex would have to be filtered or Levi-level ($\mathrm{SO}(2)_x$-mixed). NOTE §6 has the details.

## Files

| file | role | output |
|---|---|---|
| `sk_t.py` | $t$-graded $\widehat{\mathcal S}_k$ builder ($Z_8$ from its product formula); dimension check built in | `results/shat_t_*_P{26,30,36}.json.gz`, `results/sk_t_*.log` |
| `validate_t1.py` | $t=1$ vs `sk_fast` (recomputed); Theorem Z; plus = hole at $t=-1$ | `results/validate_t1.txt` |
| `conc_test.py` | pre-registered test | `results/conc_test_P30.txt`, `results/conc_test_P36.txt` |
| `explain.py` | parity lemma check; $t$-graded terms; per-class deaths | `results/explain_P30.txt` |
| `chi_refine.py` | Euler-characteristic version | `results/chi_refine_P30.txt` |
| `charge_content.py` | $(n_c,n_h,n_g)$ content of the low terms | `results/charge_content_P26.txt` |
| `explore.py` | post-hoc charge scan | `results/explore_P26.txt` |
| `bos_toy.py` | bosonic toy | `results/bos_toy_P30.txt` |

The re-run commands are in NOTE §7.
