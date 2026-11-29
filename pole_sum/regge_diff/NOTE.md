# Fermion-graded kill test for a Regge differential

2026-11-29. Side session of the orchestrator; brief in `../review/REVIEW.md` §4. Notation as in `../complex/NOTE.md` §8:
- $R(\lambda,j):\ \widehat{\mathcal S}_1\leftarrow q^j\widehat{\mathcal S}_2\leftarrow q^{2j}\widehat{\mathcal S}_3\leftarrow\cdots$, with $\widehat{\mathcal S}_k$ in degree $k-1$;
- $d_0$ is the SO(10) Bott degree of $(j-1;\lambda)+\rho_{10}$.

The pre-registration is in [`STATUS.md`](STATUS.md). All scripts are in this folder. They read no baseline data, no stored uplift and no other session's tables.

## 0. Outcome: kill

**No differential of definite fermion-number type exists.** The rest of this note substantiates this and locates the obstruction.

1. **Parity carries no information.** For a fixed SO(8)′ class, the fermion parity of every state in every sector is fixed by the class's conjugacy class (§2.1). So the parity family (a) is identical to the ungraded test. Its unique survivor, $\varepsilon_k\equiv+1$, survives because the ungraded Bott rule holds. All other $2^{K-1}-1$ sign vectors die by construction.
2. **The pre-registered integer families (b) die everywhere.** This holds in both conventions, plus and hole:
   - Brute force over every sector offset ($|D_k|\le30$, 13 sectors): **0 survivors.** The largest surviving cutoff is $p^*=8$ (doubled grade), and all die at $p=9$.
   - All 525 closed forms die: 504 at $p=7$ and 21 at $p=9$. Every deficit is $-1$.
   - Even **class-dependent** offsets ($|D_k|\le30$) die on every class that has content. The per-class $p^*$ lies between 10 and 22.
3. **The obstruction is already at character level.** Ask only for signed Euler characteristics per fermion-number piece: $(-1)^{d_0}\chi_Q\ge0$, and $\chi_Q=0$ at singular weights. This dies at exactly the same grades (§2.4).
   - In particular, **Theorem Z does not refine by fermion number.** For the five singular classes tested, no choice of sector offsets ($|D_k|\le30$) makes the alternating sum $\sum_k(-1)^kq^{(k-1)l_2}t^{-b_k}\widehat{\mathcal S}_k(\lambda;t)$ zero.
4. **Every linear fermion charge is excluded (§3, a proof from table entries).** Let $F=a\,n_c+h\,n_h+g\,n_g$, counting window $8_c$, high $8_s$ and ground-state $8_s$ fermions. For any integers $(a,h,g)\ne0$ and any universal integer sector offsets, concentration fails at doubled grade $\le11$.
   - The conflicts are explicit: $h=g$ is forced by $(\tfrac12;\tfrac12^4)$ against $(1;1,0,0,0)$; $a=0$ by the two $l_5$ chiralities of $\lambda=(\tfrac32,\tfrac12,\tfrac12,\pm\tfrac12)$, $j=\tfrac12$; and $h=0$ by the $-$ chirality at the next grade.
   - A post-hoc scan of 17 further charge vectors agrees (§4).
5. **The bosonic toy fails outright.** Dropping all fermions, neither Theorem Z nor concentration holds (§5). The fermions are essential to both.
6. **The degree-3 class was vacuous.** It has no content up to doubled grade 36 (§2.5). The kill does not use it.

Step 3 of the brief (explicit maps) was not started, because no grading survived. The brief allows it only in that case.

## 1. The t-graded builder (`sk_t.py`) and its checks

`sk_t.py` copies the formula of `../sk_fast.py` (the same recurrences on `DomTable` dominant weights). Changes:
- a fermion-number axis is added;
- it builds $\widehat{\mathcal S}_k=\mathcal S_k/(1-q^{k-1})$ directly: $q^{e_k}\frac{1-q^k}{1-q}\prod_{j\ne k}\det_{8_v}(1-q^jg)^{-1}\Phi_k(t)$;
- each fermionic factor becomes $\det(1+t^{s}q^eg)$, and the even-$k$ ground states become $[8_v+t^{s_g}8_s]$;
- $k=1$ gives $Z_8$ from its product formula.

Charges $(s_c,s_h,s_g)$ (window, high, ground): plus $=(1,1,1)$ (the brief's grading), hole $=(-1,1,1)$, and post-hoc vectors `"a,b,g"`. Every built grade is checked against an independent scalar dimension recurrence.

`validate_t1.py` → `results/validate_t1.txt`:

| check | result |
|---|---|
| $t=1$: $(1-q^{k-1})\widehat{\mathcal S}_k$ equals `sk_fast` class by class, $k=2..8$, doubled grade $\le24$, both conventions | 350/350 grade tables |
| Theorem Z with the product-formula $Z_8$, all 193 signed classes, doubled grade $\le24$ | 4825/4825 |
| $t=-1$: plus = hole | 208/208 |

Tables: `results/shat_t_{plus,hole}_P30.json.gz` (all $k$ reaching doubled grade 30, i.e. $k\le29$), plus P36 and the post-hoc P26 tables. These are this folder's own builder outputs.

## 2. The pre-registered test (`conc_test.py`)

A grading $b$ ($b_1=0$) splits $R(\lambda,j)$ into subcomplexes of fixed $Q=F+b_k$. A differential $(k,F)\to(k-1,F')$ with $F'+b_{k-1}=F+b_k$ preserves this splitting. The brief's $(\delta,c_k)$ enter only through $b_k=\delta k+c_k$. Each $Q$-piece must have all its cohomology in $d_0$ at every doubled grade $p\le30$, checked with the rank inequalities of `complex/regge_complex.py` at fixed $d_0$. Output: `results/conc_test_P30.txt`; the P36 rerun, `results/conc_test_P36.txt`, gives identical numbers.

**Sanity.** Ungraded, every primary class is concentrated in $d_0$ at every grade (109 conditions; 139 at P36). The five singular-weight complexes are exact. This reproduces the Bott rule from independently built tables.

### 2.1 Parity is fixed by the class

A state with $n_v$ vector letters ($8_v$ bosons and ground states), $n_s$ $8_s$ and $n_c$ $8_c$ fermions lies in the conjugacy class $n_v v+n_s s+n_c c\in\mathbb Z_2^2$. Since $v=s+c$, this is $(n_v+n_s,\,n_v+n_c)$, so $n_s+n_c\bmod2$ is the sum of the two coordinates of the class:
- even for integral $\lambda$;
- odd for spinorial $\lambda$.

Checked on every table entry: 82 872/82 872 (`explain.py` (1)).

Consequently $Q\bmod2$ is constant on each sector, and:
- $\varepsilon\equiv+1$ gives the ungraded test, which passes;
- any other $\varepsilon$ isolates sectors and fails. The first-death histogram is exactly binary ($2^{11},2^{10},\dots$ at $p=7,9,\dots$), the signature of this triviality.

The review's "start with parity" step could not have discriminated.

### 2.2 Universal integer gradings

| family | plus | hole |
|---|---|---|
| (b0) brute force, $\lvert D_k\rvert\le30$ | 0 survivors; $p^*=8$ | 0 survivors; $p^*=8$ |
| (b1) 525 closed forms (linear, quadratic, window-filling) | all die: 504 at $p=7$, 21 at $p=9$ | same |

- **$p=7$:** the spinor $(\tfrac12;\tfrac12^4)$, $j=\tfrac32$. Its degree-1 state (a sector-2 $8_s$ ground state) must share a piece with its degree-0 state (a $Z_8$ high $8_s$ fermion). This forces $D_2=0$, and every closed form with $b_2\ne0$ dies here.
- **$p=9$:** the class $E^\pm=(\tfrac32,\tfrac12,\tfrac12,\pm\tfrac12)$, $j=\tfrac12$, $d_0=1$. The single sector-3 state must cancel against degree 1:
  - $E^+$ forces $b_3=b_2-2$ (plus);
  - $E^-$ forces $b_3=b_2$.
  - In the hole convention the gap is the same, 2.

  This uses single states only, so it holds for **unbounded** offsets.
- Brute-force range: 30 exceeds the summed fermion-number span of any two adjacent sectors at $p\le30$ (at most 29). The universal kill does not depend on the range.

### 2.3 Class-dependent gradings (secondary 1)

Here $b$ may depend on $(\lambda,j)$. This covers spectral-flow offsets such as $(k-1)\alpha l_2$ or $(k-1)\alpha j$. Each entry is $p^*$, the largest cutoff with a survivor; every class with content dies:

| class | A+ | A− | B | C | D+ | D− | E+ | E− | F+ | F− |
|---|---|---|---|---|---|---|---|---|---|---|
| plus | 16 | 14 | 15 | 11 | 22 | 20 | 10 | 12 | 22 | 22 |
| hole | 14 | 14 | 15 | 11 | 18 | 20 | 10 | 12 | 20 | 20 |

The deaths are numerical shortfalls, not isolated states (`explain.py` (3)). Two examples:
- A+ at $p=17$ with $b=(0,0,0,2)$: piece $(7,13,5)$ in degrees 0–2, so $H^0=-1$.
- D+ at $p=23$: piece $(25,37,9)$, $H^0=-3$.

So the obstruction is not a few stray states. In every fermion-number piece large enough to matter, the higher sectors carry more than the lower ones can absorb.

### 2.4 Euler-characteristic level (`chi_refine.py`)

Replace concentration by its consequence $(-1)^{d_0}\chi_Q\ge0$, or $\chi_Q=0$ at singular weights.
- The universal $p^*$ is again 8.
- The per-class $p^*$ values are **identical** to §2.3.
- The singular weights die at $p^*=10$–14.

So every death above is a sign failure of a $t$-graded Euler characteristic. No subtlety of rank inequalities is involved. Equivalently, for every $b$, the $t$-graded $H_j(\lambda;t)$ has a wrong-sign coefficient, and the $t$-refined Theorem Z is false.

### 2.5 The degree-3 class

$G^\pm=(\tfrac72,\tfrac72,\tfrac72,\pm\tfrac12)$, $j=\tfrac12$, has no nonzero Regge term up to doubled grade 36 (P36 rerun).
- Any degree-3 class needs $l_4>j+2$, so this is the smallest possible.
- Its weight needs bosons in at least three distinct modes, each to multiplicity about 3, which puts it far beyond feasible grades for this builder.
- The pre-registration should have checked for content. It did not, and the gap is recorded here. The kill does not rely on $G$.

## 3. The obstruction: no linear fermion charge works

Take $F=a\,n_c+h\,n_h+g\,n_g$ with universal integer offsets $b_k$. The fermion content of the relevant states (`charge_content.py` → `results/charge_content_P26.txt`), as degree: $(n_c,n_h,n_g)$:

| class, $p$ | deg 0 | deg 1 | deg 2 | forces |
|---|---|---|---|---|
| A±, 7 ($d_0=0$) | $(0,1,0)$ | $(0,0,1)$ | — | deg 1 must join deg 0: $b_2=h-g$ |
| C, 8 ($d_0=0$) | $(0,0,0)$ | $(0,0,0)$ | — | $b_2=0$, hence $h=g$ |
| E−, 9 ($d_0=1$) | — | $(0,0,1)$ | $(1,0,0)$ | deg 2 must join deg 1: $b_3+a=g$ |
| E+, 9 ($d_0=1$) | $(0,1,0)$ | $(0,1,0),(0,0,1)$ | $(3,0,0)$ | $b_3+3a\in\{h,g\}=\{g\}$, hence $a=0$ |
| E−, 11 ($d_0=1$) | $(0,3,0)$ | $3\times F{=}h$ | $3\times F{=}0$ | deg 0 at $Q=3h$ has no partner unless $h=0$ |

In words, each concentration requirement reads as follows:
- **$h=g$:** the $8_s$ ground state and the high $8_s$ modes must carry the same charge.
- **$a=0$:** the window may not be charged, because $\Lambda^3(8_c)$ and $8_c\otimes8_v$ land in the same degree-1 state for the two chiralities.
- **$h=0$:** the $Z_8$ state $\Lambda^3(8_s)$ at mode $\tfrac32$ (three high fermions) has no degree-1 partner of the same charge.

So $(a,h,g)=0$: **only the ungraded complex survives.** The argument uses only isolated-state conditions on table entries, so it holds for all integers $b_k$.

This is a statement about $\mathrm{SO}(8)'$-invariant fermion numbers. The likely reason it fails is spectral flow. Lemma Z1 identifies $\widehat{\mathcal S}_k(q^{k-1}x)$ with $Z_8(x)$ times a rational factor. Under that identification, the window $8_c$ fermions become $8_s$ modes with shifted $\mathrm{SO}(2)_x$ charge. So the charge conserved by spectral flow mixes fermion number with an $\mathrm{SO}(2)_x$ weight, which is not $\mathrm{SO}(8)'$-invariant.

## 4. Post-hoc charge scan (not pre-registered)

`explore.py` → `results/explore_P26.txt`, doubled grade $\le26$, for all $(a,b,g)\in\{-2..2\}\times\{0,1\}^2$ except $0$, plus and hole: 17 vectors.
- No universal survivor:
  - $b\ne g$: dies at $p=8$ (class C);
  - $a\ne0$ with $b=g$: dies at $p=9$ (E+);
  - $(0,1,1)$: dies at $p=11$ (piece $(2,4,3)$, $H^1=-1$).
- No class survives on its own in any of the 17 vectors. The per-class $p^*$ lies in 10–22.

The $a\ne0$ step of §3 (death by $p=9$) was predicted before this scan ran. The $h=g$ and $h=0$ steps were read off afterwards from `charge_content.py`. Every vector matches the completed argument.

## 5. Bosonic toy (`bos_toy.py`)

The $t^0$ part of the plus tables drops every fermion and keeps the ground state $8_v$ only.
- **Bosonic Theorem Z fails** for 30 of the 98 classes with $l_2>0$, and on the singlet line ($-1,-1,-1,-2,\dots$ against $-1,-1,-1,-1,\dots$).
- **Concentration fails** for 41 of 99 dominant pairs ($2l_2\le6$) and for 20 of 32 singular ones.

So there is no bosonic skeleton of the Regge complexes. The fermions are what make Theorem Z and the Bott rule work, and §3 shows they do so by mixing fermion numbers.

## 6. What this means, and what to do next

- **What is excluded.** Any $\mathrm{SO}(8)'$-equivariant, grade-preserving Regge differential that is homogeneous in a linear fermion charge, with any sector-dependent vacuum charge.
  - With universal offsets, the proof is §3.
  - With class-dependent offsets, the 19 conventions tested all die.
  - The three candidate maps of the review are all excluded as **homogeneous** pieces: window zero modes (they change $n_c$ by one), the mode-$k$ Regge oscillator (bosonic, so it preserves $F$), and jet truncation (it preserves $F$). All three have definite charge type.
- **What is not excluded.**
  1. A differential that is a sum of pieces of different fermion charge. A filtered $d=d_0+d_1+\cdots$ is not constrained by this test, because the associated graded need not be concentrated.
  2. A grading by a non-fermionic invariant, such as total oscillator number or boson number per mode.
  3. A grading that mixes $F$ with an $\mathrm{SO}(2)_x$ weight. This is natural under spectral flow, but it is not defined on $\mathrm{SO}(8)'$ isotypic components, so it needs a Levi-level complex.
- **Recommendation.**
  1. The cheapest next kill test reuses `sk_t.py` almost unchanged: add a fugacity for bosonic oscillator number (or for each mode), and repeat `conc_test.py`/`chi_refine.py`. A natural oscillator map changes boson number by one, and that has not been tested.
  2. If it also dies, the Regge differential route should be demoted. A natural complex would then have to be filtered (a spectral sequence) or Levi-level. Those are much less constrained, and correspondingly less of a kill test.
  3. The review's item 2 (Sato/affine Grassmannian with a 2-torus) needs a second fugacity in exactly the same way. §2.4 says the fermion-number torus alone will fail its GKM-type congruences too, since even $\chi_Q$ is not consistent.

## 7. Re-running

From `pole_sum/regge_diff/`:

| step | command | time |
|---|---|---|
| tables (plus, hole) | `../../bin/sage-run sk_t.py 30 30` | 3 min |
| validation | `../../bin/sage-run validate_t1.py 24 8 24` | 40 s |
| pre-registered test | `../../bin/sage-run conc_test.py 30 30` | 50 s |
| diagnostics (parity lemma, terms, deaths) | `../../bin/sage-run explain.py 30 30` | 1 min |
| Euler-characteristic level | `../../bin/sage-run chi_refine.py 30 30` | 1 min |
| bosonic toy | `../../bin/sage-run bos_toy.py 30 6` | seconds |
| P36 supplement | `../../bin/sage-run sk_t.py 36 36`, then `../../bin/sage-run conc_test.py 36 30` | ~20 min |
| post-hoc tables | `../../bin/sage-run sk_t.py 26 26 "$(cat results/explore_convs.txt)"` | ~25 min |
| post-hoc scan, charge content | `../../bin/sage-run explore.py 26 "$(cat results/explore_convs.txt)" 30`; `../../bin/sage-run charge_content.py 26 13` | 2 min |
