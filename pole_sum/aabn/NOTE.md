# AABN pure-spinor characters vs the Conjecture-C uplift: kill test

2026-12-02. Side session; route 4 of [`../review/REVIEW.md`](../review/REVIEW.md). The twists were pre-registered in [`STATUS.md`](STATUS.md) before any comparison was run.

**Outcome: KILL.** None of the 1400 pre-registered combinations matches our $A_n$ at any massive level, let alone at both levels 2 and 3. The cause is structural, not numerical:
- Every SO(10)-covariant specialisation of the AABN partition function is either trivial or a pure free-field factor.
- The massive information in AABN lives only in the $t$-grading. AABN extract it with a boost twist, which breaks SO(10) to SO(8)×SO(1,1), and that output carries the same information as our input $r^9_n$.

## 1. Sources

- **AABN**: Aisaka, Arroyo, Berkovits, Nekrasov, *Pure spinor partition function and the massive superstring spectrum*, [arXiv:0806.0584](https://arxiv.org/abs/0806.0584), [INSPIRE 787223](https://inspirehep.net/literature/787223). The tables are in App. B.2, "Spin partition functions": the numerators $P_h(t,\vec\sigma)$ for levels $h=0..5$. They were parsed programmatically from the arXiv LaTeX source (`transcribe_aabn.py`, output `aabn_tables.json`, 284 terms). App. B.1 (the $N_{m,n}$ table) and §6 (the light-cone derivation) were used as checks.
- **Cederwall–Palmkvist**, *Superalgebras, constraints and partition functions*, [arXiv:1503.06215](https://arxiv.org/abs/1503.06215), [INSPIRE 1355238](https://inspirehep.net/literature/1355238), §6.2.
  - Their Borcherds superalgebra encodes only the zero-mode ring $Z_\lambda(t)$, i.e. AABN level 0, through $Z_\lambda^{-1}=\prod_p(1-t^p)^{(-1)^{p+1}R_p}$.
  - The generators are $R_1..R_6=16,\,10,\,\overline{16},\,45,\,\overline{144},\,320+\overline{126}+10$.
  - Note: CP's displayed $Z_\lambda$ swaps the 16/$\overline{16}$ labels at $t^3,t^5$ relative to AABN and to their own $R_3$. AABN's assignment is the correct one (the syzygy at $t^3$ is $\overline{16}$).

## 2. AABN conventions (pinned)

- **Covariant, not light-cone.** The characters are Wick-rotated 10D Lorentz SO(10) characters of the off-shell $(\lambda,\omega)$ sector alone, at Virasoro level $h$. The $x$ zero modes are dropped.
- **Grading.** $t$ is the charge of $J=-\omega\lambda-p\theta$. $(-1)^F$ is included.
- **$b$-ghost states.** The "missing" third-cohomology states (Čech/Dolbeault, related to the $b$ ghost, operator $b_3$) are included. They are the negative-$t$ terms from $h=2$ on.
- **Chirality.** $16=(00001)$ is the pure-spinor representation: weights $\tfrac12(\pm1,\dots)$ with an even number of minus signs.
- **Full string.** $Z_h(t)=[q^h]\,P(q,t)\prod_{n\ge1}\Lambda_{-q^nt}(16)\,\Lambda_{-q^n/t}(\overline{16})\,\mathrm{Sym}_{q^n}(10)$. The $\theta$ zero modes cancel $(1-t)^{-16}$.
- **Light cone (§6.2).** It appears only after the twist $\tilde J=J+N^{+-}_{\omega\lambda}+N^{+-}_{p\theta}+2N^{+-}_{x'}$, with $\mu_1$ the boost weight. The result is $\tilde Z_h=(-\tilde t^2+\tilde t^6)Z_{\rm lc,h}$ (fields and antifields), with $Z_{\rm lc}=(8_v-8_s)\prod(1-q^n)^{8_c}/(1-q^n)^{8_v}$ in our SO(8) labels.
- **Level shift.** AABN level $h$ is our $n$: $h=1$ is the first massive level, where $A_1=1$. AABN contains **no SO(9) packaging at all**. Its only on-shell statement is the SO(8) light-cone one.

**Checks of the transcription and of the assembly of $Z_h(t)$** (`aabn_side_sage.py`, `lc_check_sage.py`):
- 0 of 284 dimensions disagree with the Weyl formula.
- Field–antifield symmetry $P_h(t)=-t^8\,\tau P_h(1/t)$ holds for every $h\le5$.
- $\dim P_h(t)/(1-t)^{16}$ reproduces AABN's $N_{m,n}$ table except at one entry. **AABN typo:** $N_{4,4}$ is printed as 1173525227; their own $P_4$ gives 117352522.
- **AABN's light-cone claim is reproduced exactly for every $h\le5$.** After the twist only $\tilde t^2$ and $\tilde t^6$ survive, and they equal $\mp Z_{\rm lc,h}$ weight by weight.

## 3. Our side

`our_side.py` computes $A_n$ for $n\le5$ (orthogonal coordinates, $l_5$ signed, chiralities `scs`). It uses the head formula through `../sk_fast.py` and the Regge sum $A_n=\sum_mE_{n-m}(N-m;\lambda)$. It reads no data and no baseline. As an independent check, $\dim A_n=\dim R^9_n=1,10,70,399,1965$ from the light-cone count.

- $A_1=1$, $A_2=10$, $A_3=54+16$, $A_4=45+144+210'$, $A_5=1+120+144+320+720+660$.
- The spinors have weight $(\ldots,+\tfrac12)$, which is AABN's 16 if the orthogonal frames are identified. That identification is only fixed up to $\tau$, so $\tau$ was in the twist list.

## 4. Results (`compare_sage.py` → `results_compare.txt`)

1. **$Z_h(\pm1)=0$ for $1\le h\le5$**, and $Z_0(\pm1)=P_0(\pm1)=\mp\delta$.
   - This is expected. $Z(q,\pm1)$ is the Euler characteristic of the $Q$-cohomology, and fields ($\tilde t^2$) cancel antifields ($\tilde t^6$). At massive levels the content is $\tau$-invariant, so the cancellation is complete.
   - So O1 and O2 are trivial.
2. **O3 and O4 contain no pure-spinor information.** By item 1, $P(q,1)/P_0(1)=1/\mathrm{Free}(q,1)=\prod_n\Lambda_{-q^n}(10)\,\mathrm{Sym}_{q^n}(16+\overline{16})$. The dimensions are 1, 22, 275, 2530, 18975, 122430. O4 is the same at $t=-1$.
   - Both are $\tau$-symmetric, while $A_n$ is chiral.
3. **O5** ($[t^2]Z_h$) is a negative virtual character: dimensions $-10,-240,-2912,\dots$.
4. **Matcher.** 1400 combinations (5 O × 2 V × τ × ± × 5 shifts × 7 factors). None agrees at both $h=2$ and $h=3$. **None agrees at any $h\ge1$.** The only agreements are $h=0$ coincidences of O1/O2 ($=1$) with $A_1=1$ at shift $s=1$.
   - The diagnostic ratios $O/G$ are not any listed factor. Their first terms are $1-10q$ (O1, O2) and $1+(16+\overline{16}-20)q$ (O3).

**Aside** (`pl_aside_sage.py`):
- $\mathrm{PL}\big(\sum A_nq^{n-1}\big)=10q+(16-1)q^2+(45-\overline{16})q^3+\big(1+16-2\cdot10-(00002)+(10001)\big)q^4$. This reproduces S7's pattern and extends it by one order.
- The representations 16, 10, $\overline{16}$, 45 also occur among CP's $R_1..R_4$, but at gradings 2, 1, 3, 3 instead of 1, 2, 3, 4. No linear regrading maps one onto the other, and our series has extra singlets, a second 10 and a 126 at $q^4$ that CP's $R_5=\overline{144}$ does not have.
- So the CP superalgebra of the 10D pure spinor is not the algebra behind $A$.

## 5. Reading

- **Why it dies.**
  - AABN's SO(10) is spacetime Lorentz acting on off-shell states.
  - On shell at fixed mass only SO(9) survives, and AABN only ever reduce to SO(8).
  - The SO(10)-covariant invariants that survive taking cohomology ($t=\pm1$) vanish at massive levels.
  - So the pure-spinor partition function carries no information that distinguishes or realises an SO(10) uplift of $R^9_n$. Its twisted output is the light-cone Fock space, which is already our input.
- **Not tested.** Twists outside the list, for example $t\to q^\alpha$ regradings. These are not computable to level 5 from AABN's data anyway: a $q^m$ coefficient needs levels $h\lesssim (m+2\alpha)/(1-\alpha)$.
- **Recommendation.** Demote route 4 in its AABN form. If a βγ/pure-spinor module is still wanted, it must be an *on-shell, fixed-mass* construction (an SO(9)-covariant module whose SO(10) extension is the point). AABN give no handle on that.
- **Next step.** Keep the torus-level Lemma Z1 test (`../torus_z1/`) as the main line of the SO(10)-structure search.

## Re-run (from `pole_sum/aabn/`; total about 1 min)

```bash
python3 -I transcribe_aabn.py /path/to/0806.0584/draft.ship.tex > aabn_tables.json
```
```bash
python3 our_side.py 5 > results_A.json
```
```bash
../../bin/sage-run aabn_side_sage.py
```
```bash
../../bin/sage-run lc_check_sage.py 5 | tee results_lc_check.txt
```
```bash
../../bin/sage-run compare_sage.py
```
```bash
../../bin/sage-run pl_aside_sage.py | tee results_pl_aside.txt
```
The arXiv source is the gzipped `https://arxiv.org/e-print/0806.0584`. It is not stored here; `aabn_tables.json` is the transcription.
