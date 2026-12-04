# Mini-review of `pole_sum/torus_z1/` and `pole_sum/aabn/`

2026-12-02, independent side session, about an hour. Read: both folders' `STATUS.md`, `NOTE.md`, scripts and results; `review/REVIEW.md` §0, §3; `review_regge_diff/MINI_REVIEW.md`; root `STATUS.md` open items. All re-runs were done on copies in a scratch folder (path patches only), so nothing in either folder was touched and `levi_P30.pkl` stayed out of the repo.

## 1. torus_z1: the kill is sound

**Re-runs.**
- `levi_t.py 30` took 107 s.
- `conc_levi.py 30 30`, `explain.py 30 11`, `qstar_check.py 30` and `gkm_check.py` all match the stored `results/*.txt`. The only differences are timing lines.
- `validate.py 24` (402 s) passes, and its output matches the stored file: 5 482 entries with 0 mismatches, Theorem Z with 0 failures on 193 classes, and $E_1\ge0$.

**Hand check of the four decisive states.** I derived each $N_2$ label from the Levi decomposition $8_s=v4+v^{-1}\bar4$, $8_v=x+6+x^{-1}$, with $g=X_2+2$. In every case the degree-1 state is a single state in the $\widehat{\mathcal S}_2$ sector.
- *A+, $p=7$.* Degree 0 is a $Z_8$ high $8_s$ fermion. Degree 1 is the ground $8_s$, whose $x^{1/2}\cdot4$ piece is $v4$ with $g=3$. This forces $b_2=h-3a_2$.
- *C, $p=8$.* Degree 0 is $q\cdot8_v$ with $N_B=1$. Degree 1 is the ground $8_v$, whose $\mathfrak n$-highest piece is $x$ with $g=4$. This forces $b_2=\beta-4a_2$.
- *A−, $p=9$.* The degree-1 state is $8_c\subset8_v\otimes8_s$. Its pieces at $x^{1/2}\bar4$ are:
  - $x\otimes v^{-1}\bar4$, with $g=1$;
  - $6\otimes v4$, with $g=3$;
  - the Kostant correction $-x^{-1}6\otimes xv4$, with $g=3$.

  The two $g=3$ pieces cancel, which leaves $g=1$. This forces $b_2=h-a_2$.
- *A+, $p=11$.* Degree 1 is two bosons $\otimes\,v4$. This forces $b_2=h-2\beta-3a_2$.

At $d_0=0$, a lone degree-1 state must inject into a lone degree-0 state of the same charge, and this holds for any offsets. The four conditions then give $a_2=\beta-h$, then $a_2=0$, then $\beta=0$, then $h=0$. NOTE §4.2 is correct.

**A scope gain.** All four decisive states have Kostant degree $\ell=0$ (`C[l]={0:1}`). So adding any multiple of $\ell$ to the charge does not change the argument. A "charge on the BGG generators" (an $X$-twist of $\det_6(1-x^{-1}g)$) is therefore also dead, although the session listed it as not covered.

**Integrity: clean.**
- `levi_t.py` imports only `DomTable`.
- `validate.py` recomputes `sk_t` rather than reading stored tables.
- `conc_levi.py`, `explain.py` and `qstar_check.py` read only this folder's own pkl.
- `gkm_check.py` is standalone.
- Negative virtual pieces first appear at A−, $p=13$, which is after every death, so no death depends on them.
- No bypassed computation.

**Wording problems (minor).**
1. The STATUS line "regge_diff $p=7/9$ deaths are lifted by every $N_2$ charge" is a post-hoc split. The pre-registered combined question (A±, C, E± at $p\le9$) has the answer **no** for every charge except $n_h+N_B$, as the output's own column shows. Root STATUS should use the pre-registered answer.
2. The $Q^*$ refinement of Theorem Z was found post hoc. It is a verified identity, not a pre-registered pass.

## 2. torus_z1: scope and the $Q^*$ lemma

**Excluded.** Any Regge differential homogeneous in $h\,n_h+\beta N_B+a_2N_2+c\,\ell$, for any integer offsets. *(Correction 2026-12-04, `../qstar_filter/review/MINI_REVIEW.md` §3: this holds honestly only for $a_2=0$; for $a_2\ne0$ it was a $K_8$-proxy kill, and the homogeneous $Q^*$ and 12/49 charges pass the honest $E_1$ condition.)* This holds both on the $K_8$-projected terms and on the honest $E_1$ (Kostant) double complex.

**Not excluded.**
- *Separate charges for $x$, $6$ and $x^{-1}$ bosons, or for $v4$ and $v^{-1}\bar4$ high fermions.* Redoing A−, $p=9$ with $\beta_x\ne\beta_6$ and $a_2\ne0$ leaves a negative piece $-[g=3,\beta_x]$ in degree 1, so that combination dies. The four states do **not** exclude charges with $a_2=0$ and $\beta_x\ne\beta_6$. These charges are not $\mathfrak n$-homogeneous (the §1.2 mechanism) and no natural map attaches to them. Not worth a session.
- *Filtered/spectral-sequence maps and Dirac-type maps.* These are untouched and still have no cheap test.

**Is "Theorem Z refines by $Q^*$" real? Yes.**
- Evidence:
  - $Q^*$ is the unique survivor of 145 charges.
  - 36 of 36 pairs pass with $\delta=4$.
  - Refined Theorem Z holds on 59 of 59 conditions with $b_k=4(k-1)$, and the control $b_k=-4(k-1)$ fails all 59.
- The mechanism is one identity: reflecting a factor of $G_k$ cancels a factor of $H_{k'}$ if and only if $\tau_2=\tau_h^{-1}$.

**Is it cheaply provable? Yes.**
- Refined Lemma Z1 is a substitution identity, and the reflection step is algebraic.
- With $\sigma=1$ no new $x$-poles appear, so the contour argument of PROOF_Z §4–6 carries over unchanged.
- The class-level statement then follows because the $K_8$ projection is linear.

**Is it worth writing up? Only as a remark.**
- It does not bear on existence: $Q^*$ fails concentration on 85 of 109 conditions, and the refined heads have wrong-sign coefficients.
- Its only use is as a constraint: any affine or Sato GKM model must carry $Q^*$ as its second equivariant parameter, and such a model cannot supply positivity by itself.
- Record it in `PROOF_Z.md` as a remark with a proof sketch of at most half a page. Do not spend a session on it.

## 3. aabn: the kill is sound, but the test was decided trivially

**Re-runs.** `our_side.py 5`, `aabn_side`, `compare`, `lc_check` and `pl_aside` all reproduce the stored files byte for byte.
- Transcription checks: 0 of 284 dimension mismatches, field–antifield symmetry for $h\le5$, and the $N_{m,n}$ table agrees except for the $N_{4,4}$ typo in AABN.
- `our_side.py` checks the dimension of each $A_n$ against the light-cone count, and it reads no data.
- I did not re-run `transcribe_aabn.py`, because it needs the arXiv source.

**Twist list.** The 1400 combinations are $5\times2\times2\times2\times5\times7$. This matches the code and the pre-registration, and it covers the cumulative series ($V_1$), the per-level series ($V_2$) and both chiralities. It is adequate.

**The O1/O2 step.** $Z_h(\pm1)=0$ for $1\le h\le5$ is reproduced. The reason the NOTE gives is right only at $t=+1$:
- $Q$ is odd and has ghost number 1, so $\mathrm{str}\,t^J$ is invariant under passing to cohomology only at $t=1$. There, massive fields cancel antifields.
- At $t=-1$ the weight is $(-1)^{F+J}$, which commutes with $Q$. So $Z(q,-1)$ is not a cohomology invariant, and its vanishing is a property of the free-field character.

This is a wording issue; the result is unaffected. Its consequence is that O1 and O2 vanish identically at $h\ge1$ and could only match $A_n=0$. O3 and O4 are the inverse free factor, which is $\tau$-symmetric, and O5 is a negative virtual character. So the outcome was fixed before the matcher ran, which is fine for a cheap pre-registered test.

**Integrity issue (real).** `.gitignore:7` (`*.sage.py`) ignores four of the seven scripts: `aabn_side`, `compare`, `lc_check` and `pl_aside`. A plain `git add pole_sum/aabn` would commit results without the code that produced them. Before committing, rename them to `*_sage.py` (they are plain Python that imports `sage.all`) and update the re-run block in NOTE.

## 4. aabn: scope

**"No on-shell SO(10) information in AABN" is correct, for a sharper reason than the session gives.**
- AABN's SO(10) is Wick-rotated 10D Lorentz. Bars's SO(10) is the 11D massive little group.
- The two share the same SO(9), but the extra direction is time in one case and the M-theory circle in the other.
- The only SO(10)-equivariant, momentum-independent invariant of the pure-spinor complex is its $t=1$ supertrace, and that vanishes at massive levels. Anything non-zero needs the boost twist, which leaves SO(8)×SO(1,1) and is our input.
- So no mechanism linked the two sides; the comparison was a lottery ticket.

**Route 4 more broadly is not killed, but it loses its anchor.**
- The Cederwall–Palmkvist aside can be made sharp. A CP denominator $Z^{-1}=\prod_p(1-t^p)^{(-1)^{p+1}R_p}$ has
  $$\mathrm{PL}(Z)=\sum_p(-1)^{p+1}R_p\,t^p,$$
  which has a single sign in each degree when the $R_p$ are genuine representations.
- Our PL has mixed signs: $16-1$ at $q^2$, $45-\overline{16}$ at $q^3$, and again at $q^4$. The per-level series already has $10-1$ at $q^1$.
- So no CP-type superalgebra with $q$-degree equal to algebra degree realises $A$. Any realisation would need a bigrading, and nothing guides the choice.
- Complete-intersection super-arc spaces are already dead (S6–S7).
- Route 4 therefore has no candidate module, no data source and no cheap test. Mark it dormant, not merely "AABN form dead".
- I did not check CP's $16/\overline{16}$ label swap; it is irrelevant to the kill.

## 5. Relation to goals

Every route in REVIEW §3 that had a cheap, sharp kill test has now been killed: routes 1, 2 (torus form) and 4. Route 3 was only ever a side theorem. What is left:
- **Filtered/Dirac maps.** The only survivor that fits the Levi-alternating structure is a Kostant cubic Dirac operator for $SO(8)'\times SO(2)\subset SO(10)$ (Gross–Kostant–Ramond–Sternberg, Huang–Pandžić). It has no cheap kill test. Its first step would be reading the literature, not computing.
- **Crystals** (route 5). About an hour, with a low prior. Corollary D's monotonicities give constraints.
- **Analytic route.** A side theorem only, not existence.
- **Half (a) fallback** (root open item 2). $W_d\ge0$ is an SO(9) statement about the honest light-cone Fock space, and its bosonic analogue is proved (S6). It would be a real theorem, but it is only half of the Regge induction: half (b), liftability, is also open. So it does not give existence.

**Recommendation: pause the SO(10)-structure proof search as the main line.**
- Further side sessions on routes without a cheap falsifier are exactly the bloat pattern.
- The next step is one consolidation session, not research. Brief:

> Write `pole_sum/SUMMARY.md` (≤250 lines), the project's state as a mathematical document. Include:
> - Conjecture C and the reduction "existence ⇔ head positivity", with restriction proved at all levels;
> - Theorem Z and Corollary D, with proof pointers;
> - positivity verified to $n=80$, and the tight series;
> - a **no-go section**: the regge_diff, torus_z1 and aabn kills, each stated precisely with its single-state witness and its exact scope, including the $\ell$-twist gain and the CP sign obstruction above;
> - the open forms (Dirac, half (a)) with no promises.
>
> No new computation. Every claim cites a script and result already in the repo. The orchestrator then decides whether to stop or to open the Dirac literature search.

**Bloat.**
- Do not commit `levi_P30.pkl` (149 MB).
- Do not extend:
  - separate boson or high-fermion charges;
  - the $Q^*$ lemma beyond a remark;
  - AABN $t\to q^\alpha$ regradings;
  - CP bigradings.
- Fix the `.sage.py` ignore issue before committing `aabn/`.
