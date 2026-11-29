# Mini-review of `pole_sum/regge_diff/` (fermion-graded Regge kill test)

2026-11-29, independent side session, about 45 minutes. Read: `regge_diff/{STATUS,NOTE}.md`, all scripts, `results/`, and `review/REVIEW.md` §0, §3, §4, plus `PROOF_Z.md` Lemma Z1.

## 1. Is the kill sound? Yes, within its stated scope.

- **Re-runs match.**
  - `validate_t1.py 24 8 24` gives 350/350, 4825/4825 and 208/208, ALL PASS. That is identical to `results/validate_t1.txt`.
  - `conc_test.py 30 30` (46 s) agrees with `results/conc_test_P30.txt` on every line except the timing line.
- **The decisive deaths are single-state facts.** I checked them by hand against the `sk_t.py` formula and `results/charge_content_P26.txt`.
  - *Spinor A±, p=7, $d_0=0$.* Degree 0 is one $Z_8$ state: $q\cdot 8_s$ at mode $\tfrac52$, so $n_h=1$. Degree 1 is one $\widehat{\mathcal S}_2$ state at internal grade 0: the $8_s$ ground state, so $n_g=1$. Concentration in degree 0 needs $d:\deg1\to\deg0$ to be injective, so the two states share a $Q$-piece. That gives $b_2=h-g$, which is 0 in both conventions.
  - *$E^\pm=(\tfrac32,\tfrac12,\tfrac12,\pm\tfrac12)$, $j=\tfrac12$, p=9, $d_0=1$.* Degree 2 is top, so $H^2=0$ forces the single degree-2 state into a degree-1 state of the same $Q$.
    - $E^+$: the degree-2 state is $\Lambda^3 8_c$ (window fermions, $n_c=3$), and both degree-1 states have $F=1$. So $b_3-b_2=-2$.
    - $E^-$: the degree-2 state is $8_c\otimes 8_v$ ($n_c=1$), and the degree-1 state has $n_g=1$. So $b_3-b_2=0$.
    - In the hole convention the values are $+4$ and $+2$.

    The contradiction holds for any offsets. NOTE §2.2 is correct.
- **The ungraded sanity check is correct but narrower than worded.** "Reproduces the Bott rule" is too strong: the check covers only 109 conditions on 10 primary classes and 5 singular classes. The Bott rule was checked at 58 230 weights.
  - The tables are trustworthy for other reasons. At $t=1$ they match a recomputed `sk_fast` (with the $l_5$ sign merged). The signed split is pinned by Theorem Z on all 193 signed classes.
  - The placement of $t$ is checked only weakly (plus = hole at $t=-1$, and dimensions summed over $f$). The hand check above covers it for the states that decide the kill.
- **Integrity: clean.**
  - `sk_t.py` imports only the `DomTable` primitive. `validate_t1.py` recomputes `sk_fast` rather than loading stored tables. Every other script reads only this folder's own builder output. No baseline or uplift data is read.
  - Dead code: there is one unused assignment (`cd, w = None, None` in secondary 1). `CAP` affects only survivor counts, which are 0 anyway. No claimed computation is bypassed.
  - The class G deviation (no content up to doubled grade 36) is disclosed honestly. The timing of the pre-registration cannot be verified from file mtimes, because STATUS.md was edited at 19:58.

## 2. How broad is the kill?

**What it excludes.** Any SO(8)′-equivariant, grade-preserving differential on the $\widehat{\mathcal S}_k$ that is *homogeneous* in an SO(8)′-invariant linear fermion charge $a\,n_c+h\,n_h+g\,n_g$, with arbitrary sector offsets $b_k$.
- This covers any fixed fermion shift $\delta$. In particular it covers supercharge-type maps $\psi\alpha$ with definite $\Delta F=\pm1$, the mode-$k$ oscillator, jet truncation, and window zero modes taken as single pieces.
- With universal offsets, this is a proof from table entries (NOTE §3; I verified the $h=g$ and $a=0$ steps).
- Class-dependent offsets also die, but only in the 19 conventions tested, not as a proof.

**What it leaves open.**
1. *Filtered or spectral-sequence differentials* $d=d_0+d_1+\cdots$. Concentration of the associated graded is not required. Even the $\chi_Q$ argument of §2.4 fails to apply, because $d_r$ shifts $Q$, so the per-$Q$ Euler characteristic is not invariant from page to page. NOTE says this correctly.
2. *Odd maps of mixed fermion charge*: Dirac or Clifford type, built from $\psi+\psi^\dagger$, such as a Kostant cubic Dirac operator for $\mathrm{SO}(8)'\times\mathrm{SO}(2)\subset\mathrm{SO}(10)$. These are constrained only by parity, which is vacuous here. NOTE does not name this class. It is the most natural survivor, given REVIEW's Levi/Kostant diagnosis, but it has no cheap test.
3. *Levi-level complexes.* Lemma Z1 turns the window $8_c$ into $\mathrm{SO}(6)\times\mathrm{SO}(2)_v$-charged modes. The charge that spectral flow conserves is therefore not SO(8)′-invariant, and a test needs torus-level tables rather than SO(8)′-isotypic ones.
4. *Complexes on modified terms*, for example on the $W_k$ of Lemma Z1 ($T_k=-Z_8W_k$) in their annuli, or total complexes that replace each $\widehat{\mathcal S}_k$. These are untouched.

**Parity is genuinely vacuous.** $n_s+n_c\equiv$ the sum of the class's $\mathbb Z_2^2$ coordinates, a two-line lemma confirmed on 82 872 table entries. That makes parity sector-constant within a class. The vacuity was predictable a priori; it was a flaw in REVIEW's brief, not in this session.

**The $t$-refined Theorem Z failure is meaningful but not independent.** It is the same fact as the main kill, seen at Euler-characteristic level. Its real content is that Theorem Z's cancellation is not local in fermion number, so no F-homogeneous mechanism, whether exact complex or GKM with a fermion-number torus, can prove it. That is consistent with Lemma Z1 mixing fermion number and SO(2) charge.

## 3. Relation to goals

**Boson-number and occupation extension: not worth a session (diminishing returns).**
- **Pure boson number is already dead, by hand.** At A+, p=7, both states have $N_B=0$, so $b_2=0$. At C$=(1;1,0,0,0)$, p=8, degree 0 is $q\cdot 8_v$ at mode 3 ($N_B=1$) and degree 1 is the $\widehat{\mathcal S}_2$ ground state $8_v$ ($N_B=0$), so $b_2=1$. This holds for any offsets.
- **Per-mode occupation gradings are dead too.** Homogeneity in each $n_j$ implies homogeneity in $N_B$.
- **What survives is only mixed charges** $a n_c+h n_h+g n_g+\beta N_B$ with $h=g+\beta$, e.g. $N_B+n_h$. These have no natural map attached to them.
- **There is also a convention ambiguity.** $(1-q^k)/(1-q)$ in $\widehat{\mathcal S}_k$ is not a Fock factor, so $N_B$ is not canonical.
- At most, the idle `regge_diff` session could close the $(a,h,g,\beta)$ family by table entries in under an hour, if the orchestrator wants the loop closed. It does not bear on existence.

**REVIEW §3 ranking: it changes.**
- Route 1 in its SO(8)′-invariant form is dead. Its open forms (items 2.1–2.4 above) lose the cheap, sharp kill test that justified ranking it first.
- Its only cheaply testable remnant is the Levi-level one (2.3). That is the same computation as route 2's kill test with the *correct* second torus, the spectral-flow SO(2) charge of Lemma Z1, rather than fermion number (which §2.4 already rules out).
- Proposed order:
  1. Merge routes 1 and 2 into one torus-level test.
  2. Route 4's cheap AABN/pure-spinor character comparison at $n\le5$, which is independent and about an hour.
  3. Crystal probes.
  4. Analytic route, as a side theorem only.

**Next step.** One session, pre-registered.
- Build $\widehat{\mathcal S}_k$, or $W_k$ via Lemma Z1, refined by the $\mathrm{SO}(6)\times\mathrm{SO}(2)_v$ weight and fermion number.
- Identify the charge that Lemma Z1's substitution conserves.
- Test per-piece concentration of $R(\lambda,j)$, and the GKM congruences between adjacent sectors, under that charge.
- Kill criterion as in `regge_diff`: single-state contradictions at doubled grade $\le30$.

**Bloat.**
- `results/*.json.gz` is 2.7 MB of regenerable tables, including 1.7 MB of post-hoc P26 tables and 0.8 MB of P36 tables. The repo commits `.json.gz` only under `data/sk_tables/`. Commit the scripts and the `.txt`/`.log` outputs only.
- The P36 rerun (about 20 min, identical numbers) and the 17-vector `explore.py` scan (superseded by the §3 proof) should not be extended.
- `bos_toy.py` is done and cheap. Its result, that fermions are essential, is expected and needs no follow-up.
- STATUS.md (104 lines) largely duplicates NOTE §0. For a kill, a 20-line STATUS would do.
- NOTE §3's spectral-flow explanation and §6.3's GKM remark are reasonable but unverified, and should be labelled as such in root STATUS.

## Verdict

1. **Sound.** Both re-runs match bit for bit; the decisive p=7 and p=9 deaths are single-state facts, verified by hand; there is no circular seeding or dead code.
2. **Scope.** The kill excludes every SO(8)′-invariant F-homogeneous Regge differential, and, by the hand check here, pure boson-number and per-mode occupation gradings too.
3. **Open.** Filtered/spectral-sequence differentials, Dirac/Clifford-type odd maps of mixed charge, Levi-level (Lemma Z1 torus) complexes, and complexes on modified terms ($W_k$).
4. **Do not** spend a session on the boson/occupation extension; demote route 1 as stated in REVIEW and do not commit the 2.7 MB of `.json.gz`.
5. **Next:** one pre-registered torus-level session merging routes 1 and 2: refine by the Lemma Z1 spectral-flow charge, then test concentration and GKM. Run the cheap route-4 AABN comparison alongside it.
