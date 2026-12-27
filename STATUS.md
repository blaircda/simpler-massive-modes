# STATUS

Goal: an all-orders existence/admissibility proof for the minimal cumulative Bars III.B scheme (hep-th/9503228). For every level $n$ we want a genuine (non-negative) SO(10) character $R^{10}_n$ with

$$R^{10}_n \downarrow_{SO(9)} = R^9_n := \sum_{i=1}^{n} r^9_i ,$$

where the physical IIA level-$n$ (one-sided) states are $r^9_n \otimes (44+84+128)$, and $n=1$ is the first massive level ($r^9_1=1$).

## Headline (updated 2026-12-24)

We have an explicit closed-form SO(10) virtual character $A_n$: the pole-sum uplift of Conjecture C, the cumulative Regge sum of truncated pole-sum heads ([`pole_sum/`](pole_sum/SUMMARY.md)).

- **Proved for every $n$:** $\mathrm{Res}^{SO(10)}_{SO(9)}A_n=R^9_n$, as virtual characters ([`pole_sum/PROOF_A_B.md`](pole_sum/PROOF_A_B.md) §4.6, with `PROOF_Z.md`).
- **Verified for $n\le80$:** $A_n\ge0$, so $A_n$ is a genuine uplift and **existence holds for every $n\le80$**, in closed form with no choices. The coefficients are integers by construction; only non-negativity is in question. The two tightest series are positive further out: the spinor to $n=160$, the singlet line to $n=130$.
- **Open:** $A_n\ge0$ for all $n$. The crux is the two Weyl-tight edge classes, the singlet line $(0;0)$ and the spinor $(\tfrac12;\tfrac12^4)$ (the tight \"spinor\" series is the chirality-merged class $(\tfrac12;\tfrac12^3,\pm\tfrac12)$; both chiralities are separately non-negative to $n=80$). Every proof attempt reduces to these two all-pole alternating sums.

**State of the proof search: paused (2026-12-02).** Every route with a cheap falsifier has been killed: termwise/involution arguments, the sign rule (S), honest sheaves on $\mathrm{Fl}(1,2;V)$, Regge differentials graded by SO(8)$'$-invariant charges (fermion, boson, occupation; $N_2$-gradings are *not* excluded by counting, correction 2026-12-04), a pure-spinor (AABN) module, and manifestly positive constructive modules over the SO(10) null cone. Witnesses and scopes are in [`pole_sum/SUMMARY.md`](pole_sum/SUMMARY.md) §4 and [`constructive/`](constructive/STATUS.md). Do not open a new route without an idea that handles the two edge classes a priori.

**Reopened in part (2026-12-22): [`kappa_module/`](kappa_module/STATUS.md).** Conjecture K: $A_n$ is the character of an explicit genuine Spin(10)-module, the $\kappa$-invariant functions on a Green–Schwarz arc space. It would give $A_n\ge0$ for every $n$. Verified for every class to $n=12$ and at the edge classes to $n=16$; proved only for $n\le3N+3$ and in sectors that do not contain the edge classes for $n\ge7$. The current formulation ([`kappa_module/BUNDLE.md`](kappa_module/BUNDLE.md)) does include them, but has no proof. It gives module = pole sum for every $n$ on the lines $n-1-\nu\le6$ (computer-assisted), and [`kappa_module/STRATA.md`](kappa_module/STRATA.md) gives a checked formula for the locus $x_1=0$. Two sessions found no uniform argument (independent review agrees), so by its stopping rule this route is **paused again (2026-12-24)**. Existence is still established only for $n\le80$.

## Proved, verified, open

| status | result | where |
|---|---|---|
| proved | restriction $\mathrm{Res}\,A_n=R^9_n$ for every $n$ | `pole_sum/PROOF_A_B.md` §4.6 |
| proved | Theorem A / Cor. A1: closed formula for every $r^9_n(N,\mu)$ (SO(9) pole expansion) | `pole_sum/PROOF_A_B.md` §2 |
| proved | Theorem Z: the Regge limit of $A$ is $Z_8$, at every class, singlet included | `pole_sum/PROOF_Z.md` |
| proved | the kernel of restriction is the principal ideal $(\delta)$, so existence is a class-level question and chirality is only a selection question | `uplift_structure/` S4 |
| proved | Regge monotonicity for spin $\ge(n-1)/3$; at all weights it follows from $W_d\ge0$, $d\ge8$ | `uplift_structure/` S18, S19 |
| proved | the cumulative *bosonic* spectrum is the coordinate ring of the arc space of the null cone (a genuine character) | `uplift_structure/` S6(ii); `constructive/` |
| proved | Corollary D: the untruncated pole sum is a $W(D_5)$-antisymmetric difference of $A$, every $N\ge0$ (also verified on all 375 864 F46 cases) | `pole_sum/positivity_proof/PROOF_POS.md` §7.2a |
| verified | $A_n\ge0$ for $n\le80$ (no negative class, singlet line $\ge0$) | `pole_sum/data_run/` (P80) |
| verified | $r^9_n$ closed form for $n\le70$, equal to the data and to GMSZ | `pole_sum/data_run/` |
| verified | $W_d\ge0$ for $8\le d\le39$ | `uplift_structure/` S19 |
| proved | physics context: 256 has no one-sided SO(10) lift; the level-matched closed-string target has no non-negative uplift (exact Farkas certificate at $n=2$), so Bars' scheme needs $N_L\ne N_R$ states; III.C follows from III.B | [`PHYSICS.md`](PHYSICS.md) |
| open | $A_n\ge0$ for all $n$ (equivalently, positivity at the two edge classes) | `pole_sum/SUMMARY.md` §1, §6 |

## Research directions

Each folder keeps its own detailed STATUS. Root entries stay short.

| folder | status | summary |
|---|---|---|
| [`pole_sum/`](pole_sum/SUMMARY.md) | **main line; proof search paused** | Conjecture C uplift $A_n$: restriction proved, positivity verified to $n=80$. `SUMMARY.md` is the reference; sub-studies are indexed in [`pole_sum/STATUS.md`](pole_sum/STATUS.md). |
| [`kappa_module/`](kappa_module/STATUS.md) | **paused** (opened 2026-12-22, paused 2026-12-24) | Conjecture K, $A_n=\mathrm{ch}\,\mathcal H_n$ with $\mathcal H_n$ genuine. Sector theorems (all AI-refereed) stopped after a direction review; then one vector bundle on the quadric per excess $n-1-\nu$: vanishing checked for excess $\le6$, no uniform proof; paused by its stopping rule. |
| [`paper_module/`](paper_module/README.md) | **draft** (2026-12-27) | Write-up of `kappa_module/`: the module, the range theorem $n\le3N+3$, Theorems P2, C, D, the bundle results ($n-1-\nu\le6$; $\mathrm{ch}\,\mathcal H_n=A_n$ for $n\le12$, computer-assisted), evidence, open problems. Refereed once by an AI agent and repaired; no false theorem found. Positivity for all $n$ is still open. |
| [`paper/`](paper/README.md) | draft, revised after referee review (2026-12-04) | Preprint of the partial result (virtual lift, restriction for all $n$, positivity to $n=80$). Referee verdict: ready after minor revision; R1–R6 addressed. Open: citations for Riemann's theta relation in the form used, Gelfand–Tsetlin and Huang–Pandžić; a priori CRT bounds for non-edge classes and for the tight series beyond $n=80$; archived version at release. Author line deliberately "TBD". |
| [`constructive/`](constructive/STATUS.md) | paused (2026-12-02) | Manifestly positive SO(10) modules over the null cone. The bosonic arc space works; every fermionic completion died, the best (χ-screen V5) at $n=8$ at the edge classes. |
| [`uplift_structure/`](uplift_structure/STATUS.md) | closed (feeds `pole_sum/`) | Regge induction $A_n=T(A_{n-1})+E_n$ and its structure (S4–S19): kernel of restriction, monotonicity theorems, Regge limits and residues, GMSZ comparison. Existence to $n=40$ by induction. |
| [`so10_uplift/`](so10_uplift/STATUS.md) | closed (data source) | Sage pipeline Fock → $r^9_n$ → SO(10) uplifts. Stored uplifts to $n=24$, $r^9_n$ to $n=40$. Uplift unique for $n\le6$, then non-unique. |
| [`bbms_lift/`](bbms_lift/STATUS.md) | closed | BBMS SO(10)×SO(2)$_\Delta$ graded lift. It exists at all levels (B5), but the window normal form is non-negative only for $n\le18$. |

## Open / next

1. **Positivity of $A_n$.** Paused lead: `kappa_module/BUNDLE.md` and `STRATA.md` (vanishing for all excesses; a proof of the strata formula). Other leads, none with a cheap falsifier: a Kostant cubic Dirac operator for $SO(8)'\times SO(2)\subset SO(10)$ (literature first); crystals (low prior); the analytic route, which gives a side theorem only. Details: `pole_sum/SUMMARY.md` §6.
2. **Half (a) fallback.** Prove $W_d\ge0$ for $d\ge8$ (`uplift_structure/` S19). Not sufficient for existence on its own: half (b), liftability, is also open.
3. **$\mathrm{PE}(q\cdot10)$ tower.** A pre-registered test to $n=40$ of wiser's second closed-form candidate ([`IDEAS_FROM_WISER_MASSIVE_MODES.md`](IDEAS_FROM_WISER_MASSIVE_MODES.md) §3.3). Low priority.
4. **Parked: unimodularity/Farkas route.** Needs a structural reason for the facets; see [`STATUS_HISTORY.md`](STATUS_HISTORY.md), "Open / next" item 4.

## Baseline pipeline (2026-09-30)

`baseline_SO8_to_SO10.py` (about 55 s) builds the SO(8) light-cone Fock space to level 10, divides out $8_v+8_s$, lifts greedily to SO(9), and checks the previously found $R^{10}_n$ ($n\le10$) in `baseline_hardcoded_level10_SO10.py`. That file is **baseline data**: derivation scripts must not import it.

## References

- History: [`STATUS_HISTORY.md`](STATUS_HISTORY.md) holds the full chronological root STATUS up to 2026-12-03, verbatim.
- Independent audit: [`AUDIT_0312.md`](AUDIT_0312.md) (2026-12-03). Follow-up (2026-12-04, [`audit_followup/`](audit_followup/proofs/STATUS.md)): all its new results re-derived and confirmed (Corollary D incl. $N=0$, the fpmatch block formula and the $Q^*$ GKM congruence now proved, V5 obstruction sharpened, Theorem B5's proof repaired); code, manifest and doc debts fixed ([`audit_followup/hygiene/STATUS.md`](audit_followup/hygiene/STATUS.md)). The Q*-filtered test ([`pole_sum/qstar_filter/`](pole_sum/qstar_filter/STATUS.md)) passes only a weak counting condition and is parked; its review found that the earlier torus_z1 kill of $N_2$-graded charges was a proxy kill (`pole_sum/SUMMARY.md` §4 item 6).
- Data catalogue: [`data/MANIFEST.md`](data/MANIFEST.md). Large tables (GMSZ, $\mathcal S_k$ to $n=80$) are in git-ignored `data/large/`.
- Literature: [`LITERATURE_SEARCH.md`](LITERATURE_SEARCH.md). Earlier efforts and traps: [`PREVIOUS_EFFORTS.md`](PREVIOUS_EFFORTS.md), [`IDEAS_FROM_WISER_MASSIVE_MODES.md`](IDEAS_FROM_WISER_MASSIVE_MODES.md), [`FABLE_ASSESSMENT_NOVEMBER.md`](FABLE_ASSESSMENT_NOVEMBER.md).

## Maintaining this file

- Edit the headline and the table when results change; otherwise add at most about 3 lines per direction.
- Dated logs, checks and re-run notes go in the folder's own STATUS, not here.
- Only the orchestrator chat edits this file.

## Minor code notes

- Assertion messages in `baseline_SO8_to_SO10.py` reference an undefined `i` (would raise NameError instead of the intended message if an assertion ever failed).
