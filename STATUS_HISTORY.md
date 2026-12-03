# STATUS history (frozen 2026-12-03)

This is the root `STATUS.md` exactly as it stood on 2026-12-03, before it was restructured into a short dashboard. It is kept verbatim as the chronological record. New detail goes into the folder STATUS files, not here.

---

## (former root STATUS.md)

Goal: all-orders existence/admissibility proof for the minimal cumulative Bars III.B scheme (hep-th/9503228): for every level $n$ there is a genuine (non-negative) SO(10) character $R^{10}_n$ with

$$R^{10}_n \downarrow_{SO(9)} = R^9_n := \sum_{i=1}^{n} r^9_i ,$$

where the physical IIA level-$n$ (one-sided) states are $r^9_n \otimes (44+84+128)$.

## Established (as of 2026-09-30)

Pipeline `baseline_SO8_to_SO10.py` (runtime ~55 s, passes):

1. `baseline_SO8_construct.py`: SO(8) light-cone Fock space $F_n$ through level 10, then division by the SUSY factor $8_v+8_s$ to get $r^8_n$ (exact reconstruction asserted).
2. `baseline_SO8_to_SO9.py`: greedy SO(8)→SO(9) lift $r^8_n \to r^9_n$ (branching asserted equal).
3. `baseline_hardcoded_level10_SO10.py`: previously found $R^{10}_n$, $n=1..10$ (**baseline data**; derivation scripts must not import it). Verified: $R^{10}_n\downarrow B_4 = R^9_n$ for $n\le 10$.

## Research directions

- [`so10_uplift/`](so10_uplift/STATUS.md): independent Sage-based pipeline Fock → $r^9_n$ → SO(10) uplifts, with stored uplifts through level 24 ($r^9_n$ derived to $n=40$; existence to $n=40$ is in `uplift_structure/` S12). This is the hard computational evidence. Stored data: `so10_uplift/data/{r9,R10,R10_all_uplifts}.json`; loader `so10_uplift/repdata.py`.
  - A non-negative uplift exists for all $n\le24$ (extended to $n\le40$ by the Regge induction, `uplift_structure/` S12).
  - The uplift is unique for $n\le6$, then has rapidly growing multiplicity (6 722 076 at $n=11$).
  - The baseline $R^{10}_n$ ($n\le10$) is the unique "max-height" uplift. That uplift stays unique through $n=11$ but not from $n=12$; the stored canonical choice adds a lex tie-break.
- [`uplift_structure/`](uplift_structure/STATUS.md): exploratory analysis of that output (reads it, never modifies it).
  - The SO(10) irrep count is uplift-invariant; the $(l_2,l_4)$ fibre sizes are fixed by $R^9_n$.
  - Fibres are coupled, but restriction is injective within each fibre.
  - The canonical uplift maximises $\sum c\,l_1$.
  - The uplift kernel is generated over $\mathbb Z$ by Euler-class moves $e\otimes V_\nu$ (halved when $l_5(\nu)=0$, checked $n\le16$), with $e=\sum(-1)^k\Lambda^k(10)$.
  - **Proved at all levels (S4):** the kernel of restriction is the principal ideal $(\delta)$, with $\delta=S^+-S^-$ and $e=-\delta^2$. On conjugation classes this gives exactly the halved Euler moves above. So existence is a class-level question, and chirality is purely a selection question.
  - **Regge induction (S5, main line from 2026-10-11).** $A_n=T(A_{n-1})+E_n$, with $T:\lambda\mapsto\lambda+e_1$ and $E_n\ge0$ the new trajectory heads. It runs to $n=24$ for every tested rule, and continues from *every* enumerated uplift ($n\le11$). Conjecture: one step always works, which would prove existence at all $n$ by induction. Stress tests found no counterexample: the induction runs to $n=32$ (to $n=40$ with the new data, under both rules; S12), and half (a) is certified for every uplift at $n\le24$. Step 2 (S5) proves a universal certificate lemma that reduces half (a) to an SO(9)-only inequality (a*); (a*) fails only at a few weights near the origin. There is a heuristic warning that the every-uplift form may fail at very large $n$, so the target is the existential induction (max-height rule). **S6:** half (a) of the induction is *proved* to follow from per-level Regge monotonicity, for any rule. Monotonicity is proved for the bosonic analogue: the cumulative bosonic spectrum is the coordinate ring of the arc space of the SO(9) null cone, a domain (via Mustaţă). The superstring needs a fermionic (super arc space) extension, since the naive factorisation through the bosonic algebra fails. **S7–S8:**
    - Natural super-null-cone arc-space models are ruled out at degree 2.
    - The trajectory heads are unique through $n=8$. They multiply ($E_5\supseteq\Lambda^216$, $E_6\supseteq16\otimes45$, $E_7\supseteq\mathrm{Sym}^245-1$), but form no finite algebra.
    - Two **secondary Regge directions** pass a null test: $T_2$ (spin $+e_1$, level $+2$) and $T_w$ (spin $+e_1+e_2$, level $+3$). Each forced induction runs to $n=32$ for every rule.
    - But $T_2$ and $T_w$ do not act freely together (strict obstruction at $n=9$), and a level-3 $e_1$ direction fails at $n=7$. So the naive two-vector-oscillator (Howe-dual) model is ruled out.
    - **S9, comparison with GMSZ (2609.04107):**
      - Our data reproduce their worked example, their support rule (all $7\le n\le32$) and their three shift relations, with zero violations.
      - Their shift relations are the stable-range equalities of monotone sequences that hold at *all* depths on our data. The monotone moves are "column moves" at triangular costs: $(\omega_1,+1)$ [S6], $(\omega_2,+3)$, $(\omega_3,+6)$, and a 4-form at $+10$.
      - $(\omega_2,+3)$ is the SO(9) shadow of $T_w$.
      - The vacuum exemption of $T_2$ is exactly their gap $[n-2,0,0,0]$.
      - The SO(10) heads sit just outside their $\ell$-stable range, at its edge.
      - Lead: Howe-duality "deep spectrum" constructions (Markou–Skvortsov; Basile–Markou) as a mechanism for proving the monotonicities.
    - **S10, Basile–Markou (2405.18467) read and checked:**
      - Their principal embedding (lowest level and multiplicity; R multiplicity $2^{K-1}$) holds for all 2 798 irreps first appearing in the full spectrum for $n\le32$. This includes $K=3,4$, beyond their own check.
      - Super-representations have a principal-embedding analogue: at GMSZ's first level, the multiplicity depends only on $(r,s)$.
      - But the paper gives no injective map for half (a). It is RNS, with no osp description of dividing out $44+84+128$, and multiplying by column minors does not preserve the constraints on dressed states.
    - **S11, half (b)** (liftability of $\rho_n$; **corrected**: the $l_5$-extremal structure holds only for $n\le33$, see S12):
      - Local greedy lifts fail.
      - Lifts can always be taken with $l_5$ extremal ($\{0\text{ or }\tfrac12,l_4\}$). This is a property of the data, not of lifting in general.
      - An extremal lift is then an exact level-by-level recursion in $\mu_4$. At each level the tops are unique (finite differences); the only choice is which tops are degenerate.
      - Choosing them by a small per-level ILP with no lookahead succeeds for the max-height induction ($n\le32$), and for the cumulative $R^9_n$ directly ($n\le24$).
      - Above the bottom level only forced choices occur. All real repairs sit at the bottom transition, next to the symmetric tensors $[k,0,0,0,0]$ and the spinors $[k,0,0,0,1]$, i.e. next to the leading trajectory, as in half (a).
      - For the cumulative $R^9_n$ ($n\le24$) the only repairs are at the symmetric tensors $[k,0,0,0,0]$. Existence then reduces (empirically) to explicit finite-difference inequalities on $R^9_n$, with no Regge induction.
      - **Correction (S12, data to $n=40$).** From $n=34$ no $l_5$-extremal lift of $\rho_n$ exists. Lifts need classes $(l_1,l_2,2,2,1)$, so the repairs climb to the next level. The pattern held for $n\le33$ and then changed.
    - **S12, the cumulative route and existence to $n=40$:**
      - Lifting $R^9_n$ directly (all-full lift $\Delta^4R$ plus bottom repairs) works for $n\le33$, with stable-range minimum slack and singlet-sized chain margins.
      - It breaks at $n=34$: the singlet node is drained, then forced coverage fails at column $(5,1,1)$.
      - With new data `r9_to40.json`, **the Regge induction runs to $n=40$ under both rules**, so non-negative uplifts exist for all $n\le40$.
    - **S13, repair levels of half (b):**
      - Onsets $n_1=6$, $n_2=34$ (31 under the min-height rule). No level 3 is needed by $n=44$, and repairs never skip more than one bottom level.
      - A repair level $c+1$ becomes necessary when a bottom column $(k,c,c)$ has more deficit than its same-column capacity. This is local; aggregate capacity is not the trigger.
      - At fixed weights the all-full lift is asymptotically positive ($D_4(\dim)\ge70$). So the repairs are pre-asymptotic, in a transition region between the stable range and fixed weights.
      - Level 3 extrapolates to $n\sim100$. A proof needs uniform asymptotics in that region plus the exact stable range.
    - **S14, the transition region:**
      - At $n\le44$ the multiplicities fall roughly exponentially in spin; there is no dimension-proportional regime yet.
      - The negative all-full coefficients fill the bulk of each column family, up to a fixed distance below the top.
      - The level-2 band is $k\in[4,n-30]$, in the family $(1,1)$ only.
      - So the region is the whole Regge-scaling middle, between fixed edges. A proof needs uniform asymptotics there, where GMSZ-type cost and shift structure is the natural tool.
    - **S15, the Regge limit in closed form** (`regge_limit.py` reads no data; `regge_scaling.py` checks it against the data to $n=44$):
      - In GMSZ's cost coordinates ($D=n-x_1$, depth $w=D-{\rm cost}_7(\mu)$), the large-spin limit of $r^9_n$ is a positive SO(7) Fock space. It is derived from the light cone; the 256 cancels exactly. It has bosons $1+7$ at levels $\ge2$ and spinor fermions $8$ at levels $\ge\tfrac32$.
      - The data never exceed it, and equal it exactly whenever $\ell\ge w$ (321 101 comparisons, zero exceptions). GMSZ's support costs $c(r,s)$ and their gap are its lowest energies.
      - It reproduces all of S14's offsets and the band's upper edge $n-30$ as $n$-independent quantities. It predicts a second level-2 family $(2,1)$ for $D\ge50$, and no forced level 3 near the top up to $D=60$.
      - The model is the restriction of the SO(8) Fock space ($8_v$ bosons, $8_s$ fermions), so in the Regge limit the uplift exists in closed form. At finite $n$ those classes overshoot in the ramp $\ell<w$. What remains of half (b) is when each class is created, which the ramp governs (corrected 2026-10-13: the first version said the uplift near the top was settled).
    - **S16, the ramp** (`q_spin.py`, `q_top_end.py` read no data; `q_spin_check.py`):
      - The ramp is the cumulative count of Regge trajectories by starting spin. Their starts are the coefficients of one generating function $Q(q,y)$ (y grades spin), built exactly from the light cone. Its sum over spin is S15's Fock space.
      - $Q$ is computed to depth 22. It reproduces all 1.2 million multiplicities and 1.1 million starts in the data ($n\le40$) with zero exceptions.
      - Because $Q$ covers every level, it **proves Regge monotonicity (half (a)'s input) at every weight within 22 of the top, for every $n$**. It also proves GMSZ's shift-relation saturation (last start at $\ell=w$ or $w-1$) there.
      - The upper half of every ramp (spin $\ge(D-1)/2$) is a second closed form, the residue at the $\alpha^+_{-2}$ pole (S8's $T_2$ shift). It is non-negative to $g\le23$; a positive formula for it is open.
      - Half (a) at all orders is now positivity of one explicit function. A multi-Regge expansion (one residue per $\alpha^+_{-k}$) is the next test.
    - **S17, the Regge directions** (`q_multi_regge.py`, reads no data):
      - The stable total along each Regge direction $T_k$ (spin $+1$, level $+k$, the oscillator $\alpha^+_{-k}$) is a residue $R_k$. Each has an explicit positive Fock-space formula, derived by S15's mechanism and checked for $k\le5$. $R_2$ supplies the positive formula S16 left open.
      - At $D\le22$, for every level, the starts are $T_2$-monotone except on the vacuum line (GMSZ's gap; S8's exemption). $T_3$-monotonicity fails (389 negatives), as S8 found for the SO(10) heads.
      - Successive residues give the starts exactly in successive spin bands: $\hat Q$ for $2N-D\ge-1$, and $\hat Q$ minus a sum of $\hat O$ for $3N-D\ge-2$. With a degree bound, Regge monotonicity on the upper half of every ramp follows at all orders. The lower part needs a reason for $T_2$-monotonicity.
    - **S18, theorem: Regge monotonicity for spin $\ge(n-1)/3$** (`q_degree_bound.py`; checks in `q_spin_check.py` (3)):
      - For every level $n$ and every weight $\nu=(N,\mu)$ with $3N\ge n-1$, $r^9_n(\nu)-r^9_{n-1}(\nu-e_1)$ equals the multiplicity of $\mu$ at grade $n-2N$ in an explicit positive SO(7) Fock space $\hat Q$. So it is $\ge0$.
      - The proof is an excess count (2·spin − depth), factor by factor, in the light-cone formula for $(1-qy)Q$. It needs no cancellations, only standard facts (light cone, $256\otimes r^9_n$, parabolic BGG).
      - Checked weight by weight to depth 18, and on all 16 683 starts with $3N\ge n-1$ in the data ($n\le40$).
      - Half (a)'s input is now proved at every level for spin $\ge(n-1)/3$ and within 22 of the top. The open part is low spin, $\nu_1<(n-1)/3$, beyond $n=40$.
    - **S19, theorem (2026-11-26): Regge monotonicity at *all* weights, the singlet included, follows from $W_d\ge0$ for $d\ge8$** (`regge_wpieri.py`), where $W=Z_m\,\mathrm{PE}[-q\cdot9]$ (S5).
      - Write $r^9_n=\sum_d\mathrm{Sym}^{n-1-d}9\otimes W_d$. By the crystal lemma, every positive entry of $W$ contributes $\ge0$ to each start. By stable Pieri (taken from wiser), the four negative entries ($-1,-16,-9,-1$ at $d=2,3,4,7$) contribute nothing, except $-1$ at the singlet for odd $n$. Fixed positive terms in $W_3$ and $W_5$ outweigh that $-1$.
      - Checked end to end on the data: $W_d\ge0$ for $8\le d\le39$, and the decomposition reproduces every singlet start to $n=40$.
      - So half (a) at all orders now reduces to positivity of one series, i.e. character-level freeness of the per-level spectrum over the mode-1 vector oscillators from degree 8. This is unproved.
- [`bbms_lift/`](bbms_lift/STATUS.md): the BBMS SO(10)×SO(2)$_\Delta$-graded lift (hep-th/0310292) as a uniform-in-$n$ existence vehicle.
  - Reproduces BBMS's published levels 1–3, chirality included.
  - The grading map's kernel is the ideal generated by $K=\sum_k(-1)^k\Lambda^k(10)x^k$ (proved), and $K(1)=e$. So the grading fixes chirality, and leaves only Euler moves, which are fixed by the Δ-window.
  - In BBMS's unitarity window the graded lift is unique for all $n\le24$ and restricts correctly. **But it is non-negative only for $n\le18$** (B6): chirality-resolved negatives appear from $n=19$, and class-level negatives (singlet, 210) from $n=23$. So the window normal form is *not* an all-orders existence vehicle. Existence at $n\le24$ still holds via `so10_uplift/`. But chirality-resolved positive *graded* lifts do exist for all $n\le24$, at window width 10: the minimal fix is a few $K$-moves, mainly $e\cdot\overline{16}$, then $e\cdot[k,0,0,1,0]$ and $e\cdot1$. So the issue is the choice of normal form, not the grading. The literature-motivated alternative window, using Bianchi's $\min(\Delta_\pm)$, fails at $n=15$; no further window tuning is pursued.
  - The letter has a finite SO(10) preimage, the D=10 pure-spinor numerator.
  - **Theorem (B5).** A graded SO(8) character lifts if and only if it is SO(9)-covariant at $x=1$ and twisted-covariant at $x=-1$. The string levels satisfy both: at $x=-1$, $(-1)^\nu$ acts as the $e_9$ reflection. So the graded lift exists at all levels.

- [`pole_sum/`](pole_sum/STATUS.md): closed-form trajectory heads (from [`FABLE_ASSESSMENT_NOVEMBER.md`](FABLE_ASSESSMENT_NOVEMBER.md) §3, 2026-11-10). **Restriction half proved at all levels (2026-11-27); positivity verified to $n=80$ (2026-11-29), unproved.** **Consolidated in [`pole_sum/SUMMARY.md`](pole_sum/SUMMARY.md) (2026-12-02): proved results, verified ranges, every no-go with its witness and scope. The SO(10)-structure proof search is paused; next decision: stop, or a Kostant cubic Dirac operator literature search.**
  - Claim: the heads of a Regge induction are an alternating sum over the Regge poles $k\ge2$ of explicit SO(8)$'$ Fock-type characters $\mathcal S_k$, truncated to dominant classes. These are the SO(10) lifts of the residues of S17.
  - **Pre-registered test passed at every $n\le40$ (2026-11-26).** At every spin $N\ge\tfrac12$ the pole sum is non-negative and restricts exactly to $\rho_n$, leaving only SO(9) singlets. So for $n\le40$ it gives a non-negative uplift with no ILP and no choices. The only fitted input is three spinor chiralities ($n\le8$).
  - **Proof progress (2026-11-26, [`pole_sum/PROOF_A_B.md`](pole_sum/PROOF_A_B.md)).**
    - Proved: the SO(9) pole expansion (Proposition A) and Lemma B, and with them S17's residue formula. A corollary is a closed formula for every $r^9_n(N,\mu)$ as an alternating sum of S17's Fock spaces; it matches all 645 308 multiplicities in the data.
    - The restriction identity then reduces to two SO(8)$'$ identities, independent of $n$. One is (Z): the Regge limit of the conjectured uplift is exactly S15's $Z_8$. The other is a tail identity. Both are checked to grade 20–22.
    - **(Z) is proved for every SO(8)$'$ class except the singlet** ([`pole_sum/PROOF_Z.md`](pole_sum/PROOF_Z.md)). The singlet line reduces to one explicit $q$-series identity ($\Sigma_Z$), a special case of a family ($S_r$) in $r$ free variables ($r=4$ is the case needed).
    - The truncation $l_2\le N$ is not the BGG rule.
  - **Theorem (2026-11-27): the restriction identity $\mathrm{Res}\,A_n=R^9_n$ of Conjecture C holds at every level $n$** ([`pole_sum/PROOF_A_B.md`](pole_sum/PROOF_A_B.md) §4.6). The three remaining pieces are closed:
    - **($\Sigma_Z$)** (`PROOF_Z.md` §7.3). $(S_r)$ is proved for $r\le4$, elementarily. The sampling functional $\Lambda$ has a reflection relation and a $q$-shift relation. These give an annihilator (Ann$_r$), and so a first-order $q$-difference equation in $y_1$ whose solution is unique, as in the proof of the $q$-binomial theorem. $r=4$ is exactly the last case where the argument closes. Absolute convergence carries the result to the SO(6) torus.
    - **The singlet limit** (§7.0–7.1). A closed form for the terms gives a uniform bound, and dominated convergence then evaluates the conditionally convergent double sum. No Abel summation is needed.
    - **($\Pi'_j$)** (`PROOF_A_B.md` §4.5), for all $j>-1$. The tails are residue sums whose weights are symmetric under $k\leftrightarrow m+1-k$, so Lemma Z3's antisymmetry cancels every row.
    - Checks: `sigma_z_proof_check.py`, `abel_step_check.py` and `tail_proof_check.py` all read no data, include negative controls, and were re-run independently by the orchestrator.
  - So the pole sum is an explicit virtual uplift at every level. **What Conjecture C still needs is positivity** of the truncated pole sums. The three spinor chiralities are fitted at $n\le8$, not derived.
  - **Positivity scan (2026-11-27, [`pole_sum/positivity_scan/`](pole_sum/positivity_scan/STATUS.md)).** A pre-registered test with no data read passes at every $n\le70$:
    - no negative class with $N\ge\tfrac12$, merged or signed; the minimum is exactly 1 at every level;
    - the singlet line is $\ge0$ throughout;
    - restriction to the closed-form $R^9_n$ holds for $n\le60$.

    So non-negative uplifts exist for all $n\le70$, in closed form and with no choices; the previous bound was $n\le40$. The tight spots are the $N=\tfrac12$ spinor class and the singlet line, both alternating sums over all poles. Their margin $E/\max_k|t_k|$ decays like a power law, about $n^{-4}$, while $E$ itself grows about $1.37\times$ per level. A positivity proof has to handle these two sums.
  - **First positivity attempt (2026-11-27, [`pole_sum/positivity_proof/`](pole_sum/positivity_proof/STATUS.md)): not proved; two exact reformulations and four routes ruled out.**
    - Prop. 1: with $H_j=Z_8-\sum_{k\ge2}(-1)^kq^{(k-1)j}\widehat{\mathcal S}_k$, the uplift is $A_n(N;\lambda)=[q^{n-N}]H_{N+1}(\lambda)$ and the heads are $H_{N+1}-H_N$. So existence needs only $H_j\ge0$, which is weaker than head positivity. The two coincide at the edge $N=l_2$, which is where both tight classes sit.
    - Cor. 4: every edge head with $l_2>0$, the $N=\tfrac12$ spinor included, is an exactly alternating sum $\sum_m(-1)^mq^{ml}V_m$ of manifestly positive Fock products, from the residues of `PROOF_Z.md` Lemma 7.0.
    - Ruled out, each with a counterexample:
      - termwise or paired positivity in either alternation;
      - band domination in the pole index, which fails on a small-spin core ($2N\le11$ at $n=70$);
      - concavity along trajectories;
      - freeness over $\mathrm{Sym}(q\cdot10)$, the SO(10) analogue of S19, which has negative singlet entries.
    - Both checks (`reform_check.py`, `residue_check.py`) were re-run independently by the orchestrator.
  - **Involution search (2026-11-27, same folder): no sign-reversing involution found.**
    - Ruled out, with explicit negative blocks: involutions that keep one removed boson mode fixed; involutions local in the block index $(m,k)$; and a product factorization in the residue index.
    - Prop. 5 (parabolic BGG): the full alternating sum $\Psi_l$ is the heads at $\nu_1\le l$. At other weights it is $\epsilon(w)$ times the untruncated pole sum at classes outside the truncation.
    - Observed (S): $G_N(\lambda)\le0$ whenever $l_3(\lambda)>N$ (2 915 cases at $n\le30$, none positive). So $\Psi_l$ is non-negative in full, and any involution or cohomology proof must prove (S) together with positivity. *(Refuted 2026-11-28, see the next bullet.)*
    - The cancellation looks like an Euler characteristic, not a local matching.
    - Checks `involution_check.py`, `probe_bgg.py` and `probe_l3.py` were re-run by the orchestrator and match exactly.
  - **Data run (2026-11-28, [`pole_sum/data_run/`](pole_sum/data_run/STATUS.md)); catalogue in [`data/MANIFEST.md`](data/MANIFEST.md).**
    - **(S) is false** (pre-registered test). First counterexample: $n=19$, $N=\tfrac12$, $\lambda=(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$, $G=+2$, recomputed with the committed `sk_fast.py`. The $N=0$ version fails at $n=14$. The old probe missed it because its cache region allowed only $l_2\le\tfrac32$ there.
      - Cause: Prop. 5's sign is $\epsilon(w)=(-1)^j$, where $j=1,2,3$ according to whether $l_3=N+1$, $l_4=N+2$ or $|l_5|=N+3$. The proof note had assumed $\epsilon=-1$, but every positive case is a $j=2$ class (where $\epsilon=+1$) or lies outside the BGG image.
    - **Corrected rule (S′): $\epsilon(w)\,G\ge0$ on the BGG image, i.e. $\Psi_l\ge0$ as a full SO(6) character.** It has 0 violations: 100 929 exact image cases with $n\le60$ (excess window $l_2-N\le8$) and 14 352 with $n\le30$ (all classes), for $2N\ge1$ and for $N=0$. It was found after the fact. **Superseded:** (review 2026-11-29: by Corollary D, (S′) is $A_n\ge0$ at dominant wall weights, so head positivity implies it and P80 already covers it to $n=80$; [`pole_sum/review/REVIEW.md`](pole_sum/review/REVIEW.md) §2.2).
    - **(S′) passes its pre-registered test (2026-11-29, [`pole_sum/positivity_proof/`](pole_sum/positivity_proof/STATUS.md)).** This is the full ball to $n=46$ (5 122 s, peak memory 1.26 GB). It has 0 violations among 68 354 image cases with $2N\ge1$, of which 29 933 are in a region not examined before; there are also 0 violations among 25 039 cases with $N=0$. In hindsight this re-tested a consequence of the P80 scan (Corollary D, below).
      - By class: $j=1$, 0 of 38 335; $j=2$, 0 of 28 123; $j=3$, 0 of 1 896. The $j=3$ class is tested for real for the first time, with 246 negatives from $n=35$ on.
      - Prop. 5 is corrected in `PROOF_POS.md` §7.1–7.2, with a derivation that $\epsilon(w)=\det w=(-1)^j$. The old "$\epsilon=-1$" came from testing only $j=1$ cases. `check_bgg_sign.py` confirms the sign at 11 weights covering $j=1,2,3$.
      - Outside the image, the sign follows the chamber count $p$ ($(-1)^p$; this was pre-registered for $p=2,3$ as hypothesis (X), which passed). The exception is a thin layer of positive $p=1$ classes within two steps of the $j=2$ wall.
      - The orchestrator re-ran `analyze_S.py`, `analyze_F46.py` and `check_bgg_sign.py`, and compared F46 with F30 case by case. All match.
    - **Tight series stay positive:** from the residue form (no $\mathcal S_k$), the $N=\tfrac12$ spinor head is exact to $n=160$ and the singlet line to $n=130$. Both have no negatives and equal the $n\le70$ reference.
      - The growth ratio keeps falling (1.42 at $n=40$, 1.274 at $n=150$), consistent with $\ln E\sim c\sqrt n$.
      - The residue margin falls faster than any power of $n$, roughly like $e^{-c\sqrt n}$.
    - **$r^9_n$ at every weight to $n=70$ from the closed form (Cor. A1):** no negative multiplicities. It equals `r9_to40.json` for $n\le40$, passes the partition-function check at all 70 levels, and equals all 315 561 GMSZ entries with $41\le n\le70$.
    - **GMSZ data converted** (Zenodo 21628613, CC-BY-4.0), with our own decoder and no code from the download run.
      - Super tables cover $n\le226$ and ordinary tables $n\le201$, held as 1.2 GB of gzip TSV in the git-ignored `data/large/gmsz/`.
      - Level offsets: their super key $L$ is our $n=L+1$; their ordinary key is our $n$.
      - **Every cross-check passes with 0 mismatches:**
        - dimensions against the partition function at every level;
        - every irrep against `r9_to40` ($n\le40$);
        - every irrep against our closed form ($41\le n\le60$, 146 256 entries);
        - the top 40 depths at $n=201,226$ against the S15 Regge-limit Fock space.
    - **Positivity scan passes to $n=80$** (pre-registered (P80), new streaming $\mathcal S_k$ builder, 10.2 h, peak memory 1.1 GB). There is no negative class at any $n\le80$ (39 128 classes at $n=80$, min head 1), and the singlet line is $\ge0$. The records for $n\le70$ equal `scan_n70.jsonl` exactly. The singlet line equals the residue-form series at all 80 levels, a cross-check of two independent routes. So **closed-form non-negative uplifts exist for every $n\le80$**.
    - The orchestrator re-ran `verify_n0_case.py` (the $n=19$ case), `compare_scan.py` (W60 and P80), `compare_tiers.py`, `analyze_S.py` (W60 and P80) and `verify_r9.py`, and compared the tight series and the P80 singlet line with each other. All match.
  - **Complex search (2026-11-29, [`pole_sum/complex/`](pole_sum/complex/STATUS.md)): no complex found; positivity still unproved.** Six candidates were tested against the terms $V_m$ of Cor. 4.
    - **Survives every test:** cohomology concentrated at $m=2$, i.e. the head as a cokernel $\cdots\to V_3\to V_2$. It holds on 430/430 (class, grade) pairs, and on the two tight classes to doubled grade about 230. The higher partial sums keep a margin of about 9%; all the delicate cancellation is in the last step ($\Psi/c_2\approx5\times10^{-6}$).
    - **Ruled out:** cohomology in the top degree (spinor, doubled grade 11), and freeness over the x-bosons plus the $v\cdot4$ fermions (doubled grade 7).
    - **Observed:** edge heads are free over the x-boson modes $m\ge2$ along half-integer chains. This does not help the tight base case, and it fails on the singlet chain.
    - **Verified:** the rank-1 template is the Koszul complex of one x-boson, with an explicit differential and cohomology in degree 0 only.
    - **Lead:** a GL(2)×SO(6) (i.e. $OG(2,10)$) Cousin/Kempf–BGG complex with open cell $V_2$.
      - Each block $(m,k)$ is a double residue at the mode pair $(k,k')$, and Lemma Z3 is the Weyl swap.
      - Prop. 1's $H_j$ are GL(2) Weyl numerators.
      - The block factor $(1-q^{s+1})^2$ and the sign $(-1)^m$ match the tangent weights at Grassmannian fixed points. The remaining finite factors do not yet match.
    - The orchestrator re-ran `toy_check.py`, `profile.py`, `xfree.py` and `profile_tight.py`. The outputs agree; the saved profiles are subsets of the re-run output.
  - **Cousin complex, second pass (2026-11-29, same folder): no honest complex; the obstruction is located in the Regge direction.**
    - **Fixed-point formula for every block, verified** (factor multisets through $q^{34}$; $m\le14$, `fpmatch.py`): $b(m,k)=q^{1-(k-1)k'}\,\mathrm{LC}(k,k')$, a localization on the flag variety $\mathrm{Fl}(1,2;V)$ (ordered pairs), not Gr(2).
      - The bosons are the covariant SO(10) vector bosons times the $OG(2,10)$ Kostant factor, and match completely.
      - The fermions are 12 of the 16 spinor components divided by a ghost family. This leaves a finite fermion window on the repelling $z$-directions.
    - **Bigraded (Leray, $\mathrm{Fl}\to\mathbb P(V)$) test passes** on 454/454 (class, grade) pairs. The fibre follows Borel–Weil–Bott on $\mathbb P^1$: degree 0 for $\nu_1\le l$, zero at $\nu_1=l+1$, degree 1 at $\nu_1=l+2$.
    - **The $E_1$ page is the Regge-pole expansion** (8 804/8 804 cases).
      - Regge tails are non-negative: 67 510/67 510 to $n=46$. The tightest is the spinor, with margin falling from 0.62 to 0.26.
      - **Bott rule:** each Regge complex has single-degree concentration at every grade, in the degree given by the SO(10) Bott length of $(j-1;\lambda)+\rho_{10}$. It holds on 58 229/58 230 pairs; the exception is identically zero in range. It reproduces Theorem Z and Prop. 5.
    - **Obstruction (an argument, not computed):** the fermion window breaks the GKM condition along $z$-direction curves. So no honest equivariant sheaf on $\mathrm{Fl}(1,2;V)$ gives these blocks; with only $\mathbb C^*_q$ the integrand is virtual. The fibre ($x$) direction is genuine, and all the difficulty sits in the Regge ($z$) direction, where degree-0 concentration is head positivity itself.
    - The orchestrator re-ran `fpmatch.py`, `bigraded.py`, `regge_tails.py`, `regge_complex.py` and `gl2_swap_check.py`. All outputs are identical.
  - **Step-back review (2026-11-29, [`pole_sum/review/`](pole_sum/review/REVIEW.md)).** A claim ledger, equivalence map and ranking of directions.
    - **Corollary D (new):** every untruncated pole sum is a difference of the uplift extended by $W(D_5)$ antisymmetry, $G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda')$. Proof sketch from Prop. 1, the GL(2) swap and Prop. 5 for $2N\ge1$; verified on all 375 864 F46 cases ($N=0$ included), re-run by the orchestrator with identical output.
    - Consequences: (S′) is $A_n\ge0$ on three walls (so implied by head positivity, contrary to what `PROOF_POS.md` §7.2 said); (X) is anti-monotonicity of $A$ in $\mu_4,|\mu_5|$; strip vanishing is a singular weight; the Bott-rule signs are automatic (its one-degree concentration is genuinely new).
    - Evidence weight corrected: `complex/fpmatch.py` compares factor multisets through $q^{34}$, so the block formula is verified, not an exact identity; `regge_complex.py`'s 18 595/18 595 sanity check is tautological ($\widehat{\mathcal S}_1$ is defined via Theorem Z).
    - Tight-series growth fits $E_n/\dim R^9_n\sim n^{-\dim SO(10)/2}$; the $e^{-c\sqrt n}$ residue margin is an artefact of the residue expansion.
  - **Regge-differential kill test (2026-11-29, [`pole_sum/regge_diff/`](pole_sum/regge_diff/STATUS.md)): KILL.** Pre-registered: fermion-number-graded $\widehat{\mathcal S}_k(t)$ (new builder `sk_t.py`, checked at $t=1$ against a recomputed `sk_fast` and Theorem Z), then one-degree concentration of the Regge complexes per graded piece, over sector offsets.
    - Parity is vacuous (fermion parity is fixed by the D4 class of $\lambda$). Every integer offset grading dies by doubled grade 9; the deaths are single-state facts (spinor at $p=7$ forces $b_2=0$; the two $l_5$ chiralities of $(\tfrac32,\tfrac12,\tfrac12,\pm\tfrac12)$ at $p=9$ force contradictory $b_3-b_2$). Every linear fermion charge dies by grade 11 (a proof from table entries). The $t$-refined Theorem Z fails: its cancellation is not local in fermion number.
    - Mini-review ([`pole_sum/review_regge_diff/`](pole_sum/review_regge_diff/MINI_REVIEW.md)): sound; hand-verified the decisive deaths; pure boson number and per-mode occupation also die by hand (A+ vs C at $p=8$), so no boson-grading follow-up. Orchestrator re-ran `validate_t1.py`, rebuilt the P30 tables with `sk_t.py 30 30` (identical) and re-ran `conc_test.py 30 30` (identical apart from timing). Regenerable `results/*.json.gz` (2.7 MB) are not committed.
  - **Torus-level Lemma Z1 test (2026-12-02, [`pole_sum/torus_z1/`](pole_sum/torus_z1/STATUS.md)): KILL** for the merged routes 1+2. Pre-registered: refine $\widehat{\mathcal S}_k$ by the SO(6)×SO(2) Levi weight and the spectral-flow charge $N_2$ of Lemma Z1, then test one-degree concentration over charges $h\,n_h+\beta N_B+a_2N_2$ with any integer sector offsets.
    - No charge passes. Four single states (A+ at $p=7$ and $p=11$, C at $p=8$, A− at $p=9$) force $a_2=\beta=h=0$. All four have Kostant degree 0, so charges on the BGG generators die too (mini-review). Structural reason: a charge that sees the flow is not SO(8)′-invariant up to $\delta X$, so it cannot split the class complexes.
    - GKM (not deciding): exactly one charge of 145, $Q^*=n_h-N_2$, satisfies the adjacent-sector congruences ($\delta=4$, 36/36 pairs). Post hoc, Theorem Z refines by $Q^*$ (59/59), but $Q^*$ fails concentration (85/109). Recorded as a remark in `pole_sum/PROOF_Z.md`; irrelevant to existence.
  - **AABN pure-spinor comparison (2026-12-02, [`pole_sum/aabn/`](pole_sum/aabn/STATUS.md)): KILL.** AABN's tables were transcribed and checked (0/284 dimension mismatches; their light-cone claim reproduced for $h\le5$). None of 1 400 pre-registered twists matches $A_n$ at any massive level.
    - The mini-review's reason: AABN's SO(10) is the Wick-rotated 10D Lorentz group, not the 11D massive little group, and the only SO(10)-equivariant invariant of the pure-spinor complex (the $t=1$ supertrace) vanishes at massive levels. So the comparison had no mechanism behind it.
    - Cederwall–Palmkvist-type superalgebras are also excluded in their single-graded form: their plethystic logarithm has one sign per degree, and ours has mixed signs from $q^2$ on. Route 4 is dormant (no candidate module, no data source, no cheap test).
  - **Mini-review of both (2026-12-02, [`pole_sum/review_torus_aabn/`](pole_sum/review_torus_aabn/MINI_REVIEW.md)).** Both kills are sound; every re-run matches, and the four torus witnesses were checked by hand. The orchestrator re-ran `gkm_check`, `levi_t`, `conc_levi` and `qstar_check` (torus_z1) and the full AABN pipeline, all identical apart from timing lines. Four AABN scripts were renamed `*_sage.py` because `.gitignore` excludes `*.sage.py`. **Recommendation: pause the SO(10)-structure proof search** and write a consolidation `pole_sum/SUMMARY.md` (state, Theorem Z, Corollary D, no-go results with witnesses and scopes) before deciding whether to stop or open the Dirac-operator literature search.
- [`constructive/`](constructive/STATUS.md) (2026-12-02): the inverse strategy. Guess a manifestly positive SO(10) module (Bars' extra oscillator, 11D superparticle, κ-symmetry) and check only its restriction to $R^9_n$.
  - **Bosonic anchor:** the arc space $\mathbb C[J_\infty(Q_{10})]$ of the SO(10) null cone (a complete intersection by Mustaţă) restricts exactly to the cumulative bosonic spectrum: a one-line identity given regularity; the engine is checked to degree 30.
  - **Fermionic completions: all killed.** Physical light-cone boost weights die at $n=4$; the finite superparticle at $n=5$; split Levi Fock algebras over the null cone with *any* real additive charges admit no solution at $n\le5$ (a five-inequality argument). The four pre-registered Fock-plus-κ candidates C1–C4 die at $n=6$ with a deficit only: $16+126+144$ (SO(9) dim 286), plus $320$ for C2/C4.
  - Diagnosis: the data need trajectory *bottoms* removed (e.g. the $t=0$ 16 of the $(x_1\theta_1)_{8_c}$ trajectory), which Levi relations cannot do. This matches `uplift_structure` S8 ($T_2$, $16\otimes45\subset E_6$).
  - Mini-review ([`constructive/review/MINI_REVIEW.md`](constructive/review/MINI_REVIEW.md)): sound; the $n=6$ deficit was checked independently and the bookkeeping is right. Unregistered probe: the Bott-signed Euler characteristic of the *split* arc bundle equals the arc space through degree 14 (orchestrator re-ran it to degree 10). So non-split bundles can be screened on Levi characters alone. The orchestrator also rebuilt C1 and re-ran `verify.py` (KILL at $n=6$, dim 286).
  - **χ-screen (2026-12-02, [`constructive/chi_screen/`](constructive/chi_screen/STATUS.md)): no survivor; constructive route paused.** Eight pre-registered Levi contents were screened by Bott-signed χ (kill: mismatch at $9\le n\le12$ or χ<0). Per the mini-review ([`constructive/chi_screen/review/MINI_REVIEW.md`](constructive/chi_screen/review/MINI_REVIEW.md)), seven were already dead in the $n\le5$ design scan, so V5 (Theorem-Z $x$ depths, θ in the κ-gauge quotient $8_c(-\tfrac12)$) was the one genuine test. V5 equals the unique uplift through $n=7$ with no free parameters, then has χ<0 at $n=8$ (singlet −1), exactly at the edge classes $(0;0)$ and $(\tfrac12;\tfrac12^4)$, confirmed by an independent $W(D_5)$ localization check; χ<0 recurs at $n=10$. The edge-class location is generic for a Weyl-alternating sum (errors spread off the edge from $n=9$), not a shared obstruction. Any repair would be fitted on seen data. The orchestrator rebuilt all eight and re-ran the verification and the localization check: identical.

## Open / next

No all-orders argument yet. Open threads, in rough priority order (updated 2026-12-02):

1. **Pole sum: positivity (main candidate).** Restriction is proved (2026-11-27), so existence at all orders would now follow from non-negativity of the truncated pole sums at spin $N\ge\tfrac12$, together with the singlet line. Positivity is verified to $n=80$ (`pole_sum/positivity_scan/` to 70, `pole_sum/data_run/` to 80). Next: a positivity proof for the two all-pole sums, the $N=\tfrac12$ spinor class and the singlet line. Local sign-reversing involutions are ruled out (`pole_sum/positivity_proof/` §7). The current leads are:
   - the sign rule (S) is false. The corrected rule (S′) is, by Corollary D (`pole_sum/review/`), just $A_n\ge0$ on three walls of the dominant chamber: implied by head positivity, so it adds no constraint for an involution or cohomology proof. Every reformulation since 2026-11-27 is equivalent to positivity at the tight classes or strictly stronger; a proof has to supply SO(10) structure (a module, resolution or vanishing theorem);
   - **Regge differential (route 1) demoted (2026-11-29, `pole_sum/regge_diff/`, mini-review `pole_sum/review_regge_diff/`).** The pre-registered fermion-graded kill test killed it: no SO(8)′-invariant differential homogeneous in any linear fermion charge (or boson number, or per-mode occupation) gives one-degree concentration. Still open but with no cheap test: filtered differentials, Dirac/Clifford-type odd maps of mixed charge, complexes on modified terms ($W_k$).
   - **Update 2026-12-02: the torus-level test (routes 1+2) and the AABN comparison (route 4) are both killed** (bullets above). What is left has no cheap falsifier: a Kostant cubic Dirac operator for $SO(8)'\times SO(2)\subset SO(10)$ (literature first), crystals (low prior), the analytic route (side theorem only). **Proof search paused (2026-12-02).** Consolidated in `pole_sum/SUMMARY.md`. The constructive route (`constructive/`) was tried next and is also paused. **Honest state: restriction is proved for every $n$; existence of the III.B uplift is established for $n\le80$ (restriction plus verified $A_n\ge0$); positivity at all levels is open, with the crux at the two Weyl-tight edge classes $(0;0)$ and $(\tfrac12;\tfrac12^4)$. Do not open a new route without an idea that handles those two classes a priori.**
   - *Superseded (2026-11-29 plan):* one pre-registered torus-level session merging routes 1 and 2. Refine $\widehat{\mathcal S}_k$ (or $W_k$) by the $\mathrm{SO}(6)\times\mathrm{SO}(2)_v$ weight via Lemma Z1's spectral-flow charge, then test per-piece concentration of $R(\lambda,j)$ and adjacent-sector GKM congruences. Alongside it: the cheap route-4 check (compare $\sum_n q^nA_n$, $n\le5$, with AABN's pure-spinor SO(10) characters). Then crystal probes; the analytic route only as a side theorem (both tight series fit $E_n/\dim R^9_n\sim n^{-22.5}$; cancellation polynomial, but subleading terms large and uniformity open);
   - look for a Koszul/BGG complex whose Euler characteristic is $\Psi_l$, with cohomology in one degree. Concentration at $m=2$ is the only placement consistent with the data (`pole_sum/complex/`). Every block is now an verified localization on $\mathrm{Fl}(1,2;V)$, and the Regge complexes obey an SO(10) Bott rule. But a fermion window in the Regge direction blocks an honest sheaf. Next: a base with spectral flow built in (affine or Sato Grassmannian, Kac–Moody-type vanishing), or a natural oscillator map between successive Regge terms (`pole_sum/complex/NOTE.md` §10). Cf. the rank-up contour idea of `PROOF_A_B.md` §4.4. The singlet line needs the $l_2\to0$ version of Cor. 4, via the regrouping of `PROOF_Z.md` §7.1. The fitted chiralities are not a gap for existence ($A_n$ is defined with them and restriction is proved for that choice); deriving them is about naturalness only. Further (S′) or (P) scans are saturated; spend no more compute on them. Memory is no longer the limit beyond $n=70$ (the streaming builder peaks at 1.1 GB at $n=80$); time is (10.2 h at $n=80$).
2. **Half (a) fallback.** Prove $W_d\ge0$ for $d\ge8$ (uplift_structure S19), e.g. by an injectivity argument like the bosonic one in S6(ii).
3. **$\mathrm{PE}(q\cdot10)$ tower.** A pre-registered test to $n=40$ of wiser's second closed-form candidate ([`IDEAS_FROM_WISER_MASSIVE_MODES.md`](IDEAS_FROM_WISER_MASSIVE_MODES.md) §3.3). Low priority.
4. **Parked: unimodularity/Farkas route** (proposed 2026-10-11 and superseded by the Regge induction; not recorded until now).
   - If the interlacing incidence matrix $A$ (SO(9) irreps × candidate SO(10) classes) is unimodular, then a real non-negative uplift implies an integer one. Existence then becomes Farkas inequalities $\langle y,R^9_n\rangle\ge0$, which are linear in $R^9_n$ and so are $q$-series statements.
   - $A$ is not totally unimodular: at $n=10$, $(6,0,0,0,0)$, $(5,2,0,0,0)$ and $(3,1,0,0,0)$ give an odd 3-cycle with a determinant-2 minor.
   - Evidence for unimodularity is sampling only, from throwaway scripts: 300/300 random bases had $|\det|=1$ at $n=8$ and $10$, and 86/86 exact LP optima were integral for $n=8$–$16$.
   - Caution: wiser's facet classification grew to 162 739 facets at level 13, which is the aggregating-refinements trap of `PREVIOUS_EFFORTS.md`. Revive this only with a structural reason for the facets.
- First-pass literature search: [`LITERATURE_SEARCH.md`](LITERATURE_SEARCH.md). Key lead: Beisert–Bianchi–Morales–Samtleben (hep-th/0310292) independently observed the III.B partial-sum SO(10) structure. They give an SO(10)×SO(2)$_\Delta$ grading, and an SO(10,2) match to free N=4 SYM (Pólya counting) up to $\Delta=10$.
- Ideas mined from the earlier `wiser-massive-modes` project (2026-11-26): [`IDEAS_FROM_WISER_MASSIVE_MODES.md`](IDEAS_FROM_WISER_MASSIVE_MODES.md). Main item, now checked and recorded as uplift_structure S19: wiser's stable Pieri lemma, combined with S5's $W$ and S6's crystal lemma, reduces half (a) at all weights to $W_d\ge0$ for $d\ge8$. Also there: the cumulative core $\widehat G=W/(1-q)$, a second closed-form candidate uplift ($\mathrm{PE}[q\cdot10]$ tower, tested only to level 13), and a list of wiser dead ends.

## Minor code notes

- Assertion messages in `baseline_SO8_to_SO10.py` reference an undefined `i` (would raise NameError instead of the intended message if an assertion ever failed).
