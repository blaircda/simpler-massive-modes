# audit_followup/proofs — STATUS (2026-12-04)

This folder independently checks the new mathematical claims of `AUDIT_0312.md`. Session "1a: proofs", run from the orchestrator; nothing here is committed by this session. Each claim was re-derived by hand, then executed in a script below. The scripts read no baseline files. The only data they read is `uplift_structure/data/r9_to40.json`, as the comparison target in items 4 and 6.

| # | item (audit §) | verdict | check script → `results/` | edited file |
|---|---|---|---|---|
| 1 | Corollary D, full proof incl. $N=0$ (§3.4) | **confirmed, proved** | `cor_d_sorting.py`, `cor_d_n0_convergence.py`; re-run `pole_sum/review/d5_dictionary_check.py` (375 864/375 864, output identical) | `pole_sum/positivity_proof/PROOF_POS.md` §7.2a |
| 2 | fpmatch block formula $b=q^{1-(k-1)k'}\mathrm{LC}$, all $(m,k)$ (§3.5) | **confirmed, proved** | `fpmatch_proof.py` (symbolic in $(k,s)$; untruncated, 400/400 blocks for $m\le40$) | `pole_sum/complex/NOTE.md` §6 |
| 3 | $Q^*$ GKM congruence $W_k/W_{k'}=-\tau^{4(k'-k)}$ (§3.5) | **confirmed, proved** (the class-level $Q^*$ Theorem Z is still a sketch) | `qstar_gkm_proof.py` (384/384 exact, $m\le16$; symbolic $m\le8$) | `pole_sum/PROOF_Z.md` §6 remark |
| 4 | V5 obstructs $H^{\ge2}=0$ (§3.5) | **confirmed** (sharper: every $8\le n\le16$ obstructs) | `v5_h1_obstruction.py` on χ(V5) to $n=16$ | `constructive/chi_screen/NOTE.md` §6 |
| 5 | Theorem B5 repair (§3.2) | **confirmed; proof corrected** (integral proof rewritten; $x=-1$ via Riemann's relation $(\mathrm I^-)$, exact to $q^6$ symbolically, to $q^{20}$ at rational points) | `b5_repair_check.py 6 20` (Sage, 22/22) | `bbms_lift/STATUS.md` B5 |
| 6 | Physics: 256, $\Lambda^\bullet(16)$, $n=2$ Farkas, O(10), III.C (§2) | **confirmed** (20/20) | `physics_checks.py` (Sage) | `PHYSICS.md` (new) |

Controls run in each script: the swap without its sign; the singlet line $l=0$, where reordering is not allowed (residual stays at 0.80); the ghost from $t=1$ and a wrong monomial; $\tau_2=\tau$ and $b_k=-4(k-1)$; the $n\le7$ V5 levels; a flipped sign and $8_s\leftrightarrow8_c$ in $(\mathrm I^\pm)$; an unmatched Farkas target; the IIB-like product.

## Where the audit is wrong or imprecise
- **§3.2 (B5).** The stated repair is correct but incomplete. It also needs the basis $R(\mathrm{Spin}_8)=R^\sigma\oplus8_sR^\sigma$ and $R=T+8_sT+8_cT+35_sT$. Without 126, $(1-x^2)8_s$ is already $\varphi(16x^{1/2})-x\varphi(\overline{16}x^{1/2})$; 126 is needed only for $35_s$. "Index-2 sublattice" is loose. The theta form's sign depends on the choice of representatives: with the natural ones it is $\prod\vartheta_2+\prod\vartheta_1=\prod\vartheta_2$. The $x=+1$ condition is a second identity, $(\mathrm I^+)$.
- **§3.5 (V5).** The audit cites $n=8,9,11$. In fact $n=10$ and $12$–$16$ obstruct too. Its numbers 16, 77, 298, 926, 2 523, 6 025, 12 922 are right.
- **§2.2.** "81 $D_5$ candidates" are 81 σ-classes, i.e. 121 irreps. The certificate is valid on all 121.
- **§2.3.** "O(10) parity *requires* opposite chiralities" holds only within the ansatz $A_L\otimes A_R\otimes\Lambda^\bullet(16)$ with $A_R\in\{A,\sigma A\}$. What is checked is compatibility.
- **Not the audit's errors** (found along the way):
  - `REVIEW.md` §2.2's wall table needs "if $\mu$ is dominant"; otherwise $G=0$.
  - `complex/NOTE.md` and `fpmatch.py` said "$m-2$ flipped directions"; the sign $(-1)^m$ comes from $m-1$ flipped modes plus the kernel factor.
  - The docstring of `fpmatch.py` is left for the housekeeping session.
