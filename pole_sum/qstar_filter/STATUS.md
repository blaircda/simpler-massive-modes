# qstar_filter — Q*_sh-filtered Regge differential: necessary-condition test

Side session, 2026-12-04. Writes only in this folder; nothing committed. Derivations: [`NOTE.md`](NOTE.md).

## Calibration (run before pre-registration; `results/calib_P30.txt`)

torus_z1's homogeneous $Q^*$ result is reproduced: 85/109 failures, and the pairing criterion with $S=\{0\}$ agrees with `conc_levi.check` condition by condition. Ungraded: 0/109 failures. $\Delta Q^*_{sh}$ along $d$ (deg 1 → deg 0): A+ p=7: 0; C p=8: 0; **A− p=9: −2** ($3\to1$); A+ p=11: 0; E± p=9: 0.

## Pre-registration (written 2026-12-04, after calibration, before any other run)

- **Filtration.** $Q=Q^*_{sh}=n_h-N_2+b_k$, $b_k=4(k-1)$. $d_R$ maps sector $k\to k-1$ and may only lower $Q$ by an even amount $\ge0$ (equivalently, it preserves $F_{\le Q}$). Then $\mathfrak n$ lowers $Q$ too ($\mathfrak n=\mathfrak n_0+\mathfrak n_{-2}$), so $F_{\le Q}$ is $\mathfrak p$-stable.
- **Classes** (torus_z1): A±, B, C, D±, E±, F±, G± (G has no content). Every doubled grade $p\le30$. Singular weights: reported only, not deciding.
- **(H) deciding test, honest (NOTE §2.3).** E₁ nodes $C^{k,\ell}(\lambda;Q)\ge0$ in total degree $T=k-1-\ell$. A pairing $(T,\ell,Q)\to(T-1,\ell',Q')$ is allowed iff $Q-Q'\in2\mathbb Z$ and $Q-Q'\ge2\max(0,\ell'-\ell)$. Every node with $T\ne d_0$ must be fully paired. This is necessary for *every* window, $w=0$ included, because the window is not inherited by the transferred differential. **Kill:** some primary condition fails. That kills every allowed window, and so every $Q^*_{sh}$-filtered SO(8)′-equivariant $d_R$. **Pass:** all 109 conditions are satisfied.
- **(P) proxy test, the brief's literal version (reported, not rigorous).** Nodes $(M=k-1,Q)$ carrying the $K_8$-projected $m_k$ (negative = failure, as in torus_z1). Pairings must have $Q-Q'\in S_w$. **Primary $w=1$** ($S=\{0,2\}$), **secondary $w=2$**; $w=0$ and $w=\infty$ are diagnostic. Kill(P) = fails at $w=2$; "primary kill" = fails at $w=1$ only; pass = $w=1$ passes. This test is not a necessary condition (virtual $m$; window not inherited, NOTE §2.4). A (P) kill alone does not kill the route.
- **Vacuity / informativeness (for a pass of H).** Controls: reversed filtration ($Q\to-Q$); offsets $b_k\in\{0,\pm4(k-1),2(k-1),6(k-1),8(k-1)\}$; the 49 torus_z1 charges × $b_k=c(k-1)$, $c\in[-8,8]$. The verdict depends on how the controls fare:
  - **Non-vacuous:** the reversed filtration and $b_k=0,-4(k-1)$ all fail, and at most 25% of the 833 family pairs pass.
  - **Weak:** 25–75% of the family pairs pass.
  - **Vacuous:** more than 75% pass, or the ungraded Bott rule plus the structure of the C terms already implies (H).

## Results (2026-12-04): (H) PASS (formally non-vacuous, substantively weak); proxy (P) KILL, entirely by negative virtual pieces

- **(H):** 0/109 failures; singular weights exact, 59/59. Controls: the reversed filtration fails 62/109, $b_k=0$ 100/109, $b_k=-4(k-1)$ 101/109, and only 20/833 family pairs pass. **Non-vacuous by the rule above.** Post hoc, (H) for $Q^*$ is just parity plus slope $c\ge4$: every even $c\ge4$ passes, $c\to\infty$ included. The bound is set by the single states A+ p=7,11 and C p=8, and the GKM offset saturates it. (H) cannot see the window (NOTE §2.3).
- **(P):** fails 67/109 at $w=1$, $w=2$ and $w=\infty$, all 67 by negative $m$-pieces (first A− p=13). On the 42 conditions without a negative piece, $w=1$ passes all 42 and $w=0$ fails 18 (post hoc). (P) is not a necessary condition (NOTE §2.2), so this is not a kill of the route.
- **Side finding:** torus_z1's homogeneous kill of $a_2\ne0$ charges holds only for the $K_8$ proxy; the honest condition is (H)-type inequalities (NOTE §2.4). regge_diff is unaffected.
- **Sketch** (NOTE §5): the natural map $\psi_{2\to1}$, ground state → lowest oscillator, has $\Delta Q^*_{sh}=g-4\in\{0,-2,-4\}$, so its natural window is $w=2$.
- **Recommendation:** counting cannot decide this route any further. Keep it parked; the next falsifier is the explicit $\psi_{2\to1},\psi_{3\to2}$ ($d^2=0$ and concentration at A±, C, $p\le11$).
- **Files:** scripts and `results/*.txt` are small. The 149 MB `levi_P30.pkl` lives in scratch; regenerate it with `build_tables.py` (NOTE §6).
