# aabn — AABN pure-spinor characters vs the Conjecture-C uplift (kill test)

Side session, 2026-12-02. Time box ~2 h. Nothing committed; nothing outside this folder edited.

## Pre-registered twists (written 2026-12-02 before any comparison was run)

AABN side, levels h = 0..5, from their App. B.2 numerators P_h(t) (16 = (00001) = chiral, pure spinor λ ∈ 16):
Z_h(t) = [q^h] P(q,t) · ∏_{n≥1} Λ_{-q^n t}(16) Λ_{-q^n/t}(16bar) Sym_{q^n}(10)  (θ_{-n}, p_{-n}, ∂x_{-n}; θ zero modes cancel (1-t)^{-16}, as in their eq. for Z_1).
- O1 = Z_h(1)/P_0(1),  O2 = Z_h(-1)/P_0(-1)  (full string, zero-mode factor P_0(±1) = ±(16bar-16) divided out);
- O3 = P_h(1)/P_0(1),  O4 = P_h(-1)/P_0(-1)  (pure-spinor sector alone);
- O5 = [t^2] Z_h  (ghost-number-1 field slot; [t^6] is its mirror).
Divisibility by δ = 16 - 16bar is itself checked, not assumed.

Our side: G(q) = Σ_{n≥1} A_n q^n, A_n signed SO(10) classes, chiralities `scs`, built from the head formula (pole_sum/STATUS.md) by the Regge sum A_n = Σ_m E_{n-m}(N-m; λ). Variants V1 = G, V2 = (1-q)G (Res V2 = Σ r^9_n q^n).

Twists: chirality τ ∈ {id, flip}; sign ±; level shift s ∈ {-2..2} (O_h ↔ V_{h+s}); multiplicative factor F ∈ {1, (1-q), (1-q)^{-1}, δ, (1-q)δ, 1-10+16, 1-10+16bar}, i.e. test O(q) = ± q^{-s} F(q) τV(q).
- **Kill**: no (O, V, τ, ±, s, F) agrees at both h = 2 and h = 3.
- **Survive**: some combination agrees at every h ≤ 5 where both sides are defined.
Diagnostic only (not a criterion): the ratio O(q)/(q^{-s}τV(q)) as an SO(10) power series.

Transcription checks (not criteria): parsed dims vs AABN's subscripts and the Weyl formula; dim P_h(t)/(1-t)^16 vs AABN's N_{m,n} table.

## Result (2026-12-02): **KILL** — details in [`NOTE.md`](NOTE.md)

- Transcription verified: 0/284 dimension mismatches; field–antifield symmetry for h≤5; N_{m,n} table matches (one AABN typo, N_{4,4}); **AABN's light-cone claim reproduced exactly for every h≤5** (`results_lc_check.txt`).
- Z_h(±1) = 0 for 1≤h≤5 (fields cancel antifields; massive content τ-invariant), so O1, O2 are trivial and O3, O4 are the inverse free (x,θ,p) factor, τ-symmetric. O5 is negative virtual.
- 1400 combinations: 0 agree at h=2 and 3; **0 agree at any massive level**. AABN's SO(10) is off-shell Lorentz; the only on-shell output is SO(8) light cone = our input. No SO(10) uplift information there.
- Aside: PL(Σ A_n q^{n-1}) to q^4 is not the Cederwall–Palmkvist pure-spinor superalgebra (gradings incompatible).
- Next: demote route 4 (AABN form); main SO(10)-structure line stays `../torus_z1/`.
