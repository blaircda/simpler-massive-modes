# review_torus_aabn — mini-review of `torus_z1/` and `aabn/` (2026-12-02; details in [`MINI_REVIEW.md`](MINI_REVIEW.md))

- **Both kills are sound.** All re-runs reproduce the stored outputs, apart from timing lines. torus_z1: `validate.py 24` passes (402 s); its four decisive states were hand-checked, and the kill also covers a charge on the BGG generators. aabn: four scripts are ignored by `.gitignore` (`*.sage.py`) and must be renamed before committing.
- **Theorem Z refines by $Q^*$.** The identity is real and cheaply provable. It is irrelevant to existence, so record it only as a remark in `PROOF_Z.md`. Route 4 as a whole, not just its AABN form, should be marked dormant.
- **Recommendation: pause the SO(10)-structure proof search.** The next step is a consolidation session (`pole_sum/SUMMARY.md`, which includes a no-go section) rather than more research. Nothing was committed.
