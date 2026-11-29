# review — step-back review of the pole-sum positivity programme (2026-11-29)

Side session of the orchestrator. It writes only in this folder and commits nothing. The deliverable is [`REVIEW.md`](REVIEW.md): a claim ledger, an equivalence map, ranked directions and one recommended session.

**Status: done.** Positivity is still unproved. Findings:
- **Corollary D (new).** Every untruncated pole sum is $G^{(n)}_N(\lambda')=f_n(N;\lambda')-f_{n-1}(N-1;\lambda')$, with $f$ the uplift $A$ extended by $W(D_5)$ antisymmetry. It follows from Prop. 1, the GL(2) swap and Prop. 5 (sketch in REVIEW §2.2), and holds on all 375 864 F46 cases.
  - Hence **(S′) is $A_n\ge0$ on three walls of the dominant chamber**. It is implied by head positivity and already covered by P80. The statement "(S′) is not implied by head positivity" (`PROOF_POS.md` §7.2, `positivity_proof/STATUS.md`, root `STATUS.md`) is wrong.
  - (X) is anti-monotonicity of $A$ in the $\mu_4,|\mu_5|$ directions; the strip vanishing is a singular weight; the Bott-rule signs are automatic.
- **Analytic route.** Both tight series fit $E/\dim R^9_n\sim n^{-22.5}$ ($=n^{-\dim SO(10)/2}$) best. The $e^{-c\sqrt n}$ residue margin is an artefact of the residue expansion; the pole-form cancellation is polynomial. But the subleading terms are large and uniformity is open, so the route ranks third.
- **Flags.**
  - `complex/fpmatch.py`'s "exact identity" is a finite normal-form comparison: verified, not proved.
  - `regge_complex.py`'s 18 595/18 595 sanity check is tautological.
  - The fitted chiralities are not a gap for existence.
  - The header of `pole_sum/STATUS.md` is stale.
- **Recommended next session:** the Regge differential, starting with a fermion-number-graded concentration test as a cheap kill test (REVIEW §4).

## Files

| file | what |
|---|---|
| `REVIEW.md` | the review |
| `d5_dictionary_check.py` | Corollary D on every F46 case. $A$ is built from truncated heads (`data/large/sk_tables/S46_full.json.gz`); $G$ from `../positivity_proof/results/F46_cases.tsv.gz` → `results/d5_dictionary_check_n46.txt` (8 s) |
| `asymptotic_fit.py` | growth of the tight series (`data/tight_series_n160.json`) against $\dim R^9_n$ from the partition function → `results/asymptotic_fit.txt` |

Neither script reads baseline data or stored uplifts.
