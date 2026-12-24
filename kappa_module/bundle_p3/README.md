# bundle_p3/: scripts of the first session on a uniform proof (2026-12-24)

Context and conclusions: [`../BUNDLE.md`](../BUNDLE.md) §4. Output: `../results/bundle_p3.txt`. Run from this folder with `PYTHONPATH=..:.`.

| script | what it computes |
|---|---|
| `p3.py E2 seconds [c] [part/parts]` | $H^1$ of $\mathcal W_E$ restricted to an isotropic $\mathbb P^3\subset Q^8$, every weight and twist, via the GL(4) BGG complex; $c=0$ is the control |
| `p3lib.py` | the same as a library, with `setE`, `setF`, `h1` |
| `grade.py` | checks that the three $\mathbb P^3$ operators preserve the number of $U^*$ factors |
| `quot.py EMAX2 seconds spec` | $H^1$ on $\mathbb P^3$ after setting generator types to zero. Only the spec that kills all $U^*$ generators is a quotient by the grading; other specs need not give a complex (no $d^2$ check) |
| `trop.py EMAX2 seconds seed [kill]` | random monomial degenerations (initial forms) of the operators, and whether they keep $H^1=0$ |
| `derham.py NMODE [c]` | looks for a gl(5)-equivariant odd derivation from the $U$ half to the $U^*$ half that commutes with the operators |

Generator labels: `q`, `Z` = components of $x_n$ in the isotropic $U$; `Q`, `z` = in $U^*$; `o`, `s` = components of $S_l$ in the $U$ half; `t`, `O` = in the $U^*$ half; the digit is the mode.
