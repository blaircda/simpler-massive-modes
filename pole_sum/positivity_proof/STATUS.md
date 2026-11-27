# positivity_proof — toward an all-orders proof that the pole-sum heads are non-negative

Started 2026-11-27 as a side session of the orchestrator. Parent: [`../STATUS.md`](../STATUS.md) (Conjecture C); the evidence is in [`../positivity_scan/`](../positivity_scan/STATUS.md). The proof note is [`PROOF_POS.md`](PROOF_POS.md). Files are written only in this folder.

**Status: positivity is not proved.** Two exact reformulations are proved and checked. They reduce the tight cases to explicit alternating sums of manifestly positive Fock-type products. Four natural routes to positivity are ruled out by explicit counterexamples.

The follow-up search for a sign-reversing involution did not find one (section below). It rules out involutions that keep a removed mode fixed, and block-local involutions. It proves Prop. 5 (what the alternating sum is at every SO(6) weight), and finds a new sign rule (S) that any such proof would also have to establish.

## Proved (with the check that was run)

| statement | content | check | result |
|---|---|---|---|
| **Prop. 1** | With $H_j(\lambda)=Z_8(\lambda)-\sum_{k\ge2}(-1)^kq^{(k-1)j}\widehat{\mathcal S}_k(\lambda)$: heads $=H_{N+1}-H_N$, and **$A_n(N;\lambda)=[q^{n-N}]H_{N+1}(\lambda)$ for every class, singlet included**. So existence needs only $H_j\ge0$; head positivity is monotonicity of $j\mapsto H_j$ from 0 up to the Regge limit $Z_8$ | `reform_check.py 40`: independent $Z_8$ (dominant-weight recurrences of `../sk_fast.py`); (Z) on every class; $A_n$ from the Regge induction against $H_{N+1}$, both directions, every class, $n\le40$ | **PASS**: (Z) on 1 436 classes; 74 331 $(n,\text{class})$ entries equal; min $A_n=1$ at every level (`results/reform_check_n40.txt`) |
| **Prop. 2** | For $l_2>0$: $G_{l+\delta}(l,\nu)=\sum_{m\ge2}q^{ml}[\chi_\nu]\pi_{2l}U^{(\delta)}_m$, with $U^{(\delta)}_m$ explicit finite combinations of the residue terms $b(m,k)$ of `PROOF_Z.md` Lemma 7.0. Exact, as formal series | `residue_check.py 24 14` (1): 9 classes × $\delta=0,1,2$, against the pole sum from the $\mathcal S_k$ cache. `debug_b.py`: series $b(m,k)$ against the defining products at $q=0.03$ (12 digits) | **PASS**, 27 (class, $\delta$) series, 12–13 levels each (`results/residue_check_G24.txt`) |
| **Lemma 3** | $(-1)^{m-2k}b(m,k)$ is a manifestly positive SO(6) Fock-type product (closed form in `PROOF_POS.md` §3) | `residue_check.py` (2): every $(m,k)$, $m\le24$, all $\nu_1\le3$, both projections | **PASS**: 7 200 table entries (144 $b(m,k)$), no negative coefficient |
| **Cor. 4** | Every edge head with $l_2>0$ (including the tight $N=\tfrac12$ spinor) is $\sum_m(-1)^mq^{ml}V_m$ with every $V_m$ a manifestly positive product | `residue_check.py` (3) | **PASS** for $m\le24$ |

The reformulations are exact consequences of results already proved: (Z) (`PROOF_Z.md`), Lemma Z2/Z3, Lemma 7.0, and Corollary 7.0's bounds. No data is read anywhere, except the scan's own $\mathcal S_k$ cache in the separate comparison steps; that cache is built from the formula.

Bookkeeping consequences of Prop. 1:
- The singlet line is the $l_2=0$ member of the edge family. The $\delta_{N,0}$ of Conjecture C is what makes $H_{l_2}$ vanish.
- At the edge $N=l_2$, $A=E$, so the two tight cases are as tight for existence as for head positivity.

## Ruled out (with the obstruction)

1. **Line 1, termwise positivity of the residue expansion.** The $m$-terms alternate exactly as $(-1)^m$. Pairing $m$ with $m+1$ fails: spinor at $n=5$, terms $4,-7,3$. Grouping by $s=m-2k$ gives positive $P_s$, but $P_{s+1}\le P_s$ fails (from doubled grade 13). Record: `residue_check.py` (3).
   - The $k$-alternation (poles) and the $m$-alternation (residues) are the only two orderings tried. Both cancel heavily.
   - No collapse to a single positive product, of the kind $Z_8$ gave in `PROOF_Z.md`, appears at finite $N$. The $(q;q)_\infty$ cancellation of Cor. 4 is the only simplification found.
2. **Line 2, bands / Leibniz in the pole index.** $|t_k|$ non-increasing in $k$ would give positivity, and it holds for most classes. It fails in a core of small spin for every $n$: 363 of 23 005 classes at $n=70$, all with $2N\le11$. The largest failing $2N$ grows like $n/6$–$n/7$. So band-by-band domination cannot reach the core, where the tight classes live. Record: `explore_leibniz.py`, `results/leibniz_n70.txt`.
   - Per the brief, no fixed-band domination lemma was attempted.
3. **Heads decreasing along trajectories** (concavity of $A$ in $N$, which would give $E\ge\lim E=0$). It fails at 1 501 of 23 426 comparisons ($n\le40$), e.g. the spinor at $n=8$, $E=1\to4$. Record: `explore_concav.py`, `results/concavity_n40.txt`.
4. **Line 3, freeness over $\mathrm{Sym}(q\cdot10)$** (the SO(10) analogue of wiser's $W$ / S19). $W^{10}=(\sum q^nA_n)\,\mathrm{PE}[-q\cdot10]$ restricts to $W^9$, but has negative entries at every $d=3..23$. They include chirality-independent singlet entries that grow, reaching $-27$ at $d=23$. Record: `w10_check.py`, `results/w10_check_d23.txt`.
5. **Line 3, spinor ↔ singlet.** No exact relation was found. Their ratio grows roughly linearly in $n$ (9.98 at $n=30$, 14.03 at $n=70$), so they share the exponential growth. The spinor series has no product form: Euler exponents turn negative at order 34 (`euler.py`).

## Follow-up 2026-11-27: the search for a sign-reversing involution (`PROOF_POS.md` §7)

**No involution was found.** Head positivity is still unproved.

Proved:
- **Prop. 5.** The full alternating sum $\Psi_l=\sum_m(-1)^mq^{ml}V_m^{\rm full}$, taken as an SO(6) character, has two kinds of component.
  - At dominant $\nu$ ($\nu_1\le l$) it equals the edge heads.
  - At every other $\nu$ it equals, by parabolic BGG, $\epsilon(w)\,G_l(\lambda')$. Here $G_l(\lambda')$ is the untruncated pole sum at a class $\lambda'$ outside the truncation ($l_3(\lambda')\ge l+1$), and $\epsilon(w)=-1$ in the main case.
  - Check: `probe_bgg.py 18 18`, 216 of 216 non-dominant $(l,\nu)$ agree to doubled grade 18 (`results/probe_bgg_G18.txt`).

Observed:
- **Sign rule (S): $G_N(\lambda)\le0$ whenever $l_3(\lambda)>N$.** For $n\le30$, in the exact region of the cache, 1 819 cases are negative, 0 positive, and 1 096 zero (`probe_l3.py 70 30`, `results/probe_l3_n30.txt`).
  - So $\Psi_l$ is a non-negative SO(6) character in full, and equivariance does not forbid an involution.
  - But the fixed points of any involution would also carry $-G_l(\lambda')$. **A proof by involution or cohomology would have to prove (S) as well.** (S) is new and is not implied by head positivity.
- **Strip vanishing.** $\Psi_l(\nu)=0$ exactly for $l<\nu_1\le l+2$, and $\Psi_l\ge0$ at all 29 dominant $\nu$ ($2l\le4$, $\nu_1\le3$, doubled grade $\le30$; `involution_check.py 30 14` (a)). The vanishing does not extend beyond the strip.

Ruled out:
- **Involutions that keep one removed boson mode fixed** ($k$ fixed with $k'=k+s+1$ toggled, or $k'$ fixed with $k$ toggled). The fixed-$k$ blocks go negative for 6 of 7 edge classes tested, the fixed-$k'$ blocks for all 7.
  - Spinor: block $k=1$ is negative at doubled grade 9 (value −1), and block $k'=3$ at doubled grade 7 (value −1). Full table in `PROOF_POS.md` §7.3; check `involution_check.py` (b).
- **Block-local involutions.** At doubled grade 9 for the spinor, the 4 negative states of block $(m,k)=(3,1)$ must be matched with $(2,1)$, $(4,1)$ and $(4,2)$, using both toggle types (`involution_check.py` (c)). The cancellation is spread over all $m$, like $(1-1)^N$.
- **Product factorization in $X$.** $F_\nu(X)\,(-Xq^{1/2};q)_\infty^4$ had no negative coefficient for $\nu=(\tfrac12,\tfrac12,\tfrac12)$ up to grade 24. At grade 30 it has 3, and it never worked for other $\nu$ (`involution_check.py` (d)).
- Per the brief, the singlet line and $\delta\ge1$ were not attempted, since they were conditional on an involution.

## Most promising next step

1. **Test (S) further out.** This needs an $\mathcal S_k$ cache whose exact region covers $l_2>N$ (widen `positivity_scan/sk_region.py`'s region). A counterexample to (S) would rule out every involution or cohomology proof of Cor. 4 that respects SO(6).
2. **Look for the complex.** $\Psi_l$ is the $x^l$-slice of a parabolic BGG transform of the alternating pole sum. The cancellation looks like an Euler characteristic, not a local matching. A complex with terms $V_m^{\rm full}$ and cohomology in one degree would prove head positivity and (S) at once; compare the rank-up idea of `PROOF_A_B.md` §4.4.
3. Fallback for existence: Prop. 1 needs only $H_j\ge0$. This is a sum of heads, but it is equal to the head at the tight edge classes.

## Files

| file | what |
|---|---|
| `PROOF_POS.md` | statements and proofs (Prop. 1, Prop. 2, Lemma 3, Cor. 4, Prop. 5), obstructions, the involution search (§7), next step (§8) |
| `so6ser.py` | library: SO(6)-character power series in $q^{1/2}$ (dense weight arrays, exactness radius documented) |
| `residue.py` | library: $b(m,k)$ from Lemma 7.0 and $U_m^{(\delta)}$ |
| `explore_load.py` | loads the scan's own $\mathcal S_k$ cache (no data) |
| `reform_check.py` | check of Prop. 1 → `results/reform_check_n40.txt` |
| `residue_check.py` | check of Prop. 2, Lemma 3, Cor. 4 and obstruction 1 → `results/residue_check_G24.txt` |
| `debug_b.py` | $b(m,k)$ series against the defining products, numerically |
| `explore1.py`, `euler.py` | tight-class series to $n=70$ (`results/tight_series_n70.json`) and their Euler exponents |
| `explore_leibniz.py`, `explore_concav.py`, `w10_check.py` | obstructions 2, 3, 4 → `results/leibniz_n70.txt`, `results/concavity_n40.txt`, `results/w10_check_d23.txt` |
| `explore_s.py` | exploration of the $s$-grouping (superseded by `residue_check.py` (3)) |
| `vtable.py` | library: table of $[\chi_\nu]\pi\,b(m,k)$ and $V_m(\nu)$; pickled in `cache/` (regenerable, about 1 MB each; no need to commit) |
| `involution_check.py` | follow-up checks: strip vanishing, fixed-$k$ and fixed-$k'$ blocks, block table, $X$-factorization → `results/involution_check_G30.txt` |
| `probe_bgg.py` | Prop. 5 at non-dominant $\nu$ against the untruncated pole sum → `results/probe_bgg_G18.txt` |
| `probe_l3.py` | sign rule (S), exact region only → `results/probe_l3_n30.txt` |
