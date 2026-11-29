# positivity_proof — toward an all-orders proof that the pole-sum heads are non-negative

Started 2026-11-27 as a side session of the orchestrator. Parent: [`../STATUS.md`](../STATUS.md) (Conjecture C); the evidence is in [`../positivity_scan/`](../positivity_scan/STATUS.md). The proof note is [`PROOF_POS.md`](PROOF_POS.md). Files are written only in this folder.

**Status: positivity is not proved.** Two exact reformulations are proved and checked. They reduce the tight cases to explicit alternating sums of manifestly positive Fock-type products. Four natural routes to positivity are ruled out by explicit counterexamples.

The follow-up search for a sign-reversing involution did not find one (section below). It rules out involutions that keep a removed mode fixed, and block-local involutions. It proves Prop. 5 (what the alternating sum is at every SO(6) weight). It proposed a sign rule (S) that any such proof would also have to establish.

**Correction 2026-11-29 (orchestrator, after the step-back review):** (S′) is not new content: by Corollary D it is $A_n\ge0$ on three walls of the dominant chamber, implied by head positivity and covered by P80 to $n=80$. See [`../review/REVIEW.md`](../review/REVIEW.md) §2.2.

**Update 2026-11-29.** (S) is **refuted** (data run, $n=19$). Prop. 5 is corrected: the BGG sign is $\epsilon(w)=(-1)^j$, not $-1$, and the derivation is now written out (`PROOF_POS.md` §7.1). The statement an involution or cohomology proof must establish is (S′): $(-1)^jG_N(\lambda')\ge0$ on the BGG image, i.e. $\Psi_l\ge0$ as a full SO(6) character. (S′) was found post hoc. Its pre-registered test on a new region (Tier F to $n=46$, full ball) **passes**: 0 violations among 68 354 image cases, 29 933 of them new (below).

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
- **Prop. 5 (corrected 2026-11-29).** The full alternating sum $\Psi_l=\sum_m(-1)^mq^{ml}V_m^{\rm full}$, taken as an SO(6) character, has two kinds of component.
  - At dominant $\nu$ ($\nu_1\le l$) it equals the edge heads.
  - At every other regular $\nu$ it equals, by parabolic BGG, $\det(w)\,G_l(\lambda')=(-1)^j\,G_l(\lambda')$. Here $G_l(\lambda')$ is the untruncated pole sum, and $w$ moves the $x$-coordinate $l+3$ of $(l,\nu)+\rho_8$ from position 0 to position $j$ of $\lambda'+\rho_8$:
    - $j=1$: $l_3'=l+1$, $\epsilon=-1$;
    - $j=2$: $l_4'=l+2$, $\epsilon=+1$;
    - $j=3$: $|l_5'|=l+3$, $\epsilon=-1$ (for $\nu_3<0$, $w$ includes a paired sign change, with determinant $+1$).
  - Every other class with $l_2'>l$, including all with $l_3'\le l$, is outside the BGG image and does not enter $\Psi_l$. The first version said "$\epsilon=-1$ in the main case", which is $j=1$ only.
  - Checks:
    - `probe_bgg.py 18 18`: 216 of 216 non-dominant $(l,\nu)$ agree to doubled grade 18 (`results/probe_bgg_G18.txt`). Its code always used $\det(w)$, but all of its non-zero cases were $j=1$.
    - `check_bgg_sign.py` (`results/check_bgg_sign.txt`, 2026-11-29): 11 weights, $j=1,2,3$ at $2l=1,2,3$ and both signs of $\nu_3$ for $j=3$. It builds $w$ explicitly and checks $\det(w)=(-1)^j$. The residue route ($\Psi_l(\nu)$ from `../data_run/tight.py --which custom`, run by `run_psi_sign.sh`) equals $\det(w)G_l(\lambda')$ from the $\mathcal S_k$ builds at every compared level: **PASS**. Examples: $j=2$, $\Psi_{1/2}(\tfrac92,\tfrac92,\tfrac12)=+2=+G$ at $n=19$; $j=3$, $\Psi_{1}(6,6,-6)=1=-G(5,5,5,-4)$ at $n=46$.

Observed:
- **Sign rule (S): $G_N(\lambda)\le0$ whenever $l_3(\lambda)>N$. REFUTED** (data run, pre-registered test, `../data_run/STATUS.md`).
  - The counterexample is at $n=19$: $N=\tfrac12$, $\lambda=(\tfrac72,\tfrac72,\tfrac52,\tfrac12)$, $G=+2$ (per pole $k=2..7$: $+2,-42,+74,-44,+14,-2$). It was recomputed independently with `../sk_fast.py`.
  - It is a $j=2$ class, where the corrected Prop. 5 gives $\Psi_{1/2}(\tfrac92,\tfrac92,\tfrac12)=+G=+2\ge0$.
  - The original evidence (`probe_l3.py 70 30`: 1 819 negative, 0 positive, 1 096 zero) came from the $n_{\max}=70$ cache region. That region allowed only doubled $l_2\le3$ for $2N=1$ at $n=19$.
- **(S′), post hoc (data run 2026-11-28):** $(-1)^jG_N(\lambda')\ge0$ on the BGG image ($2N\ge1$), i.e. $\Psi_l\ge0$ as a full SO(6) character.
  - Data run: 0 violations among 100 929 image cases (Tier W, $n\le60$, $\Delta=16$) and 14 352 (Tier F, $n\le30$).
  - Pre-registered test on a new region (Tier F to $n=46$): **PASS**, with 0 violations among 68 354 image cases, 29 933 of them new (below).
  - Equivariance does not forbid an involution. But the fixed points of any involution would also carry $(-1)^jG_l(\lambda')$. **A proof by involution or cohomology would have to prove (S′) as well.** ~~(S′) is new and is not implied by head positivity.~~ **Correction (review 2026-11-29):** by Corollary D ([`../review/REVIEW.md`](../review/REVIEW.md) §2.2), $(-1)^jG=A_n(\mu)$ at an explicit dominant wall weight $\mu$, so (S′) is implied by head positivity and adds no constraint.
- **Strip vanishing.** $\Psi_l(\nu)=0$ exactly for $l<\nu_1\le l+2$, and $\Psi_l\ge0$ at all 29 dominant $\nu$ ($2l\le4$, $\nu_1\le3$, doubled grade $\le30$; `involution_check.py 30 14` (a)). The vanishing does not extend beyond the strip.

Ruled out:
- **Involutions that keep one removed boson mode fixed** ($k$ fixed with $k'=k+s+1$ toggled, or $k'$ fixed with $k$ toggled). The fixed-$k$ blocks go negative for 6 of 7 edge classes tested, the fixed-$k'$ blocks for all 7.
  - Spinor: block $k=1$ is negative at doubled grade 9 (value −1), and block $k'=3$ at doubled grade 7 (value −1). Full table in `PROOF_POS.md` §7.3; check `involution_check.py` (b).
- **Block-local involutions.** At doubled grade 9 for the spinor, the 4 negative states of block $(m,k)=(3,1)$ must be matched with $(2,1)$, $(4,1)$ and $(4,2)$, using both toggle types (`involution_check.py` (c)). The cancellation is spread over all $m$, like $(1-1)^N$.
- **Product factorization in $X$.** $F_\nu(X)\,(-Xq^{1/2};q)_\infty^4$ had no negative coefficient for $\nu=(\tfrac12,\tfrac12,\tfrac12)$ up to grade 24. At grade 30 it has 3, and it never worked for other $\nu$ (`involution_check.py` (d)).
- Per the brief, the singlet line and $\delta\ge1$ were not attempted, since they were conditional on an involution.

## Pre-registration (S′), Tier F to $n=46$ (written 2026-11-29 10:40, before the run)

(S′) was found post hoc on the data run's Tier W ($n\le60$, $\Delta=16$) and Tier F ($n\le30$, full ball). This run tests it on a region not examined before. The statement, region, criterion and report were fixed here before the build was launched.

**Object.** As in `../data_run/STATUS.md` (S): for a level $n$, a spin $2N\in\mathbb Z_{\ge0}$ and a signed SO(8)$'$ dominant weight $\lambda'$ (doubled $c=(c_0,c_1,c_2,c_3)$) with $l_2'>N$, the untruncated pole sum $G^{(n)}_N(\lambda')=\sum_{k\ge2}(-1)^k\,\mathrm{mult}_{\lambda'}[q^{n-kN}]\mathcal S_k$, with $\mathcal S_k$ the formula of `../sk_fast.py`.

**BGG class.** Put $x=2N+6$ and $y=(c_0+6,c_1+4,c_2+2,c_3)$ (doubled $\lambda'+\rho_8$). The class is $j\in\{1,2,3\}$ if $|y_j|=x$, else "not in the image". This is `jclass` of `../data_run/analyze_S.py`: $j=1\Leftrightarrow l_3'=N+1$, $j=2\Leftrightarrow l_4'=N+2$, $j=3\Leftrightarrow|l_5'|=N+3$.

**Statement (S′).** For every case with $2N\ge1$ and $j\in\{1,2,3\}$: $(-1)^j\,G^{(n)}_N(\lambda')\ge0$.

**Region.** Tier F: `../data_run/s_rule.py --nmax 46 --delta full --twoNmin 0` (whole exact ball, every class, no window), unmodified. Every case it writes to `results/F46_cases.tsv.gz` is exact. If the build cannot reach $n=46$, the largest $n$ reached is reported, with the scaling.
- **New region** (the evidence this run adds): cases with $31\le n\le46$ that are **not** in `../data_run/results/W60_cases.tsv.gz` or `../data_run/results/P80_cases.tsv.gz`, i.e. not examined by any earlier run. Counts are reported for the new region and for all of $n\le46$.

**Counterexample.** Any case with $2N\ge1$, $j\in\{1,2,3\}$ and $(-1)^jG<0$. It is reported and characterised, not patched:
- every violation at its level and class, and whether it persists at the next levels;
- an independent recomputation with `../sk_fast.py` (`../data_run/verify_n0_case.py`) where the size allows;
- its per-pole terms.

**Reported.**
- `../data_run/analyze_S.py results/F46_cases.tsv.gz`, unmodified (totals per spin, $l_3$ vs $N$, $j$).
- Per level: count, negative, zero and positive for $j=1,2,3$ and "not in image", for $2N\ge1$ and for $N=0$ separately. The same counts on the new region.
- Consistency: F46 restricted to $n\le30$ equals `../data_run/results/F30_cases.tsv.gz` case by case. Every F46 case also present in W60 or P80 has the same $G$.

**Secondary (not part of the pass criterion).**
1. $N=0$: the same sign test, reported separately. Prop. 2 and Prop. 5 assume $l>0$, so $N=0$ is outside their proof.
2. Positives outside the image (no prediction): an exploratory description of where they sit, labelled as exploratory. Their sign does not enter $\Psi_l$.
3. *Addendum, written 10:46, after the build was launched (10:40) but before it had written any case or level output.* Let $p=\#\{j\in\{1,2,3\}:|y_j|>x\}$ be the chamber of a class outside the image ($p=0\Leftrightarrow l_3\le N$). The old data shows a sign by chamber (exploratory, from `../data_run/results/W60_cases.tsv.gz`):
   - $p=2$: 33 720 cases with $2N\ge1$, all $G>0$;
   - $p=3$: 1 757 cases, all $G<0$;
   - $p=1$: mostly $G<0$, but with 3 517 positives from $n=31$, e.g. $(2N;c)=(1;9,9,3,3)$, $G=+10$;
   - F30 ($n\le30$) had no $p=1$ positive, which is why it looked clean there.

   **Secondary hypothesis (X):** for $2N\ge1$ and classes outside the image with $p\in\{2,3\}$, $(-1)^pG\ge0$. Reported on the new region with the same counts. A violation is reported, not used to change (S′).

## Results (S′), Tier F to $n=46$ (run 10:40–12:06, 2026-11-29)

**RESULT (S′): PASS.** There are 0 violations among the 68 354 exact BGG-image cases with $2N\ge1$ and $n\le46$ (full ball). **29 933 of them are in the new region** ($31\le n\le46$, in neither W60 nor P80). On every one of them the sign of $G$ is $(-1)^j$, or $G=0$.

- Run: `run_F46.sh` called `../data_run/s_rule.py --nmax 46 --delta full --twoNmin 0`, unmodified, and reached $n=46$.
  - The $\mathcal S_k$ build ($k=2..91$) took 5 122 s, and the whole run 5 149 s. Peak RSS was 1 260 MB, well under the 3.5 GB guard.
  - The data-run estimate was about 1.2 h; the actual time was 1.4 h. The $\mathcal S_2$ step took 624 s, against 74 s in the F30 run.
- Outputs: `results/F46_cases.tsv.gz` (every exact case with $l_2>N$, 375 864 lines), `results/F46_S.jsonl.gz`, `results/F46_P.jsonl`, `results/F46_analyze.txt` (`../data_run/analyze_S.py`, unmodified), and `results/F46_report.txt` (`analyze_F46.py`, the pre-registered report).
- The same build gives (P) for $n\le46$: PASS. It also gives the old (S): FAIL, with 36 693 positive cases, 15 097 of them $j=2$ and 21 596 outside the image. That (S) fails is already known.

Totals, $n\le46$, full ball. Here $p$ is the chamber outside the image, and $p=0\Leftrightarrow l_3\le N$:

| class | count | $G<0$ | $G=0$ | $G>0$ | min | max |
|---|---|---|---|---|---|---|
| $2N\ge1$, $j=1$ ($\epsilon=-1$) | 38 335 | 31 963 | 6 372 | **0** | $-71\,550\,858$ | 0 |
| $2N\ge1$, $j=2$ ($\epsilon=+1$) | 28 123 | **0** | 13 026 | 15 097 | 0 | $15\,327\,533$ |
| $2N\ge1$, $j=3$ ($\epsilon=-1$) | 1 896 | 246 | 1 650 | **0** | $-8\,774$ | 0 |
| $2N\ge1$, $p=0$ ($l_3\le N$) | 127 127 | 16 678 | 667 | 109 782 | $-51\,965\,176$ | $32\,621\,382$ |
| $2N\ge1$, $p=1$ | 97 033 | 95 759 | 3 | 1 271 | $-47\,741\,544$ | $10\,563\,947$ |
| $2N\ge1$, $p=2$ | 20 325 | 0 | 0 | 20 325 | 1 | $9\,769\,486$ |
| $2N\ge1$, $p=3$ | 185 | 185 | 0 | 0 | $-4\,607$ | $-1$ |
| $N=0$, $j=1$ / $j=2$ / $j=3$ | 3 785 / 16 484 / 4 770 | 3 357 / **0** / 1 084 | 428 / 6 267 / 3 686 | **0** / 10 217 / **0** | | |
| $N=0$, $p=0$ / $1$ / $2$ / $3$ | 1 035 / 16 450 / 19 188 / 1 128 | 902 / 11 303 / 0 / 968 | 49 / 572 / 1 519 / 160 | 84 / 4 575 / 17 669 / 0 | | |

New region only ($31\le n\le46$, not in W60 or P80):

| class ($2N\ge1$) | count | $G<0$ | $G=0$ | $G>0$ |
|---|---|---|---|---|
| $j=1$ | 14 286 | 12 966 | 1 320 | **0** |
| $j=2$ | 14 867 | **0** | 6 640 | 8 227 |
| $j=3$ | 780 | 60 | 720 | **0** |
| $p=0$ | 36 863 | 7 478 | 299 | 29 086 |
| $p=1$ | 48 744 | 48 281 | 0 | 463 |
| $p=2$ | 10 534 | 0 | 0 | 10 534 |
| $p=3$ | 38 | 38 | 0 | 0 |
| $N=0$: $j=1$ / $j=2$ / $j=3$ | 1 760 / 10 861 / 3 091 | 1 664 / **0** / 561 | 96 / 3 759 / 2 530 | **0** / 7 102 / **0** |

Per level, $2N\ge1$, as (count/neg/zero/pos). The full tables, including $N=0$ and the new region per level, are in `results/F46_report.txt` §6.

| $n$ | $j=1$ | $j=2$ | $j=3$ | $p=1$ | $p=2$ | $p=3$ |
|---|---|---|---|---|---|---|
| 30 | 870/701/169/0 | 471/0/285/186 | 8/0/8/0 | 1670/1670/0/0 | 174/0/0/174 | – |
| 34 | 1282/1062/220/0 | 843/0/445/398 | 29/0/29/0 | 2890/2878/0/12 | 433/0/0/433 | – |
| 38 | 1812/1531/281/0 | 1383/0/647/736 | 78/5/73/0 | 4683/4638/0/45 | 920/0/0/920 | 3/3/0/0 |
| 42 | 2475/2126/349/0 | 2128/0/897/1231 | 170/22/148/0 | 7205/7089/0/116 | 1736/0/0/1736 | 16/16/0/0 |
| 46 | 3294/2866/428/0 | 3115/0/1194/1921 | 326/62/264/0 | 10630/10377/0/253 | 3004/0/0/3004 | 50/50/0/0 |

- **$j=3$ becomes non-trivial here.** In F30 all 19 $j=3$ cases with $2N\ge1$ were zero. In F46 the first negative appears at $n=35$, and there are 246 by $n=46$, all negative, as $\epsilon=-1$ requires.
- **$N=0$ (secondary):** 0 violations among 25 039 image cases (15 712 new).
- **Consistency** (`F46_report.txt` §5):
  - F46 restricted to $n\le30$ equals `F30_cases.tsv.gz` case by case (47 971 cases; none missing, none extra, none different).
  - The 197 792 cases shared with W60 or P80 have identical $G$.
- **Secondary (X): PASS.** Outside the image with $2N\ge1$, $p=2$ gives $G>0$ in all 20 325 cases, never zero, and $p=3$ gives $G<0$ in all 185. The new region has 10 534 and 38 such cases, with 0 violations.
- **Residue route vs pole route:** `check_bgg_sign.py`, re-run with F46 available: PASS (11 weights, $j=1,2,3$).

**Exploratory: positives outside the image (no prediction; they do not enter $\Psi_l$).**
- $p=2$ is always positive, and $p=3$ always negative; see (X).
- $p=1$ is negative apart from 1 271 positives with $2N\ge1$, the first at $n=31$, $(2N;c)=(1;9,9,3,3)$, $G=+10$.
  - **Every one of them sits within two steps of the $j=2$ wall.** In doubled units, $x-y_2\in\{2,4\}$ (1 168 and 103 cases), i.e. $l_4\in\{N+1,N\}$.
  - The non-positive $p=1$ cases spread over $x-y_2=2,\dots,16$.
- $p=0$ ($l_3\le N$) has both signs throughout, with no chamber rule.
- So, empirically, outside the image the sign follows $(-1)^p$ except on a thin layer of $p=1$ next to the $j=2$ wall. This is a description, not a claim.

## Most promising next step

1. **(S) is refuted, and (S′) is now pre-registered evidence to $n=46$ (full ball).** A counterexample to (S′) would still rule out every involution or cohomology proof of Cor. 4 that respects SO(6). Going further with the full ball costs about 1.4 h at $n=46$, and it grows steeply with $n$.
2. **Look for the complex.** $\Psi_l$ is the $x^l$-slice of a parabolic BGG transform of the alternating pole sum. The cancellation looks like an Euler characteristic, not a local matching. A complex with terms $V_m^{\rm full}$ and cohomology in one degree would prove head positivity and (S′) at once; compare the rank-up idea of `PROOF_A_B.md` §4.4.
   - The chamber signs outside the image ($(-1)^p$ for $p=2,3$, and for $p=1$ away from the $j=2$ wall) suggest the full $\mathcal G_N$ has a Weyl-chamber sign structure in the $x$-insertion position. A complex should explain that too.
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
| `probe_l3.py` | sign rule (S), exact region only (superseded: (S) refuted by the data run) → `results/probe_l3_n30.txt` |
| `check_bgg_sign.py` | Prop. 5 sign $\det(w)=(-1)^j$: explicit $w$, residue route vs pole route for $j=1,2,3$ → `results/check_bgg_sign.txt` |
| `run_psi_sign.sh` | runs `../data_run/tight.py --which custom` (unmodified) at the 9 new weights of `check_bgg_sign.py` → `results/psi_*.npz` |
| `run_F46.sh` | pre-registered (S′) run: `../data_run/s_rule.py --nmax 46 --delta full --twoNmin 0` and `analyze_S.py`, unmodified, with a 3.5 GB memory guard → `results/F46_*`, `logs/F46*`; $\mathcal S_k$ tables in `../../data/large/sk_tables/S46_full.json.gz` (git-ignored) |
| `analyze_F46.py` | pre-registered report: per class ($j$, chamber $p$) and level, new region, (S′) and (X) violations, consistency with F30/W60/P80 → `results/F46_report.txt` |
