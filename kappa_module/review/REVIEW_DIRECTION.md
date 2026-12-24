# Direction review of kappa_module/ (2026-12-24)

Symbols: $\Lambda$ = SO(10) irrep. $\nu$ = degree with $\nu(x)=1$, $\nu(\theta)=\frac12$. $g=\Lambda_4-\Lambda_5$. Gap $=\nu-\langle\Lambda,(1,1,1,1,-1)\rangle$. Theorems C and D have gap 0 and $g=0,1$. Edge classes: $(0^5)$, $((\frac12)^4,\pm\frac12)$. Tags: proved / computed / argued / guessed.

## Verdict

1. The theorems are real, but the sector-by-sector route does not converge on the goal. It cannot reach the edge classes.
2. Do not do (a) next. It adds about 4 points of coverage and nothing at the edges.
3. (b) as formulated fails already at $\nu=2$ and $\nu=\frac52$.
4. I found a better candidate, (e): cohomology of one vector bundle on the 8-dimensional quadric at each fixed $n-1-\nu$. It treats all $\Lambda$ together, edges included.
5. In the region where (e) predicts a simple answer, the pole sum equals a Bott sum in every cell tested ($n\le25$). That region holds all of $A_n$ for $n\le16$. The vanishing theorem behind it is not proved and not directly tested.

## 1. Progress

Share of $A_n$ covered by the range theorem, P2, C and D together (computed, `cover.py`):

| $n$ | by multiplicity | by dimension | with all $g\ge2$ added |
|---|---|---|---|
| 10 | 75% | 99% | 77% |
| 12 | 65% | 99% | 68% |
| 15 | 48% | 97% | 51% |
| 20 | 24% | 88% | 28% |
| 25 | 13% | 80% | 17% |

- **Edge classes: nothing for $n\ge7$** (computed to $n=25$). The covered edge entries are the known small ones at $n\le6$.
- Only levels $n\le6$ are covered completely. The first gap is $((\frac12)^5)$ at $n=7$, $\nu=\frac72$.
- **The gap-0 sector can never help at the edges** (proved, one line). A singlet has gap $\nu$; the spinors have gap $\nu-\frac32$ and $\nu-\frac52$. So gap 0 means one $\nu$ each, at $n=1,3,6$.
- For any fixed $\Lambda$, gap 0 is a single $\nu$, hence finitely many $n$ (argued). The share at gap 0 falls from 60% ($n=10$) to 10% ($n=25$).

Bluntly: this strategy can go on for ever. Its lasting value is evidence for Conjecture K and the method of Theorem B.

## 2. Candidates

**(a) $g\ge2$ in the gap-0 sector.** Likely provable (guess: 60%). Buys no edge entry and no complete level. Skip it.

**(b) Words with relation letters.** Sensible as a picture, but it gives no handle in this form.
- If the level filtration came from words with level $\#\nabla+2\#\chi+\mathrm{maj}$, each $A_{\Lambda,\nu}(q)$ would be at most the free word count. This fails for 20 of 47 irreps with $\nu\le5$, and for all 13 with gap $>0$ (computed, `bword.py`).
- Smallest failures: the trace at $\nu=2$ sits at $n-1=4$, words give 2, and no relation acts there. The spinor at $\nu=\frac52$ sits at 5, words give 3 and 4.
- In Theorem D the removed term $q^3[r+2]_q-q^{2r+5}$ is not a positive polynomial at $r=0$ ($q^3+q^4-q^5$). So relation letters have no definite $q$-weight.
- One can define the filtration by order of vanishing instead. Then strictness is Conjecture K again (argued).
- I also tested the natural Spin(10)-covariant version: drop the zero mode $\kappa_0$, so that the holonomy is invariant without endpoint terms. The expected total is $\Lambda(16)\otimes U(L)^*$. It holds in every weight run for $\nu\le2$, and **fails at $\nu=\frac52$**: 177 against 176 at weight $((\frac12)^4,-\frac12)$, extra class at $n-1=6$ (computed mod $p$, `kext.py`, `kext2.py`).
- With $\kappa_0$ the totals are right in the weights I ran at $\nu=1,\frac32,2,\frac52,3$. This checks the module independently, without the slice.
- Single-filtration upper bounds, as in C and D: about 1500 $\mathfrak{gl}_3\times\mathfrak{gl}_2$-symmetric gradings tried (two random runs, may overlap). None is exact on both the $\nu=2$ trace and the $\nu=\frac52$ spinor; the best is off by 1 (computed, `search.py`).

**(c) Existence without $A_n$.** Right target, but I found no SO(9)-side argument. "Any invariant filtration is genuine" is free; the whole content is that its restriction is the string spectrum. $U(L)=U(L_0)\otimes\mathbb C[\nabla_{10}]$ fixes only the sum over $n$. Chance as a separate route: low (guess).
- New necessary conditions: two independent linear forms in $x_1$ are a regular sequence on $\mathcal H$ (argued, from normality). So $(1-yq)A$ on SO(9) and $(1-yq)^2A$ on SO(8) must be $\ge0$, graded by $\nu$. True for $n\le25$; wrong $\nu$-shifts fail (computed, `regseq.py`).
- Unforced: $(1-yq)^kA$ stays $\ge0$ up to $k=7$ and fails at $k=8$ ($n\le25$, `depth.py`). This is used in (e).

**(d) Edge classes of the module at $n=17$–$20$.** Not needed first. $n\le16$ already involves many strata at the edges. The $\nu$-refined $A_n$ is $\ge1$ on its support for $n\le25$ (computed; the notes had 18).

**(e) New: one bundle on the quadric $Q^8=SO(10)/P$ for each excess $E=n-1-\nu$.**
- By `PROOF.md` Prop. 2, $\mathcal H$ is the space of functions on $\{x_1\ne0\}$. So $\mathcal H_{n,\nu}=H^0(Q^8,\mathcal W_E(\nu))$ (argued).
- The fibre $\mathcal W_E$ is the part of the $Z_8$ Fock space with $\sum(\text{level}-1)=E$. It is finite-dimensional, and multiplying by $\phi$ is the twist by $\mathcal O(1)$. One $E$ therefore covers all $\Lambda$ and all $n$.
- Let $\chi$ be its Euler characteristic, a finite Bott sum. **Computed (`bott2.py`): $A_{n,\nu}=\chi_{n,\nu}$ in all 429 cells with $\nu>\max(0,\frac{n-7}2)$, $n\le25$, $E\le16$.** For $0<\nu\le\frac{n-7}2$ they differ, with both signs.
- The region $\nu>\frac{n-7}2$ contains 100% of $A_n$ for $n\le16$, **edge classes included**, and 96% at $n=25$ (singlet: 133 of 166).
- This fits the old kill of V5, whose first failure is at $n=8$: the first level where a cell with $\nu>0$ leaves the region (argued).
- Reasons to expect it (argued). The locus $x_1=0$ has codimension 8, so it contributes only from degree 7, at low $\nu$. The pass at $k=7$ and failure at $k=8$ in (c) fit $H^i=0$ for $1\le i\le5$ and some $H^6\ne0$. The likely place is $E=1$, $\nu=-4$ (so $n=-2$), where $A-\chi$ is minus one singlet.
- **Obstacle.** One needs $H^i=0$ for $i\ge1$ in the region. The Bott terms do cancel, so this is not automatic. It is a cousin of (V), but with one finite bundle instead of infinitely many strata.
- **It does not finish the goal alone.** The region's share falls with $n$. The rest needs the stratum $x_1=0$, perhaps by recursion on the order of vanishing of $x$ (guess).
- Chance that the vanishing is true: 70%. That it can be proved soon: 20% (guesses).

## 3. Framing

- "Every $n$" in Theorems C and D is true but misleading: each $\Lambda$ is treated at one $\nu$. State the table above and "no complete level beyond $n=6$" in `kappa_module/STATUS.md`.
- The notes say the edge classes are "not proved". They should say that the gap-0 sector cannot contain them.
- `SYM.md` §4 suggests the Theorem B argument may give exactness in all degrees at once. The $\nu=\frac52$ failure without $\kappa_0$ shows the direct covariant version does not.
- "How a relation enters the level count" suggests a word rule. The trace breaks that rule with no relation present.
- Root `STATUS.md` does not mention `kappa_module/`, and still says not to open a route that does not handle the two edge classes a priori. The sector work breaks that rule.
- Conjecture K$_\nu$ is stronger than $A_n\ge0$. The check to $n=80$ is not graded by $\nu$ and does not support it directly.
- All reviews are by AI agents, as the notes say. The refined pole formula rests on gap (L), so "module = pole sum" uses it as a definition.

## 4. Recommendation

**Do (e): test the vanishing directly at small $E$.**

- *Milestone (a few hours).* For $E=\frac12,1,\frac32,2$, then $\frac52,3$ if it fits in memory, compute every $H^i(Q^8,\mathcal W_E(\nu))$, $i=0..8$, irrep by irrep. Use relative Lie algebra cohomology of $\mathfrak p$ with the operators $f_b$ already in `kappa_module.py`. Take $1\le n\le12$, plus some $n\le0$, where $A\ne\chi$ already at $E\le2$ and higher cohomology must appear.
- *Controls.* $\sum_i(-1)^iH^i=\chi$, $H^0=\mathcal H$, and $c=0$ should break the vanishing somewhere.
- *Pass.* $H^i=0$ for all $i\ge1$ in every cell with $n\ge1$, $\nu>\frac{n-7}2$. Expected elsewhere: $H^i=0$ for $1\le i\le5$, and one singlet in $H^6$ at $E=1$, $\nu=-4$.
- *Refuted.* Any non-zero $H^i$, $i\ge1$, in the region. If their alternating sum is also non-zero there, Conjecture K$_\nu$ itself is false at that cell.
- *Then.* One session on a proof for all $E$, and one on the stratum $x_1=0$.
- *Stopping rule.* Stop if the milestone fails, or if those two sessions give no argument uniform in $E$. Then pause positivity again and write up Theorems A–D and the $\nu$-graded evidence. Do not go back to further sectors.

## Not checked

- The proofs of the theorems; I took the referee reports as given and only skimmed the files.
- The vanishing in (e). I tested Euler characteristics of the pole sum, not cohomology.
- The module beyond the few weights at $\nu\le3$ above. Ranks are mod one prime.
- Literature on (e). Nothing was searched.
- Whether $A=\chi$ in the region persists beyond $n=25$. Patterns in this project have broken at $n=34$.

Scripts: `review/scripts_direction/`. The repository was not changed.

---

# Author's response (2026-12-24)

The reviewer is an AI agent, not a human expert. The report above is unchanged except for the location of the scripts.

**Accepted.**
- *Main point.* The sector-by-sector route cannot reach the edge classes and stops being pursued. I reran `cover.py`: the coverage table is reproduced, and the singlet at $n=17,20$ has coverage 0.
- *(b) was wrong as I had formulated it.* The trace at $\nu=2$ breaks the word rule with no relation present.
- *(e) is the route followed.* Result in [`../BUNDLE.md`](../BUNDLE.md).
- *Framing.* Corrected in `STATUS.md`, `SYM.md` §4, `PROOF_ONEREL.md` and the root `STATUS.md`.

**Milestone: passed, and in a stronger form.** The report asked for small irreps at $E\le3$. The check covers every irrep: $E\le4$ for all $\nu$, and $E\le6$ for $\nu>0$. The predicted singlet in $H^6$ at $E=1$, $\nu=-4$ is there, and it is the only $H^6$ for $E\le4$. The control $c=0$ breaks the vanishing.

**Not settled.**
- The two follow-up sessions (a proof for all $E$; the locus $x_1=0$). A first attempt at the former gave no argument uniform in $E$ (`BUNDLE.md` §4).
- I did not rerun `kext.py`, `kext2.py`, `search.py`, `degen.py` or the $\nu=\frac52$ count 177 against 176. They are quoted as the reviewer's results. (`kext.py` needs `rank2.cpp` compiled to `librank2.so` in the same folder; run the scripts from there with `PYTHONPATH=../..`.)
