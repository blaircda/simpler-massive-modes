# Referee report on `PROOF_P2.md` (2026-12-22)

Third referee pass in this folder (first: [`REVIEW_RANGE.md`](REVIEW_RANGE.md), second: [`REVIEW_K3.md`](REVIEW_K3.md)). Scripts for this report are in `/tmp/claude-1000/s/418623423316/scratchpad/review3/` (scratch, not committed).

## Overall verdict

**Theorem P2: correct with repairs**, for dominant $(N;\lambda)$, given Lemma 1 and Props. 2, 3 of `PROOF.md` and `PROOF_RANGE.md` §0–§2.
- I found no error that breaks the argument. I re-derived every step by hand, and my own implementation of the rows agrees with the module and with the pole formula in every case tried.
- One statement *about* the result is false (F1), in `PROOF_P2.md` and in `STATUS.md`.
- The theorem as worded is false for non-dominant $(N;\lambda)$ (F2).
- One step is proved only for $k\le33$ (F3). I give the missing proof.

| part | verdict |
|---|---|
| Theorem statement | correct with repairs: "every $\lambda$" must be "every dominant $(N;\lambda)$" (F2) |
| header, "What it does not give" | **wrong** on the edge classes (F1) |
| §1, Lemma 1 | correct. The containment it cites is asserted, not proved, in `PROOF_RANGE.md` §2; short proof in F5 |
| §1, Lemma 2 | correct with repairs: the formulas hold for all $k$, but the text shows this only for $k\le33$ (F3) |
| §2, Lemma 3 | correct; one missing factor in the text (F8) |
| §3, Prop. 4 | correct, including $8_c$ at $h=\frac72$ and $h\ge\frac92$ |
| §4 | correct; the $8_c$ example needs $\max(0,\cdot)$ (F7) |
| §5 | correct, $h<1$ and $R\le2$ included |
| §6, Prop. 5 | correct with repairs: the displayed equation for $G$ is wrong at the $\delta$ points, with no effect on the result (F6) |
| §7 | correct; the threshold in $D$ is missing (F9). The finite computation looks avoidable (F5) |
| §8 | numbers and ranges reproduced. The *Control* has no script (F4) |
| §9 | fine as [argument]; not checked beyond $p=2$ |

## Findings

### Major

**F1. "At the edge classes $N=0,\frac12$ they vanish at every $n$" is false.**
- *Location*: `PROOF_P2.md`, "What it does not give", first bullet. Same claim in the `STATUS.md` State line: "it is zero at the edge classes".
- *Failing cases*, at $p=2$, multiplicity 1 each:
  - singlet, $N=0$, $D=4$, $n=5$;
  - $8_c$, $N=\frac12$, $D=\frac92$, $n=6$.
- *The author's own files say so*: `results/p2_lowN.txt` has `N=0: ... 4:1` and `N=0.5: ... 3.5:1`. `results/refined_H_n12.json` has `[5,0,[0,0,0,0],2,1]` and `[6,1,[1,1,1,-1],2,1]`. I also got both from `kappa_module.block`.
- *Fix*: "At the edge classes they vanish except for the singlet at $n=5$ and $8_c$ at $n=6$, so they vanish for $n\ge7$." The message that P2 says nothing about the hard edge problem survives.

### Moderate

**F2. The theorem is false for non-dominant $(N;\lambda)$, which "every $N$, every $\lambda$" includes.**
- There the multiplicity is 0, but the coefficient of $A$ need not be.
- *Failing cases* at $p=2$, checked with my count and with the author's `refined_poles.term`:

| $N$ | $\lambda$ | $D$ | $n$ | coefficient of $A$ |
|---|---|---|---|---|
| 0 | $35_v$ | 3 | 4 | $-1$ ($\lambda_1>N$) |
| 3 | $8_c$ | 6 | 10 | $-1$ (wrong parity) |
| $\frac72$ | singlet | $\frac{19}2$ | 14 | $-6$ (wrong parity) |

- The scripts drop these classes silently (`(lam[0]+N2)%2==0 and lam[0]<=N2` in `p2_module_check.py`). §7 and §8 do not say so.
- *Fix*: state it for dominant weights $(N;\lambda)$ of Spin(10), i.e. $\lambda_1\le N$ and $\lambda_i\equiv N$ mod 1, as `PROOF_RANGE.md` does. Mention the filter in §8.

**F3. Lemma 2 is proved only for $k\le33$, but the theorem claims every $n$.**
- The text says "These integrate in closed form. Checked exactly for $2\le k\le33$". No closed form is shown. $f_2/f_0$ is new here and is used in Prop. 5 for all $D$.
- *Fix* (derived independently, `lemma2_allk.py`). With $c=1$, $\phi=1$, $z=2$, $s=t+t^2$, integrating the flow gives

$$f_1=-\frac{t^2(1+t)}{(1+2t)^2},\qquad f_2=\frac{t^3(1+t)^2}{2(1+2t)^4},\qquad g_0=-\frac t{1+2t},\qquad g_1=\frac{t^2(3+4t)}{6(1+2t)^3}.$$

- An $x$ slot reads $[s^k]$ of $X_n=f_n\frac{1+t}{1+2t}$; an $S$ slot reads $[s^k]g_n$. With $\vartheta=s\,d/ds=\frac{t(1+t)}{1+2t}\frac d{dt}$ these are identities of rational functions, so they hold for every $k$:

$$X_1=\tfrac12(\vartheta-1)X_0,\qquad X_2=\tfrac1{24}(\vartheta-1)(\vartheta-2)X_0,\qquad g_1=\tfrac16(\vartheta-1)g_0.$$

- The flow equations, the factor $(1-\sigma)$ and both signs are right. So is $v\cdot P^2v=-(Pv)^2$ in the $xx$ part and in the $SS$ part ($-g_0g_1'+g_1g_0'$).

**F4. The *Control* in §8 is not in any script.**
- "Dropping or doubling the $f_2$ term makes the singlet at $h=3,4$ disappear": no `p2_*` file does this. Rule 3 of `CLAUDE.md` requires every claimed computation to be executed.
- The claim is **true**. My `control.py` gives multiplicity 0 at $h=3,4$ for $N=3,4,5$ with $f_2\times0$ and with $f_2\times2$, and 1 with the correct $f_2$. At $h=1,2,5$ nothing changes.
- *Fix*: add it to `p2_theorem.py` and to the stored output.

### Minor

**F5. Lemma 1: the containment is cited but not proved, and $N\ge3$ is not needed for it.**
- `PROOF_RANGE.md` §2 ("Families") asserts the list of $\Gamma_{f,b}$ without an argument. Lemma 1 only needs "lowest-$T$ part $\in$ list". A proof:
  1. The $T$-lowering part of $D_w$ is $w\cdot\partial_T$. So the lowest part $g_f$ satisfies $w\cdot\partial_Tg_f=0$ for all $w\in W=\mathrm{im}\,\slashed x_1$, and $g_f$ is a section of $\Lambda^fW$ over the null cone, times a polynomial in $y,S$.
  2. At $x_1$-degree $b$, with $W$ the $4$-dimensional isotropic space, that section space is the single irrep $(b-\frac f2;\Lambda^f4)$. Dominance forces $b\ge0,1,2,2,2$ for $f=0,1,2,3,4$.
  3. $D_w$ does not act on $x_1$ at leading order, so $K$ is graded by $b$. If $b=0$, then $D_wG=0$ for every $w\in8_c$, hence $ZG=0$. But $Z$ acts on the $T^0$ part by a nonzero multiple of (power of $z$) $+\frac12$(modes) $>0$. So $f=0$, $b=0$ is excluded.
- This uses neither $n\le3N+3$ nor $N\ge3$. At $p=2$ it gives exactly the table, with the right types and levels. The remarks on the two structures in $8_c$, $56$ and $28$ are right.
- *Consequence, optional*: Lemma 1 then holds for every $N\ge0$. Prop. 4's disjointness conditions also hold for every $N\ge0$ with $R\ge3$. So the finite computation in §7 could become a check instead of a step. This is my argument and has not been refereed. Support: my rows reproduce the formula for every dominant class with $N\le10$ and $D\le2N+15$ (1562 cases), small $N$ included.

**F6. Prop. 5: the displayed equation for $G$ is wrong at the $\delta$ points.**
- The product vanishes only on $J_S<k'<K-J_S$. The right side, a relation among the rows, vanishes at every point. For $J_S\ge2$ the two differ.
- *Failing case*: $N=3$, $h=3$ ($R=5$, $J_S=2$, $K=10$). At $k'=2$ the product is $2\beta\cdot(-3)\cdot\frac{5\cdot8}{(-3.25)(2.75)}\ne0$.
- *Fix*: write "product $=2\beta\kappa'+w(k')-w(K-k')$ up to the $\delta_{k',j}$ in $w$, which have $[\delta]_\infty=0$". The expansion at infinity and the solvability condition do not change.

**F7. §4, $8_c$ example.** $\lfloor\frac{h-3/2}2\rfloor+\lfloor\frac{h-9/2}2\rfloor$ is $1-1=0$ at $h=\frac72$, not 1. Each floor needs $\max(0,\cdot)$. With it the sequence $1,1,2,3,\dots$ is right.

**F8. Lemma 3, normalisation.** The displayed $x$-slot ratio is over $[s^k]t^2$, not over the lead. The ratio to the true lead is $-\frac1m$ times it. Without that factor, the next statement (limit $\tau^{m-1}$, removed by the shift) does not follow from the formula shown. `p2_theorem.py` has the factor (`-Rx(m,k)/m`).

**F9. §7, "beyond its first few terms".** The step from "zero up to $D=40$" to "zero for all larger $D$" needs the point from which the formula is linear plus period 2. It is $D\ge2N+5$ (set by $f=8$ in the $k=3$ term), so $D\ge10$ for every $N\le\frac52$. The checked range $11\le D\le40$ is then more than enough. Say so.

**F10. Wording.** `STATUS.md` §5 says "this is proved for all $N$ and $n$", and `K3.md` says "settled" and "**done**". Each should carry the conditions of the `PROOF_P2.md` header: it rests on `PROOF.md` and `PROOF_RANGE.md`, whose repaired text has not been refereed again.

## What I checked, and how

**By hand**
- *Lemma 1*: F5; $\ker\rho$ is exactly the intersection of the kernels, because each monomial has one fixed pole order; passing from $x_1$ to $v$ is harmless at subleading orders.
- *Lemma 3*: both closed forms for all $k$; dimension count and triangularity by level; the mixing function; $l+1\le R-1$ for every row used.
- *Prop. 4*: all eight degree bounds and parities; $|I|$; disjointness of poles and $\delta$'s; $Z-\Pi=\frac R2$; the extra condition at $h\ge\frac92$.
- *§4*: the prefactors at $k=2,3$; the numerators $1-\nu^2q^n$ do not contribute at $\nu^{N+2}$; $k=4$ starts at $\nu^{N+3}$.
- *§5*: $m_0$ as a function of $h$, for all $h$; the direction of the rank inequality; 28 at $h=3$ (no relations) and $h=4$ ($m_0=0$).
- *§6*: ordered sums and the diagonal; the shift $K=D+1$; symmetry, support, $\alpha$ and second moment of $a$; the single solvability condition and $\beta\ne0$; the telescoping identity with its ranges.

**Own scripts** (rows written from closed forms, no import of the author's row code)

| script | test | result |
|---|---|---|
| `myrows.py` | multiplicity from my exact rows, mixing included, against my own count of the pole terms; $N\le10$, $D\le2N+15$ | 1562 cases, 0 differences |
| `relcount.py` | Prop. 4 with the actual slot functions, $N\le9.5$, $h<15$, $h<1$ and $R<3$ included | 1290 cases; 1 difference, at the non-dominant $N=0$, $35_v$, $D=3$ |
| `lemma1.py` | the 7972 polar $T^0$ rows without a lead lie in the span of the listed rows, $N\le8$ | 435 blocks, 0 exceptions |
| `prop5.py` | every claim of §6 for $N\le14$ | holds; found F6 |
| `mod_new.py` | module at new classes, second prime: singlet at $N=5$ ($h=3,4,5$) and $N=6$ ($h=3$); $28$, $35_s$ at $N=5$; $8_c$ at $N=5.5$, $h=3.5$ | 9 classes, all equal to rows and formula |
| `lowbig.py` | module, rows and formula, $N\le\frac52$, up to $D=16.5$ | 203 classes, 0 differences |
| `lowh.py` | module at $N=3$–$5.5$, mostly $h<1$, $p=1,2$ | 210 classes, 0 differences |
| `pw.py` | every module kernel vector in 14 singlet blocks ($N=0$–$4$) against each exact row, with one constant fitted once | all rows vanish |

**Author's scripts re-run**: `p2_theorem.py` (all parts) and `p2_module_check.py zero`. Output identical to the stored files.
- No circularity or tautology found. Part 6 takes the relation counts from the predicted table, but part 3 tests that table against exact ranks.
- Quoted ranges and counts in §8 are correct. $h<1$ at $N\ge3$ was not tested against the module there; `lowh.py` does it.

## What I did not check
- `p2_module_check.py lowN` and `high`, and `p2_pointwise.py`, were not re-run. I used my own runs.
- All my module runs use the author's `kappa_module.py`. I did not write a second builder.
- The $T^1$ rows of the second structure, and the $28$ rows pointwise. For the $28$ I used an arbitrary constant in the $xx$ part of the $\Gamma_{2,2}$ row; §5 shows it cannot matter.
- `PROOF.md` Lemma 1 and Props. 2, 3, and the geometric facts in `PROOF_RANGE.md` §0, are used as given.
- Anything at $p\ge3$, including the suggestions of §9.

## Author's response (2026-12-22)

Each finding was checked independently before any change.
- **F1 accepted.** Both classes are in my own `results/p2_lowN.txt`, and `kappa_module.block` gives 1 for each. The claim is corrected in `PROOF_P2.md` and `STATUS.md`.
- **F2 accepted.** I reproduced $-1,-1,-6$ with `refined_poles.term`. The theorem is now stated for dominant $(N;\lambda)$, and §8 mentions the filter.
- **F3 accepted.** I integrated the flow separately and got the same $f_1,f_2,g_0,g_1$ and the same three identities. They are in the proof and in `p2_theorem.py 2`.
- **F4 accepted.** The control is now `p2_theorem.py 7`: multiplicity 1 with the correct $f_2$, 0 with it dropped or doubled ($h=3,4$; $N=3,4,5$).
- **F5 accepted**, and used as the proof of Lemma 1. I rechecked it against `PROOF_RANGE.md` §1. One wording change: $Z$ sees the power of $z$, which is $a+\frac12\#S$. The small-$N$ computation stays a step of the proof; the possible shortcut is only a remark.
- **F6–F10 accepted.** For F9, second differences of each pole term vanish from $D=2N+5$ on for every $N\le\frac52$, as you say.
- **Scripts.** The main ones are copied to `review/scripts_p2/`. Run them from there with `PYTHONPATH` set to `kappa_module/`.
