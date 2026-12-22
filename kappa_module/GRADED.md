# The $\Delta$-graded restriction, and the link to Beisert–Bianchi–Morales–Samtleben (2026-12-22)

**Status: observations with exact finite checks, and short arguments. Not reviewed.** Papers used:
- BBMS: [hep-th/0310292](https://arxiv.org/abs/hep-th/0310292).
- MS04: Morales, Samtleben, [hep-th/0411246](https://arxiv.org/abs/hep-th/0411246).
- MvS: Movshev, Schwarz, [hep-th/0404183](https://arxiv.org/abs/hep-th/0404183).

What is theirs and what is ours is said in each section. The earlier work on it here is [`../bbms_lift/`](../bbms_lift/STATUS.md) (B1–B7), whose notation is used: $\varphi(V_\Lambda x^\Delta)=x^\Delta\,\mathrm{Res}^{SO(10)}_{SO(8)\times SO(2)_J}V_\Lambda$ at $y=1/x$. $r_n(x)$ is the chiral level-$n$ content with the factor $8_v+8_s$ removed, graded by oscillator number.

Write $A_n(x)$ for the refined pole sum, with $x$ marking $\nu$. So $A_1=1$, $A_2=10x$, $A_3=54x^2+16x^{3/2}$.

## 1. The refined pole sum is a $\Delta$-graded lift [verified, $n\le18$]

$$\varphi\big(x\,(A_n(x)-x^2A_{n-1}(x))\big)=r_n(x).\qquad(\mathrm G)$$

- Our $\nu$ is the $\Delta$ of BBMS, up to the overall factor $x$. Nothing is fitted.
- *From BBMS:* the rule $\Delta-J=\nu$ (2.17), the lift at levels 1–10 (App. B), and the all-level generating function in $SO(8)\times SO(2)$ form (C.5), which is the right side of (G). They do not prove that an SO(10) lift exists at every level (`../bbms_lift/` B5 does).
- *Ours:* the closed form for the lift. It equals their published tables at all levels 1–10, every irrep and every $\Delta$, up to one global choice of chirality (literature subagent's comparison, rerun here).
- $n\le12$: direct (`graded_lift_check.py`, `results/graded_lift.txt`). Controls fail: other chirality (from $n=3$), $x$ or $1$ in place of $x^2$ (from $n=2$).
- $13\le n\le18$: through the window lift of `../bbms_lift/`, which satisfies $\varphi=r_n$; the difference is in the kernel of $\varphi$ (`graded_window_compare.py`, `graded_kernel_check.py`).
- In this range every coefficient of $A_n(x)$ on dominant weights is at least 1. So positivity holds with the grading for $n\le18$.
- At $x=1$, (G) is the ordinary statement $\mathrm{Res}\,A_n=R^9_n$. For all $n$, (G) itself is **not proved**.

The question "does the pole-sum uplift carry the BBMS grading?" is therefore answered yes, in this range.

## 2. Relation to the window lift [verified, $n\le18$]

`../bbms_lift/` chose its lift by two conditions: the BBMS unitarity bound $\Delta\ge b(\Lambda)$, and an upper cutoff $\Delta-b\le8$ that was put in by hand to make it unique. That lift has negative multiplicities from $n=19$.

- For $n\le13$ it is equal to the pole sum, term by term.
- At $n=14$ the pole sum has one term with $\Delta-b=10$. The difference is $-x\,K$, one copy of the kernel element $K=\sum_k(-1)^k\Lambda^k(10)x^k$.
- For $n\le18$ the pole sum satisfies the BBMS bound with no upper cutoff ($\Delta-b$ runs from 0 to 12).

So the pole sum is the BBMS lift without the artificial cutoff. The SYM spectrum also rejects the window lift, see §7. This supports the reading in `../bbms_lift/` B6 that the cutoff caused the negative terms.

## 3. What the grading does to non-uniqueness [argument, uses B2]

The kernel of $\varphi$ is the principal ideal $(K)$ (B2, proved). A non-zero multiple of $K$ covers at least 10 units of $\nu$, because $K$ starts at $x^0$ and ends at $x^{10}$, both with coefficient 1.

- **Corollary 1.** Take families with $A_1=1$, satisfying (G), with $0\le\nu\le n-1$ at level $n$. For $n\le10$ there is only one. *Proof.* At the first level where two of them differ, $\varphi$ of the difference is 0, so it spans at least 10 units of $\nu$, but only $n-1\le9$ are available.
- **Corollary 2.** If $\mathcal H$ satisfies (G) up to level $n\le14$, then $\mathcal H_m=A_m$ for all $m\le n$. *Proof.* $\mathcal H$ lives in $0\le\nu\le n-1$. At $\nu\le3$ all classes have $p\le2$ or are empty, so `PROOF_P2.md` gives $\mathcal H=A$ there. A difference then has $\frac72\le\nu\le n-1$, a span below 10 for $n\le14$.

Without the grading, uniqueness stops at $n=6$. Beyond these ranges, two graded lifts can differ, by multiples of $K$ only.

## 4. A target with no alternating sum

Forget $J$ and keep $p=\nu-J$, i.e. set $\phi=1$. Then (G) reads

$$A_n\big|_{\phi=1}=\sum_{i\le n}x^{2(n-i)-1}\,r_i(x).$$

- On the module side, $\mathcal H_n|_{\phi=1}$ is a finite-dimensional space of polynomials in the transverse modes $x_m^i,S_m^a$. The claim is that its graded Spin(8) character is this **manifestly positive** sum.
- As a generating function, with $F(q,x)=\prod_{m\ge1}\det_{8_s}(1+xq^mg)/\det_{8_v}(1-xq^mg)$:

$$\sum_nq^n\,\mathrm{ch}\,\mathcal H_n\big|_{\phi=1}=\frac{F(q,x)-1}{x\,(1-qx^2)\,(8_v+8_s)}.$$

- The factor $x^2$ is the weight of $x_1^-$. So the direct comparison is: $\mathcal H_n/x_1^-\mathcal H_{n-1}$ should have character $r_n(x)/x$, the string states at level $n$.
- It is equivalent to $\mathcal H_n=A_n$ for $n\le14$ (given §3), and weaker beyond. It is verified for $n\le12$, because $\mathcal H_n=A_n$ there.

## 5. Why the super-Yang–Mills algebra appears [argument, formal at one step]

Use supercharacters (spinor classes with a minus sign). Let $N(x)=1-10x+16'x^{3/2}-16x^{5/2}+10x^3-x^4$. By B4 (proved), $\varphi(N)=x(x^2-1)(8_v-8_s)$.

- Let $q\to1$ in $\sum_nq^nr_n(x)=(F-1)/(8_v-8_s)$. For $|x|<1$ and unitary $g$, $(1-q)\log F\to\sum_kk^{-2}\,\psi^k[x(8_v-8_s)]$. Where this is negative, $F\to0$ and

$$\sum_nr_n(x)=\frac{-1}{8_v-8_s}=\varphi\Big(\frac{x(1-x^2)}{N(x)}\Big)\qquad\text{(Abel sum)}.$$

- By (G), the left side is formally $\varphi\big(x(1-x^2)\sum_nA_n(x)\big)$. Cancelling gives $\sum_nA_n=1/N$, which is Conjecture S for the pole sum.
- *What is missing for a proof:* (G) for all $n$; the sum over $n$ and $\varphi$ do not commute automatically, because $y=1/x$ is outside the region where $1/N$ converges as a series in $x$; and $\varphi$ only sees things modulo $K$.
- Numerically the Abel sum and $x(1-x^2)/N$ agree to 6 digits at three torus points (`abel_check.py`).

## 6. The same series in $\mathcal N=4$ SYM letters [known]

This is not new. It is eqs. (3.2)–(3.3) of MS04, for maximal SYM in any dimension $d$: the one-letter function is $1-Z_S/(1-t)^d$, and $Z_S$ is our $N$. The algebraic reason is MvS, Theorem 9: for $d\ge2$ the truncated algebra is (up to completion) free on the $d$-dimensional SYM letters. I rechecked $d=4$.

Under $SO(10)\supset SO(4)\times SO(6)$, with full characters (`letters_check.py`),

$$N(y)=\prod_{\mu=1}^4(1-y\,v_\mu)\;\big(1-f(y)\big),$$

in positive counting, where $f$ is the one-letter partition function of free $\mathcal N=4$ SYM graded by bare dimension. So

$$\mathrm{ch}\,U(\mathfrak L)=\frac1{\prod_\mu(1-y\,v_\mu)}\cdot\frac1{1-f(y)}$$

counts **open words** in the $\mathcal N=4$ letters, times four translations. Single-trace operators are cyclic words in the same letters. So Conjecture S says: one chiral half of the string, summed over all cumulative levels at fixed $\Delta$, is counted by open words. This reading was not found in the papers above, nor in the papers citing them (search over titles, abstracts and citations only).

## 7. The SYM spectrum selects this lift [verified, $\Delta\le12.5$]

BBMS (3.14) conjecture that the free $\mathcal N=4$ single-trace spectrum equals the string spectrum:

$$Z_{\rm SYM}-Z_{\rm BPS}=T\cdot\sum_\ell X_\ell(x)^2,$$

with a fixed factor $T$ and the SO(10) lifts $X_\ell$ of the two chiral halves. They tested it to $\Delta=10$. `sym_spectrum_check.py` tests it as a full SO(10) character at random torus points mod $2^{61}-1$.

| lift inserted | levels used | first failure |
|---|---|---|
| pole sum | $\le18$ | none up to $\Delta=12.5$ |
| pole sum | $\le10$ | $\Delta=10$ (higher levels are missing) |
| window lift of `../bbms_lift/` | $\le13$ (equal to the pole sum) | $\Delta=11$ (higher levels are missing) |
| window lift of `../bbms_lift/` | $\le14$ | $\Delta=2$ |

- Both lifts have the correct SO(9) restriction and the correct $\Delta$-graded restriction. Of the two, only the pole sum fits the SYM spectrum.
- So the pole sum is not an arbitrary choice among the uplifts, as far as tested. That (3.14) allows only one lift is not proved.
- This test does not use Conjecture S or Conjecture K.

## 8. Reading the level $n$ off a word [verified in part, $\nu\le\frac92$]

Conjecture S says nothing about $n$. None of the papers above defines $n$ on SYM words. The literature subagent proposed:

$$n-1=\#\nabla+2\,\#\chi+\mathrm{maj}(\text{word}),$$

with maj the graded major index. `maj_rule.py` compares this statistic on free words in $\nabla,\chi$ with the refined pole sum, power by power in $q$ (`results/maj_rule.txt`):

| irreps with $\nu\le\frac92$ | number | rule |
|---|---|---|
| relations of $\mathfrak L$ do not change the multiplicity | 21 | exact in 20; the exception is the trace $\nabla\cdot\nabla$, at $n=5$ instead of 3 |
| relations change the multiplicity | 12 | not applicable as it stands |

- Controls: weight 1 or 3 for $\chi$ is exact in 5 of 16 irreps ($\nu\le\frac72$), against 11 of 16 with weight 2.
- All 20 exact cases saturate the BBMS bound: $\nu=\langle\Lambda,\xi\rangle$, $\xi=(1,1,1,1,-1)$.
- *Theorem A is the two-row case.* $[N+p,p]_q-[N+p,p-1]_q$ is the sum of $q^{\rm maj}$ over standard tableaux of shape $(N,p)$, by the hook formula. So the rule is proved there (`PROOF_ALLP.md`), for all $N\ge p\ge1$.
- With $\nabla$ alone the rule fails for every shape with three or more rows (checked for $\nu\le7$). In the exact cases above, words with $\chi$ supply what is missing.
- *Done since:* [`PROOF_HOOK.md`](PROOF_HOOK.md), Theorem C, proves the rule for all $\Lambda=(l_1,l_2,l_3,m,m)$ at $\nu=l_1+l_2+l_3$, for every level, for the module and for the pole sum. These are the 20 exact irreps of the table and their continuation to all $\nu$ (refereed once).
- *With one relation:* [`PROOF_ONEREL.md`](PROOF_ONEREL.md), Theorem D (refereed once). For $\Lambda=(l_1,l_2,l_3,m+1,m)$ the rule holds after subtracting $q^3[r+2]_q-q^{2r+5}$ for each word with $r$ letters into which the relation at $\nu=\frac52$ is put. This one term covers all $r+1$ positions.
- *Open:* the same for the other relations, and for the traces.

