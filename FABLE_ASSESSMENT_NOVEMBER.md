# Assessment — November 2026

Written 2026-11-10 by Claude (Fable 5), after reading `CLAUDE.md`, the root and subdirectory `STATUS.md` files, `PREVIOUS_EFFORTS.md`, `LITERATURE_SEARCH.md`, and the scripts in `so10_uplift/` and `uplift_structure/`.

The assessment includes new computations. Their scripts and outputs are in [`pole_sum/`](pole_sum/STATUS.md). Nothing else in the repository was changed, and nothing is committed.

## 0. Orientation: the problem, the two halves, and the S-steps

This section restates what the project's own files say, so the rest can be read without them. Nothing in it is new. "S$N$" means section S$N$ of `uplift_structure/STATUS.md`.

### The problem

- $r^9_n$ is the SO(9) content of string level $n$ after dividing out $44+84+128$. $R^9_n=\sum_{i\le n}r^9_i$ is the cumulative sum.
- An **uplift** at level $n$ is a non-negative SO(10) character $A_n$ with $\mathrm{Res}\,A_n=R^9_n$. The goal is to show one exists for every $n$.
- Uplifts are far from unique (from $n=7$). So the question is whether the set of uplifts is non-empty, not which one is right.

### The Regge induction (S5)

The main line since October builds $A_n$ from $A_{n-1}$.
- **Trajectory.** $T$ raises the first label of every SO(10) irrep by one: $V_\lambda\mapsto V_{\lambda+e_1}$. Applying $T$ at each level carries an irrep along a Regge trajectory (spin $+1$ per level).
- **What $T$ does to the restriction.** $\mathrm{Res}\,T(A)=\mathrm{Res}\,A+S(\mathrm{top}\,A)$. Here $\mathrm{top}\,A$ is the part of $\mathrm{Res}\,A$ at maximal spin, and $S$ raises its spin by one. So continuing every trajectory one step supplies $S(\mathrm{top}\,A_{n-1})$ towards the new level $r^9_n$.
- **Residual and heads.** What level $n$ still needs is $\rho_n=r^9_n-S(\mathrm{top}\,A_{n-1})$. The induction is $A_n=T(A_{n-1})+E_n$, where the **heads** $E_n$ are new SO(10) irreps that start new trajectories and must restrict to $\rho_n$.

One step of the induction therefore needs two separate things.

| | statement | what kind of question |
|---|---|---|
| **half (a)** | $\rho_n\ge0$: continuing the old trajectories never overshoots level $n$ | about SO(9) multiplicities |
| **half (b)** | $\rho_n$ is the restriction of some non-negative SO(10) character $E_n$ | about SO(10): the same lifting problem as the original, for a smaller character |

If both hold at every $n$, existence follows by induction from $A_1=1$.

### The logic behind half (a)

1. **Reduction (S6, proved).** Along any Regge induction, $\mathrm{top}\,A_{n-1}\le r^9_{n-1}$. So half (a) follows from **Regge monotonicity**, $r^9_n(\nu+e_1)\ge r^9_{n-1}(\nu)$ for every weight $\nu$. This is a statement about the string spectrum alone; SO(10) and the choice of uplift have dropped out.
2. **Starts (S16).** Fix a shape $\mu$ (the last three labels) and follow spin $N$ and level $n$ up together. The multiplicity counts SO(9) trajectories that have started by spin $N$. The **start** at spin $N$ is the increase, $r^9_n(N,\mu)-r^9_{n-1}(N-1,\mu)$. Regge monotonicity says every start is $\ge0$. All starts are coefficients of one function $Q(q,y)$, built from the light cone.
3. **Poles (S15, S17).** $Q$ has a pole for each oscillator $\alpha^+_{-k}$, i.e. for each direction $T_k$ (spin $+1$, level $+k$). Each residue $R_k$ is an explicit positive Fock space. $R_1$ is the **plateau**: the total number of trajectories of a given shape (the Regge limit, S15).
4. **Bands (S17, S18).** Pole $k$ only matters below spin about $n/k$. Above $n/3$ only pole 2 contributes and the starts equal one positive Fock space, $\hat Q$. That is the theorem of S18.
5. **Open.** Spin below $(n-1)/3$, where the starts are alternating combinations of the $R_k$.

### The logic behind half (b)

There is no analogue of step 1: half (b) does not reduce to an SO(9) statement.
- A lift is fixed by one choice per irrep (its last label $l_5$), and local rules for that choice fail (S11).
- S11–S14 studied which choices the ILP makes: restrict $l_5$ to its extreme values, repair the negatives that remain, and count how many "repair levels" are needed. The restricted form held for $n\le33$ and failed at $n=34$.
- S15 found that in the Regge limit the heads can be read off an SO(8) Fock space, $Z_8$, but not at finite $n$.
- So half (b) is known only as an ILP result, level by level, for $n\le40$.

### The S-steps at a glance

| step | content | serves | standing |
|---|---|---|---|
| S1 | the number of irreps in an uplift is the same for every uplift; fibre sizes fixed by $R^9_n$ | set-up | proved |
| S2 | fibres are coupled; restriction is injective within a fibre | set-up | proved |
| S3 | the stored "canonical" uplift maximises $\sum c\,l_1$; uplifts differ by Euler-class moves | set-up | data ($n\le24$, $n\le16$) |
| S4 | the kernel of restriction is the ideal $(\delta)$: existence is a class-level question, chirality is not part of it | set-up | theorem |
| S5 | the Regge induction; it runs for every rule tried | both halves | data ($n\le40$ via S12) |
| S6 | half (a) follows from Regge monotonicity; monotonicity proved for the bosonic string (arc space of the null cone) | half (a) | lemma proved; superstring case open |
| S7 | plethystic log of the spectrum; arc-space models of the superstring ruled out | search for a model | negative result |
| S8 | structure of the heads: unique to $n=8$, they multiply, directions $T_2$ and $T_w$, no $T_3$ | search for a model | data |
| S9 | comparison with GMSZ: their support rule and shift relations hold; column moves are monotone | half (a), context | data |
| S10 | Basile–Markou read and checked; it gives no injection | half (a), context | negative result |
| S11 | half (b) by extremal $l_5$ and a level recursion | half (b) | held to $n=33$, **failed at 34** |
| S12 | lifting $R^9_n$ directly fails at 34; the induction itself runs to $n=40$ | half (b); existence | data |
| S13 | repair levels and their onsets | half (b) | data; superseded |
| S14 | where the repairs sit (the "transition region") | half (b) | data; superseded |
| S15 | the Regge limit in closed form; $Z_8$ lifts it | half (a); hint for (b) | derived from the light cone |
| S16 | the function $Q(q,y)$ of starts; monotonicity within 22 of the top | half (a) | exact computation |
| S17 | residues $R_k$ at every pole; starts are $T_2$-monotone, not $T_3$ | half (a) | derived; checked $k\le5$ |
| S18 | Regge monotonicity for spin $\ge(n-1)/3$ | half (a) | **theorem** |

`bbms_lift/` (B1–B7) is a separate, closed line: the BBMS grading does not select a positive uplift.

### Where this assessment fits

Steps S15–S18 are the half (a) column: they describe the SO(9) starts. Section 3 below takes the same poles and residues and lifts them to SO(10), which turns them into a formula for the heads, i.e. into a candidate answer to half (b). If that formula is right, the induction is no longer needed as a two-step argument: the heads are simply written down.

## 1. Bottom line

1. **The project has not yet proved existence at all orders, and before this assessment it had no theory of half (b).** The all-orders theorems so far (S4, S6, S15, S17, S18, B2, B5) are about the kernel, the grading, and the SO(9) input $r^9_n$. Every SO(10) statement beyond those is an ILP result for $n\le40$.
2. **The S15–S18 method was the right turn, but it was applied only to the SO(9) side.** Applied to the SO(10) side it gives the trajectory heads $E_n$ in closed form.
3. **New conjecture, tested here: the heads are an explicit alternating sum over Regge poles of positive SO(8) characters.** With it, an uplift is written down with no ILP and no selection rule.
   - All poles, every spin $N\ge\tfrac12$: reproduces a valid uplift for all $n\le20$. The ILP is left only SO(10) singlets, and the same sum gives their number too. So for $n\le20$ the uplift is entirely closed-form.
   - First three poles, in the region where only they contribute ($5N>n-3$): valid for all $n\le40$.
   - This is *not* yet validated on the bulk of the $n=40$ data. At $n=40$ the three-pole region holds 3.0% of the heads (16 358 661 of 543 600 351). See section 3.6.
4. **If the conjecture holds, existence reduces to two explicit statements**: an identity (the restriction is $R^9_n$) and a positivity (the truncated pole sums are $\ge0$). Half (a), the ILP, the repair levels and the choice of rule all drop out.
5. **Recommended route**: make the pole sum the main line. First validate it to $n=40$ with a faster implementation, then prove the identity, then attack positivity. Details in section 4.

## 2. Status against the goal

Goal: for every $n$, a non-negative SO(10) character restricting to $R^9_n$.

**What is solid.**
- Existence for $n\le40$, with every uplift verified by restriction.
- The kernel of restriction is $(\delta)$ (S4). So existence is a class-level question. This closed the uniqueness and chirality detours for good.
- The BBMS window is not an existence vehicle (B6). That line was closed properly, with a pre-registered test.
- S15–S18: closed forms for the top of the SO(9) spectrum, from the light cone, reading no data. S18 is a real theorem.

**Where the gap was.**
- Half (a) needs Regge monotonicity of $r^9_n$. It is proved for spin $\ge(n-1)/3$ only.
- Half (b), liftability of $\rho_n$, had no theory at all. It was an ILP at each level, and its outcome depends on the rule and on past choices.
- S11–S14 tried to get a theory of half (b) by describing ILP output (extremal lifts, repair levels, onsets, extrapolations to $n\sim100$). The $l_5$-extremal pattern held to $n=33$ and broke at $n=34$. This is the trap `PREVIOUS_EFFORTS.md` warns about, and S12 says so itself.
- S15–S18 escaped the trap by going back to first principles. But they describe $r^9_n$, which is GMSZ's problem. They say nothing about which SO(10) irreps to create. S15 came closest ($Z_8$), and its correction note explains why it is not a finite-$n$ lift.

So the project was converging on a proof of an SO(9) statement (Regge monotonicity), with the SO(10) half still open behind it.

## 3. New analytical results

Notation. An SO(10) class is $\lambda=(N;\lambda_8)$ with $N=l_1$ and $\lambda_8=(l_2,\dots,l_5)$ a weight of $SO(8)'\subset SO(2)\times SO(8)'\subset SO(10)$; dominance is $l_2\le N$. On the SO(9) side $\nu=(N,\mu)$ with $\mu$ an SO(7) weight, as in S15. $D=n-N$.

### 3.1 The uplift problem in parabolic coordinates

Interlacing says

$$\mathrm{Res}\,V_{(N;\lambda_8)}=\bigoplus_{M=l_2}^{N}\big(M,\ \mathrm{Res}^{SO(8)'}_{SO(7)}\lambda_8\big).$$

So in the coordinates that S15–S18 use for SO(9), restriction is the SO(8)$'\to$SO(7) branching, slice by slice in spin. For a Regge induction with heads $E_n$, let $H_n(N)=\sum_{M\ge N}E_n(M;\cdot)$, an SO(8)$'$ character. Then, away from the edge $l_2=N$, the starts of S16 are

$$s_n(N)=\mathrm{Res}^{SO(8)'}_{SO(7)}\big[H_n(N)-H_{n-1}(N)\big].$$

Two consequences.
- Half (b) is a family of SO(7)$\to$SO(8)$'$ lifting problems, one per $(n,N)$, tied together by $E_n(N)=H_n(N)-H_n(N+1)\ge0$. Every closed form for the starts is therefore a *candidate closed form for the heads*, once it is lifted to SO(8)$'$.
- The lone 7's that S17 noticed in the residues $R_k$ ($k\ge2$) are exactly what the extra differences repair. See 3.3.

### 3.2 SO(9): the multi-Regge hierarchy is one exact pole expansion

Write $c(z)=(8_v+8_c)(z)$, $s(z)=(8_v+8_s)(z)$ for the light-cone characters with $z$ the SO(2)$_{12}$ fugacity, so $c\,s=256(z)$. Let

$$\vartheta(z)=\prod_{k\ge1}(1-q^{k-1}z)(1-q^k/z),\qquad \Theta(z)=\prod_{k\ge1}\frac{1}{\det_6(1-q^kg)}\cdot\frac{\prod_{w\in4}\vartheta(-z^{1/2}x^w)}{\vartheta(z)}.$$

Using $\prod_{w\in4}(1+z^{1/2}x^w)=z\,c(z)$, the whole light-cone generating function (ground states times oscillators) is $(1-z)\Theta(z)/z$. So, with $K$ the Koszul transform of S15,

$$\sum_{n\ge1}q^n\,K(r^9_n)=\det{}_7(1-z^{-1}g)\;\frac{(1-z)\,z^{-1}\,\Theta(z)-c(z)}{256(z)}.$$

$\Theta$ is quasi-periodic:

$$\Theta(q^2z)=q\,\Theta(z).$$

(From $\vartheta(qz)=-z^{-1}\vartheta(z)$: the four fermion factors give $z^{-2}$, the boson factor gives $qz^{2}$.)

**Proposition A (proof sketch, not yet written out or checked independently).** For every $N\ge0$, the coefficient of $z^N$ on the left is minus the sum over $k\ge1$ of the residues of $z^{-N-1}M(z)$ at $z=q^{-k}$, where $M$ is the $\Theta$ term.
- The $c(z)/256(z)=1/s(z)$ term has only negative powers of $z$ when expanded for $|z|>1$.
- By quasi-periodicity, on circles between the poles $|\Theta|$ grows like $|z|^{1/2}$ and the prefactor falls like $|z|^{-2}$. So the contour at infinity vanishes for $N\ge0$.
- At each order in $q$ only finitely many poles contribute, so the sum is finite.

In the notation of S17, with $R_k$ the positive Fock spaces found there:

$$s(D,N;\mu)=\sum_{k\ge2}(-1)^k\,\mathrm{mult}_\mu\,[q^{\,D-(k-1)N}]\;c_k\,R_k,\qquad c_k=\frac{q^{(k-1)(k-2)/2}}{(1-q)\cdots(1-q^{k-2})}.$$

What this gives.
- **All bands at once.** $c_kR_k$ starts at order $q^{e_k}$ with $e_k=\lfloor k/2\rfloor+1$, so pole $k$ enters exactly when $n-kN\ge e_k$. That reproduces every onset in S16–S18: one pole for $3N>n-2$ (S18, with the half-step for spinors), two for $4N>n-3$ (S17's "$3N-D\ge-2$"), and so on. The band-by-band excess bounds are not needed.
- **GMSZ's open problems.** The support rule and the shift relation (3.32), with its sharp range, become statements about the lowest energy of each $\mu$ in the explicit Fock spaces $R_k$. That looks like a provable theorem and a publishable one.
- **Half (a) is positivity of one alternating series.** Successive terms differ by a shift of $N$ in grade. So for $N\gg\sqrt n$ the terms fall geometrically and the first two should control the sign. For $N\lesssim\sqrt n$ there is real cancellation, and termwise arguments cannot work. That regime needs the modular (Cardy/circle-method) expansion of the same function.
- The natural home for this is the theory of meromorphic Jacobi forms and Appell–Lerch sums (Zwegers, arXiv:0807.4834; Dabholkar–Murthy–Zagier, arXiv:1208.4074). These two references are from memory; I did not run the literature skill.

Evidence for Proposition A beyond the sketch: the onsets match S16–S18 exactly, and the SO(10) tests of 3.4 restrict correctly with up to 19 poles contributing, which could not happen if the SO(9) expansion were wrong. A direct check against `q_spin_D22.json` for all $k$ is still worth doing.

### 3.3 SO(10): every pole lifts to SO(8)$'$

Restriction to SO(9) multiplies the SO(9) Koszul transform by $(1-z^{-1})$, and cumulation in $n$ by $1/(1-q)$. At the pole $z=q^{-k}$ their product is $(1-q^k)/(1-q)$. Since $1/\det_7(1-q^jg)=(1-q^j)\,\mathrm{Res}\,1/\det_{8_v}(1-q^jg)$, this factor is exactly what turns the lone 7's of $R_k$ into SO(8)$'$ vectors. Define

$$\mathcal S_k=q^{e_k}\,\frac{(1-q^{k-1})(1-q^k)}{1-q}\prod_{j\ge1,\ j\ne k}\frac{1}{\det_{8_v}(1-q^jg)}\;\Phi_k,$$

$$\Phi_k=\prod_{1\le m<k/2}\det{}_{8_c}\big(1+q^{k/2-m}g\big)\cdot\big[8_v+8_s\big]_{k\ \mathrm{even}}\cdot\prod_{i\ge1}\det{}_{8_s}\big(1+q^{k/2+i}g\big).$$

**Lemma B (exact, elementary).** $\mathrm{Res}^{SO(8)'}_{SO(7)}\,\mathcal S_k=\dfrac{1-q^k}{1-q}\,c_k\,R_k$ for every $k\ge2$, and $\mathcal S_1=0$.

**Each $\mathcal S_k$ is a genuine SO(8)$'$ character.** Indeed $\mathcal S_k=c_k\,\mathcal J_k$ with

$$\mathcal J_k=q^{p_k}\,\frac{\prod_{j=2}^{k}(1-q^j)}{\prod_{j=1}^{k-1}\det_{8_v}(1-q^jg)}\ \prod_{j>k}\frac{1}{\det_{8_v}(1-q^jg)}\ \Phi_k .$$

The first fraction is the Hilbert series of the jet scheme $J_{k-2}(Q_8)$ of the null cone in $\mathbb C^8$: vectors $y_1,\dots,y_{k-1}$ in grades $1,\dots,k-1$ with the first $k-1$ coefficients of $Y(t)\cdot Y(t)=0$. It is a complete intersection by the same theorem of Mustaţă that S6 uses. So the object S6 found for the bosonic string (the arc space of a null cone) reappears here, in SO(8)$'$, truncated at the pole number.

Two cases written out.
- $k=2$: $\mathcal S_2=q^2(8_v+8_s)\cdot\mathbb C[Q_8]\cdot\prod_{j\ge3}\det_{8_v}(1-q^jg)^{-1}\prod_{j\ge2}\det_{8_s}(1+q^jg)$, with $\mathbb C[Q_8]=\sum_kq^k[k,0,0,0]$ the functions on the null cone of a mode-1 vector. It restricts to $(1+q)\hat Q$.
- $k=1$: this pole belongs to $A=E/(1-y)$, not to the heads. Its residue is S15's $Z_8$.

Reading: $SO(8)'$ is the light-cone SO(8) conjugated by $k$ units of spectral flow in SO(2)$_{12}$. In sector $k$ the oscillators $\alpha^+_{-(j+k)},\alpha^i_{-j},\alpha^-_{-(j-k)}$ sit together at grade $j$ and form an $8_v$. Odd $k$ has half-integer fermion modes and no ground-state degeneracy, even $k$ has integer modes and ground states $8_v+8_s$.

### 3.4 Conjecture: the heads in closed form

**Conjecture C.** There is a Regge-inductive uplift $A_n=\sum_{j\ge0}T^j(E_{n-j})$ whose heads are, for all $n\ge1$, all $N\ge0$ and all classes with $l_2\le N$:

$$E_n(N;\lambda_8)=\delta_{N,0}+\sum_{k\ge2}(-1)^k\,\mathrm{mult}_{\lambda_8}\,[q^{\,n-kN}]\,\mathcal S_k .$$

Multiplicities are taken on conjugation classes, and components of $\mathcal S_k$ with $l_2>N$ are dropped. The sum is finite ($n-kN\ge e_k$).

In generating-function form, before truncation, $E(q,y)=\sum_{k\ge2}(-1)^k\mathcal S_k/(1-q^{k-1}y)$ with $y$ marking $N$ and $q$ marking $D$.

**Tests** (scripts in `pole_sum/`; they read $r^9$ only to run the induction and build $\mathcal S_k$ from the formula). In every test the heads in the stated region are *set equal* to the formula. "Pass" means all four of:
- the truncated pole sum has no negative class;
- $\rho_n$ minus the restriction of the forced heads is $\ge0$, and has *no support left* at the forced spins;
- the remainder lifts (ILP, max-height);
- $\mathrm{Res}\,A_n=R^9_n$ is asserted at every level.

| poles used | forced region | range | result |
|---|---|---|---|
| $k=2$ | $3N\ge n-\tfrac32$ | $n\le40$ | pass (21 353 heads at $n=40$) |
| $k\le3$ | $4N\ge n-2$ | $n\le40$ | pass (1 711 528 heads at $n=40$) |
| $k\le3$ | one step wider | — | fails at $n=5$, as it must: pole 4 is needed |
| $k\le4$ | $5N>n-3$ | $n\le40$ | pass (16 358 661 heads at $n=40$) |
| all | every $N\ge\tfrac12$ | $n\le20$ | pass; what is left to the ILP is only SO(10) singlets |
| all, $N=0$ | singlet line | $n\le20$ | pass: singlet heads $=1+{}$pole sum |

- Singlet heads for $n=1..20$: 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 4, 1, 4, 3, 10, 8, 20, 20. At $n=20$ the pole sum gives 24 122 of the 24 142 heads and the other 20 are these singlets.
- So for $n\le20$ the uplift is completely closed-form: every head, singlets included, is given by the formula.

**Chiralities.** The SO(7) residues do not fix the chirality of the three kinds of spinor in $\Phi_k$ (ground states, flipped low modes, high modes). At class level only relative chirality matters. I tested variants against the data:
- ground states opposite to the high modes: fails at $n=6$ (where the heads are unique);
- low modes the same as the high modes: fails at $n=8$;
- the choice written above ($8_s$, $8_c$, $8_s$) is the only one that survives, and from $n=9$ on it has no freedom left.

This is three bits fitted at $n\le8$. It should be derived, not fitted.

### 3.5 What the formula explains

Several empirical facts in S8–S17 become consequences.
- **$T_2$ is a direction** (S8): pole $k=2$ makes the heads at spin above $n/3$ exactly $T_2$-periodic.
- **$T_w=(e_1+e_2,+3)$ is a direction**: it is $T_2$ times multiplication by the highest-weight component of $y_1$ in $\mathbb C[Q_8]$. The null cone is a domain, so this is injective. Its SO(9) shadow is GMSZ's $m$-shift (S9).
- **No $T_3$ direction** (S8, S17): pole 3 enters with a minus sign.
- **The vacuum exemption and GMSZ's gap**: $\mathcal S_2$ starts at $q^2$, and the vacuum is the separate $\delta_{N,0}$ term.
- **Heads multiply but form no finite algebra** (S8): they are a string Fock space, summed over flow sectors.
- **$Z_8$ is right in the limit but not at finite $n$** (S15): it is the $k=1$ term only.
- **No finite repair pattern** (S13): the number of poles that matter at spin $N$ grows like $n/N$.
- **Rule dependence** (S5, S8): the ILP rules were choosing among lifts. The pole sum is one specific uplift, the same at every level.

### 3.6 What is not established

- **Range.** The full formula is tested to $n=20$. The $n=40$ tests cover three poles, which is 3.0% of the heads at $n=40$. The project has already seen a pattern hold to $n=33$ and break at $n=34$. The low-spin terms are the ones with heavy cancellation, and they are untested beyond $n=20$.
- **Positivity.** Nothing proves the truncated sums are $\ge0$. Only the one-pole band is manifestly positive.
- **The restriction identity.** It holds numerically. The proof needs Proposition A, Lemma B, and control of the truncation $l_2\le N$ (the dropped terms should be the BGG reflections of the kept ones).
- **The singlet line and the "$+1$".** Checked to $n=20$, and not derived.
- **The chiralities** are fitted (3.4).
- **Proposition A** is a sketch.

## 4. Routes forward

In order.

**Step 1. Validate Conjecture C on the largest data (days).**
- The scratch code multiplies full weight sets in pure Python and stops near $n=20$. Rewrite $\mathcal S_k$ with the dominant-weight exp–log recurrence already in `so10_uplift/derive_r9.py`. Then run all poles to $n=40$, and to 44 with regenerated data.
- Fix the success criterion first, as in B6: no negative class, zero remainder, for every $n\le40$; stop at the first failure and document it.
- If it fails at some $n$, the failure is informative: either positivity fails (then test $A_n\ge0$, which is all that existence needs), or the identity fails (then the truncation rule is wrong).
- Identify the resulting uplift among the stored ones for $n\le11$ (is it the max-height one after $n=8$?).

**Step 2. Write Proposition A as a theorem (days).**
- It is short, it subsumes S16–S18, and it answers two of GMSZ's open problems. Check it against `q_spin_D22.json` pole by pole.
- This is the first piece I would write up for publication, together with S15.

**Step 3. Prove the restriction identity (I).**
- Ingredients are in 3.6. This is an identity, so it should yield.
- The main point to settle is whether the untruncated pole sum has the BGG reflection symmetry of an SO(10) character.

**Step 4. Positivity (II). This is now the whole existence problem.** Four lines, cheapest first.
- (a) *Two poles.* $[q^g]\mathcal S_2\ge[q^{g-N}]\mathcal S_3$ on classes with $l_2\le N$, for $4N\ge n-2$. An inequality between two explicit Fock-type characters; look for an injection. A proof here extends "existence of the top of the uplift" from spin $n/3$ to spin $n/4$ and shows whether an injective mechanism exists at all.
- (b) *Spin $\gtrsim\sqrt n$.* Bound the tail of the alternating series by its first terms. Needs effective growth bounds on $\mathcal S_k$, which are standard for Fock spaces.
- (c) *Spin $\lesssim\sqrt n$.* Modular transformation and the circle method, with effective constants, plus a finite check. Heavy, but standard technology, and the data to $n=40$ may already cover the finite part.
- (d) *Structural.* An alternating sum over spectral-flow sectors is what the character of an irreducible module looks like when it is resolved by Fock modules. If $E$ is the Euler characteristic of a complex with cohomology in one degree, positivity is free. Kronecker's identity $\sum_kt^k/(1-q^ky)\propto\vartheta(yt)/(\vartheta(y)\vartheta(t))$ suggests the sum may also close into theta quotients. This is speculative, but it is the route that would explain *why* SO(10) appears.

**Step 5. Things to check cheaply along the way.**
- Does the pole-sum uplift carry BBMS's $\Delta$? The sector number and the grade are two extra labels. If it is a graded lift in the sense of B5, that fixes a representative modulo $K$, which is what `bbms_lift/` lacked.
- Chirality: Conjecture C is class-level. A chirality-resolved version would be a statement about selection, which `PREVIOUS_EFFORTS.md` rightly set aside; do not start there.

**What to stop.**
- The repair-level programme (S11–S14) and any further description of ILP output.
- More ILP rules, and the every-uplift form of the Regge conjecture.
- Band-by-band excess bounds (the "next band" item in `uplift_structure/STATUS.md`): Proposition A replaces them.
- Per-level Regge monotonicity of $r^9_n$ as a *prerequisite*. With Conjecture C, half (a) of this induction is automatic ($\rho_n=\mathrm{Res}\,E_n\ge0$). Monotonicity becomes a by-product worth proving for its own sake.

## 5. Project structure

What works well and should stay.
- The integrity rules in `CLAUDE.md` are followed in practice: derivation scripts read no baseline data, corrections are recorded where the claim was made, and obstructions are documented.
- Pre-registering a test before running it (B6).
- Separating `so10_uplift/` (evidence) from `uplift_structure/` (exploration).
- Runtime tables for every script.

What I would change.

1. **A claims ledger.** One table in the root `STATUS.md`: claim, status (theorem / proved modulo standard facts / verified to $n=\dots$ / conjecture / retracted), range, script. At present "proved", "holds on the data" and "extrapolates to" sit in the same nested bullets and the reader has to work out which is which. S18 and the $n\le33$ extremal pattern look alike on the page.
2. **Root `STATUS.md` is one bullet with eighteen sub-bullets.** Restructure it as: goal; proved at all $n$; verified (with range); conjectures; closed lines; next. Three sections are stale: "Established (as of 2026-09-30)", the root "Open / next", and "Open / next" in `so10_uplift/STATUS.md`.
3. **Split `uplift_structure/STATUS.md` (794 lines).** Keep it as the dated notebook. Move results that survive into the ledger. Mark S11, S13 and S14 as superseded at their headings, not only in correction boxes.
4. **Write the theorems as standalone proof notes** (S4, the S6 lemma, S15, S18, B2, B5, and Proposition A). These are the publishable units. Writing them out is also the real test of "proved": the S18 proof is currently a numbered list inside a status file.
5. **A small shared library.** `load_R9` lives in `regge_stress.py` and twenty scripts import it from there. `regge_modes.py` runs its whole computation on import. `q_spin.py`, `q_top_end.py`, `q_multi_regge.py` and `regge_limit.py` each carry their own Fock-space and CRT code. One module for Fock spaces with fugacities, Weyl decomposition and data loading would remove most of it. My scripts in `pole_sum/` have the same weakness.
6. **A few pinned tests.** $r^9_n$ for $n\le5$, $N_n$, the unique heads $E_n$ for $n\le8$, the first terms of $\hat Q$ and $\mathcal S_2$. Enough to catch a broken refactor.
7. **Data.** `r9_to32.json` is contained in `r9_to40.json` (21 MB committed for 15 MB of content). The $n\le44$ results in `results/*_44.txt` came from data that no longer exists. Add one regeneration command with checksums, and say in the ledger which results depend on uncommitted data.
8. **A glossary.** "Baseline", "canonical", "max-height", and "max-height induction" are four different uplifts, and after this note there is a fifth.
9. **Apply the largest-data rule to every structural claim before it enters the status file**, including the one in this document.

## 6. Reproducing the tests

From the repository root (runtimes on this machine):

```bash
bin/sage-run pole_sum/heads_band1.py --nmax 40
```

```bash
bin/sage-run pole_sum/heads_band2.py --nmax 40
```

```bash
bin/sage-run pole_sum/heads_all_poles.py --nmax 40 --kmax 4
```

```bash
bin/sage-run pole_sum/heads_all_poles.py --nmax 20
```

```bash
bin/sage-run pole_sum/singlet_line.py 20
```

They take about 1, 4, 4, 4 and 7 minutes. Outputs of the runs quoted above are in `pole_sum/results/`.

## 7. Review, 2026-11-26 (Claude Opus 5.5)

A second reading of this document, with the scripts in `pole_sum/` re-run. The analysis holds up in the main. The points below are corrections or sharpenings; none changes the recommended route.

**Overstatements to correct.**
- Section 1, item 2 says the method "gives the trajectory heads in closed form". That is Conjecture C, not a result. Item 3 states it correctly.
- Lemma B is labelled "exact, elementary", but no proof is written down. It is checked directly only for $k=2$ (`heads_band1.py` test (1)); for $k\ge3$ it is checked only through the SO(10) induction tests.
- Section 3.2 and Step 2 say Proposition A "answers two of GMSZ's open problems". It rewrites them. The support rule also needs the lowest coefficient of each shape in an alternating pole sum to be positive, which is not automatic.
- Section 3.5 "explains" S8's facts about the heads at $n\le8$. The explanations given use only the pole-2 band. At $n\le8$ every pole contributes, so these are consistent with the formula rather than explained by it.

**Gaps in the write-up of Proposition A.** The sketch should state the annulus of convergence ($1<|z|<|q|^{-1}$), and that the zeros of $256(z)$ lie on $|z|=1$, inside the contour, so they contribute no residues. Both look harmless, but a proof must say so.

**An implicit rule in Conjecture C.** For even $k$, $\mathcal S_k$ contains tensor and spinor SO(8)$'$ classes at the same grade. A class enters $E_n(N)$ only if its parity matches $2N$; the rest are dropped. The scripts do this, and it should be part of the statement, alongside the truncation $l_2\le N$.

**Two points the plan underused.**
- *Existence needs only $N\ge\tfrac12$.* If the pole sum is non-negative there and the remainder is a non-negative multiple of the SO(9) singlet, the singlet heads are whatever the remainder says. The $N=0$ formula ("$1+{}$pole sum") is a further prediction, not part of existence.
- *Positivity can be tested beyond the data.* The pole sums read no data. Only the restriction identity needs $r^9_n$. So once the identity is settled (by proof, or by the data to $n=40$), positivity can be scanned to larger $n$ at the cost of computing $\mathcal S_k$.

**Decision.** The next step is Step 1 of section 4, unchanged: validate Conjecture C at every spin $N\ge\tfrac12$ for all $n\le40$, with the criterion fixed beforehand (now recorded in `pole_sum/STATUS.md`). It is cheap, it is decisive, it applies the project's own rule of testing on the largest data, and its outcome determines what Steps 2–4 should prove. A new dominant-weight builder (`pole_sum/sk_fast.py`) makes it practical; it agrees class by class with the original construction (`pole_sum/check_sk_fast.py`).

**Outcome (2026-11-26): pass at every $n\le40$.** All poles ($k\le39$), every spin $N\ge\tfrac12$: the truncated pole sums are non-negative and restrict exactly to $\rho_n$, leaving only SO(9) singlets (30 178 at $n=40$). Details in `pole_sum/STATUS.md`. This lifts the caveat "Range" in section 3.6 as far as the data go: Conjecture C now holds on all available data, beyond $n=34$ where earlier patterns broke. It remains unproved, and nothing here is evidence beyond $n=40$.

**Follow-up (2026-11-26): Step 2 and part of Step 3.** [`pole_sum/PROOF_A_B.md`](pole_sum/PROOF_A_B.md) proves Proposition A (with the annulus, the zeros of $256(z)$, the growth bound, and the parity rule, which comes from the two square roots $z^{1/2}=\pm q^{-k/2}$), S17's residue formula, and Lemma B. The SO(9) expansion holds at every dominant weight, edges included, and matches all the data. Two corrections to §3.6:
- The dropped terms are *not* the BGG reflections of the kept ones; that is false from $n=2$.
- Given Proposition A and Lemma B, the restriction identity is equivalent to two SO(8)$'$ identities. One of them states that the Regge limit of the conjectured uplift is exactly $Z_8$. Both are checked numerically and are unproved.
