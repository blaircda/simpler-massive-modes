# constructive/ — manifestly positive SO(10) modules, tested by restriction (2026-12-02)

Inverse strategy: guess an honest graded SO(10) module, whose character is non-negative by construction, then check only its restriction to $R^9_n=\sum_{i\le n}r^9_i$. Tags: **proved**, **verified** (exact computation, stated range), **argument**. All paths are relative to `constructive/`.

## 0. Conventions: the 256 and the fermion zero modes

- $r^9_n$ is defined by $[q^n]\,cP=256\otimes r^9_n$, with $c=8_v+8_c$ the light-cone ground states and $P$ the oscillator Fock space (`../pole_sum/PROOF_A_B.md` §1). So $\sum_n q^nr^9_n=(P-1)/s$ with $s=8_v+8_s$, and $cs=256$.
- The 16 light-cone fermion zero modes (the 256) are already divided out of the target. Correspondingly, no candidate has zero-mode fermions: its first fermion mode $\theta_1$ has depth $3/2$, the first fermion oscillator of $P$.
- A candidate is graded so that q-degree $d$ corresponds to level $n=d+1$. Its degree-$d$ piece is compared with the cumulative $R^9_{d+1}$: the vacuum (degree 0) is $r^9_1=1$, and $R(q)=\sum_nR^9_nq^{n-1}$.
- Target data: `../uplift_structure/data/r9_to40.json`, equal to the Cor. A1 closed form for $n\le70$.
- Weights are doubled orthogonal coordinates. SO(10)→SO(9) restriction uses Gelfand–Tsetlin interlacing (`chars.res_D5_B4`).

## 1. Bosonic anchor (`anchor.py` → `results/anchor_D30.txt`)

**(A) verified to degree 30.** For $B=\mathbb C[J_\infty(Q_{10})]$ with $\deg y_k=k+1$:
- the product formula $\mathrm{PE}[10\sum_mq^m]\prod_{m\ge2}(1-q^m)$ has non-negative SO(10) multiplicities. The formula is valid because the coefficients of $Y\cdot Y$ form a regular sequence (Mustaţă: the jet schemes of the canonical lci cone are irreducible lci);
- its SO(9) restriction equals $\mathrm{PE}[9\sum_mq^m]/(1-q)$ irrep by irrep. The target is computed independently on the $B_4$ torus.

(B1) **Calibration of the Borel–Weil engine.** The vacuum Levi module alone gives $\mathbb C[Q_{10}]=\mathrm{PE}[10q](1-q^2)$ to degree 30.

(B2) **Finding: a split model of the arc space overcounts.** Over a smooth point, $y_k\in T_{y_0}Q=y_0^\perp$. As a $P_1$-module this is the *non-split* extension $0\to\mathbb Cy_0\to y_0^\perp\to8_v\to0$. Replace it by its associated graded:
- a singlet $s_k$ of charge 1;
- a transverse vector $x_k$ ($8_v$) of charge 0.

Taking Borel–Weil sections of $\mathrm{Sym}$ of that graded bundle gives a module that is $\ge\mathrm{Hilb}(B)$ at every irrep and degree. It differs from degree 4, first by one extra $45=V_{(1;8_v)}$. So non-splitness removes trajectory *bottoms*: a Levi irrep's trajectory starts later than its Levi charge alone dictates. §4 shows that the superstring data need exactly this mechanism.

## 2. The candidate family: covariantised light-cone Fock bundles

Let $P=P_1\subset SO(10)$ stabilise a null line $\mathbb Cy$, with Levi $SO(8)\times GL_1$. A graded Levi module $F$, with the unipotent radical acting trivially, gives the honest SO(10)-module

$$\Gamma\big(Q_{10}\setminus0,\;F\otimes\mathrm{Sym}\,O(1)\big)=\bigoplus_{(c;\lambda)\in F}\ \bigoplus_{t\ge0,\ c+t\ge l_2(\lambda)}V_{(c+t;\lambda)}\ \text{ at degree }d+t$$

by Borel–Weil. So each Levi irrep of charge $c$ is a Regge trajectory starting at $N=\max(c,l_2)$, and **positivity is manifest**.

The oscillators are the light-cone fields over the null direction $y$:
- $x_m\in y^\perp/y$ ($8_v$, boson, depth $m+1$);
- $\theta_m\in\ker\slashed y$ ($8_s$, fermion, depth $m+\tfrac12$).

Here depth = fibre degree − charge. With these depths, the Regge limit of the sections is $Z_8=q\prod_{k\ge2}\det_{8_v}(1-q^kg)^{-1}\prod_{k\ge1}\det_{8_s}(1+q^{k+1/2}g)$ *for every charge assignment*. That is Theorem Z of the canonical uplift, built in. The only freedom is the $GL_1$ charges, i.e. the trajectory start points.

**The low-degree super-PL is predicted, not tuned.** The finite superparticle keeps only $x_1,\theta_1$ with the physical boost weights $0,\tfrac12$. Its sections are functions on the reduced massless superparticle phase space: null $y$, $M=x\wedge y$, $\theta\in\ker\slashed y$, $s=x\cdot x$. It reproduces $R^{10}_n$ exactly for $n\le4$ (`results/design_low.txt`):
- $10q$;
- $(16-1)q^2$, from $\theta$ and $y\cdot y=0$;
- $(45-\overline{16})q^3$, from $M$ and $\slashed y\theta=0$.

At $q^4$ it also predicts $+1$ ($s$), $-120$ ($M\wedge y=0$), $-10$ ($M\cdot y=0$) and $+16$ (the syzygy $\slashed y(\slashed y\theta)=y^2\theta$). Its only miss at $n=5$ is one $144=V_{(3/2;8_s)}$: deficit one SO(9) 128 (`results/verify_design_kills.txt`).

## 3. Design stage (data read only to $n\le5$, i.e. q-degree ≤ 4)

1. **Physical boost weights**, $c_x=0$ and $c_\theta=\tfrac12$ for all modes ("D1"). Killed at $n=4$: one excess 16. It comes from $\theta_2$, whose trajectory starts at $N=\tfrac12$ one level too early (`results/verify_design_kills.txt`).
2. **No-go for split Fock bundles with additive charges** (exhaustive). This covers all $5^6$ charge assignments of $x_1,x_2,x_3,\theta_1,\theta_2,\theta_3$ in a window that is complete for this question (`design_charges.py` → `results/design_charges.txt`: **0 admissible**). Witnesses (`results/design_witness.txt`), with $a=c(x_1)$, $b=c(\theta_1)$, $b'=c(\theta_2)$:
   - $b\le\tfrac12$: the 16 at $n=3$;
   - $a\le1$: the 45 at $n=4$;
   - $b'\ge\tfrac32$: no 16 at $n=4$;
   - the singlet at $n=5$, $N=0$ has only the depth-5 sources $x_1x_1$ and $\theta_1\theta_2$, so $2a\le0$ or $b+b'\le0$;
   - the $8_c$ part of $x_1\theta_1$ must not start at $N=\tfrac12$, so $a+b\ge\tfrac32$.

   These are incompatible: $(a,b,b')=(0,\tfrac12,\tfrac32)$ gives $+16$ at $n=5$, and $(1,\tfrac12,\tfrac32)$ gives $-1$ (singlet) at $n=5$.
3. **The κ relation** removes the last constraint. The relation is the $8_c$ part of $\slashed x_i\theta_j$, i.e. the transverse form of the arc coefficients of $Y\!\!\!/\,\Theta=0$. With $\alpha\ge2$, $\beta=1$ the quotient algebras match through $n=5$ (`results/design_kappa.txt`). Without it, $\alpha=\beta$ fails at $n=5$. Disclosure: the relation was chosen at the design stage *because* it removes the $n=5$ excess. It is also the natural κ-constraint.

## 4. Pre-registered test (`STATUS.md`; builders `levi_quot.py`, `levi_fock.py`; check `verify.py`)

The quotient characters are computed exactly by linear algebra over GF(32003). The engine is calibrated in two ways:
- with no relations it equals the exp-log Fock to degree 8;
- the quotient weight spaces are $W(D_4)$-invariant, 525/525 to degree 6.

| id | rule | result (`results/verify_C1-C4.txt`) |
|---|---|---|
| C1 | α=2, β=1, κ on all $(i,j)$ | match $n\le5$; **killed at $n=6$**: deficit $2\cdot16+126+128$ (SO(9) dim 286), no excess |
| C2 | α=3, β=1, κ all | **killed at $n=6$**: deficit dim 606 = C1's + $9+36+44+231$ |
| C3 | α=2, β=1, κ on $(1,1)$ only | **killed at $n=6$**: same as C1 |
| C4 | $x_1$ only, β=1, κ all | **killed at $n=6$**: same as C2 |

**Diagnosis.** Uplifts are unique for $n\le8$, so the missing SO(10) content is determined (`explain_kill.py` → `results/explain_C1-C4_n6.txt`). C1 lacks three classes, each with one or two possible Fock sources:
- **$V_{(3/2;8)}$ (144), depth $9/2$**: the $8_c$ part of $x_1\theta_1$, or $\theta_3$. In C1 the κ relation deleted the whole $x_1\theta_1$ $8_c$ trajectory. The data want it to start at $N=\tfrac32$ instead of $\tfrac12$: delayed by one step, not deleted.
- **$V_{(1;35)}$ (126), depth 5**: the only source is the $35_s$ in $\theta_1\theta_2$. Additivity gives it charge $b+b'\ge2$, but the data want $N=1$.
- **$V_{(1/2;8)}$ (16), depth $11/2$**: sources $\theta_4$, $x_1\theta_2$, $x_2\theta_1$. All have charge $\ge\tfrac32$ or are κ-deleted.

C2/C4 also lack $V_{(2;8_v)}=320$, the trajectory of $x_2$, which C1 starts at $N=2$.

**What the kill says** [argument]:
- A relation in a Levi module deletes *whole* trajectories. The data need component-dependent shifts of the *start* by one step: later for the $8_c$ of $x_1\theta_1$ and for a lone $\theta_2$, earlier than additive for the $35_s$ of $\theta_1\theta_2$.
- Additive charges can only mimic this by non-monotone, mode-by-mode charges. For example, the 126 at $n=6$ forces $c(\theta_1)\le-\tfrac12$, since $\theta_1\theta_2$ is its only source and $c(\theta_2)\ge\tfrac32$ by $n=4$.
- That is fitting one level at a time; no rule fixed at $n\le5$ predicted $n=6$.
- The fermion/boson entanglement shows up as non-additive trajectory starts. The fermion modes do not carry a GL(1) boost weight that is additive over products.

**Side diagnostic** (verification-side, not a candidate; `upper_bound.py`):
- The physical-weight bundle D1 is $\ge$ the unique uplift at every class for $n\le8$, with excess concentrated at trajectory bottoms (`results/lc0_vs_unique_n8.txt`).
- Against the stored canonical uplift it is $\ge$ only for $n\le8$. From $n=9$ it falls below at edge classes, e.g. $(3;0)$ at $n=9$ and $(\tfrac32;\tfrac32^4)$ from $n=10$ (`results/lc0_vs_canonical_n24.txt`). The canonical uplift is one choice for $n\ge9$, so this is not a no-go.
- This matches the known Regge-tail picture, $H_{N+1}=Z_8-q^{N+1}\widehat{\mathcal S}_2+\dots$: the physical bundle is $Z_8$ along trajectories, and the uplift removes bottoms.

## 5. Scope

- **Excluded**:
  - split Levi–Fock bundles with Theorem-Z oscillators and additive charges, without relations (no-go at $n=5$, exhaustive);
  - the four pre-registered κ-quotients (killed at $n=6$);
  - the finite superparticle, and the light-cone boost weights $(0,\tfrac12)$.
- **Not excluded**:
  - mode-by-mode non-linear charges with relations (each further level can be fitted; no predictive rule found);
  - honest **non-split** $P$-module bundles (e.g. $\theta_m$ in the indecomposable 16, or $x_m$ in $y^\perp$);
  - super-arc subalgebras;
  - modules not of bundle type over $Q_{10}$.
- No candidate survived past degree 4. So step 4 of the brief (proof requirements for a survivor) does not apply.

## 6. Recommended next step

The one mechanism seen to delay trajectory starts is non-splitness of the $P$-module (§1 B2: the arc space's $y_0^\perp$ removes one 45 bottom at degree 4). The next experiment should therefore use **honest non-split bundles**: $\theta_m$ valued in the indecomposable $P$-module $16$ (charges $\pm\tfrac12$), or $x_m$ in $y^\perp$, or a super-arc subalgebra.
- Compute them as SO(10)-weight quotient algebras with the same linear-algebra engine.
- Use $n\le8$ as the cheap kill test: the uplift is unique there, and every candidate here died by $n=6$.
- Absent such a candidate, the constructive bundle route adds nothing to the Regge-complex picture, and should stay paused with the rest.

## Re-run

```
bin/sage-run constructive/anchor.py 30                 # ~8 min; results/anchor_D30.txt
bin/sage-run constructive/design_low.py                # n<=5 only
bin/sage-run constructive/design_charges.py            # ~6 min; exhaustive additive-charge scan
bin/sage-run constructive/design_witness.py
bin/sage-run constructive/levi_quot.py C1 2 1 all 9 /tmp/C1.json      # C2: 3 1 all; C3: 2 1 diag11; C4: none 1 all
bin/sage-run constructive/verify.py /tmp/C1.json 40
bin/sage-run constructive/explain_kill.py /tmp/C1.json 6
bin/sage-run constructive/levi_fock.py 0 0 39 /tmp/D1.json            # D2 (superparticle): append "1 1"
bin/sage-run constructive/upper_bound.py /tmp/D1.json 24
```
Builders (`levi_fock.py`, `levi_quot.py`, `anchor.py`, `chars.py`) read no data and import no baseline or uplift file. `verify.py`, `explain_kill.py`, `upper_bound.py` and the `design_*.py` scripts are the only readers of data; the `design_*` scripts are capped at $n\le5$.
