# $Q^*_{sh}$-filtered Regge differential: what concentration requires, and the test

2026-12-04. Side session of the orchestrator. Brief: test whether a *filtered* Regge differential, $d=d_0+d_{-2}+\dots$ in $Q^*_{sh}=n_h-N_2+4(k-1)$, survives where the homogeneous ones of `../regge_diff/` and `../torus_z1/` died (AUDIT_0312 §3.5, §6b.2). Notation as in `../torus_z1/NOTE.md`. Pre-registration: [`STATUS.md`](STATUS.md).

Scripts:
- they read no baseline data, no stored uplift and no other session's tables;
- the Levi tables are regenerated from `../torus_z1/levi_t.py` code (`build_tables.py`) into a scratch path;
- `filt_conc.py` and `posthoc.py` import only *code* from `../torus_z1/conc_levi.py`.

## 0. Outcome

1. **Calibration holds.** torus_z1's homogeneous $Q^*$ result (85/109 failures) is reproduced condition by condition. The witness shifts are those the audit claimed: $\Delta Q^*_{sh}=0$ at A+ $p=7,11$, C $p=8$ and E± $p=9$, and $-2$ at A− $p=9$ ($3\to1$).
2. **Design result (§2).** The brief's literal test is *not* a necessary condition. That test applies rank inequalities to the $K_8$-projected pieces $m_k(\lambda;Q)$, with a window $w$. It fails as a necessary condition for two reasons:
   - $Q^*$ is not SO(8)′-invariant, so the class multiplicity spaces are only *filtered* by $Q$, not graded, and $m_k(\lambda;Q)$ is an Euler characteristic that can be negative;
   - a window on $d_R$ is not inherited by the differential that counting can see.

   The honest necessary condition **(H)** comes from transferring the Chevalley–Eilenberg($\mathfrak n$) ⊗ Regge double complex to its $E_1$ terms $C^{k,\ell}(\lambda;Q)\ge0$. It is a pairing problem with $Q$ allowed only to go down (by even amounts, at least 2 for each unit rise in $\ell$), and it is **the same for every window, $w=0$ included**.
3. **(H), deciding: PASS**, 109/109 primary conditions at $p\le30$. The singular weights are exact, 59/59.
4. **Vacuity: formally non-vacuous, substantively weak.** By the pre-registered criterion the pass is non-vacuous: the reversed filtration fails (62/109), as do $b_k=0$ (100/109) and $b_k=-4(k-1)$ (101/109), and only 20/833 (charge, slope) control pairs pass. Post hoc, though, (H) for $Q^*$ reduces to *parity plus slope $c\ge4$*: every even $c\ge4$ passes, up to $c\to\infty$. The bound $c\ge4$ is forced by single states, and the GKM offset saturates it (§4). So (H) says only that the GKM filtration is the least steep one compatible with the data. It cannot see the window, so it neither selects $w=1$ nor distinguishes filtered from homogeneous $Q^*$ differentials.
5. **Proxy (P), reported as pre-registered: KILL at $w=1$ and $w=2$** (67/109 each), but **every one of the 67 failures is a negative virtual piece**. On the 42 conditions without a negative piece, $w=1$ passes all 42, while $w=0$ fails 18 of them (post hoc). This is the only place the window shows up, and only in a proxy that §2.2 shows is not a valid test.
6. **Side finding (scope caveat on torus_z1 §4.2).** For charges with $a_2\ne0$, torus_z1's homogeneous kill was a kill of the $K_8$-projected proxy. The honest homogeneous condition is (H)-type: its single-state *equalities* become *inequalities* $Q_{src}-Q_{tgt}\in2\mathbb Z_{\ge0}$. regge_diff ($a_2=0$, SO(8)′-invariant charges) is unaffected.
7. **Sketch (§5; formally non-vacuous pass, so done briefly).** The natural $\Delta Q^*_{sh}\le0$ operator is the SO(8)′-equivariant "ground state → lowest oscillator" map from sector 2 to sector 1. Its $Q^*_{sh}$ components are $\{0,-2\}$ on $8_s$ and $\{0,-2,-4\}$ on $8_v$, so its natural window is **$w=2$, not $w=1$**.

**Recommendation.** Character-level counting cannot kill or support the filtered route any further: (H) is the strongest condition the tables give, and it passes weakly. The route stays open, but it has no cheap falsifier at the level of counting. The next falsifier must be an explicit map (§5), and the brief said not to build it. Keep the route parked unless someone builds $\psi_{2\to1}$, $\psi_{3\to2}$ and checks $d^2=0$ and concentration at A±, C, $p\le11$.

## 1. Calibration (`results/calib_P30.txt`)

| check | result |
|---|---|
| `conc_levi.check` (rank), $Q^*$, $b_k=4(k-1)$ | 85/109 fail (torus_z1: 85/109) |
| pairing criterion §2.1 with $S=\{0\}$ | 85/109, identical condition by condition |
| ungraded (all $Q$ merged) | 0/109 (Bott rule) |

The witnesses below are single states with $m=C^{k,0}=1$. Here $\Delta$ is the change in $Q^*_{sh}$ along $d$, i.e. target minus source, going from degree $M$ to degree $M-1$.

| condition | deg 0 | deg 1 | deg 2 | $\Delta$ |
|---|---|---|---|---|
| A+ $p=7$ | (1,0,0): 1 | (0,0,3): 1 | | 0 |
| C $p=8$ | (0,1,0): 0 | (0,0,4): 0 | | 0 |
| A− $p=9$ | (1,1,0): 1 | (0,1,1): 3 | | **−2** |
| A+ $p=11$ | (1,0,0): 1 | (0,2,3): 1 | | 0 |
| E+ $p=9$ ($d_0=1$) | (1,1,0): 1 | (0,1,3), (1,0,4): 1, 1 | (0,0,7): 1 | 0 |
| E− $p=9$ ($d_0=1$) | | (0,2,1): 3 | (0,1,5): 3 | 0 |

Entries are $(n_h,N_B,N_2)$: $Q^*_{sh}$.

## 2. Design: what concentration of the total complex requires

### 2.1 Pairing lemma (exact for any block-support pattern)

Let $C=\bigoplus_{M}\bigoplus_{\alpha}C_{M,\alpha}$ be a finite-dimensional complex with $d:C_M\to C_{M-1}$. Suppose $d$ has blocks $C_{M,\alpha}\to C_{M-1,\beta}$ only for $(\alpha,\beta)$ in a prescribed pattern $\Pi$. Then $H(C)$ is concentrated in degree $d_0$ iff there is a nonnegative integer pairing $t$ with the following properties:
- $t$ pairs basis elements of $C_{M,\alpha}$ with basis elements of $C_{M-1,\beta}$, only for $(\alpha,\beta)\in\Pi$;
- each node $(M,\alpha)$ with $M\ne d_0$ is used exactly $\dim C_{M,\alpha}$ times;
- each node at $d_0$ is used at most $\dim C_{d_0,\alpha}$ times.

*Proof.* (⇐) Put $d=1$ on the paired basis elements; $d^2=0$ because no element is both a source and a target.

(⇒) For each $M$ pick a set $J_M$ of $r_M=\mathrm{rk}\,d_M$ columns of $d_M$ that is a column basis, so $C_M=\mathrm{span}(e_{J_M})\oplus\ker d_M$. Since $\mathrm{im}\,d_{M+1}\subset\ker d_M$ meets $\mathrm{span}(e_{J_M})$ trivially, the projection onto the coordinates $J_M^c$ is injective on $\mathrm{im}\,d_{M+1}$. So $d_{M+1}[J_M^c,J_{M+1}]$ has rank $r_{M+1}$, and it has a nonzero $r_{M+1}\times r_{M+1}$ minor with rows $I_M\subset J_M^c$. By the Leibniz expansion, that minor contains a perfect matching $J_{M+1}\leftrightarrow I_M$ inside the support of $d$, hence inside $\Pi$. In each degree $J_M\cap I_M=\emptyset$ and $|J_M|+|I_M|=r_M+r_{M+1}=\dim C_M-\dim H_M$. ∎

So rank inequalities "refined by the filtration, cancellation only from $Q$ to $Q'$ with $Q-Q'\in S$" are exactly this pairing problem: necessary *and* sufficient. Neither condition is too weak or too strict, *provided the node dimensions are honest dimensions and $\Pi$ is the true support pattern*. `filt_conc.feasible` solves it as an integer program; the constraint matrix is a bipartite incidence matrix, so the problem is totally unimodular. With $\Pi=\{Q=Q'\}$ it reproduces torus_z1's rank test exactly (§1).

### 2.2 Why the literal test (P) is not necessary

The hypothesis is an SO(8)′-equivariant $d_R$ on $\bigoplus_k\widehat{\mathcal S}_k[k-1]$ that preserves $F_{\le Q}=\bigoplus_{Q'\le Q}$. What counting can see at class $\lambda$ is the multiplicity complex $V_\lambda=$ the highest-weight vectors of weight $\lambda$.
- $\mathfrak n=x\cdot6$ splits as $\mathfrak n_0+\mathfrak n_{-2}$ by $Q^*$-degree: $\mathfrak n_0$ acts on $B_k$ (bosons and high fermions) and $\mathfrak n_{-2}$ on $W_k$ (window and ground states; it raises $N_2$ by 2, torus_z1 §1.2). Both lower $Q$, so $F_{\le Q}$ is $\mathfrak p$-stable.
- A highest-weight vector $v=v_Q+v_{Q-2}+\dots$ is therefore not $Q$-homogeneous. $V_\lambda$ is filtered, not graded, and its graded pieces are not determined by characters.
- $m_k(\lambda;Q)=\sum_\ell(-1)^\ell C^{k,\ell}(\lambda;Q)$ is an Euler characteristic, not a dimension; it is negative at 67 of the 109 conditions.
- Example: a $Q$-homogeneous $d_R$ can map the A− $p=9$ degree-1 vector (leading $Q=3$) onto the degree-0 vector (leading $Q=1$) through its subleading $Q=1$ component. So the homogeneous "$\Delta Q=0$" requirement on leading terms is not forced.

### 2.3 The honest necessary condition (H)

Form the double complex $\mathrm{Tot}_\lambda=\mathrm{Hom}_{\rm Levi}\big(L_\lambda,\ C^\ell(\mathfrak n,\widehat{\mathcal S}_{M+1})\big)$. $\mathfrak n$ is abelian. The total degree is $T=M-\ell$, and $d_R\pm d_{CE}$ lowers $T$ by 1.

1. **Cohomology.** Take $d_{CE}$ first. For an SO(8)′-dominant $\lambda$, Kostant gives $H^\ell(\mathfrak n,R)_\lambda=[\lambda]R\cdot\delta_{\ell0}$. So $H(\mathrm{Tot}_\lambda)=H(V_\lambda,d_R)$, concentrated in $T=d_0$ by hypothesis.
2. **Transfer.** Filter by $Q$. The leading part is $d_0:=d_{CE}(\mathfrak n_0)$, of $Q$-degree 0, and its cohomology is exactly levi_t's $C^{k,\ell}(\lambda;Q)$: Kostant for $\mathfrak n$ acting on $B_k$, tensored with the Levi module $W_k$. The perturbation is $\delta=d_R+d_{CE}(\mathfrak n_{-2})$. $h\delta$ is nilpotent because $M$ and $Q$ are bounded at fixed $(\lambda,p)$. The homological perturbation lemma gives a quasi-isomorphic complex on $E=\bigoplus C^{k,\ell}(\lambda;Q)$ at $(T=k-1-\ell,\,Q)$, with differential $d'=\sum_r p\,\delta(h\delta)^r i$.
3. **Support of $d'$.** A term from $(k,\ell,Q)$ to $(k',\ell',Q')$ uses $k-k'$ factors of $d_R$ (each lowering $Q$ by some $s\in S$), $\ell'-\ell+r$ factors of $\mathfrak n_{-2}$ (each lowering $Q$ by 2) and $r$ factors of $h$ (degree 0). Hence
$$Q-Q'\in2\mathbb Z,\qquad Q-Q'\ge2\max(0,\ell'-\ell).$$
4. **Conclusion.** The pairing lemma on $E$ with this pattern is **(H)**. It is necessary for every window $S\subset2\mathbb Z_{\ge0}$, $S=\{0\}$ included, because $r$ is unbounded and so the window is not inherited.

(H) uses only honest nonnegative numbers. Concentration is required in $T=k-1-\ell$, the placement forced by $\mathfrak n$-cohomology. torus_z1's "$E_1$ double complex" used $k-1+\ell$, which is the $\mathfrak n^-$-homology placement. That placement is incompatible with a $Q$-lowering $d_R$, since $\mathfrak n^-$ raises $Q$.

### 2.4 Consequences for the pre-registered windows

- The window cannot be tested from characters. (H) is the deciding test, and it decides for $w=1$ and $w=2$ at once. A kill of (H) would have killed every $Q^*_{sh}$-filtered equivariant $d_R$.
- The proxy (P) was pre-registered as the brief's literal version, reported but not deciding.
- Scope caveat for torus_z1 §4.2: for $a_2\ne0$ even the *homogeneous* hypothesis has only (H) as its honest counting condition. So torus_z1's kill of $a_2\ne0$ charges holds for the $K_8$ proxy only.

## 3. Results (`results/main_P30.txt`, 7 s)

| test | fails / 109 | note |
|---|---|---|
| **(H)**, $Q^*_{sh}$, $b_k=4(k-1)$ | **0** | PASS; singular weights 0/59 |
| (H) without the $\ell$-refinement | 0 | weaker |
| (P) $w=0$ | 85 | 67 negative pieces, 14 infeasible, 4 unpaired |
| (P) $w=1$ (primary) | 67 | all 67 are negative pieces; first A− $p=13$ |
| (P) $w=2$ (secondary), $w=\infty$ | 67, 67 | the same 67 |

First (P) failure per class at $w=1$ and $w=2$: A− 13, B 14, E− 15, A+/D−/E+ 17, C 22, D+/F± 21. On the 42 conditions without a negative piece, (P) fails 18 at $w=0$ and 0 at $w=1$ (post hoc, `results/posthoc_P30.txt`).

## 4. Vacuity (`results/controls_P30.txt`, `results/posthoc_P30.txt`)

Pre-registered controls for (H):

| control | fails / 109 |
|---|---|
| reversed filtration ($Q\to-Q$) | 62 |
| $b_k=0$ / $-4(k-1)$ / $2(k-1)$ | 100 / 101 / 91 |
| $b_k=6(k-1)$ / $8(k-1)$ | 0 / 0 |

Across the family of 49 charges × $b_k=c(k-1)$, $c\in[-8,8]$, 20 of 833 pairs pass, all with $c\ge2$. By the pre-registered rule this is **non-vacuous**.

Post hoc analysis shows what (H) actually constrains for $Q^*$:
- **Parity.** Odd $c$ always fails, 101/109.
- **Slope.** Every even $c\ge4$ passes, including $c=1000$; $c\le2$ fails. The bound comes from single states: A+ $p=7$ and A+ $p=11$ need $b_2-3\ge1$; C $p=8$ needs $b_2-4\ge0$; A− $p=9$ needs only $b_2\ge2$. So $b_2\ge4$, and the GKM value $b_2=4$ saturates three witnesses. That is why exactly those witnesses have $\Delta=0$.
- **The $c\to\infty$ limit.** Here only intra-sector edges stay constrained: Kostant partners must be $Q$-ordered. 4 of 49 charges pass at even parity ($Q^*$, $(1,\pm2,-1)$, $(1,-2,1)$) and 7 at odd parity.
- **Baseline.** With $Q$ forgotten, the honest $E_1$ test passes 109/109.

So (H) for $Q^*$ amounts to: the right parity, Kostant ordering inside each sector, and steepness at least the GKM steepness. The content is real, since 813/833 controls fail, but thin: it is an inequality that the GKM offsets saturate, not an identity they single out.

## 5. Sketch only: the operator with $\Delta Q^*_{sh}\le0$ (not built)

The witnesses suggest the sector-2 → sector-1 component $\psi_{2\to1}$:

$$\psi_{2\to1}:\ (8_v+8_s)_{\rm ground}\otimes B_2\ \to\ \widehat{\mathcal S}_1=Z_8,$$

which sends a ground state to the lowest oscillator of the same SO(8)′ type ($8_v$ → boson, $8_s$ → high fermion). It is manifestly SO(8)′-equivariant.

A ground state of $N_2=g$ ($g=X_2+2$) goes to an object with $N_2=0$, and the offset drops by 4. So $\Delta Q^*_{sh}=g-4\le0$:
- on $8_s$: $v4\mapsto0$, $v^{-1}\bar4\mapsto-2$, which accounts for A+ $p=7$ and A− $p=9$;
- on $8_v$: $x\mapsto0$, $6\mapsto-2$, $x^{-1}\mapsto-4$, which accounts for C $p=8$.

So the GKM offset is exactly what makes every W-to-B transfer filtration-non-increasing. **The natural window is $w=2$, because of the $8_v$ ground state.** The pre-registered $w=1$ is too narrow for that map, although (H) cannot see the difference.

The same rule, $\Delta=(N_2\text{ removed})-4(k-k')$, suggests $\psi_{k\to k-1}$: move one window or ground quantum into a $B$-type oscillator, a Clifford-type contraction of the $8_c$ window fermion with the $8_v$ boson. The smallest explicit next step would be:
- build $\psi_{2\to1}$ and $\psi_{3\to2}$ on the Fock spaces at doubled grade $\le11$;
- check $\psi_{2\to1}\psi_{3\to2}=0$ and concentration at A±, C.

This is a falsifier made of exact linear algebra on small spaces. It is not built here, as the brief required.

## 6. Re-running

From `pole_sum/qstar_filter/`, with `SCR` a scratch directory outside the repo. The pickle is 149 MB; do not commit it.

| step | command | time |
|---|---|---|
| tables (code from `../torus_z1/levi_t.py`) | `../../bin/sage-run build_tables.py 30 $SCR` | 2 min |
| calibration | `../../bin/sage-run filt_conc.py 30 $SCR calib` | 2 s |
| pre-registered (H) and (P) | `../../bin/sage-run filt_conc.py 30 $SCR main` | 7 s |
| controls | `../../bin/sage-run filt_conc.py 30 $SCR controls` | 2.5 min |
| post hoc | `../../bin/sage-run posthoc.py 30 $SCR` | 40 s |
