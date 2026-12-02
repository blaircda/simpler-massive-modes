# Torus-level (Lemma Z1) kill test for a Regge differential

2026-12-02. Side session of the orchestrator. Brief: merge routes 1 and 2 of `../review/REVIEW.md` §3 into one torus-level test, as proposed in `../review_regge_diff/MINI_REVIEW.md` §3. Notation as in `../complex/NOTE.md` §8 and `../regge_diff/NOTE.md`. Pre-registration: [`STATUS.md`](STATUS.md). Scripts read no baseline data, no stored uplift and no other session's tables.

## 0. Outcome

**Kill for test (i). Pass for test (ii), but only for one charge.**

1. **The charge (§1).** Lemma Z1 conserves $N_2$, the occupation of the $Z_8$-frame $v\bar4$ family $G_k$. In the sector-$k$ frame this counts window $v\bar4$ fermions $+1$, window $v^{-1}4$ fermions $-1$ (holes) and ground states by $X_2+2$. Equivalently it is the doubled $\mathrm{SO}(2)_x$ weight carried by window plus ground states. Lemma Z1 holds with fugacities and no $\tau$-monomial (`gkm_check.py` (a), $7\times10^{-15}$).
2. **Structural fact (§1.2).** No Levi charge outside the regge_diff family is homogeneous under $\mathfrak n=x\cdot6$. So $N_2$ cannot split $\mathrm{SO}(8)'$ multiplicities honestly. The test therefore used the $K_8$-projected (virtual) terms, as pre-registered.
3. **Test (i): KILL.** None of the 49 pre-registered charges $Q=h\,n_h+\beta N_B+a_2N_2$ passes with any universal offsets:
   - first dead cutoff $p=8$ for 43 charges, $p=9$ for 5, $p=11$ for 1;
   - the $\chi$-level version dies at the same grades;
   - so do class-dependent offsets (per-class $p^*$ 9–27), the $E_1$ double complex and the named charges.

   The kill is a **proof from four single-state conditions**, valid for arbitrary integer offsets (§4.2): A+ at $p=7$ and C at $p=8$ force $a_2=\beta-h$; **A− at $p=9$ forces $a_2=0$**; A+ at $p=11$ forces $\beta=0$; hence $h=0$.
4. **The regge_diff deaths are lifted, but a new one appears.** The $p=7$ (A±) and $p=9$ (E±) single-state deaths of regge_diff are lifted by every $N_2$-type charge tested. The E± conflict disappears because $N_2$ separates $\Lambda^38_c$ from $8_c\otimes8_v$. Together with C at $p=8$, they are lifted exactly on $a_2=\beta-h$; this is derived from the table entries of §4.2 and checked for 5 charges. The new decisive death is **A− at $p=9$**: a degree-1 state of $\widehat{\mathcal S}_2$ (ground $v^{-1}\bar4$ with one boson) whose charge differs from the degree-0 $Z_8$ state by $2a_2$, the $\mathfrak n$-shift of §1.2.
5. **Test (ii): GKM congruences hold for exactly one charge, $Q^*=n_h-N_2$** ($(h,\beta,a_2)=(1,0,-1)$, out of 145 tested in $[-3,3]^3$). It holds for all 36 pairs $(k,m+1-k)$ with $m\le12$, with adjacent offsets $\delta=4$. Consequently **Theorem Z refines by $Q^*$**: with $b_k=4(k-1)$ every $Q^*$-piece at the five singular weights cancels, 59/59 conditions to $p=30$. The cancellation of Theorem Z is therefore local in a torus charge, unlike in any $\mathrm{SO}(8)'$-invariant fermion number (regge_diff §2.4). But $Q^*$ fails concentration on 85 of 109 primary conditions with those offsets. The first failure is A− at $p=9$, already a sign failure of the $Q^*$-refined Euler characteristic.

Step 4 of the brief (base space and torus) was not started, because (i) did not pass.

## 1. The charge that spectral flow conserves

### 1.1 Derivation

Refine Lemma Z1 by giving each oscillator family of $\widehat{\mathcal S}_k$ its own fugacity and follow it through the substitution $x\to q^{k-1}x$ ($v\to q^{(k-1)/2}v$). Write $8_s=v4+v^{-1}\bar4$, $8_c=v\bar4+v^{-1}4$, $8_v=x+x^{-1}+6$.

- **High $8_s$ fermions** (modes $k/2+i$). The $v4$ half goes to $q^{k-1/2+i}vy$, the $v^{-1}\bar4$ half to $q^{i+1/2}v^{-1}y^{-1}$. Both stay particles. They are $Z_8$'s fermions minus $H_k$.
- **Window $8_c$ fermions** (modes $k/2-m$). The $v\bar4$ half goes to $q^{k-m-1/2}vy^{-1}$, a particle. The $v^{-1}4$ half goes to $q^{1/2-m}v^{-1}y$, a negative mode. Rewriting $1+\tau^{-1}q^{1/2-m}v^{-1}y=\tau^{-1}q^{1/2-m}v^{-1}y\,(1+\tau q^{m-1/2}vy^{-1})$ makes it a **hole** in the same family $vy^{-1}$.
- **Ground states** (even $k$). $8_v+8_s=x^{-1}\prod_y(1+vy^{-1})$: the five Levi pieces $x^{-1},v^{-1}\bar4,6,v4,x$ are the occupation levels $0,\dots,4$ of four $vy^{-1}$ modes.
- **Bosons.** The flow does not change the type ($x$, $x^{-1}$ or $6$) of a boson.

So after the flow every window fermion and every ground state lies in a single Fock family, the $vy^{-1}$ modes of $G_k$, with $v^{-1}4$ window fermions as holes. The conserved charge is that family's occupation:

$$N_2=n(v\bar4\text{ window})-n(v^{-1}4\text{ window})+4M_k+g,\qquad g=X_2+2\in\{0,\dots,4\}\ \text{on the ground states},$$

with $M_k=\lceil k/2\rceil-1$ the number of window modes and $X_2$ the doubled $\mathrm{SO}(2)_x$ weight. Equivalently

$$N_2=X_2(\text{window}+\text{ground})+4M_k+2[k\text{ even}],$$

the doubled $x$-weight carried by the window and ground states. It is $\mathrm{SO}(6)\times\mathrm{SO}(2)_x$-invariant and not $\mathrm{SO}(8)'$-invariant. This is the charge the mini-review predicted.

**Refined Lemma Z1** (checked: `gkm_check.py` (a), $k\le7$, random points and fugacities, $|{\rm ratio}-1|\le7\times10^{-15}$). With $\tau_h$ on high fermions, $\sigma$ on bosons and $\tau_2$ on $N_2$:

$$-T_k/Z_8=W_k=\frac{1-q^k}{1-q}\frac{\det_6(1-\sigma q^kg)\det_6(1-q^{1-k}x^{-1}g)}{\det_6(1-\sigma qg)}\cdot\frac{\prod_{m=2}^{k-1}(1-\sigma q^mx)\,(1-\sigma q^{2k-1}x)^{[k\ge2]}}{\sigma^{k-1}\prod_{i=0}^{k-2}(1-\sigma^{-1}q^ix)}\cdot\frac{G_k(\tau_2)}{H_k(\tau_h)},$$

with $G_k(\tau_2)=\prod_{i=0}^{k-2}\prod_y(1+\tau_2q^{i+1/2}vy^{-1})$ and $H_k(\tau_h)=\prod_{i=1}^{k-1}\prod_y(1+\tau_hq^{i+1/2}vy)$. No $\tau$-monomial appears: $N_2$, $n_h$ and $N_B$ are all conserved exactly. Two remarks:
- $N_2$ is the only charge here whose conservation is non-trivial. Any Levi occupation number is conserved by a type-preserving substitution; $N_2$ is special because the flow merges two $\mathrm{SO}(8)'$-related window halves into one family.
- A boson charge ($\sigma\ne1$) breaks the cancellation $\prod_{m=2}^{k-1}(1-q^mx)/\prod_{i=0}^{k-2}(1-q^ix)=(1-q^{k-1}x)/((1-x)(1-qx))$, so $W_k$ acquires the poles $x=\sigma q^{-i}$.

### 1.2 The charge does not refine $\mathrm{SO}(8)'$ multiplicities

The class multiplicity is $[\lambda]M=[x^l\chi_\nu]\det_6(1-x^{-1}g)M$, the Euler characteristic of $\mathfrak n$-cohomology ($\mathfrak n=x\cdot6$). The generators of $\mathfrak n$ shift $N_2$ by $+2$ on window and ground states ($v^{-1}4\to v\bar4$; $x^{-1}\to6\to x$; $v^{-1}\bar4\to v4$) and by $0$ on bosons and high fermions. So $N_2$ is not $\mathfrak n$-homogeneous.
- More generally, if every root vector of $\mathfrak n$ shifts a linear occupation charge $Q$ (any integer weight per Levi oscillator type) by the same $\delta$, then $Q-\delta X$ is $\mathfrak n$- and $\mathfrak n^-$-invariant, hence $\mathrm{SO}(8)'$-invariant. At a fixed class $\delta X=\delta l$ is a sector-independent constant. So **every Levi charge that genuinely refines $\mathrm{SO}(8)'$ multiplicities is a regge_diff charge**, which is already dead.
- Hence a genuinely torus-level charge cannot split $R(\lambda,j)$ into honest subcomplexes of $\mathrm{SO}(8)'$-isotypic spaces. The pre-registered test uses the $K_8$ projection
  $m_k(\lambda;Q)=[x^l\chi_\nu]\det_6(1-x^{-1}g)\,\widehat{\mathcal S}_k^{(Q)}$ (the form in which $T_k$ enters Theorem Z). It sums to $[\lambda]\widehat{\mathcal S}_k$ but can be negative; a negative entry counts as a failure.
- The honest alternative is the "$E_1$" double complex. Its terms $C^{k,\ell}(Q)=[L_\lambda](H^\ell(\mathfrak n,B_k)\otimes W_k^{(Q)})\ge0$ (Kostant), in total degree $k-1+\ell$, satisfy $m_k=\sum_\ell(-1)^\ell C^{k,\ell}$. It is reported as a secondary diagnostic.

## 2. Builder and validation (`levi_t.py`, `validate.py`)

$\widehat{\mathcal S}_k=q^{e_k}B_k\otimes W_k$, where:
- $B_k=\frac{1-q^k}{1-q}\cdot$bosons$\cdot$high fermions is an $\mathrm{SO}(8)'$ module, built with the `sk_t` recurrences on dominant $D_4$ tables and graded by $(n_h,N_B)$;
- $W_k$ = window $\otimes$ ground states is a finite Levi module graded by $N_2$.

Then

$$m_k(\lambda)=\sum_{\mu,\ w\in W^P}(-1)^{\ell(w)}[\mu]B_k\,[L_{w\cdot\mu}\otimes W_k:L_\lambda]\qquad\text{(Kostant)},$$

with the tensor multiplicities computed by Klimyk over $W(D_3)$. Each $(\mu,w)$ group is a genuine multiplicity, binned by $\ell(w)$ into $C^{k,\ell}$. The formulas are copied from `../regge_diff/sk_t.py`; only the `DomTable` primitive is imported.

`validate.py 24` (`results/validate_P24.txt`):

| check | result |
|---|---|
| summed over $(n_h,N_B,N_2)$ and $\ell$: equals `sk_t` at $t=1$, every signed class in the ball (6 398), every sector, $D_2\le24$ | 5 482 nonzero entries, 0 mismatches |
| Theorem Z from these totals, $Z_8$ from its product formula | 193 classes, 0 failures |
| $C^{k,\ell}\ge0$ on the target classes; refined sums equal the totals | pass |

`validate.py 16` also passes. `levi_t.py` additionally checks the dimension of $B_k$ against a scalar recurrence and that $B_k$ is genuine, at every grade.

The ungraded sanity check in `conc_levi.py` (the totals at $P=30$) reproduces the Bott rule on the 109 primary conditions, and exactness at the singular weights.

## 3. Test (ii): GKM congruences (`gkm_check.py` (b))

$T_k$ and $T_{m+1-k}$ share the $Z_8$ boson pole $x_m=\sigma^{-1}q^{-m}$, with sector-change character $\chi=\sigma q^mx$. The congruence $\tau^{b_k}T_k\equiv-\tau^{b_{k'}}T_{k'}$ mod $(1-\chi)$ (cleared of the common pole) means

$$W_k(x_m)/W_{m+1-k}(x_m)=-\tau^{\delta}$$

for one integer $\delta$, independent of $q$, $y$ and the root $v=\pm x_m^{1/2}$. Checked at 3 torus points × 2 values of $q$ × 2 real $\tau$ × both roots. Output: `results/gkm_check.txt`.
- $\tau=1$ control (Lemma Z3): pass.
- Adjacent pairs $k=1..6$: of 145 primitive $(h,\beta,a_2)\in[-3,3]^3$, **only $(1,0,-1)$ passes**. It also passes all 36 pairs with $m\le12$, with $\delta_k=4$ for every adjacent pair.

*Why exactly this charge (proof sketch, consistent with the numerics).* In the proof of Lemma Z3 the factors of $G_k$ with negative exponent at $v=q^{-m/2}$ are reflected:

$$1+\tau_2q^{-e}y^{-1}=\tau_2q^{-e}y^{-1}\,(1+\tau_2^{-1}q^{e}y).$$

They then cancel against factors of $H_{k'}$, which carry $\tau_h$. This works iff $\tau_2=\tau_h^{-1}$, i.e. $a_2=-h$. A boson charge $\sigma\ne1$ destroys the $x$-boson cancellation of §1.1. The leftover monomial gives $\delta=4$.
- In words: at the residue $x=q^{-m}$ the $\mathrm{SO}(2)_x$ weight has become grade, and a hole in $v\bar4$ is identified with a $v4$ particle.
- So $Q^*=n_h-N_2=N_1+N_3-N_2$ in the $Z_8$ frame. In the sector-$k$ frame it counts high fermions $+1$, window $v^{-1}4$ fermions $+1$, window $v\bar4$ fermions $-1$, and ground states $-g$.

At class level this is the refined Theorem Z of §0 item 5 (`qstar_check.py` (1); the control $b_k=-4(k-1)$ fails all 59 conditions).

## 4. Test (i): per-piece concentration (`conc_levi.py`)

### 4.1 Pre-registered result (`results/conc_levi_P30.txt`, 45 s)

- **No charge passes.** First dead cutoff: 8 (43 charges), 9 (5), 11 (1). The latest survivor is $(1,1,0)=n_h+N_B$, which is $\mathrm{SO}(8)'$-invariant ($a_2=0$); it dies at $p=11$.
- **$\chi$-level** $p^*$ is identical for every charge, so every death is a sign failure of a refined Euler characteristic.
- **Negative $m$-pieces** (non-genuine virtual terms) occur for every charge with $a_2\ne0$. They first appear at A− $p=13$, after every first death, so no death depends on them.
- **Secondaries:**
  - class-dependent offsets: every class dies, for $N_2$, $F_Z$ and $n_h+N_B$ (per-class $p^*$ 9–27), and for $Q^*$ (10–19; `qstar_check.py` (3));
  - refined Theorem Z at the singular weights: only $(1,0,-1)$ survives;
  - $E_1$ double complex: $N_2$ and $F_Z$ die at $p=8$.
- **Pre-registered question "are the $p=7/p=9$ deaths lifted?"** The pre-registered search (A±, C, E±, all at $p\le9$) is lifted only by $(1,1,0)$. Split up (`qstar_check.py` (4)), the regge_diff deaths themselves (A± at $p\le7$, E± at $p\le9$) are lifted by every $N_2$ charge tested. With C at $p=8$ they are lifted for $a_2=\beta-h$ (e.g. $Q^*$, $(0,1,1)$, $(1,2,1)$). What kills is **A− at $p=9$**, together with C at $p=8$ for the other charges.

### 4.2 The obstruction: four single states (`results/explain_P30.txt`, post hoc)

Terms as (sector: $(n_h,N_B,N_2)$); every listed term is a single state with $m=C^{k,0}=1$, so the $E_1$ version is identical. Write $b_2$ for the sector-2 offset.

| condition | deg 0 | deg 1 | forces |
|---|---|---|---|
| A+, $p=7$ | 1: $(1,0,0)$ | 2: $(0,0,3)$ | $b_2=h-3a_2$ |
| C, $p=8$ | 1: $(0,1,0)$ | 2: $(0,0,4)$ | $b_2=\beta-4a_2$ |
| A−, $p=9$ | 1: $(1,1,0)$ | 2: $(0,1,1)$ | $b_2=h-a_2$ |
| A+, $p=11$ | 1: $(1,0,0)$ | 2: $(0,2,3)$ | $b_2=h-2\beta-3a_2$ |

These give $a_2=\beta-h$, then $a_2=0$, then $\beta=0$; so $(h,\beta,a_2)=0$.
- Each condition is a lone degree-1 state that must cancel the lone degree-0 state ($d_0=0$), so the argument holds for **all integer offsets**, not just $|D_k|\le30$.
- The E± conditions at $p=9$ are compatible with these: they need $b_3-b_2=\beta-4a_2$.
- The A+ and A− rows differ only in the SO(6) chirality. The two sector-2 states are ground states $v4$ ($g=3$) and $v^{-1}\bar4$ ($g=1$), dressed by bosons; their $N_2$ differs by 2, while the $Z_8$ partners have equal charge. This is the $\mathfrak n$-shift $2a_2$ of §1.2 showing up in the $K_8$ projection. For $Q^*$ with the GKM offset $b_2=4$: A+ $1=1$ ✓, C $0=0$ ✓, A− $1\ne3$ ✗.

## 5. What this means

- **Excluded.** Any Regge differential that is homogeneous in a charge $h\,n_h+\beta N_B+a_2N_2$ (any integers, any sector offsets), with terms the $K_8$-projected class multiplicities. Together with regge_diff this covers every linear charge built from $\mathrm{SO}(8)'$-invariant fermion and boson numbers plus the flow charge $N_2$.
  - Not covered: ~~a charge on the BGG generators (an $X$-twist)~~ (covered after all: the four decisive states have Kostant degree 0; `../review_torus_aabn/MINI_REVIEW.md` §1); separate charges for $x$, $x^{-1}$, $6$ bosons or for $v4$ vs $v^{-1}\bar4$ high fermions; filtered or Dirac-type differentials (MINI_REVIEW §2, items 1–2).
- **Why the torus route fails here.** The obstruction is §1.2.
  - A torus charge that sees the flow ($a_2\ne0$) is not $\mathfrak n$-homogeneous. Its $\mathrm{SO}(8)'$-projected pieces then shift by $2a_2$ between Levi components of one $\mathrm{SO}(8)'$ state (A+ vs A−).
  - A charge that is $\mathfrak n$-homogeneous is $\mathrm{SO}(8)'$-invariant, and those died in regge_diff.
  - Either way, $\mathrm{SO}(8)'$-class Regge complexes do not split into concentrated pieces.
- **What survives.** **Theorem Z (the restriction side) is $Q^*$-local; positivity is not.** $Q^*=n_h-N_2$ makes the GKM congruences and the refined Theorem Z hold exactly, so a torus-equivariant localization statement for Theorem Z exists at the level of $W_k$. But the $Q^*$-refined heads $H_j(\lambda;\tau)$ have wrong-sign coefficients (A− at $p=9$ is $\chi=-1$ with $d_0=0$). So the GKM/Sato structure, if it exists, carries the cancellation and not the positivity. This matches the review's diagnosis that the tight classes need more than localization.
- **Recommended next step.**
  1. Demote the merged route 1+2 (torus-level Regge differential / GKM with the flow charge) to "dead as a positivity mechanism".
  2. Optionally, record "Theorem Z refines by $Q^*$" as a proved side lemma. The proof is a two-line extension of Lemma Z3 (§3); the class-level statement needs only the refined Lemma Z1 plus the contour argument of PROOF_Z §4–6, as $\sigma=1$ leaves the pole structure unchanged.
  3. Spend the next session on route 4 (the AABN / pure-spinor character comparison at $n\le5$, MINI_REVIEW §3) or on a filtered/Dirac-type construction, which no cheap kill test reaches.

## 6. Re-running

From `pole_sum/torus_z1/`:

| step | command | time |
|---|---|---|
| validation (independent route vs `sk_t`, Theorem Z) | `../../bin/sage-run validate.py 24` | 6.5 min |
| Levi tables for the target classes | `../../bin/sage-run levi_t.py 30` | 1.7 min |
| test (i) and secondaries | `../../bin/sage-run conc_levi.py 30 30` | 45 s |
| refined Lemma Z1 and test (ii) | `../../bin/sage-run gkm_check.py` | 1 s |
| post hoc: single-state table, $Q^*$ checks | `../../bin/sage-run explain.py 30 11`; `../../bin/sage-run qstar_check.py 30` | 1 min |

`results/levi_P30.pkl` is a regenerable table and should not be committed; the `.txt`/`.log` outputs can be.
