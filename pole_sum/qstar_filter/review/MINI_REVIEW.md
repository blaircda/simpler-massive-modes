# Mini-review of `pole_sum/qstar_filter/`

2026-12-04, independent side session, about an hour. Read: STATUS, NOTE, the three scripts and `results/`; `torus_z1/` NOTE, STATUS and `conc_levi.py`; `review_torus_aabn/MINI_REVIEW.md` §1–2; `SUMMARY.md` §4.6; `AUDIT_0312.md` §3.5 and §6b.2. Tables were regenerated in scratch (149 MB, nothing in the repo). Reviewer scripts and outputs are in this folder: `review_checks.py` → `review_checks.txt`, and `hmu.py` → `hmu_P24.txt`.

## 1. Is (H) a correct necessary condition? Yes, with one harmless omission

The derivation in NOTE §2.3 holds. I checked each step:
- **Commutation.** $d_R$ is SO(8)′-equivariant, so it commutes with $d_{CE}(\mathfrak n)$.
- **Kostant at a dominant $\lambda$.** Only $\ell=0$ survives, so $H(\mathrm{Tot}_\lambda)=H(V_\lambda,d_R)$ at $T=M-\ell=d_0$.
- **Splitting of $d_{CE}$.** Every root vector of $\mathfrak n=x\cdot6$ shifts $Q^*$ by $0$ on $B_k$ and by $-2$ on $W_k$. On $W_k$ this is $N_2\to N_2+2$ on window and ground states; I checked all five Levi pieces. Both parts square to zero and anticommute, since $\mathfrak n$ is abelian. $H(d_0)$ is levi_t's $C^{k,\ell}$.
- **Nilpotence of $h\delta$.** Each factor either lowers $M$ or lowers $Q$ by 2, and both are bounded at fixed $(\lambda,p)$.
- **Bookkeeping of the transferred differential.** A term with $a$ factors of $d_R$, $b$ of $d_{-2}$ and $r$ of $h$ has $a+b=r+1$, $\ell'-\ell=b-r$ and $a=1+\ell-\ell'$. Hence $Q-Q'\ge2b\ge2\max(0,\ell'-\ell)$, and the shift is even if the shifts of $d_R$ are. The pairing lemma (§2.1) is correct as stated, including the minor/Leibniz step.

**Too permissive (minor).** The rule omits $a\ge0$, that is $\ell'\le\ell+1$ (equivalently $k'\le k$; nothing raises the sector).
- `edge_H` admits such sector-raising edges, and 9/109 of the run's witnesses use one.
- With the constraint added, (H) still passes 109/109, the singular weights pass 59/59, and the profile in $c$ is unchanged (`review_checks.txt` (1)).

**More constraints exist than (H) uses.** NOTE §0 and §4 call (H) "the strongest condition the tables give". That is overstated.
- For every Levi weight $\mu=w\cdot\lambda$ with $w\in W^P$, Kostant puts the cohomology of $\mathrm{Tot}_\mu$ at $T=d_0-\ell(w)$. This gives further honest pairing conditions.
- I built these for $\ell(w)=1,2$ on A±, B, C, D± and E±, at $p\le24$ (`hmu.py`, 27 s).
- They are informative: at $c=0$ or $c=2$, the $\ell(w)\ge1$ conditions alone fail 130 and 71 times.
- But at GKM ($c=4$), and at $c=6$ and $c=1000$, all 216 pass. So the conclusion stands in practice.

**Not too strict.**
- "The same for every window, $w=0$ included" is right, because $r$ is unbounded. Example: at A− $p=9$ a homogeneous $d_R$ reaches $\Delta Q=-2$ through $d_R\,h\,d_{-2}$.
- The one real hypothesis is that the shifts are even. The "parity" content of (H) is exactly that assumption.

## 2. Re-runs: everything reproduces

- **Re-runs.** `filt_conc.py` in calib, main and controls modes, and `posthoc.py`, all match `results/*.txt` line for line; only the path and timing lines differ.
- **Hand checks** (E₁ nodes $(T,\ell,Q)$).
  - *A+ $p=7$.* $(0,0,1)$ is the $Z_8$ high fermion, with $n_h=1$. $(1,0,1)$ is the ground state $v4$: $g=3$, so $Q=-3+4$. The edge has $\Delta=0$ and is allowed.
  - *A− $p=9$.* $(0,0,1)$ is $n_h=1$, $N_B=1$. $(1,0,3)$ is boson ⊗ $v^{-1}\bar4$: $g=1$, so $Q=-1+4$. The edge has $Q-Q'=2$, even and $\ge0$, so it is allowed. It needs no window, as above.
  - *A− $p=13$.* The proxy's $-1$ at $M=2$ is an honest $C^{2,1}=1$ node at $(T=1,\ell=1,Q=1)$, and it is paired.
- **Post hoc characterisation: correct.**
  - Odd $c$ fails 101/109; $c=0$ and $c=2$ fail; every even $c$ from 4 to 16 passes, and so does $c=1000$.
  - The bound $b_2\ge4$ comes from A+ $p=7,11$ and C $p=8$, which GKM saturates.
- **How much evidence the pass is.**
  - The pass means no counting obstruction exists, nothing more. It excludes no construction, and it does not favour $w=1$ over homogeneous.
  - The pre-registered "non-vacuous" label is formally right (813/833 controls fail). But that control family is mostly the wrong parity or the wrong direction, which is cheap to fail.
  - The real content is three single-state inequalities plus Kostant ordering inside each sector.

## 3. Side finding about torus_z1: TRUE, and it is the main result of this step

- **What `conc_levi.check` does.** It bins the signed $m_k=\sum_\ell(-1)^\ell C^{k,\ell}$ by $Q$, with exact $Q$-equality between degrees, and counts negatives as failures. Its "E₁" secondary uses the $\mathfrak n^-$ placement $k-1+\ell$, again with $Q$-equality.
- **Why that is honest only for $a_2=0$.** For $a_2\ne0$ the highest-weight vectors are not $Q$-homogeneous, so equality is not forced.
  - The torus_z1 mini-review's own hand check shows this: the A− $p=9$ vector has $g=3$ components that cancel only in the $K_8$ Euler characteristic.
  - A homogeneous $Q$-preserving $d_R$ can send those $g=3$ components onto the $Q=1$ target.
- **Honest homogeneous test** (`review_checks.txt` (3)). Edges need $Q'-Q\in2a_2\cdot b$ with $b\ge\max(0,\ell'-\ell)$ and $k'\le k$; offsets are $b_k=c(k-1)$, $|c|\le16$.
  - 12 of 49 family charges pass all 109 conditions for some $c$. All of them have $|a_2|=1$. They include $Q^*=(1,0,-1)$ for every even $c\ge4$, and $(1,0,+1)$ for every even $c\le-4$.
  - No charge with $a_2=0$ or $|a_2|=2$ passes, and none needs to.
- **What survives of the kill.**
  - Charges with $a_2=0$ (SO(8)′-invariant, $h\,n_h+\beta N_B$, plus $c\ell$): the four-state proof is honest. It gives $b_2=h=\beta=h-2\beta$, so $h=\beta=0$, for any offsets.
  - The structural fact of NOTE §1.2: only SO(8)′-invariant charges grade $V_\lambda$.
  - Nothing else. torus_z1's "$Q^*$ fails 85/109" is a proxy failure.
- **Statements that are wrong as written** (orchestrator to fix):
  - SUMMARY §4.6, "Excluded: … $a_2N_2$ … holds … on the $E_1$ (Kostant) double complex";
  - `review_torus_aabn/MINI_REVIEW.md` §2, "holds both on the $K_8$-projected terms and on the honest $E_1$";
  - AUDIT §3.5, "spectral-flow charges … die";
  - root STATUS line 17, "torus gradings".
- **Corrected SUMMARY §4.6:**

> 6. **torus_z1 kill, scope corrected 2026-12-04** [table proof for $a_2=0$; proxy only for $a_2\ne0$] (`torus_z1/`; `qstar_filter/NOTE.md` §2; `qstar_filter/review/MINI_REVIEW.md` §3). Excluded: any Regge differential homogeneous in an SO(8)′-invariant charge $h\,n_h+\beta N_B+c\,\ell$, with any integer offsets. The witnesses are A+ $p=7,11$, C $p=8$ and A− $p=9$ at $a_2=0$, which force $h=\beta=0$. For charges that see the spectral-flow charge ($a_2\ne0$), the four-state proof applied only to the $K_8$-projected (virtual) pieces. Highest-weight vectors are not $Q$-homogeneous, so the honest condition is the $E_1$ pairing (H) of `qstar_filter`, in which equalities become inequalities. That condition is passed to $p=30$ by the homogeneous $Q^*=n_h-N_2$ with $b_k=c(k-1)$ for every even $c\ge4$, and by 12 of the 49 family charges (all with $|a_2|=1$). **No homogeneous or filtered $N_2$-graded Regge differential is excluded by counting.** Kept [argument]: only SO(8)′-invariant charges (up to $\delta X$) grade the class multiplicity spaces.

## 4. Proxy (P) is not necessary: correct

The pieces $m_k(\lambda;Q)$ are Euler characteristics of a filtered, not graded, space. $Q^*$ is not $\mathfrak n$-homogeneous, so they can be negative, and a negative entry says nothing about $d_R$. Separately, a window on $d_R$ is not inherited by the transferred differential (§1 above). So neither the 67 negative-piece failures nor the "$w=1$ passes on the clean 42" carries weight. Reporting (P) was the right choice; pre-registering it as a kill criterion was not.

## 5. Relation to the goals

- **Park: agreed.** The route is $Q^*$-graded Regge differentials, and since homogeneous ones are now back too, the filtered/homogeneous distinction is moot at counting level. Counting cannot falsify it at $p\le30$; I added the $w\cdot\lambda$ conditions and the strict $k'\le k$ rule, and found no failure.
- **"Explicit $\psi_{2\to1},\psi_{3\to2}$" is not a falsifier in the project's sense.** If one natural map fails, only that map dies. The sharp version would solve for *all* SO(8)′-equivariant, $Q^*$-filtered maps $\widehat{\mathcal S}_3\to\widehat{\mathcal S}_2\to\widehat{\mathcal S}_1$ at $p\le11$ with $d^2=0$ and concentration at A±, C. That is a quadratic feasibility problem on small spaces: cheap to state, but not obviously cheap or decisive, because every counting condition already passes there. It is not worth a session unless someone pre-registers that full version.
- **Bloat.**
  - NOTE §5 (the $w=2$ sketch) is speculation about a window that no test can see.
  - The 49-charge "family control" applies `edge_H` (step 2, direction down) to charges where it is not the honest rule. It is fine as a control, but should not be quoted as a scan.
  - Keep NOTE §2 and §4; trim the rest when it is committed.
- **Integrity: clean.**
  - The scripts import only code.
  - The tables are regenerated, and the pickle is in `.gitignore`.
  - No bypassed computation; calibration reproduces torus_z1 condition by condition.

## Verdict

(H) is a correctly derived necessary condition. It misses $k'\le k$, which is harmless, and it is not the only one: the $w\cdot\lambda$ conditions are extra and also pass. It passes 109/109, but the pass only says there is no counting obstruction. The re-runs reproduce exactly, and the post hoc characterisation (parity plus even $c\ge4$) is right. The side finding is true and is the real result: torus_z1's kill of $a_2\ne0$ charges was a proxy kill. The homogeneous $Q^*$, and 12 of 49 charges, pass the honest condition. Replace SUMMARY §4.6 with the boxed text in §3, and change root STATUS "torus gradings" to "SO(8)′-invariant gradings; $N_2$-gradings not excluded by counting". Park the route. Do not spend a session on the natural $\psi$ maps.
