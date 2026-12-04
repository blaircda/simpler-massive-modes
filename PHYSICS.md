# PHYSICS — what the III.B existence problem is, and what the closed-string facts mean

2026-12-04. Written from `AUDIT_0312.md` §2. Every statement tagged **checked** is executed in [`audit_followup/proofs/physics_checks.py`](audit_followup/proofs/physics_checks.py), which gives 20/20 → `audit_followup/proofs/results/physics_checks.txt`. The Bars equation numbers refer to [hep-th/9503228](https://arxiv.org/abs/hep-th/9503228). The paper's sections are III.1–III.3; this project's "III.B" is the minimal scheme of III.2 and "III.C" is III.3.

## 1. The goal is unchanged

The target is a non-negative SO(10) character $R^{10}_n$ with $\mathrm{Res}^{SO(10)}_{SO(9)}R^{10}_n=R^9_n=\sum_{i\le n}r^9_i$, for every $n$. This is one-sided and cumulative.
- This is Bars's minimal scheme as he writes it, on each side separately: at $M^2=n$, the states $(l',l)=(0,n)+(1,n-1)+\dots+(n-1,1)$ appear once each (eq. (22)).
- The left and right sides are built independently, each with $-M^2+l'+l=0$ (eq. (21)).
- Nothing below changes this target. The open problem is still $A_n\ge0$ for all $n$; it is verified for $n\le80$.

## 2. The base multiplet does not lift on one side

- **Checked.** $256=44+84+128$ (SO(9)) has no non-negative SO(10) lift. No SO(10) irrep has all its Gelfand–Tsetlin components in $\{44,84,128\}$: each $V_\lambda$ contains both $(\lambda_1,..,\lambda_4)$ and $(\lambda_2,..,|\lambda_5|)$.
- It lifts only virtually: $\mathrm{Res}(54+120+144-45-16-1)=256$.
- This is why the problem is posed for $r^9_n$, with 256 divided out on each side.
- **Checked.** The massive closed-string base is $\Lambda^\bullet(16)$ of SO(10). It has dimension $2^{16}=256^2$, 23 irreps, multiplicity sum 27, and is σ-invariant. Its restriction is exactly $(44+84+128)^2$ (27 SO(9) irreps, multiplicity sum 78).
- So a two-sided uplift is $R^{10}_{n,L}\otimes R^{10}_{n,R}\otimes\Lambda^\bullet(16)$, which restricts to $R^9_n\otimes R^9_n\otimes256^2$.

## 3. Cross-level states are forced

$R^9_n\otimes R^9_n=\sum_{i,j\le n}r^9_i\otimes r^9_j$. The terms with $i\ne j$ have $N_L\ne N_R$ and are absent from the perturbative closed string.
- **Checked (exact Farkas).** Keeping only the level-matched terms fails already at $n=2$: $b=(1+9\otimes9)\otimes256^2$ has 64 SO(9) irreps and dimension 5 373 952.
  - The candidate set, built independently, has 121 SO(10) irreps (81 σ-classes, the audit's count). Every candidate has all its GT components in $\mathrm{supp}\,b$.
  - The audit's certificate $y$ has 8 terms, on the Dynkin labels $(4,0,0,1)^+,(3,1,0,1)^-,(3,0,1,1)^+,(5,0,0,0)^+,(4,1,0,0)^-,(4,0,1,0)^+,(5,0,0,1)^-,(6,0,0,0)^-$. It gives $\min A^Ty=0$ and $b^Ty=-1$, so no rational $c\ge0$ has $Ac=b$.
  - An exact LP (PPL) agrees. The same holds for $9\otimes9\otimes256^2$ alone.
  - Control: the unmatched $(1+9)^2\otimes256^2$ is $\mathrm{Res}(10\otimes10\otimes\Lambda^\bullet16)$, and there $b^Ty=5\ge0$.
- **Reading.** Bars's own scheme already contains these states: he pairs $(l',l)_L$ with $(\tilde l',\tilde l)_R$ independently, so $l\ne\tilde l$ occurs with $l+l'=\tilde l+\tilde l'$.
  - What the $n=2$ certificate adds is that this is *necessary*: no SO(10) completion of the level-matched sector alone exists.
  - The one-sided formulation (§1) is therefore the right one, not a simplification.

## 4. O(10) parity and chirality

- **Checked.** No integral σ-invariant one-sided uplift exists at $n=3$. Here σ is $l_5\to-l_5$.
  - Every spinor-class SO(10) irrep has $\lambda_5\ne0$ and the same restriction as its σ-partner. So in a σ-invariant integral χ, spinor SO(9) multiplicities are even.
  - But $R^9_3=1+9+44+16$ contains 16 once.
  - So the one-sided $A_n$ (`scs` chiralities) is a Spin(10) character, not an O(10) one. This is forced; it is not a defect.
- **Checked.** For any SO(10) character $A$, $A\otimes\sigma(A)\otimes\Lambda^\bullet(16)$ is σ-invariant, because $\Lambda^\bullet(16)$ is.
  - The IIA-like assignment, with opposite chiralities on the two sides, is therefore O(10)-compatible.
  - The IIB-like $A\otimes A\otimes\Lambda^\bullet(16)$ is not: at $n=3$, with $A_3=54+16$, it differs at $g$ and $\sigma g$.
  - Shifting $A_n$ by the kernel $\delta Z$ changes $A_n\otimes\sigma A_n$ by an element of $(\delta^2)$ (`uplift_structure/` S4).
- Whether M-theory requires O(10) (11D parity with $C\to-C$) is not addressed here. The statement is only that a proof of $A_n\ge0$ yields an O(10)-compatible closed-string assignment.

## 5. III.C follows from III.B

Bars's higher-multiplicity scheme (III.3, eqs. (46)–(48)) puts the state $(l',l)$ at $M^2=n=l+l'$ with multiplicity $p(l')$, the number of partitions of $l'$ (after eq. (47); eq. (48) lists $1,1,2,3,5$). With $p(-1)=0$ and $R^9_0=0$, Abel summation gives

$$R^{\rm III.C}_n=\sum_{l'=0}^{n-1}p(l')\,r^9_{n-l'}=\sum_{k=0}^{n-1}\big(p(k)-p(k-1)\big)\,R^9_{n-k}.$$

- Here $p(k)-p(k-1)\ge0$: it counts the partitions of $k$ with no part 1.
- **Corollary.** If $A_m\ge0$ and $\mathrm{Res}\,A_m=R^9_m$ for all $m\le n$, then $\sum_k(p(k)-p(k-1))A_{n-k}$ is a non-negative SO(10) uplift of $R^{\rm III.C}_n$.
  - The restriction is proved for every $m$, and $A_m\ge0$ is verified for $m\le80$. So **III.C existence holds for $n\le80$**, and it would hold for all $n$ with III.B.
- **Checked:** the identity on the stored $r^9$ for $n\le40$; $p(k)\ge p(k-1)$ for $k\le500$; eq. (48)'s multiplicities.
- Bars calls III.3 "a mnemonic" and checks it only to level 5.

## 6. What a proof of $A_n\ge0$ would and would not establish

- **Would:** III.B existence at every level in closed form (Bars's independent-sides formulation); III.C at every level (§5); and an O(10)-compatible closed-string assignment $A_n\otimes\sigma(A_n)\otimes\Lambda^\bullet(16)$ (§4).
- **Would not:**
  - a dynamical mechanism producing the $N_L\ne N_R$ states;
  - a derivation of the `scs` chiralities (a naturalness question, not an existence gap; `pole_sum/review/REVIEW.md` §1.1);
  - uniqueness, which fails beyond $n=6$;
  - a link to SO(10,2) or 2T physics (`LITERATURE_SEARCH.md`).
