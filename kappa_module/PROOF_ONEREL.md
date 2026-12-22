# The first irreps where a super-Yang–Mills relation acts, every level (2026-12-22)

Notation as in [`PROOF.md`](PROOF.md), [`PROOF_ALLP.md`](PROOF_ALLP.md) and [`PROOF_HOOK.md`](PROOF_HOOK.md). $(q)_n=\prod_{i\le n}(1-q^i)$, $[n]_q=(q)_n/((1-q)(q)_{n-1})$, $[n,m]_q$ is the $q$-binomial. An irrep $\Lambda$ of $\mathrm{so}(10)$ is written $w=(\Lambda_1,\Lambda_2,\Lambda_3,\Lambda_4,-\Lambda_5)$, a weight of $\mathfrak{gl}_5$.

> **Theorem D.** Let $\Lambda=(l_1,l_2,l_3,m+1,m)$ with $l_1\ge l_2\ge l_3\ge m+1$, $m\ge-\frac12$, all integers or all half-integers, and $\nu=l_1+l_2+l_3+1$. For every $n$ the multiplicity of $\Lambda$ in $\mathcal H_n$ at $\nu$-degree $\nu$, and the coefficient of $q^{n-1}$ in the refined pole sum for $\Lambda$ at that $\nu$, are both equal to the coefficient of $q^{n-1}$ in
> $$\mathrm{Free}_w(q)-\sum_b\big(q^3[r+2]_q-q^{2r+5}\big)\,q^{r+b}\,[r,b]_q\,f^\alpha(q)f^\beta(q),\qquad r=a+b.$$
> Here $\mathrm{Free}_w$ counts highest-weight words in the ten letters $\nabla_A,\chi^A$ ($A=1..5$) by $\#\nabla+2\#\chi+\mathrm{maj}$, and the sum is the word count of Theorem C for $\Lambda-(\frac12,\frac12,\frac12,\frac12,-\frac12)=(l_1-\frac12,l_2-\frac12,l_3-\frac12,m+\frac12,m+\frac12)$, split by $b$, with $a,\alpha,\beta$ as there. The coefficients are $\ge0$, because they are dimensions.

**Status: complete argument, not yet reviewed by anyone else.** The main steps have numerical tests (§6). Prop. 1 is tested only through its consequence (the full module and the reduced model give the same counts), and Theorem B″ only through the dimension of $H_0$.

**Inputs used as given.** Those of `PROOF_HOOK.md`, and Theorem C itself with its proof.

**Meaning.** In the sector $\nu=\langle\Lambda,(1,1,1,1,-1)\rangle$ the super-Yang–Mills algebra reduces to the letters $\nabla_A,\chi^A$ with one relation $R=\sum_A[\nabla_A,\chi^A]$, of weight $(\frac12)^5$. Put $g=w_4+w_5$.
- $g=0$ is Theorem C: $R$ has $g=1$ and cannot occur.
- $g=1$ is Theorem D: every word contains exactly one letter with $g=1$ (from $\nabla_4,\nabla_5,\chi^1,\chi^2,\chi^3$), and $R$ is used once.

The theorem gives Conjecture K$_\nu$ and Conjecture S for these $\Lambda$ at this $\nu$. It also says how a relation enters the level count: a word with $r$ other letters in which $R$ is inserted removes $q^3[r+2]_q-q^{2r+5}$, not the $q^3[r+1]_q$ of an ordinary letter.

**What is new.** The irreps $(l_1,\frac12,\frac12,\frac12,-\frac12)$ have two variables and are in Theorem P2. All others, i.e. those with $l_2+l_3\ge2$, are new for $n>3N+3$: 16 of the 21 irreps with $\nu\le7$.

**What it does not give.** One $\nu$-degree per $\Lambda$, as before. $A_n(\Lambda)$ sums over $\nu$-degrees, so its positivity is not proved. For $g\ge2$ only the pole-sum half is done (§5).

## 1. The reduced model

**Fields.** Set to zero all coordinates of $B$ with $\langle\Lambda,(1,1,1,1,-1)\rangle<\nu$, and $\psi_{45}$. Left are $x^A$ (weight $e_A$) and nine of the ten $\psi_{AB}=-\psi_{BA}$ (weight $h-e_A-e_B$, $h=(\frac12)^5$). Let $i,j,k,l\in\{1,2,3\}$, $B,C\in\{4,5\}$, and $\rho^k=\frac12\epsilon^{ijk}\psi_{ij}$.

| | $g=0$ | $g=1$ |
|---|---|---|
| even | $x^i$ | $x^4,x^5$ |
| odd | $\psi_{iB}$ | $\rho^k$ |

$\psi_{45}$ has $g=-1$. So on the quotient $g\ge0$. Let $\mathcal A_0=\mathbb C[x^i_n]\otimes\Lambda(\psi_{iB,n})$ be the part with $g=0$. The part $\mathcal A_1$ with $g=1$ is linear in $x^B,\rho^k$ over $\mathcal A_0$.

**Symmetries.** Seven components of $\kappa$ act: $\kappa_4,\kappa_5\in\mathbb C^3[[t]]$ and $\lambda\in\mathbb C[[t]]$. With $\epsilon^{45}=1$ and commuting parameters,

$$Q\psi_B=x\times\kappa_B,\qquad Q\rho=\lambda x-x^4\kappa_4-x^5\kappa_5,$$

$$Qx^l=2\epsilon^{ijl}\epsilon^{BC}\,\partial\psi_{iB}\,(x\times\kappa_C)_j,\qquad Qx^B=2\epsilon^{BC}\big[\partial\psi_C\cdot Q\rho+\partial\rho\cdot(x\times\kappa_C)\big].$$

They come from $Q\psi_{AB}=\epsilon_{ABCDE}x^C\kappa^{DE}$ (sum over $D<E$) and $Qx^E=-2\epsilon^{ABCDE}\partial\psi_{AB}\,Q\psi_{CD}$ (sum over $A<B$, $C<D$).

**Closure.** By Lemma 0 of `PROOF.md`, $Q^2$ is on $B$ a diffeomorphism plus a transformation with parameter $\kappa''$, built from two $\kappa$'s and fields. On the quotient, the component of $\kappa''$ of weight $(-\frac12)^5$ would have to contain a coordinate that was set to zero, and the components $\kappa''^{ij}$ have $g=-1$ and would have to contain $\psi_{45}$. So both vanish. The remaining five components of $\kappa$ outside $\kappa^{DE}$ act by zero on the quotient. So the seven symmetries close, up to diffeomorphisms. As in `PROOF_HOOK.md` §1 it follows that $\mathcal A_1^\kappa$ is $\mathrm{Diff}_+$-invariant.

> **Prop. 1.** Restriction is an isomorphism from the part of $\mathcal H$ with $\nu=\langle\Lambda,(1,1,1,1,-1)\rangle$ and $g=1$ to $\mathcal A_1^\kappa$.

*Proof.* As Prop. 1 of `PROOF_HOOK.md`, with these changes.
- Where $\phi=x^1_1\ne0$ the reduced symmetries reach $x^1=\phi t$, $\psi_{2B}=\psi_{3B}=0$ and, with $\lambda$, $\rho^1=0$.
- The functions with $g=1$ there are the expressions linear in $x^4_n,x^5_n,\rho^2_n,\rho^3_n$ over $\mathbb C[\phi^{\pm1},x^2_n,x^3_n,\psi_{1B,n}]$. This is also the corresponding part of the slice module $M$, because the slice has no $\psi_{45}$.
- So restriction is injective and every $f\in\mathcal A_1^\kappa$ is the restriction of a unique $F$ in $M$. If $F$ had a pole at $\phi=0$, its leading coefficient would be a non-zero element with $g=1$ of the slice module adapted to $x^2$, at $\phi=0$. Those are functions on the reduced model, so its restriction would not vanish. But it does. $\square$

**Highest weights.** $\mathcal H$ is $\le0$ for the grading $\langle\Lambda,(1,1,1,1,-1)\rangle-\nu$, and the positive roots $e_A+e_B$ (in $w$) raise it. So the multiplicity of $\Lambda$ is that of the $\mathfrak{gl}_5$-module $w$, i.e. $\sum_{\sigma\in S_5}\mathrm{sgn}(\sigma)\,\dim(\text{weight space } w+\delta-\sigma\delta)$, $\delta=(4,3,2,1,0)$. Each $w+\delta-\sigma\delta$ has $g\le1$, and there is nothing at $g<0$. So the torus characters at $g=0$ (Theorem C) and $g=1$ are enough.

## 2. Upper bound: basic one-forms

Give $x^4,x^5$ degree 2, $\rho,\psi_{iB}$ degree 1, $x^i$ degree 0. Every term of the symmetries changes the degree by $\pm1$. The lowering terms are

$$Q^-\psi_B=x\times\kappa_B,\qquad Q^-\rho=\lambda x,\qquad Q^-x^B=2\epsilon^{BC}\big[\lambda\,\partial\psi_C\cdot x+\partial\rho\cdot(x\times\kappa_C)\big],\qquad Q^-x^i=0.$$

So the part of lowest degree of an element of $\mathcal A_1^\kappa$ is killed by $Q^-$, and it is $\mathrm{Diff}_+$-invariant. (The filtration by $\psi$-degree alone is not good enough. At weight $h$ it allows one invariant too many, at $q^4$.)

Put $Y_B=x\cdot\psi_B$ as before, and

$$P=\partial\rho,\qquad X^B=x^B+2\epsilon^{BC}\,\partial\rho\cdot\psi_C.$$

Then $X^B$ and $P$ do not change under $\kappa_4,\kappa_5$, and

$$Q^-_\lambda P^i=\partial(\lambda x^i),\qquad Q^-_\lambda X^B=2\epsilon^{BC}\,\partial(\lambda Y_C).$$

*So $(P^i,X^B)$ transforms as a tangent vector $(dx^i,dY_C)$ to the arc $(x^i,Y_C)$ in $\mathbb C^{3|2}$, and $\lambda$ is the contraction with an infinitesimal reparametrisation, $\lambda\in\mathbb C[[t]]$, zero mode included.*

> **Prop. 2.** Taking the part of lowest degree embeds the associated graded space of $\mathcal A_1^\kappa$ into the space $\Omega$ of expressions linear in $P^i_n,X^B_n$ ($n\ge1$) over $\mathbb C[x^i_n]\otimes\Lambda(Y_{B,n}:n\ge2)$ that are killed by the Lie derivatives $t^{j+1}\partial_t$, $j\ge1$, and by the contractions $\lambda=t^j$, $j\ge0$.

*Proof.* Use $(x^i,\psi_B,\rho,X^B)$ as free variables. The coefficients of $X^B_n,\rho^k_n$ are invariant under $\psi_B\to\psi_B+x\times\kappa_B$. By the proof of Prop. 2 of `PROOF_HOOK.md` they lie in $\mathbb C[x]\otimes\Lambda(Y)$. The rest is the statement above. $\square$

The *content* $c=(n_1,n_2,n_3,b_4,b_5)$ of an element of $\Omega$ counts fields of type $x^i$ or $P^i$, and $Y_B$ or its tangent. Let $S=(-\frac12,-\frac12,-\frac12,\frac12,\frac12)$. The weight is $w=S+\sum n_ie_i+\sum b_B(h-e_B)$. Several contents have the same weight.

## 3. Counting basic one-forms

Let $N=\sum c_s$, $b=b_4+b_5$, and let $M(c)$ be the count at $g=0$ (`PROOF_HOOK.md` §3):
$$M(c)=q^{N+b+\binom{b_4}2+\binom{b_5}2}\,\frac{(q)_N}{\prod_s(q)_{c_s}}.$$

> **Prop. 3.** The basic one-forms of content $c$ are counted by
> $$D(c)=\frac1{1-q}\Big(q\sum_sM(c-e_s)-M(c)\Big),$$
> $s$ running over the five types.

**The dual space.** Let $R=\mathbb C[t_1,\dots,t_N]$, $J$ the set of slots of type $Y$, $\pi=\prod_{l\in J}t_l$ and $\pi_m=\prod_{l\in J,l\ne m}t_l$. As in `PROOF_ALLP.md` §2, a background slot is dual to one-forms in $dt_l$. A tangent slot $m$ is dual to exact forms $d_mh_m$ with $h_m$ divisible by $t_m$. So the expressions with one tangent slot are dual to

$$\mathcal X=\Big\{X=\sum_mh_m\partial_m:\ h_m\in t_m\pi_mR\Big\},$$

read as $(N-1)$-forms $\iota_Xdt_1\cdots dt_N$. The Lie derivatives act on these as on forms. The contractions are dual to $g\mapsto\pi g\,v_j$, $j\ge0$, with $v_j=\sum_lt_l^{j+1}\partial_l$. So $\Omega$ is dual to $C/\sum_{j\ge1}L_{v_j}C$ with

$$C=\mathcal X\Big/\sum_{j\ge0}\pi R\,v_j=\mathcal X\Big/\bigoplus_{j=0}^{N-1}\pi R\,v_j .$$

(For $j\ge N$ reduce modulo $\prod_l(z-t_l)$.) Contents are recovered by taking coinvariants under permutations of equal slots, with a sign for $Y$.

**$C$ lives on hyperplanes.** Pull $\iota_Xdt$ back to $H_{ml}=\{t_m=t_l\}$: the result is $(h_m-h_l)|_{t_m=t_l}$ up to sign. For $m\in J$ take also $(h_m/t_m)|_{t_m=0}$, a top form on $\{t_m=0\}$. These maps commute with $L_{v_j}$, $j\ge1$, and kill the $\pi g\,v_j$. *Together they are injective on $C$.* If all vanish, then $h_m=t_m\pi k_m$ with $k_m-k_l$ divisible by $t_m-t_l$, and Newton interpolation gives $k_m=\sum_{j<N}g_jt_m^j$ with $g_j\in R$, so $X=\sum\pi g_jv_j$.

**The complex.** Let $z$ act on $\mathcal X$ by $h_m\mapsto t_mh_m$. This preserves the submodule, so $C$ is a module over $\tilde R=R[z]$. On $H_{ml}$, $z$ is the common value $t_m=t_l$, and on $\{t_m=0\}$ it is 0. Each of these hyperplanes has $N-1$ coordinates. The operators $e_k(\hat t)$, defined by $\sum_k(-1)^ke_k(\hat t)y^k=\prod_l(1-t_ly)/(1-zy)$, act on $C$ and are on each hyperplane the elementary symmetric functions of those coordinates. So on $C$ every $v_j$, $j\ge1$, is a combination of $v_1,\dots,v_{N-1}$ with coefficients in $\tilde R$, and these are independent on each hyperplane. Since $L_{fv}\omega=L_v(f\omega)$ on top forms,

$$\mathcal K(C)=C\otimes\Lambda(v_1,\dots,v_{N-1}),\qquad\omega\otimes u\mapsto\iota_u\omega,$$

is a complex under $d$, a subcomplex of the forms on the hyperplanes. Its $H_0$ is the space we want.

**A filtration.** Number the slots. Let $C_p\subset C$ be the classes that have a representative with $h_1=\dots=h_p=0$. If a field $\pi\sum g_jv_j$ has $h_1=\dots=h_{p-1}=0$, its $h_p$ is divisible by $t_p\pi\prod_{a<p}(t_p-t_a)$. So
$$C_{p-1}/C_p=t_p\pi_pR\big/t_p\pi_p\,t_p^{\epsilon_p}\prod_{a<p}(t_p-t_a)R,\qquad\epsilon_p=1\text{ if }p\in J,\ 0\text{ otherwise}.$$
Filter further by the factors $t_p^{\epsilon_p},t_p-t_1,\dots,t_p-t_{p-1}$ in this order. All steps are stable under $z$ and $L_{v_j}$. The pieces are $\Pi\,\mathbb C[\text{hyperplane}]$, read as top forms in the $N-1$ variables $t_l$, $l\ne p$, with
- $\Pi=\pi_p$ on $\{t_p=0\}$;
- $\Pi=t_i^{1+\epsilon_i+\epsilon_p}\prod_{l\in J,\,l\ne p,i}t_l\prod_{a<i}(t_i-t_a)$ on $\{t_p=t_i\}$.

> **Theorem B″.** Let $\Pi=\prod_lt_l^{e_l}\prod_{a<l}(t_l-t_a)^{e_{al}}$ in $r$ variables, with integers $e_l,e_{al}\ge0$. The complex $\Pi\,\mathbb C[t]\otimes\Lambda(v_1,\dots,v_r)$ has homology only in degree 0.

*Proof.* Repeat §3 of `PROOF_ALLP.md` with $\Delta_\Pi(\eta)=\Pi^{-1}\mathrm{div}(\Pi\eta)$. Here $m$ is the induction variable of that section.
- $\Delta_\Pi$ is polynomial, because fields in $\mathcal D$ are tangent to all the hyperplanes in $\Pi$.
- Split $\Pi=\Pi_{\le m}\Pi_{>m}$, where $\Pi_{\le m}$ collects the factors that contain only $t_1..t_m$. Put $\Pi_{>m}$ into the integrals $\psi_c$. It is polynomial and non-zero almost everywhere, so boundary terms and independence are as before.
- Item 1 becomes $\psi_c(\nabla n)=\theta^{-1}\partial_m\big(\theta\,W_m(t_m)\psi_c(n)\big)$ with $\theta=t_m^{e_m}\prod_{a<m}(t_m-t_a)^{e_{am}}$.
- On the special fibre this is $t_m^{-E}\partial_m\big(t_m^{m+1+E}\bar\psi(n)\big)$ with $E=e_m+\sum_{a<m}e_{am}\ge0$. The shortest-relation argument is unchanged, and $\bar\nabla n=0$ forces $\bar\psi(n)=0$. $\square$

**Proof of Prop. 3.** Theorem B″ with $r=N-1$ applies to every piece. By the long exact sequences $\mathcal K(C)$ has homology only in degree 0. The $v_j$ are symmetric in the slots. So, as graded modules for the permutations of equal slots,
$$\mathrm{ch}\,H_0=\mathrm{ch}\,C\cdot\prod_{j=1}^{N-1}(1-q^j).$$
Let $H(c)=M(c)/(q)_N$, the series of all functions of content $c$. A tangent field of type $s$ has modes $\ge1$, so $\mathcal X$ has series $\frac q{1-q}\sum_sH(c-e_s)$. The submodule has $[N]_qH(c)$. Multiply by $(q)_{N-1}$. $\square$

**The same number in terms of the algebra.** Let $T_1(w)=\sum_cD(c)$ over the contents of weight $w$. By Prop. 1 and 2 it bounds the multiplicity of $w$ from above, level by level. Put $X_i=q^{n_i}$, $U_B=q^{b_B}$ and $Z=q^N$. Then
$$\frac{D(c)}{M(c)}=\frac{U_4^{-1}+U_5^{-1}+Z-X_1-X_2-X_3}{(1-q)(1-Z)} .$$
Insert one letter with $g=1$ into a word with $r$ letters: $\nabla_B$ gives $q[r+1]_q$, $\chi^i$ gives $q^2[r+1]_q$. Attribute $\nabla_4$ to the content that has one more $Y_5$, $\nabla_5$ to the one with one more $Y_4$, and $\chi^i$ to the one with one more $x^j$ and $x^k$. Relative to $M(c)$ this is
$$\frac{U_4^{-1}+U_5^{-1}-2}{1-q}+\sum_{j<k}\frac{(1-X_j)(1-X_k)}{(1-q)(1-Z)} .$$
The difference is
$$-\frac{\prod_i(1-X_i)+Z(U_4^{-1}-1)(U_5^{-1}-1)}{(1-q)(1-Z)} .$$
The first term belongs to the word $d=c-x^1-x^2-x^3$, the second to $d'=c-Y_4-Y_5$. Both have weight $w-h$, and each word of that weight occurs once as $d$ and once as $d'$. With $r$ letters in the word the two terms are
$$-\frac{q^3(1-q^{r+1})(1-q^{r+2})}{1-q}M(d)\quad\text{and}\quad-\frac{q^{r+4}(1-q^{r+1})}{1-q}M(d'),$$
with sum $-(q^3[r+2]_q-q^{2r+5})M$. Therefore

$$T_1(w)=\big(\text{words of weight }w\text{ with one }g=1\text{ letter}\big)-\sum_r\big(q^3[r+2]_q-q^{2r+5}\big)M_r(w-h),\qquad(\ast)$$

where $M_r$ is the $g=0$ count with $r$ letters. At $q=1$ this is the number of words minus the number of ways to insert $R$. Taking highest weights gives the formula of Theorem D.

## 4. Lower bound

**The algebra.** Let $L$ be the Lie superalgebra on $\nabla_A$ (even), $\chi^A$ (odd) with the relation $R=\sum_A[\nabla_A,\chi^A]=0$. The odd derivations

$$D^{AB}\nabla_C=-\delta^A_C\chi^B+\delta^B_C\chi^A,\qquad D^{AB}\chi^C=\epsilon^{ABCDE}[\nabla_D,\nabla_E]$$

satisfy $D^{AB}R=0$ and, modulo $R$, $\{D^{AB},D^{CD}\}=\mathrm{ad}(-2\epsilon^{ABCDE}\nabla_E)$. So $L_{\rm ext}=L\oplus\langle D^{AB}:(AB)\ne(45)\rangle$ is a Lie superalgebra, graded by $g\ge0$. Its $g=0$ part is the $L_{\rm ext}$ of `PROOF_HOOK.md` §4. Put $D_k=\frac12\epsilon_{kij}D^{ij}$, which has $g=1$. Then

$$\{D^{i4},D^{j4}\}=\{D^{i5},D^{j5}\}=\{D_k,D_l\}=0,\qquad\{D_k,D^{i5}\}\propto\delta_k^i\nabla_4,\qquad\{D_k,D^{i4}\}\propto\delta_k^i\nabla_5 .$$

Let $U_0,U_1$ be the parts of $U(L)$ with $g=0,1$. The span of $D^{i5},D_k,\nabla_4$ is a subalgebra, and so is the span of $D^{i4}$. By PBW, in degree $g=1$,

$$U(L_{\rm ext})\big/\big(D^{\cdot5}U+D_kU+UD^{\cdot4}\big)\cong U_1/\nabla_4U_0 .\qquad(\ast\ast)$$

The words that begin with $\nabla_4$ are lost. This is the price of the relation $\{D_k,D^{k5}\}\propto\nabla_4$. They are recovered below by hand.

**The deformation.** Let $u=1-\frac st$. Replace
$$x^4\to ux^4,\quad\psi_5\to u\psi_5,\quad\rho\to u\rho,\quad\kappa_5\to u\kappa_5,\quad\lambda\to u\lambda,$$
and leave $x^i,x^5,\psi_4,\kappa_4$ alone. Then $\varepsilon_5=Q(u\psi_5)=u\,x\times\kappa_5$, and $\varepsilon_\rho=u(\lambda x-x^4\kappa_4-x^5\kappa_5)$ is $u$ times the undeformed $Q\rho$. The induced transformation $Q^s$ of the fields is regular:

$$Q^sx^4=2\big[\partial(u\psi_5)\cdot Q\rho+\partial(u\rho)\cdot(x\times\kappa_5)\big],\qquad Q^sx^5=-2\big[\partial\psi_4\cdot uQ\rho+\partial(u\rho)\cdot(x\times\kappa_4)\big],$$

$Q^s\rho=Q\rho$, $Q^s\psi_B=Q\psi_B$, and $Q^sx^i$ is as in `PROOF_HOOK.md`. In the first formula a common factor $u$ has cancelled; this is why $x^4$ is deformed and $x^5$ is not. All coefficients are polynomial in $s$, all modes are $\ge1$, and $Q^s=Q+O(s)$. So the leading coefficient in $s$ of a $Q^s$-invariant power series is $Q$-invariant. Moreover

$$Q^s x^4_1=0,$$

because both factors of each product in $Q^sx^4$ have modes $\ge1$.

**Family I.** Let $\mathcal W$ be the path-ordered exponential from $t=0$ to $t=s$ of the deformed connection $x^A\nabla_A+\partial\psi_{iB}D^{iB}+\partial\rho^kD_k$, and $f\in U_1^*$ with $f(\nabla_4U_0)=0$. By $(\ast\ast)$, $\Phi_f(s)=f(\mathcal W)$ is defined.
- *It is finite.* The only constant term of the deformed fields in the connection is $-s\,x^4_1\nabla_4$. It gives a logarithm at $t=0$ with coefficient $f(\nabla_4\mathcal W_0)=0$, where $\mathcal W_0$ is the $g=0$ part.
- *It is invariant.* As in `PROOF_HOOK.md` §4, $Q^s\mathcal W=-E(0)\mathcal W+\mathcal WE(s)$ with $E=\varepsilon_{iB}D^{iB}+\varepsilon_\rho^kD_k$. The term with $x\cdot\varepsilon$ vanishes because $x^A\epsilon_{ABCDE}x^C\kappa^{DE}=0$, and the bracket of $\partial\psi D$ with $E$ gives $Q^sx$. At $t=0$ $\varepsilon_4=0$, so $E(0)$ contains only $D^{\cdot5}$ and $D_k$. At $t=s$ $\varepsilon_5=\varepsilon_\rho=0$, so $E(s)$ contains only $D^{\cdot4}$. (Near $t=0$, $\varepsilon_4=O(t)$ beats the logarithm.)

**Family II.** For $h\in U_0^*$ let $\Phi_h(s)$ be the invariant of `PROOF_HOOK.md` §4. Then $s\,x^4_1\,\Phi_h(s)$ is $Q^s$-invariant.

**The two families are independent.** Let $\Phi_f+s\,x^4_1\Phi_h=0$. Write $\mathcal W_0(t,t')$ for the $g=0$ exponential between two times.
- *Terms with $x^4_n$.* The coefficient in $\Phi_f$ is $\int_0^s(t-s)\,t^{n-2}\,G(t)\,dt$ with $G(t)=f\big(\mathcal W_0(0,t)\nabla_4\mathcal W_0(t,s)\big)$ and $G(0)=0$. For $n\ge2$ it must vanish, so $G=0$. For $n=1$ this leaves $\Phi_h=0$.
- *Terms with $x^5_n$ and $\rho^k_n$.* In the same way $f\big(\mathcal W_0(0,t)\,y\,\mathcal W_0(t,s)\big)=0$ for $y=\nabla_5$ and $y=D_k$. For $\rho$ note that $\frac d{dt}(ut^n)$, $n\ge1$, span all polynomials.
- *So $f(v\,y\,v')=0$ for all words $v,v'$ in $\nabla_i,D^{iB}$ and $y\in\{\nabla_4,\nabla_5,D_k\}$.* The nine functions $x^i/t$, $\frac d{dt}\psi_{i4}$, $\frac d{dt}(u\psi_{i5})$ run independently over all polynomials. A combination of iterated integrals on $(0,t)$ and $(t,s)$ is given by a kernel that is constant on each ordered region, with value $\pm f(vyv')$. A kernel orthogonal to all polynomials is zero.
- These words span $U(L_{\rm ext})$ in degree $g=1$, because $\chi^B$ is a bracket of $\nabla_i$ and $D^{iB}$, and $\chi^i$ one of $\nabla_j$ and $D_k$. So $f=0$. The same argument gives $h=0$.

**Count.** At weight $w$ the two families together have dimension

$$\big(\dim U_1(w)-\dim U_0(w-e_4)\big)+\dim U_0(w-e_4)=\dim U_1(w)\ \ge\ T_1(w)\big|_{q=1}.$$

The last step is $(\ast)$ at $q=1$: $U_1$ is the space of words modulo the span of all $vRv'$. A finite-dimensional space of power series has as many independent leading coefficients as its dimension. So $\sum_n$ of the multiplicity of $w$ in $\mathcal A_1^\kappa$ is at least $T_1(w)|_{q=1}$. By §2 and §3 each level is at most the coefficient in $T_1(w)$. So all are equal. With Prop. 1 this proves the module half of Theorem D. $\square$

*Remark.* The independence argument also gives a shorter proof of injectivity in `PROOF_HOOK.md` §4: the coefficients of $\mathcal W$ span all of $U(L_{\rm ext})$, so $f(\mathcal W)=0$ implies $f=0$ without the gauge transformation $h$ used there.

## 5. The pole sum, for every $g$

Let $y_A$ mark $w_A$, $A=2..5$, $Y=(y_2y_3y_4y_5)^{1/2}$, $K=\lceil\frac k2\rceil-1$.

**Extremal part.** Let $\eta=\langle\lambda,(1,1,1,-1)\rangle$. The condition $\nu=\langle\Lambda,(1,1,1,1,-1)\rangle$ says that $\eta$ minus the $\nu$-degree of $F_k$ and of $\prod(1-\nu^2q^n)$ is $k-1$. That is the largest possible value:
- $8_v$ and $8_s$ with $\nu$ have $\eta-1\in\{0,-2\}$, and $\nu^2q^n$ gives $-2$;
- the window has $\eta\le2$ for each $m<\frac k2$, and $8_v+8_s$ at even $k$ has $\eta\le1$. Together $2K+[k\text{ even}]=k-1$.

So every factor is extremal, only the $\mathfrak{gl}_4$ part of the Weyl numerator matters, and $F_k$ becomes
$$\prod_{n\ne k,A}\frac1{1-q^ny_A}\ \prod_{i\ge1,A}\Big(1+q^{\frac k2+i}\frac Y{y_A}\Big)\prod_{m<k/2}q^{\frac k2-m}Y\prod_{A<B}\Big(1+q^{\frac k2-m}\frac{y_Ay_B}Y\Big)\Big[\sum_Ay_A+\frac Y{y_A}\Big]_{k\text{ even}} .$$

**Dependence on $g$.** Put $y_4=\tau/z$, $y_5=\tau z$, $Y_0=(y_2y_3)^{1/2}$, $\omega=(y_2/y_3)^{1/2}$. Then $\tau$ counts $g$ and $Y=\tau Y_0$. For the pair of window factors with $h=\frac k2-m$,
$$q^hY\big(1+q^h\tfrac{Y_0}\tau\big)\big(1+q^h\tfrac\tau{Y_0}\big)=q^{2h}Y_0^2\,\big(1+q^{-h}\tfrac\tau{Y_0}\big)\big(1+q^h\tfrac\tau{Y_0}\big),$$
and for even $k$ the bracket is $\big(1+\frac\tau{Y_0}\big)\big[y_2+y_3+Y_0(z+z^{-1})\big]$. So $F_k$ is its value at $\tau=0$, which is that of `PROOF_HOOK.md` §5, times
$$\frac{\big(-\tfrac\tau{Y_0}q^{1-k/2};q\big)_\infty\,(-\tau\omega q^{k/2+1};q)_\infty\,(-\tfrac\tau\omega q^{k/2+1};q)_\infty}{\big(-\tfrac\tau{Y_0}q^{k/2};q\big)_\infty\,(q\tau z;q)_\infty\,(q\tau/z;q)_\infty}\times(1-q^ky_4)(1-q^ky_5).$$
The last two factors are the Weyl numerators $1-y_B/y_1$, as for $y_2,y_3$.

**Shifts.** The $k$-th pole term depends on $w_1$ only through $q^{kw_1}$. So a factor $q^{ck}$ shifts $w_1$ by $c$. Expanding by Euler's formulas, the pole sum before highest-weight extraction is

$$T_g(w)=\sum(-1)^p\,\prod_{i=1}^3\frac{q^{m_i(m_i+1)/2}}{(q)_{m_i}}\prod_{B}\frac{q^{j_B}}{(q)_{j_B}}\,\frac1{(q)_p}\,M(c),$$

summed over $m_i,j_B,p\ge0$ with $\sum m_i+\sum j_B+p=g$ and over $c$ with
$$w=gS+\sum_i(n_i+m_i)e_i+\sum_B(b_B+j_B)(h-e_B).$$
In words: $g=0$ invariants, times modes $\ge1$ of the tangent fields $P^i$ (odd) and $X^B$ (even), minus modes $\ge0$ of $\lambda$. For $g=1$ the three kinds of terms are $\frac q{1-q}M(c-e_s)$ and $-\frac1{1-q}M(c)$. **This is Prop. 3 term by term.**

**Negative $n_1$.** The identity of `PROOF_HOOK.md` §5 holds for the continuation in $n_1$, where $M(c)$ contains $(q^{n_1+1};q)_{p'}$, $p'=n_2+n_3+b$. This vanishes for $-p'\le n_1\le-1$. Let $v=w+\delta-\sigma\delta$ be a weight used in the extraction. Then
$$-n_1=v_3-v_1+m_1-m_3-n_3,\qquad b=2v_3+g(v)-2m_3-2n_3-\sum_Bj_B,\qquad\sum_Bj_B\le g(v)-m_1-m_3 .$$
So $p'\ge n_3+b\ge2v_3+m_1-m_3-n_3=-n_1+(v_1+v_3)$. And $v_1+v_3\ge w_1+w_3-1\ge g-1\ge0$ for $g\ge1$, since $w_1\ge w_3\ge w_4\ge\frac g2$. So negative $n_1$ do not contribute.

So the refined pole sum in the whole sector is the highest-weight part of $T_g$, for every $g$. For $g=1$ this is the pole-sum half of Theorem D. $\square$

## 6. Checks

Weights in the commands are doubled. Output: `results/onerel_checks.txt`.

| step | check | result | command |
|---|---|---|---|
| theorem, pole sum | all 21 irreps with $g=1$, $\nu\le7$, $n\le26$ | 0 wrong; two altered formulas wrong in 21 of 21 | `onerel_formula.py poles 14 40` |
| theorem, full module (mod $p$) | 13 irreps, $\nu\le7$, $n\le22$. For $(2,2,2,2,1)$ only $n\le20$ of 26, for $(3,1,1,1,0)$ all but the last (predicted zero) level | all equal | `onerel_module.py 75 1 1 1 -1 ...` |
| §1, §2 and §4 together: kernel of all seven symmetries in the reduced model | 6 torus weights, $\nu\le4$ | equal to $T_1(w)$; with $Qx=0$ the count is wrong | `onerel_reduced.py 25 1 1 1 1 1 ...` |
| Prop. 3 | 21 contents, 175 (content, level) pairs, linear algebra on one-forms | 0 wrong; without the zero mode of $\lambda$ 62 pairs change | `onerel_forms.py 60 10000 ...` |
| Theorem B″ | the twists $\Pi$ of the proof, $r\le3$ all (65), $r=4$ half of them (72) | graded dimension $[r]_q!$ in every case | `onerel_twist.py 4` |
| $(\ast)$ | 7259 torus weights, $N\le14$ | 0 wrong, no negative coefficient | `onerel_formula.py identity 14` |
| §4, algebra | $D^{AB}R=0$; brackets; Jacobi | exact; wrong sign fails; without $R$ the brackets fail | `onerel_algebra.py` |
| §4, families I and II | 5 torus weights, $\nu\le\frac72$ | $Q^s$-invariant at every order in $s$ computed; leading terms invariant, their number per level is $T_1(w)$ | `onerel_holonomy.py 1 1 1 1 1` |
| §4, control: allow $f(\nabla_4U_0)\ne0$ | same weights | exactly the functionals that should fail do: 1, 2, 1, 0, 2 | same |
| §5, all $g$ | 110 irreps, $\nu\le\frac{15}2$ (28 with $g=1$, 6 with $g=2$, 1 with $g=3$) | 0 wrong | `onerel_allg.py 15 48` |
| extremal pole sum against `sym_match.py` | 35 irreps, $\nu\le5$, $n\le22$ | 0 differ | `onerel_pole.py 11 26` |
| pole sum summed over $n$ against the one-relation algebra | all irreps of the sector, $\nu\le\frac{11}2$ | equal | same |

- The ranks are mod $p$, so a computed kernel can only be too large.
- In the reduced model the conditions from $\kappa_4,\kappa_5$ alone give the same kernel: $\lambda$ is generated by them.
- Closure (§1): adding the conditions of $\mathrm{Diff}_+$ to the kernel changes nothing at the first four levels of these six weights. $\mathrm{Diff}_+$ alone gives a much larger space (same script).
- In Theorem B″ nothing is claimed for negative exponents. There the count does fail (`onerel_twist.py 2 bad`).

## 7. What is left in this sector

For $g\ge2$ the pole sum is $T_g$ (§5). Not done:
- **The module.** For $g\ge2$, $\psi_{45}$ and the components $\kappa^{ij}$ no longer drop out, and products of $g=1$ fields occur. The form of $T_g$ suggests differential forms of degree $g$ on the same arcs. I have not worked out whether that is right.
- **The lower bound.** The split of the endpoint conditions already loses the words $\nabla_4U_0$ at $g=1$. They came back because $x^4_1$ is invariant. For $g\ge2$ I have no such list of replacements.
- **Positivity** of the highest-weight part of $T_g$ for $g\ge2$: true in the 7 irreps computed, not proved.
