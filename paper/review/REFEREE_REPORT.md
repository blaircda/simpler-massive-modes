# Referee report: "A closed-form SO(10) uplift of the cumulative type IIA massive spectrum" (draft of 4 Dec 2026, commit 66eaacd)

Line numbers refer to `paper/main.tex`; theorem numbers to the built PDF (31 pp.). The draft builds cleanly with `latexmk -pdf`: no warnings, no undefined references. I read the whole paper and checked every proof in §4 and §5 by hand against `pole_sum/PROOF_A_B.md`, `PROOF_Z.md` and `PROOF_POS.md`. I also ran three repo scripts and four checks of my own (§2.4).

## 1. Summary and assessment

**What the paper does.**
- *Proves:* for an explicit integral virtual SO(10) character $A_n$ (Def. 3.2), $\mathrm{Res}\,A_n=R^9_n$ for every $n$ (Thm 4.1). The ingredients are:
  - a residue expansion of the SO(9) content (Thm 4.2, Lemma 4.4);
  - the restriction of the pole terms (Lemma 4.5);
  - the Regge limit $Z_8$ at every class (Thm 4.6), whose singlet line needs Prop. 4.12 and the $q$-series identity $(S_r)$ (Thm 4.13);
  - the tail identity $(\Pi'_j)$ (Thm 4.16).

  It also proves the structural results of §5: Prop. 5.1, Lemma 5.3, Cor. 5.4, Prop. 5.5 and Cor. 5.7.
- *Verifies* by exact computation: $A_n\ge0$ for $n\le80$ (Thm 6.1), the two edge series to $n=160$ and $n=130$ (Thm 6.2), and $r^9_n$ against GMSZ for $41\le n\le70$.
- *Conjectures / leaves open:* positivity for all $n$. Observations: the growth fit; the "reformulation" claim (l. 793).

**Is the main theorem correctly stated and fully proved in the paper?** Correctly stated, yes. Fully proved *in the paper as written*: yes, modulo three external inputs.
- (a) Standard input 2.1 (l. 135–139). It is used in the last line of the proof (l. 557) and implicitly in Cor. 4.3, where "multiplicity of $r^9_n$" presupposes that $r^9_n$ is a character. It is not proved, and the citation is a TODO. Thm 1.1 (l. 87–89) states the result unconditionally. **This is the one substantive gap.** §3 below shows it can be closed in about half a page.
- (b) Lemmas 2.2 (Kostant) and 2.3 (Gelfand–Tsetlin branching). These are standard but carry TODO citations (l. 156, 170).
- (c) Nothing else. Every analytic step of §4 is present in the paper: the contour, growth, residues, the double-series interchanges, Vitali and the analytic continuation (App. A.4). I found no step that silently relies on the repository. Prop. 2.4 does point to the repository for its "details" (l. 180), but it is not used in the main theorem (see R2).

**Framing.** The tagging proved / verified / observation / argument (l. 108) is careful and honest. Theorem 6.1 is clearly marked as a computation, and §1.3 states the open problem plainly. Three framing problems:
- the title calls a virtual character an "uplift" (see R5);
- the claim "Proposition [argument]" (l. 793) sits in a theorem environment;
- the text is saturated with repository-internal history (R2).

## 2. Mathematical correctness, section by section

**2.1 §2–3.**
- Lemma 2.2: correct. The proof of "only $w=1$ is $G$-dominant" (l. 156) is fine.
- Lemma 2.3: the GT chains are correct.
- Prop. 2.4 (the kernel $(\delta)$): only a sketch. Its use at l. 183 (chirality is a selection question) does not need it: splitting a merged class is trivial, since $\mathrm{Res}\,V_\lambda=\mathrm{Res}\,V_{\sigma\lambda}$.
- Def. 3.2 and (13): consistent. The values $A_1=1$, $A_2=10$, $A_3=54+16$ agree with $R^9_{1,2,3}$.
- Missing remark: $q^{kN'}\mathcal S_k(\lambda)$ has only integer powers of $q$ when $N'\equiv l_2$. Odd $k$ has half-integer fermion modes, and they pair with the spinor class. The generating function $h_{N'}$ at l. 525–527 silently uses this. Add one line.

**2.2 §4.1–4.2: Theorem A, Lemma R, Lemma B.** I checked every step.
- Theorem A: the residue normalisation $-\tfrac12\epsilon^{2N}q^{kN}\mathcal N_k(u_0)$ and the parity folding (l. 293); $P=(1-u^2)\Theta/(u^2c)$ and $\Theta(q^{-1}u)=q^{-1}\Theta(u)$ (l. 287); the bound $|\mathcal M|\le C|u|^{-3}$, using $|256(u)|\ge|u|^4/256$ for $|u|\ge2$ (true). App. A.1 (Lemma R): every factor is correct, including $\prod_w(1+x^w)=2+4+\bar4+6$. Lemma B: $e_k-p_k=(k-1)(k-2)/2$ (checked symbolically for $k<12$).
- Small points: Theorem A says "for every $N\in\tfrac12\mathbb Z_{\ge0}$", though the proof also covers $2N=-1$ (harmless). Step 6 (l. 295) is terse: it should say the valuation grows *uniformly* ($e_k+k-1$), which is what makes the residue sum converge $q$-adically.

**2.3 §4.3: Theorem Z.**
- Lemmas Z1–Z3 are correct: the power count of App. A.2, $e_k+\binom{k-1}2-2M^2-[k-1]_{\rm even}-1=0$, holds in both parities, and in Z3 the factor $-q^{2(m+1-2k)}$ and the fermion ratio are right. Z2(iii)–(iv): the poles of $1/H_k$ at $|x|=|q|^{-(2i+1)}$ are cancelled by zeros of $Z_8$, and $W_k$ is regular at $x=q^{-m}$ for generic $g$; the wording is correct, but one sentence would save the reader reconstructing this. Z2(ii) (l. 371, "$\mathcal S_k(x)$ is $Z_8(q^{1-k}x)$ times …"): rephrase in the variable of $T_k$, where $T_k=-Z_8W_k$ and $W_k$ is bounded on the circles $|v|=|q|^{-n-1/4}$.
- Lemma 4.10: the exponent $1+\binom{m-1}2+(k+m-2)-2(k-1)(k+s+1)=(s^2+3s+4)/2$ holds identically (checked symbolically). The sign is $(-1)^{s+1}$.
- **Cor. 4.11(i)** is stated for $b_{k,s}$, defined *with $\pi_0$* (l. 399). It is used for $|a_{m,k}|\le C$ in the spinor class too: l. 394 (half-integer $l$), l. 514 and l. 682. The proof at l. 424 bounds the unprojected $\zeta_mW_k(q^{-m})$ at both roots, so the fix is to state (i) for that quantity. `PROOF_Z.md` §7.0 has the same slip.
- **Prop. 4.12 (singlet limit): correct.** I redid the exhaustion. On $A$, $s>2j$; on $B$, $s\le-2i$. The domination is uniform in $K$. The limits give $\sum_{s\ge1}\lceil s/2\rceil\alpha_s-\sum_{s\le-2}\lfloor|s|/2\rfloor\alpha_s=\sum_{s\ge0}(s+1)\alpha_s=\tfrac12\sum_s s\alpha_s$. The reduction to $(\Sigma_Z)$ (l. 442–445; $u=s+1$, $\sum_u\alpha_{u-1}=0$) is right.
- **Thm 4.13: correct.** (i), (ii), reflection, shift and the annihilator check out; in the $q$-difference step $(1+y_1^2)(1-e_4)-y_1(e_1-e_3)=\prod_{j\ge2}(1-y_1y_j)$; in the uniqueness step $y_1\mapsto y_1/q$ is well defined on $\mathbb Z((q))[[y]]$ and the induction closes. App. A.4: the identity for $E$ and the Gaussian domination are correct, and $D$ is star-shaped.
- **Cor. 4.14: correct.** $A(2m+1)=(-1)^mq^{-m(m+1)/2}(q;q)^3_\infty$ by Jacobi; $A(2p+1)-A(2p-1)$ gives the factor $1+q^p$, and folding $p\to-p$ gives $2\Lambda[F]$. Wording fix at l. 484: replace "$|\varphi_{2p}|\asymp|q|^{p^2/2+p}$" by the upper bound $|\varphi_{2p}|\le C|q|^{p^2/2+|p|}$ (a two-sided estimate is neither needed nor clear at all torus points, and $|p|$ is needed for $p<0$).

**2.4 §4.4–4.5: $(\Pi'_j)$ and the assembly. Both correct.**
- $(\Pi'_j)$: the geometric tail sum, the $k=1$ weight and the symmetric weight $1/((1-q^k)(1-q^{m+1-k}))$ all check. Absolute convergence holds for $j>-1$.
- Assembly: I re-derived (45) and (46); the triple sum, the auxiliary identity and the partial fractions are verified symbolically for $k=2,\dots,7$. (a) $(-1)^k\alpha_k(1-q^k)^{-1}P_k(1;\mu)=\widetilde M_k$ holds. (b) The singlet term contributes $q^j\cdot q/(1-q)$, and Thm 4.6 in its second form gives $q^j\widetilde M_1$ minus the $l_2>j$ tail. (c) The remainder is exactly $-q^j\,\mathrm{Res}_\mu(\Pi'_j)$: its lower parts have $l_3\le\mu_1\le j$, and $b(\lambda,\mu)$ does not depend on $l_2$ once $l_2>j\ge\mu_1$. This "direct comparison of $z^j$ coefficients" is cleaner than `PROOF_A_B.md` §4.2 and equivalent to it.
- *Spot checks run.* `pole_sum/tail_proof_check.py`: $(\Pi'_j)$ holds to $10^{-11}$ for $j=-\tfrac12,\dots,2$, and it and the control fail at $j=-1$, as required. `pole_sum/abel_step_check.py`: $\sum_{s\ge0}(s+1)\alpha_s-q/(1-q)=10^{-25}$, and the $A/B$ decomposition is exact to $10^{-39}$. `pole_sum/sigma_z_proof_check.py`: all steps hold for $r\le4$ and both controls fail; with the committed parameters (y-degree ≤12, $q^{16}$) the output matches the result file.

**2.5 §5. All proofs correct; the points below are notational.**
- **Prop. 5.1:** (1)–(4) check, including the singlet bookkeeping $\frac q{1-q}+H_1(0)-H_0(0)=H_1(0)$. The condition "$j>-\tfrac12$" for $j\in\tfrac12\mathbb Z$ simply means $j\ge0$; say so.
- **Prop. 5.2, Lemma 5.3:** the valuations $1+s/2$ and $(3+s)/2$ are right.
- **Cor. 5.4:** correct, and $(-1)^m=(-1)^s$ holds. But "the factor $1-q^{s+1}$ cancels the factor $j=s+1$ of $(q;q)_\infty$" (l. 631) leaves $[s+1]_q/\prod_{j\ne s+1}(1-q^j)$, because Lemma 5.3 already contains $[s+1]_q$. So $V_m$ is positive *times the positive polynomial $[s+1]_q$*; l. 627 should say so.
- **Prop. 5.5:** the signs $(-1)^j$ (transposition, 3-cycle, 4-cycle, even sign change for $\nu_3<0$) and the $\lambda'$ are correct. Undefined notation: $E(l;l,\nu)$ (l. 643; the generating function of the edge head, $=G_l(l,\nu)$); $|b(m,k)|$ for a series (l. 638; meaning $(-1)^sb(m,k)$); "position $j$", with 0-based positions (l. 645).
- **Cor. 5.7 and Lemmas 5.8–5.9:** correct. The sorting in 5.9(iii) checks ($l_2''+3\le l_2+2$, $\det w=-\det w'$, $wu-\rho_{10}=(l_2-1;\lambda'')$), as does the convergence in 5.8(c) and (d). Edge case: at $n=1$ the proof of Cor. 5.7 uses Lemma 5.9 at level $0$, which is stated only for $n\ge1$; it holds trivially there ($A_0=0$, valuation of $H$ $\ge1$), so extend the statement. "Weyl integration" (l. 682) deserves half a sentence: $|[\chi_\nu]f|\le C_\nu\sup_T|f|$.
- **Table 1 and §7:** (S′), (RT), (X), "$m=2$ Cousin concentration" and "Regge-complex degree-0 concentration" are undefined in the paper, or defined only later in §8.

## 3. The "Standard input 2.1" gap

**Is it standard?** As physics, yes. The $256\otimes r^9_n$ form of the massive light-cone GS spectrum is the statement that the light-cone Lorentz algebra closes in $D=10$, so massive levels carry SO(9) (in fact Spin(9)) representations. As a theorem about characters it needs either a proof or a precise reference. A referee would accept a proof sketch or a citation, but *not* the repository's computational check alone, since that check is finite.
- Note "SO(9)": $r^9_n$ contains spinors (the 16 at $n=3$), so it is a Spin(9) character. Use Spin throughout, or say "SO(9)" means Spin(9).

**It can be proved in about half a page.** The repository already contains the key identity: $(\mathrm I^+)$ in `bbms_lift/STATUS.md` §B5.

Proposed text, replacing l. 135–139:

> **Lemma 2.1.** Let $c=8_v+8_c$, $s=8_v+8_s$, $\Phi^\pm_R=\prod_{m\ge1}\det_R(1\pm q^mg)$, so $P=\Phi^+_s/\Phi^-_v$. Then
>
> $$(8_v+8_c)\Phi^+_s-(8_v+8_s)\Phi^+_c=(8_c-8_s)\Phi^-_v\qquad(\mathrm I^+).$$
>
> In theta form (nome $q^{1/2}$, $z_i=e^{2\pi iu_i}$, with $u'_k$ and $u''_k$ the pairings of $u$ with representatives of $8_s$ and $8_c$), this reads
>
> $$\prod_k\vartheta_2(\pi u'_k)+\prod_k\vartheta_1(\pi u_k)=\prod_k\vartheta_2(\pi u''_k),$$
>
> which is Riemann's quartic theta relation [ref] with its arguments permuted by the outer automorphism of $D_4$ that fixes $8_s$ and exchanges $8_v\leftrightarrow8_c$.
>
> **Corollary (Standard input).** For $n\ge1$, $r^9_n:=[q^n](P-1)/s$ is a virtual Spin(9) character, and $[q^n]cP=256\otimes r^9_n$.
>
> *Proof.*
> - $(\mathrm I^+)$ says $c(\Phi^+_s-\Phi^-_v)=s(\Phi^+_c-\Phi^-_v)$.
> - $R(\mathrm{Spin}_8)=\mathbb Z[8_v,28,8_s,8_c]$ is a polynomial ring, so a UFD.
> - $s$ and $c$ are non-associate linear polynomials in the generators, hence coprime primes. So $s$ divides each $q$-coefficient of $\Phi^+_s-\Phi^-_v$, and $(P-1)/s\in R(\mathrm{Spin}_8)[[q]]$ because $\Phi^-_v$ is a unit.
> - The same identity is equivalent to $\sigma(r)=r$, where $\sigma$ exchanges $8_s\leftrightarrow8_c$. So $r^9_n\in R(\mathrm{Spin}_8)^\sigma=\mathbb Z[T]^{W(B_4)}=R(\mathrm{Spin}_9)$.
> - Finally $cs=256$ on the torus.
>
> Remark: this is the character form of light-cone Lorentz covariance [physics ref]. Non-negativity of $r^9_n$ is not needed for Thm 4.1 (it is verified for $n\le70$, §6.3).

**What I verified.**
- $(\mathrm I^+)$ holds numerically at three random torus points, $q=0.3e^{0.4i}$, to $10^{-31}$, $10^{-27}$ and $10^{-17}$ (the last limited by truncation). A control with the prefactors swapped fails at $O(1)$.
- **The theta form above holds with the stated sign** (relative residual $3\cdot10^{-31}$, $5\cdot10^{-29}$, $10^{-14}$; the opposite sign fails at $O(1)$). The repo had not checked the theta form of $(\mathrm I^+)$; `bbms_lift/STATUS.md` l. 190 says so.
- The UFD and $R(G)=\mathbb Z[T]^W$ steps are textbook facts.

**What needs checking by the authors.**
- The precise classical statement and citation of Riemann's relation in this three-term form. Whittaker–Watson §21.22 and Mumford, *Tata Lectures on Theta I*, are where I would look; both need checking, neither is in the repository. Also confirm that the $D_4$ outer automorphism maps the repo's $(\mathrm I^-)$ form onto the form above.
- A physics citation for covariance. Green–Schwarz–Witten, vol. 1, ch. 5 (light-cone GS quantisation) needs checking and is not in the repository. `HFT2010` (in the repository) gives covariant generating functions, but whether it *proves* equality with the light-cone character needs checking.
- The GMSZ comparison (§6.3) is an independent computational confirmation of the input for $n\le70$; say so.

If the authors prefer not to add the lemma, the minimum is to state Thm 1.1 and Thm 4.1 as conditional on Input 2.1, give the citation, and state the finite verification (`so10_uplift/derive_r9.py` checks $x_4\to-x_4$ invariance and exact division).

## 4. Computational claims

- **Thm 6.1 ($n\le80$).** The method is well described. It evaluates Def. 3.2 directly and uses no §4 identity, which is good independence. The cross-checks (two builders, a pole versus residue singlet, dimension series, restriction to $n=60$) are adequate.
  - **Gap: exactness of the CRT.** "$|v|<2^{90}$ asserted" (l. 713) is a consistency check, not a proof. Exactness needs an *a priori* bound on the class multiplicities below half the modulus ($\approx2^{94}$).
  - Such a bound is easy: $0\le\mathrm{mult}_\lambda\mathcal S_k\le$ the corresponding weight multiplicity, which grows by about 1 bit per level (about $2^{58}$ at $n=60$, `positivity_scan/STATUS.md` §2). State it with the number.
- **Thm 6.2.** Same issue, more sharply.
  - For $137\le n\le160$ the per-$m$ terms reach $2^{92}$ (`data_run/STATUS.md` l. 237), so three primes (93 bits) give no a priori guarantee.
  - Agreement between the 4-prime and 3-prime reconstructions is evidence. It becomes a proof once an a priori bound such as $|E_n|\le\sum_m(\text{per-}m\text{ term})\approx2^{97}<M_4/2\approx2^{123}$ is computed (for instance in floating point with a margin) and stated.
  - The theorem also depends on the proved Cor. 5.4 and on Lemma 4.10. Say so: the tight series are not independent of §4–5, unlike Thm 6.1.
  - "agree … at every common level ($n\le70$)" (l. 731): the P80 records reach 80. Update this if the spinor was compared to 80, as the singlet was (l. 718).
- **GMSZ (§6.3):** precise. The level shift $n=L+1$ and the entry counts are stated.
- **Data availability (§6.5, App. B): not yet sufficient.**
  - The paper never gives the repository URL, nor an archived version (DOI or commit hash). Footnotes cite `commit 3347259` but no repository.
  - Large inputs are git-ignored and regenerated by scripts (S46: `data/large/…`; GMSZ decoded tables). Give the runtimes; for example $n=80$ takes 10 h.
  - Archive the frozen code plus the result files on Zenodo with a DOI. Table 2 is a good basis.

## 5. Presentation

- **Repository-internal language must go from the main text:** repo file paths in theorem headers (Prop. 2.4, Thms 4.1, 4.6, 4.13, 4.16, Props 5.1 and 5.5, Cor. 5.7); repo numbering in brackets ("Prop. 1", "Lemma 3", "Theorem 7.3", "Prop. 7.1", "Lemma 7.0"), which clashes with the paper's own numbers; phrases such as "Conjecture C of the repository" (l. 230), "this project's labels" (l. 75), "since 2026-11-27" (l. 794), "as corrected on 2026-12-04" (l. 825), "pre-registered", "V5", "doubled grade", "S4/S15/S17". Keep one provenance sentence and App. B.
- **Notation collisions** to fix:
  - $c_k$ means three things: l. 314, l. 428, l. 728.
  - $b$ means three things: $b(\lambda,\mu)$, $b_{k,s}$ and $b(m,k)$, the last two with swapped arguments.
  - Also overloaded: $\alpha_k$/$\alpha_s$; $s$ (character, $m-2k$); $u$ (fugacity, summation index in (Σ_Z), $\rho$-shifted weight); $T$, $T_k$, $T_K$; $e_k$ (valuation, elementary symmetric function, Euler class); $E$ (head, $E(t)$, exponent); $P$ (Fock space, $P_r$, $P_k(w;\mu)$, the parabolic $P$); $K$ (Koszul, $K_0$, exhaustion index); $Q$ (compact set, $Q^*$).
- **Title:** "uplift" means a non-negative lift (l. 81), but $A_n$ is only virtual for general $n$. Suggest "A closed-form virtual SO(10) lift of the cumulative type IIA massive spectrum: restriction at every level, positivity through level 80".
- **Abstract:** about 250 words. Cut the last sentence's catalogue, and drop "every reformulation found so far" from the abstract.
- **Bars' numbering:** the draft says Bars §III.2 / §III.3 (l. 71, 75); the project brief says III.B / III.C. Check against hep-th/9503228 and use Bars' own labels only.
- **Structure (31 pp.):** condense §8 (no-go catalogue, about 2.5 pp. of dense, partly internal results) to about half a page, with the full list in an appendix or a companion note. Define the terms of §7's Table 1, or cut it to the rows the paper defines. §9 is short and useful; move its III.C corollary (l. 854) into §1.2 as a stated corollary. Drop the table of contents; Obs. 6.3 (growth) could shrink to two sentences.
- **Remark 4.15 (l. 492):** before submission, check whether (Σ_Z) follows from Bailey's $_6\psi_6$ summation. Gasper–Rahman, *Basic Hypergeometric Series*, §5.3 needs checking; it is not in the repository. A referee will ask.
- **TODOs:** l. 139, 156, 170, 864, the acknowledgements (l. 870), and surname-only entries with journal data missing in `refs.bib`. Candidates, all needing checking and none in the repository: Kostant, Ann. Math. 74 (1961), for Lemma 2.2; Zhelobenko's monograph or Gelfand–Tsetlin (1950), for orthogonal branching; Huang–Pandžić, *Dirac Operators in Representation Theory* (2006).

## 6. Recommendation

**Required (must fix), in priority order:**
- **R1.** Close Standard input 2.1 with the $(\mathrm I^+)$ + UFD lemma of §3, with the classical citation. Otherwise make Thms 1.1 and 4.1 explicitly conditional. Write Spin(9).
- **R2.** Make the paper self-standing and archival: remove repository paths, repo numbering and dated history from theorem headers and the running text; give the repository URL plus an archived DOI or commit; complete or demote Prop. 2.4 (not needed for the main theorem).
- **R3.** Make "exact" rigorous in Thms 6.1 and 6.2 by stating a priori bounds below half the CRT modulus (§4). State that Thm 6.2 relies on Cor. 5.4 and Lemma 4.10.
- **R4.** Fix the notation collisions ($c_k$, $b$, $\alpha$, $u$, $s$, $T$, $e_k$) and undefined symbols ($E(l;l,\nu)$, $|b(m,k)|$, "position $j$", the Table 1 terms). State Cor. 4.11(i) for both projections, the $[s+1]_q$ factor in Cor. 5.4, and the $n=0$ case of Lemma 5.9.
- **R5.** Retitle (virtual lift). Turn the "Proposition [argument]" (l. 793) into a Remark. Use Bars' own section numbering.
- **R6.** Resolve all TODO citations and the bibliography data.

**Suggested (should):**
- condense §8 into an appendix;
- promote the III.C corollary;
- add the integrality remark for $q^{kN'}\mathcal S_k$;
- sharpen Thm 4.2 Step 6 and the wording of Lemma 4.8(ii);
- use the $|\varphi_{2p}|$ upper bound;
- note that the GMSZ comparison independently confirms Input 2.1;
- update Thm 6.2's comparison range;
- drop the table of contents.

**Could:**
- check Bailey $_6\psi_6$ and Macdonald-identity specialisations for Thm 4.13;
- give the light-cone origin remark (l. 232) a citation or cut it;
- shorten Obs. 6.3.

**Verdict: ready after minor revision.** The mathematics I checked is correct: all of §4 and §5, the assembly, the singlet line and Thm 4.13. The one real gap, Input 2.1, closes in about half a page using an identity already in the repository, verified here in theta form. The other required changes are editorial, plus one rigour point in the computations. None of them changes a proved statement. The editorial volume (R2, R4) is large enough that the authors should budget a full pass.
