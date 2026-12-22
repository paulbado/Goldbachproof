# Wall II — cross-active-prime pairs at each previous-rank progression

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado.
- **Date:** 2026-12-22.
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a.
- **Task ID:** issue #1 / FA-D / cross-active-prime pair dispersion.
- **Status:** new quantitative obstruction, proof supplied for independent review. No exclusion of an individual bad height.
- **Assumptions:** PNT, Mertens and Bombieri–Vinogradov in prime-counting form (e.g. [Dey–Savalia, p. 1, (1.1)](https://arxiv.org/pdf/2301.12669#page=1), modulus 1 and partial summation for PNT/Mertens). Bonferroni, finite additive orthogonality, Cauchy–Schwarz. The large sieve inequality needed below is derived in Section 2.
- **Dependencies:** [WilliamsonMurII.lean](../../Goldbach/WilliamsonMurII.lean) for exact private-power predicate and previous-rank condition. [PR #43](https://github.com/paulbado/Goldbachproof/pull/43) for the earlier comparison of ordinary with deficient incidences; the needed proof is reproduced below. [Issue #1](https://github.com/paulbado/Goldbachproof/issues/1), comments dated 10:53:46 and 10:58:38 UTC on 2026-12-22, for the active-factor extraction and motivation. No BadFamily, GRH, independence assumptions, API analytic estimates, or uniform prime-counting estimate at the product moduli is used.

## Statement

Let P tend to infinity through primes, p denote its preceding prime, X=ceil(P^(5/3)), L=log P, and I the set of odd primes at most P, M=|I|. Put
\[
\theta=.7498,\quad \beta=.76,\quad \delta=1/200000,\quad
Y=P^\theta,\quad Z=P^\beta,\quad B=(Y,Z].
\]
All sums over q in B are restricted to primes. For every residue j mod p let
\[
J_j=\{N\in[X,2X]:N\equiv j\bmod p,\ N\ \text{even}\}.
\]
In particular j can be any previous witness, including zero. In every J_j, T=|J_j|~P^(2/3)/2 uniformly.

Use exactly the selector of the 10:58:38 issue comment: choose the smallest prime s not dividing N in (P^a,P^(.012)] dividing N−ell, if there is one. Here a=3/5000000. Retain only rows with selected s at most P^b, where b=3/2000=.0015, and rows deficient in the exact sense of the Lean predicate. For each q in B let h(q) count these retained rows with q|N−ell, setting it to zero if fewer than P^delta such rows occur. Partition the remaining rows by their selected s. Define:
- M_act(N)=sum_q h(q) log q.
- C_act(N)=number of unordered pairs of distinct remaining rows incident to the same q, with **different** selected s.
- C_gap(N)=number of these pairs for which one selected s is at most P^(2a) and the other exceeds P^(3a).

Put A=P^(2−theta)/(theta L^3). Outside a set of at most O(P^(.64)L^6) heights in **each** J_j, uniformly in j and at all sufficiently large P, we have
\[
\boxed{M_{\rm act}(N)\ge .01019P,\qquad
 C_{\rm act}(N)\ge .9992\frac A2,\qquad
 C_{\rm gap}(N)\ge .3329\frac A2.} \tag{1}
\]
The same exceptional set works for all three conclusions. The total unordered deficient pair count in B before the active-factor restriction is asymptotic to A/2 on these heights. In C_gap the ratio of the two active primes exceeds P^a. A row pair can be counted for at most one q, since the product of two distinct q>sqrt(P) exceeds the allowed row difference. Moreover **every touched row already satisfies the composite, P-smooth part of BadFamily individually**: write N−ell=q m, with q<=P and 1<m<=2X/Y<P for large P since theta>2/3. This is also true after either active-factor extraction. The unresolved constraint is smoothness simultaneously on all other rows.

Thus the actual prime rows, with the exact selected active factors, private-power deficiency, multiplicity cutoff and previous-rank restrictions, already give mixed pairs of order P^(1.2502)/L^3 on almost every height of each witness progression. The extra restrictions still permit a pair scale larger than the FA-D lower target P^(1+delta)/L by a factor of order P^(.250195)/L^2. This is an obstruction to deriving a power saving from these restrictions alone. It does not assert a single BadFamily height exists.

## Proof or derivation

### 1. Projection removing the repeated small denominators

For an integer m>=1 put n_N(m)=#{ell in I: ell≡N mod m}. Set R=40 and H=P^(Rb)=P^(.06). For odd d<=H and q in B,
\[
D_N(q,d)=n_N(qd)-n_N(d)/q.
\]
Since p~P, d<q<p and (2p,qd)=1 (for (q,d)=1), and T<Y, the progression J_j occupies distinct residue classes modulo qd. This includes d=1.

Write f(t)=sum_{ell in I} e(ell t), with e(t)=exp(2pi it). Exact additive orthogonality gives
\[
\sum_{N\in J_j}|D_N(q,d)|^2
 \le \frac1{qd}\sum_{\substack{0\le h<qd\\ q\nmid h}} |f(h/(qd))|^2. \tag{2}
\]
Indeed the Fourier terms with q|h equal the expansion of n_N(d)/q. The inequality simply enlarges to all residues modulo qd. In particular the reduced denominator of every retained frequency is q e for e|d. This projection is needed: small denominators from many q would otherwise be repeated with large multiplicity.

Summing the right side over d<=H, for a fixed q and a reduced denominator q e, the coefficient of any primitive fraction of that denominator is at most
\[
\sum_{\substack{d\le H\\e\mid d}}\frac1{qd}\le\frac{1+\log H}{qe}.
\]
Different q's cannot give the same reduced denominator, since e<=H<Y. Consequently, allowing all reduced denominators in [Y,ZH],
\[
\sum_{N\in J_j}\sum_{q\in B}\sum_{\substack{d\le H\\2\nmid d}}|D_N(q,d)|^2
 \le (1+\log H)\sum_{Y\le v\le ZH}\frac1v\sum_{(c,v)=1\bmod v}|f(c/v)|^2. \tag{3}
\]

### 2. Large sieve and a single exceptional set

For denominators V<=v<2V, the reduced fractions are spaced circularly by at least 1/(4V^2). Choose disjoint arcs of that length centered on them. For g=|f|^2, its value at the center of each arc is at most its average there plus the integral of |g'| on that arc. Parseval for f gives integral g=M and integral |g'|<=2||f||_2||f'||_2<=4pi PM. Summing proves
\[
\sum_{V\le v<2V}\sum_{(c,v)=1\bmod v}|f(c/v)|^2
\le (4V^2+4\pi P)M.
\]
Divide by V and sum geometrically. Equation (3) is at most O(M (ZH+P/Y)(1+log H)). Here ZH dominates P/Y. Define
\[
E_N(q)=\sum_{\substack{d\le H\\2\nmid d}}|D_N(q,d)|.
\]
Cauchy at each q and M=O(P/L) give
\[
\sum_{N\in J_j}\sum_{q\in B} E_N(q)^2\ll P Z H^2. \tag{4}
\]
This bound is uniform in j. Discard heights where sum_q E_N(q)^2>P^(2−beta)/L^6. Their count is
\[
O(P^{2\beta+2Rb-1}L^6)=O(P^{.64}L^6)=o(T). \tag{5}
\]
At all remaining heights, v_q=M/q and the error vector satisfy
\[
\|v\|_2^2\sim A,\quad \|E_N\|_2^2=o(A),\qquad
\sum_{q\in B} E_N(q)\log q=o(P).
\]
The first assertion follows by partial summation of PNT, giving sum_{Y<q<=Z} q^(-2)~1/(Y log Y), as beta>theta. The second follows since beta>theta. For the third use Cauchy and sum_{q<=Z} (log q)^2<=Z L^2. Also sum_{q in B} v_q log q~(beta−theta)P. The same good set bounds every small-factor restriction below. No average over the active prime selector is necessary.

### 3. Two-sided Bonferroni on the projected center

For c in {2a,3a,b}, let S_c(N) be the primes in (P^a,P^c] not dividing N. Let U_c(q) count incident rows avoiding all S_c(N). With squarefree d composed of S_c(N), the avoidance indicator is trapped by the truncated sums of mu(d) over at most 39 (lower) and 40 (upper) factors. This is the finite binomial identity sum_{r=0}^k (-1)^r binom(m,r)=(-1)^k binom(m−1,k) for m>0 (and value 1 when m=0); if k>=m the sum is zero. Both truncations only use odd d<=H, including 1.

Replace n_N(qd) by n_N(d)/q inside each signed sum. The absolute error is <=E_N(q). All such d are coprime to N. BV, summed over d<=H and using (1.1) with any fixed large logarithmic saving, makes the error from replacing n_N(d) by li(P)/phi(d) at most O(P/L^10) before division by q. The exclusion of the row prime 2 costs at most H=o(P/L^10) likewise.

Mertens by partial summation gives, uniformly in N,
\[
H_c:=\sum_{s\in S_c(N)}1/(s-1)=\log(c/a)+o(1),\quad
\prod_{s\in S_c(N)}(1-1/(s-1))=a/c+o(1).
\]
Indeed removing divisors of N costs O(L/(P^a log(P^a)))=o(1), and sum_{s>P^a}(s-1)^(-2)=o(1). Since c/a<=2500<exp(8), H_c<8 eventually. The absolute omitted elementary symmetric sums after the truncation of order k are bounded by
\[
\sum_{r>k}H_c^r/r!\le\frac{8^{k+1}}{(k+1)!}\frac1{1-8/(k+2)}<3\cdot10^{-12}
\quad(k=39,40).
\]
The two comparisons are certified with exact rational arithmetic. With tau=10^(-10), the o(1) errors absorbed for sufficiently large P, and using M~li(P), we obtain
\[
 (a/c-\tau)v_q-E_N(q)\le U_c(q)\le (a/c+\tau)v_q+E_N(q) . \tag{6}
\]
Thus the three nested avoidance counts have approximately known centers in every q fiber in aggregate squared error. BV has only been used for d<=P^.06, not qd.

### 4. Exact deficiency and the multiplicity cutoff

Before any deficiency deletion, the number W(q) with selected s<=P^b is n_N(q)−U_b(q). The number W_A(q) with selected s<=P^(2a) is n_N(q)−U_(2a)(q), and W_B(q) with P^(3a)<s<=P^b is U_(3a)(q)−U_b(q). These identities use the exact smallest-factor rule with omission of divisors of N. Both active classes are contained in W(q); they are disjoint and separated by at least P^a in ratio.

Let F(q) be the number of rows lost when W(q) is restricted to deficient rows and then groups below the multiplicity cutoff P^delta are cleared. We have
\[
\sum_q F(q)\le 2\pi(\max(Z,2X/Y))+P^\delta\pi(Z). \tag{7}
\]
Every touched row N−ell=q m has m<=2X/Y, so any private prime power is based on a prime <=max(Z,2X/Y). At most one row can own a private power of a given base, because its powers are nested. Choose one such base per nondeficient row. Each row is incident to at most two q in B (Y^3>2X), proving the first term. The second is the cutoff loss. As in PR #43, n_N(q)<=1+P/Y by spacing. Therefore
\[
\sum_q F(q)\log q=o(P),\qquad
\|F\|_2^2\le(1+P/Y)\sum_q F(q)=o(A).
\]
For the latter, the leading exponent is 1−theta+max(beta,5/3−theta,beta+delta)=8/3−2theta, smaller than 2−theta since theta>2/3. All estimates are uniform in N.

Write h,h_A,h_B for retained counts. For every q on a good height (6) and n_N(q) within E_N(q) of v_q give
\[
\begin{aligned}
 h(q)&\ge (1-1/2500-\tau)v_q-2E_N(q)-F(q),\\
 h_A(q)&\ge(1/2-\tau)v_q-2E_N(q)-F(q),\\
 h_B(q)&\ge(1/3-1/2500-2\tau)v_q-2E_N(q)-F(q).
\end{aligned} \tag{8}
\]
Each error vector has squared norm o(A) on the good heights. The first inequality yields
\[
M_{\rm act}(N)/P\ge (1-1/2500-\tau)(\beta-\theta)-o(1)>.01019.
\]
No conditional lower bound on FA-D deficient mass is needed for this almost-everywhere assertion. Each counted row is individually composite and P-smooth as noted in the statement.

### 5. Cross-factor pairs, including a polynomial gap

For nonnegative numbers x,y,v,e,f,a_0,b_0 with x>=a_0 v−e, y>=b_0 v−f, the inequality
\[
xy\ge a_0 b_0 v^2-b_0 ve-a_0 vf \tag{9}
\]
follows by multiplying when both lower bounds are positive; if one is nonpositive the right side is nonpositive. The product ef can be discarded in the positive case. Apply (9) to (8) and sum, using Cauchy. The diagonal term sum_q h(q) is at most 2M, which is o(A). It follows that
\[
\sum_q\binom{h(q)}2\ge ((1-1/2500-\tau)^2-o(1))A/2.
\]
The total untrimmed deficient pair count is ~A/2: use d=1 in (4) to compare n_N(q) with v_q, and (7) without the active restriction to compare the ordinary and deficient vectors. The linear term is again O(M). This also bounds the active pair count from above.

To subtract same-selected-factor pairs, let m(q,s) count the remaining rows with the same selected factor s. Distinct such odd prime rows differ by a nonzero multiple of 2qs (q>s>2), so m(q,s)−1<=P/(2qs). Thus at every height
\[
\sum_{q,s}\binom{m(q,s)}2
 \le \frac{P}{4Y P^a}\sum_q h(q)
 \le \frac{PM}{2Y P^a}=o(A). \tag{10}
\]
This last relation follows from the factor P^(-a)L^2 tending to zero. The power a is tiny; no effective numerical cutoff is claimed.

Using (9) with h_A,h_B gives
\[
\sum_q h_A(q)h_B(q)
\ge [(1/2-\tau)(1/3-1/2500-2\tau)-o(1)] A.
\]
All these pairs have distinct selected factors and even a polynomial gap. There is no pair-counting overlap between two q because their product exceeds P. The exact rational inequalities
\[
 (1-1/2500-\tau)^2>.9992,\qquad
 2(1/2-\tau)(1/3-1/2500-2\tau)>.3329
\]
complete (1). The slack absorbs the uniform little-oh terms.

### 6. Uniform family of blocks away from the endpoint K=2

The same projection gives an obstruction in every fixed complementary block, not only at the lower boundary. Fix epsilon in (0,1/3). For a real block exponent k in [5/3,2−epsilon] let gamma=2−k and X=ceil(P^k). Keep the same progression definition, with T~P^(k−1)/2. Use the **block-dependent** choices
\[
\theta=1-3\gamma/4,\quad \beta=1-11\gamma/16,\quad
b=\gamma/640,\quad a=b/2500,\quad \delta=\gamma/1000,\quad R=40.
\]
Select the smallest prime in (P^a,P^b] not dividing N as before. This is a different band from the fixed selector used in (1). The proof applies with all constants and o(1) errors uniform in k in the specified compact range. In fact
\[
\theta-(k-1)=\gamma/4,\qquad
\beta-\theta=\gamma/16,\qquad
\beta+Rb=1-5\gamma/8< k/2,
\]
so T<Y, H<Y and the denominator argument still holds. Also 3theta>k and k−theta=1−gamma/4<1. Thus every touched row is individually P-smooth and composite, and (7) still gives squared error o(A) since both k−theta and beta+delta are bounded below 1 by a fixed gap. In (4) one obtains the same power P Z H^2, and (5) now gives at most
\[
O_\epsilon(P^{1-5\gamma/4}L^6)\quad\text{exceptions per progression,}
\]
a relative bound O_epsilon(P^(−gamma/4)L^6). The box boundaries 2X instead of X cause only fixed factors in (7). Mertens and BV are uniform since a>=epsilon/1600000 and Rb<=1/48.

The rational mass inequality in Section 4 gives M_act(N)>=.9995 (gamma/16) P for all sufficiently large P, uniformly in k. The two pair bounds in (1) remain unchanged in their relative constants with A=P^(1+3gamma/4)/(theta L^3). The pair-scale exponent exceeds the cutoff-based scale exponent 1+delta by .749gamma, uniformly positive for fixed epsilon. Thus the obstruction to any purely local saving persists on every such block. At gamma tending to zero with P no uniform assertion is proved; the lower exponent a degenerates and the proof of negligible same-factor pairs would require reexamination.

## First unsupported estimate / gaps

The proof makes no claim about the exception set in (5) beyond its size. Even though its relative size in each J_j is O(P^(-2/75) L^6), all BadFamily heights may lie in it. Nothing in the proof guarantees these typical heights are bad. Nor does (10) apply to distinct factors. To turn active-factor extraction into an actual contradiction one needs a restriction from BadFamily or first-failure that changes the cross-factor count at an individual admissible N. The product-modulus projection establishes an average estimate only.

The first unresolved target is thus a pointwise upper bound for the cross-factor pairs on BadFamily, below the lower scale forced by FA-D. This cannot follow from the active selector, deficiency, previous-rank condition, distinct or separated selected factors, or even the composite and P-smooth condition on the two incident rows alone, in view of (1).

## Quantitative gain (or quantified obstruction)

- Same exceptional set in every previous-rank progression: O(P^.64 L^6), against T~P^(2/3)/2. This is smaller by P^(2/75) up to logarithms.
- Retained mass at least .01019P, far above .0003P.
- At least .9992 times the full asymptotic pair scale with distinct active factors, and at least .3329 times that scale with polynomially separated active factors. These counts have the same exponent 1.2502 as PR #43.
- The active band cutoff b=.0015 is smaller than the selector's original .012. Every selected factor in the smaller band is unchanged under the original selector. The new result does not estimate all of the remaining fibers above .0015.
- [Companion Python test](chatgpt-2026-12-22-cross-active-pairs.py) uses exact finite identities for (2), the denominator weights, truncated inclusion-exclusion, private-power ownership, spacing, and rational constants. The run passed 3,125 rational inequalities, 114 finite projections (exact residue energies compared with DFT), 12,180 rational denominator weight checks, 140 toy rank heights (71 retained pairs, 58 distinct-factor pairs, 26 separated pairs), and 1,974 automatic smoothness checks. The block-dependent parameters of Section 6 are tested on a rational grid. Toy intervals are used for the very small exponents because P^a is near 1 at computationally accessible P. This does not certify the asymptotics.
- [Lean file](../../Goldbach/WilliamsonActiveCross.lean) isolates the finite product inequality and the rational threshold certificates. Analytic distribution is not formalized.

## Next action

Seek a genuinely pointwise BadFamily constraint for mixed active factors involving the rows *outside* the two touched rows. Their two cofactors are already less than P, and hence smoothness of those cofactors cannot distinguish the counts above from hypothetical bad heights. One concrete target is a correlation between the selected repeated-q groups and the absence of any prime factor above P in the complementary set of rows. The projected second moment alone gives no such estimate. No change to the claimed status of Lemma Ω, Wall II or binary Goldbach.

