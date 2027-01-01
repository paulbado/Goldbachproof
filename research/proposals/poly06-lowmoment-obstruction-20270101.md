# Mur II — composite-label angular excess survives complete low moments beyond BV

- PI Idriss Olivier Bado; polymath lane, 1 January 2027 06 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 head 44c574a76bddc2d7825f8e198d8eb5536a59c4a3; sprint head 2f44726d9c2d17707fbaec1595c52e6094a9047a; issue #1 through 8273108429, audit PR #176/#177. Mathematical parents: poly05 9c74146d06e41ec7f4410cc3340c6dc51cb36bed (all-composite near-HL interface), arith05 b115662d411bb4f7454e9f07df232f6850357ad0 (BV corner moments k<=10), angular05 44c574a76bddc2d7825f8e198d8eb5536a59c4a3.
- Status: **proved stronger abstract-interface obstruction**. Low-only moment equality means asymptotic equality uniformly on the constructed height sets, NOT exact finite equality and NOT a theorem for actual primes. No F, narrow saturation, row-marginal caps (e.g. high-singleton Gamma), high-order low-high mixed moments, exact coefficient-1 HL, or uniform pointwise prime estimate asserted. No paid calls, rerun, main/workflow edits, Lean unavailable.

## 1. Statement

Let P tend to infinity through primes, m=pi(P)-1, L=log P, T=log L, z=exp(T^(3/2)), H0=exp(T^5), X=P^(5/3), and t_p=log_P(p). Fix c=.071 and h from the table below. There are sets A=A_(P,N) at a fraction >=10^-8 of all even N in [X,2X], consisting of exactly m DISTINCT COMPOSITE integers in [P exp(-sqrt L),P], all rough to z, such that they satisfy the poly05 ordinary maximal log-BV, fixed weighted low simplex moments, and its two-sided affine tuple comparisons (for each fixed k and coefficient power B0, all primitive pairwise nonproportional systems with clipped integer start interval J>=H0; coefficients between lower^k and upper^k times standard HL prediction). They additionally satisfy the following substantially stronger complete LOW-ONLY reciprocal moments, beyond BV:

For a cutoff a<=a*=.071, put S_a(n)=sum_(p odd prime<=P^a) t_p 1_(p|n). Define M_0=1, M_k=sum_(j=1)^k binom(k-1,j-1) M_(k-j)/j. Then uniformly in the continuum of a in [0,.071] and all selected heights,

    m^-1 sum_(ell in A) S_a(N-ell)^k = a^k M_k + o(1),   1<=k<=11.     (1)

This includes products of small-prime indicators with total degree times .071 as high as .781 (not just <=.5). Likewise mixed S_(a_i) moments of total degree <=11, uniformly in cutoff vectors. For a* enlarged to .074 one may take total degree <=10, again beyond BV, and (1) then holds for all a<=.074. These are ordinary full reciprocal moments (with Bernoulli divisibility, not Poisson approximation); in particular they obey arith05's necessary moment intervals with no BV-corner penalty. They do NOT imply (and this construction does not impose) arith05's high conditional row caps or its transport lower bound on V_c.

Use W_h(A,N)=m^-1 sum_(ell in A) v(N-ell), v(n)=sum_D t_p t_r 1_(pr|n), D the original angular triangle strip: odd p<r<=sqrt P, p<=P^c, sqrt P<pr<=P^(.5+h). The following rows have exact asymptotic mean lower and strict selected-height excess (different A for different rows):

| h | alpha | lower | upper | mean lower | T* | W_h>R |
|---:|---:|---:|---:|---:|---:|---:|
| .0238 | .24 | .971 | 1.168 | .00141299553691 | .0014128 | .0014127 |
| .0238 | .32 | .962 | 1.224 | .00141513404922 | .00141505 | .00141495 |
| .02374 | .32 | .962 | 1.224 | .00141227994777 | .0014122 | .0014121 |

The first row exceeds angular05's target .001412 with <17% per-form upper inflation. The second exceeds its conditional necessary lower bound .0014147206974155. The third treats the tighter candidate cutoff from the sieve lane. All bounds are asymptotic; no effectiveness of onset.

## 2. General Fourier mean-square transfer lemma (new)

Write e(x)=exp(2 pi i x), H=#even N in [X,2X] ~P^(5/3)/2. Let (a_l) be any nonnegative deterministic weights, 1<=l<=P, sum a_l=m~P/L and sum a_l^2<=m. Suppose a real-valued kernel K(n) has the exact finite primitive-frequency expansion

    K(n)=C_1 + sum_(Dmin<=d<=Dmax, d odd squarefree) C_d/d * sum_(b mod d, gcd(b,d)=1)e(bn/d),     (2)

with |C_d|<=C_* uniformly in P,d. Assume Dmin>=exp(sqrt L), Dmax<=P^sigma, sigma<4/3. Then

    E_N |m^-1 sum_l a_l K(N-l) - C_1|^2
      << C_*^2 L^3 [Dmin^-2 + 1/P + 1/H + Dmax^2/(P H)] = o(1).       (3)

All kernels may depend on P; uniform under those displayed bounds.

Proof: restrict denominators to one dyad [D,2D) and set A(b/d)=sum a_l e(-bl/d). Primitive fractions are distinct and circular-separated by >=1/(4D^2). Since d is odd, doubling frequencies for N=2j is a permutation of primitive frequencies for each d and the same spacing applies. Montgomery–Vaughan Theorem 1 (1.4), dual version, gives dyad mean-square after division by m^2 at most

    (1+4D^2/H) C_*^2/(m^2 D^2) sum_(d~D,b*) |A(b/d)|^2.

The primal version bounds the summed square by (P+4D^2) sum a_l^2 <= (P+4D^2)m. Thus the dyad bound is at most C_*^2/m times (P/D^2+4+4P/H+16D^2/H). Sum over O(L) dyads by Cauchy–Schwarz (two log factors), and insert m~P/L. The final exponent uses P H ~P^(8/3), hence 2 sigma <8/3. This proves (3). No factorability or fixed residue needed; N averages only used to select independent fake models, not to claim prime-pointwise result.

## 3. Complete low-only moments and vanishing coupled mean (new)

Set Z_p(n)=1_(p|n)-1/p = p^-1 sum_(b mod p, b!=0) e(bn/p). For distinct primes forming d, product_(p|d) Z_p(n)=d^-1 sum_(b mod d,b*) e(bn/d) exactly by CRT. (Use Chinese remainder inverse coefficients, which are units.) Choose angular D' subset D with p>=P^.001 and define g(n)=sum_(pr in D') t_p t_r Z_p(n) Z_r(n).

For any fixed k, consider Q(n)=product_(j=1)^k S_j(n) where S_j(n)=sum_{p odd, exp(sqrt L)<=p<=P^a*} u_j(p) 1_(p|n), |u_j(p)|<=t_p. The weights may depend on P; include cutoffs u_j=t_p 1_(p<=P^a_j). 

Claim: both Q and gQ have expansions (2), C_* bounded solely in k, with Dmax=P^(ka*) and P^(.5+h+ka*) respectively. Nontrivial denominators >=exp(sqrt L) for large P in either. The constant coefficient of Q equals its exact reciprocal expectation under independent Bernoulli variables J_p with mean 1/p, and the constant coefficient of gQ is exactly ZERO. This is true even when ka*>.5.

Detailed coefficient audit: expand Q into ordered prime tuples, grouping equality of primes into at most Bell(k) partitions; each ordered block carries product of its u_j coefficients bounded by t_p since t_p<=1. Replace each distinct J_p=1_(p|n) by 1/p+Z_p. For a fixed active set of primes d, assign its primes to some of the at most k blocks, at most sum of finitely many permutations depending only on k. All inactive blocks incur factor 1/p and contribute at most sum_(p<=P^a*) t_p/p <=1 for sufficiently large P by Mertens (we may drop distinctness to upper bound). All active coefficients are <=1. This gives uniform C_d=O_k(1) and the first denominator bound. Criterion is cardinality/common denominator, not absolute convergence over all d. For gQ add two blocks p,r. Always r>P^(.5-c)>P^a* and thus cannot occur in Q. The factor Z_r is permanently active. If p overlaps one Q block, use exact identity Z_p J_p=(1-1/p)J_p; this changes neither the active/inactive accounting nor uniform bound. If p does not overlap, Z_p stays active. Any inactive merged p block again contributes 1/p and at most t_p. Assignments still finite depending on k. A factor r is determined by d, unique because high and low ranges disjoint. All primitive d obey the second bound, and Z_r never contributes a constant. Hence no d=1 in gQ. Independent Bernoulli expectation gives the same constant in Q as the complete-period CRT mean because distinct indicators independent in a full period. This proves the claim.

With a*=.071 and k<=11, largest sigma = .5238+11*.071=1.3048 <4/3 (strict slack .0285333). With a*=.074 and k<=10, sigma<=1.2638 <4/3. The two dyadic sieves now prove, outside o(1) fraction of even heights, simultaneous for any fixed finite family of such tests Q,

    m^-1 sum_l a_l Q(N-l) = E^* Q + o(1),
    m^-1 sum_l a_l g(N-l) Q(N-l) = o(1).                         (4)

Use Chebyshev with a slowly decreasing tolerance and finite union bound. Here E^* denotes the full Bernoulli expectation. Thus the *tilt* also preserves the complete moments, not merely the original base. This extends the high-modulus moments beyond the BV simplex by averaging over the larger height interval, without an unsupported BV extrapolation.

For omitted primes p<exp(sqrt L) the positive sum R_0(n)=sum t_p 1_(p|n) has E_N [m^-1 sum_l a_l R_0(N-l)] <=sum t_p/p + H^-1 sum t_p = O(L^-1/2)+o(1). This uses odd moduli and consecutive even heights. Markov gives contribution o(1) outside o(1) fraction of heights. All actual positive n=N-l obey total distinct-prime log sum <= log_P(2P^(5/3))<=1.6687 eventually. Consequently insertion/removal of those primes from Q costs at most k*1.6687^(k-1)R_0 on each actual row (for signed weights, use telescoping products). Under E^* the same omission costs o(1): expand by partitions, force one inactive prime p<exp(sqrt L), sum its weighted reciprocal mass O(L^-1/2), other at most k-1 distinct reciprocal sums O(1). Multiplication by g on actual rows costs bounded factor, as in poly05. So (4) holds INCLUDING all small primes.

For u_j=t_p 1_(p<=P^a), full reciprocal E^*Q -> a^k M_k by grouping ordered coordinates into set partitions with blocks of sizes r_i. Each block contributes sum_(p<=P^a) t_p^r_i/p -> a^r_i/r_i by weighted Mertens/Stieltjes integrals. Distinctness excludes o(1) because max_p t_p/p->0 and total reciprocal mass bounded. Grouping the block containing the first index yields precisely the displayed recurrence M_k. For distinct a_j in a mixed product, replace a by min_{j in block} a_j in each block term. This limit is continuous in the cutoff vector and nondecreasing in each coordinate. Uniform continuum of cutoffs follows by grid bracketing nonnegative S_a: for any fixed mesh finite many endpoint tests (4), with deterministic moment limit uniformly continuous on compact cube. Let the mesh decrease slowly along P with total discarded fraction o(1), and errors tend to zero. Same A_(P,N) chosen below; no union bound over all real cutoffs is needed.

## 4. Stitching to the exact-cardinality composite model

Use poly05 sections 2,3 with the same z,H0,u=P exp(-sqrt L), Z_C composite rough labels in [u,P], V=prod_(p<z)(1-1/p). Base a_l=κ/(V log l-1) on Z_C, zero otherwise, κ chosen sum a_l=m; eventually κ~1, a_l<1 and sum a_l²<=m. The base has full maximal reduced-residue log-BV via genuine prime subtraction with exact density cancellation, and its composite tuple support lemma holds independently of g,h,alpha. We reuse those proofs with no extension of their hypotheses.

Set f_N(l)=1+alpha g(N-l), M_N=sum a_l f_N(l), ξ_l=m a_l f_N(l)/M_N, probabilities summing to m exactly. Existing poly05 algebra gives fmin=1-alpha*c*1.6687+o(1) and fmax=1+alpha*(1.6687²/4+mu)+o(1), mu=ch-h²/2; these are strictly inside table bounds. Its ordinary log-BV perturbation, based on dyadic two large sieves and maximal-prefix decomposition, applies to this new compact triangle just as before; in particular the discarded fraction o(1) for each fixed precision list. The argument needs only positive fixed h<c, disjoint high and low ranges, denominator <=P^(.5+h), and 1+2h<5/3. All hold here. The mean of m^-1 sum a_l f_N(l) v(N-l) is at least mu+alpha(I-.001^3/6)+o(1), where

    I=integral_0^h integral_x^c s(.5+x-s) ds dx
      =h(6c²+6c²h-8c³-2h²-h³)/24.

Indeed unmatched primitive pairs have complete covariance zero, matching sees w_pr²(1-1/p)(1-1/r)/(pr). Height averaging error from at most O(P^(1+2h)) pairs is o(1), and omitted p<P^.001 angular weighted area costs at most .001³/6. This is exactly poly05's calculation, now evaluated for the new h. Normalization M_N/m=1+o(1) outside o(1) heights follows from (4) with Q=1, and boundedness f_N above/below gives o(1) change in mean. From (4), on simultaneously good heights and for all imposed low tests,

    m^-1 sum_l ξ_l Q(N-l) = (sum_l a_l Q + alpha sum_l a_l gQ)/M_N = E^*Q+o(1).

Because v<=1.6687²/4<.7, the three gaps from mean lower to T* are all >7.9e-8, so each selected population W^ξ>T* has asymptotic fraction >=(7.9e-8)/.7>1.1e-7 before removal of exceptional o(1) events. Remove the o(1) union (BV, moments, normalization) and keep at least 10^-8 of all heights for large P.

Apply poly05 nested Bernoulli rounding: A^-={U_l<=(1-η)ξ_l}, A^+={U_l<=(1+η)ξ_l}, η=ceil(sqrt(P)L²)/m=o(1) so with high probability |A^-|<=m<=|A^+|, diameter O(sqrt P L²). All selected labels composite rough. The poly05 high-probability prefix/BV and near-HL tuple comparisons hold with the new strict f bounds; same proof. In addition for each low moment Q, |Q(N-l)|<=1.6687^k on actual rows, so Hoeffding weighted sums on A^± have O_k(sqrt(P L)) deviations with polynomially small failure, and diameter repair O_k(sqrt P L²) is o(m). The gap T*-R strict survives angular rounding. Hence exact size m set A chosen between A^- and A^+ satisfies all new and old tests on the same N. Keep any fixed finite list of tests first and then slow diagonal over the precision lists, tuple sizes, coefficient powers, and moment grid meshes. This gives one sequence per table row, not a separate model per moment. No extrapolation of genuine prime BV past its domain.

## 5. Sources, novelty, first lock

- Montgomery–Vaughan, The large sieve, Mathematika 20 (1973) 119–134, DOI 10.1112/S0025579300004708. [Primary PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), printed p119 Theorem 1 (1.4) and p122 Lemma 1 (self-duality), reopened this cycle. New ingredient is a two-scale extension for primitive denominators as large as P^(4/3−epsilon) averaged over P^(5/3) heights after smoothing by label length P, not merely the original denominator .5238.
- Vaughan, [Chapter 1, Theorem 19](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf#page=109), weighted reciprocal Mertens estimate, primary author notes reopened; yields block moments by integration by parts. BV max-residue/max-prefix source [Vaughan BV notes](https://personal.science.psu.edu/rcv4/Bombieri.pdf), Theorem 1 pp1,3 as already checked in poly05: only for true-prime subtraction and ordinary cutoff, not for (3)–(4).
- [Hughes arXiv:2612.15815](https://arxiv.org/pdf/2612.15815), Theorem 12 p5 and Remark 44 pp43–44, primary PDF reopened. Theorem fixed nonzero shift ν and positive product direction ah−ν, with constants depending on ν and a restricted subpolynomial multiband set A_T; no uniform moving-N reflection or general p~P^.05 multiplier. Remark 44 expressly cautions on shift uniformity. It is not used. The present independent obstruction does not transfer or refute Hughes.
- Distinct from poly05, now controls the COMPLETE low prime moments across all cutoffs and products through degree 11 (.071) or 10 (.074), including >.5 total log where previous model controlled only simplex moments. In particular merely improving arith05's BV-corner errors to zero in each complete low moment cannot by itself prove uniform angular exclusion, even with near-main approximate affine-tuple and BV interfaces. A genuinely coupled high-low condition (or row-saturation geometry, neither tested here) or actual prime-specific signed dispersion is needed.
- Companion exact rational checker verifies table margins, denominator exponents, CRT finite centered expansion and vanishing gQ constants; not an experimental proof of asymptotic moment/tuple laws. Lean/lake absent. First unsupported estimate remains actual-prime pointwise W_(.071,.0238)<=.001412 (or new tighter cutoff after audit), or a contradiction from genuine saturation jointly with new arithmetic constraints. No closure of Mur II, F, Ω, Goldbach.
