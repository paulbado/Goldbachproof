# Mur II — a prime-supported positive reweighting that preserves ordinary BV but produces the needed small-angular excess

- Lane: ChatGPT analytic/sieve, PI Idriss Olivier Bado, 2027-01-01 03 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 source head d19045afcae8ac01bc94e6609e0fd81aca15230a; small-angular target 285d4ce038e39834f51e09e18aac88fecb33503f; angular identity and preceding c=.057 result arith26. Issue #1 through 8268868213, PR #174/#175 unchanged from preceding cycle. No dependence on Proposition F or its saturation assumptions in the obstruction below.
- Status: **proved abstract-interface obstruction, with an actual prime-supported but nonconstant positive weight**. It is NOT a counterexample for unweighted prime counts, not a construction satisfying full F/narrow saturation, and makes no claim about Mur II/Goldbach closure. Ordinary BV including its maximal-prefix version, normalized positive mass and prime support, are insufficient in the weighted class for a uniform upper bound on this angular test. A proof must use unweightedness or some additional structural input (e.g. large-modulus dispersion). All asymptotics in this note are as prime P→∞; existence of a finite effective threshold not claimed. No paid calls/reruns, no main/workflow edits. 
- Primary inputs: H. L. Montgomery and R. C. Vaughan, [The large sieve, Mathematika 20 (1973), 119–134](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Theorem 1, (1.1)–(1.4), p.119, and its Hilbert-space dual. R. C. Vaughan [The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), Theorem 1 and (1)–(4), plus weighted Mertens via PNT. J. Maynard [Primes in arithmetic progressions to large moduli III, arXiv:2006.08250v1](https://arxiv.org/pdf/2006.08250), Theorems 1.1–1.3, pp.3–4 reopened for the coverage audit in §5 only. 

## 1. Claim

Let c=53/1000, P prime, t_p=log(p)/log(P), m=pi(P)-1, and let D consist of d=pr with p,r odd primes, p≤P^c, p<r≤sqrt(P), pr>sqrt(P). Put w_d=t_p*t_r and define the row angular weight

    v(n)=sum_{d in D} w_d 1_{d|n} .

The actual statistic in 285d4ce is V_c(P,N)=m^{-1} sum over odd prime ell≤P of v(N−ell). Its unconditional ordinary mean is c²/2=.0014045; the conditional narrow-saturation lower is >.00146816 and in particular eventually >.00145. A uniform upper ≤.00145 would exclude that branch under its own dependencies.

We prove the following obstruction to a BV-only proof. There is a sequence of P→∞, even N in [P^(5/3),2P^(5/3)] (thus K=log_P N eventually ≤1.6687), and positive weights h_N(ell) on the actual odd primes ell≤P, such that

1. Sum h_N=m exactly and 1/4≤h_N(ell)≤7 for every label.
2. For each A>0 there is B_A>0 fixed independently of P/N, so along the sequence
       
       sum_{q≤sqrt(P)/log(P)^B_A} max_{(a,q)=1} sup_{y≤P}
       | sum_{ell≤y odd prime,ell≡a(q)} h_N(ell)
         − [pi(y)−1_{y≥2}]/phi(q) | <<_A P/log(P)^A .
       
   In particular the weighted model has the ordinary maximal-residue BV property with the same main term, not merely marginal limits, at all fixed powers of log.
3. Nevertheless the weighted analogue exceeds the proposed bound by a fixed amount:
       
       m^{-1} sum_{ell≤P odd prime} h_N(ell) v(N−ell) > .00155 .
       
For every finite list of exponents A, all fixed sufficiently large prime P admit such weights at at least 5e−5 of the even heights in the block. (The weight depends on N.) This is a quantitative counter-obstruction in the class stated. In particular it does not replace the prime indicator itself; one cannot deduce an actual unweighted V excess from this result.

## 2. Centered interaction and its exact gain

Define

    g(n)=sum_{pr in D} w_{pr}(1_{p|n}−1/p)(1_{r|n}−1/r),
    f_N(ell)=1+8g(N−ell),    M_N=sum_{ell odd prime≤P} f_N(ell).

Let mu_P=sum_{d in D} w_d/d and

    sigma_P²=sum_{pr in D} w_pr² (1/p−1/p²)(1/r−1/r²).

The support splits into a small endpoint p≤P^c and a large endpoint r>P^(.5−c)>P^c. By expansion g=v−B_1−B_2+mu_P where B_1 uses the indicators for small p times the complementary reciprocal weighted r sum, and B_2 is symmetric. Each reciprocal inner sum is at most c+o(1), uniformly in the fixed endpoint by weighted Mertens on subintervals of [0,.5] (weak convergence to a continuous distribution gives uniform cumulative convergence). Since the sets of small and large primes are disjoint, for n=N−ell>0 the sum of their distinct log_P factors is ≤log_P n≤K. Hence

    −(c+o(1))K ≤ g(n) ≤ v(n)+mu_P,
    0≤v(n)≤K²/4,

the final inequality because the small and large factor-log sums have total ≤K and v is bounded by their product. With K≤1.6687, cK≤.0884411, mu_P→.0014045, the bounds .28≤f_N≤6.6 hold uniformly eventually. Thus M_N>0 and h_N=m f_N/M_N is well-defined.

Write E_H for uniform average over even N in [P^(5/3),2P^(5/3)]; its block contains H~P^(5/3)/2 consecutive even integers. The condition d|N−ell for each odd d occurs with frequency 1/d+O(1/H), absolute error ≤1/H. More generally products of finitely many prime indicator functions can be treated by CRT in the same way (LCM of the primes, all odd). The exact complete-period Bernoulli substitution gives, for every label ell,

    E_H v(N−ell)=mu_P+O(sum w_d/H),
    E_H g(N−ell) v(N−ell)=sigma_P²+O(4(sum w_d)^2/H).

For the second equality expand one centered interaction and one uncentered product. When the prime pairs differ, a missing centered prime has mean zero by CRT independence. When the pairs agree their mean is precisely (1/p−1/p²)(1/r−1/r²). Each expanded indicator term incurs at most 1/H rounding error; there are at most four. Since the distinct d are ≤P^(.5+c)=P^.553 and w_d≤1, the error above is O(P^1.106/H)=o(1) uniformly over ell.

The exponent rectangle is a triangle (u,t) with 0<u≤c and .5−u<t≤.5, and weighted reciprocal prime measures converge to Lebesgue, so

    mu_P → ∫_0^c u du = c²/2,
    sigma_P² → ∫_0^c ∫_(.5−u)^.5 u t dt du
              = c³/6−c⁴/8.

For the second limit, omit the multiplicative (1−1/p)(1−1/r) factors at cost o(1), using sum_p (log p)^2/p²<∞. Boundary lines have zero limiting mass. It follows that the unnormalized weighted statistic A_N/m, where A_N=sum_ell f_N(ell)v(N−ell), satisfies

    E_H (A_N/m) → c²/2 + 8(c³/6−c⁴/8)
               = .001595112185666... > .00159.                 (1)

This exact CRT gain is independent of the actual arithmetic distribution of prime labels.

## 3. The perturbation preserves ordinary BV: two large sieves

We supply the quantitative bound for any finite subset S of the odd prime labels (indeed any subset of [1,P]). Write T_S(N)=sum_{ell in S} g(N−ell), and J=ceil(log_2 P)+1. The Fourier identity for each d=pr is

    (1_{p|n}−1/p)(1_{r|n}−1/r) = d^{-1} sum_{1≤b≤d,(b,d)=1} exp(2 pi i b n/d).

This is the product of the two prime Ramanujan sums divided by pr, by CRT; thus only primitive frequencies with denominator >sqrt(P) occur. Consequently T_S has coefficients w_d/d times F_S(b/d), where F_S(x)=sum_{ell in S} exp(−2 pi i ell x). Set Dmax=P^.553. Distinct reduced fractions with odd denominators ≤Dmax have circular separation ≥Dmax^(-2). Their doubles mod 1 (the frequencies on even N=2k) remain precisely a set of distinct reduced fractions of those denominators, hence have the same lower separation bound.

Montgomery–Vaughan Thm1 dual form, applied on the H consecutive k values, yields

    E_H |T_S(N)|² ≤ (1+Dmax²/H)
                     sum_{d in D} (w_d/d)^2 sum_{(b,d)=1}|F_S(b/d)|².

The prefactor is ≤2 eventually. Split the d into dyadic bands L<d≤2L with L≥sqrt(P)/2 (including the first band L=sqrt(P)/2 if used); at most J. On each band the fractions have separation ≥1/(4L²), w_d≤1, and the primal MV inequality gives

    sum_{d in band} (w_d/d)^2 sum_{(b,d)=1}|F_S(b/d)|²
      ≤ L^{-2}(P+4L²)|S| ≤ 8 |S|.

Thus

    E_H |T_S(N)|² ≤16 J |S|.                              (2)

For fixed S, every prefix S∩[1,y] is a disjoint union of at most J dyadic blocks of [1,2^ceil(log_2 P)], where S contributes zero beyond P. By Cauchy-Schwarz, (2) applied to each block, and disjointness of all blocks on each single scale, this gives the maximal bound

    E_H sup_{y≤P} |T_{S∩[1,y]}(N)|² ≤16 J³ |S|.           (3)

For q≥1 and each residue a mod q let S_{q,a} be the odd prime labels ≤P in that class. Sum of their cardinalities over a is m. Sum (3) over a (even all residues), bounding expectation of maximum by the square root of the squared sum average. For every Q≥1,

    E_H sum_{q≤Q} max_a sup_{y≤P}|T_{S_{q,a}∩[1,y]}(N)|
           ≤4 J^(3/2) sqrt(m) Q.                         (4)

Since m~P/log P, this is O(P/log^(B−1) P) when Q=sqrt(P)/log^B P. Also (2) for q=1 gives E_H|M_N−m| ≤32 sqrt(Jm)=O(sqrt(P)). In particular M_N/m→1 in L1 over heights.

For the normalized weights h_N=m f_N/M_N compare each weighted AP count with the unweighted count U(y;q,a). Their difference is

    sum h_N−U = (m/M_N)(8 T_{S_{q,a}∩[1,y]}(N))
                  + (m/M_N−1) U.

Uniformly M_N/m≥.28. Insert the ordinary BV estimate for U to compare to (pi(y)−1_{y≥2})/phi(q). The additional normalization reference cost summed over q is O(|M_N−m| sum_{q≤Q}1/phi(q))=O(|M_N−m| log(2Q)). Here the elementary sum estimate follows from n/phi(n)=sum_{d|n}mu(d)^2/phi(d) and convergence of product_p(1+1/[p(p−1)]). The deleted prime 2 in ordinary BV costs O(Q).

Combining (4) and standard BV for odd prime counts, for fixed A choose B_A large enough for unweighted BV with exponent A+2 and B_A≥A+4. Then the expected normalized summed discrepancy is O_A(P/log^(A+2)P+sqrt(P)log P)=o(P/log^A P). Markov gives, outside a proportion o_A(1) of heights, the stated BV bound with right side P/log^A P. Also outside a proportion o(1), M_N/m→1, so 1/4≤h_N≤7 (e.g. require |M_N/m−1|≤.05).

This handles maxima in residue and prefix. It is not just a mean over q of fixed residue, nor is the model chosen independently of N. The same proof works for each fixed finite list of A simultaneously; a diagonal sequence achieves all A>0 with fixed B_A, by taking integer exponents then upward rounding any real A.

## 4. Positive density of anomalous normalized weighted heights

Let W_N=A_N/M_N be the normalized weighted angular statistic. Since weights are positive, 0≤W_N≤K²/4<.7. The normalization correction is bounded pointwise by

    |W_N−A_N/m| = W_N |1−M_N/m| ≤.7 |1−M_N/m|.

Estimate (2) makes the average correction o(1). By (1) E_H W_N→.001595112185666..., so eventually E_H W_N≥.00159. If W_N≤.00155 except on a fraction δ of heights, E_H W_N≤.00155+(.7−.00155)δ. Thus δ≥.00004/.69845 >5.7e−5. Intersect the good-BV and bounded-normalized-weight sets from §3 (complement proportion o(1) for every finite list of A): at least 5e−5 of all block heights remain for sufficiently large P, proving Claim for any fixed finite list. Diagonal selection completes the sequence.

The coefficient 8 was chosen with safety margin for positivity, not optimized. For any fixed c<.25 and bounded K in an interval, this construction has gain alpha(c³/6−c⁴/8), for any fixed alpha>0 with alpha c Kmax<1 and 2(.5+c)<Kmin in the N-block. It preserves ordinary BV in the positive bounded weighted model. It does NOT assert preservation of specific sharp pointwise Brun–Titchmarsh constants, full F caps, or unweightedness. Those are potential distinguishing information. In particular it would be invalid to treat the constructed h_N as the prime indicator.

### Optional unit-weight subset variant (reduced density, same normalized BV)

The construction also yields honest 0–1 subsets of the actual primes, though at density 1/7 of all primes and hence not the original problem. For a chosen good height freeze h_N, and independently retain each prime ell with probability h_N(ell)/7 (in [0,1]). Let S be the retained primes, T=|S| and R=sum_{ell in S}v(N−ell). Then E T=m/7, E R=m W_N/7, and the variances are O(m) because v≤.7. Chebyshev shows T=m/7+O(sqrt(m)log P) and R/T=W_N+o(1) simultaneously with probability 1−o(1).

For every AP prefix the fluctuation of its retained count around the h_N/7 mean is a sum of independent centered bounded variables, with second moment at most the number of prime labels used. Apply the dyadic argument of §3 with base bound |S_{q,a}| in place of 16J|S_{q,a}|: the expected squared maximal-prefix fluctuation is ≤J²|S_{q,a}|. Summing over residues and q as in (4), the expected aggregate maximal fluctuation is ≤J sqrt(m) Q. Choosing B_A as before and applying Markov, for each finite list A the subset itself satisfies

    sum_{q≤sqrt(P)/log^B_A P} max_{(a,q)=1} sup_{y≤P}
      | # {ell in S: ell≤y, ell≡a(q)}
            − (T/m)[pi(y)−1_{y≥2}]/phi(q) | <<_A P/log^A P

with probability tending to 1. The replacement of density 1/7 by T/m costs only O(|T−m/7|log P). Since W_N>.00155, some deterministic such S has R/T>.00154 for sufficiently large P. Diagonal selection again suffices for all fixed A. The randomized selection is just an existence proof for a finite subset; it does NOT make any probabilistic assertion about the actual primes. This version shows that support on primes and 0–1 label values do not by themselves repair the BV-only interface if a constant-factor reduced total density is permitted; the exact whole-prime set is an extra hypothesis.

## 5. Primary-source coverage audit of direct analytic candidates

Maynard III Theorem 1.1 (p.3) permits dyadic factors Q1≤P^(.1−3δ)/log^C P, Q2≤P^(.4+4δ)log^C P, with a per-box absolute error O_C(δ pi(P)+P(loglog P)^2/log² P). In the angular triangle u≤.053 and t>.447. For this theorem to reach even the minimum t=.447 at the exponent level one needs δ≥.01175 (log factors are lower order), not a δ→0 saving, and to reach t=.5 needs δ≥.025. To cover the entire triangular corner s=.553 demands δ≥.053 via the product bound. At u=.053 the first factor cap also requires δ≤.047/3≈.015667, so no δ gives that corner. In general eliminating δ from these two necessary exponent caps gives

    t ≤ (8/15)−(4/3)u ,

    i.e. 3t+4u≤1.6.

At u=.053, t≤.462666... <.5. Only a part of the angular region satisfies even these exponent inequalities, and on that part the stated per-box error does not sum to an asymptotic across O(log² P) dyadic boxes. This is separate from the new reweighting obstruction. (For u near zero, the bound t≤8/15 does not prohibit all t; no universal exclusion of the whole triangle is asserted.)

Even granting perfect main terms on the entire ideal cap union, its angular area is only

    ∫_0^(1/40) u du + ∫_(1/40)^c (1/30−u/3)du
      = .000881833333...,

leaving .000522666666... = 49/93750 (37.2% of the triangle) uncovered. The two integrals follow from min(.5,8/15−4u/3) as the upper t endpoint; this is a necessary ideal coverage ceiling, not actual equidistribution. Uniform classical Brun–Titchmarsh on the uncovered region gives the comparison factor 2/(1−u−t)>4 in the reciprocal-prime main measure. Therefore the *upper bound constant obtained by that direct perfect-plus-BT method* would be at least .0014045+3*.000522666...=.0029725, not ≤.00145. To succeed by that decomposition a uniform multiplicative upper on the uncovered region must be ≤1+(.00145−.0014045)/.000522666...=1.08705357... (or equivalently its weighted average must be that good). This shows an explicit constant gap rather than merely a missing total exponent; it is not a lower bound on actual V.

Theorem 1.2 needs three actual factors or factor caps whose minimum exponent exceeds δ; as established in sieve01, above-BV semiprimes have no direct coverage. Theorem 1.3 minorant uses the large factor cap ≤3/7<.447, so neither factor placement reaches this angular triangle, even apart from its wrong sign for an upper bound. The quoted 2025 split-factor and well-factorable results discussed in sieve01 do not cure these hypotheses. No new distribution theorem is inferred.

A direct upper cap based on an average or a BV-rest theorem cannot distinguish the constructed interface. The first remaining analytic lock is therefore to exploit an unweighted-only restriction or prove a genuinely large-modulus single-height upper for V_.053 (threshold .00145); an alternative cut robust to the exhibited weighting may also be useful. The reweighting does not close the F-conditional problem and cannot be used to infer that its assumptions are all consistent.

## 6. Verification

Companion checker sieve03-prime-supported-bv-obstruction-20270101.py: exact rational constants, exact finite CRT moments on five-prime periods, centered Ramanujan product identity, and synthetic finite actual-prime-label reweighting checks with enlarged c to keep enough moduli at executable scales. These tests check the algebra, not the asymptotic large-sieve theorem or genuine-prime conjecture. Lean/lake unavailable. No paid call/rerun/main edit.
