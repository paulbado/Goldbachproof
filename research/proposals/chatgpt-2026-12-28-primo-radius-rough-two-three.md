# Wall II / two or three rough factors must carry an excess in an empty window

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source bce7718fc407230aed45fedcd9244088768c848f. [Rational certificate and diagnostics](../scripts/chatgpt_rough_two_three.py) at 26f2a781c068188a7f970ccdffb8e331a81f71e5.
- **Task ID:** issue #1 / primo-radius / designated height 3p+3 and lower complementary band
- **Status:** proposed unconditional bounds, pending independent review. No assertion of priority. No uniform upper bound at the required threshold, no effective starting height and no Lean certification.
- **Assumptions:** Bordignon, Johnston and Starichkova, [An explicit version of Chen's theorem and the linear sieve, v6, Theorem 6, equations (3)–(11), Table 1](https://arxiv.org/html/2207.09452v6#S2). Sedunova, [A logarithmic improvement in the Bombieri–Vinogradov theorem, Theorem 1.1 and Lemma 1.8](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3). Classical PNT, Mertens formulas ([Garcia–Lee §1](https://arxiv.org/pdf/2007.10313#page=1)). Compare [Liu, Park and Song §3, Theorem 3.2](https://arxiv.org/pdf/1607.03887#page=9) on almost-prime distribution. We give the convolution argument needed here, including the product interval. No EH, RH, GRH or factorable remainder conjecture.
- **Dependencies:** [Central cutoff](chatgpt-2026-12-28-primo-radius-central-compact-cutoff.md) for the notation of the signed comparison in §5 only. The main tests below are independent of its local moment and tail estimates. Unlike #115 the factors belong to N-i, with i prime. Unlike #139 only one complement is sifted here.

## Statement

Let N grow through even integers. Fix a nonnegative, nonzero smooth w compactly supported in (0.21,0.24). Write

    L=log N,  c=integral w,  S=product_{l|N} l/(l-1) product_{l not dividing N} (1-1/(l-1)^2),
    M=c N S,  i prime,  n=N-i,  a_i=w(i/N) log i.

Here and below l is prime in Euler products. For u>1 put z=N^(1/u). Write A_k(u) for the sum of L a_i / M over i for which n is the product of k DISTINCT primes, all >=z. Write P=A_1(u), independent of the two choices of u below for large N. This P is a normalized count, not the prime rank. Define the reference volumes by

    c_1(v)=1 for v>=1,    c_k(v)=0 for v<k,
    c_k(v)=integral_{k}^v c_{k-1}(t-1)/(t-1) dt     (k>=2, v>=k).

The following bounds are simultaneous for all sufficiently large N:

    P + A_2(6.5) + A_3(6.5)            > 2.749,                             (1)
    P + A_2(8)   + A_3(8)   + A_4(8)  > 4.284.                             (2)

More precisely, if P=0, both of these tests must fire:

    max_{k=2,3}     A_k(6.5)/c_k(6.5) > 1.088,
    max_{k=2,3,4}   A_k(8)/c_k(8)     > 1.236.                             (3)

In each line the ratio of the sums already exceeds the displayed threshold. The reference volumes are integrals, not assumed pointwise asymptotics. The lengths triggering the two tests need not agree. These tests change the weight and do not truncate the previous 120-term signed sum to two terms.

For N=3p+3, any pair here has i<p and n above the successor of p for large p by Bertrand. Also, throughout 2R<=N<=4R for a large prime rank R, such a pair has i<R<=n. Thus either upper estimate excluding the corresponding excess would suffice on the desired family. An empty window concerns only this restricted interval for i.

## Proof or derivation

### 1. A common linear sieve with the constants exposed

Sieve over l not dividing N, with g(l)=1/(l-1). In both applications below the sequence consists of the prospective sifted integers, with nonnegative weights. Use the cited linear sieve with ε=1/100000 and remove from the product condition (4) of that theorem all the allowed primes below a sufficiently large fixed threshold. Their product Q is bounded independently of N. Indeed, on larger primes the product of (1-g(l))^(-1) over [a,b) is at most (1+ε/2) log b/log a by Mertens and the convergent correction of order 1/l². Omitting primes dividing N only reduces it. For a below the threshold start at the threshold instead, and an empty product also satisfies the condition. The sieve itself still uses the small allowed primes. Its remainder sums up to QD, where D=N^(1/2-δ) for any sufficiently small fixed δ>0.

Uniformly for fixed v and cutoff y=N^(1/v),

    V(y)=product_{l<y, l not dividing N}(1-g(l)) = (1+o(1)) e^(-γ) S v/L.

This follows by extracting the Mertens product. Primes >=y dividing N change the remaining factor by 1+O(L/y) and the other tail by 1+O(1/y). Put s=log D/log y. The upper and lower main multipliers of V are respectively

    F(s)+0.00106 e² h(s),      f(s)-0.00107 e² h(s),

where h(s)=e^(-2) on [1,2] and 3e^(-s)/s for s>=3. Here the decimals come from the actual last row of Table 1, with no limiting claim for that table. The delay equations give sF(s)=2e^γ for 1<=s<=3 and sf(s)=2e^γ log(s-1) for 2<=s<=4. For 3<=s<=4,

    sF(s)=2e^γ (1+integral_3^s log(t-2)/(t-1) dt).

We can take δ down to zero after the limit in N, since each fixed δ has the required distribution estimates and these functions are continuous.

Apply first to n=N-i with weights a_i. The total is (c+o(1))N, and maximal Bombieri–Vinogradov with partial summation makes the absolute sum of remainders o(N/L) for each δ. In detail, use density 1/φ(d) for squarefree allowed d, write the progression weights with Λ, and remove the proper powers at cost O(QD sqrt(N) L²). Centering by the actual total costs at most O(log N) times the modulus-one error. The support gives gcd(n,N)=gcd(i,N)=1 as 4<N/i<5. Thus no omitted prime dividing N can survive as a small divisor of n. Sifted nonsquarefree n have a square divisor l² with l>=z and their normalized mass is O(L²/z). As n<N, the remaining length is strictly less than u.

Let H(u)=sum_{1<=k<u} A_k(u). At s tending to u/2, u=6.5 or 8, we get

    liminf H(u) >= 4 log(u/2-1) - E,    E=6(0.57)(0.29)(0.00107),
    limsup H(6.5) < 4.064.                                                  (4)

Indeed e^(-γ)<0.57 and e^(2-s)<=e^(-1.25)<0.29 at the limiting arguments. For the upper bound at 3.25 use log(t-2)<=t-3 and t-1>=2, giving an integral at most 1/64. The upper error is smaller than E.

### 2. Switch to sieving i for each fixed product length

For fixed k>=2 and the same u we claim

    limsup A_k(u) <= 4.003 c_k(u).                                           (5)

Start from all tuples of k primes >=z with product n in the indicated window, weighting each by w(1-n/N)/k! and allowing repetitions. This majorizes the squarefree count. The total unsifted weight is

    (c c_k(u)+o(1)) N/L.

To verify this, hold the first k-1 primes fixed, of product a, and use the PNT on the last prime. Put t_j=log q_j/L for the first k-1 primes, t_k=1-sum_{j<k}t_j. The last prime ranges over a fixed proportional interval at scale N/a, with log equal to L t_k+O(1). Away from the boundary t_k=1/u, integration of w gives cN/(a L t_k). A strip of arbitrarily small fixed width about the boundary has correspondingly small normalized mass by the same PNT upper estimate and compactness. The first factors give the measures dt_j/t_j by Mertens. Hence the density is 1/k! times the integral of 1/(t_1...t_k) on t_j>=1/u, sum t_j=1, with the last coordinate eliminated. Differentiating on the k equal boundary faces t_j=1/u gives c_{k-1}(u-1)/(u-1): fixing one coordinate contributes u, its speed is 1/u², and rescaling the remaining simplex contributes u/(u-1). The factor k cancels the factorial ratio. At u=k the volume is zero.

The progression estimate for these tuples is proved in §3. Apply the same sieve to the integers i=N-n at cutoff y=N^(1/4). We can ignore possible factors of i dividing N in this upper bound. Every prime i in the window survives. With s tending to 2 from below the upper constant after multiplying by L/S is

    4 + 4 e^(-γ) 0.00106 < 4.003.

Multiplying by the other L for log i, up to a 1+O(1/L) factor, proves (5). The normalization uses M=cNS only once. This is a sieve on one variable after forming the product, avoiding the loss 8/t_k from an upper sieve on two primes.

We will also use (5) with a restriction of the factor proportions to a fixed box, or a bounded nonnegative piecewise continuous weight with negligible boundary. For this use sorted proportions and symmetrize over the tuples. Intersect each prime range with its box interval, then sandwich the profile by step functions on fixed meshes before taking the mesh to zero. Coordinates log q/log n and log q/L differ by O(1/L) uniformly here. The same proof works for any fixed lower factor exponent β>0 independent of u, using the corresponding simplex. No uniformity as β tends to zero is needed.

### 3. Distribution check for the switched products

Here is a direct justification for fixed k and fixed β>0. For any A>0 the sum over d<=QD of the maximal reduced-class discrepancy from the coprime average is O_{A,δ,β,k,w}(N/L^A). Split each prime range into dyadic intervals, and group the first prime against the product of the others. Write X,Y for the two upper scales. Keep only boxes meeting the product window, so XY is comparable to N with constants depending on k, and both scales are at least N^β. Coefficients are bounded by k!, and there are at most O_k(L^k) boxes. The weight in the product is handled by bounded variation and maximal endpoints.

Orthogonality removes the principal character. Group a remaining character by its primitive conductor r>1 and put d=br. Insert coprimality to b in each coefficient and use 1/φ(br)<=1/(φ(b)φ(r)). For fixed b and R<r<=2R (or a dyadic slice thereof), Sedunova Lemma 1.8 with maximal product endpoint gives an upper bound, including the totient factors, of

    O_k( L sqrt(XY) sqrt((X+R²)(Y+R²)) / (R φ(b)) ).

A partial block is bounded by the whole nonnegative character sum up to 2R. Dividing by N leaves at most a constant times

    (L/φ(b)) (1/R + 1/sqrt(X) + 1/sqrt(Y) + R/sqrt(N)).

This saves arbitrary log powers for R>=L^C by taking C large enough, since R<=QD and sum_{b<=QD} 1/φ(b)<<L.

For 1<r<=2L^C, sum the first prime against its nonprincipal primitive character at each fixed complementary product. Maximal Bombieri–Vinogradov at scale X gives O_{B,C}(X/L^B) for any B by summing over at most r reduced classes and using partial summation. Excluding primes dividing b deletes at most O(L) terms. Sum trivially over the complementary variable, over the polylogarithmically many small characters and with the 1/φ(b) weight. Taking B large after C proves the claim. Throughout, the constants may depend on fixed δ, so this argument asserts no endpoint theorem at exact level 1/2.

Finally replace the coprime total by the full total in the main term. A tuple lost at d shares some prime l>=N^β with d. Its possible products number at most N/l with bounded multiplicity, and sum_{d<=QD,l|d}1/φ(d)<<L/(l-1). The loss summed over l is O_k(N L/N^β), negligible. For allowed moduli N is a reduced class. This proves the remainder bound used in §2.

### 4. Outward-rounded elimination of the longer products

Subtract (5) for lengths k>j from the lower bound (4). The resulting lower bound on liminf of P+sum_{k=2}^j A_k(u) is

    4 log(u/2-1) - E - 4.003 sum_{j<k<u} c_k(u).                              (6)

The following are conservative bounds from the script.

| u | j | Lower bound (6) exceeds | Reference sum through j below | Ratio exceeds |
| --- | --- | --- | --- | --- |
| 6.5 | 3 | 2.74910 | 2.526203 | 1.0882 |
| 6.5 | 4 | 3.22927 | 2.646156 | 1.2203 |
| 8 | 4 | 4.28407 | 3.464386 | 1.2366 |

To reproduce the enclosure, use grid spacing 1/H with H=100000 and store bounds as integers in units of 10^(-14). On the step [i/H,(i+1)/H] the integrand in the recursion has increasing numerator and increasing denominator. With j'=i-H, add the lower integer at j' divided by j'+1 rounded down, and the upper integer at j'+1 divided by j' rounded up. Start at zero at k, with c_1=1 from 1 onward. This handles rounding and discretization together. The log evaluations use the positive series for twice the inverse hyperbolic tangent and a geometric upper bound on its remainder. The check uses γ>=H_100-log(101) with H_100 the harmonic sum. Decimals printed by the script are for display only. The strict margins imply (1)–(3).

### 5. A joint upper bound with the signed length-four term

To connect the new counts to the central score, let B_2,B_4 be the two retained contributions B_{N,2},B_{N,4} from the source commit. They use a_i F(n)/M with the factor cutoff x_1>=10^(-90), where x_j=log q_j/log n are sorted. The exact profiles F/log n are x_1 for k=2 and -2 max(0,min(x_1,1/2-x_4)) for k=4. The latter follows by pairing complementary subsets in the central divisor sum. Write D_4=-B_4>=0.

Take u=6.5, a=1/u, b=0.27. In the rough semiprime range charge b per row and bound only the excess (x_1-b)_+ by (5). Below a, bound the full semiprime weight by (5) with a fixed lower exponent smaller than the retained cutoff. The switch from log n to L costs o(1) after normalization, including boundary strips by the box estimate. The measure for k=2 is dt/(t(1-t)), 0<t<1/2. Thus

    B_2 <= b A_2(u) + 4.003 [integral_0^a dt/(1-t)
                          + integral_b^(1/2) (t-b) dt/(t(1-t))] + o(1).

By (4), A_2(u)<=4.064-P-sum_{k=3}^6 A_k(u)+o(1). In particular the joint signed score satisfies

    B_2+B_4 <= 2.206 - 0.27 (P + sum_{k=3}^6 A_k(6.5)) - D_4 + o(1).           (7)

The constant is rounded up from

    0.27 * 4.064 + 4.003 [log(13/11)+log(2(1-b))-b log((1-b)/b)] < 2.205881.

The two charges on a rough four-factor row have distinct origins. It occupies part of the common rough count budget and has a nonpositive central score of its own. The direct two-linear-form ceiling for length two alone in the source note was 8. Equation (7) still cannot certify a central upper bound below one.

## First unsupported estimate / gaps

For a sufficient test it now suffices, for example, to bound A_2(6.5)+A_3(6.5) by 1.088 times its reference sum at every prescribed large height. This remains open. Even the separate upper bounds (5) allow 4.003 times the reference. An alternative sufficient bound is 1.236 times the reference for the three lengths at u=8. The first hypothesized upper bound would imply P>0.00049 by (1), and the second would imply P>0.002 by (2). Since each prime pair contributes at most ||w||_∞ L²/M, either margin would give a positive multiple of M/L² actual pairs. The lower bounds above alone are compatible with P=0. In particular an expected value for A_k or a density-one result cannot be used as a uniform upper bound.

The inequalities here do not prove Goldbach, the full Wall II or the central Lemma Ω. No finite cutoff follows, and the fixed δ distribution argument must not be used with δ varying with N without additional estimates.

## Quantitative gain (or quantified obstruction)

For the true prime source an empty restricted window would require simultaneous excesses of more than 8.8 percent and 23.6 percent with two explicit roughness cutoffs. Equation (7) additionally retains the four-factor debit while reducing the unconditional baseline ceiling on the two-factor contribution. These are alternate necessary conditions for a failure, not assertions that the corresponding excesses have been excluded.

The linked standard-library checks tested the open window at 671 predecessor primes including all odd primes up to 5000. There were 16 empty windows, the largest sampled p with an empty window being 233. At p=200003 and u=6.5 the counts by squarefree length one through six were 387, 515, 193, 12, 0, 0 with 32 more nonsquarefree rough rows. The check uses integer powers to implement the cutoff, and verifies the exact four-factor sign formula by rational exponentiation. These are unweighted diagnostics, not checks of the limiting inequalities. No Lean or Lake executable was available.

## Next action

Try to control the excess jointly over the two rough classes by splitting the smallest factor and retaining the cancellation between the source sieve remainder and the switched composite remainder. Any argument using only an upper envelope at 4.003 times the reference still has to bridge the explicit gap to 1.088.
