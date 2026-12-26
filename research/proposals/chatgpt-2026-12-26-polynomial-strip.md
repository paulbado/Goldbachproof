# Mur II. A power saving in P across every fixed polynomial range of heights

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#100 at 45ec130](https://github.com/paulbado/Goldbachproof/tree/45ec1303dd3a736afc04f34d31eff3497250ced8)
- **Task ID:** issue #1, complementary bands beyond the cube and uniformity at polynomial heights
- **Status:** proposed proof for independent review. Asymptotic at fixed B. No numerical lower threshold or exclusion of a single bad height.
- **Assumptions:** D. R. Heath-Brown, [A New k-th Derivative Estimate for Exponential Sums via Vinogradov’s Mean Value, Theorem 1, p. 3, arXiv:1601.04493v3](https://arxiv.org/pdf/1601.04493#page=3). Ordinary PNT, smooth Poisson summation, Parseval, elementary divisor estimates. All other inputs are inherited as identified below.
- **Dependencies:** [#100 §§1–2,5–6](chatgpt-2026-12-26-period-shifts.md) for the modified square, smooth dyadic decomposition and lower band. [Shared residues §1](https://github.com/paulbado/Goldbachproof/blob/f38e0eae6e439a796899607d5a597926a114cf3e/research/proposals/chatgpt-2026-12-25-crowded-fibres.md) for the low mean. No height ceiling, ratio-path estimate, linear sieve factorization, API estimate or EH is assumed.

## Statement

Fix any real B>=3.1. As P tends to infinity through real values, put L=log P and K=log N/L. The notation T_a and V_P is as in #100. For **every** even N in [P^3.1,P^B] and fixed .998<=a<1, the proposed pointwise estimate is

    T_a(N)/P <= (1600/9) K² (1-a²)/2 + o_B(1).                        (1)

In particular take a=1-.0035/B. In the full interval [P^(5/3),P^B] the number of even N with V_P(N)<=.005 P/L is

    O_B(P^(1-.0069/B)).                                                  (2)

This bound applies to BadFamily in that interval, which forces V_P=0. At B=959 the exponent is approximately .999992805. In particular for each fixed B it is a power saving relative to P, including where previous counting by P/log² P provided only a logarithmic saving or where the previous large-height CRT argument cost O((P/log P)²) per block. No assertion is made with B growing with P.

## Proof or derivation

### 1. Saving in the actual length of the modulus sum

Apply the independent-coordinate square and y Poisson summation of #100 §§1–2. At this fixed height take

    alpha=.15,     beta=.075/K².

Use u=log_P s, v=log_P r for lcm indices. Then u<=.30 and v<=.15/K². On a dyad Q comparable to P^t, a<=t<=1, the notation in #100 (4) gives g|r, R=r/g, c=[s,g]<=sr. Write M=Q/c for the length parameter called B there. We have

    M >> P^(.998-.30-.15/3.1²) >> P^.68,      M <= O(P/s).

For each nonzero frequency h in the retained range |h|<=H P^xi, H=RQ/P, put A=|h|N/(RQ), where 0<xi<.01 will be small in terms of B. Then

    P^(K-1-v) << A <= P^(K-1+xi).

Expand the periodic factor 1_((n,R)=1) e(-hN inv_R(cn)/R) into its R additive characters. The sum of absolute coefficients is <=sqrt R by normalized Parseval. This includes R=1, and no coprimality condition on hN is needed. It suffices to estimate sums with a linear twist of hN/(Rcn) on n comparable to M.

Set k=ceil(1.5K)>=5. The phase has k-th derivative of constant sign and magnitude comparable to lambda=A/M^k, uniformly with constants depending on B. Translation to each interval and, if needed, conjugation give precisely the positivity and comparability conditions of Heath-Brown's Theorem 1. The theorem bounds the unweighted sum on any subinterval by

    <<_(B,epsilon) M^(1+epsilon)
        [lambda^(1/(k(k-1))) + M^(-1/(k(k-1)))
          + M^(-2/(k(k-1))) lambda^(-2/(k²(k-1)))].

For this display apply the theorem at the actual subinterval length first. All three terms including their outside length factor increase with length for fixed lambda. Partial summation absorbs the smooth weight at logarithmic cost. The third term inside brackets equals A^(-2/(k²(k-1))). The linear twist contributes zero at derivative order k.

Here lambda <<_B P^(-1) since K-1+.01-.68k<-1. The other savings in the brackets, as powers of P, are at least

    .68/(k(k-1)),    2(K-1-v)/(k²(k-1)).

Both exceed .24/K². Indeed k/K<=1.5+1/3.1, (k-1)/K<=1.5 and

    2(K-1-v)/k >= 2(1-1/3.1-.15/3.1³)/(1.5+1/3.1) > .68,
    .68 / (1.5(1.5+1/3.1)) > .24.

The first saving is even larger. This proves a bound M P^(-.24/K²+epsilon) up to logarithms for each linear twist. The constants are uniform for fixed B because only finitely many orders k occur.

### 2. Why one index can stay large

Restore the frequency sum divided by gH, the sqrt R Fourier loss, and the divisor-bounded multiplicities of g and of each lcm pair. In a dyadic rectangle of size P^(u+v) the resulting exponent is at most

    u+v + (1-u) + v/2 - .24/K² + xi + epsilon + o(1)
      <= 1 - .015/K² + xi + epsilon + o(1).                            (3)

Choose xi and epsilon each smaller than .002/B². The available saving absorbs all dyadic logarithms. Crucially, the length factor M<=O(P/s) cancels the s-count. Bounding the sum by a power of P without retaining this length would force both support dimensions to shrink.

The main term of #100 (3) therefore gives the coefficient 2/(alpha beta)=(1600/9)K². The asymptotic for the square is uniform at fixed B since beta has a positive lower bound. The x range integral produces (1-a²)/2 as in #100 §5.

### 3. Prime powers above P^a

For j>=2 only j<=B/a is possible. On one dyad set F=N/Q^j. For F<=P^.4 count O(P^.4) positive cofactors, each giving at most one base since the step between successive j-th powers there exceeds P. Otherwise any such base x satisfies ||N/x^j|| <<_B P/Q^j = o(P^(-.1)). Majorize by a constant times the Fejér kernel of order floor(P^.1) divided by its order as in #99 §2. The constant term costs O(P^.9). At positive frequency b<=P^.1 the amplitude A'=bF lies between P^.4 and O_B(P^(B+.1)). Apply the same derivative theorem with fixed order m=ceil(1.5B), phase bN/x^j, and length Q. The derivative parameter A'/Q^m is <<_B P^(-1) since B+.1-.998m<-1. The third term in brackets now saves at least .8/(m²(m-1)) in the exponent. Take the theorem's epsilon sufficiently small depending on B. The sum of the kernel's absolute Fourier coefficients is bounded, so the number of possible bases is O_B(P^(1-delta_B)) for some fixed delta_B>0. Since x^j>P there is at most one label per base and exponent. This contributes o_B(P) after logarithmic factors and completes (1).

### 4. Counting exceptions across the entire interval

For K>=3.1, take a=1-.0035/B and m0=1-.0069/B. These satisfy a>=.998 and 2a<1+m0. Suppose there are ceil(P^m0) failed heights with V_P<=.005 P/L. For each such N the log mass of nonwitnesses is >=(.995-o(1))KP. By (1) the part available above P^a is at most

    ((1600/9) .0035 K/B + o_B(1)) KP <= (.62223+o_B(1)) KP.

Thus each selected height needs at least (.3727 K)P of log mass below or at P^a for sufficiently large P. This exceeds 1.15P even at K=3.1. But the shared-residues low mean applied to this set gives <=(a+o_B(1))P, a contradiction. Concretely, use its §1 with weights one, T=B in the height difference bound, and replace P/L^10 by P^a. The relative dyadic discrepancy O(L sqrt((1+Q²/P)(1/M0+BL/Q))) for M0 selected heights sums to o_B(1) by the strict inequalities above from L^10 onwards. The higher-power ones cost O_B(P^a L), also negligible.

Below P^3.1 apply the two mean bounds of #100, whose exponents .9781 and .9813 are smaller than m0. This proves (2).

## First unsupported estimate / gaps

Independent review is requested for the use of the three derivative terms and the cancellation in (3). The implied constants and the starting height can deteriorate severely with B. Neither a uniform bound with B unbounded nor a mechanism excluding a single exceptional N has been obtained.

## Quantitative gain (or quantified obstruction)

The deterioration in the width guaranteed by this method is reciprocal in B. Iterating elementary differencing to order comparable to B typically gives exponentially shrinking savings. The conclusion here concerns the number of heights at fixed P and does not assume a theorem limiting the possible heights of first failures.

## Next action

Optimize the second sieve coordinate as a function of the first, exploiting the dependence of the derivative savings on M. The companion checks the rational exponent margins and all 1,435 derivative-order intervals up to K=959. It is independent of any empirical test of Goldbach.
