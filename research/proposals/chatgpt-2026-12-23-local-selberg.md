# Mur II. All smaller dyads and a local prime profile by an elementary Selberg square

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#93](https://github.com/paulbado/Goldbachproof/pull/93) and [d34f6f3](https://github.com/paulbado/Goldbachproof/tree/d34f6f36fb82ff38d7bd10ea68740c8a8ef1267d)
- **Task ID:** issue #1, Mur II, local large-residue estimate
- **Status:** proposed proof for independent audit. Unconditional local exceptional set, no pointwise improvement or effective threshold.
- **Assumptions:** ordinary PNT in the form sum_(p<=x) log p ~ x, smooth Poisson summation, quadratic stationary phase and divisor bounds. The sieve weights and their main term are derived below.
- **Dependencies:** [full dyad §§1–2](chatgpt-2026-12-23-full-bulk.md), [covariance §§1–4](chatgpt-2026-12-23-signed-packet.md), [product energy (1)](chatgpt-2026-12-23-product-energy.md). No reliance on the factorization statement in the linear sieve literature or on any earlier exceptional-count result.

## Statement

Let P tend to infinity, X=P^(5/3), Q=P^.98 and L=log P. Take any fixed .26 <= lambda <= .32 and epsilon>0. Put

    j = 2 lambda - 47/150,      d = .98+j = 2/3 + 2 lambda,
    E = j - .04 + .001 + 4 lambda - 1 = 6 lambda - 4057/3000.

In every interval of length at most P^d in [X,2X], apart from at most P^(E+o(1)) integers n, one has

    sum_(Q<q<=2Q prime) log q # {odd primes l<=P : q divides 2n-l}
                   <= (2/lambda + epsilon) P log(2)/L.                    (1)

The bound is uniform in the position of the interval. Examples are lambda=127/450 with coefficient 900/127 and E=.341, and lambda=.32 with coefficient 6.25 and E=1703/3000. In particular at lambda=.32 the window exponent is 98/75. The actual height is N=2n. The exponent here counts exceptions inside one interval. It is not the exponent for the entire dyadic height range.

## Proof or derivation

### 1. A common window for the dyads

We give the scaling details because simply applying the top dyad lemma at a different level would not suffice. Take s=1 throughout. Let W be fixed real smooth compactly supported and let c_A be any fixed coefficients of size at most P^o(1) supported on odd squarefree A<=P^lambda. In the notation of the full dyad note,

    sum_(Q<q<=2Q prime) |sum_A c_A r_A1(q,n)| <= P^(.99975+o(1))        (2)

with the same exception exponent E, for each fixed vector. Split into O(log P) dyads [R,2R), R=P^r, 0<=r<=lambda. A truncated last dyad is permitted. Work with

    H=R Q/P, U=R H, J_R=X U/Q²=P^(2r-47/150), M0=R², D=2 P^d.

Use a smooth bump bounded below on the interval and supported at this D around its midpoint. Use the truncation H'=H P^xi for arbitrarily small 0<xi<.0001. If H'<1 the entire dyad is negligible by Schwartz decay. A divisor-size loss in the coefficients can be pulled out before applying the bounded-coefficient estimates.

For the nonzero determinants the analogue of (2) of the full dyad note for these parameters is

    || sum_(A,a) z_Aa C*_Aa1 ||²
             << P^o(1) M0 Q H² (1+M0²/P),     |z_Aa|<=1.                (3)

Here the indices of C* are A, a and the fixed factor 1. The norm is in n. To check (3), use exactly the reciprocal completion and reduced denominator grouping, with these changes and bounds.

1. For b=gcd(A,a) comparable to B, M=A a/b is comparable to M0/B, and |k| << U P^xi/B. The real correction is O(P^(-1+xi)). We have D/P >= P^(.18) and M0 <= P^.64. Hence both the separation within each reduced denominator and the cutoff P^(-1+2xi) for nearby rational parts used in the row estimate are valid. The full denominator cost at gcd(k,M) comparable to G is at most P^(O(xi))(1+M0²/(P B² G²)).
2. For every nonempty determinant dyad U' >= 1 the parameter V'=X U'/(M Q) is at least a constant times P^(5/3-.64-.98)=P^(7/150). This replaces the .14 in the earlier nonstationary estimate. A nonempty stationary range has J'=X U'/Q² bounded below by a positive constant. We have Q J'/D << P^xi since J_R <= P^j. In the stationary error estimate use V'=J' Q/M, so H' sqrt(J')/V' << P^xi H M0/Q <= P^(-.04+xi). All inequalities in the product energy argument have uniform power margins, in particular U'/Q << P^(-.36+xi) and D/M >> P^.54. For J' between positive constants and 1 one may replace the dyadic scale U' by a bounded multiple so the associated J' is at least 1. This verifies the slice bound (3) of the full dyad note here, including the case when all stationary ranges are empty.
3. The number of pairs at b comparable to B is O(M0/B). Multiplicity is O(1+H' B/R). Below B0=R/H the first case of (4) in the full dyad note costs at most P^(O(xi))(1+M0²/P) since S=1. Above B0 the second case costs at most the same by counting nonzero multiples of g among the determinants. The argument also covers B0>R and dyads meeting the splitting point by splitting the index range at B0. Summing the squared slices as there proves (3). This step keeps the 1 when M0²/P is small.

The zero determinants contribute O(P^(.99+o(1))) after outer Cauchy, by the bound sqrt(P Q) in the full dyad note. For the nonzero part, the outer size bound is

    O( P/(R Q) sqrt(Q) sqrt(|sum z_Aa C*_Aa1|) )

for bounded coefficients, with the smooth q majorant fixed as there. Thus it suffices that the modulus of the signed total be at most R² Q P^(-.0005). By Chebyshev and (3), the number exceeding this threshold is at most

    P^o(1) D M0 Q H² (1+M0²/P) / (R^4 Q² P^(-.001))
        <= P^(d-.98-.04+.001+4 lambda-1+o(1)) = P^(E+o(1)),

since H/R=P^(-.02) and 4 lambda>1. Every smaller dyad fits this same bound. Taking the union of exceptional sets and summing gives (2). The resulting estimate allows a fixed inner vector, without any supremum over it.

### 2. The upper square and its normalization

Put z=P^(lambda/2). All sieve indices below are odd squarefree integers <=z. Let mu be the Möbius function, phi Euler's totient and

    G=sum_r 1/phi(r),    y_r=mu(r)/(phi(r) G),
    l_d=d sum_(r : d|r) mu(r/d) y_r.

Then l_1=1, |l_d|<=d/phi(d) and sum_(d : r|d) l_d/d = y_r. The inequality follows by writing r=d t, bounding the restricted sum over t by G. The identity is finite Möbius inversion. Consequently

    sum_(d,e) l_d l_e / lcm(d,e)
      = sum_r phi(r) (sum_(d : r|d) l_d/d)^2 = 1/G.

In fact G=(log z)/2+O(1). For a direct check, convolve the odd harmonic coefficients 1/m on odd m with the multiplicative function whose Euler polynomial at odd p is

    (1 + T/(p-1))(1 - T/p) = 1 + (T-T²)/(p(p-1)),

and at 2 is 1. The resulting coefficients are mu²(r)/phi(r) on odd r and zero on even r. The correcting function has absolutely summable coefficients even weighted by 1+log r, by the convergent prime sum of O((1+log p)/p²), and its total sum is 1 by taking T=1 at each p. Summing the odd harmonic series proves the formula for G.

Choose W nonnegative, smooth, compactly supported, at least one on [0,1], with integral at most 1+delta for fixed sufficiently small delta>0 depending on epsilon. The square (sum_(d|l) l_d)^2 equals one on primes l>z and is nonnegative everywhere. Expand it with coefficients

    c_A=sum_(lcm(d,e)=A) l_d l_e.

These are independent of n and q, supported on odd squarefree A<=P^lambda and bounded by P^o(1) by the divisor bound. For odd l divisible by A with l=2n mod q the sum of W(l/P) over all such integers equals

    P W_hat(0)/(2 A q) + r_A1(q,n).

Indeed writing l=A m gives m=2n inv_q(A)+q mod 2q, which is the odd class, and smooth Poisson gives this identity. All q in (1) exceed A. The weighted error is negligible compared to P/L by (2), including the extra log q. The main term is at most

    (1+delta) P/(2 G) sum_(Q<q<=2Q prime) log(q)/q
       = ((1+delta) 2/lambda + o(1)) P log(2)/L

by the ordinary PNT and partial summation. The omitted primes l<=z cost O(z log P) since the sum of log q over divisors of 2n-l is bounded by log(2n-l). Taking delta small proves (1).

## Quantitative gain (or quantified obstruction)

At lambda=.32, (1) holds with the coefficient 6.25+epsilon except for at most P^(1703/3000+o(1)) heights per window of length P^(98/75). Covering all [X,2X] gives exponent 2783/3000 there. The local exponent is the stronger information on short intervals. This statement concerns one band of prime moduli only.

## First unsupported estimate / gaps

A deterministic selected n could be exceptional in every applicable estimate. The proof does not provide a pointwise upper profile, the integral over all complementary bands, or an effective threshold. The estimates are analytic, with no Lean claim beyond the scalar lemmas of #93.

## Next action

Try to bound clusters of exceptions in arithmetic progressions by retaining the difference of rational frequencies in the final height average. Any argument using adaptive translations of the label weight must account for the resulting change of the inner sieve coefficients.
