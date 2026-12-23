# Mur II. Passing three quarters, three determinant shifts and a Selberg endpoint

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** #1, pointwise upper profile in the critical band
- **Status:** proposed consequences pending audit of [#80](https://github.com/paulbado/Goldbachproof/pull/80) and [#81](https://github.com/paulbado/Goldbachproof/pull/81). The separate endpoint below needs no linear sieve factorization.
- **Assumptions:** same signed estimates and classical prime Weil input as in the two parent notes. Only the combined path uses the F sieve input, Iwaniec 1980 Theorem 1 as transcribed in F §A. The other path uses the elementary Selberg square given below. Both exception estimates use the low-mass variance and powers of #64 and the near-top tail in #71 II.
- **Dependencies:** dual-shifts at ac2776a44cb3738b4a13cbe69aeec85a2c7d9827 (D), determinant-shifts at 9f1d9875731ceaeaef250f6580958a45cf7f5dba (K-shift). The combined profile additionally uses F below .68, the classical Montgomery–Vaughan Brun–Titchmarsh inequality for small t and weighted Mertens. The Selberg-only path instead uses docs/hooley-large-residue.md §9 (H++). Source conventions are exactly those of K-shift.

## Statement

For 5/3<=K<=1.68 write F0=1-K/6-t/2. As in the parent notes, level lambda means the uniform upper profile 2/lambda for the log-weighted prime dyad count, in units P log(2)/log P.

1. On [.82,.9045] the proposed linear sieve level is F0+.001+.028(t-.82).
2. With the ordinary Selberg square alone one can take F0+.008+.03(1.68-K)-.375(1-t) on [.98,1-tau] for any fixed tau>0. At K=5/3 the improvement over F0 tends to .0084. In the limit this gives 2/(2/9+.0084) instead of 9, without using Iwaniec's factorization.
3. At K=5/3 the combined cost without FA from .5 to 1 is below 2.98092, still above the required 7/6. For comparison, the piecewise Brun–Titchmarsh and F baseline gives 2 log(9/8)+4 log 2, about 3.00815. These are upper bounds on normalized log mass, not exact costs of the primes.

4. Adding FA lowers the proposed combined cost to <2.92763 and forces a prime factor above P^.75002 on a positive proportion of actual rows, uniformly for 5/3<=K<=Kmax<2. See the separate proof below for the precise inputs and multiplicities.

## Proof or derivation

Keep the proof of K-shift §§1–4 through the expansion of the y square, now with r periods of product M. Write lambda=F0+Delta with Delta as in each statement. In case 1 take r=3, sigma=1-t-eta and periods s, a_1, a_2/g. In case 2 take r=2, sigma=0, s=S=1 and periods a_1, a_2/g. In both cases set

    rho=lambda-sigma,   loss=1-t-sigma,   xi=eta/10,
    u0=lambda+rho+t-1+xi,     j0=K+u0-2t,
    G=6 Delta+.000030              (case 1),
    G=6 Delta+.000030+2 loss       (case 2).

Use eta=10^-5 in case 1 and eta=min(10^-5,tau/2) in case 2. The diagonal saves (loss-xi)/2. With the dyadic losses a,b from K-shift §4, R/H<<P^(loss+b), and the multiplicity argument (3) costs exactly the same factor as before with eta replaced by loss. Four times the excess exponent in (7) becomes

    6 Delta+2 loss+5 xi-3b-a-e0.

Use e0=0 and the trivial bound when a>=G. Otherwise set e0=G-a and take shift counts floor(P^(2^i e0)) for i=1,...,r. The periods multiply to M even for the three-shift case. Integrating derivative r+2 of the phase over the shifts shows that the final oscillation scale in K-shift (5) is now

    Fstar = n product_i H_i / (Q U^(r-1))

times |y_1-y_2|/J and the fractions of maximal shifts. The normalized second derivative bound is raised to 1/2^r by successive Cauchy, exactly as in D §4, with U as the interval length. One needs

    P^(2^(r+1) e0) << Fstar << U² P^(-2^(r+1) e0).

Restoring the spacing ratio gives the integrable kernel (J/|y_1-y_2|)^(1/2^(r+1)), so no new cost appears in (4). Since the exponent of Fstar is K-t-(r-1)(u0-a)+(2^(r+1)-2)e0, it suffices that

    u0>rho+2^r G,    j0>G,    K-2rho-sigma-t>.20,
    (r+1)u0>K-t+(4*2^r-2)G,     K-t-(r-1)u0>2G,
    u0>sigma+2G     (case 1 only).

These conditions persist with u0,j0,G each decreased by a, except that the stationary inequality does not involve them. The rational script checks the affine corners with minimum slack >.005. K-shift (7) then has off-diagonal saving at least .00000125 before divisor losses. All these checks concern signed weights; the original sieve sign is not recovered after Cauchy.

Case 1 now uses F §A. For case 2, let z=P^(lambda/2) and majorize prime labels above z by a square of a divisor sum over odd squarefree d<=z, with weight one at d=1. For coefficients l_d the density quadratic form is sum_k phi(k) y_k², y_k=sum_(k|d) l_d/d. Set y_k=mu(k)/(phi(k) Gz) on that support, Gz=sum_(odd k<=z) mu(k)²/phi(k). Inversion gives l_1=1 and |l_d|<=d/phi(d). The Dirichlet series for Gz divided by zeta(1+s) has an absolutely convergent Euler product in a neighborhood of zero, of value 1/2 at zero (only the factor at 2 differs from one there). Convolution with the harmonic sum gives Gz~(log z)/2. Thus the main term for each prime q is asymptotically (P/(2q))/Gz=2P/(q lambda log P) up to the plateau integral. Grouping by lcm produces odd squarefree a<=P^lambda with coefficient bounded by a divisor power, admissible in the signed argument with s=1 since this costs P^o(1). Small prime labels and q dividing N are negligible as in D §6.

For the combined cost use the following profile at K=5/3.

| Range | Level in the denominator of 2/lambda |
|---|---|
| .5 to 5/9 | 1-t by Brun–Titchmarsh |
| 5/9 to .68 | F0 by F |
| .68 to .82 | first seven cells of D |
| .82 to .9045 | case 1 above |
| .9045 to 1 | K-shift profile |

Integrate each affine denominator exactly by logarithms. At the left interface use BT for an arbitrarily small right neighborhood of 5/9 if necessary. At the top take compact limits and #71 II as in K-shift §6. The checker uses the alternating log series through degree 31 on arguments 1+x with 0<=x<1, yielding 2.980914831 as an upper bound rounded up. The continuous value describes the limiting profile at K=5/3, including sequences of exponents tending to that endpoint from above. For the latter, first work on compact interiors and then take limits.

## Quantitative gain (or quantified obstruction)

The K-shift exception exponent .809 uses the linear sieve input. Independently, case 2 and H++ on [.91,.98] give a version with exponent .82 without that input. Write h(t)=(5-K-2t)/6 and z(t) for the case 2 level. The top cost is

    6 log(h(.91)/h(.98)) + 16 log(z(.98)/z(1)).

Its gap below K-.91 exceeds .0017 at both endpoints by the rational checker, hence on the entire K band by concavity. Use H++ on compact cells with upper K endpoints then refine the partition, or use its uniform proof with the actual K. With the same #64 lower-mass tolerance .0004 and the same #71 tail as in K-shift §6, at least .0004 P/log P rows have a factor >P outside O(H0 log²(P)/P + P^.82 log P) exceptions in a progression as defined there. The Selberg option is useful if one withholds the linear sieve input.

## Passing three quarters for actual prime factors

**Additional inputs.** Use the pointwise FA proposal in [#31](https://github.com/paulbado/Goldbachproof/pull/31) at 6f6e63acdb169a19fd263f33ec91a1b8676f62bc and its audit with [#33](https://github.com/paulbado/Goldbachproof/pull/33), and D only on [.72,.76]. The sieve reference check here relies on the scan report in #31. For small primes use the pointwise part of [#64](https://github.com/paulbado/Goldbachproof/pull/64) §4 as detailed below. Neither the determinant-shift estimate nor an exceptional-set argument enters the three-quarters deduction. The internal multiplicity conclusion also uses [#71](https://github.com/paulbado/Goldbachproof/pull/71) II.

**Proposed consequence.** Fix 5/3 <= Kmax < 2. Uniformly for all even N with 5/3 <= K=log N/log P <= Kmax, at least

    .000009 P/log P

distinct odd primes ell<=P have N-ell divisible by a prime q>P^.75002 for sufficiently large P. Under the additional badness assumption that all these rows (the full odd prime family) have only prime factors <=P, at least .000006 P/log P deficient rows have such a prime q<=P^(.9999999) shared by at least .00001 P/(q log P) deficient rows within the same collection. Deficiency means the absence of a prime power dividing just this row. In particular the corresponding cofactors (N-ell)/q for each retained q occupy an interval of length at most P^.24998.

**Budget calculation.** Put v=.75002, c=20/27-(14/3)(.00275). On 5/3<=K<=1.68 take the following fixed partition for the denominator of the first-power bound.

| Interval | Denominator |
|---|---|
| .5 to c | A=(14-K-10t)/14 by FA |
| c to .74 | F0+.00275 by D |
| .74 to v | F0+.00230 by D |

At K=5/3 the first switch is exactly at equality. If I(K) denotes the integral of 2 divided by this denominator over the three intervals, then

    I(K) = (14/5) log(A(.5)/A(c))
           + 4 log((F0(c)+.00275)/(F0(.74)+.00275))
           + 4 log((F0(.74)+.00230)/(F0(v)+.00230)).
    7/6 - I(5/3) > .000021.

The companion script uses rational upper bounds from odd alternating log sums of degree 61 or 31. At v=.75003 the same numerical profile would already overspend. For comparison the earlier FA and F envelope, switched at 20/27, exceeds 7/6 even at .75 by more than .000484, certified with even log truncations. Over the full interval [.5,1] at K=5/3, continuing D to .82 then using cases 1 and K-shift as above gives the stronger total profile cost <2.92763, compared with 2.95230 for FA and F.

All denominators through v exceed .34 on this K range and have absolute K slope at most 1/6. Thus I'(K) <= (v-.5) 2/(6·.34²) < .73. The gap K-.5-I(K) is increasing. For 1.68<=K<=Kmax instead use FA alone through v. Now the gap

    K-.5-(14/5) log((9-K)/(14-K-10v))

is concave by integrating the convex reciprocal level. Its endpoint values at 1.68 and 2 both exceed .009 by the same rational check. The value 2 here tests only the algebra. We require a fixed Kmax<2 in the arithmetic argument.

**From budgets to rows.** Write L=log P. The total logarithm of the product of N-ell is (K+o(1))P by the prime number theorem. For a prime q dividing N only ell=q is possible, and all powers for all such bases together cost O(L²). For the other q the contribution with exponent j>=2 and q^j<=sqrt P is O(P/L) by Brun–Titchmarsh and convergence of sum_q log(q)/(q-1)². Above sqrt P through N use P/q^j+1. The first term gives o(P) by the convergent series tail and the ones give O(sqrt(N) L²)=o(P) uniformly.

For first powers q<=sqrt P, apply [Akbary–Hambrook, Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730) with x=P, Q1=L^10 and Q=sqrt(P)/L^10 to the primes Q1<q<=Q. Their least prime factors exceed Q1. The summed maximal reduced-residue count error is O((P/L^10+sqrt(P)Q+P^(2/3)sqrt(Q)+P^(5/6)L)L^(9/2))=o(P/L). Prime Mertens and PNT give main mass at most (.5+o(1))P after log weighting. The two omitted end intervals cost O(P log L/L) by Brun–Titchmarsh and prime Mertens.

From .5 to v sum full dyads as a Riemann sum. For FA keep a fixed positive level slack and stay above .5+epsilon, bounding the omitted interval by Brun–Titchmarsh with cost O(epsilon) in units of P. A partial boundary dyad can be covered on either side using a full dyad of cost O(P/L) by the local bounds or Brun–Titchmarsh. Send the level slack and epsilon to zero after taking the limsup. FA needs q larger than the sieving primes, which holds since A/2<t, even where A>t. We obtain first-power mass above v at least (.000021-o(1))P. Each row contributes at most 2L, proving the first conclusion.

Under badness take tau=10^(-7). The top tail above P^(1-tau) costs at most (2 tau/.039+o(1))P by #71 II. Discard only the top incidences so that smaller factors in the same row still count. For deficiency, at most one row per prime can have a private power at that prime, since its valuation must be strictly largest. Thus primes <=P^(1-tau) account for o(P/L) nondeficient rows. For primes above this cutoff, use the following stronger count. For any fixed 0<delta<tau, the primes through P^(1-delta) account for o(P/L) rows by the same argument and those larger account for at most (2 delta/.039+o(1))P/((1-delta)L) by #71 II. Sending delta to zero proves that all nondeficient rows together cost o(P) in row log mass.

Finally discard every remaining prime q in the band with fewer than .00001 P/(q L) incident deficient rows. By weighted prime Mertens this costs at most (.00001(1-v)+o(1))P in log mass. The residual coefficient exceeds .000012. Its incident rows number at least .000006 P/L and each retained prime keeps all its deficient neighbors. The cofactor interval has length at most P/q. This proves the internal multiplicity claim.

## Numerical stress test of the stationary step

With `--rows` the rational checker also exhausts 273,316 pairs with odd prime P<=1024, N even and P^(5/3)<=N<=P^(42/25). Integer powers certify endpoints and the strict factor cutoff. The smallest observed normalized count (number of qualifying rows times log(P)/P) was about .654 at P=11, N=56 with three qualifying rows. No zero count and no bad family occurred. The internal multiplicity implication therefore had no bad instance to test. These finite data give no asymptotic threshold.

The NumPy companion stationary-audit.py compares the original integer q sum directly with its leading dual approximation in D (3)–(4), with a smooth bump on [1,2]. It does not use reciprocity to compute the original sum. For x=q/Q, w(x)=exp(1-1/(1-(2x-3)^2)) inside that interval, the leading amplitude at z=y/J is w(1/sqrt(z))/(sqrt(2) z^(3/4)), with phase correction sign(B)/8 in turns. Across 720 cases of both signs with M in {15,21,35,77,105}, the maximum absolute error divided by sqrt(Q J) went from .03796 or less at Q=100 to .000730 or less at Q=3200. Every sampled error on this scale was below 5/V. This is a finite check of signs, scaling and nonunit handling. The asymptotic proof in D does not use a numerical error constant of 5.

## First unsupported estimate / gaps

Even the improved combined cost exceeds 7/6 by about 1.761. The threshold .75002 still leaves room for factors between P^.75002 and P. The estimates do not exclude any designated bad height. The exception bound can exceed the size of a single critical rank class. Neither numerical P0 nor analytic Lean formalization is supplied.

## Next action

Cross-check the determinant Cauchy in the parent note first. Any further improvement of this profile needs to be compared with the actual low-mass budget, especially at intermediate t.
