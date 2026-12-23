# Mur II. A lower bound on deficient exact doubles by convex interpolation

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, simultaneous deficits on the band through 12/7
- **Status:** proposed corollary subject to independent audit of the analytic inputs. No deterministic exclusion.
- **Assumptions:** [Akbary–Hambrook, Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730), PNT, Mertens, [H++ §9](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md), plus the AP2 and AP3 inputs below.
- **Dependencies:** [#89 wide core](https://github.com/paulbado/Goldbachproof/blob/25100424d33dc983393841ee4b71008e22a5ad62/research/proposals/chatgpt-2026-12-23-wide-core.md) §§1–2 including (3), [AP3](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md) (2), [#90](https://github.com/paulbado/Goldbachproof/blob/a7dd6d9eac22286e477173ed1f98268413be419d/research/proposals/chatgpt-2026-12-23-wide-pair.md) (1) only on u>v. The extra subtraction for semiprimes is unnecessary here.

## Statement

Let P tend to infinity through primes. For every even N with k0=5/3<=K=log N/log P<=12/7=k1, let the rows be N-l for odd primes l<=P. A deficient row has no prime power dividing it alone. Assume at most .005 P/log P rows have a prime divisor above P. For sufficiently large P the number of deficient rows with exactly two distinct prime divisors in (sqrt(P),P] is strictly greater than

    (.302 + .68 (K-5/3)) P/log P.                                        (1)

The assumption holds in particular at any height with no witnesses above P. The lower coefficient is .33438095... at 12/7. The statement is uniform in the individual height.

## Proof or derivation

Use log(P)/P as count normalization. Put a=.912, d=.018, v=K-1, s=v-d, h=K-1.5, C=4/(2-K). For an exact double with prime exponents t<u use weight w=min(t,a)+min(u,a)-a. By #89 wide core (3), total normalized weight is at least F(K)-o(1), where

    T=C(log(1+2h)-2h+2h²)/12,     H=integral_a^1 12(x-a)/(x(5-K-2x)) dx,
    F=K-.5-a-H-(1-a)T-C h³/9-.005(K-a).

In brief, the log mass above sqrt(P) is >=K-.5-o(1). Charge a per row plus H for all top tails, K-a extra per witness, and 1-a plus the triple excess per triple. What remains on each double is w. Exact doubles have no witness since K<2. These are the only global assumptions on the mass and the triple and marginal estimates used below.

To convert weight into count, charge s per double plus (w-s)_+. Here t<=K/2<a. The correction requires t>s and t+u>a+s, hence u>(a+s)/2>v, since a-d>v. The multiplier of #90 on this region is exactly one, even for t between s and v. This is the extension beyond the high-high test used previously. If M is the normalized count of exact doubles, then

    s M >= F(K)-C J(s)-o(1),
    J(s) = integral_0^1 integral_0^max(0,min(u-s,1+d-u))
             (x+min(0,u-a))_+ / ((s+x)u) dx du.                          (2)

Indeed substitute t=s+x into t<=u and t+u<=K. The integrand vanishes for u<=s, with its value at zero taken as zero. The moving continuous correction in #90 can be used uniformly by compactness or the dyadic-cell formulation.

**Convexity of J.** Fix u and set g(x)=(x+min(0,u-a))_+. Until the upper limit becomes zero, differentiation in s gives, after multiplication by u,

    -integral_0^m g(x)/(s+x)² dx - 1_(m=u-s) g(u-s)/u,

away from the switch of m=min(u-s,1+d-u). The first term increases as s grows. The second increases when active, since g is nondecreasing. At the switch from the fixed limit to the moving limit the derivative can jump down. This jump must be included in the integral over u.

For clarity, write z=(1+d+s)/2=K/2. The boundary term of J' is
    - integral_s^z g_u(u-s)/u² du,     g_u(x)=(x+min(0,u-a))_+.
Since z<a and s<a this is
    - integral_((a+s)/2)^z (2u-s-a)/u² du.
Its derivative is
    2/(a+s) - 1/z - (1+d-a)/(2z²)
    = (1+d-a)² / (2(a+s)z²) >= 0.
The other term of J' increases by the preceding monotonicity, with no switch jump since m is continuous. Differentiation under the integral is justified by bounded one-sided derivatives on u>=min s and the switch sets have measure zero. Thus J is convex. The claim relies on integrating the jump, not on pointwise convexity at fixed u.

### Endpoint certificates

F is concave since H, T and C h³ are convex. For T use that log(1+2h)-2h+2h² is nonnegative, increasing and convex. The following are strict upper bounds.

| K | J | H | T |
|---|---:|---:|---:|
| 5/3 | .001124 | .034413 | .009905 |
| 12/7 | .000867 | .035634 | .023265 |

The companion verifies J using mesh 1/21000. Include all cells meeting the region, bound the numerator at the upper corner and the two denominator factors at the lower corner. H uses the increasing integrand and mesh 1/1050000. Each summand is rounded upwards in integer arithmetic. T uses 31 terms of the alternating upper sum for the logarithm.

Put theta=21(K-k0). Use the lower chord of F with these upper costs and the product of the **two separate upper chords** for C and J. At each endpoint the resulting lower bound for

    F - C J - s (.302+.68(K-k0))

exceeds .000045. The interpolating lower bound is quadratic in theta with second-degree coefficient

    2(.001124-.000867)-.68/21² < 0,

so the endpoint checks suffice. This proves the desired strict margin for all exact doubles.

Finally for fixed small tau>0, #89 wide core (1) charges the rows containing a prime above P^(1-tau) in this window at most 9.6 tau+o(1). Each prime below that cutoff can witness a private power on at most one row by uniqueness of a strict maximal valuation. Hence the count of nondeficient exact doubles is o(P/log P) by first taking P large, then tau to zero. This proves (1).

## First unsupported estimate / gaps

The first open step is to contradict the lower bound at a single height. No upper bound at this scale for the same exact doubles follows from the pair cap used in (2). No finite threshold is certified.

## Quantitative gain (or quantified obstruction)

The previous lower coefficient .3003+.44(K-5/3) increases to .302+.68(K-5/3) on this shorter band. At 12/7 the gain exceeds .0131. This is a necessary consequence of very few witnesses. It does not establish that such heights occur.

## Next action

Test whether cofactor labels in the region u>v and v-.018<t<v can satisfy the simultaneous degree conditions in #89 while keeping enough mass elsewhere.
