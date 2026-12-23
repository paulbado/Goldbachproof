# Mur II. A .456 gap for every step by exact Fourier energy

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic exceptional runs and complementary bands
- **Status:** proposed proof for independent audit. No prescribed-height exclusion, explicit P0 or proof of Goldbach.
- **Assumptions:** ordinary PNT and Mertens, elementary divisor estimates, finite orthogonality, Parseval and Poisson summation with fixed smooth functions.
- **Dependencies:** [#91 (4)](https://github.com/paulbado/Goldbachproof/blob/19fce72b9e65c1821f0f6d6d3b7c4c372c4bd64f/research/proposals/chatgpt-2026-12-23-local-energy.md) for elementary sampling, [short-steps §§1,4](https://github.com/paulbado/Goldbachproof/blob/dd251e5108a0b0f3505552d0c48b35d9c3b84074/research/proposals/chatgpt-2026-12-23-short-steps.md) for the setup and determinant sieve, and [endpoint-mode §§1–3](https://github.com/paulbado/Goldbachproof/blob/098de9a3695063ab10201ae429aa5665cc884213/research/proposals/chatgpt-2026-12-23-endpoint-mode.md) for the moving cutoff, shared main term and higher powers. This replaces the entire low-frequency argument of all-steps, including both Dirichlet approximations and the prime exponential sum estimate.

## Statement

Fix real Kmax>5/3 and 0<h<1. Let P tend to infinity through primes, L=log P, I the set of odd primes at most P, M=|I|. For even N let V(N) count labels l in I such that N-l has a prime divisor strictly above P. Such a prime cannot divide two different rows at that N. Put

    a=(1+h)/2,      C=a+2 log(a/h).

For every positive even step D and every progression n+iD (0<=i<H) of H>=ceil(P^h) even integers contained in [P^(5/3),P^Kmax], uniformly,

    mean_i V(n+iD) >= (1-3C/5-o(1)) P/L.                              (1)

In particular the following pairs (h,c) give a lower bound c P/L for sufficiently large P.

| h | a | c |
|---|---|---|
| .455 | .7275 | .0003 |
| .456 | .728 | .0018 |
| .492 | .746 | .0529 |

At h=.456 no such progression can consist solely of heights with V<=.0014 P/L. This includes consecutive even heights and any further fixed or varying congruence restriction that still gives a progression with enough terms. The number of terms, rather than the span in N, is bounded here.

## Proof or derivation

### 1. Use the full second moment at each prime

Let e(x)=exp(2 pi i x), A(x)=sum_(l in I) e(-l x), F(x)=sum_(0<=i<H) e(ix)/H. On a clipped prime dyad Q<q<=2Q with q not dividing D, the discrepancy in the mean first-power log mass from M sum_q log(q)/q equals

    sum_(q,1<=r<q) (log q/q) e(nr/q) A(r/q) F(Dr/q).

Write H=vq+b, 0<=b<q. Exactly b residues occur v+1 times and the rest v times among Di modulo q. Orthogonality after removing r=0 gives

    sum_(1<=r<q) |F(Dr/q)|²
       = q [b(v+1)²+(q-b)v²]/H² - 1 = b(q-b)/H² <= q/H.               (2)

This is valid even at q<H. The omission of q|D is essential, since for H=q and q|D the left side is q-1 while b=0. Such primes contribute o(P) by short-steps §1, using only log D=O_Kmax(L).

The fractions r/q have spacing at least 1/(4Q²). By the elementary sampling inequality (4) in #91, the sum of the squared moduli of A on these points is O((P+Q²)M). Combining with (2) by Cauchy gives a bound on the absolute discrepancy of

    O( L sqrt((P+Q²) M/H) ).                                         (3)

Indeed the second sum of squares is at most O(Q²/H). There is no cost involving D or n. No pointwise bound on A is needed. Fix 0<s<min(h,1-h)/20. For Q<=P^(a-s) the bound (3) is O(L(P^(1-h/2)+P^(1-s))). Thus the mean first-power mass through P^(a-s) is (a-s+o(1))P by PNT and partial summation.

### 2. The remaining sieve levels

For P^(a-s)<=Q<=P use t=log Q/L and lambda=1+h-t-3s. Then

    0<h-3s<=lambda<=a-2s<1,    lambda-t<=-s.

In particular Z=P^lambda<Q, so q cannot divide any lcm d<=Z. Majorize integer labels with the fixed smooth function W0 of short-steps §4. For signed residues k=dr and y=Dr modulo q, r nonzero, the nonzero determinants Dk-dy have boundedly many possible prime divisors q for each d,k,y. The label sum including 1/q is O(1/|k|), the height factor is O(q/(H|y|)). Their total after the Selberg square is bounded by

    P^o(1) Q Z/H <= P^(1-3s+o(1)).

For zero determinants through q<=P exp(-sqrt L), restrict the squarefree sieve indices to gcd with D at most exp(sqrt L/8). By endpoint-mode §1 the deletion costs o(1) in the denominator, and the sum of the nonzero Fourier modes with zero determinant is negligible by smooth decay with the retained 1/d. The zero frequency therefore gives the upper profile 2/lambda after shrinking the smoothing. For the final O(sqrt L) dyads restrict the indices to be coprime to D. By endpoint-mode §2 the entire zero determinant, including r=0, has a common coefficient X0/d up to arbitrary power error, |X0|=O(P). Its cost after summing the square is O(P log L/L) per dyad. Split any dyad at the moving cutoff. Prime labels below sqrt Z cost O(sqrt Z L) per dyad. All these estimates are uniform since h is fixed away from 0 and 1.

Integrate the interior profile, let s decrease to zero, and use the higher-power argument of endpoint-mode §3. In that argument choose the fixed tail width tau<1-a. The first-power tail costs O_h(tau) in units of P, so higher powers are negligible as tau decreases to zero. This yields a limiting upper bound on the mean log mass of factors at most P, with multiplicities, divided by P of

    a + integral_a^1 2 dt/(1+h-t) = C.

At each height the M-V(N) rows supported on bases at most P each cost at least (5/3)L+log(1-P^(-2/3)) in log mass. Since ML/P tends to one, this proves (1).

### 3. Low-frequency extension to arbitrary scattered heights

There is a separate extension of the first part only. For nonnegative probability weights w on arbitrary distinct heights in the same band with sum w_N²<=P^(-h), put B(x)=sum_N w_N e(Nx). Then

    sum_(q,1<=r<q) |B(r/q)|² <<_Kmax Q² P^(-h) + Q L.

Indeed add back r=0, apply orthogonality and charge distinct pairs only to primes dividing their nonzero difference. There are O_Kmax(L) such primes per pair. The diagonal costs at most 4Q² sum w_N². Consequently the analogue of (3) has an extra term

    O_Kmax( L sqrt((P+Q²) M L/Q) ).

For L^10<=Q<=P^(a-s) this sums to o(P) by geometric summation, using a<1. The omitted primes through L^10 contribute o(P) pointwise by the reduced-class sieve of [#84 §2](https://github.com/paulbado/Goldbachproof/blob/3f3eaa7e52672d728faa23fd7d9404596362eb0b/research/proposals/chatgpt-2026-12-23-rank-determinant.md) and Mertens, with at most one label in a nonreduced class. Thus the same averaged first-power cutoff holds for scattered heights regardless of their diameter in the polynomial band. Only §2 still needs a complete progression.

## First unsupported estimate / gaps

For arbitrary scattered exceptions (2) need not hold and the geometric bound q/(H|y|) in §2 is missing. The collision estimate in §3 controls the lower range but supplies no high-modulus replacement for that geometric bound. At H=1 the high-modulus level vanishes at the endpoint. No individual exceptional height is ruled out.

## Quantitative gain (or quantified obstruction)

This improves the all-step gap from .492 to .456 at the original witness threshold and to .455 at a smaller one. The existing .329 result of #84 remains stronger near step P at its threshold. The companion checks rational log bounds for the table and the negative budget at .454, 5,000 exact energy identities and 2,877,258 minimal windows in seven finite blocks. The smallest normalized mean in the scan was .510900 at P=29, n=356, D=6, H=5. These checks are finite. No Lean verification of the analytic proof is claimed.

## Next action

Test the restricted Fourier energy of scattered exceptions on the high dyads while retaining the common coefficient in the final strip. An estimate for a single prescribed height would need a further input.
