# Mur II. A weighted mean square for the small-conductor mixed box

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** #1, collective deficits / Cycle 3 AP2 / estimate (28)
- **Status:** proposal. Power saving on two previously uncovered mixed boxes. Quantified residual loss on the referee's box. No claim of SP3 or Goldbach.
- **Assumptions:** Elementary Dirichlet mean squares proved below, Poisson summation, second derivative integral estimate proved below, [Heath-Brown Th. 1](https://arxiv.org/pdf/1601.04493) for the centered supremum.
- **Dependencies:** [API run 51148832790](https://github.com/paulbado/Goldbachproof/actions/runs/51148832790), artifact 17587256208, proposal §§4.5, 6.3 and audit §3. The following local inequality is independent of the rest of the API argument. Retain the auditor's condition f h_d divides d before any hybrid large sieve in the large-conductor application.

## Statement

Use Q=P^t, R=P^u, B=P^beta, T=P^v up to bounded factors, beta=5/3-t-u, v=2/3 or 2/3+.0001. Let

    A_X(y) = X^-1 sum_(n~X) a_n n^(-iy),   |a_n| <= P^o(1),

for X=Q,R. This allows arbitrary prime-supported log weights and Dirichlet characters. For a primitive character chi modulo f<=P^.0001 and any positive integer h coprime to f put

    b(y)= B^-1 sum_(h|n) chi(n) W(n/B) n^(-iy)
         - 1_(f=1) (h B)^-1 integral W(x/B) x^(-iy) dx

with fixed smooth W compactly supported in (1,2). The letter b denotes the centered polynomial, not an integer cofactor. Define I=integral_(-T)^T |A_Q A_R b| dy. For u>v>t>v/2 and .21<=beta<=.31 we obtain, for fixed integer m>=2 and s>0,

    I <= P^(max(-.0015, (v-t-2s)/2,
           (v/2-t+max(0,v-m beta)+(2m-2)s)/2) + o(1)).            (A)

The three checks at K=5/3 are as follows.

| t | u | beta | m | s | conclusion at v=2/3 |
|---|---|---|---|---|---|
| .55 | .90 | 13/60 | 3 | 19/360 | loss 1/180 |
| .56 | .88 | 17/75 | 3 | 1/18 | saving .0015 |
| .55 | .82 | 89/300 | 2 | .065 | saving .0015 |

Both savings persist at v=2/3+.0001. They absorb summing the small conductors. Both are genuinely mixed Q<T<R. On the requested first box the separate prime mean squares cost 7/120 in the exponent before exploiting b. Formula (A) lowers this to 1/180 at the original height. A strict saving there is still missing.

## Proof or derivation

### 1. Moment and pointwise inputs

Integrating a squared polynomial of length comparable to X gives at most O(T+X log(2X)) times its coefficient squared norm. Indeed the off-diagonal integral has modulus at most 2/|log(n/k)|, bounded by O(X/|n-k|), and one sums by the arithmetic-geometric mean inequality. In particular the R mean square is P^o(1) and the Q mean square is at most P^(v-t+o(1)).

Raising the uncentered cofactor sum to power m gives coefficients bounded by B^(-m) P^o(1) by the fixed divisor bound, uniformly in h,chi. The subtracted continuous term decays as O_A((1+|y|)^(-A)/h) by integration by parts. Therefore

    integral_(-T)^T |b|^(2m) <= P^(max(0,v-m beta)+o(1)).           (B)

Also sup |b| <= P^(-.0015+o(1)). For h>P^.01 use O(1/h+1/B). Otherwise put Y=B/(h f)>=P^.1999 up to constants. When |y|<=P^.15 compare each progression modulo f in the variable n/h with its integral. The total normalized error is O((1+|y|)/(hY)) by variation. The main term cancels by character orthogonality or is exactly the subtracted integral. For larger |y| the sixth derivative of the log phase on each progression has absolute size comparable to |y|Y^-6 and constant sign. Apply Heath-Brown Th. 1, conjugating if necessary, then partial summation. The relative savings in P-exponents, before epsilon, are at least

    (6*.1999-v)/30,    .1999/30,    .15/90.

All exceed .0015. Summing over f classes and normalizing costs fY/B=1/h. The continuous term at high frequency is negligible.

### 2. Use the cofactor as a weight in the Q mean square

By Cauchy against A_R it suffices to bound integral |A_Q|² |b|². The set |b|<=P^-s costs P^(v-t-2s+o(1)) by the Q mean square. On its complement put dmu(y)=|b(y)|² dy, restricted to that set in [-T,T]. Then

    mu(total) <= P^((2m-2)s+max(0,v-m beta)+o(1))                  (C)

by (B). Use the map from square-summable coefficients to L²(mu) given by

    (Ux)(y)=Q^(-1/2) sum_n x_n V(n/Q) n^(-iy),

with V smooth compactly supported on the positive axis and equal to 1 on [1,2]. Take x_n=a_n/sqrt(Q) on the Q box, zero elsewhere. Its squared norm is P^o(1). The kernel of U U* is K(y-z), where

    K(d)=Q^-1 sum_n |V(n/Q)|² n^(-id).

Uniformly for |d|<=2T,

    |K(d)| << (1+|d|)^(-2) + sqrt(T)/Q.                           (D)

Indeed apply Poisson at scale Q. For |d|<=cQ with sufficiently small fixed c, all nonzero frequencies decay as O_A((Q|j|)^(-A)) by integration by parts on the fixed support, and frequency zero decays as O_A((1+|d|)^(-A)). For |d|>cQ there are O(|d|/Q) frequencies |j|<=C|d|/Q. Each integral is O(|d|^(-1/2)) since the second derivative of the phase -d log x - 2pi j Q x is comparable in absolute value to |d|. This last bound follows by discarding the interval where the first derivative is <=sqrt(|d|) in absolute value, of length O(|d|^(-1/2)), and integrating by parts on the two monotone tails. Frequencies outside this range again decay rapidly. This proves (D), with no pointwise estimate for a prime polynomial.

The norm of U U* is bounded by the supremum of the absolute kernel row integrals against mu, by symmetry and 2|xy|<=|x|²+|y|². The decaying part in (D) costs O(sup |b|²) and the rest costs O(sqrt(T) mu(total)/Q). Substitution of (C) and taking square roots proves (A). This order of Cauchy avoids paying the full short-Q mean square on the large values of b.

For the small-conductor sum of the audit, at fixed f sum over at most f primitive characters and use sum_(f|d,d<=D) tau(d)^A/phi(d) <= P^o(1)/f for polynomial D. There are P^o(1) inclusion-exclusion divisors per d because N and d are polynomially bounded. Uniformity in h permits this step for (A). Thus the two successful boxes retain exponent at most -.0014+o(1) for the weighted small-conductor sum. This last argument uses a pointwise bound per h. It would not justify changing coefficients within the large-conductor hybrid sieve.

## First unsupported estimate / gaps

For t=.55,u=.90,v=2/3 the positive exponent is the optimum of this particular moment split. To force both variable terms negative requires s>7/120 and

    max(0,v-m beta)+(2m-2)s < t-v/2 = 13/60.

At s=7/120 the left side is 7/20 for m=2, 1/4 for m=3 and at least 7/20 for m>=4. Even interpolation between moments cannot beat their minimum at a fixed threshold. At s=19/360 the m=3 line equals the decreasing line at 1/90 before taking square roots, and all other integer moments give a weakly worse line there. This gives a loss certificate for the bound (A), not a lower bound on I.

## Quantitative gain (or quantified obstruction)

A direct target for the missing mixed box is a saving greater than 1/30 in the exponent of the off-diagonal kernel row integral relative to the crude estimate at s=7/120, with a little slack to increase s. Alternatively the same improvement in (C) would suffice. Neither is asserted. The successful boxes persist in open neighborhoods by strict inequalities, with a slightly smaller saving. They do not cover the full triangle or imply the aggregate SP3 estimate.

## Next action

Estimate shifted correlations between the smooth kernel K and the large-value set of b, retaining their common Mellin variable. The companion exact script verifies the scalar optimizations and tests the weighted Schur inequality on finite complex matrices. These tests do not settle the analytic estimates.
