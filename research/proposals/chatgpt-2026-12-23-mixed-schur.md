# Mur II. A weighted mean square for the small-conductor mixed box

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** #1, collective deficits / Cycle 3 AP2 / estimate (28)
- **Status:** proposal. Revision 2. Power savings on two mixed boxes and, for the smooth prime weights, on the referee’s box itself. No claim of SP3 or Goldbach.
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

Both savings persist at v=2/3+.0001. They absorb summing the small conductors. Both are genuinely mixed Q<T<R. On the requested first box the separate prime mean squares cost 7/120 in the exponent before exploiting b. Formula (A) lowers this to 1/180 at the original height. For arbitrary coefficients a strict saving there is still missing. For the actual smooth prime polynomial see (E) in Revision 2 below.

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

A direct target for the missing mixed box is a saving greater than 1/30 in the exponent of the off-diagonal kernel row integral relative to the crude estimate at s=7/120, with a little slack to increase s. Alternatively the same improvement in (C) would suffice. Neither is asserted for arbitrary coefficients. Revision 2 takes another route for prime weights. The successful boxes persist in open neighborhoods by strict inequalities, with a slightly smaller saving. They do not cover the full triangle or imply the aggregate SP3 estimate.

## Next action

Estimate shifted correlations between the smooth kernel K and the large-value set of b, retaining their common Mellin variable. The companion exact script verifies the scalar optimizations and tests the weighted Schur inequality on finite complex matrices. These tests do not settle the analytic estimates.

## Revision 2. A power saving on the referee's box for the actual prime polynomial

The obstruction in (A) concerns arbitrary coefficients. Use the arithmetic structure of the longer prime sum. At t=.55, u=.90, beta=13/60 and v=2/3+.0001, assume

    A_R(y) = R^-1 sum_(p prime) (log p) W_R(p/R) chi(p) p^(-iy)

with fixed smooth W_R supported in (1,2), and retain the same hypotheses on A_Q, b, f and h. Then the proposed improvement is

    integral_(-T)^T |A_Q A_R b| dy <= P^(-.0015+o(1)).             (E)

This is precisely a local saving for the smooth prime polynomial of (28), also valid with f<=P^.0001 after insertion of the auditor's h restrictions as above. Summing the small conductors leaves -.0014+o(1). As usual constants may depend on the smooth cutoffs. Removing prime divisors of N from A_R costs O(log(N) log(R)/R) pointwise when N is polynomial in P. The arbitrary coefficients of A_Q still allow those deletions.

### 3. Splitting the longer polynomial

For |y|<=P^.15 take the supremum of b and the two ordinary mean squares on that shorter range. This gives (E) there. On the rest we can replace the prime sum by a von Mangoldt sum. Prime powers of exponent at least two cost O(R^(-1/2) log² R) pointwise. Integrated against |A_Q b| this costs at most

    P^(-.45 + v/2 + (v-.55)/2 + o(1))

by Cauchy and the trivial bound for b, which suffices.

Here is the precise Heath-Brown identity used, with its proof. Let M be the Möbius function truncated at (2R)^(1/5), let 1 be the constant arithmetic function, and let e0 be the convolution identity. The function e0-M*1 vanishes up to the truncation. Therefore its fifth convolution power vanishes through 2R. Multiply the expansion of e0-(e0-M*1)^{*5} by convolution with Lambda and use 1*Lambda=log. Through 2R this expresses Lambda as the sum for j=1,...,5 of

    (-1)^(j-1) binom(5,j) M^{*j} * 1^{*(j-1)} * log.

Use a smooth dyadic partition on each variable (keeping the sharp cutoff on M). Discard boxes whose product support misses the support of W_R. For scales X_i write alpha_i=log X_i/log P, taking the initial bounded box at scale 1. Thus alpha_i>=0 and their sum is .90+O(1/L). Every M factor has alpha_i<=.18+O(1/L). All other factors have smooth weights, possibly times log. Separate W_R by Fourier inversion in the logarithm of the product divided by R. This costs a bounded L¹ norm and shifts the frequency of all the R factors by the same real number of size <=P^.01, with negligible integrated error by rapid decay beyond this cutoff. The character splits multiplicatively. Normalize each factor by 1/X_i, with only a bounded overall change. Any grouped product is a polynomial at the product scale with coefficients P^o(1) before normalization, by the fixed divisor bound. Shifts can be absorbed in its coefficients without changing their sizes. When a product enlarges a dyadic support to a fixed compact interval, enlarge the plateau V in §2 accordingly. All estimates are uniform in the shift, and the number of boxes is logarithmic to a fixed power.

### 4. Exhaustive alternatives

**A subset of scales has exponent sum d in [.03,.23].** Group it with Q. The new exponents are t'=.55+d>=.58 and u'=.90-d+O(1/L)>=.67+O(1/L)>v. Apply the weighted Q estimate from §2 with m=3 and s=.052. For t'>=v the first variable term in (A) must read (max(0,v-t')-2s)/2, directly by §1. Uniformly the two variable numerators are at most

    max(0,v-.58)-.104,    v/2-.58+(v-.65)+.208.

Both are below -.003. The use of the same time variable is essential, but no character property of the grouped Q polynomial is needed.

**No such subset.** Each exponent is either <.03 or >.23. The total of all exponents <.03 is <.03, since otherwise the first crossing of .03 would give a sum below .06. Thus all the remaining factors are smooth, with total exponent at least .87+O(1/L). There are between one and three of them since 4 times .23 exceeds .90.

* One smooth factor has scale at least P^(.87+o(1)). Its normalized sum on the shifted high frequencies is smaller than every fixed inverse power by Poisson on residue classes modulo f. Indeed X/f dominates T, and the zero integral is rapidly decreasing at |y+shift|>=P^.15/2. All other sums have trivial subpower bounds.
* With three smooth factors, choose one of smallest exponent alpha in (.23,.30+O(1/L)]. Group the other factors of R, including the small ones, into length P^(.90-alpha+o(1))>=P^(.60+o(1)). Group Q with the original b to make the other polynomial of length P^(.55+13/60)>T. The original continuous subtraction is negligible on this high range. Use the selected smooth factor as the new cofactor weight in §2, with h=1. Its own possible principal integral is likewise negligible. Its supremum and sixth moment obey §1 since the shift preserves the high range up to constants, and the moment interval can be enlarged to [-2T,2T]. The logarithmic weight costs P^o(1). With m=3 and s=.05 the two variable numerators are at most v-.60-.10+o(1) and v/2-.60+.20+o(1), both below -.003. This gives (E).
* With two smooth factors of scales X1,X2, group Q with the original b as before and use its bounded mean square up to P^o(1). Discard the small R factors by their suprema. On a dyad Y<=|y+shift|<=2Y at high frequency each of the two normalized smooth polynomials D_X satisfies

      integral |D_X|^4 dy << P^o(1) f² Y / X².                    (F)

  Hölder therefore gives at most P^o(1) f sqrt(Y/(X1 X2)), which saves more than .09 by the lower bound on the product. Sum over O(L) dyads.

For completeness, prove (F) without a fourth moment theorem for L-functions. If X²<=Y it follows from the ordinary mean square on the square of the polynomial. Otherwise apply Poisson on residue classes modulo f. The frequency coefficients after normalization have modulus at most 1 by the triangle inequality. Put J=fY/X. The integrals have phases -w log x - 2 pi j X x/f with w=y+shift and x in a fixed compact positive interval. Keep only the sign of j opposite to w with |j| comparable to J, using a smooth cutoff equal to one around the whole possible stationary range. The other terms including zero cost O_A((1+J)Y^(-A)) by integration by parts. This is negligible since Y>=P^.15/4. If the retained support has no integer there is nothing left.

For the retained terms substitute x'=x |j|/J. This extracts (|j|/J)^(iw) and gives a phase independent of |j|. After multiplication by sqrt(Y) the remaining amplitude as a function of |j|/J, including the integral, has uniformly bounded derivatives of every fixed order up to log factors. Indeed differentiating this parameter only changes smooth weights, and the second derivative argument in (D) applies. Expand it on a fixed enclosing interval in a Fourier series with coefficients O_A(P^o(1)(1+|k|)^(-A)), uniformly in w. For each mode the remaining sum is a polynomial of length comparable to J with bounded coefficients and phase |j|^(iw). The fourth norm triangle inequality and the mean square of each squared polynomial give

    integral |D_X|^4 dy << P^o(1) Y^-2 (Y+J²) J².

If X²>=f²Y this gives (F). For the transition Y<X²<f²Y simply use the original squared polynomial mean square, O(P^o(1)(1+Y/X²)), which is also within (F). This completes the case analysis.

### Revised status and first remaining gap

The proposed (E) removes the residual loss on the specific smooth prime box. No comparable conclusion for arbitrary long coefficients follows. The argument does not establish the required uniform estimate for all mixed boxes, including when the cofactor becomes very short, nor does it control the full SP3 mass. It requires independent review of the decomposition, the use of shifted centered weights and (F). The finite script now also checks all worst-case scalar inequalities in §4. The computational tests do not validate the analytic proof.

### 5. Uniform subregion at K=5/3

In fact (E) holds on the entire closed triangle

    t>=.50,   u>=.90,   beta=5/3-t-u>=.21.

Here .90<=u<=287/300, .21<=beta<=4/15 and t<=5/3-.90-.21. The high-frequency prime power cost is at most P^(-.45+v-.25+o(1)). Modify the subset test to [.08,u-.67]. On success t'>=.58, u'>=.67+O(1/L). Take m=3,s=.05, so the variable numerators are bounded by v-.58-.10 and v/2-.58+(v-.63)+.20. Both are below -.003.

Otherwise the exponents below .08 sum to less than .08, as the first crossing would be below .16. All other factors have exponent >u-.67>=.23 and are smooth since u/5<u-.67. Their sum is at least .82+O(1/L), and four such factors would have sum greater than u by a uniform margin since 3u-4(.67)>=.02. For one or two factors replace .87 by .82 in §4, which still gives a saving greater than .07 in the two-factor estimate. For three the smallest exponent is between .23 and .32, and the remaining R exponent is at least 2u/3+O(1/L)>=.60+O(1/L). The weight proof of §1 extends unchanged up to .32, since only the lower bound for Y enters the sixth derivative test. The grouped Q and cofactor exponent is 5/3-u>=.71>v. Thus every margin is uniform on this triangle. At the edge t=.50 the standalone integral still holds, regardless of whether the pair application uses a strict lower cutoff. This is a small-conductor result only.
