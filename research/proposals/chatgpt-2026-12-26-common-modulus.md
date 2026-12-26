# Mur II. Common modulus dispersion across the cubic height

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic exceptional counts and complementary bands
- **Status:** proposal for independent audit. Asymptotic. No individual exclusion in the critical band.
- **Assumptions:** PNT, elementary divisor bound, smooth Poisson summation, Weil as stated immediately after [Demirci Akarsu and Marklof (3.18)](https://arxiv.org/pdf/1207.1607#page=9), [Heath-Brown Lemmas 1,3](https://arxiv.org/pdf/1601.04493) and [Bourgain, Demeter and Guth Theorem 1.1](https://arxiv.org/pdf/1512.01565) via the fixed-order periodic bound below. The inherited endpoint and corollaries use the additional inputs of the indicated notes.
- **Dependencies:** [#101 periodic VMVT §§1,2,4](https://github.com/paulbado/Goldbachproof/blob/d26593e129e6437ec6ecf870828d40913db2cdc4/research/proposals/chatgpt-2026-12-26-periodic-vmvt.md), [uniform heights §§1–3](https://github.com/paulbado/Goldbachproof/blob/22442bab6afc3c13eb491dd021a6056f29accfe4/research/proposals/chatgpt-2026-12-26-uniform-heights.md) with the low mean, powers and transfers cited there, [#100 §§3–4](https://github.com/paulbado/Goldbachproof/blob/45ec1303dd3a736afc04f34d31eff3497250ced8/research/proposals/chatgpt-2026-12-26-period-shifts.md) and [#99 §2](https://github.com/paulbado/Goldbachproof/blob/e15e1e9b86955099acd7e415c3ea4723cd3f9d3b/research/proposals/chatgpt-2026-12-25-cubic-band.md) for the exponential sum tools. Corollary (1) additionally uses #97, #99 and the no-ceiling supplement as specified in §5. No API conjecture.

## Statement

For real P growing, put L=log P and K=log N/L. Count by V_P(N) the odd primes l<=P such that N-l has a prime factor strictly above P. In each of the following bands the proposed number of even N with V_P(N)<=.002 P/L is O(P^m).

| K | m | low cutoff exponent a |
|---|---|---|
| [2.32,3.95] | .7701 | .885 |
| [3.95,9.70] | .7901 | .895 |

This implies two different conclusions under the cited research inputs.

    #{even N>=P^(5/3) : V_P(N)<.0001 P/L} << P^.7901                     (1)

for large prime P. Separately, among even N<=X, the number for which **some** real p in [5,N^(1/3)] has fewer than .001 p/log p odd prime labels l<=.9998p with a prime factor of N-l above 1.0002p is

    O(X^.2567).                                                           (2)

## Proof or derivation

### 1. Keep the whole lcm in the first Cauchy factor

Split each row into height-exponent strips [A,B] of length .02, shortening the last strip. Assume there are M=ceil(P^m) failures in one strip and select them. Use #101 uniform heights §1 through P^a. The first-power log cost averaged over the heights is at most (a+o(1))P since 2a<1+m. Its higher power argument applies unchanged up to P, with the same upper K bound. For u=1-log_P Q below tau=10^(-9) use the endpoint estimate of #101 §4 at ceiling 25, costing <.0002 P. Dyads meeting an endpoint can be enlarged by a constant factor at o(P) extra budget, using the smooth endpoint argument or BT at a fixed distance from 1.

On the remaining prime dyads q of size Q=P^t, tau<=u<=1-a, t=1-u, apply exactly the odd Selberg square of #101 §2 at level P^z, z=u+r, with r from §4. In particular the two indices are <=P^(z/2), the lcm d is squarefree, the grouped coefficients are divisor bounded and the zero term costs 2/z per unit t after normalization by P and shrinking the smooth majorant. Small labels below the index cutoff cost o(P) since each row costs O(L).

Write n=N/2. On a dyad d comparable to U=P^v, v<=z, put H=UQ/P. The rapidly decreasing transform allows restriction to 0<|h|<=C H P^xi for arbitrarily small fixed xi>0, omitting empty ranges. Factors P^(O(xi)+o(1)) will be suppressed, with xi sufficiently small compared to all fixed margins including tau. By #101's odd Poisson formula the error on this block has the form

    (HM)^(-1) sum_(q,d) alpha_(q,d) sum_(n,h) W_(d,h)(q/Q) e(h n inv_q(d)/q).

Here alpha absorbs the prime log and lcm weights, e(x)=exp(2 pi i x), inv denotes multiplicative inversion and W absorbs (-1)^h, the transform and UQ/(2dq). All fixed derivatives on the enlarged dyad are bounded by Schwartz decay. Apply Cauchy to the pair (q,d), majorize the resulting nonnegative square by a smooth extension to all integer q comparable to Q coprime to d, and expand. With D=h n-h' n' we need to bound

    error² << (UQ)/(HM)² sum_(d,n,n',h,h') |S_d(D)|,                     (3)
    S_d(D)=sum_((q,d)=1) w(q/Q) e(-D inv_d(q)/d + D/(dq)).

Reciprocity gives this phase exactly. The weights w may depend on d,h,h' and have uniformly bounded smooth norms. The gain needed on average relative to Q is strictly more than 2(v-u) in exponent. Using one common d keeps the period at U and the unrestricted pair of numerators remains inside the square.

### 2. Equal and nearly equal products

If D=0 there are O(H M) pairs up to suppressed losses by divisor multiplicity of the nonzero products of polynomial size. Thus (3) costs at most P² H/M, saving since H<=P^r and r<=.125.

For 0<|D|<=UQ P^xi, complete in q modulo d. The nonzero Fourier indices are negligible by integration by parts since Q/d exceeds P^xi by a fixed power. The zero term has absolute value at most

    C Q gcd(D,d)/d

by the Ramanujan sum on the units. For each n,n',h there is at most one possible h', since n'>2UQ P^xi for large P. The cutoff is common to the d dyad. For each fixed nonzero D the sum of gcd(D,d)/d over the dyad is at most a constant times the divisor count of |D|, by expanding the gcd. Consequently the sum in (3) costs O(Q H M²), giving

    error² << U Q²/H = P Q <= P^(2-tau).                                (4)

The absence of an M saving in (4) is harmless. Applying this divisor argument at D=0 would be invalid.

### 3. Separated products

Write F=|D|/(UQ), f=log_P F and w0=f+v, so U F=P^w0. Here f>xi and f<=B-1+2xi for sufficiently large P. All exponents below allow constants from the dyads. Put G for a saving in |S_d(D)|/Q, with arbitrarily small losses.

* For w0<=3t/2 take G=t-w0/2. Complete modulo d as in #100 §3. The zero mode is negligible since F>P^xi. The stationary nonzero indices have size comparable to d F/Q, and the oscillatory integral is O(Q/sqrt F). The complete sum divided by d is bounded by the divisor count of d times sqrt(gcd(k,d)/d) at index k. Summing sqrt(gcd(k,d)) through Z costs at most Z times the divisor count of d. This gives O(sqrt(U F)), including the empty stationary range. Outside that range integrate by parts to arbitrary order in F+|k|Q/d.
* For 3t/2<=w0 use the full-period shift of #100 §4 to obtain G=min(3t-w0,w0)/6 whenever w0<3t. The shift count is of order Q/(U F)^(1/3), and its product with d is O(Q) since v<t/4.
* For 9t/4<=w0<4t one also has G=min(4t-w0,w0-t/2)/14. Here is the extra differencing step. Average shifts by multiples of d with J of order (Q^4/(U F))^(1/7), so Jd<<Q. At step jd, 1<=j<J, the periodic phase cancels and the real phase difference has third derivative comparable in modulus to T_j/Q³, T_j=F j d/Q. Expand the remaining coprimality by Möbius. On multiples of e dividing d the length scale becomes R=Q/e, and the third derivative is comparable to T_j/R³. The third derivative estimate costs R^(1/2) T_j^(1/6)+R T_j^(-1/6). Indeed average shifts through order R/T_j^(1/3) and apply the second derivative estimate in #99 §2 at curvature comparable to T_j times the step divided by R³. The cases T_j<1 and T_j>R³ follow trivially. Partial summation is uniform for the shifted weights. Dividing by Q, summing over e and averaging j, the squared normalized bound is

      << 1/J + Q^(-1/2)(F J U/Q)^(1/6) + (F J U/Q)^(-1/6).

  The last two terms are of order 1/J and Q^(1/14)/(F U)^(1/7), respectively. Taking the square root gives the stated G.
* For fixed k>=4 with f>=kt/2 and kt-f>v, #101 §1 (2) with periodic coefficient of modulus at most one and period d gives

      G = min(t-v, k t-f-v)/(k(k-1)).

  Indeed the derivative size is comparable to F Q^(-k), the third numerator 2f/k-v is at least t-v and the boundary term saves f/k>=t/2. This uses the periodic version proved in that proposal. The unweighted derivative theorem alone does not remove the inverse phase.

### 4. Uniform choice and exact budget

For j=1,...,1000(1-a) put U0=j/1000, t0=1-U0 and F0=B-1+.00001. Throughout U0-.001<u<=U0 take r strictly below the maximum of

    min(t0/8,  (3t0-F0-U0)/13),                                        (i)
    min(t0/16, (4t0-F0-U0)/29),                                        (ii)
    min(t0-U0, k t0-F0-U0)/(2k(k-1)+1),    4<=k<=15.                   (iii)

The companion rounds down in millionths before and after multiplying the maximum by .9996. It checks .003<r<=.125, U0+r<t0/4 and all required strict comparisons. We show G>2r on every separated pair.

For (i) use completion up to 3t/2 then the first shift, since w0<=F0+U0+r<3t-12r. For (ii) use completion and the first shift through 9t/4, saving at least t/8, then the extra step since w0<4t-28r. For (iii), if f<2t then w0<9t/4 and the same t/8 suffices. Otherwise use the largest integer i<=k with f>=it/2. If i=k use (iii) directly. If i<k then it-f>(i-1)t/2>=t, so the saving is at least (t-v)/(k(k-1))>2r. All comparisons have fixed margins, by the finite grid. This proves the required power saving in (3) after (4).

Let Z be the product of (U0+r)/(U0-.001+r) over the cells. Integrating 2/(u+r) gives total normalized budget at most

    a+.0002+2 log Z+o(1) < A-.002 B-.01+o(1).

The script rounds up each product to units of 10^(-22) and compares its square to the degree 70 Taylor lower bound for exp(A-.002 B-a-.0002-.01). The two rows use 9,430 and 30,240 cells. Their smallest observed gaps before reserving .01 exceed .0262 and .0201. Each failed height costs at least (A-.002 B-o(1))P since all its nonwitness rows are P-smooth, contradicting the budget.

### 5. Transfers and limitations

For (1) use [#97](https://github.com/paulbado/Goldbachproof/blob/5874b527c45356df41460a279662ce5d6a94f5c9/research/proposals/chatgpt-2026-12-23-mean-spacing.md) up to 7/4 and #99 up to 2.32. Their largest exponent is .34 times 2.32 minus .02, or .7688, absorbing dyadic losses. Use the two rows above and [the ceiling supplement](https://github.com/paulbado/Goldbachproof/blob/22442bab6afc3c13eb491dd021a6056f29accfe4/research/proposals/chatgpt-2026-12-26-no-ceiling.md) for K>=9.70. The strict .0001 threshold matters.

For (2) round up to the first power P of 1.0002 at least 1.0002p as in uniform heights §3. PNT costs at most (.00060004+o(1))p/log p labels. Thus V_P(N)<.002 P/L for large p and K>=2.32. The first row sums geometrically to O(X^(.7701/3)), the second to O(X^(.7901/3.95)). Above 9.70 use [shared residues A and §§4–5](https://github.com/paulbado/Goldbachproof/blob/f38e0eae6e439a796899607d5a597926a114cf3e/research/proposals/chatgpt-2026-12-25-crowded-fibres.md) as in uniform heights §3, costing O(X^(1/9.70)+X^.1) plus fixed powers of log X for bounded cutoffs. This transfer does not invoke the .0001 pointwise estimate.

## First unsupported estimate / gaps

The periodic moment, arithmetic endpoint and inherited results remain subject to independent review. Neither (1) nor (2) rules out one deterministic failure. For a singleton the equal-product term in §2 costs P² H, losing a power at the top of the sieve. There is no explicit threshold P0.

## Quantitative gain (or quantified obstruction)

The proposed fixed-P exponent drops from .8541 to .7901, and the moving cutoff exponent through the cube root from .2834 to .2567. There is no improvement here to the 5/3 band itself. The new part is the common-modulus square with the near-product estimate (4) and the fourth-order shift.

## Next action

Audit the zero-frequency separation, the two shift lengths and the switch to the lower derivative order. Test whether the initial Cauchy step can retain cross terms between different moduli at one fixed height.

Run the adjacent Python file with assertions enabled. It also checks 3,000 reciprocal phases and Ramanujan sums, concentrated and exact-ratio height sets and 2,500 heights at five cubic cutoffs. The Lean file concerns only the uniqueness and scalar inequalities. No finite computation proves the asymptotic estimate.
