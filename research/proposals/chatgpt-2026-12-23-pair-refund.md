# Mur II. Charging only the semiprimes whose cofactor has a very large prime factor

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, supplement to PR #90, AP2 at fixed height
- **Status:** proposal for independent review, conditional on validation of the estimates in #90. No effective P0 or solution of Wall II.
- **Assumptions:** PNT, reciprocal-prime Mertens, Fourier inversion, [Heath-Brown, Theorem 1](https://arxiv.org/pdf/1601.04493) and the inputs of #90.
- **Dependencies:** [#90 at a7dd6d9](https://github.com/paulbado/Goldbachproof/blob/a7dd6d9eac22286e477173ed1f98268413be419d/research/proposals/chatgpt-2026-12-23-wide-pair.md) §§1–5, in particular (3), (4) and (5). The argument below is an extra subtraction **before** the upper sieve. Subtracting two upper bounds after sieving would be invalid.

## Statement

Keep the notation of #90. For any prime P tending to infinity, even N with K=log N/log P in [5/3,12/7], v=K-1, the integrated upper coefficient for distinct primes sqrt(P)<q<r<=P dividing N-l with l an odd prime <=P, against dt du/(tu) in the normalization log(P)/P, can be taken to be 4/(2-K) times the following multiplier. It is one outside the triangle .5<t<u<v, 2t+u>2, and inside it is

    1 + log((t+u-1)/(1-t)) log((K-t-u)/(1-t)).                          (1)

The same substitution holds in the uniform dyadic-cell assertion of #90. In particular the coefficient is everywhere below 14.216. The extra integrated cost on t+u-1 beyond the constant profile 4/(2-K) is at most **1/7200**. At K=5/3 the triangle is empty.

## Proof or derivation

### 1. A nonnegative majorant with a subtraction

Work first on a compact subtriangle of the strict exceptional region. Write

    beta=K-t-u, l0=v-u, H=1-t=beta-l0.

Here t>=(2-v)/2>=9/14, t+u>4/3, l0<v-2/3<=1/21, H>=2/7. A marked product of exponent y in (l0,H) may be grouped with either whole prime-scale variable to make a full split. Indeed the intervals (v-u,1-u) and (v-t,1-t) overlap since u-t<1-v. The second variable can be composite in this argument.

The only excess of the upper weight (2) in #90 comes from semiprimes r, possibly squares. **Only on those r**, multiply the weight by 1-F(b) for b the cofactor. We construct F in [0,1]. This leaves all target primes unchanged. We continue to impose (b,N)=1.

Fix a finite depth J and a small positive cutoff epsilon. Write B=P^beta. For an ordered list of primes p_1,...,p_k whose product divides b, 1<=k<=J, let x_i=log_P p_i, s_i=x_1+...+x_i, s_0=0. Use the domains

    x_i>epsilon, x_i<H,  s_(k-1)<l0<s_k,  s_k<beta-epsilon.               (2)

Count each sequence of prime values once, permitting repeated values when the product divides b. Give it weight

    product_(i=1 to k) x_i/(beta+log_P C0-s_(i-1)),                      (3)

where C0>1 is fixed so b<=C0 B on the cofactor support. At a given prefix, the sum of logs of distinct primes dividing the remaining integer is at most the log of that integer. Thus the sum of the next-step fractions is at most one. No successful sequence extends another. Induction on the remaining depth proves that their total F(b) is <=1, even on nonsquarefree b. Deleting allowed sequences or decreasing any fraction preserves this.

For s_k<H mark the whole selected product. If s_k>H, then x_k>H-l0>l0 and x_k<H. Mark just p_k. In each case the mark gives a full split. This second choice matters when a short initial product is followed by a much larger prime. Boundaries of these tests can be omitted.

Use finitely many disjoint half-open rectangular boxes strictly inside (2) and the selected strict split conditions. On each take a constant lower approximation to (3) using a fixed small positive number in place of log_P C0 for all sufficiently large P. A box fixes the mark and which anchor to use. Inner sums converge as the mesh and that number tend to zero, since all denominators stay bounded below by H. This device avoids a factorization assumption on cutoffs that compare several variables. No box count grows with P for fixed approximation parameters.

### 2. Remainder for each subtracted box

Use the subtraction on the original sequence **before** applying any sieve weight on the label. We prove #90 (3) for each box with the principal term specified below. In this proof the strip width d of #90 may be taken as small as needed after fixing the box parameters, so all full splits have margin >10eta and the exponent of the residual cofactor is >d. Uniformity can also be obtained by taking a subsequence on which K converges, subdividing the strict triangle including t,u into finitely many boxes with a common margin and using inner sums jointly in t,u and the x_i. The omitted triangle strips cost arbitrarily little by #55 (2). Taking the continuous formula at the actual K then incurs o(1) in the grid sums since the moving boundaries have area zero.

Write b=p_1...p_k n. The unmarked residual integer n has scale B/(p_1...p_k)>=P^epsilon. The variables p_i are coprime to N. The semiprime r polynomial is left intact with divisor-bounded coefficients and is on units modulo j since both its factors exceed P^z>D. Keep q prime as in #90. On n impose coprimality to jN by the same inclusion-exclusion as on b in #90.

At f=1 replace the sum over n by its integral times phi(jN)/(jN), retaining (p_i,j)=1. Substitution back to b gives exactly the continuous principal term for semiprimes in #90 multiplied by the constant box weight and

    sum_(p_i in the box, (product p_i,N)=1) 1/(p_1...p_k).              (4)

Here dropping (p_i,j)=1 in the main term costs O(P^(-epsilon+o(1))) in the multiplier uniformly since j has O(log P) prime factors. The original principal term is O(P^(1+o(1))/j), so the summed error saves a power. The same reasoning removes the N restriction in (4) for evaluation. Only the integral over n supplies the density, exactly once.

For the error, partition the marked variables into dyads. Use a smooth plateau on n at scale B divided by the product of the dyadic scales. It may be chosen depending on J and identically one on the required discrete and continuous supports. Fourier separation of the original smooth b cutoff in log scale costs a bounded absolute integral. Its tails beyond P^(d/8) are negligible. On low frequencies one may instead keep the actual p_i fixed and apply integral comparison directly at scale B/(product p_i) for small f. This centers n with the correct integral. Ordinary mean squares on q and r suffice there.

For large conductors combine the mark with its chosen anchor and leave every other variable in the complementary group. Apply #90 (4), including at low frequencies. The following check ensures that no conductor-dependent coefficient is passed to the hybrid sieve. As there, fix h_N,h_j for divisibility on n. For the p_i expand exclusions of primes dividing j by inclusion-exclusion over the fixed set of positions. In the specified bad positions fix their prime values dividing j and group any coincidences. Let m be the product of the **distinct** fixed values. Terms sharing a prime with f vanish. Thus f lcm(m,h_j) divides j and the modulus weight costs

    P^o(1)/(P^w lcm(m,h_j))

for conductors of scale P^w. The squared coefficient norms save 1/(h_N h_j) from n and 1/p_i per fixed position in their respective groups by counting tuples before division by the scales. This remains true when fixed values coincide because each position is constrained separately. After Cauchy the savings are at least (m h_j h_N)^(-1/2). Writing h_j=h' h'' with h'|m and (h'',m)=1, the remaining sums are bounded by divisor factors times the convergent sums of m^(-3/2) and (h'')^(-3/2), and the divisor sum over h_N. Assignments for fixed m cost at most a constant depending on J. This proves the required uniform hybrid saving.

For small conductors keep the p_i restrictions fixed per j. On high frequencies the normalized product of all p_i and the residual n has supremum <=P^(-3c+o(1)) by the single smooth n factor, uniformly in its inclusion-exclusion divisor. Its direct fourth moment is <=P^((v'-2beta)_++o(1)) by squaring the product, since its total length exponent is beta. No dual moment is asserted for this product. Use #90 (5) with x=t,y=u, a=beta. Indeed t,u>=9/14, u<v and beta<K-4/3<=8/21<.45. The product criterion therefore applies. The centered integral is rapidly decreasing on these dyads. Summing over small conductors as there proves the remainder estimate. This justifies using (4) in the Selberg quadratic form for the nonnegative difference.

### 3. Total removed from the semiprime contribution

Reciprocal-prime Mertens changes (4) times (3), after inner approximation, into the integral on (2) of

    product_(i=1 to k) dx_i/(beta-s_(i-1)).

First let epsilon decrease to zero for each fixed J, then let J increase. To compute the sum, start at s=0 and draw the next increment uniformly from (0,beta-s) until the partial sum exceeds l0. This is an integration rule for the limiting integrals. It makes no probabilistic assumption on N or the primes. The mass that has not stopped after J steps is at most (l0/H)^J. A failed crossing is precisely one with last increment above H, as earlier increments are smaller than l0.

For 0<s<l0 the density of all positive prefix sums before stopping is

    sum_(j>=1) [log(beta/(beta-s))]^(j-1) / (beta (j-1)!) = 1/(beta-s).

Indeed the first density is 1/beta and convolution with the next uniform increment integrates the previous density at z from 0 to s against dz/(beta-z). Including the initial point mass at zero, the missed fraction is exactly

    l0/beta + integral_0^l0 (l0-s)/(beta-s)^2 ds = log(beta/H).           (5)

This derivation also shows why a single log weight on b would leave roughly twice the loss. The semiprime coefficient of #90 tends to log((t+u-1)/(1-t)) as its sieve slack vanishes. The subtraction thus leaves its product with (5), which proves (1). All limiting operations are on positive bounded integrals or fixed finite sums before choosing P large. The residual multiplier is a limiting upper cost. No exact pointwise identification of an individual b by the truncated weights is required.

## First unsupported estimate / gaps

Independent review is especially needed for the boxwise subtraction on induced characters and the order of the inner limits. When b contains a prime of exponent strictly greater than H and log_P b=beta+o(1), divisors avoiding that prime have exponent at most l0+o(1). Those containing it have exponent above H. The mark interval then fails away from its endpoints. The result supplies no cancellation on that remaining family and no upper bound at the exact-double closing threshold.

## Quantitative gain (or quantified obstruction)

Put A=1-v, a=v-t, b0=v-u, h=3v-2. On the triangle 0<b0<a, 2a+b0<h let X=(t+u-1)/(1-t), Y=beta/(1-t). Then

    X+(7/2)(Y-1) <= (2v-1+1.5a)/(1-v+a) <= 3/2.

So log X+3 log Y <= log(5/4)+3 log(15/14) by maximizing on X+(7/2)Y=5. As both logs are positive, their product is bounded by the square of this last sum divided by 12. This gives coefficient <14.216. The companion verifies the rounding by nine-term alternating upper bounds.

Also log X log Y <= (h-2a-b0)b0/A². The integral of (h-2a-b0)b0 over the triangle is h^4/432. Since (t+u-1)/(tu) increases in both coordinates, the penalty on excess is bounded by

    [4/(2-K)] [(2v-1)/v²] h^4/(432 A²) <= 1/7200.

This improves the penalty bound of #90 by a factor 24. It is a saving on the additional term alone. The constant profile still costs far too much. Finite tests of the prefix weights cover 30,000 integers including repeated factors. The companion also tests 50,000 cells and the overshoot integral. None formalizes an analytic estimate.

## Next action

Test the remaining configuration with q prime, r a product of two primes above P^(1-t) and b containing one prime above the same threshold. An estimate using a split across more than the two anchors may bypass this specific obstruction.
