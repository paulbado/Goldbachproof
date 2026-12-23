# Mur II. Uniform Mellin tests for actual witnesses in every prime rank class

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic rank restrictions / structure of exceptional heights
- **Status:** proposal. Uniform real-frequency cancellation and a pointwise multiplicative covering consequence, not pointwise exclusion.
- **Assumptions:** [Heath-Brown and Pierce, Burgess bounds for short mixed character sums, Theorem 1.6](https://arxiv.org/pdf/1404.1677), [Heath-Brown, A New k-th Derivative Estimate, Theorem 1](https://arxiv.org/pdf/1601.04493), prime Mertens, character orthogonality and Fourier inversion.
- **Dependencies:** #69 at the level of the rank parametrization only. No FI interval theorem, prime tuple hypothesis, EH, or AP2 estimate. The saving exponents include slack.

## Statement

Let X=P^(5/3), p any odd prime comparable to P (including the preceding prime), j any residue modulo p and H=X/(2p). Throughout sum over even N congruent to j modulo p. Take ANY subset I of odd primes up to P with |I|>=.01 P/log P. Set

    Qset = {prime q: P^(16/15)<q<=P^(7/6)},    C_P=sum_(q in Qset) 1/q,
    W_I(N) = (1/|I|) sum_(ell in I) sum_(q in Qset) 1_(q divides N-ell).

On X<N<2X this lies in [0,1], since two such factors cannot occur on one row. Every incidence directly violates restricted support. For fixed smooth g compactly supported in (1,2), uniformly for |t|<=P^(2/3+.00155),

    (1/H) sum_N W_I(N) g(N/X) (N/X)^(it)
       = C_P integral g(z) z^(it) dz + O_g(P^(-.00180)).              (1)

Here C_P tends to log(35/32). The exact C_P avoids requiring any power error in PNT. One can insert an arbitrary weight of modulus at most 1 on each row, keeping normalization |I|, and multiply the main term by the average row weight.

In particular if a trigonometric polynomial F(s)=sum a_h exp(2 pi i h s/4) has degree at most P^(2/3+.00145), then its weighted rank sum at s=log(N/X) obeys (1) by linearity with error O_g(P^(-.00180) sum |a_h|). Thus a nonnegative probe of integral one against g(z)dz, supported on heights with W_I=0 when restricted to the rank class, must have coefficient norm at least a constant times P^.00180. This is a quantitative obstruction to simple logarithmic concentration.

**Covering consequence.** Fix any three rank residues, allowing different primes p_i comparable to P and different row sets I_i as above. For EVERY real target Z in [X,2X] there are

    >> P^(4/3-.0014)

ordered triples of distinct heights N_i in (X,2X) in those classes, each with W_(I_i)(N_i)>=.02, satisfying

    |N_1 N_2/N_3 - Z| <= P^(1-.0014).                                (2)

This precision is smaller than an individual progression step. It concerns a ratio of three good heights and does not transfer goodness to Z.

**Joint version.** If I_1=I_2=I, a second family of >> P^(4/3-.0014) ordered triples as in (2) can be required to have at least .002 |I| **common** witness rows for N_1 and N_2, and W_(I_3)(N_3)>=.02. In this version the individual .02 thresholds on the first two heights are replaced by the common .002 threshold. The two large prime divisors on a common row need not coincide.

## Proof or derivation

### 1. Separate the row without losing a large Mellin twist

Write N=ell+qu with u odd, u comparable to U=X/q in [P^.5,P^.6]. In particular u<p for large P. Any row ell congruent to j modulo p is impossible in this representation; omitting all such rows changes a normalized row average by O(1/|I|) since p is comparable to P. On z=qu/X and x=ell/P the weight is

    z^(it) g(z+lambda x) exp(it log(1+lambda x/z)),     lambda=P/X.

Divide Qset into dyads Q<q<=2Q (shortening at the end), put U0=X/Q and take a common range U0/4<=u<=3U0. It includes the full support for every q on this dyad. Multiply the last two factors by smooth compact cutoffs equal to 1 on x in [0,1] and on the relevant z (say .8 to 2.2). Expand this amplitude in a double Fourier series in x and **log z** on a fixed rectangle with support in its interior. Use an enclosing log z interval containing [log(.25),log(6)] in its interior to avoid extra periodic copies. The resulting modes separate into a bounded row weight, a q scalar of modulus one and the factor u^(i(t+tau_j)), where tau_j is a fixed multiple of the second index j.

Write R=1+lambda |t|. The sum of absolute Fourier coefficients is O_g(R). Within radius R this follows by Cauchy and Parseval. On a dyadic shell of radius T>R the same argument gives O_g(T(R/T)^a) by applying a fixed number a of derivatives first and using the chain rule. Sum with a=2. Frequencies |tau_j|>P^.01 have total coefficient mass O_g(P^-10) by choosing a sufficiently large, since R<<P^.00155. Their contribution is negligible even with trivial polynomial losses.

### 2. A long-frequency cofactor estimate

For any nonprincipal character modulo p and |v|<=2 P^(2/3+.00155), on that common range,

    |sum_(odd u) chi(u) u^(iv)| << U0 P^(-.00345).                     (3)

Subtract the even terms by scaling by 2, so it suffices to treat intervals of comparable scale. Use consecutive blocks of length floor(P^.33), allowing one shorter block. Approximate v log u by its Taylor polynomial of degree 3 at the block start and divide by 2 pi for the additive phase convention. The phase error is O(P^(2/3+.00155-4(.5-.33)))=O(P^(-.011)). For v nonzero the cubic coefficient is nonzero. Theorem 1.6 of Heath-Brown–Pierce applies with r=14 and length <p^(1/2+1/(4(r-6))). It gives a block bound H_b^(1-1/r) p^((r-5)/(4r(r-6))+epsilon), H_b=floor(P^.33). Thus the relative saving exponent before epsilon is

    .33/14 - 9/(4*14*8) > .00348.

Choose epsilon=.00001. The estimate is uniform in the phase coefficients. For v=0 take the limit as v tends to zero in the same block bound. The final short block costs O(P^.33) trivially, which proves (3).

### 3. Orthogonality and principal mass

For a dyad and Fourier mode let A_chi be the row sum twisted by the character of j-ell, B_chi the prime q sum twisted by the conjugate character and the separated phase, and C_chi the corresponding cofactor sum. With E the character average, Parseval gives

    E |A_chi|² << |I|,    E |B_chi|² << Q²/p.

Indeed row multiplicity per residue is bounded, and integer multiplicity per residue in the q dyad is O(Q/p). By (3) and Cauchy the nonprincipal part before dividing by H|I| costs at most

    O(U0 P^(-.00345) sqrt(|I|) Q/sqrt(p)).

Thus after all O(log P) dyads and summing the absolute Fourier coefficients the normalized error is O(P^(-.00345+.00155) log^(3/2) P), enough for (1).

For the principal character return to the original weight before separating. If |t|<=P^.1, the odd u sum for each q and ell is U/2 times the integral in (1) plus O_g(1+|t|), by total variation and changing variable to (ell+qu)/X. The error relative to U is O(P^(-.4)). After division by p-1 and normalization the main factor is p/(p-1) times C_P times the retained mean row weight. The discrepancy is negligible.

At larger |t| the continuous integral decays rapidly by parts. On writing u=2n+1, the log phase has third derivative of constant sign and size comparable to |t| U^-3. Heath-Brown Theorem 1 at order three gives relative savings of at least min((3*.5-2/3-.00155)/6,.5/6,.1/9) before epsilon. Conjugate for negative derivative. Partial summation handles g since each of the three bounds before normalization is increasing with interval length for fixed derivative scale. This proves (1). The same formula with W replaced by 1 and C_P by 1 also holds. At low frequency use the mesh 1/H and at high frequency the identical third derivative test on the progression index, with scale H.

### 4. A three-height consequence

On the circle of period 4, take the measure with masses g(N/X)W_I(N)/H at s=log(N/X) and also its unweighted counterpart with W=1. Choose nonnegative g positive on [1.05,1.95]. The comparison measures have smooth densities C_P G and G respectively, G(s)=exp(s) g(exp(s)) on (0,log 2) extended by zero. All discrete masses are O(1/H), with nodes separated by a constant times 1/H.

For either discrete measure mu, the sum of squared Fourier coefficients through frequency M is O(1+M/H). Indeed the Fejér kernel of order 2M+2 majorizes these Fourier weights up to a factor two, and its values are O(min(M,1/(M distance²))) for M>=1. Sum along the separated nodes for each fixed node, then over nodes. The same bound holds for the smooth measures.

Convolve the first two measures with the reflection of the third. Test near log(Z/X) with a fixed nonnegative smooth bump scaled to radius e=P^(-2/3-.0014)/10, of height at most 1 and positive integral. Its Fourier coefficients are O_A(e(1+e|h|)^(-A)). Beyond M=P^(2/3+.00145) their absolute sum is o(e) by choosing A sufficiently large. Up to M telescope the difference of three Fourier factors. Bound one difference by (1), using t=pi h/2, and the other two in squared mean. The error is

    O(e P^(-.00180)(1+M/min H_i)) + o(e) = o(e).

This is uniform in the target. The comparison triple density G*G*reflected(G) is continuous and bounded below on [0,log 2] since the interior of [2 log(1.05)-log(1.95),2 log(1.95)-log(1.05)] contains that interval. No period wrapping occurs.

For triples with any one W below .02 the product of the three W's is bounded by .02 times the product of the other two. Subtract those three mixed tests from the fully weighted test. The comparison coefficient left is C_P²(C_P-.06), bounded away from zero since log(35/32)>.08. Hence the count of good triples is at least a constant times e H_1 H_2 H_3. Repeated heights contribute O(max H_i) since fixing the repeated value leaves at most O(1) choices, or, for a cancellation between numerator and denominator, the remaining free value must be near Z. Finally e implies (2) by exponentiating. This completes the proof.

### 5. A common set of witness rows

Let w_l(N) be the indicator of a witness on row l, and J(N_1,N_2) the average over I of w_l(N_1)w_l(N_2). Denote the Fourier coefficient of the measure for rank i with weight w_l by A_(i,l)(h), and that of the smooth G by D(h). The arbitrary row weights in (1) imply for each frequency through M

    average_l |A_(i,l)(h) - C_P D(h)| << P^(-.00180).

Indeed multiply each difference by its conjugate phase before averaging. This assertion does not take a supremum over h inside the row average.

Evaluate the triple test of §4 with weight J W_(I_3). First replace the third Fourier factor by its smooth limit. The error through M is O(e P^(-.00180)(1+M/min H_i)), by applying the separated-node squared mean estimate to the first two factors **for each fixed row** before averaging over l. Higher frequencies cost o(e) as above. Now the third Fourier factor is absolutely summable. For each h replace the first two together by their limits using the displayed mean absolute deviations and boundedness of every factor. This costs O(e P^(-.00180)) through M. Thus the comparison coefficient is C_P³. The identical argument with the third factor unweighted gives C_P² for the test weighted by J alone.

The excluded triples contribute at most the tests of .002 W_(I_3) and .02 J. After subtraction the comparison coefficient is

    C_P (C_P² - .02 C_P - .002),

bounded away from zero for C_P>=.08. Removing repeated heights costs o(e) in normalized mass as before. The smooth third factor after the first replacement is essential. This argument would not justify three simultaneous witnesses on the very same row.

### 6. Finite checks and limitation at small P

The companion script checks 75 switched incidence sets exactly, then searches 150 sampled class-target combinations for the joint version with all three ranks equal, all odd prime rows, and integer targets. It finds a triple in 149 tests. At P=101, p=97, j=53 and Z=3285 there are five unordered qualifying numerator pairs and nine possible denominator heights before enforcing distinctness and (2). Exhaustion finds no qualifying triple. The closest distinct triple is (2672,3642,3060) up to swapping the first two entries. Its error is 26723/255 > 101. Thus even the existence conclusion cannot be extended verbatim to all small P. This is consistent with the asymptotic statement, whose threshold has not been computed.

## First unsupported estimate / gaps

The uniform discrepancy controls each frequency, not the sum of errors over H frequencies needed to isolate a single height. A power saving .00180 does not replace a full factor H. In (2), multiplication and division do not preserve the arithmetic of the shifted rows. No reduced maximum-gap exponent or deterministic rank exclusion is inferred.

## Quantitative gain (or quantified obstruction)

The test range includes frequencies beyond the inverse rank spacing on the log scale. This gives a power error for arbitrary positive-density row restrictions and uniform multiplicative covering with resolution smaller than the rank step. The result is complementary to the short-interval mean in #69. The essential log-twist saving is explicit for all the frequencies used.

## Next action

Look for a low Fourier-norm major component forced by an actual exceptional rank set, or a direct arithmetic relation between multiple sampled ranks. Without such a relation the covering theorem alone cannot exclude even one bad height.
