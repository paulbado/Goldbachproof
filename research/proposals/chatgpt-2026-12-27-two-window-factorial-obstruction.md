# Wall II / matching every accessible marked moment on two windows with no six-factor mass

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, fixed multiplier, PR #139
- **Date:** 2026-12-27
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `c8b835f81adbd8811d04fe835aba697acfe45eb9`. Certificate `a20465ef0af39ff9a8e73733ff18685ae22aa040`.
- **Task ID:** issue #1 / Wall II / signed incidences and the seven-to-six step
- **Status:** proposal. Exact obstruction for a specified relaxation and a separate arithmetic separation, pending review. Lemma Ω remains open.
- **Assumptions:** The profile construction is elementary. For comparison with the sieve envelopes, use Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, Theorem 9.1 and Ch. 6, [Franze–Kao, §4, (19)–(23)](https://arxiv.org/pdf/1812.11280#page=5), [Franze, Table 1](https://arxiv.org/pdf/1012.3809#page=2) for DHR beta_2>4.25. The arithmetic separation uses the exact same Mertens and weighted Bombieri–Vinogradov inputs and Selberg square as the source note §3, with the same slack .499 and parameter 3.893. No RH, GRH, EH or probabilistic hypothesis.
- **Dependencies:** [Source note, especially (1) and §3](chatgpt-2026-12-27-seven-factor-marginal-obstruction.md), [seven-factor population, §§2–3](chatgpt-2026-12-27-joint-seven-factor-population.md), [self-contained certificate and arithmetic check](../scripts/chatgpt_two_window_factorial_obstruction.py). The 49 rows in the certificate form part of the proof.

## Statement

As in the source, fix an odd prime m. For even X<=N<2X require m not dividing N and either 3 dividing N or m not congruent to 2 mod 3. Use H=floor(X/log^3 X), prime labels H/2<ell<=H with ell=N mod m, q=(N-ell)/m and r=N-q. The eligible set E_z has q,r free of prime divisors below z=(2X)^(1/17), with ell*q*r squarefree. Use B_0=M V_N(z), M=(li(H)-li(H/2))/phi(m), with the source local product. All arithmetic limits below are uniform in admissible N with m fixed.

A limiting profile consists of two finite lists q,r of exponents t>=1/17 summing to 1 **on each side**. A mark selects an entry of a specified side, with all selections distinct and ordered, including when the test intervals overlap. Write mu(dt)=dt/t. Define

    A=(1/17,.08],   B=(.18,.20],   W=A union B,
    C=(.08,.18] union (.20,.25].

There is a probability law on profiles with the following simultaneous properties.

1. The total degree is always at least seven and equals seven with probability greater than .9906. Both first marginals equal mu below .25 and obey all the source one-prime inequalities (1).
2. For **every** prescribed word of sides and **every** bounded Borel test supported in W^n with sum of coordinates below 1/2, the factorial measure is exactly the product of n copies of mu. This includes n through 8, arbitrary overlapping bands, and the entire two-dimensional distribution of the source pair (7,18). It is one law for all tests.
3. Also, any such collection on one side together with one C mark on the other has the product measure under the same level restriction. Same-side pairs in C with t+u>=.25 have zero mass. Opposite-side pairs in C with t+u>=.28 have density at most 2 relative to mu times mu.

For clarity, the sieve inequalities compared here use s=17(.5-sum t) for 0<sum t<.5. The lower and upper multipliers against the product measure are f_2(s) and min(F_2(s),1/Sigma(s)), with Sigma the source Selberg function. For total mass take s=8.5. Product measure lies between the envelopes. For sum t>=.25 the lower bound is zero and F_2=1/Sigma. For sum t>=.28 the latter is greater than 2, as checked below. Thus all the indicated constraints hold even if one uses the functional envelopes at s<1. We make no claim of exact product moments for arithmetic rows. This construction shows why even perfect product moments on W, added to these other constraints, cannot force a positive mass at degree six or less.

## Proof or derivation

### 1. Match the marked counts by a finite generating polynomial

Put a=log(34/25)=mu(A) and b=log(10/9)=mu(B). Use the downward closed set

    D = {(i,j) in nonnegative integers squared : 100 i + 306 j < 850}.

These are precisely the counts for which i/17+.18j<.5. There are 18 pairs, with maximal i equal to 8, 5, 2 for j=0,1,2. On either list prescribe the count probabilities p_ij by

    G(x,y) = sum_D a^i b^j (x-1)^i (y-1)^j / (i! j!),
    p_ij = coefficient of x^i y^j in G.

They sum to 1. For positivity, after extracting a^i b^j/(i! j!), the absolute sum of all remaining nonconstant terms is at most exp(a+b)-1=23/45<1. The mixed falling factorial moments of orders (i,j) in D are exactly a^i b^j by differentiation at (1,1). The verifier also checks the coefficient inversion for every pair of indices in D.

Conditionally on counts, the W entries as an unordered configuration must be i independent samples from mu/a on A and j independent samples from mu/b on B, all mutually independent. We construct **two types** k=3,4 with this same W law. Take one independent list of each type and apply a fair random swap. For a test as in property 2, each side's required counts belong to D. The falling factorials cancel the normalizing powers of a,b for each assignment of windows. Independence and summation over assignments give the stated identity of measures. For property 3 with one C mark opposite W, the W law is type independent and the opposite marginal averages to mu. The construction below gives this average exactly.

### 2. Fill the lists, keeping both sums and all lower bounds

Let I_v=(v/100,(v+1)/100]. For type k and counts i+j>=k-1 draw the W entries directly and append 1 minus their sum. This last exponent is at least .36 since 8i+20j<=64 on D. For i+j<k-1 use the table. Its rows (k,T,written integer) have weights **unconditional within type**. Rows of length four are called full. All others have length k-1 and are called free.

- Full rows use their exact bins. Each has k=4, index sum 98 and at most one W entry. For T=(v,w,x,y) take (v+U,w+V,x+1-U,y+1-V)/100 with U,V independent uniform on (0,1). This makes each coordinate uniform on its bin with sum exactly 1.
- In free rows, 7 represents all of A and 18 all of B. Other indices give exact bins. The sum of upper endpoints, using .08 and .20 for these placeholders, is at most .50. Append 1 minus the sampled sum, strictly above .50 almost surely.

The real weights are defined by the following equations. For each of the nine groups (k,i,j) with i+j<k-1 the row sum equals p_ij. For each of the fifteen C bins the mean number of occurrences across both types, counting multiplicities, equals 2 log((v+1)/v). Use leftmost independent columns in table order as pivots. Set the other 25 weights to the listed integers divided by 10^12 and solve the 24 equations for the pivots. The verifier proves full row rank and all weights greater than .0001. The integer hints for pivots are diagnostic only. Together with the direct cases, each type has mass one.

The following choices of free coordinates realize the continuous densities.

- On each C bin let c_v be its mean count in full rows across both types. Use density 2/t-100 c_v on I_v, divided by its integral, for each free occurrence. The integral equals the total free count by the equations. For bins v>=25 use uniform free coordinates.
- For exactly one W mark in type 4, on A use density p_10/(a t) less the total contribution of the full type-4 rows there, which is 100 times their corresponding mean bin count on each whole bin and zero on (1/17,.06]. Normalize the residual by its integral for the free rows in that group. On B use p_01/(b t) with the analogous subtraction. These integrals are exactly the free group masses. Type 3 has no full rows. For all other free groups use the prescribed independent W samples directly.

All draws within free rows are independent given the row. The verifier bounds the subtracted uniform density by less than .991 of its target, checking the worst endpoint in every bin. Thus the residuals are positive. In the singleton W cases it is the mixture over the group that has the desired law. This proves the conditional W prescription, both low marginals after swapping, and degree max(k,i+j+1) for each type. The exact probability of seven is the product of the two sums of p_ij over i+j<=2 and i+j<=3 respectively. It exceeds .9906. All coordinates are distinct almost surely, also across lists.

### 3. Control the residual exponents and the complementary bands

A direct case can put its appended entry below .50 only when 8i+20j>50, up to null endpoints. A single W draw has density bounded by 56 since 17/a and 1/(.18b) are both below 56. Convolution with a probability density preserves this upper bound. Across the two lists the additional density on (.25,.50) is bounded by

    T = 112 sum_{D, 8i+20j>50} p_ij < .033.

This correction matters even though its probability is small. Let h_v count all high-bin occurrences in the table in expectation across both types. Put I(x)=0 for x<=2, and I(x)=log(x/2)+4/x-2/x^2-3/2 otherwise. As in the source the delay equation implies

    1/Sigma(s) >= L(s) = 25.35 / (s^2 (1-2 I(min(s,4)))).

For 25<=v<=49 the rational check gives

    100 h_v + T < .985 * 2 min(10,L(17(.5-v/100))) / ((v+1)/100).

Monotonicity of Sigma and the fair swap now give the high marginal upper bound. Its lower bound is zero. The certificate uses the positive atanh series with a geometric tail for logarithms, the harmonic-number bounds 0<gamma-(H_100-log(100)-1/200)<1/120000 from Euler–Maclaurin, and the exponential Taylor series with a geometric tail. These give 25.35<8 exp(2 gamma)<25.4. All interval sign changes in the linear solve are explicit. The optimization used to find the table is absent from the proof.

Every pair of C entries of the same row has bin indices summing to at most 23, verified including repeated bins. Neither appended entry can contribute. This proves the claimed vanishing up to null endpoints. For opposite sides write the two type densities on C as 1+d(t) and 1-d(t) relative to mu, with |d|<=1. Independence followed by the swap gives 1-d(t)d(u)<=2. At t+u>=.28, s<=3.74 and L(3.74)>2, so monotonicity gives the required envelope.

### 4. A complementary pair detects the law

Count incidences on a single side in bins I_9 and I_14 and sum over both sides. The law has mass greater than .13199 here, from the row (9,14,36,39). For E_z let R be this incidence count divided by B_0. Then

    limsup R <= 2 log(10/9) log(15/14) * 25.4 /
                 (s^2 (1-2 I(s))) < .027787,   s=3.893.

Indeed for distinct forced primes p,v in those bins, pv<=X^.25, so we can even use the looser product cutoff X^.27 from the source. They exceed z and avoid Nm(m-1) for large X by coprimality and fixed m. Each side fixes one reduced label class modulo mpv, using N or (1-m)N mod pv and N mod m. In the Selberg square with Y=X^((.499-.27)/2), moduli mpvd with d<=Y^2 supported on primes below z are at most m X^.499. The disjoint bins and the cutoff recover p,v,d uniquely after removing m. The two signs, at most 2^omega(d) classes and 3^omega(d) coefficient bound therefore cost at most 2 times 6^omega(d) in the weighted BV error, o(B_0) by the same argument as the source. The forced reciprocal totient sums are bounded asymptotically by the displayed log factors by Mertens. The limiting denominator parameter is 17(.499-.27)=3.893<4 where the source formula for Sigma is exact. This proves the separation by more than .1042. It excludes this particular law without excluding every competing law.

## First unsupported estimate / gaps

The missing step is a uniform exclusion of **all** degree-at-least-seven measures consistent with the actual inequalities, or another arithmetic input yielding positive mass at six or fewer. The pair in §4 alone has not been shown to do that. There is no lifting of the model to actual integers. We have imposed neither all mixed same-side W,C constraints nor all complementary pairs below total exponent .25. Nothing here establishes Lemma Ω, a prime-pair lower bound, or an effective threshold.

## Quantitative gain (or quantified obstruction)

The preceding source matched one extra scalar by mixing. Here one certificate handles every joint test in two windows at every accessible order, plus the complementary sectors above, while retaining zero mass below seven. The arithmetic diagnostic at X=N uses N=11000002+40000 h<24000001 for integer h>=0 and m in {3,7}, skipping inadmissible inputs. Among 24,056 eligible rows it found 3,212 of degree at least seven and 920 incidences in §4. Every tested product and residue identity passed. Primality, bin endpoints and the floor defining H were checked with integers or rational intervals. This finite check gives no asymptotic estimate. No Lean executable was available.

## Next action

Test a family of same-side constraints in C below total exponent .25 together with mixed W,C moments. Any positive certificate must allow degrees above seven and bound all discretization errors. The mass above seven here illustrates why restricting the search to (3,4) and (4,3) would lose feasible laws.
