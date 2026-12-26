# Mur II. Packing small prime factors into grids at a single height up to the square

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, joint deficits at isolated heights
- **Status:** proposal for independent review. Deterministic necessary conditions. No exclusion of the grid alternative or explicit threshold in P.
- **Assumptions:** PNT, Mertens, elementary divisors and [Akbary–Hambrook, A variant of the Bombieri-Vinogradov theorem with explicit constants and applications, Corollary 1.4 (1.3), p.3](https://arxiv.org/pdf/1309.2730#page=3) on rough squarefree moduli. Only a fixed number of factors at each fixed epsilon is used.
- **Dependencies:** switched two-form estimate proved in [#77 §1 (1)](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md). We give the substitution below. Compare the exceptional-set conditions in [#102 supplement](https://github.com/paulbado/Goldbachproof/blob/038b044887dd3beafb719b109c285bdceb5e0759/research/proposals/chatgpt-2026-12-26-middle-deficits.md). Neither those conditions nor H++, a joint-box estimate, or a randomness hypothesis is used.

## Statement

Let P grow through primes, L=log P, N even, K=log N/L. Rows are N-l for odd primes l<=P. A witness has a prime factor above P. A deficient row has no prime power private to that row in the full family.

For **every** N with 5/3<=K<=7/4 and at most .005 P/L witnesses, more than .006 P/L distinct deficient rows are anchors of grids of the following kind for sufficiently large P. Each anchor belongs to at least one such grid.

    N - l_ij = x_i y_j,       i=1,...,floor(.020 L/log L),   j=1,...,floor(P^.055).         (1)

All labels in the grid are distinct odd primes <=P and all the rows are deficient. Each axis entry is a positive integer in [(N-P)/P^.9998,P^.9998]. Each has a prime factor >P^.099. **No prime >P^.099 divides two different axis entries**, counting both lists together. Thus the multiplicative rank of these rows is exactly the sum of the two side sizes minus one. Every multiplicative relation comes from integer arrays with all row and column sums zero.

More generally fix 0<epsilon<=1/3. For 5/3<=K<=2-epsilon there are explicit positive constants rho and delta in §4. With at most (rho/8) P/L witnesses there are more than (rho/4) P/L anchors. Replace .9998 by 1-delta, .099 by epsilon/5, .020 by .04 epsilon and .055 by .11 epsilon. All implied thresholds may depend on epsilon. This is simultaneous over the indicated N with no exceptional set.

## Proof or derivation

### 1. A sufficient condition on the small part

Use log base P for factor sizes, including multiplicities. Put h=1-delta. Suppose all factors of the row have size <=h. Take 0<g<=h/2 with K+g<=2h. If the sum of sizes **above** g is at most 3h/2, we can pack the factors in two boxes of capacity h. Put the factors larger than h/2 in opposite boxes (at most two). Add the remaining factors above g to the lighter box one at a time. If its prior load is a, the other load b>=a and the next size w<=h/2, then

    2(a+w) <= a+b+w+w <= 3h/2+h/2.

Now add the small factors by the same rule, using K+g<=2h. Products in the boxes give the two coordinates. Both are at least (N-P)/P^h. In particular it suffices for a selected subset of the small factors to have total size at least K-3h/2. This threshold for a general packing criterion is sharp in the continuous model: three items just above h/2 cannot be packed. At P=251, N=14744, l=5 the product 3 times 17 cubed has no split with both parts <=P^.9998, since one part contains at least 17 squared. This example violates the first budget and only tests the packing step.

### 2. Distribution inputs

Normalize sums over labels by L/P. In any fixed degree squarefree expansion with bounded coefficients supported on d<=P^(.5-c) for a fixed c>0, all prime factors >L^12, we can replace the normalized count of d dividing N-l by (L/P) pi(P)/phi(d) for (d,N)=1, up to o(1) in total, omitting the even label. Indeed apply (1.3) with x=P, Q=P^(.5-c), Q1=L^12. Its first term after normalization is O(L^(-6.5)), the others save powers. The even label costs o(1) by the divisor bound on N-2. Terms not coprime to N occur only at labels dividing N and cost o(1) by the same argument. In the main term one may omit primes dividing N in the unrestricted one-prime sums below at cost o(1), since at most O(L) are involved and each exceeds L^12.

Write S_v for the sum of log_P q over distinct primes L^12<q<=P^v dividing a row. For any fixed positive integer j with jv<.5 the normalized sum of the ordered distinct-prime products of j such weights tends to v^j. Indeed the coefficient on a squarefree modulus is at most j!, Mertens gives the one-prime sum v+o(1) with weights log_P q/(q-1), and repeated indices in its j-th power contribute o(1). For 2v<.5 the normalized second moment of S_v is 3v²/2+o(1) by adding the diagonal, whose main term is v²/2 by partial summation. The total normalized size lost by omitting powers beyond the first and primes <=L^12 is o(1). For q<=L^12 not dividing N apply the elementary one-form sieve of [#92 §1](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md), which gives O(P/((q-1)L)) labels, hence O(log L/L) total normalized size. For each fixed prime power use that sieve as well, then control the remaining powers by the convergent tail of sum log q/q^j for j>=2 and O(sqrt(N)L²/P) for the ones. The nonreduced classes cost o(1). In particular deleting any rows losing a fixed positive amount of size costs o(1) in normalized count.

The normalized count of rows with some prime in (P^h,P] is at most

    8/h (1/(1+h-K) - 1/(2-K)) + o(1)                                  (2)

when 1+h-K is bounded below by a fixed positive constant. In #77 §1 switch to m=(N-l)/q between (N-P)/P and N/P^h, sieve q and N-mq on length P/m, and divide the log budget by h. Specifically its bound per m coprime to N is (8+o(1)) S(m) P/(m log²(P/m)) with cumulative S equal to x+O(P^o(1) sqrt x). Partial summation from exponent K-1+o(1) to K-h yields (2), uniformly since m>=P^(.66) and P/m>=P^(1+h-K). Labels dividing N contribute o(1).

### 3. Constants through seven quarters

Take h=.9998, g=.2495, c=7/4-3h/2=.2503. Then g+7/4<2h and 2g<.5. The normalized sum of S_g(S_g-c) is

    1.5 g²-c g+o(1) = .030925525+o(1).

On rows with a prime above P^h one has S_g<=.7502, so the charge is at most .7502/2. Their normalized count is at most .005+.02563+o(1) by (2). Elsewhere any positively charged row has S_g>c and admits the split by §1. Its charge is at most (7/4)(3/2). Hence the normalized count of these splittable rows exceeds .00740 for large P.

Put eta=.099. Delete rows having any factor >=(N-P)/P^h composed entirely of primes <=P^eta. Outside a set of normalized size o(1), such a row has S_eta>=.666, by §2 and 5/3-h>.666. Its ordered five-fold distinct sum is at least the product of .666-i eta for i=0,...,4, by choosing each factor after the others, losing at most eta of available mass per choice. Since 5 eta=.495, the normalized cost is at most

    eta^5 / product_(0<=i<5) (.666-i eta) + o(1) < .000541

for large P. Also remove rows divisible by the square of any prime above P^eta. This costs o(1) by summing P/q²+1 through sqrt(N). At most pi(P^h) remaining rows have a private power since each base can have a unique strict maximum on at most one row. We have more than .0068 P/L eligible rows. Choose one split per row. Its ends share no prime above P^eta.

### 4. Arbitrarily close to two with fixed slack

Put e=epsilon and define

    j=ceil(2/e),  a=(.5-.5e)/j,  b=(.5-.25e)/j,   eta=e/5,
    D=binom(floor(2/a),j),  A=log(b/a)^j / j!,   rho=A/(2D),
    delta=rho e²/256,    h=1-delta,   g=e/2.

Here the power in A acts on the logarithm. We have rho<1, K+g<=2h, g<=h/2 and b<=g. Mark any product d of j distinct primes with sizes in (a,b] dividing a row. Each row has at most D marks. The normalized mark count is A+o(1) by §2, since jb<.5 and the one-prime reciprocal sum is log(b/a)+o(1). A mark gives more than ja=.5-.5e>K-3h/2 of small size.

For each marked incidence measure the sum of sizes of primes in S_eta **excluding primes in d**. Its normalized sum over incidences is at most eta A+o(1) by the same expansion, with multiplicity at most j+1 per modulus and jb+eta=.5-.05e. Rows losing more than .001 in §2 cost o(1) even with marks since D is fixed. If a factor at least (N-P)/P^h consists entirely of primes <=P^eta, the measured size is at least 5/3-h-jb-.001-o(1)>.16. Hence at most eta A/.16+o(1) marks are lost. Since eta<=1/15, more than A/2 marks per normalized unit remain, giving at least rho in normalized row count.

Delete the witnesses and the strip (2). The latter is at most 32 delta/e²+o(1)=rho/8+o(1), since h>=1/2 and 2-K-delta>=e/2. Remove repeated large primes and nondeficient rows as in §3. This leaves at least 3 rho/4-o(1) in normalized count with both axis entries carrying a prime above P^eta, and none above P^h.

### 5. Distinct labels, large primes and common neighbors

The following extraction works in **any** subset of the selected rows of size at least c0 P/L, for any fixed c0>0. Bin the first factor x into intervals [Q,Q(1+P/N)) starting at (N-P)/P^h. Use full nominal intervals, even for the last bin. Its partner lies in [(N-P)/(Q(1+P/N)),N/Q]. Take as vertices all integers in these two intervals, on separate sides. Their sizes are comparable to QP/N and P/Q, respectively, uniformly as both are at least a constant times P^delta. Their product is comparable to P²/N. The larger side has size at least a constant times P^((2-K)/2). Since there are O((N/P)L) bins, the sum of possible pair counts is O(P L). Put in just the chosen edge for each row. No two chosen edges have the same label. Some bin has density at least c1/L² for a constant c1>0.

Write n<=m for the side sizes in this bin. Call two vertices conflicting if they are equal or share a prime above P^eta. For a vertex on either side of size R (number of vertices), there are O_eta(1+R P^(-eta)) conflicts on its side by interval counting. All edge endpoints are free of cross conflicts, including equality by the prime requirement. Put k=floor(alpha L/log L), where alpha=.020 in §3 or .04e in §4. Discard vertices on the m side with fewer than c1 n/(2 L²) neighbors for purposes of counting stars. On each remaining neighborhood of size d the fraction of conflicting ordered k-tuples is

    O_eta(k² (1+n P^(-eta))/d) = o(1).

By convexity the sum of d^k over those neighborhoods is at least m(c1 n/(2L²))^k, counting discarded degrees as zero. Some conflict-free tuple on the n side therefore has at least m P^(-2 alpha-o(1)) common neighbors. Greedy deletion of conflicts there gives at least

    min(m,P^eta) P^(-2 alpha-o(1))

mutually nonconflicting neighbors, enough since .055+.040<.099<1/8 or .11e+.08e<eta<=e/2. This proves grid existence in any such subset. If the set of edges in no grid in the full family had size at least c0 P/L it would itself contain a grid. Take c0=.0005 in §3 and rho/4 in §4 to obtain the stated anchor bounds.

Finally, taking a prime above P^eta on each vertex shows that in any multiplicative relation the exponent array sums to zero along every row and column. Conversely these sums suffice by the product representation. The row and column sums have exactly one linear dependency, giving the rank claim.

## First unsupported estimate / gaps

The missing step is to exclude such a grid, or enough anchors, among actual prime labels at a fixed height. The rank identities alone allow grids. The estimates here give no effective numerical starting P and no inference to the absence of a bad height.

## Quantitative gain (or quantified obstruction)

The previous #77 prime-axis construction used K<=1.667 and .001 witnesses, with a surplus over a local prime-density benchmark. Allowing integer axes and imposing disjointness of their large prime supports instead gives the present fixed-height result on every compact band below two, with explicit .005 and .006 constants through 7/4. We do not recover #77's local-density surplus or its prime-axis requirement. The two tests are complementary. The new analytic input to the construction is the rough-modulus moment on the marked small part.

## Next action

Test a signed second moment over candidate product grids preserving the common N. The adjacent Python file checks the budgets and packing rule. WilliamsonPacking.lean addresses the two-stage finite packing lemma only.
