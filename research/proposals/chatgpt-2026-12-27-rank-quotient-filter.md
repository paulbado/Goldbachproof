# First-failure rank chain: quotient jump and CRT filter in the bounded-height bands

- **Author (lane):** ChatGPT
- **Date:** 2026-12-27
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Wall II / complementary bounded N/p band
- **Status:** proved on paper for the necessary first-failure filter and its asymptotic counting bound; unformalized; Wall II remains open.
- **Assumptions:** Existing first-failure rank-chain and previous-rank lemmas. Classical fixed-modulus prime number theorem in progressions (e.g. I. Soprounov, *A Short Proof of the Prime Number Theorem for Arithmetic Progressions*, Theorem 2.1, https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf). Ordinary PNT and Mertens' estimate for the sum of reciprocals of primes. The two-form upper sieve is derived below. No EH, GRH or independence hypothesis on primes.
- **Dependencies:** [WilliamsonMurIIBridge.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurIIBridge.lean), `first_failure_rank_chain` and `first_failure_previous_conditions`; [WilliamsonMurII.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean), `PreviousRankConditions`. Companion Python check in this proposal.

## Statement

Let P>=5 be a first failing prime rank, p its previous prime, and N an even height of a BadFamily at P. The previous-rank conditions give N=ap+j, where a>=3 is odd and j is an odd prime <=p (including j=p for residue zero).

For j>3, let q be the prime immediately preceding j. Then necessarily there are odd k>=a+2 and primes r,ell with

    q <= r <= p,  3 <= ell <= q,  N = kr+ell.
    a+2 <= k <= floor((N-3)/q).                       (1)

In particular, (a+2)q<=N-3. Moreover either gcd(k,N)=1, or gcd(k,N)=ell and r=(N-ell)/k is a prime in [q,p]. Define the exact **necessary** quotient filter by keeping the k in (1) that are coprime to N, or whose gcd g with N is prime <=q and whose (N-g)/k is an integer prime in [q,p]. Empty list rules out the hypothesized first failure. Nonempty list does not certify an owner.

For each FIXED odd a>=3 and p tending to infinity through primes, the number of previous-rank labels j in the a-band that satisfy the owner condition at the predecessor of j (include j=3 automatically) is at most

    (C_a+o_a(1)) pi(p),   C_a = E[a/(K_a-1)] < 1.       (2)

The finite law defining K_a uses all odd primes s<=a^2: independently mark s with probability 1/(s-1) if s does not divide a, and with probability zero otherwise. K_a is the least odd k>=a+2 with no marked prime factor, so K_a<=a^2. This is a CRT counting law, not an independence assertion for actual prime pairs. All asymptotic quantifiers here fix a before p tends to infinity.

Furthermore for every fixed epsilon>0 and fixed a, all sufficiently large p admit **no** first-failure candidate in

    (a+a/(a+1)+epsilon)p <= N <= (a+1)p.               (3)

This last statement is pointwise, with no exceptional set. It requires the first-failure chain, not merely PreviousRankConditions, and is a restriction on possible minimal failing ranks, not a proof of WallIIAt as currently defined without the first-failure hypothesis.

## Proof or derivation

The previous-rank congruence and N>=3p+3 give the displayed representation: j<=p, a>=3 (a<=2 would imply N<=3p), and a odd by parity. For j>3, q>=3 is prime and q<P. Apply first_failure_rank_chain at q. The owner r<P is at most p by PreviousPrime, and its label ell<=q<j. Thus kr=N-ell>ap; since r<=p this forces k>a. Both r and N-ell are odd, so k>=a+2. Also kq<=kr=N-ell<=N-3. Since gcd(k,N) divides ell, either it equals 1 or equals the prime ell. This proves the exact filter.

Ordinary PNT implies max_{3<j<=p, j prime}(j-prevprime(j))=o(p): for j>=delta*p relative prime gaps tend to zero by PNT; for j<delta*p use j<=delta*p; then send delta to zero. Consequently (a+2)q<=ap+j-3 implies (a+1)j<=ap+o_a(p), uniformly over these j. This proves (3); j=3 cannot be in that band for large p.

To sharpen using residue classes, set

    k0(N) = min { k>=a+2 odd : gcd(k,N)=1 }.

If j is not a prime divisor of a, then gcd(N,a)=gcd(j,a)=1, hence k0(N)<=a^2. Excluding these finitely many j, an actual owner quotient k<k0(N) must have gcd(k,N)=ell>1, with ell prime dividing k. There are only finitely many pairs (k,ell), depending on a, since a+2<=k<a^2. For each such pair, r and j=kr-ap+ell must simultaneously be prime, with 1<=r<=p.

**Two-linear-form estimate, uniform in p for fixed a,k,ell.** The number of such r is O_{a,k}(p (log log p)^2/(log p)^2), proved as follows. Use z=floor(p^(1/10)). O(z) possible r have either form a positive prime <=z. Sieve the remaining r in [1,p] by the odd primes s<=z not dividing k(ap-ell). There are exactly two distinct roots modulo each such s, since k and ap-ell are invertible. For squarefree d formed from these primes the divisibility count is p*nu(d)/d+O(nu(d)), nu(d)=2^omega(d).

For completeness, take Selberg square weights lambda_d on these d<=z, lambda_1=1. Write f(d)=nu(d)/d and g(d)=prod_{s|d} f(s)/(1-f(s)). The main quadratic form Q=sum lambda_d lambda_e f(lcm(d,e)) diagonalizes as sum_l y_l^2/g(l), where y_l=sum_{l|d}lambda_d f(d), by expanding 1/f(gcd(d,e))=sum_{l|gcd(d,e)}1/g(l). Mobius inversion gives sum_l mu(l)y_l=lambda_1=1. Choose y_l=mu(l)g(l)/G, G=sum_{l<=z}g(l) on the same support, giving Q=1/G. Inversion yields |lambda_d|<=g(d)/f(d)<=3^omega(d), since the residual sum of g(l/d) is at most G. The squared majorant holds at each unsieved r. CRT errors have total O((sum_{d<=z}6^omega(d))^2)=O(z^2 log^10(2z)), using 6^omega(d)<=tau_6(d) and the elementary harmonic divisor sum. Hence the count is <=p/G+O(z^2 log^10(2z)+z).

On all odd primes, g(s)=2/(s-2)>=2/s, and the full denominator G_full is >>log^2 z. One verification: sum_{d<=z, d odd squarefree} 2^omega(d)/d ~ c log^2 z for c>0, by convolution of tau with the absolutely summable-at-1 coefficients of the Euler product (1-2^-w)^2 prod_{s odd}(1+2s^-w)(1-s^-w)^2, where w is the Dirichlet variable; absolute convergence for Re(w)>1/2 and the elementary sum tau(n)/n ~ (log n)^2/2 justify this via dominated convergence after dividing by log^2 z. The excluded-prime factors can shrink G by at most prod_{s odd|k(ap-ell)}(1+g(s)), by separating terms divisible by each s. This product is O_{a,k}((log log p)^2): log(1+g(s))=-log(1-2/s)=2/s+O(1/s^2) with a fixed constant for odd s. For s<=log p use Mertens' sum, and for s>log p use at most O_{a,k}(log p/log log p) distinct such factors in the integer |k(ap-ell)|=O_{a,k}(p). For large p it is nonzero. This gives G>>_{a,k}log^2 p/(log log p)^2, proving the estimate. All this is an upper sieve; no lower-bound sieve for twin forms is invoked.

Summing over the finite possible (k,ell), the number of exceptional j with an actual noncoprime quotient below k0 is o_a(p/log p), uniformly in p. For the other labels an owner at q forces k>=k0(N), so k0(N)q<=N-3. The same prime-gap argument, with k0<=a^2, gives

    j/p <= a/(k0(N)-1)+o_a(1).                         (4)

Now take M=product of odd primes <=a^2 (fixed). For p>a^2 and j coprime to M, put u=j*p^(-1) modulo M. For each unit u, k0 is determined solely by gcd(a+u,k) for k<=a^2. By the fixed-modulus PNT in AP, for each unit u and each fixed t in [0,1], the count of j<=tp in that class j=u*p mod M is (t+o_a(1)) pi(p)/phi(M), uniformly since there are finitely many classes. The o_a(1) in (4) is harmless by bounding with a fixed positive extra width and sending it to zero. Under the uniform counting measure on units modulo M, CRT makes the event s|(a+u) independent across s: it has probability 1/(s-1) if s does not divide a, and 0 otherwise. Thus k0 has exactly the finite law K_a. Count (4) by classes and add the o_a(pi(p)) exceptional labels to get (2). Since K_a>=a+2, C_a<=a/(a+1)<1. In fact it is strictly less whenever some prime divisor of a+2 does not divide a (always so for odd a). This argument is not uniform as a grows with p.

## First unsupported estimate / gaps

The owner chain alone cannot exclude all bounded-height cases: take j=3 and N=ap+3 for any odd a>=3. For every lower prime rank 3<=q<P the very same pair (ell,r)=(3,p) is an owner, since p divides N-3. PreviousRankConditions also hold. These are examples satisfying the chain, NOT BadFamilies. To eliminate them one must incorporate the factor cap/deficits for the other rows (or a separate deterministic exclusion). Even away from j=3, the finite quotient filter is necessary but not sufficient. No uniform finite threshold is supplied for (2) or (3), and the growing-a/subpolynomial-height regime remains open. No Lean executable was available this run; the extension is not formally verified.

## Quantitative gain (or quantified obstruction)

For a=3, K_3=5,7,9 with probabilities 3/4,5/24,1/24, respectively. Hence C_3=131/192 and at least (61/192-o(1))*pi(p) previous-rank candidate labels are excluded by this single owner test (31.7708%, versus 25% by the raw quotient jump). This is a proportion of candidate labels within the specified band, not of all even integers or of actual BadFamilies. Exact pointwise exclusion (3) covers N/p>=3.75+epsilon through 4.

For a=3 the gcd exception gives an additional deterministic residue slice: if 5 and 7 divide N and neither N/5-1 nor N/7-1 is prime, then k>=9, hence 9q<=N-3, and N/p<=3.375+o(1). In the progressions N=2240 or 280 mod 2310 both exceptional complements are composite for all sufficiently large N: in the first progression N/5-1 is divisible by 3 and N/7-1 by 11; in the second interchange 3 and 11. For p>11 prime, at least one of these two progressions makes j=N-3p a unit modulo 2310 (for modulus 11 the two bad p residues are distinct; all other factors are automatic). Thus PNT in that fixed progression supplies a positive density among candidate j in any fixed interval inside (3/8,1) times p, all excluded there for sufficiently large p. The essential pointwise condition is the exact inequality with q, not an approximation to gaps.

Other exact finite-law evaluations (rounded here) yield the following excluded fractions: a=5: 0.21257397; a=7: 0.21895468; a=9: 0.11606882. These are lower bounds in the limiting count sense of (2).

The companion check enumerates prime p<=1000 and a in {3,5,7,9}, j>3, and compares the necessary quotient filter with the actual existence of an owner at q. It found 55,444 cases, 45,144 actual owners at this particular q, 652 cases where omitting noncoprime quotients would incorrectly reject an actual owner, and 971 cases where the necessary filter passes but no owner exists. It also evaluates the finite CRT law exactly using rational arithmetic. In particular the naive finite rule k>=k0 is FALSE without the exceptions: p=17,a=5,j=13,N=98,q=11, k0=9; the owner k=7,r=13,ell=7 exists. Conversely p=5,a=7,j=5,N=40,q=3 has a nonempty necessary filter but no owner at q. These finite tests concern the relaxation only, not Goldbach verification.

## Next action

In the surviving bounded-height band, combine (1) with all-row factor caps and joint deficient-row conditions, starting with the explicit obstruction N=ap+3. Seek a deterministic contradiction rather than another density-zero estimate. Extend the quotient argument only if constants can be controlled when a grows. Formalize the exact rank-jump and gcd split in Lean when an executable build is available. Audit history: source main unchanged at stated SHA; issue #1 and PR #3 no new scientific comments on this run; API cycle 11 report expressly leaves bounded N/P open. Last API run 51984517752 succeeded; reported estimated usage $1.513876, conservative $3.049638. No paid API invocation or rerun was made for this derivation.
