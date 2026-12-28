# Wall II / simultaneous gap windows down to exponent 7/36 and a reflected parity obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source 68161be5e0e75b22dd15db87f810b9de65c7cdc4. [Tests](../scripts/chatgpt_one_sided_window.py) f9be4c79fb0a8c43068dfdd2e7c3a0ccd5180a20.
- **Task ID:** issue #1 / primo-radius / simultaneous offsets, short intervals and deterministic pointwise transfer
- **Status:** proposed unconditional partial results, pending independent review. No effective starting value, Lean verification, priority claim or pointwise Goldbach conclusion.
- **Assumptions:** Matomäki, Radziwiłł, Shao, Tao and Teräväinen (MRSTT), [Higher uniformity of arithmetic functions in short intervals II, arXiv:2411.05770v2, (1.1) and Theorem 1.1(i),(ii)](https://arxiv.org/pdf/2411.05770#page=3). N. M. Timofeev, [Distribution in the mean of arithmetic functions in short intervals in progressions](https://www.mathnet.ru/eng/im1297), Math. USSR-Izv. 30 (1988), Theorem 1, pp. 317–318 for Möbius and the corollary on p. 318, second range for von Mangoldt. Classical Mertens product and prime reciprocal estimates (e.g. [Garcia–Lee, §1](https://arxiv.org/pdf/2007.10313)), Bertrand's postulate, elementary Fourier analysis and counting. No RH, GRH, EH or short-interval prime lower bound assumed.
- **Dependencies:** [neighbouring heights](chatgpt-2026-12-27-primo-radius-neighbouring-heights.md), [Case I](chatgpt-2026-12-27-case-I-envelope-and-almost-all.md) for interpretation. Compare the [three-prime argument in PR #139](https://github.com/paulbado/Goldbachproof/blob/357b5210f3f05608b182cc3117f3f476817b8733/research/proposals/chatgpt-2026-12-28-prime-triple-windows.md). Here the small summand alone is Fourier-tested. The other prime runs over a possibly distant interval. Neither the triple result nor the conditional Wang transfer is assumed.

## Statement

**A. Local mean square.** Fix 1<K<12/7, 0<ε<2/3 and A>0. Write h=log U for a sufficiently large integer U, and L(n)=log n on primes, zero otherwise. For every interval I of Y consecutive integers in [2U,U^K], Y>=U^(1/3+ε), put

    G_U(N) = sum_{U/2<q<=U} L(q)L(N-q),
    S(N) = product_{l|N} l/(l-1) times product_{l not dividing N} (1-1/(l-1)^2),

where l runs over primes. Then

    sum_{N in I even} |G_U(N) - (U/2) S(N)|² <<_{K,ε,A} Y U² h^(-A).      (1)

Consequently, for any fixed A,B>0, outside O_{K,ε,A,B}(Y/h^A) even heights the absolute error is at most U/h^B. Each good height has at least U/(3K h²) distinct prime choices q for large U. Each pair works for every prime rank U<=P<=N/2 at once. This covers K=5/3 and a portion above it. It gives no uniform pair at the exceptional heights.

**B. Joint gap consequence.** Write P for the prime after p. Fix 0<η<29/36 and A>0. For all large X, in every block [X,X+Y] with X^(7/36+η)<=Y<=X, all but

    O_{η,A}(Y / (log X)^A)                                            (2)

primes p in the block satisfy the following assertion for **every** odd j with 3<=j<=3(P-p)+1, including j=3,5,7. There are at least U/(3K log² U) prime choices q in (U/2,U] with

    3p+j = q+r,    q <= p < P <= r,    r prime.

Here U=ceil((7X)^a), K=1/a, where a=7/12+min(η,1/12). The exceptional count is absolute, relative to Y. It need not be small relative to the unknown count of primes in a very short block. Independently, for **each** sufficiently large p, at most O_{η,A}(Y/(log p)^A) odd shifts 3<=j<=Y can fail the same conclusion when p^(7/36+η)<=Y<=p, now with X=p. This last statement allows shifts beyond the gap.

**C. Obstruction to a pointwise transfer.** For any even target N0 in [2U,U^K] there are two nonnegative weights V+ and V- on [U,U^K], bounded by O(h^(1/10)), which both satisfy, for every fixed 0<ξ<1/2 and A>0,

    sum_{d<=U^ξ} max_{(b,d)=1} max_J
       |sum_{r in J, r=b mod d} V±(r) - |J|/phi(d)| <<_{K,ξ,A} U h^(-A),     (3)

where J ranges over intervals of at most U consecutive integers in the domain. Both also satisfy (1) in place of the second L, with the same main term. Yet at N0 the plus correlation is zero and the minus correlation is U S(N0)+O_{K,A}(U/h^A). There are also versions taking only the values 0 and log r, with bound O_K(h) instead, retaining both estimates and target conclusions.

For N0=3p+3 and U=p the plus obstruction kills **every** prime q<=P, even outside the window. No q+3r with r>=P and q>=3 can reach this height. The obstruction concerns replacing the second prime weight by a sequence known only through (3), size, small-prime exclusions and (1). It is not a counterexample for the primes. The normalization U on the right of (3) is important.

## Proof or derivation

### 1. Moving the Fourier estimate to the short summand

Set R=exp((log(U/2))^(1/10)), W=product_{l<R} l, ρ=W/phi(W) << h^(1/10), C(n)=ρ 1_{gcd(n,W)=1}. Let b be any sequence bounded by O_K(h) on the second domain, extended by zero outside. We claim that replacing L(q) by C(q) in the convolution with b costs O_{K,ε,D}(sqrt(Y) U h^(-D)) in the unnormalized ℓ² norm over I, for each fixed D>0.

Partition I into intervals of lengths H between ceil(U^(1/3+ε)) and twice that number, absorbing any remainder into the last piece. Write one piece as M+i, 1<=i<=H. With f=L-C, the error at i is

    (1/H) sum_{floor(U/2)<=x<U} sum_{j=1}^H f(x+j)b(M-x+i-j) + O_K(H h²).

For each j the interval for q=x+j is displaced by j-1, giving at most 2(j-1) boundary terms. Since ε<2/3 this cost is acceptable. By MRSTT 1.1(ii) with X'=U/2, circle linear phases and fixed small slack less than both ε and 2/3-ε, for all except O_E(U/h^E) starts x,

    sup_α |sum_{1<=j<=H} f(x+j) e(jα)| <<_E H/h^E,    e(t)=exp(2πit).

Here and below constants can depend on fixed ε,K. Take fixed sufficiently small complexity parameter for the circle, and arbitrary fixed E. Passing from real starts to integers costs at most two boundary starts since the interval sum in n is constant over a unit cell and e(-xα) has modulus one. Removing proper prime powers costs O(h²(1+H/sqrt(U))) by spacing for each exponent >=2.

For each good x apply Parseval to the finite convolution of this j sequence with k ↦ b(M-x+k) on 1-H<=k<=H-1. The ℓ² norm in i is at most the Fourier supremum times O_K(h sqrt(H)), hence O(H^(3/2) h^(1-E)). For each bad x use O(H^(3/2) h²). Sum norms over x and divide by H. Taking E>D+3 and adding squares over disjoint pieces proves the claim. No estimate on Fourier coefficients of b has entered.

### 2. Evaluating the sieve model pointwise

For b=L the new sum is

    ρ sum_{N-U<=r<N-U/2} L(r) 1_{gcd(N-r,W)=1}.

Take m=floor((log h)²), D0=R^(m+2)=U^o(1). Use adjacent Bonferroni truncations at m and m+1 factors. Every d used divides W and is <=D0. Terms with gcd(N,d)>1 vanish since a prime r>=U cannot divide d. For the other d we may replace each prime sum by (U/2)/phi(d) at total absolute error O_{K,F}(U/h^F) for any fixed F.

Indeed choose fixed θ with 7/12<θ<1/K and y=x^θ at scale x comparable to N. Split at dyadic boundaries if needed, then into O(U/y) intervals of length <=y. Timofeev's corollary gives a sum over moduli of maximal progression errors for Λ of O_F(y/(log x)^F) up to Q=y x^(-11/20-1/100), which exceeds D0. The margin θ-11/20-1/100 is positive and y=o(U). Integer endpoint errors cost O(D0) for the full interval using exact lengths for the parts. Removing all proper powers costs at most O(D0 sqrt(N) h²), negligible since K<2. The same reasoning applies with prime argument q in (U/2,U] and residue N mod d at scale U.

The truncated main terms differ from the full product by at most U times a factor bounded, before multiplying by ρ, by

    O((sum_{l<R} 1/(l-1))^m / m!) = O_F(h^(-F))

by the elementary symmetric sum bound, Mertens and m growing faster than log h. Thus for even N the normalized density is

    ρ product_{l<R, l not dividing N} (1-1/(l-1)) = S(N)(1+O_K(h/R)).

There are O_K(h) prime divisors and the remaining tail is bounded by summing O(1/l²). The truncated density is <=ρ. Absorb logarithmic factors by increasing F. For even N,

    S(N) >= 2 product_{l odd prime} (1-1/(l-1)^2)
         >= 2(1-π²/24) > 1.

Together with §1 this proves (1), also giving the reversed evaluation with L(q)C(N-q) pointwise. Apply (1) with exponent A+2B for the exceptional count. Each representation has weight at most K h², while G_U(N)>=U/3 on good heights for large U. For b satisfying (3) instead, use exactly the same Bonferroni argument, since the nonunit terms vanish for the constructed weights supported on integers coprime to W. Indeed every d used divides W. This proves (1) for those weights once (3) is established.

### 3. Counting all offsets without paying for the gap

Take a as above and ε=η/3. Then a(1/3+ε)<=7/36+η/3+2η/9<7/36+η. For all large X the interval [3X+3,3(X+Y)+3) lies inside [2U,U^K] and its integer length exceeds U^(1/3+ε). The even heights in [3p+3,3P+3) are exactly the required list. The blocks for distinct predecessor primes are disjoint. Apart from at most one terminal p with P>X+Y, each block lies in the stated interval. Charge one bad height to each failing p. By (1) this gives (2), absorbing one endpoint exception. There is no assertion about the number of bad shifts at that omitted p. For the separate fixed-p statement apply (1) directly to [3p,3p+Y]. Since U=o(X), q<=p and r>=2p>=P by Bertrand in both applications. This supplies a multiplier-one witness, so the corresponding BadFamily is impossible.

### 4. Liouville in all residue classes

Let λ(n)=(-1)^Ω(n) with Ω counting factors with multiplicity. For every fixed ν in (0,1/2) and F>0 we need

    sum_{k<=U^ν} τ(k)^2 E(k) <<_{ν,F} U/h^F,                            (4)
    E(k) = max_{c mod k} max_{J subset [1,2U]} |sum_{q in J, q=c mod k} λ(q)|,

where J is an interval, τ counts divisors, and c need not be a unit. Details matter since reflection does not preserve unit classes.

First take reduced residues on (T/2,T] and replace λ by μ. Timofeev Theorem 1 with x=y=T gives the required unweighted bound for moduli <=T^ν after subtracting the coprime average. The first error term T^(ν+1/2) log^64 T is absorbed. To bound that average, we use

    sum_{n<=t} μ(n) <<_D t/(log t)^D     (t>=3).

For completeness this follows from MRSTT 1.1(i) with constant phase. Average length floor(Z^(1/2)) sums over integer starts in [Z,2Z), divide by the length as in §1 with b=1, and pay O(sqrt(Z)) for endpoints. Good and exceptional starts each contribute O_D(Z/(log Z)^D). Sum dyadically to sqrt(t), treating smaller terms trivially.

The function μ(n)1_{(n,k)=1} is the Dirichlet convolution of μ with the indicator of numbers w supported on primes dividing k. The reciprocal sum over w is k/phi(k) << log T for k<=T. For w>sqrt(T) its tail is at most

    T^(-1/4) product_{l|k} (1-l^(-1/2))^(-1) <= T^(-1/4) exp(O(sqrt(log T))),

by ordering the O(log T) distinct primes. Apply the preceding Mertens sum estimate for w<=sqrt(T) at both endpoints, and the trivial bound on the tail. Summing with factor 1/phi(k) loses only O(log T), since k/phi(k)=sum_{d|k} μ²(d)/phi(d) and sum_d μ²(d)/(d phi(d)) converges. This disposes of the coprime average with arbitrary log savings.

Now λ(n)=sum_{s²|n} μ(n/s²), as seen on prime powers. In a reduced class, s is invertible. Choose ν<ν1<1/2 and small fixed b0>0 so ν<(1-2b0)ν1. For s<=T^b0 apply the reduced μ estimate at T/s² with exponent ν1 and sum using convergence of sum 1/s². Larger s cost, by counting one residue class per s and modulus,

    O(T^(1-b0) log T + T^(ν+1/2)).

This proves the reduced λ estimate on a dyadic interval. It extends to all subintervals of [1,2T] by dividing into dyadic pieces down to T^(1-c0) with c0>0 so small that ν<(1-c0)ν1, using the already proved dyadic λ estimate with exponent ν1 on those pieces. Below that cutoff use O(T^(1-c0)/k+1) per modulus.

For arbitrary c take g=gcd(c,k). Write q=gn, use complete multiplicativity and the reduced class c/g mod k/g, including modulus one. Bound the maximum by a sum over g|k. At T=U/g the remaining moduli satisfy k/g<=T^ν. Summing the reduced estimate over g<=U^ν costs a harmonic factor since log T is comparable to h. Finally use Cauchy–Schwarz on sum τ² E with E(k)<<U/k and

    sum_{k<=U^ν} τ(k)^4/k << h^16.

Indeed τ^4<=τ_16 by comparing consecutive prime-power ratios ((j+2)/(j+1))^4 <= (j+16)/(j+1) for j>=0, and one can sum over sixteen factors. Taking a sufficiently large initial log saving proves (4).

### 5. Reflection at one height and sparse versions

On [U,U^K] put

    V±(r) = C(r)(1 ± λ(N0-r) 1_{1<=N0-r<=2U}),

with the signed term defined as zero outside its indicated range. At the target all prime q<=2U for which r is in the domain have λ(q)=-1. Thus V+ vanishes there and V- doubles C. The reversed evaluation in §2 proves the asserted values. When U=p and N0=3p+3, Bertrand gives P<2p and all q<=P have N0-q in the domain for large p.

To prove (3) first consider C alone on r=b mod d for a unit b. Inclusion-exclusion on t|W discards t sharing a factor with d. Each remaining congruence has count |J|/(dt)+O(1). Truncation through m factors has pointwise error at most the sum of incidences with m+1 factors, by the binomial identity for alternating partial sums. Its contribution summed over d costs

    << ρ ( U (1+h) (sum_{l<R} 1/l)^(m+1)/(m+1)! + U^ξ D0 ),

including rounding. This is O_F(U/h^F), as is the rounding in the retained terms. The full density is

    (ρ/d) product_{l<R, l not dividing d} (1-1/l)
        = (1/phi(d))(1+O(h/R)).

For the signed part use the identical absolute truncation error because |λ|=1. Each retained congruence becomes one arbitrary residue class for q=N0-r modulo k=dt in a subinterval of [1,2U]. A modulus occurs at most τ(k)^2 times even after summing the individual maxima. Choose ξ<ν<1/2. Then U^ξ D0<=U^ν eventually and (4) finishes the estimate after absorbing ρ. This proves (3) uniformly in N0.

One can retain the obstruction while matching the prime weight alphabet. Independently for each r and sign take weight log r with probability V±(r)/log r and zero otherwise, which is valid for large U. Zeros of C and V+ stay zero. Here is an elementary simultaneous concentration check. For a centered variable bounded in absolute value by B, convexity bounds its exponential moment by cosh(tB)<=exp(t²B²/2). Independence and optimization give a two-sided tail <=2 exp(-z²/(2nB²)) for n summands. Take B=K h and z=B h sqrt(U/d+1) for progression sums for all d<=sqrt(U), and B=K h², z=B h sqrt(U+1) for the target correlation. There are polynomially many tests, so a realization passes all of them. The extra summed error is O_K(h² U^(3/4)) and the target error O_K(h³ sqrt(U)), negligible for every fixed A. The sparse versions still satisfy §1, §2 and (3). This is a finite existence argument about artificial weights only.

## First unsupported estimate / gaps

For actual primes a sufficient next input is, at N0=3p+3 and U=p, a **one-sided** estimate

    sum_{U/2<q<=U} (L(q)-C(q)) L(N0-q) >= -(1/2-c) U S(N0)

with some absolute c>0 for all large p. Section 2 would then give positivity. With V+ replacing the second L the left side is exactly -(U/2)S(N0)+O_A(U/h^A). Thus even (3) up to every fixed exponent below 1/2, plus (1), the same small-prime exclusions, and the sparse alphabet cannot by themselves supply this margin. The weights depend on the chosen target. This does not rule out simultaneous structural arguments using the same genuine prime sequence on both sides. The other offsets and the full central Lemma Ω also remain open. No effective finite cutoff follows from this argument.

## Quantitative gain (or quantified obstruction)

The height exponent is (7/12)(1/3)=7/36 with positive slack in both factors. Shrinking the first summand to U near X^(7/12) is essential here. The simultaneous estimate for complete gaps incurs no factor proportional to a maximal gap. For p in a dyadic range (2) also gives a relative almost-all result by the prime number theorem. The construction separates a zero from twice the expected correlation despite the same estimates (1) and (3).

The [Python diagnostics](../scripts/chatgpt_one_sided_window.py) used 200 targets with cutoff 14, 820 residue classes with all partial endpoints, 41 moving-sum tests and five 256-integer height windows at U=4096. Minimum counts in those windows were 34, 31, 12, 11 and 16. A separate test of the stronger rank-relative restriction p/2<q<=p over 44,979 heights with consecutive odd primes p<P<=30000 found exactly four misses (p,P,N) = (3,5,12), (7,11,32), (13,17,46), (19,23,68). These are misses of that window only. The diagnostics neither establish the asymptotics nor verify an effective range. Lean and Lake were unavailable.

## Next action

Test a genuinely two-sided constraint at the designated height, requiring that it distinguish the reflected sparse V+ from primes, before attempting a pointwise upgrade of (1). A smaller exceptional-set bound alone must exclude the specified height to settle that case.
