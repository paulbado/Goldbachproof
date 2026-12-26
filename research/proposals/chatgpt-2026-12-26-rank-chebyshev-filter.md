# Mur II: exact local Smith jumps and accelerated private-power tensor filters

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / OpenAI tensor arithmetic, deterministic private-power exclusion
- **Status:** elementary algebraic results and quantitative reduction proved; uniform analytic lower bound open. No claim of Goldbach closure.
- **Assumptions:** no AP2/AP3, GRH, EH or external analytic theorem. Classical integer Smith normal form and elementary Chebyshev polynomials. OpenAI's *The extended Riemann hypothesis for Dedekind zeta functions* is inspiration only, not a premise: [source, normalized Vandermonde example and tag-pressure theorem](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex), internal labels `r:normalized-vandermonde`, `r:admissible`, `r:tagpressure`. Their admissible tensor construction is not established for our family.
- **Dependencies:** definitions of private prime powers in #110; #111 for distinct-label obstructions to the subpower predecessor method. Independent of their proposed analytic bounds.

## Statement

Let P>=5 be prime, N>P even, L=log P and let l_i, 1<=i<=m, be the odd primes <=P, with x_i=N-l_i. Write F=product_i x_i. For q prime and e>=1 put n(q^e)=number of i with q^e dividing x_i. Let W_B=sum_{q^e>B, n(q^e)=1} log q. A positive W_B supplies a private power in the original family. In particular W_B=0 for every B in a failure of Williamson's condition. Only finitely many nonzero summands occur.

(A) For q>sqrt(P), let s_i and s_i^+ be the local Smith exponents of the square integer Vandermonde V=(x_i^j)_{i,0<=j<m} and its positive-power version V^+=(x_i^{j+1})_{i,0<=j<m}. The multiset of s_i^+ is obtained from the multiset of s_i by **replacing a single zero by u_q=sum_i v_q(x_i)** if u_q>0 (and no change if u_q=0). Hence for every integer r>=1,

    sum_i ((s_i^+)^r-s_i^r) = u_q^r.                              (1)

In a deficient family, u_q=n(q) for q>sqrt(P), because q^2>P allows at most one row with q^2 dividing it, and n(q) is either 0 or >=2. Without deficiency, u_q may include a higher power.

(B) For B>=1, every relevant modulus q^e>B is odd and n(q^e) <= M, where M=min(m, 1+floor((P-3)/(2B))). If M=1 or 2 there is an exact occupancy indicator of degree M. For M>=3 and d=ceil(sqrt(M-1) log P), set

    f(n)=n [T_d((M+2-2n)/(M-2))/T_d(M/(M-2))]^2,                 (2)

where T_d is the Chebyshev polynomial of the first kind. Define C_B=sum_{q^e>B} log(q) f(n(q^e)). Then uniformly in even N>P,

    0 <= C_B - W_B <= 4 m log N / P^4.                           (3)

One may replace f by exact interpolation if M<2d+1. Thus the moment degree required to detect private powers with the stated deterministic error is at most

    D=min(M, 2 ceil(sqrt(M-1) log P)+1).                           (4)

In particular in the full Mur II band log_P N<=2, taking B=sqrt(P) gives D=O(P^(1/4) log P) and error <=8 log P/P^3; taking B=P^.8 gives D=O(P^.1 log P) with the same error. Direct exact inclusion-exclusion has degree M=O(P^(1-t)) for B=P^t. The comparison concerns degree, not time complexity or an unconditional estimate of C_B.

## Proof or derivation

### 1. Primewise Smith identities (the arithmetic tensor interface)

For a subset I of k rows, every k-column minor of V is an integer polynomial alternant divisible by product_{i<j in I}(x_j-x_i); the first k columns attain this Vandermonde exactly. For V^+, additionally factor product_{i in I} x_i; again the first k columns attain equality. Indeed each difference divides the alternant polynomial by equality of rows, the distinct linear differences are pairwise nonassociate prime polynomials over Z, and the usual Vandermonde determinant gives equality. Thus the q-adic valuation of the k-th determinantal divisor is the minimum, over k-row subsets I, of the pairwise collision sum sum_{i<j in I} v_q(x_j-x_i), with the extra term sum_{i in I} v_q(x_i) for V^+.

When q>sqrt(P), distinct rows have difference of absolute value <=P-3<q^2, so every congruence collision contributes exactly 1. Split by residue mod q, with multiplicities b_r. Choosing j rows from a class costs binom(j,2), giving the marginal costs 0,1,...,b_r-1. For V^+ every nonzero residue class retains precisely these costs. In the zero class, if b_0=n>0, all valuations are 1 except at most one that can be e0>=1, since two multiples of q^2 cannot occur. Selecting j rows optimally uses the j least valuations and costs binom(j,2)+j for j<n, and binom(n,2)+n-1+e0 for j=n. The new marginals in that class are 1,2,...,n-1,n-1+e0 (the list is just [e0] if n=1), replacing 0 by u_q=n-1+e0. Every marginal list is increasing. Minimizing over k rows simply selects the k least marginals globally: each class is a prefix after resolving ties by its order. The successive differences of these minimum costs are the local Smith exponents by the determinantal-divisor characterization. This proves (1).

This identity has two consequences for a literal tensor transfer. For the normalized generating function G_q(z)=m^(-1) sum z^{s_i}, let H_q(z) denote its positive-power counterpart. For q>sqrt(P) and u_q>0, H_q=G_q-(1-z^{u_q})/m. Taking tensor powers of the matrices gives exactly G_q(z)^h and H_q(z)^h: Smith unimodular factors tensor to unimodular factors, and exponents add, with multiplicities, on a tensor of diagonal forms. At 0<=z<=1,

    0 <= (G_q^h-H_q^h)/h <= (1-z^{u_q})/m.

The normalized determinant log charge (the derivative at z=1) is likewise exactly additive in h. Thus taking simple tensor powers does NOT improve the per-degree local pressure. This is not a refutation of OpenAI's richer tag/digit construction, which does not merely tensor a fixed matrix.

At z=0 this is a rank filter: the ordinary modular rank r_q is the number of occupied classes, and the positive-power rank is r_q-1 when n(q)>0. This holds for all primes, by Vandermonde independence on distinct mod-q values, with nonzero rows scaled by x_i for V^+. Because labels are odd, r_q=m for odd q>(P-3)/2. Summing normalized tensor rank losses weighted by log q over q|F gives

    R_h = sum_{q|F, r_q=m} log q + E_h,
    -exp(-h/m) sum_{q|F,r_q=m}log q <= E_h <= exp(-h/m) theta((P-3)/2),

where the positive error comes only from noninjective odd moduli. More conveniently the absolute error is <=exp(-h/m) log F. Here q=2 never divides F. When all rows are deficient the main sum is zero, but this filter can miss a private power if other labels collide at the same base q. Part 2 targets *all* private powers directly and avoids global rank contamination; this is stronger than the simple rank filter.

### 2. Positive occupancy filter, with a square-root degree saving

The spacing between two odd labels in the same class modulo an odd q^e is at least 2 q^e, proving the claimed M bound. If q=2, n=0. M>=1. If M=1 use f(n)=n; if M=2 use f(n)=n(2-n); for any M exact interpolation is f(n)=n product_{r=2}^M ((r-n)/(r-1)), on the integer domain 0..M. These give exactly the singleton indicator.

An unaccelerated tensor expression is rank(E_{q^e} tensor (I-E_{q^e})^{tensor h})/(m-1)^h, where E is the diagonal projector onto the rows divisible by q^e. It is n((m-n)/(m-1))^h, exactly 1 for n=1 and 0 for n=0; for n>=2 it is <=n exp(-h/(m-1)). It requires h of order m log P for polynomially small error; using the occupancy cap M in the polynomial analog still requires order M log P (and exact interpolation degree M is better).

For the accelerated f in (2), f(0)=0, f(1)=1. For 2<=n<=M the Chebyshev argument is in [-1,1], so f(n)<=lambda n with lambda=T_d(M/(M-2))^(-2). For z0=M/(M-2), arcosh(z0)=2 atanh(1/sqrt(M-1))>=2/sqrt(M-1). Therefore T_d(z0)=cosh(d arcosh z0)>=exp(2d/sqrt(M-1))/2, and lambda<=4 P^(-4). Summing the pointwise error and using sum_{all prime powers} n(q^e) log q = log F <=m log N proves (3). No average over N and no independent residue model are used. If using exact interpolation the error is zero. M-1<=P^(1-t)/2 when B=P^t, proving the degree estimates (P grows through primes). The square-root/logarithmic degree is optimal in ORDER within the continuous-envelope approach: for a polynomial p of degree d normalized p(1)=1 and sup_{[2,M]} |p|<=epsilon, Chebyshev extremality after rescaling gives 1<=epsilon T_d(z0)<=epsilon exp(d arcosh z0); hence d>=log(1/epsilon)/arcosh z0. This is not a lower bound on all filters controlled only at integer occupancies.

### 3. Explicit arithmetic interface and what would close the band

Expand f(n)=sum_{j=1}^D a_j binom(n,j), with exact Newton coefficients a_j=sum_{i=0}^j (-1)^(j-i) binom(j,i) f(i). Define the shared-modulus moments

    M_j(B,N)=sum_{q^e>B} log(q) binom(n(q^e),j).

For j>=2 this equals a sum over j-element subsets I of prime labels of sum_{q^e>B, q^e|gcd_{i in I}(N-l_i)} log q. Such prime powers are <=(P-3)/2 when odd and the gcd divides every label difference in I. In contrast to AP2/AP3, these moments concern *the same prime power across different rows*, not multiple prime factors on one row. They enforce a private-power test rather than joint size histograms. The exact identity C_B=sum_j a_j M_j and (3) imply the sufficient uniform **signed moment inequality**

    sum_{j=1}^D a_j M_j(B,N) > 4m log N/P^4.                    (5)

for every even N in the band. If proved, it excludes deficient families in the full band by exhibiting a private prime power, without AP2/AP3. It is not necessary to prove an asymptotic for S in #111. However no uniform positive lower bound for (5) is proved here. For D<=M, the coefficients satisfy |a_j-(-1)^{j-1}j|<=lambda j 2^{j-1}, by bounding the Newton contribution of i>=2 with f(i)<=lambda i. Thus even the reduced degree still entails signed cancellations; independent upper estimates of all moments cannot be substituted for (5), and the analytic error budget for candidate moment approximations is sum_j |a_j| times their absolute errors.

The tensor arithmetic paper's prime excess and universal tag hypotheses are not verified for our signed occupancy statistic. The calculation isolates precisely what a nonmultiplicative arithmetic tensor inequality would have to exploit (one fixed N and the shared-modulus moments); mere normalization of Vandermonde tensor powers cannot provide the missing estimate.

## First unsupported estimate / gaps

(5), or any other uniform lower bound that exceeds the explicit error, remains open. No claim that the new tensor/filter degree gives a bound on C_B by itself; the filter is equivalent to a private-power detector up to controlled error. In particular no signed shared-modulus moment theorem has been imported from OpenAI or inferred from prime-predecessor Poisson–Dirichlet statistics. Complementary bands and effectivity remain separate. Lean was not executable here; companion Python independently checks the local Smith identity with integer matrices and the polynomial identities with exact integer/rational arithmetic: 1,122 independent Smith-profile comparisons and 12,070 pointwise filter checks, as well as Newton coefficient identities. For P=10000000019 prime and B=sqrt(P), M=50001; the conservative integral choice d=ceil(sqrt(M-1)) ceil(log_2 P) gives degree 15233 and the exact integer recurrence verifies lambda<=4/P^4. This is a degree certificate only, not a test of (5) at this large P.

## Quantitative gain (or quantified obstruction)

At B=sqrt(P) the exact inclusion-exclusion degree O(sqrt(P)) is reduced to O(P^(1/4) log P) with explicit uniform error <=8 log P/P^3 in the Mur II band. At B=P^.8 it is reduced from O(P^.2) to O(P^.1 log P). These are asymptotic orders, not numerical improvements at every finite P. The exact Smith jump (1) supplies arithmetic information for every high prime and its higher local moments, and the tensor-power inequality proves that naïve tensorization cannot amplify normalized pressure. The occupancy filter includes higher prime powers as well, so a positive lower bound needs only a private power, not necessarily a prime >P. No paid API calls, no reruns and no modifications to main.

## Next action

Attack the signed shared-modulus moment inequality (5) using N-dependent arithmetic and the exact congruence-collision structure, especially for B=P^t with t near 1 where D is smaller. Seek a genuinely new nonmultiplicative pressure inequality rather than an unsigned moment cap or a tensor power of a fixed Vandermonde. Audit the exact algebra and the scope of any external analytic inputs before using a positive estimate.
