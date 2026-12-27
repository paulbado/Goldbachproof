# A hybrid Möbius detector: complementary parity cancellations at near-linear heights

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** main observed 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; continuation of e816a83 and fa2f2a8 on the existing primo-radius branch (PR #138)
- **Task ID:** issue #1 / near-linear band 3p+3<=N<=4p / combined sharp and logarithmic scores
- **Status:** proved on paper, subject to independent review. Exact algebraic cancellation, a uniform analytic error bound on low-complexity rows, and a new explicit large-lcm reduction. Not a proof of Goldbach, nor of Wall II. No novelty claim for the basic Möbius inversion identities.
- **Assumptions:** ordinary PNT, Chebyshev, Mertens and the two-linear-form upper sieve of Myers, *A generalised Kummer's conjecture*, Glasgow Math. J. 52 (2010), 453–472, Lemma 5.4, p. 466, DOI 10.1017/S0017089510000340 (same as PR #138, inequality (5)). For the small-lcm cancellation use PR #137's unconditional Bombieri–Vinogradov/zero-free-region variant with sufficiently large fixed B; under RH/prime-AP GRH that PR permits B=6.
- **Dependencies:** PR #137 (small-modulus cancellation), PR #138 (weighted multiset bounds, central incidence counts), logarithmic-weight follow-up e816a83 (odd-distinct parity cancellation), neighbouring-height follow-up fa2f2a8, and PI's original reflected progression method. This note applies uniformly to a wider near-linear interval, not just N=3p+3.

## Statement

Let P grow through primes, N even with 2P<=N<=4P, L=log P, ell=log L, D=floor(sqrt(P)/L^B), B>=6 fixed. Set I={i odd prime <=P: gcd(i,N)=1}, a=N-i. Thus P<=a<=4P. Write b=rad(a), Omega(a) for prime factors with multiplicity, omega(a) for distinct factors. Define

    U_x(a)=sum_(d|a,d<=x) mu(d),
    J_x(a)=sum_(d|a,d<=x) mu(d) log(x/d),
    W_D(a)=J_D(a)/log D,
    K_D(a)=U_D(a) W_D(a),
    R=floor((1/4) ell), y=exp(L^(1/100)),
    H(N)=prod_(q>2 prime|N) (q-1)/(q-2).

**Exact detector.** At x=sqrt(b), the normalized product U_x(a) J_x(a)/log x equals 1 if b is prime (including prime powers a) and 0 if b has at least two prime factors. Both identities hold at each integer a>1. For squarefree a this is precisely the prime indicator.

**Theorem A (unconditional hybrid transfer).** Uniformly for the indicated N,

    sum_(i in I, a composite, Omega(a)<=R) |K_D(a)|
      <<_B P/L^(2+3/100).                                  (1)

Both parity classes now disappear for the SAME score in absolute value in a growing factor-count range. The range .25 loglog P is smaller than the .35 loglog P range of the separate sharp and logarithmic scores. This is a substantive tradeoff for controlling their product, not an improvement of the factor-count range.

**Theorem B (exact lcm reduction).** For squarefree m define

    lambda_D(m) = sum_(d,e<=D, [d,e]=m) mu(d) mu(e) log(D/e)/log D.

It is zero for nonsquarefree m and m>D², satisfies |lambda_D(m)|<=3^omega(m), and **lambda_D(m)=mu(m) for every m<=D**. For squarefree m=qr>D with q,r distinct primes <=D it equals 2-log(m)/log D>=(0), strictly positive.

Put G=#{i in I: a prime}, R_high=sum_(i in I, Omega(a)>R) K_D(a), and B_m=#{i in I: i=N mod m}. Under the small-cutoff estimate of #137 (unconditional for B sufficiently large), we have

    G = sum_(D<m<=D², gcd(m,N)=1) lambda_D(m) B_m
          - R_high + O_B(P/L^(2+.03)).                     (2)

Thus the new explicit closure target is a uniform positive gap of size c P/L² between the large-lcm weighted sum and the high-complexity residual. This gap is OPEN. The low-complexity contribution in (1) is no longer split into even and odd residuals, but the large-lcm analytic range is much more difficult than a single cutoff. Theorem A does not alone give a prime-pair lower bound.

For all sufficiently large p with P its next prime, the entire target band 3p+3<=N<=4p lies in [2P,4P]. A prime complement among I would exclude BadFamily at that height. Neither the first-failure chain nor any restriction on N modulo p is needed for the hybrid transfer bound.

## Proof or derivation

### 1. Complementary parity at the radical

All nonzero mu(d) in U and J are supported on divisors of b. Since b>1 is squarefree, no divisor is equal to sqrt(b). Pair d and b/d.

If omega(b) is even, mu(b/d)=mu(d). Because the full Mobius sum is zero, the low-half sum is zero exactly. Hence U_sqrt(b)(a)=0.

If omega(b) is odd, mu(b/d)=-mu(d). The logarithmic weights log(sqrt(b)/d) and log(sqrt(b)/(b/d)) also have opposite signs, so the paired contributions are equal. The full weighted sum equals Lambda(b) by Mobius inversion. Therefore 2J_sqrt(b)(a)=Lambda(b), which is zero for composite squarefree b. If b is prime, U_sqrt(b)=1 and J_sqrt(b)=log(sqrt(b)). This proves the detector identity and explains why prime powers must be removed in the transfer estimate.

For arbitrary positive x, J_x is continuous piecewise affine as a function of log x, with slope of absolute value <=2^omega(a). New terms at divisor crossings vanish at the crossing. Thus

    |J_x(a)-J_t(a)|<=2^omega(a)|log x-log t|.               (3)

Also |U_D|, |W_D|<=2^omega(a)<=2^Omega(a) since each normalized logarithmic weight belongs to [0,1].

### 2. Uniform weighted row count for low complexity

Let alpha=1/4, z=alpha/4=1/16, beta=4z-alpha log z = (1+log 16)/4 = 0.943147180559945... < .9432.

For every actual row with Omega(a)<=R, select the largest prime factor v, write a=kv. Then v>=P^(1/R)>Z=P^(1/(3R)), k<=4P/Z, gcd(k,N)=1. The two-linear-form upper sieve of #138 (5) supplies the bound

    #{v prime: N-kv prime in I} << H(N) h(k) R² P/(k L²),

where h(k)=prod_(q>2 prime|k)(q-1)/(q-2). This bound is applicable to all k arising from actual rows; further constraints may be dropped only after using it. Put h*(k)=prod_(q^e||k) h(q)^e. Using nonnegativity, the weighted row count is

    sum_(i in I, Omega(a)<=R) 4^Omega(a)
      << H(N) R² P/L² * sum_(Omega(k)<=R-1, k odd, q|k=>q<=4P)
                                   4^Omega(k) h*(k)/k
      << H(N) R² P/L² * z^(-R)
                      prod_(3<=q<=4P prime)(1-4z h(q)/q)^(-1)
      << H(N) R² P/L^(2-beta).                            (4)

The product is O(L^(4z)) by Mertens and convergence of sum 1/q² (4z=1/4). This is a deterministic upper bound, not a distribution model. H(N)<<ell uniformly as in #138.

### 3. Removal of large squares and prime powers

For every q>y with q²|a the number of possible integer labels i<=P is O(P/q²+1). Sum over q<=sqrt(4P), even over all integers, and multiply by 4^R. This bounds the total absolute hybrid score of such rows by

    O(4^R(P/(y-1)+sqrt(P)))=o(P/L^A)

for every fixed A. Composite prime powers <=4P number O(sqrt(P) L), also negligible after multiplication by 4^R. On the remaining rows all repeated prime factors are <=y, whence

    log(a/b)<=R log y, 
    |log D-(log b)/2|<<_B ell+R L^.01.

Write T=1+ell+R L^.01. The normalizing log D is asymptotic to L/2 uniformly.

### 4. Odd-distinct factors

On the remaining odd-distinct composite rows, omega(b)>=3 and J_sqrt(b)=0. Apply (3) and bound |U_D|<=2^Omega(a). Thus

    |K_D(a)|<<_B (T/L) 4^Omega(a).

By (4) their total is <<_B H(N)R² T P/L^(3-beta).

### 5. Even-distinct factors: weighted central-incidence estimate

For even omega(b), U_sqrt(b)=0. Then |U_D(a)| is at most the number of squarefree divisors of a between D and sqrt(b), inclusive for the upper bound (endpoint contributions to the inequality are harmless). By §3 every such d lies in the common window

    A = D exp(-C_B T) <= d <= B' = D exp(C_B T),

where C_B can be chosen fixed; log(B'/A)=O_B(T). Since T=o(L), every such d and a/d is >=P^(1/3) eventually. Select the largest prime u of d and v of a/d, so both are >=Z; they are distinct and each occurs only once in a because Z>y and large square rows were removed. Write d=u c and a/d=v f. The tuple (u,v,c,f) determines both a and d. We may count additional tuples to upper-bound the count, but not undercount the incidences. For a fixed c,f,u put k=u c f and apply the same two-form sieve to v and N-kv, valid since k<=4P/Z and gcd(k,N)=1 for actual rows. We bound h(k)<=h(u)h*(c)h*(f) and use |W_D(a)|<=2^Omega(a)=4 * 2^(Omega(c)+Omega(f)).

For fixed c,f, the admissible u lies in [A/c,B'/c] and u>=Z. Its weighted reciprocal sum, by dyadic decomposition and Chebyshev, is <<_B R(1+T)/L. The remaining double multiset sum is bounded by

    sum_(Omega(c)+Omega(f)<=R-2) 2^(Omega(c)+Omega(f)) h*(c)h*(f)/(cf)
      <= z^(2-R) prod_(3<=q<=4P prime)(1-2z h(q)/q)^(-2)
      << L^beta.

Indeed the first-order log of the product is 4z ell; the factor z^(-R) contributes -alpha log z. This bound permits c,f to be nonsquarefree and to share smaller prime factors; that enlargement is safe after applying the sieve. Multiplying the bounds gives

    total even-distinct score <<_B H(N) R³ (1+T) P/L^(3-beta).

The odd bound, large-square loss and prime-power loss combine with this. Since 1-beta-.01>.0468 and H(N),R and ell contribute only powers of ell, an O_B(P/L^(2+.03)) bound follows. This proves Theorem A; no estimate on Omega>R has been asserted.

### 6. Expansion of the product and cancellation of every small lcm coefficient

Expand the product of the finite divisor sums and group by [d,e]=m. N-i is coprime to N on I, so only (m,N)=1 contributes. The weight log(D/e)/log D is between 0 and 1. If m is squarefree, every prime factor of m may be in d alone, e alone, or both: at most 3^omega(m) terms. For m<=D, every such pair of divisors is automatically allowed. The sum of the signs mu(d)mu(e) is the product of (-1)+(-1)+(+1)=-1 at every prime of m, hence mu(m). For the log e term, fix a prime q|m. The two possibilities at q which put q in e have signs -1,+1, cancelling exactly; all other primes sum independently. Therefore the weighted sum of log e is zero. This proves lambda_D(m)=mu(m) for m<=D, including m=1.

For m=qr>D, q,r distinct primes <=D, only the pairs (d,e)=(q,r),(r,q) are possible (no divisor containing both fits). Both signs are positive, giving the stated coefficient. At m=D² equality for these distinct integer primes cannot occur; the expression is positive.

The exact identity over actual prime labels is

    sum_(i in I) K_D(N-i) = sum_(m<=D², gcd(m,N)=1) lambda_D(m) B_m.

The part m<=D equals the sharp small-modulus Möbius sum of #137, O_B(P/L^5) under its stated assumptions. A prime a>=P>D contributes K_D(a)=1. Isolate high-complexity rows (R>=1 for sufficiently large P), apply Theorem A and subtract to prove (2).

An important consequence is that the new prime-pair signal cannot come from the small lcm range: its contribution cancels. Ordinary BV at level D does not bound the required prime-conditioned tail through D²=P/L^(2B). An appeal to Elliott–Halberstam at each fixed exponent <1 is also not automatically uniform at this moving near-full level. Any main-term computation for an independent residue model must be accompanied by a justified bound for the actual signed errors.

## First unsupported estimate / gaps

A sufficient estimate is

    sum_(D<m<=D²,(m,N)=1) lambda_D(m) B_m - R_high
       >= c P/L²

uniformly throughout the near-linear range for a fixed c>0 and sufficiently large P. Neither the high complexity term nor the signed sum at large lcm is controlled at that scale. R=.25 loglog P is growing but below the typical factor-count scale; one cannot call its complement negligible. The exact detector at sqrt(rad(a)) is not itself a prime-pair estimate. No Lean execution, independent referee review, effective threshold or finite coverage is claimed.

## Quantitative gain (or quantified obstruction)

The sharp and logarithmic scores cancel opposite parity classes separately. Their product cancels BOTH classes at the radical half-radius and transfers this cancellation to an analytically meaningful cutoff, with the uniform absolute error O(P/log^(2.03) P) on low-complexity composites. The newly exposed obstruction is explicit: a signed lcm sum with coefficients lambda_D and a high-complexity residual, not a comparison of B3 and B5 or a standalone even-parity residual. The gain costs a reduced complexity threshold and nearly full distribution level. It is not a monotone improvement of all previous estimates.

## Publication and next action

A possible autonomous paper is *Complementary parity cancellations in Möbius sums over reflected primes*. Its central claims would be the exact detector, uniform hybrid transfer, and large-lcm identity — not Goldbach itself. Publication suitability and originality require a literature review and independent proof audit. Organize the wider program into individually stated and proved propositions (bounded-height rank-chain exclusions; near-linear Möbius transfer; central-height Omega/distribution estimates; high-height gap). Only assemble Goldbach after the union of pointwise exclusions, the remaining wall and the finite-threshold obligations are all established. Do not publish unproved conjectural claims as theorems.

Next attack: use the exact lambda_D(m) expression to switch by lcm and separate coprime factors d/gcd(d,e), e/gcd(d,e). Seek an actual prime-conditioned signed estimate with a quantified margin; separately control the high-factor tail. Continue on the current PR branch; do not merge main.

### Finite diagnostics

Executed exact factor-vector checks on integers 3..40000: 19,849 even-distinct composites, 15,865 odd-distinct composites and 4,284 radical-prime cases (primes or prime powers). For an odd radical, each log-prime coefficient in twice J_sqrt(rad(a)) was computed exactly as sum mu(d)(1-2*1_(q|d)), d²<=rad(a). For an even radical the integer sharp sum was exactly zero. Prime-radical cases had the predicted normalized product 1. All checks passed.

Executed the same exact algebraic checks on 138,372 rank-height pairs p prime, 5<=p<=2000, 3p+3<=N<=4p even, P=nextprime(p), across 28,632,332 actual prime-conditioned rows with gcd(i,N)=1: 14,811,431 even-distinct, 6,777,132 odd-distinct, and 7,043,769 radical-prime. Checked lambda_D(m) coefficient vectors for m<=D, D=2..100 (5,049 checks); and the semiprime coefficient vectors above D (10,990 checks). All passed. These tests only certify finite algebraic identities, not the analytic errors or a proof of positivity.

Reproduction outline (language-agnostic): for each a factor rad(a), enumerate its squarefree divisors using subsets, maintain U=sum of signs over d²<=rad(a) and the vector c_q=sum mu(d)(1-2*1_(q|d)). Assert U=0 if even omega, c=0 if odd omega>=3, and U=c_q=1 for radical prime. For lambda_D group all squarefree pairs by lcm; store integer A=sum mu(d)mu(e), and B_q=-sum_(q|e) mu(d)mu(e); compare A=mu(m), B_q=0 for m<=D, and A=2,B_q=B_r=-1 for m=qr>D with q,r<=D.

No paid API calls, no edits to main.
