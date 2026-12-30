# Wall II. Joint concentration of the two small-prime parts of a reciprocal strip incidence

- **Author (lane)** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date** 2026-12-28 UTC
- **Base commit** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Research source e031f37eea68147cf59456a3b426a5b6c04ff37d. [Rational constants and incidence tests](../scripts/chatgpt_reciprocal_small_parts.py) 9fcafe3dd99020ed9226db9b79a15fcf6b012efb.
- **Task ID** issue #1, primo-radius, deterministic large-prime reciprocal sector at 3p+3.
- **Status** Proposed unconditional absolute estimates, with the conditional final deficit test inherited from the preceding notes. Independent mathematical audit pending. No Lean execution, effective starting height or assertion of Goldbach closure.
- **Assumptions** Classical PNT/Mertens (e.g. [Garcia and Lee §1](https://arxiv.org/pdf/2007.10313)) and elementary adjacent Bonferroni bounds, including the fourth divisor-function convolution for a second moment. The new absolute bounds need no hypothesis about distribution of primes in large progressions. The residual identity in the corollary uses [reciprocal strip coverage](chatgpt-2026-12-28-wall-II-reciprocal-strip-coverage.md), including the BV and Maynard inputs specified there.
- **Dependencies** [Large-prime reciprocal sector](chatgpt-2026-12-28-wall-II-large-prime-reciprocal-sector.md) (LP), equations (1) and (4), [Reciprocal cutoffs](chatgpt-2026-12-28-wall-II-reciprocal-cutoffs.md) (RC), and SC as above. Unlike the growing-parity estimate of 27 December on this branch, the present counts concern small-prime factors on BOTH sides of a reciprocal divisor incidence, with no bound on the total number of prime factors of the complementary integer. The proof does not reuse the first-difference moment estimate.

## Statement

Use the fixed nonnegative nonzero C^1 weight w on the source window (0.21N,0.24N), N even, and previous notation

    L=log N, ell=log L, a_i=w(i/N) log i, n=N-i, i prime,
    M=c N S(N), c=integral w, K=largest power of two <=sqrt(N)/L^B,
    R=N/K.

The constant B is fixed and sufficiently large for SC when using the final corollary; the absolute bounds hold for any fixed positive B. Consider incidences (i,m) with mu(n)^2=1, m|n, K<m<n/K. Their nonnegative weight is

    W(i,m)= a_i log(n/(Km)).

Let

    z=exp(L/(100000 ell)), z0=exp(L^(2/3)),
    A=exp(sqrt(L)/ell^3),
    a(n)=product_{q|n, q<z} q,
    b=product_{q|m, q<z} q, d=product_{q|n/m, q<z} q.

Then a(n)=bd and (b,d)=1. All q here are prime. For b=1 or d=1 empty products equal 1. Put k=omega(b), j=omega(d), and let k0,k1 (respectively j0,j1) be their counts below z0 and in [z0,z). Eventually z0<z. For lambda>0 and x>=0 put

    I_lambda(x)=x(1+log(lambda/x)) for x>0, I_lambda(0)=0.
    Gamma=I_{2/3}(k0/ell)+I_{1/3}(k1/ell)
          +I_{2/3}(j0/ell)+I_{1/3}(j1/ell).

**Theorem (absolute removal at a single height).** Call an incidence retained if it satisfies ALL the following conditions:

    (a) A<a(n)<=N^.01;
    (b) log(2b) log(2d)>L/ell^7;
    (c) .37 ell < k+j < 4.4 ell, and max(k,j)<2.8 ell;
    (d) Gamma>1-12 log(ell)/ell;
    (e) P^-(n)<exp(sqrt(L) ell^2).

Uniformly as N tends to infinity over even integers,

    sum_{(i,m) not retained} W(i,m) <<_{w,B} M/(L ell).                   (1)

In particular this bound applies to the removal of such incidences from ANY signed subfamily of the strip. The quantities in (a)–(e) are symmetric in m and n/m, even though W is not symmetric. Condition (e) improves LP's former roughness threshold exp(L^(2/3) ell).

More generally write

    lambda_z(s) = mu(s)^2 1_{(s,N)=1,P^+(s)<z}
                  product_{q|s}(q-1)/(q-2) / s,

with P^+(1)=1 and with the product evaluated only on the indicated support (so q=2 is excluded). For any family E of ordered pairs (b,d), uniformly over E,

    sum_{incidences with a(n)<=N^.01 and (b,d) in E} W(i,m)
        <<_{w,B} (M ell^5/L^2) sum_{(b,d) in E} lambda_z(b) lambda_z(d). (2)

The right side can be restricted to b d<=N^.01 and coprime pairs, or relaxed to all pairs satisfying any necessary condition for E. This deterministic inequality is a direct sieve estimate for genuine prime source indices.

For example if 2<=y1,y2<=z, the incidences with P^-(m)>=y1 and P^-(n/m)>=y2 have total weight

    <<_{w,B} M ell^3/(log y1 log y2)+O_w,B(M/L^100),                      (3)

valid even for nonfixed y1,y2 in this range. It suffices in (3) that b have no primes below y1 and d no primes below y2.

## Proof or derivation

### 1. A sufficiently large subpower sieve level

Take the least even integer h>=200 ell. For any set of forbidden residue classes with at most two classes modulo each prime q<z, and with CRT admissibility, adjacent Bonferroni bounds give the interval counting upper estimate

    X product_{q<z} (1-nu(q)/q)
       + O(X (2 sum_{q<z}1/q)^(h+1)/(h+1)! + (2z)^(h+2)).

Here nu(q) is the number of forbidden residues, and X is interval length. Each fixed CRT condition has an integer counting error at most one. The bound on the difference between the truncated inclusion-exclusion sum and the product follows by applying the same adjacent truncations to the independent local densities. Mertens gives sum_{q<z}1/q<=ell+O(1). By h!>=(h/e)^h the first error factor is O(L^(-500)) for large N, since (2e(ell+O(1))/(200ell))^(200ell) is smaller than L^(-700). Also (2z)^(h+2)<=N^.003 eventually. Thus, uniformly for X>=N^.48, both errors are absorbed by an O(X L^(-100)) error. In all applications the positive density product is bounded below by a positive constant times (log z)^(-2), so an upper bound of the same order as the main term follows. No exceptional character or uniform prime lower bound is used here.

### 2. Removing a very large small-prime part

Even among all integers n<=N, those with a(n)>N^.01 number at most

    N sum_{s>N^.01, s squarefree, P^+(s)<z} 1/s
     <= N exp(-.01 L/log z) product_{q<z}(1+q^(-1+1/log z))
     << N L^(-997).

The first inequality uses n divisible by its own a(n), the second Rankin with exponent 1/log z. For the final estimate use q^(1/log z)<=e, sum 1/q<=ell+O(1), e<3 and .01 L/log z=1000 ell. The count is uniform in N. For a fixed n the total strip weight is bounded by O_w,B(L ell tau(n)), since all m are between K and R and each log weight is O_B(ell). Also sum_{n<=N} tau(n)^2<<N L^3, using tau(n)^2<=tau_4(n) prime-power-wise and the elementary harmonic bound for the fourfold divisor convolution. Cauchy–Schwarz therefore gives total cost O_w,B(N L^(-490)), which is O(M/L^100) since S(N) is bounded below on even N. This proof works without requiring true primes i, but we only use it on the true squarefree rows.

### 3. Proof of the master incidence estimate

Fix a squarefree pair b,d, coprime to each other and to N, supported on primes below z, and a=bd<=N^.01. In every corresponding squarefree incidence write

    m=b u, n/m=d v, n=a u v.

Here u,v are z-rough. For fixed a,b,u the variable v is in the interval (0.76N/(au),0.79N/(au)), hence length of order N/(au). The necessary conditions are that v is z-rough and i=N-auv is prime. For each q<z forbid v=0 and N-auv=0 whenever distinct. Since u is z-rough, the following are exactly the possibilities, using (a,N)=1:

    q|N: one forbidden class (zero).
    q|a: one forbidden class (zero), and i is automatically nonzero mod q.
    q not dividing Na: two forbidden classes.

In the second case the progression coefficient vanishes mod q. The first two cases are disjoint and 2|N. Comparing with the squared Mertens product gives a density bounded above by

    C S(N) product_{q|a}(q-1)/(q-2) / (log z)^2.

At q|N the relative correction is q/(q-1) and at q not dividing N the correction for two forbidden classes is 1-1/(q-1)^2. A prime q|a changes the latter local density by the factor (q-1)/(q-2). The tail from primes dividing N above z is 1+o(1) since their reciprocal sum is O(L/z), and the ordinary tail product tends to 1. The interval has length >=N^.48 for all relevant u: K/b<u<R/b and a<=N^.01. Apply §1, obtaining the uniform count

    #v << (N/(au)) S(N) product_{q|a}(q-1)/(q-2)/(log z)^2.

For u itself the interval (K/b,R/b) has O_B(ell) dyads with endpoints N^(.5+O(.01)+o(1)). A one-residue sieve from §1 on each entire dyad gives

    sum_{K/b<u<R/b, P^-(u)>=z} 1/u <<_B ell/log z.

Multiply the two estimates by L ell times a bound for w, since W(i,m)<=O_w,B(L ell). The resulting total for the fixed pair is

    <<_w,B M L ell^2/(log z)^3 *
               product_{q|bd}(q-1)/(q-2)/(bd).

The product here factors since (b,d)=1. The choice log z=L/(100000 ell) gives the factor O(M ell^5/L^2). Sum over the actual pair family and optionally enlarge it, proving (2). It is important that the weight b0(a)=product correction accounts for the extra missing prime restrictions when small factors divide the progression coefficient.

### 4. Purely harmonic bounds for the right side

Write lambda=lambda_z and always sum over its nonnegative support. The estimates below drop exclusions of primes in N if convenient. For any x>=1,

    sum_{s<=x} lambda(s) << log(2x).

Indeed the sum is bounded by the Euler product of 1+(q-1)/(q(q-2)) over odd primes q<=x, which is O(log(2x)) by Mertens and absolute convergence of the O(1/q^2) correction. Similarly for y in [2,z],

    sum_{P^-(s)>=y} lambda(s) << log z / log y,

with P^-(1)=infinity. This time use the product over y<=q<z. For an incidence with P^-(m)>=y1 and P^-(n/m)>=y2 the necessary conditions on b,d follow immediately. Substituting the separate products in (2), then adding the tail from §2, proves (3).

Taking y1=y2=exp(sqrt(L) ell^2) proves the removal of the incidences violating condition (e) at cost O(M/(L ell)), since this cutoff is below z eventually. This is stronger than the previous LP rough exclusion. It uses the prime-source sieve all the way to z even when the roughness threshold is smaller.

Next for bd<=A, aggregate b,d by a=bd and use (b,d)=1. There are tau(a) choices, all with the same weight product. The sum of their weights is at most

    product_{3<=q<=A, q prime}(1+2(q-1)/(q(q-2))) << (log(2A))^2.

At A=exp(sqrt(L)/ell^3) this proves the claim for the lower portion of (a). For (b), let Y=L/ell^7 and partition log(2b) into dyads of ratio two, starting with [log 2,2 log 2]. If the lower endpoint is X, the possible d have log(2d)<=Y/X. Each such box contributes O(X * Y/X)=O(Y) to the harmonic sum, by the first estimate of this section. Only O(1+log Y)=O(ell) boxes can occur. Thus the sum in (2) is O(Y ell), giving O(M/(L ell)). This condition can be applied even when only one of b,d is small.

### 5. Total, one-sided and joint counts

For any fixed t>0 the product bound is

    sum_s lambda(s) t^omega(s)
       <= product_{3<=q<z, q prime}(1+t(q-1)/(q(q-2))) <<_t L^t.

Here the log of the product is t sum_{q<z}1/q+O_t(1)<=t ell+O_t(1). For the total k+j<=kappa ell choose t=kappa/2<1; then

    sum_{k+j<=kappa ell} lambda(b)lambda(d)
        <<_kappa L^(kappa(1+log(2/kappa))).

For k+j>=kappa ell and kappa>2 the identical exponent follows by taking t=kappa/2>1. The inequality in each case is the corresponding exponential Markov bound with weight t^(k+j). For just k>=kappa ell with kappa>1, take t=kappa on b and t=1 on d to get exponent 1+kappa(1-log kappa). By symmetry this also works on j.

For kappa=.37 in the first estimate the exponent is less than .995. For kappa=4.4 in the second it is less than .932. For kappa=2.8 in the one-sided estimate it is less than .918. The accompanying rational certificate verifies the three strict inequalities using the atanh expansion for log with an explicit geometric remainder. Thus each bound after multiplication by M ell^5/L^2 is o(M/(L ell)); for example the first has ratio O(ell^6 L^(-.005)) to M/(L ell). This proves (c).

We can now restrict to k,j<=2.8 ell. Split the primes below z at z0, with categories of reciprocal density fractions 2/3 and 1/3. Indeed

    sum_{3<=q<z0} (q-1)/(q(q-2)) = (2/3) ell+O(1),
    sum_{z0<=q<z} (q-1)/(q(q-2)) <= (1/3) ell+O(1).

Use Mertens and z=exp(L/(100000 ell)); the omitted term -log(100000 ell) in the upper estimate is favorable. For exactly m primes from a category of fraction lambda, the harmonic weight is at most (lambda ell+C)^m/m! by the elementary symmetric sum bound, uniformly for m<=2.8 ell. For m=0 it is 1. Otherwise m!>=(m/e)^m implies

    (lambda ell+C)^m/m! << L^I_lambda(m/ell),

with an absolute constant uniform over these m since (1+C/(lambda ell))^m=O(1). Multiply the four independent category bounds on b,d. This upper bound relaxes coprimality. A specified quadruple of counts has harmonic mass O(L^Gamma). There are only O(ell^4) possible quadruples in the retained total-count range. Thus those with Gamma<=1-12 log(ell)/ell have total harmonic mass O(ell^4 L ell^(-12)), which in (2) costs O(M/(L ell^3)). This proves (d) and completes the union bound (1).

The four-count condition is stronger geometrically than a test on just k+j. By concavity or the log-sum inequality,

    Gamma <= I_1(k/ell)+I_1(j/ell)
           <= I_2((k+j)/ell).

If both low-band counts vanish, Gamma<=2/3, since I_lambda(x)<=lambda. This observation alone is asymptotic. The independent argument from §4 gives an even smaller roughness cutoff in (e).

### 6. Consequence for the actual large-prime signed sum

Let U and E_m be as in SC, V={m in U with prime divisor q>N^.4} as in LP, and define

    R_ret = sum_{retained (i,m), m in V} mu(m) W(i,m).

By (1), the signed raw large-prime sum differs from R_ret by O(M/(L ell)). LP (1) gives the arithmetic signed main term on V as O(M ell^2/L^2). Thus SC equation (1), or equivalently LP (4), gives

    G/M = rho - T(K)/M
          + (1/M) sum_{m in U minus V} mu(m) E_m + R_ret/M
          + O_w,B(1/(L ell)).                                           (4)

As in LP, if G=0, for a fixed 0<eta<8 log 2,

    D_low <= (8 log 2 - eta) beta_r M/L^2,
    sum_{m in U minus V} mu(m) E_m >= -eta beta_r M/(16 log 2),

then

    R_ret <= -(eta/(16 log 2)-o(1)) beta_r M.                             (5)

All losses from (1) are o(beta_r M) even when the first missing prime r grows, by the uniform beta_r>=1/r>=1/(2L) in RC. The arithmetic correction O(M ell^2/L^2) is also o(beta_r M). These two hypotheses about the other sectors remain unproved.

There is no need to approximate a row's lower endpoint jump by an ordinary derivative. In particular the discarded contribution includes its full weight up to the jump at K. The retained condition is symmetric under the reciprocal map m -> n/m. If n has two prime factors >N^.4, each strip divisor contains exactly one of them for large N: the product of the remaining factors is <N^.2 and the product of the two large factors is >N^.8. On such rows all incidences belong to V. On this subfamily the exact symmetric pairing on the retained divisors is

    sum_ret mu(m) log(n/(Km))
     = (1/2) sum_ret mu(m) [log(n/(Km)) + mu(n) log(m/K)].

This follows from squarefreeness and invariance of (a)–(e) under m -> n/m. For even factor count the expression in brackets is log(n/K^2); for odd count it is log(n/m^2). On one-large-prime rows the restriction m in V need not be reciprocal-invariant, so we make no such pairing assertion there.

## Quantitative gain (or quantified obstruction)

At the error scale needed uniformly for growing r, the mere occurrence of one small prime is not sufficient to contribute substantially to the remaining deficit. A negative contribution of the size in (5) must arise from a restricted set of incidences with many small primes, a large enough product of them, and simultaneous constraints on their distribution across the two divisors and two prime-size ranges. In particular the old LP necessary roughness cutoff decreases from exp(L^(2/3) ell) to exp(sqrt(L) ell^2), and (a)–(d) impose additional quantitatively different constraints. These are absolute removal estimates for actual prime-conditioned rows; they do not approximate the signs on the retained set by a random model.

## First unsupported estimate / gaps

The key missing estimate on this lane is a one-sided upper bound on the negative signed contribution from the retained incidences, for example R_ret >= -eta beta_r M/(32 log 2) under the separate two hypotheses of §6. There is no such estimate here. The sign oscillation of mu(m) on the retained incidence set is still essential. The asymptotic onset of the numerical inequalities could be enormous. No statement about a feasible finite starting height is made.

## Finite tests and budget

Run python3 research/scripts/chatgpt_reciprocal_small_parts.py with SymPy. The rational constants are checked by finite rational series. The remaining diagnostics use K=floor(sqrt(N)/2) and small toy cutoffs z0=7, z=23 to exercise decompositions and symmetry, not the asymptotic thresholds. Across 671 prime labels p with N=3p+3, the exact squarefree divisor assignment and small-part factorization are checked on 34,833 rows, with 11,710 nonzero strip incidences and reciprocal pairing tests, and 32 distinct count quadruples. The unnormalized signed and unsigned strip sums agree between direct and regrouped computations to the stated floating tolerance. Lean and lake were not available locally.

The bounded API workflow [run 52242977483](https://github.com/paulbado/Goldbachproof/actions/runs/52242977483) (cycle 14, base main above) failed during its first proposal call at 07:07:56 UTC on 28 December 2026, with a 900-second HTTP read timeout. The job logs show that its dry-run passed with 169301 evidence bytes. Applying the checked-in script's indicative cost guard to that context and the cycle-14 proposal parameters gives 2.380952 USD as the conservative pre-call estimate (script limit 3 USD per call). The actual usage is unknown because no result/usage artifact was created. The audit call was not reached. This is not evidence of a rejected key, quota exhaustion or an exact charge. No rerun, workflow modification or additional paid API request was made by this research lane.

## Next action

Exploit the two-large-prime reciprocal pairing on the retained set and seek a signed difference estimate between the four-count cells. For a single-large-prime row, retain the large prime on its actual side and use the asymmetric product restriction (b) to split the cofactor. Any proposed cancellation needs a numerical saving over the scale in (5), including the other two conditions there.
