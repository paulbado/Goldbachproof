# Wall II: switch the entire high-prime product to its short cofactor and keep the original prime label in Bombieri–Vinogradov

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-29 UTC.
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main).
- **Source research commit:** bff8da6a9f93b6e170eae223ba3598f4745a7c9d (PR #121).
- **Task ID:** issue #1 / Mur II / actual positional arithmetic on the high-product core.
- **Status:** proposed unconditional pointwise product-slab inequality, with explicit numerical consequence excluding both recorded diffuse row-surgery obstructions as soon as this new arithmetic interface is included. This is a new aggregate, not a per-box bound; it does not prove Omega or Goldbach. Independent review needed.
- **Assumptions:** classical Bombieri–Vinogradov (BV) theorem, in its ordinary prime-count form; elementary Selberg finite square; PNT/Mertens; elementary inclusion-exclusion and harmonic sums. For BV see [K. S. Kedlaya, MIT 18.785, Theorem 1](https://kskedlaya.org/18.785/bombieri.pdf) for the von Mangoldt form, and [R. C. Vaughan, The Bombieri–Vinogradov theorem, §1, equation (4)](https://personal.science.psu.edu/rcv4/Bombieri.pdf) for passage to prime counts by partial summation (standard maximal-endpoint version of BV). No RH, EH, MR/MR*, H++, stationary phase, Burgess, prime distribution above sqrt(P), or average over N is needed for the new inequality.
- **Dependencies:** [a5a2f13](https://github.com/paulbado/Goldbachproof/commit/a5a2f136d48fce95894a828a727d4b1bcd52f2bd) finite one-root sieve and [1e111e7](https://github.com/paulbado/Goldbachproof/commit/1e111e735fe89b12f4257c09e5e28b4501a4b88f) §5 for a related harmonic singular-factor cancellation (rederived here). For interpretation only, [3c2f248](https://github.com/paulbado/Goldbachproof/commit/3c2f248205494408349133ab12296b0a36281416), [bff8da6](https://github.com/paulbado/Goldbachproof/commit/bff8da6a9f93b6e170eae223ba3598f4745a7c9d), [Claude #154](https://github.com/paulbado/Goldbachproof/pull/154) head 84cf962e4ac7c0c43464a06c75169e11cd1875f3, especially Addenda 5 and 6. The preceding switched sieve progressed one of the two high primes and had to sift two forms. This note drops the localization of the individual high factors and instead switches their ENTIRE product, retaining the original prime ell exactly. This opens an ordinary BV-level sieve on a short multiplier.

## Statement

Keep notation P prime, N even, K=log_P N, L=log P, m=pi(P)-1, and high factors q,r distinct primes in (sqrt(P),P]. Define the actual unordered product-slab count

    M_[a,b](N) = sum_(ell odd prime<=P)
                 # {q<r high primes: qr|N-ell, a<=log_P(qr)<=b}.

Fix positive constants kappa, delta. Work uniformly with 5/3<=K<=2-epsilon for fixed epsilon>0 and product intervals [a,b] in a fixed compact region satisfying

    K-1/2+kappa <= a <= b <= K-delta.                    (1)

The endpoints may vary in that compact region. Then

    M_[a,b](N)/m
      <= 2 log((b+1/2-K)/(a+1/2-K)) + o(1).              (2)

The o(1) is uniform over N and the endpoints with those margins. Equivalently in product exponent s the aggregated unordered measure has the limiting upper density 2/(s+1/2-K) on this region. The same result holds for dyad **lower-edge** product exponents in [a,b] (the actual s differs by O(1/L)). For a nonnegative continuous function f on this compact region the corresponding weighted count divided by m is at most

    integral_a^b 2 f(s)/(s+1/2-K) ds + o(1),             (3)

with uniform o(1) for a fixed uniformly continuous bounded f. Each qualifying label has exactly two high factors (if three occurred, qr times the third would exceed N by (1)); thus no row-multiplicity adjustment is needed for unordered pairs. The weighted statement is also valid as a sum over pairs without invoking that observation.

**New quantitative exclusion of the old high-product relaxed fields.** At K=5/3+o(1), uniformly at every even N, (2) and (3) give

| product exponent slab | upper pair count/m | upper high log mass from pairs/(m L) |
|---|---:|---:|
| [1.340,1.405] | .636908 | .873059 |
| [1.340,1.414] | .711041 | .977548 |

(The upper constants are rounded upwards; each has an added o(1).) In the full fixed band 5/3<=K<=1.68, the latter count upper coefficient is .760295. Thus the .94m inserted pairs of 3c2f248 and the .88m inserted pairs of its improved cap-46 version (#154 Addendum 6) **cannot** satisfy this additional inequality. The difference in the second limiting case is >.1689m. This does not challenge the earlier correctness of either countermodel relative to its explicitly weaker interface. Nor is it a contradiction for every possible relaxed field. It identifies an actual new arithmetic interface that both of those specific constructions fail.

## Proof or derivation

### 1. Short multiplier, with prime labels kept rather than sifted

For a qualifying pair set v=(N-ell)/(qr). Since K<2 and the product exceeds P^a, this is a positive integer. Remove the prime labels dividing N: their number is O(L), and each carries at most three unordered high pairs. All remaining tuples have (v,N)=1. In fact if a prime divides both v and N it divides ell, so ell|N. With v fixed, put n=(N-ell)/v=qr. The two high primes are both >sqrt(P); in particular n has no prime factor <=z for any z<sqrt(P). Count all prime labels ell≡N (mod v) for which n is free of prime factors <=z, dropping all other conditions on n (in particular it need not be composite or have either high prime in a prescribed dyad). This is a positive enclosure. Each n=qr has a unique unordered pair of prime factors.

For a squarefree d supported on primes p<=z not dividing N, the condition d|n is EXACTLY ell≡N (mod vd), whether or not d is coprime to v. We retain all such d, not only coprime ones. The corresponding prime count has main and error

    A_d(v) = li(P)/phi(vd) + r(vd,N).

Here count odd primes only: removing the prime 2 changes the remainder by <=1, harmless in BV. Alternatively include 2 in the positive enclosure and use the ordinary BV remainder. The conditional sieve density relative to X_v=li(P)/phi(v) is multiplicative on squarefree d, with

    f_v(p) = phi(v)/phi(vp) = 1/p if p|v,
                                1/(p-1) if p does not divide v,
    f_v(p) = 0 if p|N (excluded from sifting).             (4)

The latter exclusion is allowed since for genuine retained labels ell not dividing N the quantity n is coprime to N. Even without this restriction, ignoring primes p|N would still be an upper enclosure. As N is even, no p=2 denominator difficulty occurs. All BV classes used have (N,vd)=1.

### 2. Power slack in the modulus range, arbitrary logarithmic error savings with divisor weights

Write w=log_P v. First take a short exponent cell v in [P^A,P^B], where 0<A<B<=1/2-kappa/2 are fixed. Choose fixed eta>0 below 1/2-B, and set lambda=1/2-B-eta, z=floor(P^(lambda/2)). Then every lcm d of two squarefree sieve divisors <=z satisfies vd<=P^(1/2-eta). For each v choose individually the optimal finite Selberg square of level z, with weights supported on squarefree d coprime to N (dependence on v is allowed). Its main value is 1/G_v(z), with

    G_v(z)=sum_(d<=z) mu²(d) prod_(p|d) g_v(p),
    g_v(p)=f_v(p)/(1-f_v(p)).

In the sum exclude primes dividing N (or set g_v(p)=0). The finite minimization and upper bound on weights are those of a5a2f13; explicitly |lambda_d(v)|<=prod_(p|d)(1-f_v(p))^(-1)<=2^omega(d), because p>=3. The square's lcm coefficients are therefore bounded by tau(d)^C for an absolute fixed C (expand the square, over d1,d2|d). This bound is independent of v,N. Summing absolute errors over v and d costs at most

    sum_(k<=P^(1/2-eta)) tau(k)^(C+1) E(P,k),
    E(P,k)=max_(a,k)=1 |pi(P;k,a)-li(P)/phi(k)|.

This uses the divisor multiplicity k=vd, with no need for any sieve-weight factorability. Classical BV implies that this is O_A(P/L^A) for every fixed A. To justify the fixed divisor-power insertion, use Cauchy–Schwarz in the form

    sum tau(k)^J E <= (sum E)^(1/2) (sum tau(k)^(2J) E)^(1/2).

The second factor squared is O(P L^C_J), since E(P,k)<<P tau(k)/k (trivial progression count and 1/phi(k)<=tau(k)/k). The fixed divisor-power harmonic sum is O(L^C_J) by the elementary inequality tau(n)^j<=tau_(2^j)(n) and iterated harmonic sums. Apply ordinary BV with a sufficiently large log saving to the first factor. The usual prime-count version follows from the maximal-endpoint von Mangoldt theorem by partial summation and absorbing prime powers using the standard BV version for theta. This is not a claim that prime-power errors can simply be bounded individually by sqrt(P) when summing over all k. The latter replacement would not be sufficient at the logarithmic endpoint.

In particular this proof works uniformly at EVERY fixed height N because BV takes the maximum over the reduced residue. No averaging over heights is involved. A condition on the total level vd, rather than on a high prime or on qr, is the key new gain.

### 3. Uniform Selberg denominator and exact singular cancellation after averaging v

The local g in G_v is 1/(p-1) for p|v, 1/(p-2) if p divides neither v nor N, and 0 for p|N. To prove uniformly for v<=P^.5,N<=P² and fixed lambda>0 that

    G_v(z)=(C(v,N)+o(C(v,N))) log z,
    C(v,N)=prod_p (1+g_v(p))(1-1/p),

convolve the squarefree multiplicative function mu²(d)g_v(d) with the harmonic sequence: writing it as h* (1/n), the residual local factor is

    (1+g_v(p) X)(1-X/p)
      =1+(g_v(p)-1/p)X-(g_v(p)/p)X².

For p not dividing N, the nonconstant absolute coefficient sum is O(p^-2) uniformly, even p|v. For p|N it is 1/p. Hence the absolute product sum of h and its logarithmic moment are bounded by fixed powers of log L (the moment may have one extra log L); split the primes dividing N at L², use Mertens/partial summation below and sum_(p|N,p>L²) log(p)/p <= log N/L² above. The reciprocal of C also has a fixed log L power bound by the same estimates. Apply sum_(n<=y)1/n=log y+O(1) in the convolution; replacing log(z/d) by log z costs at most the absolute log moment, and extending the truncated residual sum to infinity costs at most that moment as well. This gives the stated uniform relative o(1) for log z~lambda L/2, without presuming an asymptotic for a varying Euler product.

Put

    C2=prod_(p>2) (1-1/(p-1)^2),
    S(N)=2 C2 prod_(p|N,p>2) (p-1)/(p-2).

For (v,N)=1 the exact local coefficient is

    1/(phi(v) C(v,N))
         = S(N)/v prod_(p|v,p>2) (p-1)/(p-2).            (5)

Check: the good local C factor is (p-1)^2/(p(p-2)); when p|v it becomes 1, and when p|N it becomes (1-1/p). The factor 2 comes from p=2|N. Multiplying the missing good factor for each p|v by p/(p-1) from v/phi(v) yields (p-1)/(p-2). This is exactly (5).

For any fixed 0<A<B in the above range, the weighted harmonic sum is

    sum_(P^A<=v<=P^B,(v,N)=1) 1/(phi(v) C(v,N))
       = (B-A) L + o(1),                                 (6)

uniformly for even N in the whole band. For proof expand F(v)=prod_(p|v,p>2)(p-1)/(p-2) as sum_(h|v) b(h), b squarefree-supported with b(p)=1/(p-2) for odd p and b(2)=0. For h<=P^(A/2), coprime to N, the harmonic count after dividing v by h differs from c_N (B-A)L by O(2^omega(N) h/P^A), c_N=phi(N)/N, by finite inclusion-exclusion and the harmonic sum estimate. Weight by b(h)/h, and use b(h)<=1, so the sum of these errors is P^(-A/2+o(1)). For larger h the unrestricted harmonic sum is O(L) and sum b(h)/h above P^(A/2) is O(P^(-A/4)), using convergence of sum b(h)/sqrt(h). The same tail bound extends the main Euler product to infinity. Multiplication by S(N)=P^o(1) leaves o(1). Finally its Euler product exactly cancels:

    S(N) c_N prod_(p>2,p not dividing N)(1+1/[p(p-2)])=1,

since each odd local factor introduced at p|N is precisely (p-1)^2/(p(p-2)), equal to the displayed factor at p not dividing N, and p=2 cancels separately. It is essential that the prime-label normalization is li(P)/phi(v), not li(P)/v, and that d sharing a factor with v used (4). Omitting either would give a wrong constant.

The upper bound on the prime-labelled rough products in one exponent cell is now

    (2/lambda+o(1)) (B-A) m.

Indeed the finite square contributes X_v/G_v(z), and (5)-(6) give its sum, while the weighted BV error is o(m). This is a *one-dimensional* sieve even though the rough n may be a semiprime, because ell is already prime exactly.

### 4. Integrate the cell bounds and convert to a product slab

For actual product exponent s in [a,b], w belongs to [K-b+o(1),K-a+o(1)], as (N-ell)/N=1+O(P/N). By (1) this sits uniformly in [delta/2,1/2-kappa/2] for large P. For dyad lower exponents the displacement is at most 2 log 2/L in s, likewise negligible. Enclose the w support in a grid of fixed width xi, with endpoints buffered by xi; choose eta=xi smaller than kappa/4. Apply the previous proof with B the right edge of each grid cell. Its uniform cell upper bound has coefficient 2/(1/2-B-xi). Sum and divide by m; then send xi down to 0 AFTER the uniform asymptotic limit. Compactness and uniform continuity of 2/(1/2-w) on the allowed region justify uniform endpoint enclosure and Riemann sum convergence; in particular (2) means an upper limsup with the displayed coefficient, equivalently a uniform added o(1). The same argument applied to upper values of nonnegative continuous f(s) proves (3). Integrating 2/(s+1/2-K) gives (2); for f(s)=s the primitive gives

    2(b-a)+2(K-1/2) log((b+1/2-K)/(a+1/2-K)).

This proves the table, using rational upper log enclosures in the companion. There is no restriction on u,t separately: the cost of this gain is losing their separate localization.

## First unsupported estimate / gaps

This result is unconditional modulo the named classical inputs, **not** a near-model estimate or an overall Omega saving. It bounds a product slab after summing over all eligible pairs; dividing by a particular box's reciprocal model mass is invalid. Compared with the true reciprocal model density rho(s)=log(2s-1)/s for 1<s<1.5, the ratio in the diffuse support is still about 19–30. In particular the parity issue has not disappeared: the sieve enclosure includes prime n> P, so one cannot subtract them without a new argument. Under a bad family they cannot occur among genuine labels, but that does not improve the upper-bound square by itself.

The new estimate excludes the two recorded diffused constructions as they stand; it does not exclude moving the artificial mass to other product strips, mixing other rows, or the possibility of another relaxed construction. Nor does it imply the uniform V_(16,rest)^+ <= .28 criterion of bff8da6. The new interface is worth imposing in any future relaxation countermodel or finite optimization. No explicit P0 is extracted, and BV in its classical stated form is ineffective.

## Quantitative gain (or quantified obstruction)

- Actual prime label retained, one-root BV level 1/2-w rather than sifting two forms at level at most 1/6. In the core product interval [1.340,1.414] at K=5/3, w ranges approximately .25267 to .32667; the aggregate count bound is .711041m (asymptotic), below .88m by >.1689m. The previous pointwise per-box cap there was >=193, too weak to exclude the diffuse field. This is not a per-box improvement and no such comparison is claimed for individual dyads.
- It also excludes the previous .94m construction on [1.340,1.405] by more than .303m. If one computes only the high log mass of pairs on that strip, the new bound .873059mL is below the old inserted mass 1.2596mL. Other rows may still contribute.
- The companion verifies exact rational log enclosures, 74 level cells, 7,532 exact local conditional density tests, 600 exact local factor identities and harmonic normalization for seven even N (finite ratios near one). The genuine finite prime-pair diagnostic at P=1009,10007,50021 (10 even heights each) has maximum count fractions .035715, .052075, .031366, respectively. These are arithmetic checks, not a proof by computation. Lean/lake unavailable in this runtime.
- Main and overall cost record unchanged. The entire Wall II and Goldbach are open.

## Next action

Add (2), preferably the full measure inequality (3) with interval and weighted tests, to the combined clipping/dispersion optimization. Check whether a new relaxed field can still exceed 7/6 under this genuine BV arithmetic interface, the asymmetric one-root low-strip estimate and the marginal envelopes. A true closure requires an explicitly positive gap for all N, not only elimination of one constructed field. A possible sharper route is a switching estimate that subtracts prime n or distinguishes n with both large marked factors from n with one prime; that subtraction requires new arithmetic, not an assumption of equidistribution of primes in qr>N. Explore that only with a separately derived bound.

Repository review: main 6ecb2d8, PR #121 parent bff8da6, #154 head 84cf962 (Addendum 5 independently recomputes all previous 570 cells; Addendum 6 audits cap-46 model). Issue #1 last comment 2026-12-29 18:39:23 UTC. Latest build 52587863440 successful. Latest accessible capped API workflow on main 52471891072 (2026-12-29, success); prior cost estimate $1.640718, not a live billing balance; earlier 52242977483 failed. No new paid request, paid rerun, main modification or merge.
