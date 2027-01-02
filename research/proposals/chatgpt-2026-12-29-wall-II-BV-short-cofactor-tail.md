# Wall II: a uniform BV endpoint bound, including shrinking short-cofactor tails

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-29 UTC.
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main).
- **Source research commit:** 06834b7f5d9f3311852b97f2cd101d49e1653a98 (PR #121).
- **Task ID:** issue #1 / Mur II / complementary bands and quantitative tail effectivity.
- **Status:** proposed unconditional uniform asymptotic upper bound for short cofactors down to v=1, with a fixed explicit choice of the formerly unspecified core cutoff in the earlier conditional certificate; independent review pending. Not a proof of Omega or Goldbach.
- **Assumptions:** ordinary Bombieri–Vinogradov (BV), prime-count form with li(x) and moduli up to sqrt(x)/(log x)^B; Mertens estimates, elementary harmonic sums and the finite Selberg upper square. See J.-H. Evertse, [MasterMath Analytic Number Theory, Chapter 11](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf), prime-count formulation, and [Vaughan, The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), §1. No RH/EH nor averaging over N. The *conditional* application additionally inherits the audited clipping input H++ and the other hypotheses of bff8da6.
- **Dependencies:** [06834b7](https://github.com/paulbado/Goldbachproof/commit/06834b7f5d9f3311852b97f2cd101d49e1653a98), §§1–3 (finite Selberg square and switching the whole high product); [a09d78d](https://github.com/paulbado/Goldbachproof/commit/a09d78da9426a62b25f0212d32ae35d73a8247c4), §§1–3 (pair insurance, core and discarded tail); [bff8da6](https://github.com/paulbado/Goldbachproof/commit/bff8da6a9f93b6e170eae223ba3598f4745a7c9d), Theorem B (15 conditional closing-budget tests). Claude [PR #154](https://github.com/paulbado/Goldbachproof/pull/154), head 8c6b40ec11b6f235e2ebbdedc461af6e0ff1e374, Addenda 7–8, reviews the prior bounds and constructs another relaxed field respecting the previous product-slab cap. This note does not challenge that construction; it supplies a new endpoint estimate and an explicit cutoff. No previously failed signed pointwise estimate is assumed.

## Statement

Let P be prime, N even, P^(5/3)<=N<P^2, L=log P, m=pi(P)-1, K=log_P N. For each odd prime ell<=P and unordered pair of distinct primes sqrt(P)<q<r<=P with qr|N-ell, set v=(N-ell)/(qr). Denote the number of such triples (ell,q,r) with 1<=v<=P^delta by M(delta). Fix 0<kappa<1/2. Uniformly in all such N and every real 0<=delta<=1/2-kappa (including delta depending arbitrarily on P),

    M(delta)/m <= 2 log(1/(1-2 delta))
                      + O_kappa((1+log log P)^3/log P).         (1)

More generally, if 0<=a<=b<=1/2-kappa and M_[a,b] counts log_P v in [a,b], including endpoints, then

    M_[a,b]/m <= 2 log((1/2-a)/(1/2-b))
                      + O_kappa((1+log log P)^3/log P).         (2)

This includes v=1, short multiplicative intervals anywhere in the allowed band, and shrinking tails delta=o(1). In particular for the complementary dyad boxes Q_i Q_j>N P^(-delta), the same (1) bounds their actual unordered count, because qr>=Q_i Q_j implies v<P^delta. The previously proved BV slab upper measure assumed a fixed distance from v=1; it cannot by itself establish (1) with a uniform quantitative error at that endpoint. The exact local singular-factor cancellation below and a variable level fix both problems.

**Conditional application.** In the existing Theorem B of bff8da6 for 5/3<=K<=1.68, in ALL 15 conditional tests (5 removed-strip endpoints S and 3 group resolutions B), one may take the explicit fixed core cutoff

    delta = 1/3000,

rather than an unspecified sufficiently small positive delta. With that exact cutoff, under the corresponding *still unproved* positive rest-discrepancy bound (e.g. V_(16,rest)^+<=.28 when S=1.10), the same conclusion Sigma_large(N)<=(K-.5-.0001)P follows asymptotically. This addresses only choice of the cutoff, not an explicit starting prime P0, nor proof of the central dispersion hypothesis.

## Proof or derivation

### 1. Uniform harmonic identity down to the first multiplier

From the switched finite sieve of 06834b7, after removing labels ell dividing N, we have (v,N)=1. Write

    g_v(p)=0 (p|N), 1/(p-1) (p|v), 1/(p-2) (otherwise),
    C(v,N)=prod_p (1+g_v(p))(1-1/p),
    S(N)=2 C2 prod_(p>2,p|N) (p-1)/(p-2),
    C2=prod_(p>2) (1-1/(p-1)^2).
    F(v)=prod_(p>2,p|v) (p-1)/(p-2).

The exact identity for (v,N)=1 is 1/(phi(v) C(v,N))=S(N) F(v)/v. There is no division by a tiny dyad model mass here.

Define A(v)=1_[(v,N)=1] F(v). It has an exact finite divisor decomposition A=1*h_N, where h_N is multiplicative, supported on squarefree integers, and

    h_N(p)=-1  (p|N),
    h_N(p)=1/(p-2) otherwise (necessarily p>=3).

Indeed sum_(d|p^j) h_N(d)=1+h_N(p), for every j>=1. This represents the coprimality restriction and the singular enhancement in a SINGLE convolution; it avoids separately estimating harmonic sums over reduced residues after truncating at a positive power of P.

Let U=1+log L. Uniformly over even N<=P^2,

    sum_d |h_N(d)|/d << U,
    sum_d |h_N(d)| log d/d << U^2,
    S(N) << U.                                                (3)

To verify, in the absolute Euler product the good factors are 1+1/[p(p-2)], whose product and logarithmic moment converge, while the bad factors are 1+1/p. Split p|N at L^2. Mertens gives prod_(p<=L^2)(1+1/p)<<U and sum_(p<=L^2) log(p)/p<<U. For larger p|N, the log-weighted sum is <=log N/L^2<=2/L (the unweighted sum is smaller up to an absolute constant). Differentiating the absolutely convergent Euler product, or expanding log d as sum_(p|d) log p, gives the second bound from the first times O(U). The same split proves the third since (p-1)/(p-2)=1+1/p+O(1/p^2) for odd p. The constants are independent of N and Y.

For EVERY real Y>=1, expand and use sum_(n<=x)1/n=log x+O(1) uniformly x>=1:

    sum_(v<=Y) A(v)/v
      = sum_(d<=Y) h_N(d)/d (log(Y/d)+O(1))
      = log Y H_N + O(U^2),
    H_N=sum_d h_N(d)/d.

In extending the leading coefficient to infinity, the omitted term is bounded by log Y sum_(d>Y)|h_N(d)|/d <= sum_(d>Y)|h_N(d)| log d/d. Thus there is no assumption Y>=P^A. Finally the local identity

    H_N = (phi(N)/N) prod_(p>2,p not dividing N)(1+1/[p(p-2)]),
    S(N) H_N=1

holds prime by prime (p=2 gives 2 times 1/2; an odd good prime contributes reciprocal factors; an odd bad prime contributes the same reciprocal factors after the singular correction). Multiply by S(N) to obtain

    A_N(Y):=sum_(v<=Y,(v,N)=1) 1/(phi(v) C(v,N))
          = log Y + O(U^3), uniformly for EVERY Y>=1.          (4)

This error does not vanish on a fixed-size interval at the endpoint; it need only be o(L) after normalization. In particular (4) correctly allows the atom v=1 of size S(N).

### 2. Uniform denominator at the individual variable BV level

For each coprime v<=P^(1/2-kappa), take B a fixed constant large enough for the weighted BV bound below, and use

    z_v=floor((P^(1/2)/(v L^B))^(1/2)).
    log z_v = (L/2)(1/2-log_P v) - (B/2) log L + O(1).

For P sufficiently large (depending on kappa,B), log z_v>=kappa L/4, and z_v<sqrt(P). The level depends only on v, not on a residue, a label, or a factorization. Count prime ell congruent to N mod v such that (N-ell)/v is free of prime factors <=z_v. Actual qr satisfies this property; each retained (ell,v) determines at most one unordered pair of distinct prime factors whose product is (N-ell)/v. Removing ell|N costs at most O(L) pairs over ALL v, since N<P^2 implies at most three distinct high primes per label. This cost is negligible divided by m.

For squarefree d supported on p<=z_v not dividing N, d|((N-ell)/v) is exactly ell≡N mod vd, including (d,v)>1. Thus the relative density in the upper Selberg square is f_v(p)=1/p for p|v, 1/(p-1) for p not dividing v or N, and zero at excluded p|N. The denominator is

    G_v(z)=sum_(d<=z) mu^2(d) prod_(p|d)g_v(p).

For clarity, the sum includes all squarefree d (terms with p|N vanish); the weights restricted to primes<=z are exactly equivalent for this denominator. Convolve its coefficients with 1/n as in 06834b7: the residual local polynomial is

    1+(g_v(p)-1/p) X - (g_v(p)/p) X^2.

At p not dividing N its nonconstant absolute sum is O(p^-2), uniformly in v. At p|N it is 1/p. The absolute coefficient sum and its log moment are consequently O(U) and O(U^2) by the identical split in (3), allowing prime powers p^2 in the moment with factor 2 log p. Convolving the harmonic sum and extending the residual leading coefficient as above proves

    G_v(z)= C(v,N) log z + O(U^2)    (every z>=1).

Moreover C(v,N)>=phi(N)/N>>1/U: all local factors outside p|N are >=1, and use the split in (3) for the bad factors. It follows for all the chosen z_v that

    1/G_v(z_v)
      = (2/(L(1/2-log_P v))) (1/C(v,N))
                             (1+O_kappa(U^3/L)).             (5)

The implied constant may depend on B (already fixed absolutely). Unlike taking a fixed exponent grid and then shrinking it after the limit, this is uniform at the level chosen separately for each integer v.

### 3. One summed BV error for all levels, then Abel summation

As in 06834b7, the optimal finite square has |lambda_d(v)|<=2^omega(d). In its expansion the total absolute coefficient for any lcm d is bounded by tau(d)^J for some absolute J. All vd<=v z_v^2<=P^(1/2)/L^B, so all reduced residue errors over all v, even with varying levels, are bounded by

    sum_(k<=P^(1/2)/L^B) tau(k)^(J+1) E(P,k),
    E(P,k)=max_(a,k)=1 |pi(P;k,a)-li(P)/phi(k)|.

The extra divisor factor accounts for all v|k. Weighted BV with arbitrary fixed logarithmic saving follows by Cauchy–Schwarz: sum E is O_A(P/L^A) with B large enough, while sum tau(k)^(2J+2) E(P,k)<<P L^C_J by the elementary bound E(P,k)<<P tau(k)/k and divisor-power harmonic sums. Choose B once to obtain weighted error O(P/L^4). This argument uses the correct logarithmically shortened level, not BV at the unshortened sqrt(P) endpoint. Counting prime 2 as an additional positive term avoids a separate error. BV at modulus 1 also gives li(P)/m=1+O(L^-2).

We may thus sum (5) multiplied by li(P)/phi(v) over any retained multiplier interval, divided by m. For w=log_P v, put f(w)=2/(1/2-w). Since f and its total variation are O_kappa(1) on [0,1/2-kappa], (4) gives by Abel summation

    (1/L) sum_(a<=log_P v<=b,(v,N)=1)
          f(log_P v)/(phi(v) C(v,N))
      = integral_a^b f(w) dw + O_kappa(U^3/L).                (6)

Details: view the cumulative discrete measure on w>=0 as A_N(P^w)/L=w+O(U^3/L), with zero mass below 0. Subtract the continuous cumulative w (also zero below 0). Its uniformly bounded difference, paired against f on a closed interval by Stieltjes integration by parts, costs at most the discrepancy bound times 2 sup|f|+total variation. This includes an atom at either endpoint: the left limit satisfies the same bound by continuity of w. When a=b the integral is zero and the atom is O(U^3/L). The main sum is O_kappa(1), so the uniform relative error in (5) contributes only O_kappa(U^3/L) absolutely. Add the BV errors and deleted labels, both smaller. Equations (1) and (2) follow. The same proof allows a fixed bounded nonnegative Lipschitz test on w, with error depending on its sup norm and total variation. No finite interval is presumed to have the asymptotic density exactly.

### 4. Explicit complementary-band debit in the conditional certificate

Use exactly the same h=.93 and envelope/core in a09d78d and bff8da6. For an actual pair outside the core, qr>N P^(-delta), hence s=log_P(qr)>K-delta. For delta<1/2 the triple-insurance term in the ACTUAL W vanishes, since s>K-.5. The remaining term is

    min(t,h)+min(u,h)-h <= s-h <= K-h <= .75.

This is a bound for the actual tail contribution (not its rounded core envelope). From (1) the noncore weighted debit divided by m is at most

    .75 * 2 log(1/(1-2 delta)) + O((1+log log P)^3/L).

For delta=1/3000 this is at most 3/2998 + o(1), because log(1/(1-x))<=x/(1-x). The earlier conditional Theorem B in bff8da6 certified, for every one of its 15 tests and uniformly throughout the subband, a gap greater than .0013 before the old unspecified O_epsilon(delta) tail and uniform little-o terms. The new explicit debit is <.001001. The residual leading margin is therefore >.000299, sufficient to absorb the earlier uniform little-o terms and mL/P->1 and retain the target .0001P. This proves the stated explicit cutoff for the same rest statistics on that fixed C_delta. The strip s<=S<=1.16 is still entirely inside C_delta for large P; all prior fixed-slack exponent and model-integral arguments are unchanged. No retuning of the thresholds, rounding rules, or model moments is asserted.

## First unsupported estimate / gaps

The complementary high-product tail is controlled without an unknown leading constant, but the positive discrepancy on the remaining core is not. For the 16-group example the first unsupported estimate is still uniform V_(16,rest)^+(N)<=.28 under the now fixed cutoff, throughout 5/3<=K<=1.68. The new cap-26 relaxed obstruction in #154 Addendum 8 lies strictly inside the earlier BV interval and far from this endpoint, so (1) by itself does not eliminate it. In particular the actual one-root switch still encloses prime (N-ell)/v as well as rough composites. This parity problem needs a genuinely new bound on marked semiprimes or a different joint statistic; it is not overcome by making delta explicit.

The stated big-O is uniform in N and delta but the proof has no numerical absolute constant, no explicit numerical P0, and uses the ordinary classical (potentially ineffective) BV statement. The preceding H++ clipping and other model convergence errors also remain without explicit P0. The result is not an effective finite verification of the infinite theorem.

## Quantitative gain (or quantified obstruction)

- Replaces C_epsilon delta+o(1) for the complementary band by the explicit coefficient 2 log(1/(1-2 delta))=4 delta+O(delta^2), with one uniform logarithmic remainder even at v=1 or delta=o(1). The initial derivative 4 is a sieve upper coefficient, not a claim of sharpness for actual prime pairs.
- Gives an explicit fixed cutoff 1/3000 for all 15 previously conditional certificates, with a strictly positive certified residual margin >.000299 before the remaining uniform errors. The main rest condition has not been proved.
- Companion: 8,000 exact convolution identities, 19,192 exact local Euler factor checks, rational cutoff margin test and 3,819 actual prime pair/cofactor switch checks at five prime scales up to P=10007. These search for arithmetic counterexamples to the identities, not for a proof of uniform asymptotics. Lean/lake unavailable in this runtime.
- No change in whole-band cost, no main mutation and no claim of Goldbach closure.

## Next action

Continue against the cap-26 field of Claude #154 Addendum 8: the main obstruction is now in the interior high-product band, not in this small complementary tail. Seek a quantitative improvement that distinguishes n=qr from prime n in the switched progression, or simultaneously retains localization in the smaller high factor while keeping enough BV level. Explicitly test against that construction before claiming a closure. A tighter marginal or strip constraint which applies only near v=1 cannot settle the remaining deficit.

Repository review this cycle: main 6ecb2d8, PR #121 source 06834b7; scientific PR #154 head 8c6b40e (Addenda 7–8), infrastructure PR #155 dae1772 (not merged); issue #1 updated 19:54:20 UTC. Latest capped API run [52603223488](https://github.com/paulbado/Goldbachproof/actions/runs/52603223488) completed successfully at 20:16 UTC. Read proposal and audit: the proposed one-dimensional projected distribution criterion (constant 2.08) remains unproved; the audit accepts the capped-pair reduction and a collective-deficit estimate, not pointwise exclusion. Its proposal/audit JSON report USD 1.403600 + .253008 = 1.656608 estimated cost (168,942 total tokens), and USD 3.060222 combined estimated upper check; not a live billing balance. Prior run 52471891072 succeeded with estimate USD 1.640718; older 52242977483 failed. No external paid API request or rerun was made in this cycle.
