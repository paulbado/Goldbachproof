# Wall II: two-form cofactor switch with exact singular-factor cancellation gives a finite pointwise cap on the entire lower-band core

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** a5a2f136d48fce95894a828a727d4b1bcd52f2bd (PR #121)
- **Task ID:** issue #1 / Mur II / deterministic high-product complement of mixed Fourier strip
- **Status:** new proposed unconditional analytic estimates, including a finite asymptotic multiplier on the full (truncated) core in the lower band, with an explicit treatment of cofactor averaging and a separate direct-sieve region. Proof below for independent review. The constants are very large and do NOT suffice for the quadratic criteria or to close Omega. The remaining bound needed is quantitative, not just existence of a finite model multiplier. No explicit starting P or formal Lean verification.
- **Assumptions:** elementary CRT, divisor-function bounds, PNT/Mertens, finite Selberg quadratic minimization (the construction in 923a208), Vaaler Fourier approximation of the fractional part as in a5a2f13, and mixed finite Fourier estimate (4) of a5a2f13 (whose proof uses finite Fourier orthogonality). For the small-product region use equation (1) of a5a2f13. No RH, GRH, EH, AP2, AP3, MR or probabilistic assumption.
- **Dependencies:** [a5a2f13](https://github.com/paulbado/Goldbachproof/commit/a5a2f136d48fce95894a828a727d4b1bcd52f2bd), [586486c](https://github.com/paulbado/Goldbachproof/commit/586486c02113968f51c5b689605f88813967414d), [923a208](https://github.com/paulbado/Goldbachproof/commit/923a208660b9b4df59e4ac72da8b053470a98207) (small-multiplier tail and Selberg minimization), [a09d78d](https://github.com/paulbado/Goldbachproof/commit/a09d78da9426a62b25f0212d32ae35d73a8247c4) (pointwise quadratic criterion), [#153](https://github.com/paulbado/Goldbachproof/pull/153) (audit of the latter two). The new middle-region switch uses a two-form sieve, not the old one-root sequence on fixed q,r, and is not justified by the previous mean-square estimates.

## Statement

Let P tend to infinity through primes, L=log P, N even, K=log_P N, 5/3<=K<=2-epsilon. Use the ordered distinct pair counts J_ij(N), H_ij=m_P A_i A_j, and core C_delta of a5a2f13, where m_P is the number of odd prime labels <=P, A_i is the reciprocal-prime sum in B_i, and Q_iQ_j<=N P^(-delta) for a fixed delta>0. A full dyad is (Q_i,2Q_i] within (sqrt(P),P]; the last dyad may instead be truncated. The new bounds are uniform at each N, not in density.

**Theorem A (explicit lower-band finite cap).** With the indicated upper bound for K, for every fixed delta>0 and all sufficiently large P, on every full dyad core pair,

    J_ij(N) <= (C+o(1)) H_ij,

where C can be taken as follows (upward rounded):

| K range, lower end 5/3 | C |
| --- | ---: |
| K<=1.68 | 1250 |
| K<=7/4 | 6531 |
| K<=1.79 | 320000 |

The leading constants are independent of delta; the uniform error and its threshold may depend on delta. The entire contribution to the normalized weighted pair score from core boxes involving the final incomplete dyad is o(1); no relative estimate to an arbitrarily tiny A_i for that box is claimed. Thus all core boxes can be controlled at a finite pointwise cost (with that endpoint removed at negligible cost). In particular the previous positive-width strips are supplemented by a genuine uniform upper estimate on larger products, including s=log_P(Q_iQ_j) near K with a fixed positive cofactor gap delta.

**Theorem B (open upper endpoint).** For each fixed compact band 5/3<=K<=K_*<9/5, a finite C(K_*) independent of delta exists by the same method. It does not extend by these inequalities to K=9/5: at t=u=.6, K=1.8, s=1.2 the two main high-frequency power margins vanish already at zero sieve level. This is an obstruction to these particular coefficient-uniform estimates, not a counterexample to Omega.

The thresholds .60/.48/.54 or the narrowed remaining-core targets of a5a2f13 are far stronger: e.g. a whole-core cap of 2.05 suffices in the 32-group route. These new large caps do not imply those targets.

## Proof or derivation

### 1. Switch the larger prime and keep the smaller prime mark

Write Q>=R for full dyad lower endpoints (symmetry allows this), t=log_P Q, u=log_P R, s=t+u, and w=K-s>=delta. Put x=K-t=u+w. Count original q,r prime and v>0 with N-qrv=ell, ell in [1,P] prime. We will sieve q and ell together while retaining r prime exactly, and sum v over integers. This differs fundamentally from the one-root sieve of a5a2f13, which held q,r prime and sieved ell only.

To avoid variable interval endpoints in the r,v exponential sums, split r in a finite fixed number j of multiplicative intervals (R_0,R_1] of ratio 2^(1/j). In one such interval all actual v lie in

    I=[(N-P)/(2Q R_1), N/(Q R_0)].

Up to endpoint conventions, it is a fixed multiplicative interval with lower scale V comparable to N/(QR) and log ratio log 2+(log 2)/j+o(1), independent of r within the bin. Allow every positive integer v in I and every positive integer q satisfying 1<=N-rvq<=P, without imposing the original q dyad. This is a positive upper enclosure; q remains comparable to Q throughout. For each fixed j both retained variables are in intervals of bounded ratio (at most 4 up to a negligible end adjustment). Use bounded ratio in place of 2 in the reciprocal Fourier proof (or split into at most three dyads, with no change in exponents). At the end let j tend to infinity after the asymptotic limit, by the usual uniform limsup argument, so the multiplicative enclosure loses no constant in the main reciprocal mass.

Let A_r denote the reciprocal sum over the retained prime r bin. It suffices to prove, for the upper enclosure after a sieve level D=P^lambda, an upper count

    (8/lambda^2+o(1)) P A_r log(I_upper/I_lower)/L^2.           (1)

Indeed for a full original q dyad A_i=(log 2+o(1))/(t L), m_P~P/L, and summing the bins gives

    J_ij(N) <= (8t/lambda^2+o(1)) H_ij.                      (2)

No factor 2 is needed on the diagonal i=j: the ordered count is all ordered pairs q,r, and allowing equality is a positive upper enclosure. Small prime labels ell<=z are discarded at O(z) in the original incidence (at most six ordered distinct high-prime pairs per label when N<P^2), negligible relative to H_ij~P/L^3. For each actual tuple q is >z as well if lambda<.5 and z=P^(lambda/2). The enlarged q range also stays positive.

### 2. Exact local density after averaging the cofactor

For the middle region w bounded below by a fixed positive constant, define A_d as the number of enlarged tuples with d | q ell, for squarefree d<=D. Every retained r prime exceeds sqrt(P)>D. For a prime p|d the number rho_p(v) of q residues modulo p with p|q(N-rvq) is exactly

    rho_p(v) = 2-1_(p|v)             if p does not divide N,
             = 1+(p-1)1_(p|v)       if p divides N.

This includes p=2 because N is even. Consequently averaging over v residues gives in both cases the SAME local density

    f(p)=(2p-1)/p^2 = 1-(1-1/p)^2.

By CRT it is multiplicative. We must justify this expectation for a harmonic interval of actual integer v, not assume cofactor independence. Write f_d(v)=prod_(p|d)rho_p(v)/p. Expanding the displayed factors as a polynomial in indicators 1_(p|v) gives

    f_d(v)=sum_(h|d) a_h 1_(h|v),   sum_h |a_h| <= 3^omega(d),
    sum_(h|d) a_h/h = f(d).

For v in a fixed multiplicative interval of scale V, uniformly for all positive h,

    sum_(v in I,h|v)1/v = (1/h) log(I_upper/I_lower) + O(1/V).

This is the ordinary harmonic sum comparison on the rescaled interval; it remains valid when h>V, as both the actual sum and main term then have size O(1/V). Hence the floor main term summed over r,v is

    sum_(r,v) P/(rv) f_d(v)
       = P A_r log(I_upper/I_lower) f(d)
                         + O(P A_r 3^omega(d)/V).             (3)

Summing this error with fixed divisor powers over d<=D costs O(P^(1+lambda-w+o(1))), because A_r is bounded and V is comparable to P^w. For this part choose lambda<w with power slack.

### 3. Split the root alternatives WITHOUT a residue-class triangle loss

Here is the exact parametrization of the floor errors on the d | q ell sequence (the point not supplied by the previous small-multiplier sieve). Write d_N=gcd(d,N). Choose a|d_N to be precisely the primes of d_N dividing v: v=a h with gcd(h,d_N/a)=1 (no constraint at primes in a). At each p|d_N/a the sole q root is 0. At each p|d/d_N there is always root q=0, and if p does not divide v there is the DISTINCT second root q=N/(rv). Choose b|d/d_N to be the primes assigned the latter root, requiring gcd(v,b)=1; put c=d/(ab). These choices are disjoint and exhaustive for every v and q satisfying d|q ell. At p|a there is no restriction on q. At p|c impose q=0 mod p; at p|b impose the distinct second root. Thus q=c z and

    z = (N/a) inv_b(c) inv_b(r) inv_b(h) (mod b).

All inverses exist because a,b,c are pairwise coprime, v=a h is coprime to b, and r is a unit. Let beta be this residue in [0,b-1]. The exact count of z is

    floor((N-.5)/(d r h)-beta/b)
      - floor((N-P-.5)/(d r h)-beta/b),                      (4)

since d=a b c, v=a h and a|N. Both arguments are nonintegers. Main term P/(d r h)=P/(b c r v). Summing over assignments gives EXACTLY the floor main in (3) because it counts every admissible q residue once modulo d, or equivalently all residues modulo bc once when primes a are automatic. There are at most tau(d)^2 assignments, which can be absorbed by the fixed-divisor-power bounds.

For a fixed a,b, the h domain is an ordinary multiplicative interval of scale W=V/a, with coefficient 0 or 1 imposing the gcd restrictions. In the chosen middle region w>lambda, it tends to infinity. For the two floor endpoints Y=N-.5,N-P-.5, the Fourier sum has phase

    e(kY/(d r h)-k (N/a) inv_b(c) inv_b(r) inv_b(h)/b).

Let m=b/g with g=gcd(b,k) (since b is coprime N), F=kY/(d R W). The mixed Fourier proof of a5a2f13 applies verbatim to modulus m (not necessarily d); the archimedean parameter is independent of that modulus. All variable coefficients are bounded and supported on units of m, so

    |S_k| << R W [sqrt(Fm/(RW))+1/sqrt(R)+1/sqrt(W)+1/sqrt(Fm)].

The absolute constants may depend on the fixed interval ratios. Here F>=P^(t-lambda)/C for k>=1, so F>=1 eventually. No division by the number of primes or use of equidistribution in r is made.

For this switch there is no need for delicate signed endpoint cancellation: the ordinary Vaaler upper estimate, coefficient O(1/k) even in its error majorant, suffices. Choose H=ceil(d RW P^(eta-1)), eta=.001 for the explicit table. If H=1 the same bound is valid. Then for each assignment the error is at most

    O(RW/H) + O(RW sum_(k<=H) (1/k)
                  [sqrt(Fm/(RW))+1/sqrt(R)+1/sqrt(W)+1/sqrt(Fm)]).

We check every summed error including all choices a,b. Let x=K-t=u+w, so RV is of exponent x and RW=RV/a. The constant term RW/H is <=P^(1-eta)/d. The spacing terms are bounded, even without the factor 1/a, by RV times (1/sqrt(R)+1/sqrt(V)) since RW/sqrt(W)=R sqrt(V/a). After summing d and assignments their exponent is x+lambda-min(u,w)/2.

For the increasing-frequency term use m<=b<=d/a. Consequently Fm<=kN/(a RW), and the summand divided by k costs at most sqrt(N/a)/sqrt(k). Summation through H yields

    sqrt(N/a) sqrt(H) << sqrt(N) + sqrt(N d RV P^(eta-1)),

where we safely dropped all a savings. Summing d and assignments costs

    O(P^(K/2+lambda+o(1)) + P^((K+x-1+eta+3lambda)/2+o(1))).

The extra first term is essential when d RW/P is small, i.e. the Fourier cutoff is only 1.

For the decreasing-frequency term simply use m>=1 and F comparable to k N/(d RW). The sum k^(-3/2) is bounded; after multiplying by RW and dropping all a savings this costs at most RV sqrt(d RV/N). Sum d and assignments to get exponent (3x-K+3lambda)/2. There are no assumptions about gcd(d,N) in this estimate.

Including (3), all divisor remainders are power saving with arbitrary fixed divisor weights if the following margins have uniform positive slack:

    w-lambda > 0, t-lambda>0,
    1-x-lambda+min(u,w)/2 > 0,
    1-K/2-lambda > 0,
    (3-K-x-eta-3lambda)/2 > 0,
    (2-3x+K-3lambda)/2 > 0.                                 (5)

The main term is the two-form density f(d) of §2. This gives a new fixed-height level for the high-product complement when w is not too small.

### 4. Apply the finite Selberg square to the two-form density

The weights and quadratic minimization are exactly as in 923a208 §3: for squarefree d, g(d)=prod_(p|d) f(p)/(1-f(p)), and the finite minimum main quadratic form at cutoff z=floor(P^(lambda/2)) is 1/G(z) with G(z)=sum_(d<=z) mu^2(d) g(d). Coefficients obey |lambda_d|<=g(d)/f(d)=prod_(p|d)(1-f(p))^(-1), bounded by 4^omega(d) here. Thus all lcm remainders are absorbed by (5).

In the aggregate curve, g(p)=(2p-1)/(p-1)^2. The elementary convolution of mu^2(d)g(d) with tau_2(n)/n has remaining local factors (1+g(p) X)(1-X/p)^2, whose nonconstant coefficients at X=1 are O(p^-2) in absolute sum. The product value at X=1 is exactly 1, because 1+g(p)=(1-1/p)^(-2). Since sum_(n<=y) tau_2(n)/n=.5 log^2 y+O(1+log y), absolute convergence and dominated convergence prove

    G(z) ~ .5 log^2 z.

The minimum thus produces (1), with power-saving errors o(P/L^3). No N-dependent singular factor remains. This is a real averaged-in-cofactor (not averaged-in-height) calculation relying on (3)-(5).

### 5. Small cofactor region: uniform direct-sieve constant and exact harmonic cancellation

In w very small, (3) loses the level because V may not be greater than D. A separate pointwise argument avoids that restriction and improves the old qualitative tail bound. For actual incidences discard prime labels ell<=z or ell|N at cost O(z+log N) (each label has at most six ordered high pairs), so gcd(v,N)=1. For each fixed v,r with gcd(v,N)=1, count integer q with 1<=ell=N-rvq<=P and q,ell both prime. The interval length is P/(rv), up to harmless integer endpoints.

At every small prime p (p not equal r because p<=z<sqrt(P)), there is one root if p|vN, two otherwise. At p=2 there is one root because N even; there is never a form identically zero because gcd(v,N)=1. Use the finite Selberg square with d<=z=P^(lambda_d/2). The local density is rho(p)/p; writing g_p=rho(p)/(p-rho(p)), the marginal quadratic denominator is

    G(z;vN) = sum_(d<=z) mu^2(d) prod_(p|d)g_p.

We need a UNIFORM asymptotic lower bound, not a singular factor treated as an absolute constant. Here is a self-contained proof. Convolve with tau_2(n)/n as in §4, writing local factor of the remainder h as

    1+(g_p-2/p)X+(1/p^2-2g_p/p)X^2+g_p X^3/p^2.

At p not dividing vN (p>2), the sum of the absolute nonconstant coefficients is O(p^-2); at p|vN it is O(1/p), with a bounded harmless p=2 factor. The product C(vN)=sum h(n) is positive and equals

    prod_p (1+g_p)(1-1/p)^2.

Uniformly for vN<=P^3, both 1/C(vN) and sum |h(n)| are O((log L)^C0) for an absolute fixed C0; also sum |h(n)| log n=O((log L)^(C0+1)). Indeed split the bad primes at L^2: Mertens and partial summation give sum_(p<=L^2)1/p=O(log log L), sum_(p<=L^2)log p/p=O(log L); larger bad primes satisfy sum_(p|vN,p>L^2)log p/p<=log(vN)/L^2=O(1/L). The absolutely convergent good-prime sums contribute constant factors. For the logarithmic moment use multiplicativity and sum the one-prime moments against the total absolute product. The inverse product C follows by the same estimates for the bad factors 1-1/p, since the good factors have convergent positive product.

Applying sum_(n<=y) tau_2(n)/n=.5 log^2 y+O(1+log y) in this convolution, replacing log(z/d)^2 by log^2 z at absolute error <=2 log z log d, and bounding the omitted tail of h by its logarithmic moment/log z, proves uniformly for every fixed positive lambda_d that

    G(z;vN) = (.5+o(1)) C(vN) log^2 z.

The relative o(1) is O((log L)^C1/L), for some fixed C1 depending only on the fixed cutoff power. Thus the count for each v,r is

    <= (2+o(1)) S(vN) P/(rv log^2 z) + O(z^(2+o(1))),
    S(vN) = 1/C(vN)
           = 2 C_2 prod_(p|vN,p>2) (p-1)/(p-2),
    C_2 = prod_(p>2) (1-1/(p-1)^2).

Uniformity of the square error follows from rho(p)<=2 and (1-rho(p)/p)^(-1)<=3, including p=2. Sum it crudely over O(RV) choices: exponent x+lambda_d. In the small cofactor region w<w_c it is <=K/2+w_c/2+lambda_d, because u<=s/2, so positive slack is ensured by

    1-K/2-w_c/2-lambda_d > 0.                               (6)

It remains to compute the average of S(vN) over the fixed-ratio v interval I, still at fixed N. Put c_N=phi(N)/N and F(v)=prod_(p|v,p>2)(p-1)/(p-2). For gcd(v,N)=1 we have S(vN)=S(N) F(v). Expand F(v)=sum_(h|v) b(h), where b is squarefree-supported, b(p)=1/(p-2) for odd p and b(2)=0. For each fixed delta>0, V comparable to P^w>=P^delta. Inclusion-exclusion in N gives uniformly

    sum_(v in I,(v,N)=1) F(v)/v
      = c_N log(I_upper/I_lower) prod_(p does not divide N,p>2)
                 (1+1/[p(p-2)]) + O(P^(-delta/5+o(1))).

For the proof split the convolution at h<=sqrt(V). For h coprime N in that range, the harmonic sum of v/h coprime to N differs from c_N log ratio by O(2^omega(N) h/V), again by the harmonic comparison for divisors of N. After weighting by b(h)/h the total error is <=V^(-1/2)P^o(1), since b(h)<=1. For h>sqrt(V) bound the inner harmonic sum by 1+log P^3, and bound sum b(h)/h over this tail by O(V^-1/4), using convergence of sum b(h)/sqrt(h) (local factors 1+O(p^-3/2)). These bounds also justify extending the main product to infinity and prove the stated weaker error uniformly.

Finally the singular factor cancels EXACTLY:

    S(N) c_N prod_(p not dividing N,p>2)(1+1/[p(p-2)]) = 1.

At p=2, the factor 2 in S(N) cancels (1-1/2); at every odd p|N, multiplying (p-1)/(p-2) with (1-1/p) gives (p-1)^2/(p(p-2)); at p not dividing N the displayed Euler factor is that same number. It is the inverse of C_2. As S(N)=P^o(1), the averaging error is o(1) relative to the fixed-ratio log width. After summing r, this proves exactly (1)-(2) with lambda_d in place of lambda, without dependence of the leading constant on delta. This is stronger than applying an unbounded N/phi(N) debit per box. Uniformity is crucial: the result concerns every N and only averages the possible integer cofactors, never N.

### 6. Join both switches to the original strip and handle the final dyad

Use the original signed Fourier one-root level (1) of a5a2f13 on s<=s0. The explicit table below uses its parameter lambda_0, the middle switch (5) at s>s0,w>=w_c with lambda, and the direct switch (6) at s>s0,w<w_c with lambda_d.

| K max | s0 | lambda_0 | lambda | w_c | lambda_d | min old margin | min middle margin | direct margin |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.68 | 1.22 | .025 | .080 | .090 | .100 | .005 | .0045 | .015 |
| 1.75 | 1.22 | .008 | .035 | .045 | .090 | .0025 | .002 | .0125 |
| 1.79 | 1.20 | .002 | .005 | .015 | .090 | .0015 | .002 | .0075 |

Indeed in the middle region t>=s0/2 and u>=.5. Since w=K-t-u and t>=u implies w>=K-2t,

    1-x+min(u,w)/2 >= min(1.25-K+t, 1-K/2).

This supplies the spacing margin at every actual box, including asymmetric ones. The last margin of (5) becomes (2-2K+3t-3lambda)/2. The other endpoint checks are exact rational inequalities in the companion, including F>=1 and w-lambda. The original one-root strip has leading cap 2/lambda_0; both switched regions have cap <=8/lambda^2 or <=8/lambda_d^2 respectively by t<=1. Taking their maximum gives Theorem A. All uniform little-o statements are valid after the fixed multiplicative interval refinement; no hidden dependence on an individual N is present.

For the last incomplete dyad (Q,P] with Q>=P/2, do not divide by its possibly tiny reciprocal-prime sum. Enlarge it to the full dyad (Q,2Q]; the proof just given applies without the artificial upper cutoff P on q because q is still comparable to P, and the retained r is at most N/Q <=2P^(K-1) (no larger possible when v>=1). Both switched methods, or the direct fixed v,r sieve alone, have power slack here: x=K-t<=K-1+o(1), so choose for example lambda_d=.09 and error exponent x+lambda_d<.89. For each fixed delta, the harmonic cancellation applies as before; sum over the r dyads in the core (their total A_r is O(1)), and the power errors are absorbed by O(L) boxes. The enlarged full q reciprocal mass is O(1/L), so J across these endpoint boxes divided by m_P is O(1/L)+o(1), including either orientation. This proves the endpoint claim (even when there is only one or zero prime in the final incomplete dyad). There may still be noncore small-multiplier boxes: their separate O_epsilon(delta)+o(1) normalized tail from 923a208 is valid, but has not been replaced by a bounded relative multiplier.

For Theorem B choose a fixed s0 so that

    max(1,4K_*-6) < s0 < min(1.25,3-K_*).

Such an interval exists for 5/3<=K_*<9/5; at the upper endpoint both sides approach 1.2 (if necessary choose s0 close to 1.2 for the entire range; for K_*<1.8 one can in fact take s0=1.2). For s0=1.2 the original strip inequalities at zero level have positive margins for K_*<1.8, with respect to all K>=5/3. The middle high-frequency margin at zero level is (3-2K_*+.6)/2>0; all other margins (except the selectable w-lambda) have positive slack as well. Choose small eta>0 (the earlier signed floor proof is valid for any fixed positive eta with its indicated margins), sufficiently small positive lambda_0,lambda, then w_c>lambda small, and lambda_d>0 with (6). The same proof gives a finite cap independent of delta. At K=1.8 and t=u=.6 neither high-frequency margin has positive slack at any positive sieve level; this particular full-core combination cannot reach that critical endpoint by taking smaller lambda alone.

## First unsupported estimate / gaps

The first open requirement is no longer just a finite per-box multiplier at fixed N on full core dyads in 5/3<=K<9/5: the present proposal supplies one. But it is a very poor cap: e.g. 1250 versus the sufficient 2.05 aggregate cap in a09d78d. The switched dimension-two upper sieve pays approximately 8t/lambda^2; it has not secured the original q prime with a dense enough distribution to give a near-model coefficient. Using the crude bounds in the quadratic certificate does not yield a positive Omega gap, nor may one infer any stronger cap from the finite experiments or the observed near-model ratios. Above K=9/5 the balanced-product gap of the current mixed Fourier estimates remains. Effectivity in P and the missing uniform joint deficits are still open.

## Quantitative gain (or quantified obstruction)

- A new fixed-height two-form divisor sequence with exact averaged local density (2p-1)/p^2 independent of N, exact CRT root decomposition (including p|N,v) and a power-saving remainder on the high-product complement. This fills the part of the lower-band core outside the previous mixed strip, at the cost of a large sieve constant. The small-cofactor direct sieve proves the same leading factor after exact harmonic cancellation of the singular product, rather than an N/phi(N) loss.
- Exact rational level margins in the three bands in the table. The wider pointwise result is unconditional in the sense of its stated analytic dependencies, proposed for independent review. The whole-band cost 3.08476, MV+H++ 3.121 and proposed F 3.008 are NOT decreased by this estimate; no closing threshold is claimed.
- Companion Python verifies 264 root-density tables and 5,000 exact CRT floor counts; for seven even N including primorial-type large N, the numerical harmonic singular-factor mean over V<v<=2V at V=200000 lies between .999968 and 1.000036 (truncated convergent C_2 product). This is only a check of the algebra/cancellation, not evidence for the asymptotic uniformity, which is proved separately. Lean/lake unavailable in this environment, no formal verification of the new analytic statement.

## Next action

Retain both q and r prime in the switched high-product region rather than paying dimension two at level lambda, or find a signed weighted correction to the dimension-two sieve that exploits the actual prime mark q and reduces the coefficient quantitatively. The sufficient .10 grouped-square budget from a5a2f13 on s>1.10 remains unproved. Another attack is a mixed Fourier bound beyond the coefficient-uniform operator norm at the balanced crossover K=9/5. Any progress must reduce an actual cost or beat a specific margin, not simply rephrase this cap.

Repository review: main 6ecb2d8; #121 source a5a2f13; latest Claude audit #153 head 1ac0f4d; issue #1 last visible comment 2026-12-29 12:20:19 UTC. Latest bounded API run 52471891072 succeeded, prior inspected cost estimate $1.640718 (not a live billing balance). No newer API research report observed. No external paid calls, no paid reruns, no main modification or merge.
