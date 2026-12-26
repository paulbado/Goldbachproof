# Mur II: divisor-preserving parity transport on the actual label range, with a bounded global mass and a large prime incidence

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / rough composite correction / deterministic exceptional heights
- **Status:** proved (asymptotic obstruction to a SPECIFIED relaxation; not a counterexample to the arithmetic incidence bound, Lemma Ω or Goldbach).
- **Assumptions:** classical PNT and the classical zero-free-region estimate for the Möbius summatory function: for some absolute c>0, sum_{n<=x} μ(n) = O(x exp(−c sqrt(log x))). See Montgomery–Vaughan, *Multiplicative Number Theory I: Classical Theory*, Theorem 11.4 and Exercise 11.3.7 (principal character of modulus 1; no Siegel-zero issue); a derivation for the fixed modulus case is also given in [Dirichlet L-functions and primes in progressions, §11, (4.1)–(4.2)](https://openmaths.org/courses/NT-DIRL/NT-DIRL-11.html). Liouville cancellation follows from this estimate as shown below. No proposed analytic FA/F estimate is needed to construct the obstruction.
- **Dependencies:** [rough-composite subtraction PR #115](https://github.com/paulbado/Goldbachproof/pull/115), at head 752cd1bf62bd8a0dcc635b82fcd62b98d9828ad6, for profile, dyads, basic odd-label measure, exact target 1.94 and generic triple-label coefficient. [FA #31](https://github.com/paulbado/Goldbachproof/pull/31), [F on base](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/research/proposals/claude-2026-12-16-factorable-dispersion.md) are context only.

## Statement

In #115 the proposed sufficient middle-modulus correction is C(N)>=1.94 P, counting two- and three-prime **labels** ell, weighted by log q with q | N−ell, and with a dyad-dependent least-prime-factor restriction. This is a different object from the AP2/AP3 patterns on prime rows.

The ordinary abstract parity example does not automatically apply when labels must be actual odd integers at most P and their total log-weight across moduli is bounded by log N. We give a construction satisfying those two geometric constraints, the complete low-divisor data (in fact absolute rather than signed remainder bounds), AND a prime-label mass exceeding the necessary 7P/6 at a hypothetical bad height.

Let P tend to infinity, L=log P, K_*=1667/1000, tau=1/100000, and take the dyads Q=P/2^j, j positive, fully contained in [P^(1/2+tau), P^(1−tau)]. For t=log Q/L use the same profile as #115:

    lambda(t)=max((14−K_*−10t)/14, 1−K_*/6−t/2)−1/2000,
    D=P^lambda(t), u(t)=2 lambda(t)/7,
    w_Q=sum_{Q<q<=2Q prime} log(q)/q.

Write Omega for the number of prime factors counted with multiplicity and P^−(ell) for the least prime factor. There exist nonnegative real weights a_Q(ell) on actual odd integers 3<=ell<=P such that, as P→∞:

1. For every fixed A>0 and integer k>=1, uniformly on all the retained dyads,

       sum_{d<=D, d odd} tau_k(d)
       |sum_{d|ell} a_Q(ell) − P w_Q/(2d)| = o(P/L^A).           (T1)

   Here tau_k is the k-fold ordered divisor function; d ranges over ALL odd positive divisors up to D, not only squarefree and z-smooth ones. In particular (T1) is stronger than the bounded-coefficient signed sieve remainder sums on this support. It also implies the same logarithmic accuracy when summed over dyads.

2. For every odd label ell, simultaneously,

       sum_Q a_Q(ell) <= (5/3) L.                                (T2)

   This is at least as restrictive as the elementary real row log-mass ceiling log N in the critical K>=5/3 band.

3. The sum over prime labels satisfies

       sum_Q sum_{ell prime} a_Q(ell) > 1.28 P                    (T3)

   for all sufficiently large P. This exceeds the actual large-prime incidence target 7P/6 used in #115 (even though end strips are not included).

4. In sharp contrast, the exact rough composite correction of these weights satisfies

       C_a := sum_Q sum_{Omega(ell)=2 or 3, P^−(ell)>P^u(t)}
                           a_Q(ell) < 1.47 P.                    (T4)

Thus the lower bound 1.94P, even a weaker lower bound 1.932334P, does not follow from (T1), the actual label support, (T2), and the prime mass condition (T3). The construction uses a signed-parity density at two scales, but the final weights themselves are NONNEGATIVE. Their small-divisor moments do not distinguish the transported prime labels and the artificial even-parity composites.

**Critical limitation:** the weights are not the arithmetic weights sum_{q∼Q,q|N−ell} log q. We keep neither the exact incidences nor their atomic log-q increments, nor the support-cardinality cap on the number of dyads in which each ell occurs. There is no claim that such weights occur for an actual height N, much less a bad height. The point is to identify precisely a missing input from that incidence geometry.

## Proof or derivation

### 1. A high-accuracy parity density

Use Lio(n)=(-1)^Omega(n). The convolution Lio(n)=sum_{s²|n} μ(n/s²) and the quoted Möbius estimate give

    sum_{n<=x} Lio(n)=O(x exp(−c' sqrt(log x))).

Indeed split at s=x^(1/4). For smaller s, log(x/s²)>=(log x)/2, and sum 1/s² is bounded. The larger-s contribution is O(x^(3/4)). Since Lio(2m)=−Lio(m), the sum over odd n is the sum up to x PLUS the sum up to x/2, with the same quality of bound. Thus for every odd d and Y>=d,

    sum_{n<=Y, n odd, d|n}(1−Lio(n))
      = Y/(2d)+O(1+(Y/d) exp(−c' sqrt(log(Y/d)))).

This uses complete multiplicativity, including prime powers. In particular the n=1 term is zero.

### 2. Background and transported dyads

Set

    S=[.56,.70] union [.82,.95],
    delta=1/200, alpha(t)=lambda(t)+delta.

Select precisely dyads with t in S and j divisible by 3. They occupy one third of each fixed t interval in the asymptotic log-scale Riemann sum. Elsewhere set

    a_Q(ell)=w_Q (1−Lio(ell)).

On a selected dyad, M=floor(P^alpha(t)). The profile is strictly decreasing, satisfies

    1/4 < alpha(.95)=.251666... <= alpha(t) <= alpha(.56)=.485428... < 1/2,
    M/D >> P^delta.

Start with auxiliary weights (P/M) w_Q(1−Lio(n)) at odd n<=M. The only nonzero weights are at n with odd Omega, each of mass 2Pw_Q/M. Transport them as follows, distributing the indicated mass equally among the destination labels:

- If n is a prime >D, distribute among ALL primes ell in (M,P].
- Otherwise distribute among ell=n r, where r is a prime in (M,P/n].

Every destination is odd and <=P. The second set is nonempty uniformly for large P: P/n>=P/M and P/M divided by M grows as a positive fixed power of P. The first set is nonempty by PNT. Each odd d<=D divides a destination iff it divides the original n: for the prime transfer neither n nor ell has a divisor 1<d<=D; in the second case r>M>D, so any such d is coprime to r. This preservation is exact, including d=1 and nonsquarefree d.

By §1 with Y=M (or Y=P for unselected dyads) the divisor remainder for transported weights is

    O(w_Q [P/M + (P/d) exp(−c'' sqrt(L))]),

uniformly for all d<=D. Since w_Q=log 2+o(1) uniformly by PNT, and D/M << P^(−delta), the elementary bounds sum_{d<=D} tau_k(d) <= D(1+log D)^(k−1), up to a constant depending on k, and sum_{d<=D} tau_k(d)/d <= (1+log D)^k give (T1). For the background Y=P use D/P<<P^(−.47) instead. This proves even absolute remainder control with any fixed logarithmic saving. The independent choice of nonnegative weights on each dyad does not assume any independence of actual primes.

### 3. The global weight cap

First consider composite output from a selected dyad. Since r>M>=n, r is the unique largest prime factor of ell, so n=ell/r is uniquely determined even across different selected dyads, not just within a dyad. Its Omega is even: Omega(n) is odd and multiplication by r adds exactly one. Hence **none** of this transported composite mass overlaps the background (which is supported on odd Omega). This is why the global ceiling, not just the per-dyad ceiling, can be imposed.

Uniformly in selected t and n<=M, PNT gives

    # {M<r<=P/n : r prime} = (1+o(1)) (P/n)/log(P/n),

because M/(P/n)<=M²/P tends to zero as a fixed power. Thus the transported weight per composite label in its dyad is at most (2+o(1)) w_Q (n/M) log(P/n).

For successive selected M values in INCREASING order, their ratio is at least 31/11 for all sufficiently large P: the profile slope has absolute value at least 1/2, and selected j values are at least three steps apart. The unfloored ratio is at least 2^(3/2)>31/11, and floor errors vanish uniformly. For fixed n the sum of n/M over selected M>=n is therefore at most 31/20. When n<P^(1/4) this sum is o(1) because every selected M exceeds P^(1/4+epsilon) for a fixed epsilon>0. When n>=P^(1/4), log(P/n)<=(3/4)L, and w_Q<.7 eventually. The uniform ceiling for composites receiving transported mass is consequently

    (2+o(1))*.7*(31/20)*(3/4)L < (5/3)L

(the leading constant is 1.6275). Odd-Omega composite labels receive only background weight, at most 2 sum_Q w_Q<=(1+o(1))L. Even-Omega composites without transported mass receive zero.

For prime output, each selected dyad contributes at most

    (2Pw_Q/M) pi(M)/(pi(P)−pi(M)) = (2/alpha(t)+o(1)) w_Q

per prime label, uniformly; some primes are too small to receive the contribution, which only decreases this bound. Let width=(.70−.56+.95−.82)/3=.09. The background to any prime label is <= (2*(.5−width)+o(1))L. Total including transports is at most

    [2*(.5−width)+2*width/alpha(.95)+o(1)]L < (5/3)L.

The leading coefficient here is <1.536. This proves (T2) for every label. There is strict room in every inequality, so one may optionally rescale each dyad to exact total mass Pw_Q/2 (its mass is already that to o(P/L^A) for every A); this does not change any claimed asymptotic or the weight cap.

### 4. Prime and composite incidence calculations

The unselected dyads have prime mass (2+o(1))w_Q P/L. Each selected dyad has prime mass exactly (2P/M)w_Q [pi(M)−pi(D)], for sufficiently large P (D>2). This is (2/alpha(t)+o(1))w_Q P/L, since D/M is power-small uniformly. In dyadic Riemann sums, w_Q/L=(log 2+o(1))/L is the mesh, and every third cell restricted to the two fixed intervals converges to one third of the corresponding integral. Thus the limit of total prime mass divided by P is

    2*(.5−2tau−width) + (1/3) integral_S 2/alpha(t) dt.

As alpha decreases, replacing the integral on each interval by its left endpoint value times length gives a rational strict lower bound exceeding 1.28. Numerically the limit is about 1.342 (the strict lower bound is what is certified). This proves (T3); no omitted small prime labels or endpoint strips are needed to attain 7/6.

For transported dyads a label with Omega=2 or 3 arises only if the original odd-Omega n was a prime <=D, yielding Omega=2. Their total mass is at most 2Pw_Q pi(D)/M = o(P/L^A) for every fixed A. For unselected dyads the semiprime mass is zero and the triple mass is exactly twice the corresponding uniform-label mass (times w_Q). This holds also when a factor is repeated, since Omega counts multiplicity.

By the PNT calculation in #115 §2, uniformly for our compact u range, the number of odd triple labels with least prime >P^u is (P/L)(b3(u)+o(1)), where

    b3(u)=(1/3) integral_u^(1−2u) log((1−v−u)/u)/(v(1−v)) dv.

Consequently the correction has the limit

    C_a/P -> 2 integral_(.5+tau)^(1−tau) b3(u(t)) dt
             − (2/3) integral_S b3(u(t)) dt.

PNT counts ordered tuples; repetitions cost O(P^(1−u)) and division by 6 gives distinct prime triples. The formula and uniform compact-range argument are detailed in #115 §2. The companion upper-bounds the first integral by the FULL interval [.5,1], lower-bounds the subtracted integral on S, and gives the strict bound 1.47. For the outer integrals use right/left endpoints since the triple simplex shrinks with u and u decreases with t. For the inner positive integrals, bound the decreasing logarithm at cell endpoints and the concave denominator by its cell extrema; the log enclosure uses rational geometric tails of the atanh series. This is a certificate by rational inequalities, not floating-point quadrature.

## First unsupported estimate / gaps

Nothing here estimates the actual pointwise composite correction of #115. In particular no claim is made that a bounded number of real prime divisors q can be assigned to each label, or that the q's can satisfy the same translated congruence relation for one even N. The obstruction refutes the indicated *relaxation*, not (1) of #115, any conjectured actual lower bound, or the real Mur II. For example actual log weights lie in a very sparse discrete subset of the nonnegative vectors constructed here. That information, or genuine residue-compatible correlations beyond the divisor densities, must enter an attempt to prove C(N)>=1.94P on BadFamily. A lower-sieve refinement consuming only (T1) and (T2), even granting the necessary prime mass, cannot do it.

The proof is asymptotic; no effective P threshold is asserted. The companion tests exact finite transport identities using three (P,M,D) tuples, for every odd d<=D, with rational weights. Those examples are only finite arithmetic checks, not realizations of (T1)–(T4) at small P. Lean/Lake not executable in the environment. No paid API call or rerun; no change to main.

## Quantitative gain (or quantified obstruction)

We do not merely invoke the classical parity problem: the transport removes the small-support unbounded weights of a naive parity example, puts every weight on actual odd integers <=P, enforces one global (5/3)log P budget per label, and preserves even the complete low-divisor moments with arbitrarily strong logarithmic savings. It realizes simultaneously a prime incidence coefficient >1.28, yet a composite correction <1.47, whereas the required correction in #115 is 1.94. These are mutually consistent even with arbitrarily small signed remainders of the specified sieve level. The deficit from 1.94 is at least .47 in the relaxation; this is much larger than the .0077 margin in the conditional closure criterion. No claim of bibliographic novelty for the classical parity density is intended: the repo-specific two-scale bounded-mass transport and the numerical profile comparison are the new calculation.

## Next action

Use the actual arithmetic coupling between the marked factorization of ell and the LARGE prime q dividing N−ell, not only the low-divisor moments of the marginal label measure. A concrete direction is a mixed joint statistic involving the least factor of ell, the complementary factor of ell, and the residue N mod q, with an estimate uniform in N after restricting to the bad-height structure; it must rule out the transport mechanism in the relevant marginals. The ordinary lower-sieve Buchstab recursion at the same level already cancels exactly back to 2/lambda (#115 §4), so it should not be recycled as a closure. A verified estimate on actual two-/three-prime label incidence remains the first missing input. Complementary bands and effectivity also remain open.
