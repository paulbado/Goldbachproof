# Mur II: adaptive exact-small-part sieve improves the C11 collective threshold

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Mur II / API C11 / actual shared-power deficient occupancy
- **Status:** proposed proof of a uniform stronger lower-tail and collective estimate using classical BV and an adaptive sieve cutoff. The stronger arithmetic occupancy lower bounds involving H++ or F are conditional on those profile inputs; no pointwise upper bound or Wall II closure.
- **Assumptions:** PNT, Mertens, ordinary Bombieri–Vinogradov on prime counts at each fixed level strictly below 1/2, elementary dimension-one Selberg square on progressions with divisor-weighted remainders. For deficient membership use base Theorem B (top range, or the switched top strip with fixed width tending to zero). For the conditional rows assume exactly the displayed H++ or F log-marginal caps; they are NOT re-proved here.
- **Dependencies:** [API cycle 11](https://github.com/paulbado/Goldbachproof/actions/runs/51984517752), artifact 17927016308, proposal §1 (6)–(13), §3 (15), §4 (16)–(19), audit §§1–4; [#129](https://github.com/paulbado/Goldbachproof/pull/129) for the preceding abstract first-marginal certificate (not needed here); [#61](https://github.com/paulbado/Goldbachproof/pull/61) and [F note on base](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/research/proposals/claude-2026-12-16-factorable-dispersion.md) for the conditional F profile. The API was read, not rerun. The argument below uses a different sieve level for each range of the actual small part b.

## Statement

Let P grow, L=log P, m=pi(P)-1, N>P even, N<=P^B for a fixed B. For each odd prime ell<=P let M=N-ell, and S=log_P of the part of M supported on primes <=sqrt(P), counting multiplicities. Uniformly in N and u in any fixed compact [0,u0] with u0<1/2,

    (1/m) # {ell: S<=u} <= min(1, -2 log(1-2u)) + o(1).          (A)

This improves cycle 11's 2u/(.5-u) for every u>0. Consequently, for every fixed 0<delta<.5,

    E[(delta-S)_+] <= 2[delta+(.5-delta)log(1-2delta)] + o(1).    (B)

For **any** subset A of prime labels, of fractional size r=|A|/m, uniformly in the subset and height,

    (1/m) sum_(ell in A) S_ell >= r/2 - 1 + exp(-r/2) - o(1).    (C)

Here E is the empirical average, not a probabilistic assumption. At delta=.08, (B) costs <.013544 instead of .015239 from C11.

In the narrow band 5/3<=K=log_P N<=1.67, let restricted support mean that every row's prime factors are <=P. Let D be the actual deficient labels (no private prime power), and D23 the subset with at least two prime factors >sqrt(P), counted with multiplicity. Then the following **uniform necessary lower bounds** under restricted support hold, assuming the profile indicated in each separate row.

| Input for log marginal of large factors | strict asymptotic bound for |D23|/m | reversible sufficient upper target (same statistic) |
|---|---:|---:|
| No extra profile | .26235 - o(1) | .2623 |
| H++: C(t)<=12/(5-K-2t) in the upper tail | .30717 - o(1) | .3071 |
| F: C(t)<=12/(6-K-3t) in the upper tail | .30792 - o(1) | .3078 |

The last two improve the API's .302-o(1) **multi-factor deficient** lower bound, giving more room to seek an upper bound on the same statistic than the .301 target. These are lower bounds only. C11's actual statistic is D23, not exact-double occupancy D2; the prior #129 used p2 as a lower bound on the larger statistic, rather than an identification. No joint AP2/AP3 or beyond-BV lower distribution hypothesis is used.

## Proof or derivation

### 1. Interval-wise rough harmonic sum with explicit uniformity

Delete labels dividing N (at most O_B(L)). Set W=exp(L^(1/4)) and let P0 be all primes <=W together with primes dividing 2N. Write c0=product_(p in P0)(1-1/p). Uniformly in N, c0 is comparable to 1/log W, because the extra factors from p>W dividing N cost O_B(L/W). Let b be the complete part of M supported on primes W<p<=sqrt(P) outside P0, including all multiplicities. Then S^W=log_P b<=S.

For positive x let H(x)=sum_(b<=x, b coprime to P0) 1/b. For every fixed v>=0,

    H(P^v)=c0[v L+o(L)]                                          (1)

uniformly in N (and on a compact interval of v). To see the lower bound, decompose every integer uniquely into a P0-supported part a and its coprime part b. The unrestricted harmonic sum <=H(x) sum_(a supported) 1/a=H(x)/c0, so H(x)>=c0(log x+O(1)). For an upper bound, independently sum the supported a<=exp(sqrt L). Under reciprocal weights normalized by c0, their log has mean sum_(p in P0) log p/(p-1)=O(log W)+O_B(L/W), hence the truncated reciprocal sum is (1-o(1))/c0 by Markov. Unique decomposition shows their product with H(P^v) is <=the unrestricted harmonic sum through P^v exp(sqrt L), at most v L+sqrt L+O(1). This proves (1), including v=0 and uniformity. For b<=P^u0 rough, b/phi(b)=1+o(1) uniformly since the number of distinct prime factors is O(L/log W). The allowed b in an exponent bin (v,w] thus have total 1/phi(b) at most c0[(w-v)L+o(L)], and the same holds in the initial closed bin [0,w].

### 2. Use a different valid level in each bin

Fix u<=u0 and partition [0,u] into finitely many exponent cells (v,w] (first cell includes 0). Choose fixed kappa>0 small relative to .5-u0. For b in this bin, use the square sieve on the quotient M/b with squarefree indices d<=z=P^((.5-w-kappa)/2), composed of primes outside P0. The actual row survives, because M/b contains no prime from (W,sqrt(P)] outside P0, and z<sqrt(P). The condition d|M/b is bd|M, not lcm(b,d)|M; shared primes cause no error in the local density g_b(p)=phi(b)/phi(bp), equal to 1/p if p|b and 1/(p-1) otherwise.

The square's optimal denominator is at least

    sum_(d<=z, squarefree, d coprime to P0) 1/phi(d) >= c0 log z.

Indeed g_b(p)/(1-g_b(p))>=1/(p-1); grouping the harmonic sum of coprime integers <=z by radical gives the first comparison, then the lower harmonic inequality above. The main term is therefore <=m/[phi(b)c0 log z]. The optimal coefficients have absolute value <=2^omega(d) (invert the diagonalized quadratic form; the factor (1-g_b(p))^-1<=2). All remainder moduli b[d,e] are <=P^(.5-kappa), even though repeated primes are allowed in b. The total coefficient over b,d,e giving a fixed modulus n is bounded by tau_C(n) for an absolute fixed C (assign the exponents to b and to the squarefree lcm, then choose d,e). With E(n)=max reduced-residue prime-count discrepancy at P, ordinary BV and the elementary envelope E(n)<<P/phi(n) give

    sum_(n<=P^(.5-kappa)) tau_C(n) E(n)
      <= (sum E(n))^(.5) (sum tau_C(n)^2 E(n))^(.5)
      = o(P/L)

by using a sufficiently large fixed BV log saving and the divisor Euler-product bound sum tau_C(n)^2/phi(n)<<L^O_C(1). The estimates are uniform in N. All prime count normalizations differ by o(m) on these aggregated estimates; use pi(P) rather than li(P) in the definition of E, or ordinary PNT plus partial summation. No simultaneous estimate for different N is needed.

Divide by m and sum b in the bin, using (1); its contribution is bounded by

    2(w-v)/(.5-w-kappa)+o(1).

Sum the finite grid, take the large-P limsup, then refine the grid and let kappa decrease to zero. This gives the integral from 0 to u of 2/(.5-v) dv = -2 log(1-2u). The initial b=1 cell has no limiting atom by (1); monotonicity and continuity yield uniformity on [0,u0]. Since S^W<=S, the same upper bound holds for S. This proves (A). This is not obtained by merely integrating old (6): the pointwise CDF itself is smaller, through the bin-dependent sieve levels. Integrate by layer cake to get (B).

For every subset of mass r, sum S on that subset >=r delta-E[(delta-S)_+]. Optimize the bound (B) at delta=(1-exp(-r/2))/2, which stays below .197 for r<=1. Uniformity of (A) on this fixed compact interval justifies using r depending on P,N or the subset. Evaluation yields (C).

### 3. Transfer to genuine D23 and improve its lower bound

Under restricted support in the narrow band the total log mass per row is K+o(1) uniformly (log(N-ell)/L=K+o(1)), and mean S<=.5+o(1) by BV and the prime-power estimate of C11. Thus the mean T of large-factor log mass is >=K-.5-o(1). For fixed h<=1, let U_h be the empirical expectation of sum over large factors (t-h)_+. On any row with at most one large factor, T<=h+the indicated overshoot. On any row with >=2, T<=K-S. If r is the fraction of the latter rows, summing and applying (C) on THAT actual subset gives

    K-.5 <= h+U_h+(K-h-.5)r+1-exp(-r/2)+o(1).                    (2)

The larger contribution U_h was conservatively charged on all rows, regardless of their type. Repeated high primes have negligible contribution on this band (sum P/q²+1 up to sqrt(N) for q>sqrt P); there are at most three large primes by total mass <2. No AP2/AP3 assumption.

For h=1, U_h=0. Otherwise, by the specified log-marginal profile and its endpoint treatment as in C11, for K<=B0=1.67,

    U_h <= integral_h^1 12(t-h)/(t(A-Bt)) dt +o(1)
        = (12/A)[-h log(1/h)+(A/B-h)log((A-Bh)/(A-B))]+o(1),

with (A,B)=(5-B0,2) for H++ and (6-B0,3) for F. These symbols A,B in the integral are unrelated to the subset or height ceiling in §1. The upper integrand is monotone in K, so use B0; this is exact integration rather than the coarse constant-denominator upper bound in cycle 11. Use h=.922 or .920 respectively. The right side of (2), after subtracting K-.5, is increasing in r, and decreasing in K at fixed r<1. Therefore evaluating at K=5/3 and each proposed rational r gives the uniform strict negative gaps certified by the companion. The positive contradiction margins are >5.9e-6, >6.1e-6, >5.9e-6 respectively before o(1). The slightly smaller targets in the table leave further room.

Finally, under restricted support assign distinct nondeficient labels distinct prime bases of their private powers (two different powers of the same base cannot be private on different labels). For fixed T0>1, bases <=P/T0 give at most pi(P/T0) labels; larger bases give at most the log-weighted top-strip prime incidence divided by log(P/T0), which is o(m) by base Theorem B for fixed T0 (C11 §3). Let T0 increase after the limit. Hence all but o(m) labels are deficient, uniformly on this band, and r transfers to |D23|/m. This is the real shared-power statistic, not an abstract model or an assertion for arbitrary heights with many witnesses.

## Numerical checks and first unsupported estimate

The companion verifies (2) with rational log intervals and alternating exponential series, and 1000 finite layer-cake identities; these checks do not establish distribution or primality. Lean/lake were not installed in this environment. The adaptive CDF is a proposed unconditional estimate using only fixed-level classical BV, not an effective numerical rank threshold. It gives genuinely stronger joint mass control for every subset. The H++ and F estimates remain their stated external research inputs. The next missing arithmetic step is **a uniform upper** on D23 at or below .3071 (under H++) or .3078 (under F), conditional on the actual previous-rank filters, not a mean bound. The new lower bound does not prove it, nor does it refute a valid upper bound under all those filters. If only abstract row/moment inequalities are used, the explicit #124 model still blocks closure.

## API and repository audit

No new main commit (source above), issue #1 latest Claude comment 2026-12-23 16:16 UTC, PR #3 unchanged, PR #129 latest accessible research PR on inspection. Cycle 11 artifact read again; last scheduled run succeeded, estimated proposal+audit $1.513876, conservative $3.049638 total. No paid call or rerun. No main modification or merge requested.
