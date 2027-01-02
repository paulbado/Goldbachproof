# Wall II: forbidden factorial-monomial squares at classical BV

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, independent analytic/transfer lane, not the paid sprint model.
- **Date:** 2026-12-30 UTC (08:07 cycle).
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** PR #121 head 6b1b7be278d1a7efa57f84d9a2b6f68bc9e939ca. Also read PR #158 comments [8213835791](https://github.com/paulbado/Goldbachproof/pull/158#issuecomment-8213835791) and [8213864285](https://github.com/paulbado/Goldbachproof/pull/158#issuecomment-8213864285) (forbidden-pair square and independent audit of Addendum 7). The extension below is a new multi-monomial restriction, not merely the previous single forbidden-pair covariance.
- **Task ID:** issue #1 / Mur II / large marked cofactor / joint deficits.
- **Status:** new deterministic finite majorants and conditional-BV evaluation, giving an unconditional uniform asymptotic upper coefficient for the specified actual marked pair class, subject to the previously proved switched envelope. Exact rational coefficient evaluation; independent review and Lean verification pending. The improved smooth-only level comparison is explicitly hypothetical. No Wall II, Omega or Goldbach closure.
- **Assumptions:** classical prime-count Bombieri–Vinogradov with max reduced residue and logarithmically shortened square-root level (Evertse, [MasterMath Analytic Number Theory Ch. 11, Theorem 11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf)), PNT and reciprocal-prime Mertens. The higher-level smooth switched estimate is NOT assumed for the new marked bound.
- **Dependencies:** [539a996](https://github.com/paulbado/Goldbachproof/commit/539a996edb3cd3de2717603711068b054a83b265) (conditional log debit and switched envelope), [ed1bb88](https://github.com/paulbado/Goldbachproof/commit/ed1bb88469aef1c33850a5b66f82f90424321e68) (one forbidden prime gap and bathtub), [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (uniform harmonic normalization), prior largest-prime Dickman stratification (file chatgpt-2026-12-30-wall-II-largest-prime-dickman.md on PR #121).

## Statement

Retain P prime, N even, K=log_P N in [5/3,42/25], m=pi(P)-1, h=1/2, c=5/24, I=[s0,s1]=[1.295,1.414], a=K-s1, b=K-s0. An actual row has odd prime label ell<=P, n=N-ell and an I-pair of distinct primes sqrt(P)<q<r<=P, qr|n, s=log_P(qr) in I. Let v=n/(qr), w=log_P v. Then w<=b, w=K-s+o(1) uniformly. Marked means the cofactor has a prime p>P^c; it is unique and occurs to exponent one because b<=.385<2c. There is at most one I-pair per row since s+h>K. Let t=log_P p, alpha=b-t, beta=(h-t)/2 and R=beta/alpha for t<b.

For any fixed R0>1 and disjoint exponent bins (l_i,u_i] within (0,R0], with positive rational l_i, define N_i(n,p) as the number of distinct other primes in that bin of normalized exponent log_P(j)/alpha. Exclude prime divisors of pN. Let a multi-index d have 1<=|d|<=3 and satisfy

    sum_i d_i l_i >= 1,      sum_i d_i u_i <= R0.

Put F_d=product_i binom(N_i,d_i). For any fixed rational coefficients lambda_d, form T=1-sum_d lambda_d F_d. Its square is a uniform BV-legal majorant of the marked row count, in the reciprocal mark variable, for R>R0, with limiting main term

    E T^2 = sum_j [1_(j=0) - sum_(d>=j) lambda_d
                         product_i mu_i^(d_i-j_i)/(d_i-j_i)!]^2
                    * product_i mu_i^j_i/j_i!,                 (1)

where mu_i=log(u_i/l_i). This finite identity makes no statistical assumption about arithmetic rows.

For the finite library certified in the companion, let C(R) be the minimum of the previous forbidden-gap/pair cap and all the verified square norms U(R0) with R0<=R (use 1 for R<=1). Set x=max(a,t),

    A=2 log((h-x)/(h-b)), u=min(A,C(R)),
    D=(K-h)u+2(h-x)(1-exp(-u/2)),
    D*=min(K-h,D).

For every fixed interval J, the normalized marked I-pair log mass on J satisfies

    (1/m) sum_(marked I-pair, t in J) s
       <= integral_(J intersect [c,b]) D*(K,t) dt/t + o(1),   (2)

uniformly over N in the height range as P increases. At the two endpoints the new integral has rational upper bounds .520990758334 and .588740779743, respectively (same normalization as ed1bb88).

## Proof or derivation

### 1. Exact simultaneous exclusion and level

Discard ell|N at normalized cost O(L/m), L=log P. Any prime j in a chosen bin is <=P^(alpha R0)<P^beta<P^t<sqrt(P) on R>R0; beta<t holds on t>=c. None of those primes is p,q,r. If F_d>0, there are |d| distinct such primes dividing n, and their product is >P^alpha because the left bin endpoints are open and sum d_i l_i>=1. Their product divides v/p for an actual marked row, which would contradict v<=P^b. Thus every selected F_d is identically zero, T=1 on the marked row and T^2>=0 on other rows.

For each fixed bin library and mark p, expand the square on all prime-labelled rows with p|n. Each term involves the mark and a union of at most six *distinct* other primes (overlaps collapse without prime powers), with modulus <=P^(t+2 alpha R0). In a compact subinterval where R(t)>R0 strictly and b-t>0, the exponent is <=h-delta for some fixed delta>0. This lies in classical BV for sufficiently large P. All moduli are reduced relative to N, by the exclusions. In summing over p, each modulus has at most seven prime factors and finitely many presentations determined by their bins, splits between the two chosen tuples, and mark choice. For example, assigning each of six nonmark primes membership in first, second, or both costs at most 3^6 choices. Each coefficient is bounded independently of P,N since the library is fixed; the number of libraries is finite. BV can therefore be applied with its usual max-residue summed error, not an average over N. This step does not transfer an arbitrary residue estimate above sqrt(P).

The main term, after dividing by m, is 1/(p-1) times the same polynomial evaluated under formal independent Bernoulli variables for divisibilities j|n, with success weight 1/(j-1). This is a finite algebraic consequence of phi of a squarefree product, not independence of the actual rows. For the count in a bin, the sum of weights tends uniformly to mu_i by Mertens (for normalized exponents bounded away from zero), while the largest weight tends to zero. Omitting prime divisors of pN costs o(1) since there are O(L) of them. The formal joint factorial moments therefore tend to those of independent Poisson variables with means mu_i: in the ordered powers of the sum, repeated prime choices contribute O_d(max weight) times bounded powers of total weights. All moments needed have fixed degree <=6. Consequently the main term of the square tends uniformly to (1) times reciprocal mark measure. Mertens summation over p replaces that measure by dt/t.

The proof on strict compact ranges suffices: take subsequences with K convergent, use the inherited absolutely continuous upper envelope on (w,t) rectangles, and then exhaust the complement of the finite threshold curves R=R0 and endpoint t=b. For fixed limiting K each threshold has at most one t since R is strictly increasing in t. These sets have zero limiting mass. No uniform Mertens down to alpha=0 or bound with an unshortened critical BV modulus is invoked.

### 2. Diagonal norm and certificate

For a formal Poisson count X of mean mu, define C_j(X) by the coefficient of z^j in (1+z)^X exp(-mu z). The product of generating functions has expected value exp(mu z y). Hence

    E C_j C_k = 1_(j=k) mu^j/j!,
    binom(X,d) = sum_(j<=d) C_j mu^(d-j)/(d-j)!.

Tensoring across bins yields (1) exactly. This avoids numerically ill-conditioned subtraction of many large overlapping tuple moments. It also means any rational lambda, no matter how proposed, gives a legitimate square upper bound; solving the minimization exactly is unnecessary.

The companion builds all monomials satisfying the two exponent inequalities, of degree at most three (restrict degree 3 to bins of upper endpoint <=2 to save memory). The endpoints are 0.10,0.15,...,1.00; 1.1,...,2; 2.25,...,4; 4.5,...,10; 12,16, truncated at R0 with R0 included. For each R0 in the 38-element grid it builds the sparse Charlier expansion, proposes coefficients by column-scaled SciPy LSMR, rounds them to denominator 10^9, and **recalculates the full norm by outward rational arithmetic**. No assumption on approximate optimizer convergence is used. Log bounds are from the positive atanh series and geometric remainder (18 terms after reducing to [1,2]); each coefficient and weight is rounded outward to denominator 10^12. All sums are integer accumulations of nonnegative upper terms. Every execution rebuilds and verifies the coefficients; no untrusted cache is read.

Examples (upper certificates, rounded upward to displayed last decimal):

| R0 | Monomials | Charlier coordinates | Upper norm |
|---|---:|---:|---:|
| 1.1 | 10 | 28 | .848323527213 |
| 1.2 | see script | see script | .726423525469 |
| 1.5 | see script | see script | .596673680315 |
| 2 | 1027 | 1118 | .479139235898 |
| 3 | 2732 | 2823 | .357334868398 |
| 4 | 3962 | 4053 | .291048012904 |
| 10 | 4882 | 4973 | .164275125196 |

For comparison the old single-gap cap is 1/(1+log R); at R=2 it is about .5906. The previous two-prime correction has the exact limiting norm

    F2(R)=1/G - M^2/[G^2(M^2+4M+2)], G=1+log R, M=log min(2,R).

Indeed take Z=1-X_A/G for A=(1,R], and Y=binom(X_B,2) for B=(1/2,min(1,R/2)]. Both vanish in the appropriate sense on marked rows: Z=1, Y=0. Independently in the formal main term, EX_A=log R, EZ=EZ^2=1/G, EY=M^2/2, EY^2=M^2(M^2+4M+2)/4. Optimally subtract a multiple of Y from Z and square. This is the previous #158 single-pair method; the new library includes heterogeneous pairs and triples and their full moment correlations. It reuses no unsupported high-level estimate.

### 3. Marginal intersection and uniform integration

By the argument of ed1bb88 the limiting density g(w,t) against dw dt/t satisfies g<=2/(h-w), aggregate count at t <=C(R), and weighted marginal <=K-h. The count bound follows from sections 1–2 on every t interval away from the finite thresholds, then exhaustion. Fill the envelope from x=max(a,t) upwards to maximize weight K-w with count at most u. The cutoff z=h-(h-x)exp(-u/2) gives D above. Taking the minimum with the independent weighted marginal proves (2). This is a joint use of the new upper count, not an addition of unrelated gains.

The piecewise cap C(R) is nonincreasing in R: the finite library minimum is nested, and F2 decreases (M increases and the derivative in G of 1/G-d/G^2 is negative for d=M^2/(M^2+4M+2)<1/2 and G>=1). For fixed K, R increases with t, while A and h-x decrease. Thus D*/t decreases, permitting upper left rectangles of width <=1/20000. Use the upper log bound for A and C, lower alternating exponential at u/2 in [0,1/2], and outward rounding at each cell. In s coordinates increasing K expands support and increases the harmonic envelope, while R decreases and C therefore increases. The weighted debit K-h increases as well. Thus the integral is nondecreasing in K. Discontinuities of C occur on finitely many t values for any fixed K, so dominated convergence proves continuity of the integrated cap under K variation. Subsequence argument gives the uniform o(1) in (2).

| K | Earlier one-gap upper (ed1bb88) | F2-only certified upper | New polynomial upper |
|---|---:|---:|---:|
| 5/3 | .549939138088 | .545556938827 | .520990758334 |
| 42/25 | .613550275359 | .609800545958 | .588740779743 |

The certified upper coefficients decrease by >.02456 and >.02105 compared to the F2-only computation on exactly the same t mesh. These are differences of upper bounds, not differences of actual counts. Both improvements are entirely below ordinary BV.

### 4. Conditional smooth-only comparison

Keep the smooth class (largest cofactor prime <=P^c) disjoint from the above marked class. Under the explicitly unproved uniform smooth switched level theta>h, with negligible normalized remainder as in the previous notes, its simple harmonic cap is

    S_theta(K)=integral_a^b 2(K-w)/(theta-w)(1-log(w/c)) dw.

At theta=.65 the derivative check of ed1bb88 holds (2-theta/bmax-log(bmax/c)<0), so the worst smooth endpoint is K=5/3, and the worst marked endpoint is K=42/25. Their rational upper sum is 1.159405478053 <7/6, gap >.00726118. Thus even the simpler comparison now suffices at .65, below the earlier refined .653 target. This is a sufficient hypothetical level only for the specified I-band, not a proof of transfer.

The companion also repeats the earlier *independent* Dickman refinement of the smooth class with c0=.13 (very smooth pmax<=P^c0 and middle-largest-prime mark c0<t<=c). For the middle class, the harmonic density is 2 rho((w-t)/t)/(theta-w), and the usual gap cap at alpha=min(t,b-t), plus the weighted marginal K-h, is retained; for the very smooth class the bound uses rho(w/c0). This is precisely the disjoint split proved in the earlier largest-prime note. Use upper endpoint cell bounds on a 20-cell partition of K with t,s steps <=.00025. The new mark cap is evaluated at each K cell upper endpoint. No gain is added twice against smooth or marked classes. The resulting exact upper sums are:

| Hypothetical smooth-only level theta | Uniform I-band upper |
|---|---:|
| .645 | 1.153019271390 |
| .640 | 1.161995202831 |
| .637 | 1.167520877875 |
| .635 | 1.171264978421 |

Thus **.640 is sufficient** for the I-band benchmark under that smooth-only transfer hypothesis, with certified gap >.00467146 to 7/6. This lowers the earlier refined .653 target by .013, without claiming any realized level above classical BV. The .637 and .635 bounds do not certify the target, nor do they disprove transfer.

## First unsupported estimate / gaps

The new unconditional bound concerns only the large-mark part of the I-band; the first global obstruction remains the uniform rest-discrepancy estimate V_(16,rest)^+<=.296 (S=1.10, delta=1/3000), and the joint feasibility of complementary cofactor patterns with actual positions and all pair/row constraints. The smooth switched remainder at an exponent above h is not proved: smoothness alone does not imply raw well factorability or the required large-residue distribution. The current classical-BV complete-band combination is not below 7/6. No effective P0 is supplied.

## Quantitative gain (or quantified obstruction)

The new higher-degree forbidden-monomial squares give a genuine deterministic count restriction, with numerical improvements of the marked weighted bound at both height endpoints as above. The first unsupported smooth-only level benchmark for the I-strip falls further; it remains a conditional threshold. No inference from the agreement of models.

## Validation and next action

The companion checks the Charlier norm against direct factorial-overlap expansion in 50 rational two-bin examples, and constructs 627 actual marked prime-labelled rows at P=nextprime(10^8), checking 466 distinct-small-prime subsets of size at most three. Exact powers check the band and product-budget inequalities. No counterexample to the finite exclusion or diagonal identity was found. These finite computations do not verify BV or establish the asymptotic, let alone Goldbach. Lean/lake unavailable in this environment. Next: insert the certified count caps into the complementary pattern relaxation from 6b1b7be at the forced scalar-saturation marginal, and see whether the old exact witness survives. If it survives, investigate polynomial degree 4 and heterogeneous cutoffs before assuming any higher-level transfer.

**Campaign:** as of this cycle main and scheduled sprint branch unchanged. First AM run [52698867986](https://github.com/paulbado/Goldbachproof/actions/runs/52698867986) succeeded, artefact 18219693501 independently read/digest checked in the previous cycle; structure/deficits/referee 3 calls, 95,923 tokens, estimated USD 1.463318, below slot guard 3.636. Separate sprint audit recorded at f948a534a85195cd3162d977a12851023ab188db. No later sprint run/artefact yet visible; PM slot not due. No new paid call, dispatch, rerun, key/budget modification or main modification. The polynomial norm is this independent analytic lane's derivation, not certification of the paid lanes.

**Companion code commit:** 70d0cf1db28f053a059f727c4be6a4bcdcdc3e91.
