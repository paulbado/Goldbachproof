# Wall II / a numerical compact cutoff for the prime-conditioned central score

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, PR #138
- **Date:** 2026-12-28 UTC
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a. Original research source c6d99915a119c9fee22070c35ab407ecea7ba635; revision source 51fbbf92168605ac194a580e3f83e08e087f56b0. [Exact checks](../scripts/chatgpt_central_compact_cutoff.py). Revision in response to [Claude audit PR #147](https://github.com/paulbado/Goldbachproof/pull/147).
- **Task ID:** issue #1 / primo-radius / true prime source at 3p+3 and the lower complementary band
- **Status:** proposed unconditional partial result on paper, with the audit-flagged finite-dimensional bounds corrected and sharpened; the inherited first-difference moment proof remains unaudited independently. Explicit asymptotic tolerance and factor cutoff. No explicit starting N, no pointwise positivity proof and no Lean certification.
- **Assumptions:** [First difference, §§2–3](chatgpt-2026-12-27-wall-II-first-difference-and-first-prime.md), specifically (4), (5) and the unmarked mean, and the [Selberg square and denominator, §1](chatgpt-2026-12-27-primo-radius-selberg-tunable-transfer.md). The former uses maximal Bombieri–Vinogradov as in [Sedunova, Theorem 1.1](https://www.numdam.org/item/10.5802/jtnb.1098.pdf#page=3), the classical PNT with zero-free-region error, Mertens, a Selberg upper sieve and Plancherel. See [Garcia–Lee, §1](https://arxiv.org/pdf/2007.10313#page=1) for the Mertens formulas. No RH, GRH or EH.
- **Dependencies and attribution:** Muhamad Wakid, [Signed Composite Correlations and the Parity Problem in Binary Goldbach](https://hexagonmath.org/pdf/2612.07344v1), Theorem 1.1 (8), §§2 and 5. Wakid already gives a geometric truncation with implicit constants for the two-composite score and evaluates the signed simplex integrals. Here we bound the **absolute** simplex masses with the extra inverse-largest-coordinate cost from the prime-pair upper sieve. The resulting numerical tolerance concerns a prime source and one composite. We use the branch's window, outside the support range stated in Wakid's introduction. The [previous model note](chatgpt-2026-12-28-primo-radius-same-set-reflections.md) motivates the question but is not an input.

## Statement

Let N tend to infinity through even integers. Fix a smooth nonzero nonnegative w compactly supported in (0.21,0.24). Use the notation

    L=log N, c=integral w, a_i=w(i/N) log i for primes i, n=N-i,
    S(N)=product_{l|N} l/(l-1) product_{l not dividing N} (1-1/(l-1)^2),
    M=c N S(N), G=sum_{i,n prime} a_i log n,
    F(n)=sum_{d|n} μ(d) (log(sqrt(n)/d))_+.

Products are over primes. Only i in the support are used. Then (i,N)=(n,N)=1 since 4<N/i<5. For squarefree n with k prime factors write x_j=log q_j/log n in increasing order. Define

    f_k(x)=sum_{J subset [k]} (-1)^|J| (1/2-sum_{j in J} x_j)_+,
    F(n)=(log n) f_k(x).

Thus f_k is HALF the profile e_k in Wakid §5. Retain squarefree composites with

    k even, 2<=k<=210,      x_1 >= 10^(-80).                                  (A)

Let B_N be the sum of a_i F(n) on these rows divided by M. Let R_N be the sum of a_i |F(n)| divided by M on the remaining squarefree even-length composite rows. Then

    limsup R_N <= 0.006801480 < 0.0069,
    |G/(2M) + B_N - 1| <= R_N + o_w(1).                                      (B)

In particular a sequence of empty windows must have liminf B_N >= 0.993198520. A uniform B_N <= 0.99 would give G/M >= 0.006 for all sufficiently large even N. We do not prove that upper bound. The 105 possible factor counts still encode infinitely many prime correlations. The cutoff is numerical, not a feasible exhaustive search or an effective lower threshold in N.

At N=3p+3 the small prime i lies below p for large p, and the other prime is above the successor P by Bertrand. Throughout 2P<=N<=4P a pair here has i<P<=n. Failure of this restricted test need not be a failure in the entire admissible window.

## Proof or derivation

### 1. The unmarked mean, and why the order of limits matters

Write α=3/2-sqrt(2). The results of the first-difference note used here are

    sum_i a_i F(n) = M + o_w(M),
    sum_{i, P^-(n)<=N^η} a_i |F(n)| <<_w M η^α       (0<η<=1).                 (1)

P^- denotes the smallest prime factor. For the first assertion take its first-difference estimate (5) at h=B log L with B sufficiently large and moving endpoint sqrt(n), then its unmarked Bombieri–Vinogradov mean in §3. For the second assertion take its (4) at the same moving endpoint. Neither uses a bound on the signed progression statistic of that note. For any fixed η>0, nonsquarefree n with P^-(n)>N^η number O(N^(1-η)) by counting large square divisors. Their cost is o_w(M) by |F(n)|<=L τ(n), the divisor bound and S(N)>=2(1-π²/24)>1. Send η down to zero. For squarefree n>1, divisor pairing gives Λ(n)=(1-μ(n))F(n). Thus primes contribute G/2 and odd composite lengths contribute zero, proving the second part of (B).

As an immediate distinction from the earlier artificial weights, at 3p+3 put u=log log p. All real rows having ANY prime factor <=p^(1/u²) together cost O_w(M u^(-2α)) in the absolute central score, by (1). In particular the earlier intermediate band is negligible for this score. No assertion about a count without F follows.

The unspecified constant in (1) cannot give our numerical result by direct substitution. We will first bound arbitrary fixed compact pieces, then use (1) only to send an auxiliary cutoff down to zero. This precludes loss of mass at unbounded k.

### 2. Fixed-dimensional domination

On the ordered simplex 0<x_1<...<x_k, sum x_j=1 put

    dν_k=dx_1...dx_{k-1}/(x_1 ... x_k),     J_k(E)=integral_E |f_k(x)| dν_k / x_k.

For fixed k and a region E given by finitely many linear cuts and x_1>=β>0, we claim

    limsup (1/M) sum_{i, n squarefree of length k, x in E} a_i |F(n)|
        <= 8 J_k(E).                                                          (2)

Fix the product a of the first k-1 primes, let v=q_k and T=N/a. The two primes are v and N-av. The exact T here is N/a, not P/a. On a subinterval I of i/N in the support window, v ranges over length |I|T. Uniformly for contributing a, T≫N^(1/k), (a,N)=1 and a odd. The weighted count without logarithms is at most

    (8 c + o_w(1)) S(aN) T/log² T.

Indeed, use the Selberg square in the linked §1 with Y=sqrt(T)/log^10 T. Both primes exceed Y. The local forbidden counts are one for l|aN and two otherwise. The identical denominator is (1+o(1))log² Y/(2S(aN)), uniformly since aN<=N² and log T≫_k L. The rounding term O(Y² log^6(2Y)) is independent of I. Apply on fixed pieces with |I|T as main length and take upper step approximations of w, first fixing the mesh and then sending it to zero. No asymptotic prime-pair formula is used.

Now S(aN)/S(N)=1+o_{β,k}(1) since all factors of a exceed (0.76N)^β. With y_j=log q_j/L for j<k and y_k=1-sum_{j<k} y_j, one has x_j=y_j+O_k(1/L), log T=L y_k exactly and log n,log i=L+O(1). On the compact region the profile is Lipschitz. After division by M the bound is therefore the sum with measure 1/a of 8 |f_k(y)|/y_k² plus a vanishing error. Enlarge cuts by O_k(1/L) before dropping restrictions on v. The prime reciprocal measures converge on compact positive intervals to dy/y by Mertens, and their product gives (2). The ordering of the first factors is retained and cut boundaries have zero limiting volume.

For any fixed β, restricting to x_1>=β leaves at most floor(1/β) factors. The excluded part has P^-(n)<=N^β and hence normalized cost O_w(β^α). Thus on sending β down to zero (2) gives an upper bound for limsup R_N by

    8 sum_{k even, k>210} J_k(all) + 8 sum_{k even, 2<=k<=210} J_k(x_1<10^-80).   (3)

We used a finite sum at each β. The next estimates prove convergence independently.

### 3. Scaling out the largest prime

For m=k-1 normalize by the largest coordinate, writing z_i=x_i/x_k for i<=m. Extend f_k homogeneously by replacing 1/2 with half the sum of coordinates. Under this substitution x_k=(1+sum z_i)^(-1) and the Jacobian for the first m coordinates is x_k^k. Homogeneity cancels precisely the 1/x_k in J_k. Symmetry of the first m coordinates gives

    J_k(all) = (1/m!) integral_{(0,1)^m} |f_k(z,1)| product dz_i/z_i.

For x_1<η in the ordered region we may require min z_i<kη in this cube. Write g_z(v)=sum_{D subset [m]} (-1)^|D| (v-sum_{i in D} z_i)_+. For m>=2 it is compactly supported by affine cancellation. Choose a=1/3 and integrate with the largest variable t from a to 1 and the others in (0,t). By homogeneity this integral with measure dt product dz_i/z_i equals (1-a^2)/2 times the cube integral. For the marked version impose min z_i<t kη and enlarge to min z_i<kη. Enlarge the inner cube to (0,1)^m. With s=sum z_i the integrand is the absolute value of

    g_z((s+t)/2) - g_z((s-t)/2).

The two images of [a,1] under (s±t)/2 are disjoint, of combined length 1-a. The triangle inequality, change of variable and Cauchy–Schwarz on the UNION therefore bound the t-integral by 2 sqrt(1-a) ||g_z||_2. After dividing by (1-a^2)/2 the cost is at most

    C0 (1/m!) integral ||g_z||_2 product dz_i/z_i,                        (4)
    C0=4/[(1+a)sqrt(1-a)]=3 sqrt(3/2)<147/40.

This optimizes the prefactor within these interval/Cauchy estimates: the denominator (1+a)sqrt(1-a) is maximized at a=1/3. The former calculation used [1/2,1] and separately bounded both images, with the weaker coefficient 16/3. No new arithmetic hypothesis is used.

### 4. Corrected and strengthened explicit frequency bands

Use the transform with kernel exp(-iξv). The second derivative gives transform magnitude |ξ|^(-2) product |1-exp(-iξz_i)| for g_z. In |ξ|<=1 the L² norm contribution is at most product z_i since 1/sqrt(π(2m-3))<=1. Its integral in (4) before C0 is at most 1/m!, or m b/m! with mark min z_i<b<=1.

For T=2^j, j>=0, consider T<=|ξ|<=2T. Use Cauchy–Schwarz on the z integral of the band norm with multiplicative weights Y(z)=1/(Tz) for z<=1/T and 1/sqrt(2) otherwise. Put s_T=sqrt(2) log T and r=|ξ|/T in [1,2]. The two scalar integrals are

    U=integral_0^1 (1/Y(z)) dz/z=1+s_T,
    V=2 integral_0^1 (1-cos(ru)) du/u²
       + sqrt(2) [log T - integral_r^(rT) cos v dv/v].

**Correction of audit flag.** The former bound 2 on the first summand of V was false: at r=2 the quadratic-minus-quartic Taylor lower bound gives 4-16/36=32/9>2. The following uniform argument replaces it, without a numerical assumption about the cosine integral.

For 0<=ru<=2 the alternating Taylor bound yields

    2 integral_0^1 (1-cos(ru)) du/u²
          <= r² - r^4/36 + r^6/1800 <= 808/225.

The last polynomial is increasing on [1,2] (differentiate), and the last constant is its value at r=2. For all r in [1,2], R>=r,

    integral_r^R cos v dv/v >= -I,
    I=integral_(π/2)^(3π/2) (-cos v) dv/v.

In fact the possible negative initial segment is contained in that first negative lobe; the remaining lobes begin with a positive one, and the integral of each positive lobe dominates that of the following negative lobe by the decrease of 1/v. A partial last lobe cannot reduce the value below the initial negative-lobe bound. This proves the inequality for all R, not just R=rT.

By symmetry under v=π±u and 0<=u<=π/2, the estimate 1/(1-z)<=1+4z/3 for z=u²/π²<=1/4 gives

    I= (2/π) integral_0^(π/2) cos u/(1-u²/π²) du
      <= (2/π) [1+(4/(3π²))(π²/4-2)]
      = (2/π)(4/3-8/(3π²)).

Using 3.14<π<22/7 and 1.414<sqrt(2)<1.415, the rational certificate gives V<s_T+91/20. Hence AM–GM yields

    sqrt(UV) <= A_T=111/40+sqrt(2) log T.

This is strictly sharper than the former 3+sqrt(2) log T and follows from valid elementary bounds. The L² frequency factor including both signs and the Plancherel normalization is sqrt(7/(24π)) T^(-3/2) < (61/200) T^(-3/2). The bound before C0 on this band is

    (61/200) T^(-3/2) A_T^m/m!.                                           (5)

For Tb<=1, designating one marked variable changes the integrals for that variable to U'=Tb and V'<=4Tb, not the formerly stated 2(Tb)^2. Indeed |1-exp(-iξz)|²<=4T²z². A union bound therefore replaces A_T^m/m! by at most 2Tb A_T^(m-1)/(m-1)!. The unrestricted estimate remains available. For example at r=2 and Tb=1/10 the same Taylor lower bound gives V' >= 4Tb-4(Tb)^3/9 > 2(Tb)^2. This proves the old individual estimate false, not just unproved. The corrected product bound sqrt(U'V')<=2Tb is precisely the marked estimate used previously.

### 4a. A better summation of the high-length tail

Put λ=2sqrt(2)/3, A=111/40, δ=log 2 and m=k-1. For the continuous function

    H_m(v)=exp(-3v/2)(A+sqrt(2)v)^m/m!,    v>=0,

the logarithmic derivative is decreasing, hence H_m is unimodal. For a nonnegative integrable unimodal function H on [0,infinity), each superlevel set is an interval. It contains at most its length divided by δ plus one lattice points jδ. Integrating in the level gives

    sum_{j>=0} H_m(jδ) <= (1/δ) integral_0^infinity H_m(v) dv + sup H_m.

Set E=exp(3A/(2sqrt(2)))<19 by the positive Taylor series certificate. Shifting the integral down to zero yields

    integral H_m <= E λ^m/(3/2).

The supremum is at most E λ^m m^m exp(-m)/m! <= E λ^m/sqrt(2πm), by the usual Stirling lower bound. For m>=201, 1/sqrt(2πm)<1/35 and 1/m! <= λ^m/1000 (already m!>=2^(m-1) suffices). Using δ>.693 in (4),(5), the certificate gives

    J_k(all) <= C0 [1/1000+(61/200)*19*(1/(1.5*.693)+1/35)] λ^(k-1)
             < (106/5) λ^(k-1)                     (k>=202).

This is an absolute bound on the same simplex integrals, valid independently of the prime-conditioned transfer. It replaces 120 λ^(k-1). The large-k contribution in (3) is now at most, using λ²=8/9 and λ<.943,

    8*(106/5)*9*.943*(8/9)^105
      = 0.006125833564946323... .                                      (6)

In particular the first excluded even length is 212, i.e. m=211.

### 4b. A better small-coordinate tail

Use b=210 times 10^(-80), the same mark for every retained length. The k=2 integral is at most b. The low-frequency sum and k=2 together are at most C0 e b before the sieve factor 8. At each high band summing (5) first over lengths, enlarging to all m>=2, and taking the minimum of the two marked and unmarked sums gives

    C0*(61/200) exp(A) T^(-α) min(1,2Tb).

Take σ=3/35<α=3/2-sqrt(2), certified by sqrt(2)<99/70. Splitting the geometric sums at T=1/(2b) gives

    sum_T T^(-α) min(1,2Tb)
        <= (2b)^σ [1/(1-2^(-32/35))+1/(1-2^(-3/35))]
        < 20 (2b)^σ.

The last strict inequality follows by raising rational upper bounds .531 and .943 for the two respective powers to the 35th power. The rational certificate verifies exp(A)<16.1 and (2b)^σ<234/10^9 by positive Taylor bounds and integer powers, respectively. Therefore the small-coordinate contribution in (3) is at most

    8*(147/40) [3 b+(61/200)*16.1*20*(234/10^9)]
           < 0.000675646.                                             (7)

Adding (6) and (7) proves the strengthened (B), while retaining only the 105 even lengths through 210 and raising the minimum log-coordinate cutoff from 10^(-90) to 10^(-80). All stated comparisons of numeric constants are rational, separate from the analytic estimates.

### 5. A necessary excess in one fixed length

Write B_{N,k} for the retained signed contribution of length k, normalized as in B_N. Define the **full**, uncut benchmark b_k by integrating f_k against ν_k. For even k Wakid §5.1 gives

    b_k = (-1)^(k/2+1) / (2π(k-1)!) integral_0^π v^(k-1) cot(v/2) dv.

For clarity this normalization follows by integrating the homogeneous f_k against product exp(-x_i) dx_i/x_i on the positive orthant divided by k!. The radial integral is one. The affine part cancels, leaving one quarter of the alternating sum of absolute signed linear forms. Insert |x|=(2/π) integral_0^infinity (1-cos(tx)) dt/t². The alternating exponential factors give (2i arctan t)^k after integrating in the coordinates. The interchange after pairing follows from the bound O(min(t,1+log(1+t))) on the exponentially damped absolute sine integral with measure dx/x. Integration by parts and v=2 arctan t give the formula.

Summing the sine series gives sum_{k even>=2} b_k = (1/(2π)) integral_0^π sin(v) cot(v/2) dv = 1/2. The tail beyond 210 has magnitude below 10^(-6) by cot(v/2)<=2/v and the factorial denominator. Since 105 times 0.00469 is 0.49245, (B) implies that for every sufficiently large empty window **at least one** even k<=210 has

    B_{N,k} - b_k > 0.00469.                                                  (8)

Along any infinite sequence of empty windows some fixed length repeats infinitely often. This is a signed excess. At length four it can mean a shortage in absolute mass because f_4<=0. For instance, controlling all 105 differences above by 0.00469 would give positivity with slack. No assumption that conditioned prime incidences agree with these benchmarks is used to deduce (8).

## First unsupported estimate / gaps

We have no uniform upper bound B_N<=0.99 or simultaneous estimates excluding (8). In particular dropping negative terms and using the absolute sieve budget at length two already loses too much: f_2=x_1, J_2(all)=1, and the upper bound 8 from (2) exceeds the entire target. The four-factor term is nonpositive and both signs occur at lengths six and eight. Nothing here excludes the possibility of a large semiprime contribution offset by too few four-factor rows. The argument takes N to infinity before removing the auxiliary cutoff and gives no effective starting height. Neither the full Mur II nor Lemma Ω is proved.

## Quantitative gain (or quantified obstruction)

The normalized absolute loss from the omitted even composite rows has limsup below 0.0069 (previously below 0.007). At the same target tolerance this reduces the maximum factor count 240 to 210 and improves the minimum logarithmic coordinate by ten decimal orders of magnitude. The forced one-length excess increases from .0041 to .00469. This is still conditional on the inherited FD mean and absolute-moment estimates. The numerical constants are independent of w after normalization for each fixed w. This replaces the unknown complexity cutoff in the prime-source reduction at this tolerance. It does not improve the geometric base in Wakid's theorem for a different correlation. The inverse-largest-coordinate cancellation, disjoint-image Cauchy estimate, corrected elementary frequency bounds and unimodal lattice sum are the steps allowing the sharper stated cutoff without a numerical constant in (1). The audit flags are disposed of in §4, not by relying on a numerical check of the incorrect bound.

The revised [standard-library Python check](../scripts/chatgpt_central_compact_cutoff.py) bounds the constants by rational arithmetic, checks 43,747 integral shapes and tests the exact divisor identity by rational exponentiation on squarefree rows at five values of p. For p=233 the window at N=702 is empty, illustrating why the conclusion is asymptotic. At p=1000003 there were 1,248 primes, 2,571 semiprimes, 1,687 triples, 459 quadruples and 29 quintuples among the squarefree rows. These are unweighted counts. They do not certify (8) or the analytic inputs. Lean and Lake were unavailable.

## Next action

Seek a joint upper estimate for the signed two- and four-factor integrals on the retained simplex, preserving their opposite signs. For the higher even lengths the calculation gives separate explicit budgets via (5). Independently audit the still load-bearing first-difference (4),(5) as requested in PR #147. Do not infer uniform signed control from this absolute tail estimate. A reduction that uses a signed benchmark as an absolute upper bound would need new justification.

## Cycle audit, 28 December 2026

Read the current issue #1 (88 comments), the new scientific audits #140–148, especially PR #147 (audit of #138 at 55e501f), and the prior #138 head 51fbbf92168605ac194a580e3f83e08e087f56b0. PR #3 is unchanged. The latter head passed GitHub's Build & verify, run 52335232241; this is not a certification of the new analysis. The two erroneous intermediate inequalities flagged by #147 have explicit rational counterexamples and are replaced here. The revised manuscript is kept in the existing primo-radius PR as directed by the PI; its other programmes have not been independently re-audited in this cycle. The Wakid simplex normalization (half of his profile), Sedunova's maximal Bombieri–Vinogradov statement (Theorem 1.1, maximum over endpoint and reduced residue) and the Mertens formulas were checked against their linked sources. The first-difference analytic inputs remain the first independent proof-audit requirement. No effectivity or RH is assumed.

API engine: latest scheduled run 52242977483 still failed at the 900 s timeout; prior reported guard USD 2.380952, actual billing unknown, no accessible report artifact. No paid API requests or workflow reruns made. No change to main.
