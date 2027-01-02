# Mur II — widened terminal domain, sector-adapted sieve level and integrated mass correction

- **PI / lane:** Idriss Olivier Bado / ChatGPT sieve–distribution specialist.
- **Date:** 2027-01-02, 13 UTC cycle.
- **Source commit:** PR #121 `778bec841c8a00008e13bce86cd096621d59171b`; main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Status:** new uniform asymptotic PAPER estimates and necessary conditions on hypothetical actual BadFamily. No claim of existence, contradiction, finite starting threshold or Goldbach closure. The analytic inputs and their proof transfers remain paper, not kernel-certified. All new rational constants have exact certificates. No paid API calls; no workflow or main changes.
- **Dependencies:** branch source `wallii-unweighted-reciprocal-terminal-20270102.md` §§2–6 (cycle 11, prime-supported reciprocal sieve via Type I/II stationary CRT); `wallii-integrated-terminal-core-20270102.md` §§1–2 (cycle 12, internal center count and normalized wedge); `wallii-adaptive-reciprocal-wedges-20270102.md` §§2–4 (pointwise low-prime-power budget and small-residual upper, same prior scope). Core peeling, distinct witnesses and reciprocal budget reused only as proved finite lemmas. Neither H++, F, EH, Hughes, nor any random prime model is invoked.
- **Novelty:** widen fixed terminal range from δ≤.015 to δ≤.1 AND increase sieve exponent σ in each of two fixed K subintervals; integrate the provable cap, rather than setting all single-high marks to 1; rational density and residual gains over cycle 12. No failed generic sparsity target reopened. First remaining lock: genuine pointwise incompatibility with near-total all-row smoothness, not a bound on isolated cohorts.

## 1. Precise terminal theorem

As usual P→∞ through odd primes, N even, K=log_P N ∈[5/3,42/25], L=log P, I={odd prime i≤P}, m=|I|~P/L. Put K*=10003/6000=5/3+.0005. Use these parameters in the two fixed subintervals, assigning K=K* to either one.

| K-range | σ | h | u | θ |
|---|---:|---:|---:|---:|
| [5/3,K*] | .1189 | .119 | .239 | .797 |
| [K*,42/25] | .117 | .1171 | .236 | .731 |

For every FIXED A≥0 and δ∈[0,.1] set T=P^(1−δ)/L^A and H_T=# actual incidences (i,q), i∈I, q prime T<q<P, dividing N−i. No BadFamily premise. Uniformly in even N across the respective closed subinterval,

    H_T/m ≤ (2/σ)(−log(1−δ))+o(1)             (δ>0),
    H_T/m ≤ (2A/σ+o(1)) log L/L              (δ=0,A>0).          (1)

As before A=δ=0 is trivial. This improves even the polylog terminal coefficient 2/.116. The conclusion may exceed 1 at the widest thresholds; we use only a thin fixed layercake subrange for the density estimate. The earlier σ=.116 parameters already extend to δ=.1, with R power .0038; the adapted levels above improve on that intermediate result.

## 2. Full exponent and hypothesis audit for widening and changing σ

Retain n1=N−P−1, n2=N−3. Enlarge incidences to all pairs (b,q) with q prime T<q≤P and n1<bq≤n2. At squarefree d≤P^σ and q>T>d, one class b≡N q^{-1} (mod d) occurs. This includes residues with gcd(N,d)>1, since q,d are coprime, not N,d. For r representative in [0,d), the count is exactly floor((n2/q−r)/d)−floor((n1/q−r)/d). Thus A_d=V/d+R_d with V=(P−2)Σ_{T<q≤P}1/q. This is a one-dimensional Selberg density g(d)=1/d, even at p=2. No singular factor depending on N.

For H=floor(P^h), Erdős–Turán for the two fractional-part multisets bounds individually the sum of floor errors after subtracting the common half mean:
    |R_d| ≪ P/H + Σ_{k≤H} (|S_1(d,k)|+|S_2(d,k)|)/k,
    S_j(d,k)=Σ_{T<q≤P} e(k n_j/(dq)−kN q^{-1}/d).
It suffices that Σ_{d≤P^σ,squarefree}3^ω(d)|R_d|=o(P/L^C) for every fixed C. All forthcoming estimates are for arbitrary clipped subintervals on dyads x<q≤2x with x≥T/2, n=n_j∼N uniformly, F=kn/(dx). Replace prime sums by Λ weights and remove prime powers at O(P^(1/2)L²), partial summation losing only log. The Vaughan split with U=V_0=x^u is obtained from μ*log=Λ, log=1*Λ, as in cycle11; first two pieces give Type I m≤x^(2u), third Type II dyads M≳√x, x^u≲B≲√x, MB∼x. Here u<1/4 and the required t>U holds even at x≥P^.9/(2L^A). Coefficient logarithmic and divisor factors are absorbed as P^ε for every fixed ε>0 after dyadic splitting.

For clarity rederive the relevant bounds. Write W(t)=1_{(t,d)=1}e(−kN t^{-1}/d) (W=1 at d=1), the real reciprocal phase kn/(dt). Type I Fourier on squarefree d has ℓ¹ norm≤√d by Parseval; per m the phase with added linear frequency has second derivative ∼F/(x/m)^2, so van der Corput yields
    S_I ≪ P^ε √d [x^(2u)√F+x/√F].
For Type II Cauchy in the M variable then vector differencing in B gives x²/R diagonal and shifted correlations, where R≤cB. For shift 1≤ell≤R, the reciprocal phase difference has second derivative ∼F'/M², F'=F ell/B. Nonunit n or n+ell vanishes. Otherwise periodic correlation in m is indicator of units times inverse character with inverse coefficient ≡±kN ell (n(n+ell))^{-1}. Put d1=d/(d,kN), d2=d1/(d1,ell), d0=d/d2; squarefreeness means the d0/d2 split is CRT-coprime. The d0 block is a unit indicator with ℓ¹ normalized Fourier norm≤2^ω(d0); each d2 coefficient has |c_f|≤2^ω(d2)/√d2 by prime Weil (nonzero inverse argument, zero direct frequency evaluates exactly −1/p).

For fixed d0 frequency, the d2 frequencies form a lattice of spacing 1/d2 modulo 1. Assuming 1≪F'≤CM, derivative range has length O(F'/M). At most O(d2 F'/M+1) frequencies approach within 1/d2 of an integer, their v.d.C. sums ≪M/√F'. For remaining shifts the monotone derivative avoids Z with distance j/d2, and only O(1) per shell (the nearest approach is an endpoint of a derivative interval, with O(1) integer wraps). Kuzmin–Landau yields O(d2/j); summing j gives
    m-correlation ≪ P^ε[√(d2 F')+M/√(d2 F')+√d2 log(2d2)].
Take R∼min(B,x/(F d1^θ)), with fixed small constants. The gcd sum bound
    Σ_{ell≤R} √((d1,ell)/ell) ≤2 τ(d1)√R
follows by expanding over divisors of (d1,ell) and summing j^{-1/2}. Vector differencing then gives
    |S_II|² ≪ P^ε x²[1/R+√(d1 F R/B)/M+(d1 F R/B)^(-1/2)+√d/M].
No independence or joint prime distribution is imported. The hypotheses on F', R are checked next, rather than inherited at the old parameters.

For K∈[a,b] and δ≤1/10:
    F/B ≳ P^(a−σ−3/2)
    x/(F d1^θ) ≥ c_A x²/(k N) ≳ P^(2(1−.1)−b−h)/L^(2A).
The first exponent is 1433/30000 for lower range and 301/6000 for upper range (using a=K*). The second is 83/6000 and 29/10000. In particular both legs of minimum defining R grow by powers, not just logarithms. Choosing R small fixed multiple of min ensures F'≤CM because R≤x/F, MB∼x. Lower bound F'≥F/B→∞. Clipped dyadic intervals and shifted product cuts preserve single-interval m support for the derivative tests. Boundary cases with Fd1^θ comparable to M are handled by constants so that neither formula loses a power.

If Fd1^θ≥M, substitute R∼x/(Fd1^θ), take square roots: contributions ≪P^ε times
    √(kN) d^((θ−1)/2) + x^(7/8)d^((1−θ)/4) + x^(3/4)d^(1/4).
If Fd1^θ<M, substitute R∼B:
    x^(1−u/2)+x^(7/8)d^((1−θ)/4)+x^(5/4)d^(1/4)(kN)^(-1/4)+x^(3/4)d^(1/4).
Uniform log factors cost P^ε. The first Type I term includes x^(2u−1/2), so uses x≥T/2; all remaining positive x-powers safely use x≤P. Sum over d,k with 3^ω(d)/k (k^(1/2) gives H^(1/2), negative k powers convergent), summing d powers (all >−1) gives exact exponents:

| Sum term | Exponent expression | Lower K range | Upper K range |
|---|---|---:|---:|
| ET truncation | 1+σ−h | .9999 | .9999 |
| Type I first | σ+(b+h)/2+.9(2u−1/2) | .992183333... | .99035 |
| Type I second | 2σ+3/2−a/2 | .904466666... | .900666666... |
| Type II case1 diagonal | (b+h)/2+σ(1+θ)/2 | .99991498333... | .9998135 |
| Type II corr first | 7/8+σ(5−θ)/4 | .999934175 | .99986825 |
| Type II case2 diag | 1−u/2+σ | .9994 | .999 |
| Type II corr second | 5/4−a/4+5σ/4 | .981958333... | .979583333... |
| Type II final | 3/4+5σ/4 | .898625 | .89625 |
| prime powers | 1/2+σ | .6189 | .617 |

The displayed upper-range table can use a=5/3 (weaker than K*), as in the right column; all bounds strict (checker uses actual a=K* yielding slightly smaller entries two and seven). Choose total P^ε loss (including fixed A logs, dyads, τ,3^ω) <P^.00003 eventually. Max exponents .999934175 and .9999 then leave positive uniform powers. These rational numbers are not a numerical threshold for P: constants from derivative tests etc. remain asymptotic.

Select z=P^(σ/2). Because 2(1−.1)=1.8>42/25 and fixed A, T²>N for large P; no row may have two terminal bases. In particular discarding true prime i≤z costs at most z. For squarefree d,e≤z, [d,e]≤P^σ, |λ_d|≤1 for optimal weights with g(d)=1/d (derive by Möbius inversion/diagonalization, §5 of cycle11). The total remainder sum uses 3^ω([d,e]), already checked above. The main denominator G(z)=Σ_{ℓ≤z}μ²(ℓ)/φ(ℓ)=log z+O(1), by convolving 1/n with the local polynomial (1+X/(p−1))(1−X/p), whose nonconstant coefficients are ±1/[p(p−1)] and whose total logarithmic moment converges. No large sieve over target N is used in the pointwise conclusion. Thus H_T ≤ (V/G(z))+o(P/L²)+z, and in fact errors arbitrary logarithmic saving except V/G expansion. PNT partial summation as in cycle11 gives Σ_{T<q≤P}1/q=−log(1−δ)+o(1) or (A+o(1))log L/L (δ=0,A>0) by integrating θ(t)=t+o(t) uniformly for t≥T. Consequently (1). This is a wider-domain pointwise prime-supported terminal cap, not an arbitrary modulus/residue equidistribution theorem.

### Bibliographic scope checked again

| Primary source and precise location | Hypothesis and application | Missing |
|---|---|---|
| Graham–Kolesnik, *Van der Corput's Method of Exponential Sums*, Cambridge, Thm 2.1–2.2 pp.7–8, [excerpt](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf) | monotone derivative separated from integers; C² phase with two-sided comparable second derivative. Reopened page images; shift intersections as above, no smoothness assumed of W | no high-level reflected-prime asymptotic |
| Montgomery–Vaughan, *Multiplicative Number Theory I*, Thm16.3 p.558 [chapter](https://public.websites.umich.edu/hlm/math775/ch16.pdf) | finite arc discrepancy, H positive integer, no arbitrary regularity; apply to the actual fractional-parts multisets | no uniform pointwise estimate at large composite d without Type I/II |
| Harcos, self-contained proof of Weil Kloosterman bound Thm1 p.1 [notes](https://users.renyi.hu/~gharcos/weil.pdf) | prime p>2 and both nonzero args; zero frequency at p|d2 computed −1, p=2 trivial, p|d0 unit indicator. Original Weil 1948 inaccessible previously; proof source reopened | no square-root bound on degenerate squarefree part |
| Vaughan, BV theorem pp.1–3 [PDF](https://personal.science.psu.edu/rcv4/Bombieri.pdf); Montgomery–Vaughan, BT Thm2 (1.10) p.121 [PDF](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) | separate low-power mass and residual paper inputs, exact framework as pinned previously | no joint owner anomaly exclusion |
| PNT and reciprocal Mertens; fixed compact exponent ranges | partial summation including logarithmic-scale window | no explicit P0 |

No H++ or higher-BV level is required. No new claim about the mobile-target Hughes conjectural transfer.

## 3. Stronger necessary center density via integrated cap

Assume actual BadFamily(P,N): every N−i has all prime factors strictly below P and is composite. Keep near-total internal core C from source (delete first powers >U=P/L^5 by (1), δ=0; higher powers >U by count of powers and interval spacing; peel surviving power classes of size ≤R=floor(L)). Uniformly |C|=(1−o(1))m, each dividing prime power≤U, and each has ≥R OTHER owners inside C. Put Q=sqrt(P/2), H={i∈C: N−i has≥2 distinct primes >Q}, let h_C=|H|. All such high prime factors have exponent exactly 1 in C since U<P/2. For i∈S=C\H define a_i=log q/L if there is one high factor q, 0 if none. Its low-prime-power log mass is ≥(K−1+min(D,1−a_i)−o(1))L, where D=.042 on lower K range and D=.041 on upper. The earlier uniform total low-power mass ≤(.5+o(1))mL (ordinary BV/BT, previous repeated-power tail) still holds; no use of H++.

For any FIXED positive integer J, δ_j=Dj/J, exactly
    min(D,1−a_i) ≥ D − (D/J) Σ_{j=1}^J 1_{a_i>1−δ_j}.
Threshold strictness handles equality. For each j the indicator sum over i∈S≤H_{P^(1−δ_j)}, and applying (1) at A=0 and summing the J uniform errors yields
    (.5+o_J(1))m ≥ (K−1+D)|S| − (2/σ)(D/J)m Σ_j[-log(1−δ_j)].
The right Riemann sum decreases to integral as mesh→0 along dyadic refinements (monotone f). More precisely it is at most integral+D f(D)/J for every J. For any ε>0 choose J fixed so this difference <ε times a fixed scale, THEN choose P sufficiently large uniformly in N for that J. This ordering is essential; no moving grid assertion is made. With |S|=(1−o(1))m−h_C, both fixed bands admit the uniform asymptotic consequence
    h_C/m ≥ A_{D,σ}(K)−o(1),
    A_{D,σ}(K)=1−[1/2+(2/σ) J_D^+]/(K−1+D),
    J_D^+ = Σ_{k=1}^4 D^(k+1)/(k(k+1)) + D^6/[30(1−D)].   (2)

Here ∫₀ᴰ −log(1−s) ds=D+(1−D)log(1−D)=Σ_{k≥1} D^(k+1)/(k(k+1))≤J_D^+, by geometric majorization of terms k≥5. This rational upper deliberately sacrifices less than 10^(-10) in A. For each fixed band A increases in K, so global minimal value is at lower endpoint 5/3:
    A_(.042,.1189)(5/3) = 10337974958617121/37838215812500000
                          = .2732151803838999...
    A_(.041,.117)(K*) = 651670520267506241/2383752735000000000
                          = .2733800828832636...
Thus h_C/m>.27321 eventually (27.321%); old cycle12 certified .263592307−o(1). Both bounds concern actual single hypothetical bad height, and every selected center has internal robustness. No inference from mean over N.

For a chosen distinct high pair q_i<r_i in each i∈H define n_q=internal owner multiplicity including center; x_i=q_i(n_q−1)L/P, y_i=r_i(n_r−1)L/P. Exact reciprocal budget (previous certified finite algebra) holds as each q appears in chosen pairs no more than n_q times:
    Σ_i(1/x_i+1/y_i) ≤ (P/L)(1+1/R) Σ_(Q<q<P)1/q
                    = (log 2+o(1))m.
Using xy (1/x+1/y)^2≥4 and twice Cauchy yields Σ_i x_i y_i≥4h_C³/(sum reciprocal)^2. The normalized weight is therefore >.16976m eventually, since log2<.6932 by finite Taylor polynomial e^.6932>2, and
    4*(10337974958617121/37838215812500000)^3/(.6932)^2
        = .1697685975965507...
This improves .152454790907. Each ordered wedge corresponds to choosing other owners of q,r; these two sets are disjoint, because otherwise their common label j≠i satisfies 2qr | j−i, impossible since 2qr>P−3. No generic weight contradiction: previously rank-constrained smooth internally robust constructions can exceed .17 on average (see independent cycle12 transfer notes), and the proposed lower is necessary only in actual near-total cores. Even if the previous specific ordinary-weight lower were weaker than this one, we have not proved an upper bound. Do not reinstate unconditioned wedge-sparsity closure.

## 4. Stronger residual localization uniform over both bands

Reuse only the already audited pointwise small-residual estimate, not an averaged replacement:
    E_beta(P,N)/m ≤ B_beta(K)+o(1),
    B_beta(K)=8∫_0^beta ∫_1/2^((K−t)/2) da dt/[a(1−t−a)^2].
Here E_beta counts full original labels carrying SOME pair of distinct q,r∈(Q,P) with qr|(N−i), cofactor ≤P^beta. The prior two-root short-interval sieve and singular-factor harmonic cancellation apply for β<4/25, in particular both β here. Thus C contains ≥[A_{D,σ}(K)−B_beta(K)−o(1)]m centers with all such pairs residual >P^beta. On each fixed K band A is concave (A''<0), B convex because f_t'(a)>0 on a≥1/2, t≤β and a<1−t. Therefore A−B attains its minimum at endpoints. At K* check both parameter sets.

Use exact 128-bin upper quadrature from cycle12. Step Δ=β/128, c_j=1−(j+1)Δ, b_j=(K−jΔ)/2, a=1/2. Each bin's inner integral≤
    G_j=c_j^{-2}log[b_j(c_j−a)/(a(c_j−b_j))]
           + c_j^{-1}[1/(c_j−b_j)−1/(c_j−a)].
For ratio r>1 use z=(r−1)/(r+1) and geometric tail bound log r≤2Σ_{k=0}^{15} z^(2k+1)/(2k+1)+2z^33/[33(1−z²)]. Round G_j upward at 10^(-12) rational scale and multiply summed values by 8Δ. Checker produces these strict margins at all FOUR endpoint-band combinations:

| β | K=5/3, lower | K*, lower | K*, upper | K=42/25, upper |
|---|---:|---:|---:|---:|
| .00595 | .00303032527 | .00301745119 | .00266993196 | .00161018850 |
| .00598 | .00165173712 | .00163616014 | .00128864091 | .00015686892 |

Each entry is printed decimal of exact rational margin (not used as a rounded lower rational in proof). For β=.00595 take h_beta≥.0016m, and β=.00598 take h_beta≥.00015m, eventually by uniform o(1) and strict exact inequalities. Selected pair product qr < N/P^β, and all centers and both witnesses inside C. Applying reciprocal budget to fewer centers gives, as in source,
    W_int,.00595 ≥ 3·10^(−8) m P^(2.00595)/(N L²),
    W_int,.00598 ≥ 2·10^(−11) m P^(2.00598)/(N L²).
Constants strictly smaller than 4(.0016)^3/(.6932)^2 and 4(.00015)^3/(.6932)^2. Previous residual max .0058. No claim of globally disjoint wedges or effectivity, no actual BF construction. First gap still genuinely pointwise upper/complement incompatibility under near-total C; the enlarged terminal cap does not resolve Ω or permit using average transfer at an individual rare height.

## 5. Validation and files

Exact companion Python checker verifies all parameter, derivative, exponent and rational inequality certificates, all eight endpoint residual margins and weight constants; tests finite layercake identities with thresholds, adjacent points and 8,000 random rational marks (9,550 in-domain checks), including the quantifier-safe finite grid approximation. No local executable Lean environment. Earlier existing CI verified the reusable finite layercake/reciprocal budget lemmas, not the present analytic estimates; do not claim new formal certification. No conjectural analytic result is introduced as a Lean axiom. Numerical tests cannot prove asymptotics. All inputs come from prior pinned branch and checked source theorems above; next audit should target uniform joint residue-overload versus genuine full smoothness rather than only larger isolated witness counts.
