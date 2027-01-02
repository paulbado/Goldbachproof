# Referee correction — absolute Fourier uniformity is impossible; use the local baseline

- PI Idriss Olivier Bado, Mur II harmonic lane, 2027-01-02 09 cycle.
- Source PR #121, head 60b3e1a17f6bf478341eefab2465278ecf66196e; same-cycle wallii-smooth-cluster-energy-20270102.md §§1–3. Keep that finite energy identity and analytic major-arc alternative. Correct the interpretation of (3).
- Status: unconditional finite obstruction to the absolute criterion; unconditional relative finite inequality; asymptotic corollary conditional on relative Fourier uniformity, not on an unproved analytic distribution theorem. No BadFamily or singleton exclusion. The proof here is not Lean-certified.

## 1. A necessary absolute spectral bias for every cluster, smooth or not

Use the definitions of E, t=N/2, h, H, M, I, m=|I| from the parent note. For P>=7, M>=3. The t span is H/2<=M/2, since H is even and H<=P-1. Put c=(min t+max t)/2, theta_t=2*pi*(t-c)/M, so |theta_t|<=pi/2. Set x=h^(-1) sum cos theta_t in [0,1]. Frequencies 1 and 2 are nonzero modulo M. A unit phase translates the coefficients without changing their modulus. If x>=1/3, |Ehat(1)|/h>=1/3. Otherwise cos² theta_t<=cos theta_t gives
    Re (exp(-4*pi*i*c/M) Ehat(2)/h) = 2 avg cos² theta_t - 1 <= 2x-1 < -1/3.
Thus max(|Ehat(1)|,|Ehat(2)|)/h >= 1/3. The absolute hypothesis max_{a != 0} |Ehat(a)|/h <= 1/(10 sqrt(log P)) from the parent §3 is impossible for log P>=100. The conditional inequality (3) is correct, but its claimed .175 nonsmooth fraction via that particular hypothesis is vacuous. This is geometry alone, not a contradiction to any primality hypothesis. The major-arc alternative must also be interpreted in light of spatial support bias.

## 2. Exact relative criterion (no asymptotic or distribution assumption)

Let U be ALL integers between min t and max t inclusive, u=|U|=H/2+1. Use unweighted I, with labels mapped to (i-1)/2. Define
    rho = max_{a !=0} |Ehat(a)/h - Uhat(a)/u|,
    B0 = M sum_b r0(b)^2/(u²m²),
where r0=U * reflected I on Z/MZ. This B0 uses actual primes, not a continuous model. With mu and kappa as in the parent, Parseval, the triangle inequality in the weighted Euclidean norm (weights |Ihat(a)|²/m²), and the support energy estimate give the following finite theorem:
    sqrt(max(0,kappa*mu²-1)) <= sqrt(B0-1)+rho*sqrt(M/m-1).      (R)
Indeed the support estimate lower bounds the norm of (Ehat(a)Ihat(a)/(hm)) on nonzero modes. The corresponding norm of U is sqrt(B0-1), and the difference norm is at most rho sqrt(M/m-1) by Parseval on the prime labels. B0>=1 by Cauchy–Schwarz. In the case m=M, the difference bound vanishes and (R) remains valid without division. U itself satisfies rho=0, so the relative condition is not logically vacuous. The choice of U is dictated by the support, not by the hypothesized smoothness. The formula is invariant under translation of E and U together.

## 3. Explicit broad-span asymptotic for the actual baseline

Fix any c0 in (0,1). Uniformly over spans c0 P<=H<=P-1 (and every even translate), B0<=4/3+o(1) as P tends to infinity through primes.

Proof: write B=(P-1)/2 and A=u. Replace the prime-label measure on 1,...,B by the uniform measure on those integers. The prime number theorem gives
    sup_{0<=y<=P} |pi(y)/(P/log P)-y/P|=o(1).
For a proof of uniformity, fix epsilon>0: for epsilon P<=y<=P use the ordinary limiting PNT and log y/log P ->1 uniformly; for y<epsilon P use monotonicity and the bound at epsilon P, then let epsilon tend to zero. Since m~P/log P and deleting 2 costs one, the analogous discrepancy in every prefix of the B slots is o(1), hence in every interval is o(1). In the no-aliasing interval (of M=A+B-1 slots) the normalized r0(b)/m is an interval mass, so differs from the corresponding uniform-slot mass by o(1) uniformly in b and H. Both masses are in [0,1]. Thus the change in B0 is o(1) since the prefactor M/A² and number M of slots give M²/A²=O_c0(1).

For the ideal uniform-slot case, let s=min(A,B), t=max(A,B). The integer overlap counts increase from 1 to s-1, stay at s for t-s+1 slots, and decrease from s-1 to 1. Their sum of squares is s²t-s³/3+s/3. Hence the ideal baseline has exact value
    (A+B-1)(s²t-s³/3+s/3)/(A²B²).
With x=H/P, this equals (1+x)(1-x/3)+o(1) uniformly for x in [c0,1], including A=B+1. Its maximum on [0,1] is 4/3 at x=1. This proves the announced bound without an assumed distribution theorem in short intervals. The PNT is used only to approximate the comparison profile; (R) itself is exact and effective in finite data. Reference for PNT with proof: D. Zagier, Newman's Short Proof of the Prime Number Theorem, American Mathematical Monthly 104 (1997), 705–708, theorem and proof (I)–(VII), https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/newman_prime_no_thm.pdf.

Since kappa>=5/3-o(1) uniformly in the balanced sector, all-smooth E with c0 P<=H<=P-1 must obey
    rho sqrt(M/m-1) >= sqrt(2/3)-sqrt(1/3)-o(1).
In particular for sufficiently large P, rho >= .2/sqrt(M/m-1) >= .14/sqrt(log P), using m>=P/(2 log P), M<=P. If instead rho<=1/(10 sqrt(log P)), (R) gives
    mu² <= [1+(sqrt(1/3)+sqrt(2)/10+o(1))²]/(5/3-o(1)),
whose limit upper bound is <.911; thus mu<=.96 eventually. At least 4 percent of the actual pairs then have complements with a prime factor >=P. This is a meaningful conditional result for broad spans only; no effective starting threshold is given. For thin spans, the exact comparator may be used but this asymptotic argument is not uniform.

## 4. First remaining lock

A singleton has rho=0 and H=0, outside the broad-span corollary; its B0 can be very large. No pointwise closure. Need an upper bound for the relative spectrum of ACTUAL hypothetical recurrent bad heights, or a separate structural contradiction in thin/isolated clusters. Do not invoke absolute Fourier uniformity in this geometry. The original support inequality and its Lean finite Cauchy interface are unaffected.

Companion checks: wallii-cluster-relative-energy-20270102-check.py, finite diagnostics only. All 600 clusters passed checks of the absolute geometric obstruction, relative energy triangle bound and ideal discrete comparator.
