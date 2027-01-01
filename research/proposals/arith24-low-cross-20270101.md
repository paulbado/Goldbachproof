# Mur II — narrow saturation forces a two-sided low-low pair deficit beyond the BV frontier

- Author/lane: ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado, 1 Jan 2027 00 UTC.
- Sources: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head d52584b0a934a4044c893325d4201b456b86e304; sprint a27c68268f24ae959efed7bce04871e67c5a2a8f; issue #1 through 8264629442, latest Claude #172/#173. Mathematical parent 58821bd7447dd4485e1631a2b5163cb5086c272e, `sieve-factorable-joint-deficits-20261231.md`. Previous arith23 joint marked cohorts are separate; no grid repetition assumption.
- Status: **new conditional necessary constraints on actual low-low pairs**, with unconditional short local mean and variance. Does not establish F, individual-height lower, Mur II, Ω, or Goldbach.
- Dependencies: exactly the inherited narrow saturation setup, including factorable high profile F (conditional; reference proof still requires external audit), high endpoint control, switched cofactor upper measure on w<.5 and its six nonnegative defects. No new Xi triple cap required. Classical ordinary BV with maximal reduced residues and partial summation (Vaughan, [The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), Theorem 1 and (1)–(4)); BT, weighted Mertens and PNT. For mean only, Guth–Maynard [arXiv:2405.20552v2](https://arxiv.org/html/2405.20552v2), Corollary 1.4, proof §13.2, ordinary almost-all short prime intervals (NOT a short-AP theorem); source and exponents reopened this cycle. For variance, Montgomery–Vaughan, [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Mathematika 20 (1973), 119–134, Theorem 1 (1.4), dual additive LS. All uses below match these statements. No paid API/rerun, no main edit.

## 1. The exact target

For P prime tending to infinity, N even, K=log_P N, m=π(P)−1, take uniform empirical expectation over the m genuine labels ell odd prime ≤P. Put n=N−ell, j=# distinct high primes q in (sqrt(P),P] dividing n, s=sum of their log_P q, w=log_P(n / product of these distinct high primes). Define L0(n)=sum_{p≤sqrt(P), p|n} log_P p over distinct primes, and the NEW statistic

    X(N)=E sum_{p<r≤sqrt(P), pr>sqrt(P), p,r|n} (log_P p)(log_P r).

This concerns moduli sqrt(P)<pr≤P, much smaller than most high-product pair targets. No label weights, prime-square multiplicities, or model independence. If the sequence saturates E s≥K−.5−o(1) with limsup b≤.31, b=Pr(j≥2), and the inherited assumptions hold, then

    liminf X(N) > .04750,      limsup X(N) < .04911.            (A)

For comparison the ordinary uniform local mean is .0625+o(1) in **every even-height interval of length H≥P^(2/15+ε)**, fixed ε>0, within the fixed K-band (small ε suffices; longer intervals may be partitioned). Thus at least 21.4% of the ordinary weighted low-low pair mass must be missing at any narrowly saturating height. This identifies a deterministic lower bound X≥.04911 (with a strict margin) sufficient to exclude this narrow branch, conditional on the inherited assumptions. It is independent of the old high-singleton grid upper targets. Separately, there are at most O(H/sqrt(P)+P) heights in each interval of length H at which |X−1/16|>.013, uniformly at large P, by an unconditional Fourier variance estimate below. This does not exclude individual exceptional heights.

## 2. Low-pair square identity and boundary control (unconditional)

The weighted Mertens formula says Σ_{p≤P^a} (log p)/(p−1)=(a+o(1)) log P for any fixed a>0; dividing by log P gives convergence to Lebesgue measure on [0,.5]. The weighted diagonal analog Σ (log_P p)^2/(p−1)→∫_0^.5 t dt=1/8 follows by partial summation. Remove labels dividing N, O(log N) of them; every row has total distinct-prime log ≤K, so all bounded weighted statistics change by o(1). For all reduced residues use ordinary maximal-residue BV on moduli ≤P^(.5−η) for each fixed η>0. Weighted coefficients are at most 1, and each squarefree modulus pr, p<r, has one presentation. The exceptional primes dividing N have omitted log-weighted reciprocal mass o(1): below (log P)^2 use Mertens, above it use Σ_{p|N} log p≤log N. For p=r the reciprocal product diagonal Σ(log_P p)^2/(p−1)^2 is o(1). Prime-counting odd labels instead of all primes changes only the one discarded label, bounded per row.

For discarded endpoint strip .5−η<log_P p≤.5, or .5−η<log_P(pr)≤.5, BT yields ≤(2/(.5+o(1))) times reciprocal main coefficient, uniformly at every N after removal of N-dividing labels. In the pair strip the corresponding mass is O(η) by weighted Mertens product measure, in the single strip likewise. Then let η→0 after the limit. Hence E L0=.5+o, E Σ_{p≤sqrt(P),p|n} (log_P p)^2=1/8+o, and

    E Σ_{p<r≤sqrt(P), pr≤sqrt(P), p,r|n} t_p t_r
        = 1/2 * area{t,u≥0,t+u≤.5}+o = 1/16+o.

It follows exactly by expansion of L0² that

    E L0² = .25+2X+o.                                         (1)

The half-factor is for unordered pairs. No BV claim at the sqrt(P) endpoint or on the complement modulus pr>sqrt(P).

## 3. Use the SAME six-defect budget, now in the second moment

Under the narrow saturation assumption, inherited 58821bd gives limiting K∈[K0,K1]=[5/3,1.6687], b∈(.308,.31], fixed u=.072,z=.92, h=.5 and a cofactor upper measure ν(dw)=2 dw/(h−w) for multi rows on [0,u]. Let μ be their actual limiting cofactor measure. High profile F gives all-row high incidence τ≤Γ_K(t)dt on [z,1], Γ_K=12/[t(6−K−3t)], including no terminal atom. Let τ_s be its singleton incidence, τ_m=τ−τ_s. The six inherited defects are

    D_w = ∫_[0,u](u−w)d(ν−μ),       D_tail = E[1_{j≥2}(w−u)_+],
    D_H = ∫_[z,1](t−z)dτ_m,        D_cap = ∫_[z,1](t−z)d(Γ_K dt−τ),
    D_low = E[1_{j=1}(z−s)_+],     D_zero = z Pr(j=0).

All are nonnegative and sum ≤Δ=Δ_F(K,b) strictly below .001333. Recall

    M = 2u−2(h−u)log(h/(h−u)),
    G = ∫_z^1 (t−z)Γ_K(t)dt,
    Δ = z(1−b)+(K−u)b+M+G−(K−h).

The inherited ∂_bΔ=K−u−z and ∂_KΔ≤−.665 apply on the parameter rectangle with b≤.31; Δ evaluated algebraically outside the feasible (nonnegative) subset is still the same smooth function.

Actual L0≤w rowwise; s+w=K+o uniformly. By saturation and (unconditional) E L0=.5+o we have 0≤E(w−L0)≤o(1). Since 0≤L0≤w≤K, E w²−E L0²=o(1). Thus the new statistic is tied directly to the second moment of the residual size, unlike the old weighted first-moment and marked windows.

Define

    I_m = ∫_0^u (u²−w²) 2dw/(h−w),
    I_s = ∫_z^1 (t−z)(2K−z−t) Γ_K(t) dt,
    B = (1−b)(K−z)² + b u² − I_m − I_s.

For multi rows, adding and subtracting the reference measure gives E[1_multi w²]=b u²−I_m plus nonnegative terms ∫(u²−w²)d(ν−μ) and E[1_multi(w²−u²)_+]. The first is ≤2u D_w; the second ≤(K−1+u)D_tail since j≥2 implies s≥1, w≤K−1. In the limit this is exact; finite endpoint shifts vanish. For singletons, since w=K−t with t the singleton high exponent, expanding the square around z gives

    E[1_single w²]+E[1_zero w²]
      = (1−b)(K−z)²−I_s
        + ∫_[z,1](t−z)(2K−z−t)d(Γ_Kdt−τ_s)
        + E[1_single,t<z (z−t)(2K−z−t)]
        + z(2K−z)Pr(j=0).

All corrections are nonnegative. The first integral is bounded by (2K−2z)(D_cap+D_H); the second by (2K−z−.5) D_low; the last is (2K−z)D_zero. All six coefficients are ≤2K−z, so there is no double spending. Therefore

    B(K,b) ≤ E w² ≤ U(K,b):=B(K,b)+(2K−z)Δ_F(K,b).            (2)

For minimization, ∂_b B=u²−(K−z)²<0. The derivative I_s is positive and bounded by [2+(2K1−2z)/(3−K1)] G < .091, since the denominator t(6−K−3t) decreases with t on [.92,1] (its derivative 6−K−6t<0), hence Γ_K≤12/(3−K1), G≤[12/(3−K1)] (1−z)^2/2. Thus ∂_K B≥2(K0−z)(1−.31)−.091>0. For the upper bound ∂_b U=u²−(K−z)²+(2K−z)(K−u−z)>0 by direct endpoint bounds on the rectangle. Also ∂_K U≤2(K1−z)(1−.308)+2*.001333−.665(2K0−z)<0 there; Δ≤.001333 on the rectangle, since Δ decreases in K and increases in b. Thus BOTH extrema take K0,b=.31, not different worst endpoints.

With A=6−K, J=(z²−2Kz)/A, R=2K−A/3+3J the primitives are

    I_m = u²+2hu+2(u²−h²)log(h/(h−u)),
    I_s = 12[(1−z)/3+J log(1/z)+(R/3)log((A−3z)/(A−3))].

The exact rational atanh enclosures in companion code give B(K0,.31)>.3450026 and U(K0,.31)<.348218, more precisely B≈.3450026717266, U≈.3482175494673. By (1),(2), .04750<X<.04911 holds with strictly positive margins in the limiting sense. Assumptions are uniform under passage to compact subsequences; measures exist on the bounded support and the six reference inequalities are inherited on every limit point. No claim that finite P satisfies the limiting decimals.

## 4. Uniform ordinary local mean — direct reversal of prime labels

Let f(n)=Σ_{p<r≤sqrt(P), pr>sqrt(P), p,r|n} t_p t_r with n odd. It is nonnegative and bounded by (log_P n)^2/2 uniformly in the K-band. Begin with integer height interval (Y,Y+H], P^(2/15+ε)≤H≤P^.9, even N. Every pair crossing the BV frontier has odd modulus pr, since n odd. Reverse summation:

    Σ_{even N in I} m X(N)
        = Σ_{odd n∈[Y−P,Y+H]} f(n) · # {odd prime ell≤P : Y−n<ell≤Y+H−n}.

Write x=Y−n. The endpoints x≤P/(log P)^2 and x≥P−H consist of O(P/(log P)^2+H) integers within the displayed n range. Using crude count H+1 and bounded f, their contribution after division by m times the number of even heights (H/2+O(1)) is O(1/log P+H log P/P)=o(1).

In the interior x∈[P/(log P)^2,P−H], partition into O(log log P) dyadic intervals of starting point size M. GM Cor 1.4 states that for fixed positive ε' and lengths M^(2/15+ε')≤H≤M^.99, all but O(M exp(−c(log M)^(1/4))) integer x∈[M,2M] have π(x+H)−π(x)=H/log x+O(H exp(−c(log M)^(1/4))). These hypotheses hold with ε' smaller than ε; x≈P up to logarithmic factors, so log x/log P→1 uniformly. The total exceptional count is O(P exp(−c'(log P)^(1/4))) by geometric sum (or absorb log log P), and crude H times bounded f gives o(mH). Hence the normalized mean is

    (2/P) Σ_{odd n∈[Y−P,Y]} f(n)+o(1).

Uniformly in the starting point Y, CRT counts odd n divisible by pr in an interval of length P as P/(2pr)+O(1). Total normalized rounding error O(π(sqrt(P))²/P)=O(1/log² P), since weights≤1/4. The limiting reciprocal main term equals 1/2*area{0≤t,u≤.5,t+u>.5}=1/16. Larger H can be partitioned into integer subintervals with lengths in the proven range (e.g. between L*=ceil(P^(2/15+ε')) and 2L*, for some ε'<min(ε,.1)), so mean holds uniformly as claimed. For real endpoints shift to integer endpoints, O(1) heights negligible. This is unbiased ordinary averaging, independent of F and not an AP statement.

## 5. Independent unconditional sparse exception bound from Fourier

A second, longer-window statement gives a quantitative exceptional count without GM. Let S(α)=m^{-1}Σ_{ell odd prime≤P} e(−ell α). For distinct odd primes p,r, d=pr, expand CRT:

    1_{d|n} = 1/d +(1/r)(1_{p|n}−1/p)+(1/p)(1_{r|n}−1/r)
                    +(1/d)Σ_{a mod d,(a,d)=1} e(a n/d).

After applying the prime-label average and weights, write X=C_P+E_P(N)+Z_P(N), where C_P=Σ_{eligible odd p<r} t_p t_r/(pr)→1/16. Prime-denominator part E_P=Σ_p B_p (m^{-1}# {ell:ell≡N mod p}−1/p), B_p=Σ_{r≠p,eligible} t_p t_r/r≪t_p, by weighted Mertens. Its sup_N absolute tends to zero: BV on p≤P^(.5−η); BT on remaining endpoint strip; the reduced-residue main 1/(p−1) differs from 1/p by an aggregate O(1/log P), since Σ log p/[p(p−1)] converges. Primes dividing N are harmless as in §2, both their actual counts and omitted reciprocal main. Then η↓0. Thus E_P=o(1) uniformly. No assertion of effective cutoff.

For each dyad D≤d<2D, D from sqrt(P) to P, the primitive coefficients of Z are (t_p t_r/d)S(a/d). Parseval gives Σ_{a mod d}|S(a/d)|²=(d/m²) Σ_{ell1,ell2}1_{ell1≡ell2 mod d}≤(P+d)/m≪log P by the trivial maximal occupancy 1+P/d. Further

    Σ_{p,r : D≤pr<2D} (t_p t_r/(pr))² ≪ 1/(D log P).

Indeed use denominator D² and log weights / (log P)^4; for each p, sum log² r on [D/p,2D/p] is ≪(D/p)log(2D/p) by Chebyshev, and Σ_{p≤sqrt P} log² p/p≪(log P)². Here D/p≥1 and log(2D/p)≪log P. Distinct unordered prime pairs give distinct d. Thus total primitive coefficient energy in dyad ≪1/D. Reduced fractions are distinct mod 1 with spacing ≥1/(4D²), so the **dual additive** MV large sieve on H consecutive integer heights yields ||Z_D||_2²≪(H+D²)/D, also bounding the even subset. Minkowski across dyads now costs no log since the sums of sqrt(H/D) and sqrt(D) over geometric dyads are respectively O(sqrt(H/sqrt(P))) and O(sqrt(P)). Therefore

    Σ_{even N∈I}|Z_P(N)|² ≪ H/sqrt(P)+P.

This holds for any height start and H≥1. Since |C_P−1/16|+|E_P|=o(1) uniformly, for any fixed δ>0 the number of even heights with |X−1/16|>δ is O_δ(H/sqrt(P)+P). In particular δ=.013 separates the narrow saturation cap .04911 from .0625 by a fixed margin .00039. Along all narrowly saturating sequences, eventual exceptions occur in this deterministic exceptional set. On a dyadic block H≈P^(5/3) this displayed estimate gives O(P^(7/6)) exceptions (corrected 1 Jan 01 UTC; the stronger later truncated primal+dual estimate is separate); on every window H≫P they have vanishing density. Neither this statement nor §4 shows the exceptional set is empty.

## 6. Verification / first unsupported estimate

Companion exact rational checker `arith24-low-cross-20270101.py` checks primitive formulas and derivative inequalities with rational atanh enclosures, plus rowwise square expansions on synthetic rational rows, actual finite low-pair decompositions, CRT reversal and Fourier denominator decomposition using exact Ramanujan sums. Executed exact checker: lower and upper cross enclosures .04750133586331068 and .049108774733721564; derivative I_s upper .0901306889912397; 10,509 rational synthetic square checks, 25,311 actual finite prime-label rows, 5 actual reversal checks and 5,280 exact CRT/Ramanujan identities, all passed. Finite scans do not prove saturation or F. Lean/lake unavailable. The new target has smaller moduli than the high-pair deficit cuts but still crosses the classical BV frontier. Need a genuine pointwise lower bound >.04911 for weighted low-low pairs in sqrt(P)<pr≤P (or a saturation-specific contradiction using additional information on these pairs). Uniform ordinary height means, sparse exceptions, and repeating the earlier grids are insufficient. No claim of global cost improvement, no Goldbach conclusion.
