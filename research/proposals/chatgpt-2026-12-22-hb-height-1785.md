# Wall II: reduce the complementary height cutoff from 47 to 17.85

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / complementary bands / deterministic height ceiling
- **Status:** proposed pointwise theorem in the complementary band, with written derivation from published estimates; independent analytic audit requested. Does not close Wall II or Lemma Omega.
- **Assumptions:** D. R. Heath-Brown, *A New k-th Derivative Estimate for Exponential Sums via Vinogradov's Mean Value*, Proc. Steklov Inst. Math. 296 (2017), 88–103, Theorem 1 (arXiv:1601.04493, p.3 of the PDF, read directly at https://arxiv.org/pdf/1601.04493); elementary van der Corput shift inequality; Vaughan identity and coefficient estimates in docs/hypothesis-T.md §§3–5; Vaaler 1985; Selberg upper sieve (Halberstam–Richert Th.3.2); effective PNT, Mertens, Montgomery–Vaughan Brun–Titchmarsh; Akbary–Hambrook arXiv:1309.2730v2 Cor.1.4 (1.3) for the effective low-modulus mass. For the extension above K=47 ONLY, use the complementary cutoff in PR #58 (including its §7 / reconstructed CC Th.15.1, still subject to its analytic dependencies).
- **Dependencies:** PR #58, especially its exact pre-slack sieve denominator and repetition/LCM account, and the audit PR #62. The new interval [17.85,47] does NOT use Lemma S/MRSTT, F, EH, H++, or the preliminary height theorem. The last scheduled API run 51148832790 succeeded (job 157963598824, two calls, artifact 17587256208); usage was not in the downloaded job log and the ZIP content remains inaccessible here. PR #69 corrected head CI 51172378415 passed. No paid API calls/reruns.

## Statement

Let P be an odd prime, N an even integer, L=log P and K=log N/L. For sufficiently large P, uniformly in **17.85 <= K <= 47**, there is no BadFamily(P,N), i.e. there cannot be prime rows ell<=P whose every complement N-ell has all prime factors <P. (Here the rows are all odd primes <=P, as in the repository.)

Combined with the preceding PR #58's cutoff for K>=47, this gives the proposed deterministic height bound

    N < P^(357/20) = P^17.85.

This extension is conditional on the prior high-height dependencies above 47. The new compact band itself has no conjectural distribution input. The threshold P0 is not computed; the derivative estimates are asymptotic at fixed finite derivative orders. No proof of the critical band K=5/3 or Goldbach is claimed.

Define the phase-saving exponent piecewise (either adjoining choice may be used at the breakpoints):

    gamma(K) = 139/625000 = .0002224     if 357/20 <= K <= 719/40 (=17.975)
             = 209/1000000 = .000209     if 719/40 <= K <= 73/4 (=18.25)
             = (249/1000)/(2K(2K-1))    if 73/4 <= K <= 47.

We establish, with uniform little-o in the indicated band,

    log B / P <= U(K)+o(1),
    U(K) = 1/2 + 2 log(1/(4 gamma(K))) + 3 log 3,             (1)

for B=product_(ell) (N-ell)/lcm_(ell)(N-ell). For an actual BadFamily, log B/P=K+o(1). Exact rational exponential-series checks give U(K)<K-.003 throughout the three bands.

## Proof or derivation

### 1. A much stronger bounded-height reciprocal integer estimate

For Z>=2, |A|/Z=F=Z^alpha, alpha>=1/2, and a real shift 0<=s<1, the reciprocal phase f(z)=A/(z+s) satisfies

    |f^(k)(z)| = k! |A|/(z+s)^(k+1) ~_k Z^(alpha-k)

on [Z,2Z], with constant sign and ratio <=3^(k+1). Select k=3 for alpha<2 and k=floor(alpha)+2 otherwise. For k>=4, lambda ~ Z^(-d), 1<d<=2. Heath-Brown Theorem 1 bounds a sum of length T by

    T^(1+eps) [lambda^(1/(k(k-1))) + T^(-1/(k(k-1)))
                           + T^(-2/(k(k-1))) lambda^(-2/(k^2(k-1)))].

The sign is handled by conjugation. On any subinterval J of [Z,2Z], translate its left endpoint to zero (or use a real translation if needed); T<=Z+O(1). After multiplying out, EACH power of T is positive, so one may upper bound T by 2Z even for very short intervals. There is no assumed extension of the phase outside its derivative interval; endpoint terms cost O(1).

For k>=4 the savings in Z of the three terms are d/[k(k-1)], 1/[k(k-1)], and 2(k-d)/[k^2(k-1)]. All are at least 1/[k(k-1)], since d<=2<=k/2. If k=3 and 1/2<=alpha<2, d=3-alpha lies in (1,2.5], and the third saving is alpha/9>=1/18; the first and second are >=1/6. Thus

    sum_(z in J) e(A/(z+s)) <<_{k,eps} Z^(1+eps - min(1/18,1/[k(k-1)])).

For bounded alpha all k are bounded; the implied constants can be maximized over this finite set. This changes the tiny MRSTT constant in PR #58 by several orders of magnitude. Take eps=10^(-9) henceforth. Working with the actual F, not |A|, is important.

### 2. Twisted prime reciprocal sums: short-shift Type II

Take X=2Q in [P^.999,P], I subset (X/2,X], d<=X^.01, any Dirichlet character modulo d, and

    X^2/64 <= |Y| <= P^(K+.001).                            (2)

We claim, uniformly in X,Y,d,chi,I and K in the stated compact band,

    |sum_(n in I) Lambda(n) chi(n) e(Y/n)| << X log^5(2X) P^(-gamma(K)).  (3)

The constants in (3) do not depend on P or K. Use the Vaughan decomposition of hypothesis-T §§3–5 with U=V=floor X^(1/6). We give the altered Type I/II estimates; coefficient norms and dyadic decomposition are unchanged.

Type I: split the inner b-variable into its residue classes mod d. For a<=X^(1/3), the variable z has scale Z=X/(2ad)>=P^.65 for sufficiently large P, shift s=rho/d, coefficient A=Y/(ad). The normalized F=2|Y|/X, and F>=Z^.5 as in hypothesis-T §4. Since constants 2 are <=P^.0001 eventually,

    alpha <= (K-.9979)/.65.

The sum over the d residues cancels the 1/d in Z, exactly as in §4 of the source. For each a,rho the bound of section 1 applies; partial summation for log b costs O(log X). The at-most-one stray endpoint per residue contributes O(X^(1/3+.01) log² X). This proves the Type I bound once the uniform derivative orders below are checked.

Type II: use the same dyadic boxes as hypothesis-T §5, with larger variable m of scale M and shorter variable v of scale T (T is not log P):
    X/8 < M T < X, M>=T, M>=sqrt(X/8), T>=X^(1/6)/4,
    sum |a_m|² << M log³(2X), sum |b_v|² << T log³(2X).
Cauchy in m gives the norm of a times the sum over all m of the squared v-sum. But instead of expanding all pairs (as in PR #58), first apply the finite van der Corput inequality with R=floor(P^.001). It follows by extending the v sequence by zero and applying Cauchy to the sum of its R translates. For each m put z_v=b_v e(Y/(mv)) 1_(mv in I) with T<=v<2T, zero otherwise. Then
    |sum z_v|² <= (ceil(T)+R+1)/R
          * sum_(|h|<R) (1-|h|/R) sum_v z_(v+h) conjugate(z_v).
This expression is real and nonnegative; sum over m BEFORE bounding correlations by absolute values. As R<<T, the prefactor is O(T/R). For h=0, the summed correlation is O(M sum |b_v|²). For 1<=|h|<R, the inner m correlation has phase A/m with A=Y(1/(v+h)-1/v), on the intersection of [M,2M) with both product intervals, hence a single interval. The characters have disappeared from the m-sum, just as in the source Cauchy argument. Both v and v+h are in [T,2T). By (2) and the source lower-bound argument, |A|/M>=M^.5 for P large. Crucially the upper bound now is

    F = |A|/M <= |Y| R/(M T²) <= 64 |Y| R M/X².            (4)

The second inequality uses MT>X/8. Put x=log X/log P>=.999 and mu=log M/log P>=.4994 for sufficiently large P. Since 64<=P^.0001 eventually, (4) yields

    alpha <= 1+(K+.0021-2x)/mu <= 1+(K-1.9959)/.4994.     (5)

The numerator is positive on the whole band. This is the gain from short-shift differencing: the worst exponent is essentially 2K-3, not 2K-2 (and not 2K for the unnormalized phase).

From (5) and the Type I bound, the selected derivative order satisfies
    k<=34 on [17.85,17.975] (alpha<33),
    k<=35 on [17.975,18.25] (alpha<34),
    k<=2K on [18.25,47] (alpha+2<=2K).
The case k=3 has comparable or better estimated savings (>=1/18). Define D_K=34*33, 35*34, or 2K(2K-1), according to these three ranges; no integer assumption on K. Uniformly all nonzero h correlations are therefore O(M P^(-.4994/D_K+eps)), since M>=P^.4994 and M<=P for large P. Sum over v, with sum |b_(v+h) b_v|<=sum |b_v|² by Cauchy and zero extension, then over h. Combining the outer Cauchy and the diagonal gives
    |S_box|² << X² log^6(2X) (R^(-1)+P^(-.4994/D_K+eps)).
Taking square roots and summing O(log² X) boxes proves the Type II part of (3): .001/2>.0002224 and .2497/D_K-eps/2>gamma(K) in each band. For Type I the stronger .65/D_K-eps>gamma(K) likewise holds. These strict comparisons are verified exactly. The sign of Y is arbitrary. No estimate for growing K follows from this finite-order argument alone.

### 3. Plug into the pre-slack sieve denominator, with all phase hypotheses checked

For dyads X=2Q in [P^.999,P], define u=log(P/Q)/L. Set Dz^3=(P/Q)P^gamma L^(-10), and H=ceil(Dz² L^4). For large P, 0<=u<=.001+log 2/L, gamma<=.0002224, so Dz²<P^.00082, H<=P^.001, Dz²<X^.01 and Dz²<Q. All endpoints in the source Vaaler expansion have |Y|=|h|(N-3)/(2d) or |h|(N-P)/(2d) with 1<=|h|<=H and odd squarefree d<Dz². Thus |Y|<=P^(K+.001) and |Y|>=P^K/(4Dz²)>X²/64. The phase theorem (3) applies uniformly. The parameter R for Type II is independent of H, and both are harmless powers, not identified with each other.

Exactly as in hypothesis-T §§7–8 and PR #58 §2, the odd b-cofactor multiset for q in (Q,2Q] has local density 1/d, since d<q, even when d|N. Fourier coefficients on the reduced residue group have L1 norm <=sqrt d; Vaaler plus integer endpoint correction and removal of higher prime powers yields
    |r_d| << Q/H + sqrt d (2+log H)(Q L^5 P^(-gamma)+sqrt Q L) + K L.
The fixed bound K<=47 suffices in every endpoint term. Summing with tau_3(d) over d<Dz² gives respectively O(Q/L²), O(P/L²), o(P/L²), o(P/L²) because Dz³<=2P^(.0012224) (apart from log factors) and H>=Dz² L^4. The small prime rows ell<Dz cost O(Dz K L)=o(P/L²). Selberg's numerator is (P-3)/2 sum_(Q<q<=2Q) log q/q and G(Dz)>=(log Dz-1)/2, hence, with the coefficient BEFORE the slack in source (8.1),

    S_Q/P = sum log q n_N(q)/P
       <= 3 log 2/[L(u+gamma(K))] + O(log L/L²).             (6)

Uniformity follows since gamma(K)>=.249/(94*93)>0. This uses actual pointwise prime sums, not an exceptional-set estimate, and no use of the prior MRSTT bound is made.

### 4. Repetition budget and LCM

For a BadFamily all prime factors of the row LCM are <P. Apply (6) to the ceil(log_2 L) top dyads to bound the incidence log mass for q>P/L by O(P log L/L), implying at most O(P log L/L²) present primes there. Below P/L there are O(P/L²) primes. Each LCM prime power has logarithm <=47L. Consequently log lcm/P=O(log L/L), and the row-product log/P=K+o(1) by PNT and N>>P, giving log B/P=K+o(1). The latter identity is used only for actual BadFamily.

For any N in the band, log B=sum_(q,b>=1) log q (n_N(q^b)-1)_+. Terms are zero for 2q^b>P-3 (by parity of the prime rows) and for q|N. The previous PR #58 §§4–5 proved higher-power repetition o(P) by Brun–Titchmarsh and convergence of sum log q/(q-1)²; its effective small-prime bound is <=(.5+o(1))P for q<=sqrt(P)/L^10 by Akbary–Hambrook (least prime factor cutoff L^10). These estimates do not use a reciprocal phase input; the omitted small-prime and transition pieces cost o(P). For completeness, the higher-power bound uses BT on q^b<=sqrt P with logarithmic denominator >=L/2 and the convergent tail on sqrt P<q^b<=P/2 with denominator >=log 2; q|N gives no repetition. The effective BV variant with x=P, Q=sqrt(P)/L^10, least prime factor >L^10 gives summed absolute error o(P/L), so weighting by log q costs o(P); smaller q and the transition near sqrt(P) contribute O(P log L/L) by BT.

Choose J=ceil(2 gamma L/log 2) and Q*=P/2^J. All top dyads qualify for (6), because 2 gamma<.00045. BT over sqrt(P)/L^10<q<=Q* gives at most (2 log(1/(4 gamma))+o(1))P, by partial summation of the effective weighted Mertens estimate (same integral as #58). The top dyads give at most
    3 sum_(j=1)^J (log 2/L)/(gamma+j log 2/L)
       <= 3 log(1+J log 2/(L gamma)) = 3 log 3 + o(1).
The error in (6) sums to o(1). This is (1). Repetition stops at P/2, so counting even the top dyad only overestimates the budget.

### 5. Strict margins

At the three lower endpoints the values of U are respectively approximately 17.845314..., 17.969601..., 18.137543... . For the first two intervals U is constant and K increases. For the last interval U'(K)=4/(2K)+4/(2K-1)<1 when K>=73/4. The exact checker uses the inequality e^(K-.003-.5)>27/(4 gamma)^2, certified by rational positive exponential terms, not floating logarithms. Uniformity on the compact closed band permits an effective-in-principle asymptotic threshold once analytic constants are fixed. No assertion of a practical numerical P0.

## First unsupported estimate / gaps

The short-shift weighted Type II and bounded-order HB insertion require independent mathematical review. The proof checks all derivative and sieve-height hypotheses and gives an explicit strictly positive budget margin; the source use of Vaaler/Selberg and AH is retained. Combining with K>=47 still depends on PR #58's analytic high-height derivation and initial reconstructed CC Th.15.1 (or W). This is not a proof of those source inputs. No local Lean executable; only elementary numerical inequalities are proposed for kernel CI. No new estimate for K<17.85, in particular the critical band near 5/3 and deterministic exceptional heights, is asserted.

## Quantitative gain (or quantified obstruction)

Pointwise exclusion of the complementary band [17.85,47], from 47 to 17.85 (conditional on retained source high-height cutoff for the global conclusion). At K~18 the new prime reciprocal saving is about .00022 vs the older ~10^(-9), enough to lower the logarithmic repetition budget beneath K. The improvement uses both modern derivative estimate and SHORT shifts in the Type II square, not an extrapolation of a refuted small-factor model or averaging over N.

## Next action

Independent audit of the phase and weighted shift proof, and then optimize analogous Type I/II factorable levels at smaller K. The last substantial deterministic lock remains the region below 17.85; no inference from model agreement or finite computations to Goldbach. No main edit, no paid rerun.

Finite validation: the companion Python checker passed 7,223 exact scalar/derivative inequalities and 4,300 exact integer-complex shift inequality/expansion tests with truncated intervals. Lean source `Goldbach/WilliamsonHBHeight.lean` certifies only elementary rational phase margins and positive Taylor polynomials, not the analytic theorems; no local Lean executable was available at submission, so ordinary CI is requested.
