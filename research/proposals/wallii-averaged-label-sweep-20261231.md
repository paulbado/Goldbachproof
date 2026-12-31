# Mur II — averaged label sweep eliminates the terminal-band cap in local variance

- **Author/lane:** ChatGPT harmonic / polymath specialist, PI Idriss Olivier Bado; 31 December 2026, 19 UTC.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, sprint head at read d4b623b7c8edbeaacf474c533542b0cccb97ab25, #121 head 185e49e42e934fd1b166250ec820a0c9cc2f3062. Extends 1103ee6ce51a9fad6d8f32819698e40639830111 (polylog conductor AP transfer), 77ad19fb6a0159711fd4b30f9a4e8a290b2ec254 (17 UTC polynomial-short variance), e0605386642948cfa760ad3ed247dac1d4bafa0c (16 UTC AP thickening). Issue #1 last visible Claude #170/#171 do not yet cover these.
- **Status:** new quantitative proof proposal with explicit new incidence estimate. No top band cap needed; low-band cap (D) remains inherited for full-J consequences. The GM-character extension 1103ee6 remains a proof proposal pending independent referee, not an assertion published by GM. An alternate weaker-scale result uses the classical 12/5 AP input instead. No individual-height bound, effectivity or Goldbach claim.
- **Primary-source matrix:** GM, New large value estimates for Dirichlet polynomials, https://arxiv.org/html/2405.20552v2 Thm 1.1 and §13.1 (13.1)–(13.2), and Cor.1.3 with proof §13.2; Montgomery, Zeros of L-functions (Invent. Math. 1969), translated scan https://www.mathnet.ru/eng/mat564 p.133 Thm 1 (4)–(5); Topaçoğulları, https://link.springer.com/article/10.1007/s00209-020-02610-9 Thm1.1 equation (1.8) [all rechecked in primary text in this cycle]. MRSTT I, https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/higher-uniformity-of-arithmetic-functions-in-short-intervals-i-all-intervals/6DF08E2A3EFABB2DD0DA6CDA38649B18 Cor.1.3(ii), (1.10) with degree one, all intervals length between X^(5/8+epsilon) and X^(1-epsilon); exact theorem checked. AP input from 1103ee6 or e060 §2, standard PNT with VK error, Fourier Parseval. No Hughes moving-reflection or purported Langlands theorem imported.
- No paid API calls, reruns, main or workflow modification.

## 1. Claim

Use the notation of 1103ee6/77ad: P→∞ through odd primes, L=log P, m=pi(P)-1, K(N)=log_P N in [5/3,Kmax] with Kmax<=1.68. Define u=log_P q, t=log_P r, s0=597/400, delta=1/3000, u0=9/16, and the actual field of pairs

    S_tau(P,N)={q<r prime: u>u0, tau<t<=1, s0<u+t<=K(N)-delta}.
    M_tau(P,N)=sum_{S_tau} 1/(qr).
    J_tau^Lambda(P,N)=P^(-1) sum_{ell<=P}Lambda(ell) 1_{N-ell odd}
                       sum_{S_tau}1_{qr | N-ell}.

Let H=ceil(P^rho), with fixed 5/8<rho<1, tau>u0, 2u0>Kmax-tau. Let zeta be the exponent from the almost-all short AP theorem: zeta=2/15 for 1103ee6, or zeta=1/6 for classical MV 12/5 and e060. Assume the strict inequality

    rho-Kmax+(1-zeta)tau > 0.                    (L)

No restriction t<rho is imposed. Then for every fixed C>0, uniformly on every eligible integer interval I of length <=2H,

    sum_{N even in I} |J_tau^Lambda(P,N)-M_tau(P,N)|² << H L^(-C).     (V)

Hence the actual normalized odd-prime-label version J_tau (replace P^(-1)Lambda weights by 1/m) tends to M_tau in mean square, uniformly on every eligible interval of length >=H. Only the full-J conclusion below uses (D).

## 2. New averaged denominator sampling lemma

The older field discrepancy (77ad §1) forced an exceptional-set count separately for each local start U and gave a bad-denominator bound with factor 1+R/Y, where R=P^t, Y is a subinterval of length at most H. This is insufficient when t>rho, even with arbitrary fixed log savings. We seek an AVERAGED field discrepancy over label blocks instead, and then discard a small fraction of label blocks. The density input concerns exceptional STARTS of prime-short-AP intervals, so this is a genuine geometric change in quantifiers.

Freeze the S_tau polygon at the extremal K values of I (length <=2H), obtaining a^±(n)=sum_{(q,r) in S_tau^±} 1_{qr|n}, supported on odd n in the full relevant height neighborhood [X-P-O(H),X+O(H)], where X=min I. The true frozen fields are 0/1 because s0+u0>Kmax and three distinct primes from two overlapping pairs would exceed the height. The frozen reciprocal masses M^± differ by O(L^-A) for each fixed A, by strong PNT on a sufficiently fine log mesh and K^+-K^-=O(H/(X L)). Work with either frozen field a and its constant mass M.

Take a consecutive grid of full label blocks V_i=(x_i,x_i+H], x_i=x_0+iH, after omitting [1,P/L^D] for a fixed large D (and at most H terminal labels); number B0 asymptotic P/H. For each i the field needed for N∈I and ell∈V_i is on W_i=[X-x_i-H,X+2H-x_i] (enlargement harmless). For arbitrary fixed B,G we shall show

    (1/B0) sum_i E_i << H L^-G,
    E_i=max_{d even, d<=L^B; c odd mod d} sup_{W subset W_i interval}
          |sum_{n∈W,n=c mod d}a(n) - |W| M/d|.                  (Aavg)

Lengths here are integer cardinalities; replacing endpoint conventions incurs O(1). The result does not assert pointwise A for every i.

**Grid within W_i.** Fix E0>G+3, Y=floor(H L^-E0) and use full cells (U_{i,j},U_{i,j}+Y], U_{i,j}=X-x_i-H-1+jY, j=0,...,ceil((3H+3)/Y)-1. At most O(L^E0) j, identical across i; cells cover W_i and can extend outside by <=Y. For any W inside W_i the two partial cells cost O(Y), since a<=1 and M=O(1). Thus it suffices to sum absolute cell discrepancies, then take the maximum over d,c by sum over <=O(L^(2B+1)) pairs. It is crucial that Y is FIXED for all i,j; there is no union of polynomially many AP lengths.

**Angular mesh and bands.** Use the same angular rectangles (mesh Delta=L^-E1) and complete multiplicative r bands (R,(1+eta)R], eta=L^-E2 with E2>2E1+G+2B+E0+10, as in 77ad/e060. Inner/outer rectangles bracket the frozen polygon; their reference harmonic difference is O(L^-E1) by strong PNT. Incomplete end bands similarly have harmonic mass O(L^E1 eta/L)+O(L^-A) for arbitrary fixed A. Treat upper and lower unions of disjoint half-open rectangles; on diagonal boundary a pair q=r or reverse order may enter an outer rectangle, but all denominator and harmonic arguments still apply to such rectangle, and the true field remains bounded by one. One chooses E1>G+2B+E0+5. There are O(L^(2E1+E2+1)) rectangle/band combinations.

Fix one such band and one j. Put D*=X/R, h*=Y/D*. For each i write U=U_{i,j}; then |U-X|=O(P) and U/X=1+o(eta). Denominators D'=qv (v a positive integer) giving possible hits r with D'r in the cell and r in the band must lie in the outer interval

    U/((1+eta)R) <= D' <= (U+Y)/R.

For the inner interval (U+Y)/((1+eta)R)<=D'<=U/R the whole r interval lies in the band. In either case D'/D*=1+O(eta). Consequently Y/D'=h*(1+O(eta)); for large P it is between (1-3eta)h* and (1+3eta)h*. Strict (L), with arbitrary fixed log losses and small fixed margin, ensures h*>=R^(zeta+epsilon') and h*<=R^.99; the latter follows Y<=2H and rho<Kmin. Use fixed comparison lengths h_+=ceil((1+8eta) h*) and h_-=floor((1-8eta) h*) (independent of i,j,D'), within this admissible power band after reducing epsilon'. For every modulus d<=L^B the inherited almost-all AP theorem says simultaneous prime-weight approximation h±/phi(d)+O(h± L^-F) in all unit residues, apart from exceptional integer starts in [R/2,3R] of cardinality O(R L^-F), at each of the two fixed h±. Their union is A_bad, of same order, F as large a fixed constant as needed. The use of log P vs log R costs only a fixed constant/log-exponent adjustment because t>=tau-o(1).

For an outer denominator, the upper comparison interval can start at any integer x in [U/D'-2eta h*,U/D'] (round endpoints); it then contains the possible r interval. For an inner denominator the lower comparison interval starting in [U/D',U/D'+2eta h*] lies inside it. If the respective neighborhood has no good start, that failing pair (i,D') gives >=c eta h* distinct bad starts x. All rounding errors absorbed since eta h* grows by a power. Each such x satisfies

    |D' x - U_{i,j}| <= 4 eta Y,        x in [R/2,3R].        (inc)

The NEW point: for fixed x and j, possible integers D' satisfy D'x in interval length O(P) because U_{i,j} ranges over a segment of length <=P. Thus at most C(1+P/R) integers D'. Here C is absolute, independently of N, cardinality of primes, or d. For fixed D' the U grid spacing is exactly H, so (inc) holds for O(1+eta Y/H)=O(1) indices i. Hence each exception x participates in only O(1+P/R) neighborhoods, giving

    # bad (i,D') << (1+P/R) |A_bad|/(eta h*)
                   << P L^(E2-F)/h*.                     (NEW)

The old per-i factor R/Y disappears by summing across the long label sweep. No use of distribution of qv, only a multiplicity bound for all integers D'. Uniqueness of q in D' follows q>=P^(u0-Delta) and D'<= P^(Kmax-tau+Delta+o(1)) while 2u0>Kmax-tau. For this rectangle a fixed denominator D' admits at most one q; it may admit none. Per bad pair the actual contribution, ignoring the residue constraint, is O(h*) integers r, and its comparison main term is also O(h*), even summed over unit residues b, so the total across i is O(P L^(E2-F)). Compared to B0 Y~P L^-E0 this costs a log power L^E0, not a power of P. This is the new estimate for the terminal t>rho regime.

## 3. Complete the averaged discrepancy

For a good inner/outer denominator, apply the lower/upper AP comparison in each unit b=r mod d. Since r~R and log r=log R+O(eta), the count is bracketed by

    (1+O(eta)+O(L^(B-F))) Y/(qv phi(d) log R).

Both q,r exceed d, are units. For a given odd residue c mod d the cofactor must satisfy v=c (qb)^(-1) mod d, whether or not c is a unit. Summing v harmonically in that residue between the inner/outer endpoints gives log(V2/V1)/d+O(1/V1); v>=P^(delta/2) by product ceiling and fine mesh, uniformly in n-cell location. Thus rounding errors remain power-saving after fixed polylog factors. There are phi(d) choices b, canceling phi(d). Bad pairs are restored at the NEW trivial cost just shown, valid before imposing any residue. This bounds the difference of the actual integer count in each cell and the corresponding harmonic main Y/d times sum_(q,r)1/(qr) after summing absolute errors over i.

More explicitly, the reference main per band is (Y/d) sum_q1/q · log(1+eta)/log R, using inner/outer cofactor interval log-width log(1+eta)+O(Y/U), where Y/U is a fixed power small compared to eta. Relative O(eta) and O(L^(B-F)) errors are summable against the O(1) total harmonic mass. Strong PNT replaces log(1+eta)/log R by the band's harmonic prime mass with error O(eta²/L²)+O(L^-A) for arbitrary A; after all bands the eta² error is O(L^(-E2+E1-1)) times Y and harmless. A detailed bound for bad-pair additive error summed across d,c,j, rectangles/bands is

    O(P L^(E2-F + 2B+1 + E0 + 2E1+E2+1)).

Choose F>G+2E2+2E1+E0+2B+10, and enlarge E1,E2 as above for boundary mass and relative errors. Strong PNT log exponent and AP F may be fixed afterwards. This proves (Aavg), using partial cell cost O(Y) even in the maximum (does not need multiplying by the number of d,c). No requirement of a common exceptional set across all cells or bands, only the same fixed A_bad for i at fixed R,d,h±, which is precisely what the theorem supplies.

## 4. Local Fourier gluing

Choose arbitrary exponent A>0. By (Aavg), taking G>2A+10, at most O(B0 L^-A) blocks fail E_i<=H L^-A; for an arbitrary higher discrepancy exponent A0 choose G>A+A0+10. Discard these blocks, not any target N. Their total normalized convolution against bounded a is O(L^(1-A)) pointwise using only Lambda<=L, and their constant reference mass costs O(L^-A). This avoids trying to square a large discrepancy on exceptional blocks.

For remaining blocks all cumulative subintervals of W_i and every odd c mod d have discrepancy <=H L^-A0, with A0 arbitrarily large fixed. Apply exactly the local Fourier argument of 77ad §§2–3; details:
- k_i=Lambda 1_{V_i}/H, k0_i=2·1_{V_i odd}/H. MRSTT I Cor.1.3(ii) ensures minor-arc sup of |k_i^hat|<<L^-E outside q<=L^B, |alpha-a/q|<=L^B/H for B depending on E. This holds ALL V_i because their starts >=P/L^D and 5/8<rho<1. k0_i has same minor-arc bound.
- q=1,2 arcs: GM Cor.1.3 proof §13.2 in von Mangoldt version gives short PNT on cumulative subintervals with error O(H L^-A0) (short <H L^(-A0-2) treated trivially, long subdivided if above X^.99; rho<1). Apply Abel summation, remove even prime powers. Hence sup |(k_i-k0_i)^hat|<<L^-E on q=1,2 arcs.
- Other major arcs: with d=2q, sum over odd residues the constant main M/d against e(an/q); exact cancellation for reduced q≠1,2. By good-block bound and Abel summation, the localized field a_i=a 1_{W_i} satisfies |a_i^hat(alpha)|<<H L^(2B+1-A0). Major arc measure O(L^(3B)/H). |(k_i-k0_i)^hat|<<1 by short PNT. Parseval gives l² squared << H L^(7B+2-2A0)+H L^-2E; choose A0>E+4B+10. On N∈I even, k0_i*a_i=M+O(L^-A0+1/H) by d=2. Thus row error squared summed on I is <<H L^-2E.
- Jensen glues using weights H/P of total<=1. The discarded prefix, <=H terminal labels, and exceptional blocks cost O(L^(1-D)+HL/P+L^(1-A)), pointwise uniformly. Choose D,A>C+10. Sandwich the moving field between the two nonnegative frozen convolutions and use M^+-M^-=O(L^-C). This proves (V).

All parameters B,E1,E2,E0,F etc are fixed exponents first, then P→∞. The result is a uniform local mean square over target intervals but never claims all label blocks satisfy AP field discrepancy. Passing from Lambda to actual prime labels has pointwise o(1) as in 77ad: remove label prefix, prime powers, use log ell/L=1+O(log L/L) on remaining primes and mL/P→1. Partition intervals longer than H into blocks of lengths [H,2H] and divide by actual even cardinality.

## 5. Quantitative full-J consequence and numerical certificate

Take tau=.8135 for every Kmax row below. Inherit only the low-t pointwise cap (D)=20000/1599 on t<=tau, as in 77ad and 1103ee6; this dependence is not certified anew. The top band tau<t<=1 is now genuine concentrated field with no cap. Thus density-one full J<.149 whenever

    (D) int_(s0/2)^tau f(t)dt + int_tau^1 f(t)dt < .149,

where f(t)=log(min(t,Kmax-delta-t)/max(u0,s0-t))/t on [s0/2,1], and ratios piecewise monotone as in 77ad. The companion rational checker uses 4000 panels in each monotone segment, exact 8-term atanh-log upper expansion tail and rounds upward to 10^-15. All envelope upper bounds <.1485; at Kmax=1.68 the exact rational outward bound is below .147688 (printed approximation .14768707518899526). Exact strict inequalities (L) and uniqueness checked with rational safety margin eps=mesh=10^-6 in exponents.

| Kmax | rho, AP zeta=2/15 (1103) | rho, AP zeta=1/6 (classical) |
| --- | ---: | ---: |
| 5/3+.0001 | .9623 | .9890 |
| 5/3+.001  | .9632 | .9899 |
| 1.67 | .9655 | .9923 |
| 1.675 | .9705 | .9973 |
| 1.6775 | .9730 | .9999 |
| 1.68 | .9755 | not supplied |

This improves all six 1103 rows (previous Kmax=1.68 rho=.9867). The secondary classical column does not claim Kmax=1.68; it avoids the new GM-character transfer but still inherits the classical AP theorem and cap (D). The actual prime-label result has only o(1) mean-square error, not weight-normalized log rates. The finite checker also enumerates exact incidence neighborhoods for synthetic integer grids with R>H (so old R/Y factor large), verifies multiplicity bound and sums for arbitrary clustered bad starts. These are diagnostics of arithmetic, not prime-distribution evidence. Lean/lake absent.

## 6. Audit of previous cycle and remaining lock

- 1103ee6: primary Montgomery p.133 confirms exact powers 3(1-sigma)/(2-sigma) for 1/2<=sigma<=4/5 and 2(1-sigma)/sigma for 4/5<=sigma<=1, pure log^13. GM Theorem 1.1 truly arbitrary complex |b_n|<=1, and §13.1 inequalities (13.1),(13.2) use sigma<.9 with power-choice upper endpoint >1, so extension of their algebra through 7/8 works. Topaçoğulları Thm1.1 (1.8) indeed uniform primitive character, T>=1, so the polynomial-coefficient interpolation at T=2,...,6 is licensed. Type-II mollifier cost 1/100 fits margin 1/26 in exponent; no obvious arithmetic mismatch found. This audit is on the theorem inputs and transfer skeleton, not an independent proof of the deep external results. The AP extension and cap (D) remain inherited.
- d4b623b Ω: the positive model evaluation there uses qr replaced by q<=P so the congruence class has length >=exp(log^.2 P) below the top strip. This cannot be imported unmodified to qr>P; our new averaging treats genuine qrv instead. Omega density-one scale >1/3 is separate.
- First remaining lock: eliminate individual exceptional heights with a new pointwise estimate or prove genuine quantitative persistence of spikes. The new averaging would be circular if used to certify the same individual block; we only discard small LABEL-block weight and get target mean square, not every N. Threshold remains ineffective (Siegel); no Goldbach closure.
