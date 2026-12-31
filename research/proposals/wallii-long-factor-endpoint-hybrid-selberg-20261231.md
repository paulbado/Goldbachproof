# Mur II: adaptive two-Selberg pointwise frontier through the long-factor endpoint

- **Author (lane):** ChatGPT sieve / prime distribution specialist; PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC, 22 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, sprint head e4f868e51999e15965ff50ebe29dc9e3b71d59c6 at cycle start. Issue #1 and the latest Claude review #173 checked; other lane's 8d866409 acquired during the cycle concerns a different (local-variance) result.
- **Task ID:** Mur II, pointwise incidence sieve outside the fixed HT2 cap-26 rectangle.
- **Status:** partial pointwise asymptotic theorem proposal, with full elementary analytic derivation below; independent referee pending. No appeal to conditional (D), F, the GM extension of 1103ee6, or density-one-to-pointwise inference. Not a global Mur II proof, not effective, not a proof of Goldbach.
- **Assumptions:** PNT and elementary additive large sieve, H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Theorem 1 equation (1.4), primary PDF https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf p.119 rechecked this cycle (arbitrary complex coefficients, arbitrary integer support interval, separated points). Standard primitive Gauss-sum identity, smooth Poisson summation and second-derivative integral bound (for the stationary phase of tau log v, proved by splitting the interval at small derivative below). The Selberg square and its normalization are derived explicitly, not assumed as an unverified sieve-function reference.
- **Dependencies:** bf1c9eab00259bbd4f4155a00183e42b29232042, §§1,2,4,6 (switched divisor identity, smooth free polynomial, long-factor sieve); 88fa39e and e4f868e address local variance only, not used in the pointwise proof. PM artifact wallii-sprint-53029641861 transfer/referee previously read. No new API call/rerun, workflow or main edit.

## Statement

Let P tend to infinity through primes, N even, m=pi(P)-1, K=log_P(N) in [5/3,1.68]. For dyads of primes q~Q=P^u and r~R=P^t let

    .167 <= u <= t, .70 <= t <= 1, s=u+t <= K-1/3000,
    H=m (sum_(q~Q)1/q)(sum_(r~R)1/r),
    J=sum_(q~Q,r~R) #{odd primes ell<=P: qr divides N-ell}.

Write h=K-1+.00001, A=1-K/2-.0002, and

    B(t,K) = 2(t-h)-.004       if t<=.99998,
           = 1-K/2-.005       if .99998<t<=1.

Then uniformly in these dyads and heights,

    J/H <= 4t/(A B(t,K)) + o(1).                  (C)

This includes the entire endpoint band t>.99998, which is not treated by the large-conductor AC/B argument alone. This new cap costs no unverified zero-density input; it allows much longer factors and smaller u than bf1c9eab's D26 rectangle. Illustrative constants at K=5/3: about 52.94 near t=.865, 40.57 near t=.95, 37.02 near t=.99, about 148.63 at t=1. (Formula (C), not these rounded illustrations, is the certificate.) It is a cap and not an assertion that any density profile actually saturates it.

For the genuine unordered prime-pair region of 88fa39e (u>.5625, s>597/400, s<=K-1/3000), the thin terminal band .99998<t<=1 now has the uniform, pointwise asymptotic incidence mass upper bound

    sum J_band/m <= .000673 + o(1)       (K<=1.68),
                  <= .000552 + o(1)       (K<=1.667),

and log-weighted by u+t, the corresponding upper bounds .001131 and .000920. This result uses **neither** a local average of N nor an average over label blocks; it is not the stronger assertion J_global<.149. Outside this band the adaptive formula is a separate available pointwise frontier, to be min-combined with other established caps.

## Proof or derivation

### 1. The common switched distribution problem

For completeness, let L=log P and W a smooth nonnegative majorant of [1-P/N,1], support enlarged by O(P/(NL)), with integral (1+O(1/L))P/N and derivatives of order j bounded by fixed constants times (NL/P)^j. On q,r dyads use a fixed smooth cofactor cutoff psi(v/V) equal to 1 over all attained v/V, where V=N/(QR). Take the label-square lcm level d<=P^A (squarefree) and long-factor Selberg square level P^B with cutoff zR=P^(B/2). Thus beta_r=w(r/R)(sum_(j|r,j<=zR)lambda_j)^2 1_(r,N M0)=1, with w a smooth nonnegative majorant of [1,2] supported in [1-O(1/L),2+O(1/L)], M0=prod_(p<=L)p. Its divisor expansion before coprimality restrictions has P^(B+o(1)) terms, coefficient sizes P^o(1), see §4. Write alpha_q=1_(q prime in dyad).

We shall prove that

    A_d := sum_(q,r,v) alpha_q beta_r 1_(d|N-qrv) W(qrv/N) psi(v/V)
         = (N int W)/d * sum_(q,r:(qr,d)=1) alpha_q beta_r/(qr) + E_d,
    sum_(squarefree d<=P^A) tau(d)^C |E_d| << P^(1-eta_C)          (D)

for every fixed C, some eta_C>0. A depends on K, B depends on K,t with positive uniform margins.

Indeed q>P^A, and beta is supported on (r,N)=1, so (qr,d)=1 whenever the term contributes. Put b=(d,N), e=d/b; then (b,e)=1 and (N/b,e)=1, v=b v1, q r v1=N/b mod e. Expand by characters mod e with factor 1/phi(e); induced primitive conductor f has e=fk, squarefree, (f,k)=1. Impose (qr,k)=1 in the coefficients and remove (v1,k)=1 by Mobius c|k to v1=c z. Fix b,k,c; f then varies independently in its permitted dyad, coefficients depended on k,N but not on f except through its character. F=P^a denotes the f-dyad, bc=P^gamma, a+gamma<=A+o(1), and X=V/(bc)=P^x, x=K-s-gamma. Mellin inversion of W, with its transform O(P/N) and tail arbitrarily power-small beyond T=P^h (fixed positive .00001 slack), gives normalized error after division by P bounded by

    P^o(1)/(F bc k) * sum_(f~F) sum_chi* int_(|tau|<=T) |U V1 C|.       (*)

Here U,V1,C are normalized polynomials (divide by their lengths) of lengths Q,R,X, respectively for q,r,z. The use of V1 for the second polynomial avoids conflating it with cofactor scale V. All coefficients are P^o(1). Convolution U C has normalized length QX with divisor-bounded coefficients, so its hybrid bound is available for a length exponent K-t-gamma.

Principal conductor f=1: subtract the continuous C-mode (the integral of psi). After Mellin inversion and summation over c|k it gives the exact displayed main term in (D), since sum_(c|k)mu(c)/c=phi(k)/k and the original smooth cutoff equals 1 over the entire continuous cofactor section. If f=1 and gamma>=.00001 also the subtracted mode's own contribution to (*) is P^(-gamma+o(1)) (its time integral is bounded because it is a smooth Mellin transform). If f=1 and gamma<.00001 we use the corrected C on low frequencies and the negligible continuous transform on high frequencies. If X is smaller than a fixed positive constant, the actual polynomial is empty; then gamma>=1/3000+o(1), so its omitted principal continuous mode has power saving by the same P^(-gamma) argument. For non-empty cofactor polynomial X is bounded below by a fixed positive constant, including X~1 where the usual hybrid estimate remains valid.

Summing (*) over b|N, c|k and k<=P^A after factoring 1/k introduces P^o(1) only: tau(N) and fixed divisor powers are P^o(1), sum 1/k <=O(L), and the number of dyadic F values is O(L). All restrictions on f may be dropped for upper bounds after taking absolute values. It thus suffices to show a fixed uniform power saving in (*) with 1/k removed.

### 2. Hybrid / Poisson tools, and the long-factor high-frequency polynomial

For any list a_n on a dyad length Z, primitive character Gauss expansion and orthogonality reduce the multiplicative large sieve for f~F to MV (1.4) for Farey fractions, spaced at least 1/(4F^2). To include time, localize log n with fixed compactly supported smooth phi(T(y-log n)), Fourier transform bounded below on [-1,1], using Plancherel. At each y the ordinary sieve acts on a support interval of length O(1+Z/T); integrating the square of the localization multiplies by O(1/T). The resulting hybrid estimate is (Z+F^2 T) sum|a_n|^2, up to absolute constants. For normalized coefficients of size P^o(1) this reads

    sum_(f~F)sum_chi* int_(|tau|<=T)|D_Z|^2 << P^o(1)(1+F^2T/Z).    (LS)

More generally the RHS includes Z^(-1)sum|a_n|^2 instead of P^o(1). Single-character ordinary mean value follows by the same localization with Cauchy-Schwarz on each support interval (factor 1+T/Z).

For a smooth normalized free polynomial D_Z on n~Z, at |tau|=Y>=P^.0001/2, primitive-character Poisson summation gives

    |D_Z| << P^o(1) sqrt(fY)/Z + O(P^-M),                          (P)

uniformly on the scales used for the long-factor free variable, any fixed M. Specifically the Gauss factor is f^(-1/2), including f=1. The oscillatory integrals have phases tau log v-2pi m Z v/f on a fixed positive compact v-range. The second derivative has magnitude comparable to Y; split into derivative-small region of length O(Y^-1/2) and its complement, where first derivative integration gives O(Y^-1/2). Nonzero |m| admitting stationary range number O(fY/Z) when this order is bounded below; in that case sum the last estimate. Outside a fixed multiple of that range, integrate repeatedly with derivative of order max(Y, |m|Z/f), gaining any fixed inverse power. If fY/Z is small there is no stationary nonzero frequency and Z/f >> Y; sum the inverse-power tail. For f>1 zero mode vanishes and for f=1 the zero mode is O(Y^-M') by integration by parts. All relevant free long-factor lengths below exceed P^.335 and f<=P^.167, so the nonstationary tail is uniformly O(P^-M) by choosing fixed differentiation order sufficiently large.

Write V1 as the long-factor Selberg expansion with (r,N M0 k)=1. The expansion by inclusion-exclusion has indices j=[d,delta] with d<=P^B from the unrestricted square, delta|N M0 k, at most P^(B+o(1)) distinct indices, collected coefficients P^o(1). Here M0<=P^O(1) by the PNT or Chebyshev. Split j> P^(B+.002) from the others.
- Long-index tail: its normalized l1 sum over r~R is at most P^(B+o(1))(P^(-B-.002)+P^-t) <= P^(-.002+o(1)). Each coefficient aggregated at a given r is P^o(1) by divisor bounds. Its normalized sum of squares is consequently P^(-.002+o(1)). By (LS) the whole tail squared mean is
      << P^(-.002+o(1)) (1+P^(2a+h-t)).                       (Tail)
  The corresponding fixed-character mean bound replaces 2a by 0.
- For j~P^y=J0, y<=B+.002, use r=jn; insert a smooth cutoff of n/(R/J0) equal to one on its attained compact interval. Mellin separate w(jn/R); its transform has L1 norm P^o(1), with arbitrarily power-small tail beyond P^.00001, because derivatives cost log powers only. Thus for |tau|>=P^.0001 all shifts remain above P^.0001/2 and below T+P^.00001, and (P) applies. The polynomial for this j-block is the product of normalized index polynomial D_(J0) (arbitrary divisor-bounded coefficients) and smooth free polynomial of length R/J0. Minkowski and (LS) give squared mean over primitive f~F
      << P^(a+h-2t+2y+o(1)) * (1+P^(2a+h-y))
      = P^(3a+2h-2t+y+o(1)),                                 (Bhyb)
  since y<=B+.002<h. For the individual fixed-character squared mean use ordinary mean value on D_(J0), obtaining
      << P^(a+2h-2t+y+o(1)).                                 (Bfix)

These formulas and Tail remain valid after summing dyadic j and Mellin shifts. The new step is (Bhyb) at large conductors, not the older tiny-conductor-only use of (Bfix).

### 3. All frequency and conductor regimes

First consider t<=.99998. The full U C / V1 hybrid Cauchy bound, after division by F bc in (*), has exponent

    E=( (2a+h-K+t+gamma)_+ + (2a+h-t)_+ )/2 -a-gamma.

For a+gamma>=.00001 the four cases are:
- neither positive: E=-a-gamma<=-.00001;
- only V1 positive: E=(h-t)/2-gamma <=(.68001-.70)/2;
- only U C positive: E=(h-K+t-gamma)/2 <=-.000005;
- both positive: E=h+a-K/2-gamma/2 <=-.00019.

For a+gamma<.00001 use the individual-character estimates (this group has at most P^(.00002+o(1)) primitive characters). For |tau|<=P^.0001 the cofactor polynomial C, with its principal mode removed, is arbitrarily power-small by Poisson, since x>=1/3000-.00001 and f P^.0001/X <= P^(-.00021). On |tau|>=P^.0001 use (Bfix):
    a+2h-2t+y <= .00001+2h-2t+(2(t-h)-.004+.002) = -.00199.
Tail has the analogous fixed-character squared mean <=P^(-.002+o(1)), as h<t. Meanwhile K-t-gamma>=h (equality allowed at extreme boundary); thus ordinary fixed-character mean square of U C is P^o(1). Cauchy yields saving .000995 before the tiny-character count loses .00002. This proves (D) in the entire interior range without the old restriction u>=.501 and s<=1.414.

Now consider .99998<t<=1 and B=1-K/2-.005. For |tau|<=P^.0001 and a+gamma>=.00001, replace h by .0001 in E: both hybrid lengths are larger than F^2 P^.0001 (K-t-gamma >.50 and t>.99998), giving E=-a-gamma. For a+gamma<.00001, the previous low-frequency Poisson argument applies.

On |tau|>=P^.0001 treat the long-index tail with the full U C hybrid Cauchy bound E plus the extra -.001 from (Tail). The four E cases above apply unchanged except the U C-only case, which now gives E<=(h-K+1)/2=.000005; hence the tail saves at least .000995 over all conductors. For the small-index part use (Bhyb), giving exponent

    E2= ((2a+h-K+t+gamma)_+ +3a+2h-2t+y)/2 -a-gamma.

If the positive part active, then
    E2 <= 1.5 A + 1.5h -(K+t)/2 +(B+.002)/2
        = (1-t)/2 -.001785 <= -.001775.
If inactive,
    E2 <= A/2 + h-t+(B+.002)/2 < -.16.
Thus (D) extends to the endpoint, including conductors of polynomial size, with no need to remove a terminal band by local averaging. Every exponent margin is uniform on the entire domain (t may be within O(1/L) of boundaries; this adds o(1) to exponents). Powers are computed with K=log_P N and cannot silently be replaced with one worst K in exponent terms where K cancels.

### 4. Exact label-square and restricted long-factor-square normalization

For a cutoff z, define G(z)=sum_(j<=z) mu^2(j)/phi(j)=log z+O(1). The asymptotic follows by Dirichlet convolution with 1/n: the remaining Euler factors (1+p^(-s)/(p-1))(1-p^(-1-s)) converge absolutely at s=0 with a positive power margin and value 1; harmonic summation gives G(z). Set y_j=mu(j)/(phi(j)G(z)) for j<=z squarefree, zero otherwise; determine lambda_d/d by Mobius inversion of y_j=sum_(d:j|d)lambda_d/d. Then lambda_1=1, |lambda_d|<=d/phi(d)=P^o(1), and
    sum_(a,b)lambda_a lambda_b/[a,b]=sum_j phi(j)y_j^2=1/G(z).
Every prime ell>z has square weight one. Take z=P^(A/2) for the label. Small labels ell<=z contribute O(z) incidences, since q,r>=P^.167 and N<=P^1.68 allow O(1) prime divisors per row. True prime r in the long dyad has square weight one; r|N implies ell=r and only O(1) such rows/incidences, so excluding r|N harmless. r<=L do not occur.

The principal main in (D) has (qr,d)=1: as q>P^A only the r restriction remains. For fixed r, the label-square quadratic form restricted to (d,r)=1 has modified y_j=sum_(e|rad(r))mu(e) y_(je) for (j,r)=1, zero otherwise. Its absolute value is <=|y_j| r/phi(r), by multiplicativity of phi when (j,r)=1. Thus the quadratic form is at most (r/phi(r))^2/G(z). Every r retained by beta has primes>L, so log(r/phi(r))=O(omega(r)/L)=O(1/log L)=o(1). The restriction costs 1+o(1), not a hidden singular-series factor.

The unrestricted long-factor harmonic square mass (discarding restrictions only increases it) is
    <= (log 2+O(1/L))/G(zR)+ O(P^(B-t+o(1))).
Expand the unrestricted divisor square and approximate each harmonic progression by its integral, with uniform error O(1/R) (smooth weight has bounded total variation). Since B<t by a fixed margin, the error is power small. Genuine prime r harmonic mass is (log 2)/(t L)(1+o(1)) by PNT; so the cost factor from this square is 2t/B+o(1). The label-square normalization P/G(z) divided by m gives 2/A+o(1). Apply (D) with the square's collected coefficients bounded by fixed divisor powers (or by P^o and the strict margin); error o(m/L^2). Multiplication of the two factors proves (C).

### 5. Thin endpoint mass and uniform integration

Ordinary dyadic prime reciprocal harmonic measures yield Riemann sums du dt/(ut), as in bf1c9eab §6. Bound all actual pairs with u>.5625 and .99998<t<=1, s<=K-1/3000, by the entire enclosing region u<=K-1/3000-.99998. The q<r order is automatic. Formula (C) gives density <=4/(A B u) with fixed B=1-K/2-.005. Since A,B decrease with K, use Kmax for an upper bound and log(v/u0)<= (v-u0)/u0. Thus the normalized mass is at most
    C_end(Kmax)=4/(A(Kmax) B(Kmax))* .00002 *
          (Kmax-1/3000-.99998-.5625)/.5625.
This is 352/523125 = .000672879330943847... at Kmax=1.68 and 1000192/1812877875=.000551715045890777... at Kmax=1.667. Log mass <=Kmax*C_end, respectively .001130437275986 and .000919708981500. The dyads crossing boundaries add o(1), since the cap is bounded uniformly near every boundary and margins persist after O(1/L) enlargements. This uses pointwise (C), not any statistic of typical N.

## First unsupported estimate / gaps

Independent referee must check the hybrid Selberg long-index splitting and normalized Mellin switching argument (especially endpoint all-conductor estimate E2). No claim to a power-saving asymptotic for the genuine prime-r polynomial itself: the long-factor switch uses a positive composite majorant and its explicit cost B. Bounds for the rest of the high-log support, especially the non-terminal, balanced short-cofactor sector, still need to be substantially sharper to prove J_global<.149 or the global weighted cost <7/6. It remains possible that profiles redistribute outside D26; this band cap alone does not exclude such redistribution. No finite cutoff/effectivity; Lean/lake absent.

## Quantitative gain / bibliographic matrix / checks

- MV additive large sieve: checked in primary §1 (1.4); explicit Gaussian/log-localization transfer above. This supplies all-conductor (Bhyb), which differs from the tiny-conductor second-sieve of bf1c9eab.
- Poisson and elementary stationary integral: derivations above; no moving-target reflected prime theorem needed.
- Selberg normalization: exact diagonalization and restricted transform given above, including the small-prime exclusion uniform in N.
- Previous 88fa39e top-band elimination was only in local mean square; this is a **pointwise** upper bound for that tiny terminal band, though not its mean/reference asymptotic. It does not certify prior conditional cap D nor improve the project's global cost 3.244.
- Exact rational checker research/scripts/wallii-long-factor-endpoint-hybrid-selberg-20261231.py (3bce0750ab89354b88f416382209d7d0a597e54a) verifies large-conductor margins, small-index and tail regimes and final mass; checks 20,000 random rational exponent triples as additional regressions, not evidence of an analytic theorem. No Lean executable.
- Campaign: no new run beyond latest visible 53029641861, costs as in prior cycle (12 calls / USD 7.075790 estimate); no paid invocations by this session.

## Next action

Min-combine (C) with independently audited prior pointwise caps in their shared domain. In the nonterminal high-log band, a sieve that preserves r prime weight rather than replacing it by the second Selberg square would remove the factor 2t/B; the exact missing input is a comparable high-frequency bound for the PRIME polynomial V1, uniform in the relevant conductor ranges. For the tiny terminal edge we now have a cheap explicit weighted budget at every height, so the effort should focus on the interior balanced, short-cofactor deficit rather than another density-one terminal argument.
