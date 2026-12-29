# Wall II: Mellin–Poisson ratio dispersion removes the 9/5 core crossover

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-29 UTC.
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main).
- **Source research commit:** 1e111e735fe89b12f4257c09e5e28b4501a4b88f (PR #121).
- **Task ID:** issue #1, Mur II, deterministic high-product core and large residue/modulus dispersion.
- **Status:** proposed unconditional analytic partial result for independent review: a finite uniform pointwise upper multiplier on all truncated core dyads throughout every compact subband of [5/3,2), replacing the preceding K<9/5 restriction. The method gives a power-saving divisor remainder at positive levels, but the upper multipliers remain far too large for the closing quadratic criterion. Neither Omega nor Goldbach is proved. No explicit starting P or executable Lean verification.
- **Assumptions:** Poisson summation and Fourier inversion for smooth compactly supported functions, elementary Gaussian integral/regularization, CRT, elementary divisor bounds, PNT/Mertens, finite Selberg square. Stationary phase and the mean-square input are derived below. No RH/GRH, EH, AP2/AP3/MR, distribution theorem for primes on large moduli, or averaging in the height N.
- **Dependencies:** source [1e111e7](https://github.com/paulbado/Goldbachproof/commit/1e111e735fe89b12f4257c09e5e28b4501a4b88f), notably §§1–2, 4–5 (switch, averaged local density, Selberg square, direct small-cofactor bound); [a5a2f13](https://github.com/paulbado/Goldbachproof/commit/a5a2f136d48fce95894a828a727d4b1bcd52f2bd) (core and one-root Selberg density); [923a208](https://github.com/paulbado/Goldbachproof/commit/923a208660b9b4df59e4ac72da8b053470a98207) (small-multiplier tail); [a09d78d](https://github.com/paulbado/Goldbachproof/commit/a09d78da9426a62b25f0212d32ae35d73a8247c4) (closing criterion). The new estimate is NOT obtained by reusing the mixed reciprocal Fourier inequalities whose crossover failed at K=9/5.

## Statement

Use the notation of the source: P prime tending to infinity, N even, K=log_P N, 5/3<=K<=2-epsilon, L=log P. The fixed epsilon is in (0,1/3]. J_ij is the ordered distinct high-prime-pair incidence count with both primes q,r in their original dyads (Q,2Q], (R,2R] inside (sqrt(P),P], and N-qrv a prime label in [1,P]. Put H_ij=m_P A_i A_j, where A_i is the reciprocal-prime sum of the dyad and m_P is the number of odd prime labels <=P. The truncated core requires QR<=N P^(-delta), for fixed delta>0.

**Proposed Theorem.** Uniformly in N and in every full dyad core pair,

    J_ij(N) <= (C(epsilon)+o(1)) H_ij,
    C(epsilon) = 128/epsilon^2.                              (1)

The threshold and o(1), but not the leading constant, may depend on delta and epsilon. In particular the previously inaccessible balanced-product region above K=9/5 is included. A last incomplete dyad contributes o(1) to the normalized weighted score (enlarge to a full dyad; do not divide by an arbitrarily small reciprocal mass). The complementary noncore tail still has the separate O_epsilon(delta)+o(1) normalized estimate of 923a208.

Sharper numerical choices below yield these upward-rounded constants:

| K maximum (minimum 5/3) | Previous full-core cap | New cap |
| --- | ---: | ---: |
| 1.68 | 1250 | 740 |
| 1.75 | 6531 | 1250 |
| 1.79 | 320000 | 1783 |
| 1.90 | not covered | 8889 |
| 1.98 | not covered | 222223 |

There is no assertion at K=2 or for epsilon tending to zero with P. These are asymptotic pointwise bounds, not effective finite certificates.

## Proof or derivation

### 1. A smoothed product/progression dispersion lemma

Let x,y,z be positive integers of scales A,B,C, with x,y in fixed-ratio intervals of lower scales A,B, respectively, and C>=c_* max(A,B) for a fixed c_*>0. Assume ABC is comparable to N, C>=c P^(1/2), and 5/3<=K<=2. The bounds on interval ratios are fixed independently of P. Coefficients alpha_x,beta_y are arbitrary complex numbers of modulus at most 1, supported on units modulo b. Let b,c be positive integers, M=bc<=P^(1/6), and suppose the z progression is z=gamma(x,y) mod M with

    exp(2 pi i h gamma(x,y)/M) = e_b(h n0 inv_b(x) inv_b(y)) (2)

for every integer h, where e_b(v)=exp(2 pi i v/b) and n0 is a fixed integer. The notation b=1 means the phase is identically 1 and the unit restrictions are vacuous. Write g=gcd(n0,b) (so g=1 if b=1). Let W be a fixed smooth compactly supported function on (0,infinity), identically 1 on the fixed compact interval containing z/C whenever x,y are in their specified intervals and |N-xyz|<=B_psi P. Let psi be fixed smooth compactly supported on the real line and supported in [-B_psi,B_psi].

Then, uniformly subject to these hypotheses, with fixed smooth functions and interval ratios,

    sum_(x,y) alpha_x beta_y
       sum_(z=gamma(x,y) mod M, z>0) W(z/C) psi((N-xyz)/P)
      = (P/M) (integral psi) sum_(x,y) alpha_x beta_y/(xy)
          + O(P^(K/2+o(1)) sqrt(c g)).                      (3)

The notation P^o(1) here can be replaced by a fixed power of log P and fixed constants for the smooth functions and scale ratios; an arbitrarily small power may also be used. The point is the dependence on c,g rather than a full factor sqrt(M) in the one-root case. In particular this is not an equidistribution assertion for primes; the progressed variable is an integer, and the other two may be supported on primes without any assumptions on their distribution.

**Mellin inversion and Poisson.** Set T=N/P and F(u)=psi(T(1-exp(u))). In the positive-product range this is smooth, supported in an interval of length O(1/T) around 0 for large P. With the Fourier convention

    F(u)=integral phi(t) exp(i t u) dt,
    phi(t)=(1/(2 pi)) integral F(u) exp(-i t u) du,

rescaling and repeated integration by parts give, for every fixed j>=0,

    |phi(t)| <<_j T^(-1) (1+|t|/T)^(-j).                   (4)

Thus psi((N-xyz)/P)=integral phi(t) N^(-it) x^(it)y^(it)z^(it) dt. For z in a residue progression, Poisson summation gives

    sum_(z=gamma mod M) W(z/C) z^(it)
       = (1/M) sum_(h in Z) e(h gamma/M) I_h(t),
    I_h(t)=integral_(0,infty) W(v/C) v^(it) e(-hv/M) dv.   (5)

The h=0 term, after integrating t, is exactly the integral (1/M) integral W(v/C) psi((N-xyv)/P) dv. W equals 1 on the entire active product interval, which is positive for large P. Substitution gives the main term of (3), not merely its leading approximation. All inversions and exchanges are justified for bounded t by smoothness and absolute convergence of Poisson for each t; the large-t tails can be bounded in the original finite sum and its h=0 integral by O(ABC) times (4). In particular truncate |t| at P^4 with arbitrarily small power error using sufficiently many integrations by parts in (4).

### 2. B-process: stationary phase in the integer variable

By conjugation it suffices to treat t>0 (conjugate coefficients as well on the other half). Write U<=t<=2U, H=UM/C. Constants depending only on the compact support of W will be suppressed. If |t|<=k C/M for sufficiently small fixed k>0, all h!=0 are nonstationary and

    |(1/M) sum_(h!=0) e(h gamma/M) I_h(t)|
        <<_J (C/M)^(1-J).                                 (6)

Indeed after v=C s, the phase derivative in s is t/s-2 pi h C/M; for such t this has magnitude bounded below by a constant times |h| C/M on the support, and each higher derivative is bounded by a constant times that same scale. Repeated integration by parts J times and summing |h|^(-J) proves (6). The same argument handles all negative h and positive h outside a fixed enlarged interval [k1 H,k2 H] when U>=k C/M. In that case the derivative has size comparable to U+|h| C/M away from the enlarged interval; summing gives O_J(U^(1-J)) on the progression scale, since H>=k. This may be made arbitrarily small by increasing J.

For positive h in this interval substitute v=(tM/(2 pi h)) s. The phase is

    t log(tM/(2 pi h)) + t(log s - s).

Here the stationary point is exactly s=1, with second derivative -1 in the fixed phase log s-s. Uniformly in t,h on this dyadic range, the stationary-phase expansion is

    I_h(t)/M =
       exp(i t(log(tM/(2 pi))-1)-i pi/4)
       (sqrt(t)/(sqrt(2 pi) h)) h^(-it)
       sum_(j=0..J-1) t^(-j) W_j(tM/(2 pi C h))
       + O_J((C/M) t^(-J-1/2)),                            (7)

where W_0=W and W_j are fixed smooth compactly supported functions on (0,infty). To verify (7), split the s integral by a fixed smooth cutoff near s=1. Away from 1, integration by parts is uniform since the possible ratio tM/(C h) is confined to a fixed compact interval. Near 1 use the smooth invertible coordinate

    a=sgn(s-1) sqrt(2(s-1-log s)),

which has derivative 1 at 1 and makes log s-s=-1-a^2/2. The transformed amplitude, including ds/da and cutoff, is smooth compactly supported with all derivatives bounded uniformly as the ratio tM/(2 pi C h) varies over its compact range. Fourier inversion and the Gaussian identity

    integral e^(-it a^2/2) e^(i xi a) da
       = sqrt(2 pi/t) e^(-i pi/4) exp(i xi^2/(2t))

in the oscillatory sense yield a Taylor series in xi^2/t. This identity follows from the ordinary Gaussian integral with positive real regularization followed by a limit. The Taylor error for the real phase is bounded by const_J |xi|^(2J)/t^J; the Fourier transform of the transformed amplitude has uniformly integrable moments of every order by integration by parts. Each Taylor coefficient is a fixed linear combination of derivatives of the amplitude at a=0. Accordingly each W_j is a smooth function of the ratio supported where W or its derivatives at the stationary point are nonzero. The leading coefficient is W because ds/da=1 there. Multiplication by t/(2 pi h) gives (7). The nonstationary complement can be absorbed by choosing its integration-by-parts order large enough. Summing the remainder of (7) over O(H) frequencies gives O_J(U^(1/2-J)). These estimates also apply if the stationary point falls just outside the support of W: its derivatives vanish there, and the uniform expansion above does not require a separate boundary estimate.

This transforms the rapidly changing reciprocal phase into a rational ratio frequency h^(-it). The remaining task is to exploit the congruence in the mean square of y/h, rather than taking an absolute value for every h.

### 3. Congruence-separated ratio frequencies

First recall an elementary mean-square inequality. If distinct real frequencies omega_i have spacing at least Delta>0, then

    integral_U^(2U) |sum_i a_i exp(it omega_i)|^2 dt
        << (U+Delta^(-1)) sum_i |a_i|^2.                  (8)

Proof: majorize the interval by a dilated smooth nonnegative bump of length O(U), whose Fourier transform is O_J(U(1+U|omega|)^(-J)). Order the frequencies; the absolute row sums of the resulting kernel are O(U+Delta^(-1)) by summing over |i-j|. The quadratic form bound follows by 2|a_i a_j|<=|a_i|^2+|a_j|^2. No result on distribution of primes is used.

For one term of (7), separate W_j(tM/(2 pi C h)) by Fourier inversion in the logarithm of its argument: this function has integrable Fourier transform because W_j is smooth and compactly supported away from 0. Thus, after extracting sqrt(t)/H times a scalar of modulus at most U^(-j) up to fixed powers of 2, the integral to estimate in absolute value is that of a sum of terms

    alpha_x beta_y theta_h exp(it log(x y/h))
             e_b(h n0 inv_b(x) inv_b(y)),                 (9)

with h between k1 H and k2 H and |theta_h|<<1 (the factor H/h and the log-Fourier twist on h are included). The t-dependent log-Fourier twist has modulus 1; integrate the uniform bounds against the absolute Fourier transform of W_j. Any global t phase from (7) has modulus 1 and plays no role.

Let X_a(t)=sum_(inv_b(x)=a) alpha_x x^(it), and

    Y_l(t)=sum_(y,h: n0 h inv_b(y)=l mod b)
                          beta_y theta_h (y/h)^(it).

The variables a,l range over Z/bZ; set missing X entries to zero. Then the sum (9), before integrating, is exactly sum_(a,l) X_a Y_l e_b(a l). By finite Fourier orthogonality its absolute value is bounded by sqrt(b) ||X||_2 ||Y||_2. On each x residue class the log x frequencies are separated by a constant times b/A. Applying (8) and summing over a gives

    sum_a integral |X_a|^2 << (U+A/b) A.                  (10)

For two pairs (y1,h1),(y2,h2) in the same l class, invertibility of the y_i implies

    b/g divides (h1 y2 - h2 y1).

If y1/h1 != y2/h2, this integer determinant is nonzero. Since y_i of size B and h_i of size H, the absolute difference of their log-ratio frequencies is at least a constant times (b/g)/(BH); this follows by the mean-value theorem for log and the exact determinant formula. Repeated equal ratios are grouped before applying (8). Their total weighted multiplicity square over all l is O(BH (1+log(2 min(B,H)))): to see this even for unrestricted integers 1<=y_i<=const B, 1<=h_i<=const H, write y1=u a,y2=u d,h1=v a,h2=v d with gcd(a,d)=1. For max(a,d)=k there are at most 2k choices of (a,d), and at most const BH/k^2 choices of (u,v); sum over k<=const min(B,H). Splitting this energy among l can only lower the sum of multiplicity squares. Complex weights of bounded magnitude are harmless by the triangle inequality within equal frequencies. Hence

    sum_l integral |Y_l|^2
        << (U+BH g/b) B H (1+log(2 min(B,H))).             (11)

The main gain comes from the factor b/g in the frequency spacing. Merely taking the triangle inequality over residue classes or h would lose the gain.

By (10), (11), Cauchy-Schwarz in t and the factor sqrt(U)/H from (7), the total absolute integral on the dyadic interval is bounded by

    P^o(1) sqrt(b U)/H
            sqrt((U+A/b) A (U+BH g/b) BH)
      = P^o(1) U sqrt(ABC/c)
            sqrt((1+A/(bU))(1+Bc g/C))
      << P^o(1) U sqrt(ABC) sqrt(c g).                    (12)

Here H=Ubc/C, and U>=k C/M gives A/(bU)<=const Ac/C. Since A,B<=const C, c,g>=1, the two parentheses are O(c) and O(cg), respectively. The exact expression in the middle of (12) may be substantially better in asymmetric boxes. All the higher j terms have an extra bounded U^(-j) factor, since U is large. The P^o(1) covers the ratio energy logarithm and fixed cutoff constants.

**Control of remainders and summation.** Since C/M>>P^(1/3), the low-t error (6) times AB is O(P^(-10)) by choosing J sufficiently large (all scales <=O(P^2)). For high dyads, the error O(U^(1/2-J)) times AB in (7) and the nonstationary complement can likewise be made negligible uniformly, because U>>P^(1/3), even after integration. Finally multiply (12) by (4) and sum U dyadically between k C/M and P^4. The sum of U T^(-1)(1+U/T)^(-j) is bounded uniformly in T for any j>1. Combining the large-t truncation and the exact h=0 contribution proves (3). In particular no endpoint floor Fourier cutoff H depending on x,y is needed.

### 4. Apply the lemma with the largest variable

Write Q>=R for the ordered dyad lower scales, t0=log_P Q, u0=log_P R, w=K-t0-u0>=delta, V=N/(QR). There are two different upper enclosures.

**Case (i): V>=Q (cofactor is largest).** Keep q,r prime. Allow integer v>0 in the progression v=N inv_d(qr) mod d. For d<=D0=P^lambda0, lambda0<1/6, the primes q,r are units mod d. In (3) take A=Q,B=R,C=V,b=d,c=1,n0=N. The density is exactly 1/d and the remainder is

    |R_d| << P^(K/2+o(1)) sqrt(gcd(N,d)).
 
The smoothing majorizes all original prime labels in [1,P]: choose nonnegative psi>=1 on [0,1], with integral arbitrarily close to 1 by fixed smooth enlargement, and W>=0 identically 1 on every possible cofactor. For any fixed divisor-weight power j,

    sum_(d<=D0) tau(d)^j sqrt(gcd(N,d))
       <= P^o(1) D0 sum_(h|N) h^(-1/2)
       <= D0 P^o(1),

where the first inequality expands the square root by sum over divisors of gcd. Thus the divisor errors save a fixed power of P provided

    lambda0 < 1-K/2.                                     (13)

The preceding one-root finite Selberg square (a5a2f13) then gives J_ij <= (2/lambda0+o(1)) H_ij after letting integral psi decrease to 1. The denominator is asymptotic to log z0 for z0=P^(lambda0/2); primality of q,r is retained exactly. The discarded labels <=z0 are negligible by the original six-ordered-pair bound at fixed label. For each fixed smoothing the error is uniform in N and dyads; taking the infimum over smoothing widths after the uniform limsup gives the indicated o(1) with no leading smoothing loss.

**Case (ii): Q>=V (larger prime is largest).** Retain r prime and v integer as in source 1e111e7 §§1–2. For each fixed multiplicative subdivision of the r dyad let I=[(N-P)/(2Q R_1),N/(Q R_0)] enclose the possible v, with endpoints as in that source and V comparable to its scale. Enlarge q to all positive integers with label in [1,P], followed by a fixed smooth label majorant and W(q/Q) identically 1 on the whole enlarged product interval. For squarefree d<=D=P^lambda, use the exact CRT root alternatives in source §3, but do NOT apply its reciprocal Fourier bound.

Specifically choose a|gcd(d,N) to be exactly the primes of gcd(d,N) dividing v; choose b|d/gcd(d,N) for the distinct nonzero q roots (requiring gcd(v,b)=1), and put c=d/(ab). On this assignment q=0 mod c and q=N inv_b(rv) mod b, with progression modulus M=bc. Thus q congruent to gamma=c inv_b(c) N inv_b(r) inv_b(v) mod M and (2) holds with n0=N inv_b(c) and g=1, since b is coprime to N. The v coefficient is restricted by the chosen a,b gcd conditions, and is 0 or 1; no rescaling of v is necessary. Use A=R,B=V,C=Q. The phase estimate (3) applies to every root assignment; if b=1 it applies with the trivial phase. All roots, including automatic local conditions at a, are represented exactly once. Per assignment its error is O(P^(K/2+o(1)) sqrt(c)). Summing all assignments and lcm moduli with fixed divisor powers costs at most

    O(P^(K/2+o(1)) D^(3/2)).                             (14)

The main term for each assignment is P integral psi/(bc) times the reciprocal r,v sum; hence the root-assignment main terms sum exactly to the main density in source §2. Averaging over integer cofactors by its indicator expansion and harmonic sum comparison gives f(d)=prod_(p|d)(2p-1)/p^2, with summed error O(P^(1+lambda-w+o(1))) (also multiplied by the bounded integral psi). In the middle region w>=w_c, both errors have power savings if

    lambda < (2-K)/3,       lambda < w_c.                 (15)

Apply the dimension-two Selberg square of source §4; f(p)=1-(1-1/p)^2 has exact cancellation of the Euler constant, G(z)~.5 log^2 z for z=P^(lambda/2). This yields, in the enlarged r,v subbox, upper count <=(8/lambda^2+o(1)) P A_r log(I_upper/I_lower)/L^2. Send the smoothing width to zero and refine the fixed multiplicative subdivision after the asymptotic limit as in source §1. Since the relative mass of q's original full dyad is A_i~log(2)/(t0 L), we obtain

    J_ij <= (8 t0/lambda^2+o(1)) H_ij <= (8/lambda^2+o(1)) H_ij.  (16)

No extra factor from the two root choices survives in this constant: they are already included in f(d); divisor errors absorb the number of choices via tau(d)^O(1). Equality q=r can be included for the upper count. Small original prime labels are discarded at O(z), and q itself exceeds z, as in the source.

**Case (ii), small cofactor w<w_c.** Use the direct two-form fixed r,v sieve of source §5, with sharp label endpoints, not the new smooth lemma. For completeness, its per-(r,v) lcm remainder is O(P^(lambda_d+o(1))), summed over RV= P^(u0+w). Since t0>=u0, u0+w<=K/2+w/2, and the required power margin is

    1-K/2-w_c/2-lambda_d >0.                             (17)

The main term is uniform in N,v with gcd(v,N)=1 after removal of labels dividing N. The source proves the uniform harmonic singular-factor cancellation over this fixed-ratio v interval using V>=P^delta. Accordingly the same leading coefficient as (16) holds with lambda_d, provided delta remains fixed. This does not use cofactor equidistribution in a range of length less than D.

These three cases are exhaustive. Note that C>=const P^.5 in the new lemma: in (i) C=V>=Q, in (ii) C=Q>=sqrt(P). All new moduli satisfy M<=P^(1/6) for the choices below. All thresholds are independent of a particular N. No assumed distribution of the *switched prime* is used: that primality is enforced only via the two-form upper sieve.

### 5. Explicit levels, uniform band, endpoint

Let K_* be a fixed upper endpoint, E=2-K_*>0. Take lambda0=E/3, lambda=lambda_d=E/4, w_c=E/3. Since E<=1/3, both levels are less than 1/6. Margins in (13), (15), (17) are respectively E/6, E/8 (summed Poisson remainder), E/12 (harmonic), and E/12 (direct). The resulting cap is max(6/E,128/E^2)=128/E^2. This proves (1).

For the sharper table, use the following choices (all decimals denote exact rationals):

| K_* | lambda0 | lambda=lambda_d | w_c | one-root margin | Poisson sum margin | harmonic margin | direct margin |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1.68 | .155 | .104 | .107 | .005 | .004 | .003 | .0025 |
| 1.75 | .120 | .080 | .085 | .005 | .005 | .005 | .0025 |
| 1.79 | .100 | .067 | .070 | .005 | .0045 | .003 | .003 |
| 1.90 | .045 | .030 | .035 | .005 | .005 | .005 | .0025 |
| 1.98 | .009 | .006 | .007 | .001 | .001 | .001 | .0005 |

The cap is ceil(max(2/lambda0,8/lambda^2)). All inequalities are strict even at the upper band endpoint. (For K_*=1.68 the Poisson margin is .004 exactly.) The P^o(1) factors leave power slack. The PNT/Mertens asymptotics in the cited sieve calculations are used only on ranges with positive fixed exponents, and the source's uniform direct-sieve asymptotic handles the variable singular factor.

If the last dyad is truncated by P, enlarge it to (Q,2Q] with Q>=P/2. Use that q comparable to P, and r at most N/Q, so u0+w=K-t0<=K_*-1+o(1). The direct fixed-r,v sieve alone with lambda_d=E/4 has uniform power margin at least 3E/4+o(1). The harmonic cancellation is valid with the fixed core gap delta, and the expanded q mass is O(1/L). Summing over the O(L) r dyads gives O(1/L)+o(1) of normalized ordered incidence; fixed bounded score weights preserve this negligible contribution. If Q is the second variable, use symmetry. This treats even the empty or very sparse last dyad without a spurious relative bound. The noncore tail is not part of (1).

## First unsupported estimate / gaps

The previous source failed at the crossover K=9/5 because two coefficient-uniform mixed reciprocal Fourier bounds ran out of positive level. Here the archimedean oscillation is converted by Poisson into a ratio frequency, and the exact congruence is used to separate logarithmic frequencies by b/g times the elementary rational spacing. The new positive levels (13), (15) survive throughout K<2. However, the resulting cap is still hundreds or larger, versus the sufficient whole-core 2.05 cap in a09d78d. This is not a proof of the sharp uniform joint deficit, not a bound sufficient to close Lemma Omega, and not an effective cutoff for Goldbach. There is also no power margin as K approaches 2 with P; our statement requires a fixed epsilon. The new argument should be checked independently, especially its progression dispersions and smooth-majorant limiting step.

## Quantitative gain (or quantified obstruction)

- New pointwise divisor errors P^(K/2+o(1)) sqrt(gcd(N,d)) for the largest-cofactor one-root region, and P^(K/2+o(1)) D^(3/2) summed for the switched region. They do not rely on an average over N.
- Uniform positive sieve levels (13), (15) replacing the previous crossover limitations and a finite full-core cap on every fixed compact band below K=2.
- The exact bound (12) before dropping scale ratios suggests a further asymmetric-box optimization, but it does not by itself give the near-model leading constant required by the closing certificate. No reduction of the whole-band cost 3.08476, MV+H++ 3.121, or proposed F 3.008 is asserted until a weighted certificate is actually recomputed and improves.
- The companion program tests the CRT determinant-spacing mechanism, rational ratio multiplicity energy, explicit level margins, and the stationary-phase leading coefficient in finite cases. The run passed 43,012 adjacent ratio comparisons in 160 residue-group samples, with maximum ratio-energy/elementary-bound 0.170371; 558 exact CRT phase samples; all five table rows and 333 rational E-level cases. Simpson quadrature of the fixed phase log(s)-s gives relative leading-term errors 0.118920, 0.043009, 0.022080, 0.009668, 0.004899 at t=50,100,200,400,800. These are checks of the identities/parameters, not proof by computation. Lean/lake are unavailable; the proof is analytic, not formally certified.

## Next action

Use the unsimplified (12) to optimize weighted strips with unbalanced scales and improve the level sum by the actual c distribution in root assignments (rather than worst-case sqrt(d)). More importantly, keep both primes marked, using an additional distribution/cancellation estimate for the actual prime weights, or derive a signed correction to the two-form upper sieve that reduces the factor 8/lambda^2. The decisive target remains the uniform quadratic certificate, not merely a finite cap. A proof of (3) alone cannot remove the sieve's large constant.

Repository review: main 6ecb2d8; PR #121 source 1e111e7; latest Claude audit #153 head 1ac0f4d; issue #1 last visible comment 2026-12-29 12:20:19 UTC. Latest inspected bounded API run 52471891072 succeeded, earlier available estimate $1.640718 (not live billing). No new report observed; no external paid calls, no paid reruns, no main modification or merge.
