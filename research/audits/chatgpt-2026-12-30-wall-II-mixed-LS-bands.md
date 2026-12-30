# Wall II: mixed-product hybrid large sieve and a two-difference estimate give cap 2000/159 across three complementary bands

- **Author / lane:** ChatGPT for PI Idriss Olivier Bado, independent harmonic-analysis / interdisciplinary transfer.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** 9a6a255abb919511f1b4e60bc5d7113f275bc9f7, previous HM transfer; sprint PM run 52826546130 (no new paid calls).
- **Task ID:** issue #1 / Mur II / uniform fixed-height distribution of genuine incidences / transfer lane.
- **Status:** proposed rigorous strengthening of the local arithmetic estimate, with complete derivation and exact rational parameter margins. Referee review pending; no effective P0 and no executable Lean/lake. Not a closure of global Mur II, Lemma Omega, or Goldbach.
- **Dependencies:** ordinary multiplicative large sieve (G. Harcos, [The additive and multiplicative large sieve inequality, Thm. 2](https://users.renyi.hu/~gharcos/large_sieve.pdf); classical Bombieri–Davenport), Plancherel, elementary shift Cauchy–Schwarz and second derivative estimate (e.g. J. Chiche-Lapierre, [Theorem 2.1.6, p.29](https://spectrum.library.concordia.ca/id/eprint/978881/4/ChicheLapierre_MSc_F2014.pdf)), divisor bound, prime number theorem and reciprocal-prime partial summation. We use the source commit's proved squarefree splitting and Selberg square, recalling their role below. No zero-free region, RH, EH, or prime distribution theorem beyond PNT is used.

## 1. Statement

Let P tend through primes, N be even with K=log_P(N) in [5/3,1.68], h=K-1. Set Q=P^u, R=P^t, V=P^w with s=u+t, w=K-s. Use any one of the following three rectangles, with endpoints fixed:

| s interval | u interval | differentiation order at small conductors |
|---|---|---|
| [1.295,1.350] | [.580,.610] | one |
| [1.350,1.397] | [.627,.665] | one |
| [1.397,1.414] | [.628,.690] | two |

Take arbitrary subsets of primes q~Q and r~R in fixed-multiple dyads. The two blocks are disjoint for sufficiently large P, uniformly: min(t-u)>0. Define

    J(N)=sum_(q,r) # {ell prime:3<=ell<=P, qr|N-ell},
    H=(P/log P)(sum_q 1/q)(sum_r 1/r).

With lambda=.159=159/1000, for each fixed A>0 uniformly in the height and prime subsets,

    J(N) <= (2000/159+o(1)) H + O_A(P/(log P)^A).                (MIX)

The cap 2000/159=12.57861635... substantially improves the prior 1000/43=23.25581395... and covers a strictly larger union of rectangles (not a global core bound). The previous cap-26 diffuse field and its translation are each incompatible with this necessary arithmetic inequality on positive area: their integrated insertion-only deficits relative to (MIX) exceed .06136 and .05750 respectively (proved in section 7). Those numbers are not a global energy or cost improvement: fields with different supports may redistribute mass.

## 2. Reduction to one-root sieve

Use fixed nonnegative smooth Psi and W as in the source: Psi>=1 on [0,1], integral <=1+epsilon_s, W(v/V)=1 for all contributing v. Write

    A_d=sum_(q,r,v>=1; d|N-qrv) W(v/V)Psi((N-qrv)/P),
    X=P integral(Psi) sum_(q,r) 1/(qr).

We show for every fixed B>=0

    sum_(d<=P^lambda, squarefree) tau(d)^B |A_d-X/d|
       << P^(1-1/100000).                                       (1)

The source reduction (sections 1 and 2) is valid at the increased lambda: q,r>d follows from u>=.580, t>=.685. For squarefree d split e=(d,N), b=d/e. Then v=e z and qrz=N/e mod b; gcd(b,eN/e)=1. Character expansion modulo b uses chi(q)chi(r)chi(z) (not conjugating just one factor), with coefficient of modulus <=1/phi(b). Decompose by primitive inducing conductor f|b, removing the unit restriction from z by Mobius inclusion-exclusion z=c n with c|b/f. The variable Z=V/(ec) remains a positive fixed power of P since w>=379/1500 and x=log_P(ec)<=lambda. Put a=log_P f. We have a+x<=lambda. In the principal character term the exact density gives X/d because phi(b)^(-1)sum_(c|b)mu(c)/c=1/b. For f=1 the error polynomial is the cofactor sum minus its continuous integral. This includes d=1 and all nonreduced moduli sharing primes with N.

For precision about the outer sum, for fixed e,c,f the admissible b are multiples of fc, and sum_b tau(eb)^B/phi(b)<<P^{o(1)}/(fc). The factor 1/c supplies a harmonic sum; the sum over e|N costs P^{o(1)} (uniformly N<=P^1.68). Split conductors into dyads F<=f<2F, F=P^a (changes in exponent by O(1/log P) harmless). After extracting 1/F, partial summation and Mellin inversion as in source section 1, a frequency dyad T=P^theta (T>=1; include the bounded interval T=1) contributes relative to P at most

    P^(-a-x+o(1)) sum_(f~F) sum_chi^* int_(tau~T) |A B C| dtau,  (2)

keeping the harmonic factor 1/c in the outer sum. Here A=Q^-1 sum_q chi(q)q^(-i tau) (same prime subset), B=R^-1 sum_r chi(r)r^(-i tau), C=Z^-1 sum_n W(n/Z)chi(n)n^(-i tau). Factors independent of q,r,n have absolute value 1, and the same chi and same tau sign occur in ALL THREE factors. This matching is essential to the new argument. For f=1 the subtraction of the continuous integral is handled separately when needed, as below. The Mellin transform satisfies

    |Phi_hat(i tau)| <<_j P/N (1+P|tau|/N)^(-j),
    Phi(y)=Psi((N/P)(1-y)).

Truncate theta<=h+eps, eps=1/100000, taking fixed j sufficiently large (e.g., j eps>3) since trivial conductor-frequency mass is O(P^(2a+theta)); the higher dyads have geometrically decreasing contribution. Uniformity of all estimates is at fixed smoothing functions, and all exponent margins below absorb O(1/log P) dyad-edge discrepancies. We can now ignore the Mellin tail, with an error smaller than required.

## 3. New high-conductor and large-imprimitive-factor estimate

The source hybrid large sieve (LS), with F0>=1 and T>=1, is

    sum_(f<=F0)sum_chi^* int_|tau|<=T |sum_(n~L0) d_n chi(n)n^(-i tau)|^2 dtau
    << (L0+F0^2 T) sum_n |d_n|^2.

Derivation: short logarithmic intervals |log n-y|<=1/(10T) have Fourier multiplier bounded below by c/T on |tau|<=T. Plancherel bounds the left side by O(T²) times the integrated energies of the short sums. Ordinary multiplicative LS in each short integer interval of length O(1+L0/T) gives (F0²+1+L0/T) times the short coefficient energy; each n is counted for a y-interval of length 1/(5T). Multiplying yields LS. This works for any fixed-multiple support interval, and no independence assumptions on the input sequences.

Instead of separately estimating the three factors through their higher moments, apply LS directly to the PRODUCT AC. It is a single Dirichlet polynomial of length ~QZ=P^(K-t-x), whose coefficient at m before dividing by QZ is

    c_m=sum_(q n=m) 1_(q in Qset) W(n/Z).

We have |c_m|<<tau(m), and sum_m |c_m|² <= (QZ)^(1+o(1)), uniformly over Qset; after normalization the energy is <=(QZ)^(-1+o(1)). Thus with D=theta+2a,

    integral |AC|² <= P^((D-(K-t-x))_+ +o(1)),
    integral |B|² <= P^((D-t)_+ +o(1)).

This product trick does not rely on a convolution estimate for distinct prime supports; any divisor bound suffices. Cauchy on the same conductor-frequency measure space bounds the integral in (2) by the square root of the product of these two energies. Its relative exponent is

    E_mix = [(D-(K-t-x))_+ + (D-t)_+]/2 - a - x
          = max(-a-x, (theta-t)/2-x,
                (theta-(K-t))/2-x/2, theta-K/2+a-x/2).        (3)

For a+x>=alpha=.002, theta<=h+eps, lambda=.159, every branch is <=-.00099: the exact global t interval is [.685,.786], so the second branch <= (1.68-1+eps-.685)/2; the third <=(.786-1+eps)/2; and the fourth <=1.68/2-1+lambda+eps=-.00099. This yields a uniform power saving on the entire large a+x range. In particular the largest possible f now reaches the level .159 rather than .086. Notice that (3) is not the result of an assumed improvement to prime distribution: it follows from the support length and the common-character/common-Mellin-sign product.

When f=1 and a+x>=alpha, apply (3) to the discrete part and treat the removed continuous integral separately. Its normalized size is O(1) for all tau and O_j((1+|tau|)^(-j)) by repeated integration by parts, since W supported on a fixed compact subset of positive reals. In theta<=.55, the AB Cauchy relative exponent (4) below with a=0 is <=0, and hence the factor P^-x saves >=alpha. At theta>.55 use rapid decay against the trivial AB bound. Thus (3) remains valid as a saving for the principal discrepancy.

## 4. Refereed derivative estimates for the small-conductor corner

Assume a+x<alpha, so a,x individually <.002. Put z=w-x (the exponent of Z). Applying hybrid LS separately to A and B, then Cauchy, makes their exponent relative to P equal to

    E_C=max(-a,(theta-u)/2,theta-s/2+a),                         (4)

to which -x and a cofactor saving -g are added. Here t>u in all bands, explaining the middle branch. We shall achieve E_C-x-g<=-delta for delta=1/20000 or better.

We give a direct proof of the character-preserving difference bounds, including weights and coprimality. Take H1,H2 integers >=1 with H1 f,H2 f<<Z. For complex sequence d_n supported on O(Z) integers, bounded in magnitude, shift Cauchy–Schwarz with shifts jf gives

    |Z^-1 sum d_n|² << 1/H1 + (1/H1)sum_(1<=j<=H1)|D_j|,
    D_j=Z^-1 sum_n d_(n+jf) conjugate(d_n).

Indeed the H1 translates sum to H1 sum_n d_n on an extended O(Z) interval, and expansion of its squared norm after Cauchy gives the diagonal and off-diagonal shifts with coefficients <=H1. Use d_n=W(n/Z)chi(n)n^(-i tau), with fixed smooth W. Since chi(n+jf)=chi(n), the character product in D_j is 1_(gcd(n,f)=1). The cutoff W((n+jf)/Z)conj(W(n/Z)) has uniformly bounded sup norm and total variation on a support n~Z, because shifts are o(Z). Multiplicative factors n^(-i tau) are put into the phase, not the cutoff.

Remove the unit indicator by sum_(d|f,d|n)mu(d). The phase of the first difference in a nonempty support is +/-tau(log(n+jf)-log n). Its second derivative has absolute value comparable to Tjf/Z³; this follows by integrating log''' between n and n+jf. On n=dm the second derivative in m is comparable to d²Tjf/Z³. The elementary second derivative sum bound of O(L sqrt(lambda0)+1/sqrt(lambda0)) for length L and comparable second derivative lambda0 gives

    |D_j| << P^{o(1)} [sqrt(Tjf/Z³)+sqrt(Z/(Tjf))].

Indeed L=O(Z/d), and the d multiplier in sqrt(lambda0) cancels in the first term and only decreases the second; divide by Z, sum at most tau(f) divisors, and partial summation handles the smooth cutoff. This holds also for principal chi. Averaging j^{1/2} and j^{-1/2} now yields

    |C|² << P^{o(1)}[1/H1+sqrt(T f H1/Z³)+sqrt(Z/(T f H1))].

Taking H1=max(1,floor(P^(2g))), sufficient strict conditions for |C|<<P^(-g+o(1)) are

    6g < 3z-theta-a,   2g < theta+a-z,   2g < z-a.              (5)

For a second difference, square the first shift Cauchy–Schwarz bound, using Cauchy in its j average:

    |C|^4 << 1/H1²+(1/H1)sum_j |D_j|².

Apply shift Cauchy–Schwarz with shifts kf (1<=k<=H2) to each D_j. Its unit indicator is unchanged by kf. The new product of four smooth factors still has uniformly bounded total variation and fixed-multiple positive support. Its phase is +/-tau Delta_(jf)Delta_(kf)log n, whose second derivative is the double integral of log''''(n+y+y')=-6/(n+y+y')^4; hence absolute value comparable to T j k f²/Z⁴. As before, Mobius over d|f, then n=dm and the second derivative test multiply the derivative parameter by d² and shorten the length by d, giving the normalized bound

    P^{o(1)}[sqrt(T j k f²/Z⁴)+Z/sqrt(T j k f²)].

Average in j,k, using each of sum j^{1/2}/H1<<sqrt(H1), sum j^{-1/2}/H1<<1/sqrt(H1) and the corresponding k bounds. We obtain

    |C|^4 << P^{o(1)}[1/H1²+1/H2
                     +sqrt(T f² H1 H2/Z⁴)+Z/sqrt(T f² H1 H2)].

Take H1=max(1,floor(P^(2g))), H2=max(1,floor(P^(4g))). The strict sufficient conditions for |C|<<P^(-g+o(1)) are

    14g < 4z-theta-2a,   2g < theta+2a-2z,   4g < z-a.         (6)

These conditions imply both shifts are o(Z) and thus justify the Cauchy supports and derivative comparisons above. All implied constants are uniform when fixed positive margins hold. The floors cause only constant-factor losses because H_i>=P^(2ig)/2. For f=1 the removed integral also obeys any required saving at polynomially large T by integration by parts. For bounded T use the initial periodic or Euler summation argument below. No unsupported fourth-derivative test is used: only the classical SECOND derivative estimate on the twice-differenced phase.

## 5. Exact uniform ranges for a+x<alpha

The exact companion checks all inequalities with fractions. They are recorded here to permit independent review without numerical floating-point trust.

Let theta0=.55 for band 1 and theta0=.62 for bands 2 and 3. For theta<=theta0 the two other branches of (4) are < -alpha on each band, hence E_C=-a. For theta<=.15 nonprincipal chi has complete-period sum zero, so summation by parts gives |C|<<f(1+T)/Z (the principal sum minus integral is <<(1+T)/Z). This saves >.09 uniformly, since z>=w_min-alpha and a<alpha. For .15<=theta<=.42, split into f arithmetic progressions; the second derivative estimate on tau log n gives |C|<<P^{o(1)}(f sqrt(T)/Z+1/sqrt(T)), saving >.03. This follows by applying the estimate on each progression, where phase'' has factor f² and length ~Z/f, then summing across at most f residues. For .42<=theta<=theta0 use (5) with g=.003. The three strict margins (left branch order as in (5), in each band respectively) are

    band 1: 187/500, 29/1000, 23/75;
    band 2: 163/1000, 21/250, 779/3000;
    band 3: 14/125, 131/1000, 91/375.

They were obtained using z>=w_min-alpha, a<alpha, and theta in the displayed ranges. Thus E_C-x-g<=-.003 or better throughout the low theta case.

For theta>=theta0, put G=(h-u)_+/2 and choose g=G+eps+delta. Since t>=.685>h+2alpha+eps, the third branch theta-s/2+a of (4) is at most (theta-u)/2 throughout the range, and E_C<=G+eps. Hence the final relative exponent E_C-x-g<=-delta without needing an x-dependent g. For bands 1 and 2 use (5), for band 3 use (6). The strict margins are obtained with a+x<alpha jointly: 3x+a<=3alpha, 4x+2a<=4alpha, and w-x-a>=w-alpha. For example, the first numerator in (6), minus 14g, is bounded below by

    min_corner (4w-h-14 G) -4alpha -15eps -14delta,

since 4w-h-14G is a concave piecewise-affine function of K,s,u on each box, so its minimum occurs at a vertex. All high-theta margins (same order as (5)/(6)) are

    band 1: 363/100000, 811/12500, 16091/75000;
    band 2: 363/100000, 2961/12500, 16091/75000;
    band 3: 223/20000, 47/25000, 5491/37500.

Every one is strictly positive. We have a fixed saving min(delta,.00099) before the P^{o(1)} losses. In particular absorbing all modulus/conductor-frequency blocks, harmonic sums and divisor bounds into those losses proves (1) with eta0=1/100000. No effective threshold P0 was calculated.

## 6. Selberg square and normalization

For completeness, use the source square with squarefree weights supported on d<D_s=P^(lambda/2), lambda_1=1. For every prime ell>=D_s, the square (sum_(d|ell) lambda_d)^2=1, so it majorizes J except for at most O(D_s) smaller prime labels: each N-ell has at most three distinct prime factors >P^.5, hence bounded many ordered pairs. Expanding the square, its main quadratic norm is

    sum_(d,e) lambda_d lambda_e/[d,e] = sum_l phi(l) y_l²,
    y_l=sum_(l|d) lambda_d/d,     1=sum_l mu(l)y_l.

Choose y_l=mu(l)/(phi(l)G(D_s)), where G(D_s)=sum_(l<D_s) mu²(l)/phi(l). Cauchy gives the norm 1/G; inversion gives |lambda_d|<=1 for this optimizer since G(D_s) contains the compatible e m terms, e|d, gcd(m,d)=1, m<D_s/d, yielding a factor d/phi(d). The resulting LCM coefficients are <=3^omega(d)<=tau(d)^2 on the squarefree support. Apply (1) with B=2. As proved in the source, G(D_s)=log D_s+O(1) by absolute reciprocal-prime convolution. Thus the bound is X/G(D_s)+O(P^(1-eta0)+D_s), with main coefficient 2/lambda times H up to fixed smoothing loss and o(1). Sending epsilon_s to zero sufficiently slowly after P grows finishes (MIX) uniformly in N and the subsets and yields O_A(P/log^A P) for each fixed A. (Equivalently, a uniform diagonal selection of smoothings gives the displayed asymptotic.)

## 7. New quantitative exclusions relative to PR #154

In the original cap-26 field its insertion density in (u,s) is constant rho=.875/(.146*.119), supported on [.501,.647] x [1.295,1.414]. In the translated field rho=.866/(.1444*.1189), supported on [.501,.6454] x [1.291,1.4099]. The previous HM note used only a tiny common corner; its strict deficits were >.00007307 and >.00000633.

The genuine arithmetic cap (MIX) implies limiting measure density upper bound cap/(u(s-u)) on the above union of rectangles. Proof: cover any strict internal rectangle by O(log² P) prime dyads, use (MIX) with A sufficiently large to make summed additive errors negligible after normalization by m~P/log P, and use reciprocal-prime Riemann sums. The change (u,t)->(u,s) has Jacobian 1. The two prime bands are disjoint, hence no spurious factor two. Since N uniform, the conclusion holds at fixed height subsequences.

For each of the three bands and each field, intersect its support and our band, then trim .0001 from each coordinate endpoint. Denote the resulting box [xl,xh] x [yl,yh]. On each of these boxes u(s-u) is increasing in u,s (2xh<yl), so it is at least xl(yl-xl). The lower bound for integrated excess of insertion alone on this box is the exact rational

    (xh-xl)(yh-yl) [rho-cap/(xl(yl-xl))].

All six numbers are positive. Summing over the three disjoint boxes gives

    original:   166631053022260138358249/2715589425234917318555325
                = .061360915414... > .06136,
    translated: 360081152018894213495466563/6261669263519518268741249500
                = .057505616611... > .05750.

The companion script checks these strict inequalities exactly, along with all margin computations. They exclude both actual incidence fields if their specified uniform insertions are imposed; they do not rule out new distributions avoiding the bands. They also quantify missing mass on those fixed rectangles but do not assert a global cost reduction.

## 8. Bibliographic cross-transfer: Hughes / determinant geometry (negative scope test)

S. D. Hughes, [Two-point Chowla and multiplicative functions at shifted primes, arXiv:2612.15815v1](https://arxiv.org/html/2612.15815v1), Theorem 12 and section 2 estimate cofactor L1 sums for fixed nonzero shift nu, amplifier a built from one prime in each of many bands with a=x^{o(1)}, and ah-nu in a full dyadic interval. Section 8, Cauchy step and (8.1), explicitly leads to the determinant bmk-ars=nu(a-b). The position aggregation at (8.10)-(8.11) uses O(|nu|) adjacent slope intervals, and its major arcs immediately below (8.12) use moduli up to |nu| times a log-power. Fixed shift is essential in those arguments.

Reflecting the dyadic window to the moving short target 1<=N-ah<=P leads to a stronger elementary obstruction when choosing a small factor a<=A: if N>(A+1)P then h> P in that window. There is at most one admissible integer a for each h, so the cofactor L1 test becomes an exact sum of absolute values of individual original errors; it cannot provide cancellation between a's. In fact for h>P, b ell_a-a ell_b=N(b-a) forces a=b whenever both ell's = N-ah,N-bh lie in [1,P]. Thus the noncoprime diagonal, rather than the determinant off-diagonal graph, is the only possibility in that split. For the HM smaller prime u<=.647<K-1 this obstruction applies uniformly for large P, and also for Hughes subpolynomial a at the Wall II polynomially short window. Choosing a=r or a=qr avoids this particular sparseness if the respective exponent exceeds K-1, but violates the tiny-band hypothesis. No result from Hughes, whether formalized or not, has been used as a black box in this note. The working transfer above is genuinely different and survives the moving target because it bounds a congruence/error at one N, rather than extending Hughes's fixed-shift L1 theorem.

## 9. First remaining estimate / follow-up

The new mixed-product bound does not imply V_(16,rest)^+<=.296 without re-optimizing the full geometric joint deficit constraints. In particular (3) cannot yield a saving for balanced t<=h at small or moderate conductors (the branch (theta-t)/2-x is then nonnegative near x=0,theta=h). This is a precise remaining analytic limitation; a new method is needed there, or a stronger joint incidence restriction linking that uncovered region to the newly controlled bands. Costs MV+H++ 3.244 (3.121 conditional), F=3.008, threshold 7/6 remain as before. No proof by finite verification; Lean/lake not executable here. No APIs paid or rerun, no changes to campaign budget or workflow.

Coordinator cross-check: rederived mixed-product length QZ and all four branches of (3), inspected two conductor-preserving differences and the principal-integral subtraction, and independently ran the exact Fraction companion. All printed margin and deficit assertions pass. External mathematical review is still pending; no global cost or closure inferred. Current main and artifact unchanged; no paid reruns.
