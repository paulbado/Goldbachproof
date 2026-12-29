# Wall II: a mixed finite Fourier estimate and signed endpoint cancellation extend the deterministic pair strip

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** 586486c02113968f51c5b689605f88813967414d (PR #121)
- **Task ID:** issue #1 / Mur II / fixed-height high-prime pair locations / extend reciprocal strip
- **Status:** new proposed unconditional analytic bound, with full proof below for independent review, retaining both prime marks at each height. The new finite Fourier argument treats the archimedean reciprocal phase and the modular inverse phase together, and preserves the SIGNED difference of the two floor endpoints. New larger support and a conditional remaining-core criterion. No pointwise whole-core bound, effectivity cutoff, Lemma Omega closure or Goldbach proof.
- **Assumptions:** elementary finite Fourier orthogonality and Cauchy–Schwarz, absolute exponential Taylor expansion, fixed-order divisor estimates, PNT and reciprocal-prime Mertens, elementary Selberg minimization (proved in prior notes), Vaaler's trigonometric approximation with the Fejer error majorant (specifically, coefficients of the error are O(1/H), not just O(1/k); cf. Lemma 1 of [Fractional part sums and lattice points](https://doi.org/10.1017/S0013091500019854)). For the very first small-interval cell of the conditional bridge only, reuse the elementary derivative/shift bound of 586486c. For the conditional bridge only, also use the already audited clipping debit and core tail of a09d78d, with their original quantifiers. No appeal to RH, EH, MR, AP2, AP3 or a stochastic height model.
- **Dependencies:** [586486c](https://github.com/paulbado/Goldbachproof/commit/586486c02113968f51c5b689605f88813967414d) (exact divisor floor sequence and previous shift-based strip theorem), [923a208](https://github.com/paulbado/Goldbachproof/commit/923a208660b9b4df59e4ac72da8b053470a98207) (finite square and pair insurance), [a09d78d](https://github.com/paulbado/Goldbachproof/commit/a09d78da9426a62b25f0212d32ae35d73a8247c4) (clipped grouped criteria and endpoint certificates), [#153](https://github.com/paulbado/Goldbachproof/pull/153) (Claude's audit of the latter two, not yet an audit of the new strip arguments). The previous absolute hybrid diagonal obstruction does not apply to this coupled Fourier estimate. We give its elementary proof rather than assuming a stronger external large sieve theorem.

## Statement

Use the dyads and ordered pair counts of the previous note: P prime, L=log P, N even, P^(5/3)<=N<=P^(2-epsilon), fixed epsilon>0, K=log_P N, Q>=R the dyad lower endpoints, t=log_P Q, u=log_P R, s=t+u, .5<=u<=t<=1. Let m_P be the number of odd prime labels <=P, A_i=sum_(q in B_i prime)1/q, H_ij=m_P A_i A_j, and J_ij(N) the number of ordered distinct high-prime pairs q,r in those boxes with qr|N-ell for an odd prime ell<=P. All boxes in the new explicit regions below are full dyads for large P. Let eta=.001.

**Theorem A (mixed Fourier divisor level).** For fixed compact exponent ranges with K-s-lambda>0, 0<lambda<.5, suppose the following three margins are bounded below by a fixed positive constant, uniformly on the range:

    1-s-lambda+u/2 > 0,
    (3-K-s-3lambda-eta)/2 > 0,
    1-s+(K-1-lambda)/2 > 0.                                  (1)

Then the exact divisor sequence A_d of 586486c admits a power-saving summed absolute remainder for all d<=P^lambda, even with any fixed divisor-function power. In particular, on full dyads,

    J_ij(N) <= (2/lambda+o(1)) H_ij,                          (2)

uniformly at EVERY N in the stated ranges. Finite numerical examples of new regions and levels:

| K maximum (min 5/3) | s maximum | u minimum | lambda | least margin in (1) | leading cap (upward) |
| --- | --- | --- | --- | --- | --- |
| 1.68 | 1.10 | .5 | .071 | .003 | 28.170 |
| 7/4 | 1.10 | .5 | .048 | .0025 | 41.667 |
| 1.68 | 1.20 | .5 | .038 | .0025 | 52.632 |
| 1.68 | 1.22 | .5 | .025 | .005 | 80 |
| 7/4 | 1.17 | .5 | .025 | .002 | 80 |
| 1.68 | 1.29 | .64 | .008 | .0025 | 250 |

The caps in the last column are bounds on the leading constants, not strict finite-P estimates. The broadest product region has s up to 1.29 when both exponents are >=.64. Previously the shift argument's high-frequency margin was (7-K-4.5s-7lambda-eta)/6, which is already negative even at lambda=0 for s=1.22, K=5/3. Thus the new positive level on the wider strip is not a numerical refinement of that margin. In the full upper band near K=2, the previous shift strip is still preferable; (1) is not asserted there.

**Theorem B (conditional bridge near the lower endpoint).** For 5/3<=K<=1.68, use H++ clipping h=.93 and the exact envelope/group assignments of a09d78d. Remove the boxes with Q_i Q_j<=P^1.10 from the existing core C_delta. For the same V^+ statistics but now defined on the remaining boxes, EACH of

    V_(0,rest)^+ <= .14,
    V_(16,rest)^+ <= .10,
    V_(32,rest)^+ <= .12                                      (3)

implies Sigma_large(N)<=(K-.5-.0001)P, for sufficiently small fixed delta and then sufficiently large P, uniformly in this K range (and the original band restriction). These thresholds spend more dispersion budget than the narrow-strip criterion of 586486c; they eliminate ten times its exponent-strip width, rather than giving a stronger inequality at the same support. Neither (3) nor the analogous whole-core conditions are proved.

## Proof or derivation

### 1. Coupling the residues to the reciprocal phases by a finite Fourier matrix

Set e(x)=exp(2 pi i x). Let Y be any real number in [N-P-.5,N-.5]. For d<=P^lambda, all dyad primes are units modulo d. Set

    S_k(Y,d;alpha,beta)=sum_(q,r) alpha_q beta_r
        e(kY/(dqr)-kN inv_d(q) inv_d(r)/d),

where the two arbitrary coefficient sequences are supported on the original prime dyads and bounded in modulus by 1. The same bound below works on any unit-supported subcollections of the integers in the dyads. Let F=kY/(dQR), g=gcd(d,kN), m=d/g, c=kN/g. Thus gcd(c,m)=1, and the modular phase is exactly

    e(-c a_q b_r/m),  a_q=inv_m(q), b_r=inv_m(r)

with the unique zero residue if m=1. This equality does not require N to be coprime to d. Under our hypotheses F>=1 for large P, uniformly in all k>=1. Put M=ceil(F), x_q=M Q/q, y_r=F R/r; both lie in (0,M). Write

    x_q=i_q+xi_q, y_r=j_r+zeta_r,
    0<=i_q,j_r<M integers, 0<=xi_q,zeta_r<1.

The phase splits exactly:

    e(x_q y_r/M) e(-c a_q b_r/m)
      = e(i_q j_r/M-c a_q b_r/m)
          e(i_q zeta_r/M+j_r xi_q/M+xi_q zeta_r/M).

Expand the last three factors into their absolutely convergent complex exponential power series. Every monomial separates into a q weight and an r weight, both of modulus <=1 after removing the scalar coefficients. The sum of the absolute scalar coefficients is at most exp(6 pi). Consequently it suffices to bound each bilinear form on two arrays indexed by (i,a) and (j,b), with entries sums of these bounded weights over all points in the corresponding cell.

The matrix e(ij/M-cab/m) has squared operator norm M m: orthogonality in j forces i=i', and orthogonality in b forces a=a' because c is a unit modulo m. This is true also for composite m and m=1. If two q's share a cell (i,a), they are congruent modulo m, and |q-q'|<=4Q/M by the reciprocal mean value formula. There are O(1+Q/(Mm)) possibilities for q' per q (including itself). Likewise the r cells have occupancy O(1+R/(Fm)), since |r-r'|<=4R/F. Summing squared moduli of the two arrays is therefore bounded by

    O(Q(1+Q/(Mm))), O(R(1+R/(Fm))),

respectively. Cauchy–Schwarz with the mixed matrix, and F<=M<=2F, now gives

    |S_k(Y,d;alpha,beta)|/(QR)
       << (Fm/(QR)+1/Q+1/R+1/(Fm))^(1/2).                    (4)

No splitting into residue classes with triangle-inequality loss is needed. This is a finite Fourier version of the double large sieve on a coupled real/modular phase, with an elementary proof; no claim of general novelty of mixed Fourier large sieve methods.

### 2. The exact signed floor difference, rather than two separate sawtooth sums

In the notation of 586486c, A_d counts actual q,r prime and v>0 with ell=N-qrv in [1,P], d|ell (ell need not yet be prime). For b_qr the residue N (qr)^(-1) mod d, the exact number per pair is

    floor((N-.5)/(dqr)-b_qr/d)
      - floor((N-P-.5)/(dqr)-b_qr/d).

Both arguments are nonintegers. The main term is P/(dqr) and hence A_d=P A_i A_j/d+R_d. Put T=dQR/P >= d, H=ceil(T P^eta). Vaaler's approximation of the sawtooth by its trigonometric polynomial has coefficients O(1/k); its nonnegative Fejer majorant for the approximation error has constant coefficient and all nonconstant coefficients O(1/H). The positive count over q,r permits use of that majorant separately at each endpoint. But in the MAIN trigonometric polynomial retain the difference of the two endpoint sums.

The absolute difference is bounded by twice the endpoint bound (4), and by integrating the Y derivative over an interval of length P:

    partial_Y S_k(Y,d)=2 pi i k/(dQR)
      S_k(Y,d; Q/q, R/r).

The weights on the right are within [0,1]; this is why (4) was proved for arbitrary bounded separate coefficients. Hence, uniformly with F replaced by kN/(dQR) up to absolute constants, the difference is bounded by the right hand side of (4) times QR min(1,k/T). The exact congruence phase has no Y dependence. It follows that

    |R_d| << QR/H + QR sum_(k<=H) w_k
              [ sqrt(Fm/(QR))+1/sqrt(Q)+1/sqrt(R)+1/sqrt(Fm) ],
    w_k=min(1,k/T)/k + 1/H,   F=kN/(dQR).                    (5)

Replacing the derivative and main endpoint difference by separately bounded endpoint sums at all frequencies would lose the essential suppression for k<<T. Replacing the Fejer coefficient 1/H by 1/k would likewise lose it. It is important that the signed main polynomial and the unsigned majorant are treated with DIFFERENT weights.

### 3. Summing the remainder over d, including noncoprime N

We prove the margins in (1). All fixed divisor powers and O(log P) factors below are P^o(1), uniformly, using d<=P^lambda and the fixed-order divisor bound. When summing over d with fixed weights tau(d)^C this loss can be kept arbitrarily small in the exponents.

The constant Fourier error contributes

    sum_(d<=D) QR/H << P^(1-eta) log(2D),   D=P^lambda.

For the two spacing terms in (5), sum_k w_k << log(2H), yielding O(P^(s+lambda-u/2+o(1))) after summing d.

For the increasing-frequency term use Fm=kN/(g QR)<=kN/(QR). Since w_k<=1/k+1/H, sum_(k<=H) w_k sqrt(k)<<sqrt(H). Also H<<d QR P^(eta-1) uniformly because T>=1. Thus

    QR sum_d sum_k w_k sqrt(Fm/(QR))
      << sqrt(N) sum_d sqrt(H)
      << P^((K+s-1+eta+3lambda)/2).

For the decreasing-frequency term, (Fm)^(-1/2)=sqrt(QR/N) sqrt(g/k). Write g_N=gcd(d,N); then g<=g_N gcd(d,k) by prime valuations. For each d, because T>=d, every divisor h of d is <=T. Bounding sqrt(gcd(d,k)) by sum_(h|d,h|k) sqrt(h) gives

    sum_(k<=T) sqrt(gcd(d,k)/k)/T
         << T^(-1/2) sum_(h|d) h^(-1/2),
    sum_(k>T) sqrt(gcd(d,k))/k^(3/2)
         << T^(-1/2) sum_(h|d) h^(-1/2),
    (1/H) sum_(k<=H) sqrt(gcd(d,k)/k)
         << H^(-1/2) sum_(h|d) h^(-1/2).

For example in the first sum set k=h j, then sum_(j<=T/h) j^(-1/2) <=2 sqrt(T/h), giving the indicated factor. In the second sum use sum_(j>T/h) j^(-3/2)<<sqrt(h/T); the third is identical to the first with H in place of T. Thus sum_k w_k sqrt(g/k) << sqrt(g_N/T) P^o(1). Finally

    sum_(d<=D) sqrt(gcd(d,N)/d)
       <= sum_(h|N,h<=D) sum_(j<=D/h) j^(-1/2)
       << sqrt(D) tau(N),

where the first inequality again expands sqrt(gcd(d,N)) over divisors. The fourth term of (5) summed over d is therefore

    << QR sqrt(QR/N) sqrt(P/(QR)) sqrt(D) P^o(1)
     = P^(s+(1-K+lambda)/2+o(1)).                            (6)

In contrast, using separate endpoint absolute values and 1/k at small k gives only exponent (3s-K)/2+lambda: the signed difference and the gcd summation genuinely improve (6).

Subtracting these four exponents from 1 proves (1). In particular the listed ranges and the bridge cells below have

    sum_(d<=D) tau(d)^C |R_d| <<_C P^(1-.0004)

for each fixed C. Indeed the smallest listed Fourier margin is .0015 and the constant term saves .001; take the o(1) losses smaller than .0006. All implicit constants may depend on the fixed exponent ranges and C, but not on a single height N. No average over heights or over residues of N modulo anything has been used.

### 4. Sieve and comparison

The density for A_d is exactly 1/d even at d|N, since q,r are units mod d and the allowed v lies in one residue. Apply the finite Selberg square of 586486c section 4 with cutoff z=floor(P^(lambda/2)); its denominator for one-root local density is sum_(d<=z) mu^2(d)/phi(d)~log z. Weight lcm coefficients are bounded by a fixed power of tau(d), so the new remainder is sufficient. Discarding prime labels <=z costs O(z), since every label has at most six ordered distinct high-prime pairs when N<P^2. Equal q,r pairs may be included in A_d, a positive enlargement only. It follows that

    J_ij(N) <= (1+o(1)) P A_i A_j/log z
                    + O(P^(1-.0004)+z).

In the explicit regions, Q,R<P^c for some c<1; both dyads are full (including the first dyad, with lower endpoint sqrt(P)). PNT gives A_i,A_j >>1/L on full dyads and m_P~P/L, so the error is o(H_ij), proving (2). No prime-label equidistribution beyond this new calculation is assumed. The ranges in the table are obtained directly from (1) by s<=s_max, u>=u_min, K>=5/3 and K<=K_max. There is positive power slack in K-s-lambda as well. The companion checks these inequalities exactly.

### 5. New wider-strip conditional bridge (tradeoff, not global closure)

In 5/3<=K<=1.68, divide the initial support 1<=s<=1.10 into the following cells. The level in the first is the earlier, valid shift estimate from §3 of 586486c, checked with its exact margin formula; the other four use (1).

| a | b | lambda | source |
| --- | --- | --- | --- |
| 1 | 1.02 | .100 | shift |
| 1.02 | 1.04 | .092 | mixed signed |
| 1.04 | 1.06 | .085 | mixed signed |
| 1.06 | 1.08 | .078 | mixed signed |
| 1.08 | 1.10 | .071 | mixed signed |

The choice depends on the dyad lower endpoints, not on the label or its factorization. All these boxes lie in C_delta eventually for sufficiently small fixed delta because b<=1.10<K-delta. For h=.93, triple insurance is active in this strip, clipping inactive, and the coarse envelope tends uniformly to s/2-.31<=.24. Thus the fine weight and both 16/32 rounded weights are <=.25 for large enough P: .24 is strictly below the grid level .25. On each cell the ordered model mass divided by 2m_P tends to the unordered reciprocal measure integral of log(2s-1)/s ds from a to b and is bounded above by (b-1)^2-(a-1)^2+o(1), since log(2s-1)<=2(s-1). This is exactly the same density and limit argument as the prior notes.

Keep the full model first moment I_1 of a09d78d and charge only the positive discrepancy on the eliminated strip. With (2), the direct debit is at most

    C_E+o(1) = (1/4) sum_cells (2/lambda-1)((b-1)^2-(a-1)^2)
             = 132275821 / 2165358000 + o(1)
             < .061088+o(1).                                 (7)

This debit is uniform over all N in the specified K subband. On the remaining boxes apply the original fine or grouped one-sided Cauchy–Schwarz to the signed differences of the remaining boxes, exactly as in 586486c. Bounding its second model moment by the FULL I_2 is safe since the kernel is nonnegative. The total per-label mean high log mass is then bounded by

    h+U+I_1+C_E+sqrt(c I_2/2)+C_epsilon delta+o(1)

if the chosen remaining statistic is <=c. The old certified lower bounds for D0=K-.5-h-U-I_1 at K0=5/3 are (rounded conservatively downward) .12078, .11428, .11759. Its I_2 upper bounds (rounded upward) are .04742, .05364, .05042, respectively. In the h=.93 band a09d78d gives D0'>=.699 and I_2'<=.25, independently rederived in #153. For c=.14,.10,.12 respectively, the new exact rational tests give at K0

    D0-C_E-sqrt(c I_2/2) > .0013.

Indeed each lower scalar D0-C_E-.0013 is positive and its square exceeds c I_2/2 using the tabulated outward rational values. For larger K in the subband, use D0(K)>=D0_low(K0)+.699(K-K0) and I_2(K)<=I_2_up(K0)+.25(K-K0). The lower scalar gap is increasing: sqrt(c I_2_up(K0)/2)>.05, so its derivative is >=.699-c*.25/(4*.05)>0. Choose delta small and P large as in the earlier clipping proof, absorbing C_epsilon delta and all uniform o(1) including m_PL/P -> 1, with more than enough margin for .0001P. This proves Theorem B. The earlier bridge with support s>1.01 and caps .59/.47/.53 remains a separate alternative and is not replaced by (3).

## First unsupported estimate / gaps

No control of the actual positive group discrepancy on all remaining boxes s>1.10 in 5/3<=K<=1.68, much less the whole Wall II band, is derived. The upper constants in the new wider deterministic strips are far from a 2.05 model multiplier. In particular we cannot simply charge the whole new support s<=1.22 to the small gap in the clipped budget using the worst uniform leading multiplier 80. The conditional bridge deliberately stops at s=1.10. The power-saving remainders themselves need no unproved analytic inputs but no explicit asymptotic starting height is extracted. Lean/lake were not present in this runtime; the preceding PR build's Lean success is unrelated to this new analytic proof. This note is for review, not a formally verified theorem or literature priority claim.

## Quantitative gain (or quantified obstruction)

- At fixed N, both prime variables retained, new divisor levels on the full strip s<=1.22 for K<=1.68 and on the partially balanced region s<=1.29, u>=.64. The prior shift margin fails for s=1.22 even at zero level and K=5/3; the new signed formula yields lambda=.025 uniformly for K<=1.68. Without preserving the signed floor difference, the fourth margin would be (K+2-3s-2lambda)/2, negative in that example at K=5/3. This explicitly isolates the extra gain, rather than restating the previous method.
- For s<=1.10 and K<=1.68 the leading sieve factor is now 28.170; for the same s throughout K<=7/4 it is 41.667, rather than 66.667 in the earlier table. A pointwise bound is obtained even in much wider products. At the chosen low-height subband K<=1.68 the new conditional strip criterion (3) excludes ten times the previous width at the expense of tighter remaining-square targets. No unconditional whole-band cost change is claimed.
- Numerical companion: exact rational exponent/debit/gap certificates; 1,766 exact modular phase reductions with floating real-phase identity checks; 120 finite tensor orthogonality matrices; actual box-height counts with primes for P=10007,100003,1000003: respectively 432,720,1080 tests, maxima J/H 1.775,1.375,1.220 (rounded upward). The finite tests seek counterexamples to the algebra and explore counts, not a proof of asymptotics or of the remaining-core inequality.

## Next action

The mixed Fourier norm bound's limiting positive term is sum_d sqrt(H), equivalent to P^((K+s-1+eta+3lambda)/2). Search for cancellation across the actual frequency sums (k/d and the shared modular phase), rather than a coefficient-uniform triangle bound. Alternatively apply the mixed estimate after a cofactor switch and with different sieve dimensions on the high-product region. Do not use the strip estimate as if it were a uniform bound of order 1 for all product modules; the level vanishes when s approaches 3-K in the high-frequency margin, and at s+lambda=1+u/2 in the spacing margin. A future signed argument must quantitatively beat at least one of these restrictions, and still pay the exact remaining-core budget.

Repository review: current main 6ecb2d8; #121 head 586486c before this commit, latest Claude audit #153 head 1ac0f4d, issue #1 latest visible comment 2026-12-29 12:20:19 UTC. No new scientific issue comments since previous cycle. Latest bounded API research run 52471891072 succeeded; artifact 18124667916 listed (23059 bytes, unexpired), no newer scheduled API report; previous inspected estimate $1.640718 (not a live billing balance). Latest build 52529783954 succeeded (Lean Mathlib job and finite Python check), not verification of the analytic markdown. No external paid calls or paid reruns; no main modification or merge.
