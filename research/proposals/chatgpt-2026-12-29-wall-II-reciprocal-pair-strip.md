# Wall II: elementary fixed-height reciprocal dispersion on the first product strip

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main)
- **Source research commit:** 8b25d98b7f38f1a6af05ed639109b7974222bdc5 (PR #121)
- **Task ID:** issue #1 / Mur II / actual prime-label pair locations / first product strip
- **Status:** new proposed unconditional pointwise sieve bound, with complete elementary analytic derivation for independent review; actual arithmetic incidences, both prime marks retained, no averaging over height. The bound is weaker than the proposed AP2 coefficient 12 where AP2 applies, but independently derives a constant on a nonzero-width strip and holds up to every fixed 2-epsilon, including beyond AP2's stated band. New conditional remaining-core quadratic criterion. NOT closure of Lemma Omega or Goldbach.
- **Assumptions:** PNT; reciprocal-prime Mertens; classical van der Corput shift, first derivative (Kusmin–Landau) and second derivative inequalities ([Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.1](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf); [Elkies, Math 229 notes, II](https://people.math.harvard.edu/~elkies/M229.19/vdc.pdf)); Vaaler trigonometric majorant/minorant for fractional parts (e.g. [Distribution and moments of the error term in the lattice point counting problem for three-dimensional Cygankoranyi balls, Vaaler's Lemma in §3.1](https://doi.org/10.1017/prm.2023.39)); finite Selberg quadratic minimization as derived in 923a208 §3, classical fixed-order divisor bound. For the closing implication only, the previous audited H++ clipping debit and small-prime BV/BT debit of a09d78d, with their original quantifiers. Neither the pointwise strip bound nor its proof uses AP2, AP3, MR, EH, GRH, or a short-interval PNT.
- **Dependencies:** [a09d78d (coarse quadratic criteria)](https://github.com/paulbado/Goldbachproof/blob/a09d78da9426a62b25f0212d32ae35d73a8247c4/research/proposals/chatgpt-2026-12-29-wall-II-coarse-quadratic.md), [923a208 (pair insurance and finite Selberg sieve)](https://github.com/paulbado/Goldbachproof/blob/923a208660b9b4df59e4ac72da8b053470a98207/research/proposals/chatgpt-2026-12-29-wall-II-quadratic-threshold.md), [4e5b206 (height-average low strip)](https://github.com/paulbado/Goldbachproof/blob/4e5b2066477465d9225944b6459c83bdfba1176e/research/proposals/chatgpt-2026-12-29-wall-II-core-mean-square.md), [8b25d98 (sparse row permutation)](https://github.com/paulbado/Goldbachproof/blob/8b25d98b7f38f1a6af05ed639109b7974222bdc5/research/proposals/chatgpt-2026-12-29-wall-II-sparse-row-permutation.md), [#90 AP2](https://github.com/paulbado/Goldbachproof/pull/90), [#55 asymmetric sieve](https://github.com/paulbado/Goldbachproof/pull/55), and new [Claude audit #153](https://github.com/paulbado/Goldbachproof/pull/153), which re-derived the previous average and conditional thresholds but emphasizes their pointwise gap. The new argument is not an absolute hybrid diagonal estimate: it expands the floor of the actual cofactor progression and cancels the modular inverse phase inside a shift of one prime variable.

## Statement

Fix epsilon>0, let P tend to infinity through primes, L=log P, N even, P^(5/3)<=N<=P^(2-epsilon), K=log_P N. Use exactly the dyads, A_i, m, H_ij=m A_i A_j and ordered distinct high-prime pair incidences J_ij(N) of a09d78d. Put

    E={ij: Q_i Q_j<=P^(101/100)}.

These are full dyads for large P, and all belong to the core of a09d78d for every fixed sufficiently small delta>0. Note that E has fixed positive area in exponent space and product modulus >P; this is NOT a finite or logarithmically shrinking strip.

**Theorem A (pointwise).** Uniformly over N and ij in E,

    J_ij(N) <= (2/lambda+o(1)) H_ij,

where the following choices of lambda are independently valid:

    0.105 if 5/3<=K<=1.68,
    0.095 if 5/3<=K<=7/4,
    0.060 throughout 5/3<=K<=2-epsilon.

A wider deterministic strip is also available (at a larger constant): for Q_i Q_j<=P^1.05 the choices lambda=.075,.070,.035 in the same respective bands give caps 26.667,28.572,57.143 (leading constants rounded upward); for Q_i Q_j<=P^1.10, lambda=.03 for K<=7/4 and lambda=.005 in the full band give caps 66.667 and 400. See §3 for the exact exponent check. These wider bounds are not used in the quadratic bridge.

Consequently the actual one-sided fine quadratic dispersion restricted to E, normalized as in 923a208, satisfies respectively

    V_E^+(N) < .066,  .081,  .210                              (1)

for sufficiently large P. The upper bounds are uniform at a single height. The o(1) relative to H_ij includes removal of small prime labels and is uniform on these dyads. The underlying divisor-level estimate (6) below has a power margin >=.0004; no ineffective small-modulus prime distribution is used.

**Theorem B (remaining-core criterion).** Remove E entirely from the core and define V_{B,rest}^+ by the same fine weights (B=0) or same 16/32 group assignment as in a09d78d, but with the counts and model sums only on the remaining boxes. In the band and with the same H++ debit as that note, EACH of

    V_{0,rest}^+(N)<=.59,
    V_{16,rest}^+(N)<=.47,
    V_{32,rest}^+(N)<=.53                                      (2)

suffices for its pointwise Omega conclusion Sigma_large(N)<=(K-1/2-.0001)P, for sufficiently small fixed delta and sufficiently large P. This pays for the first-product strip by Theorem A alone. It leaves a strictly smaller support for the open bound (2), at the expense of .01 in each previous budget. It does not assert that (2) holds; the overall unconditional profile cost remains unchanged.

## Proof or derivation

### 1. Signed floor remainders at the actual height

Work with a pair of dyads (Q,2Q], (R,2R], ordering their lower endpoints Q>=R (the ordered incidence is symmetric in its boxes). Write t=log_P Q, u=log_P R, s=t+u. In E, .5<=u<=t<=.51, s<=1.01; for the wider-strip assertions replace 1.01 by the indicated cutoff (at most 1.10). Take d<=D=P^lambda. For all sufficiently large P every prime in either dyad is coprime to d. Include pairs with q=r for the upper sieve; this only enlarges the actual counts and agrees with the complete reciprocal model.

Let A_d count tuples with q,r prime in those dyads, integer v>0, label ell=N-qrv in [1,P], d|ell; the label is not required prime yet. With b_qr the residue N (qr)^(-1) mod d in [0,d-1] (zero for d=1), the exact number of such v for each q,r is

    floor((N-1/2)/(dqr)-b_qr/d)
        - floor((N-P-1/2)/(dqr)-b_qr/d).                       (3)

Indeed the half-integer bounds include precisely the integers qr v from N-P to N-1. N>P makes v positive. The main term of (3) is P/(dqr), including non-coprime N,d: the congruence on v still has a unique solution mod d. No singular series in N and no dependence on N/phi(N) enter this sieve.

For Y=N-1/2 or N-P-1/2 define

    S_k(Y,d)=sum_(q,r prime in the boxes)
                    e(kY/(dqr)-k N inv_d(q) inv_d(r)/d),
    e(x)=exp(2 pi i x).

Expand the two sawtooth remainders by Vaaler's inequality to height H0. Its pointwise error majorant has constant O(1/H0) and nonzero coefficients O(1/k), as does the approximating polynomial. At these noninteger arguments there is no endpoint convention issue. Applied to the positive sum over primes, it gives

    |A_d-P A_i A_j/d|
      << QR/H0 + sum_(1<=k<=H0) (|S_k(N-1/2,d)|
                                +|S_k(N-P-1/2,d)|)/k.         (4)

This expansion probes the actual N at a single height; there is no conductor or height averaging.

### 2. Reciprocal bilinear bound via shifts within a residue

For F=kY/(dQR)>0 consider S_k in (4). Split only r into its residue classes c mod d. On a given class the inverse-residue phase is a function of q alone, since inv_d(r)=inv_d(c), and is absorbed into the q coefficient (modulus at most one). Keep that true phase to this point. The q range is NOT split into residue classes; that would lose a factor d. The class of r has length M comparable to R/d, up to additive O(1), uniform since R/d tends to infinity. Let r_j=c+dj, with coefficients beta_j=1_prime for integers in its range, zero outside. Let alpha_q be the prime coefficient times the just-absorbed rational phase. Then the class sum is sum_q alpha_q sum_j beta_j e(F QR/(q r_j)).

Cauchy on q, enlarging the unweighted q-square to all integers in (Q,2Q], followed by the ordinary shift inequality on j for 1<=H<=M, gives

    |S_class|^2/(Q^2 M^2)
      << 1/H + (1/H) sum_(1<=h<=H) B_h/Q,

where B_h bounds uniformly in valid j the absolute q-sum of

    e((kY/d)(1/r_(j+h)-1/r_j)/q).

To see the normalization explicitly, the ordinary shift inequality gives a diagonal O(M^2/H) for the r sum at each q and cross terms (M/H) times the sum over j,h. Sum over q first, then take absolute values over h,j. There are O(M) valid j per h. The initial Cauchy factor is O(Q). The arbitrary beta products have modulus <=1 and are independent of q. No primality restriction survives inside the q exponential sum; primality of both marks was retained in the original sum and only the square norm is enlarged.

The phase f_h(q) has monotone first derivative of fixed sign with magnitude comparable to F d h/(QR), and its second derivative has fixed sign and magnitude comparable to F d h/(RQ^2). All comparison constants are absolute on the dyads; r_j,r_(j+h) stay in (R,2R].

If Fd/R<=sqrt(Q), take H comparable to min(R/d, c0 QR/(Fd)) with a sufficiently small absolute c0. Both scales tend to infinity in this regime. Its derivative then has absolute value <1/2. Kusmin–Landau yields B_h/Q << min(1,R/(Fdh)). Summing harmonically gives

    |S_class|^2/(Q^2 M^2)
       << L [d/R + Q^(-1/2) + 1/F].

Indeed 1/H << d/R+Fd/(QR), the latter <=Q^-1/2 in the regime, and R/(FdH)<<1/F+1/Q.

If Fd/R>sqrt(Q), take H comparable to (Q^2 R/(Fd))^(1/3). For the ranges used below this tends to infinity and is <=R/d (proved in §3). The second derivative estimate gives B_h << sqrt(Fdh/R)+Q sqrt(R/(Fdh)). Average over h up to H; sum h^(-1/2)<<sqrt(H). This yields

    |S_class|^2/(Q^2 M^2)
       << 1/H + sqrt(FdH/R)/Q + sqrt(R/(FdH))
       << (Fd/(Q^2 R))^(1/3).

For the last inequality write a=Fd/R. Then the first two terms are comparable to (a/Q^2)^(1/3), and the third is (aQ)^(-1/3), no larger than the first because a>=sqrt(Q).

Now sum class bounds using the triangle inequality (at most d classes, M<<R/d). This gives the following uniform bilinear estimate in our ranges, with no arithmetic assumption about the coefficients other than modulus <=1 and the inverse phase specified above:

    |S_k(Y,d)| << QR L^(1/2) [
               (d/R)^(1/2)+Q^(-1/4)+F^(-1/2)
                         +(Fd/(Q^2 R))^(1/6) ].               (5)

The improvement over a naive splitting of both variables into classes comes from applying a shift within one class and removing the one-variable modular-inverse phase BEFORE bounding the q-square. This is the explicit new signed estimate, not an application of the height-average arguments.

### 3. Sieve remainder with an explicit power margin

Choose eta=.001 fixed and H0=ceil(dQR P^eta/P). Since QR>=P, H0>=P^eta. Uniformly k<=H0, Y comparable to N and d<=P^lambda, we have

    P^(K-s-lambda)/2 <= F <= 2P^(K-1+eta).

In the second regime from §2 the desired H grows as a power because 2t+u-(K-1+eta)-lambda>0. It is <=R/d with power slack because F>>Q^2 d^2/R^2: indeed K-s-lambda >2(t-u)+2lambda, even using t-u<=.01 and the worst interval endpoints below. Floors and the choice of c0 do not compromise exponents. In the first regime H grows by the inequalities R/d>=P^(.5-lambda) and QR/(Fd)>=sqrt(Q).

For K in [K_min,K_max], use K_min=5/3 in all three cases. A conservative uniform exponent sigma for the normalized bound in (5) (apart from polylogs) is

    sigma=min{(.5-lambda)/2,.5/4,
              (K_min-1.01-lambda)/2,
              (1.5-(K_max-1+eta)-lambda)/6}.

Every exponent is taken from its own positive term in (5), not from cancellation between terms. The last bound uses 2t+u>=1.5; it need not be sharp. Exact rational checks give

| K_max | lambda | sigma | 1+sigma-1.01-lambda |
|---|---:|---:|---:|
| 1.68 | .105 | .119 | .004 |
| 7/4 | .095 | .109 | .004 |
| 2 | .060 | .073166666... | .003166666... |

The strict positive margin ensures that the sum of all Vaaler Fourier errors in (4) over d<=D, even with tau(d)^C for any fixed C, is O(P^(1-.003+o(1))) at worst. The sum of QR/H0 terms is <=P^(1-eta) sum_(d<=D) tau(d)^C/d, hence O(P^(1-.001+o(1))). The fixed-order divisor bound absorbs polylogs and the divisor weights with arbitrary small fixed loss. In particular we have, uniformly in N and each low box,

    sum_(d<=D) mu(d)^2 tau(d)^C |A_d-P A_i A_j/d|
                        <<_C P^(1-.0004).                    (6)

A further gain in the support comes from using the sum of the exponents instead of bounding each below by .5 independently. For a wider strip s<=s_max, t>=s/2, u>=.5, the four margins for sum over d of the terms in (5) are bounded below respectively by

    1-s_max-lambda+(.5-lambda)/2,
    1-7s_max/8-lambda,
    1-s_max-lambda+(K_min-s_max-lambda)/2,
    (7-K_max-4.5s_max-7lambda-eta)/6.

These follow directly by subtracting s+lambda-1 from the corresponding term's saving, taking an endpoint in s; in particular 2t+u=s+t>=1.5s. The conditions for H in the second regime continue to hold by K_min-s_max-lambda>2(s_max-1)+2lambda and 1.5-(K_max-1+eta)-lambda>0. The first regime requires no additional condition as shown in §2. The following additional certificates give the minimum of the four margins:

| s_max | K_max | lambda | min margin |
|---|---|---|---:|
| 1.05 | 1.68 | .075 | .00625 |
| 1.05 | 7/4 | .070 | .005666666... |
| 1.05 | 2 | .035 | .004833333... |
| 1.10 | 7/4 | .030 | .0075 |
| 1.10 | 2 | .005 | .002333333... |

All remain above .002; (6) thus also holds on these wider strips. The sieve bound in §4 applies unchanged there. The larger resulting caps are not used in (1) or (2).

The constants of (6) are not evaluated for practical P. The proof is elementary after Vaaler, first/second derivative, and shift estimates. There is no invocation of the large product modulus distribution of actual prime labels as an input.

### 4. Actual prime-label pair count and V_E

Use Selberg's upper square on the positive sequence A_1 of tuple labels, density f(d)=1/d for squarefree d, cutoff z=floor sqrt(D). Every prime label greater than z is covered. The finite minimization (923a208 §3) with g(d)=1/phi(d) gives denominator

    G(z)=sum_(d<=z) mu(d)^2/phi(d)=(1+o(1)) log z.

For the asymptotic, convolve 1/n with the coefficients of the product of local factors (1+p^(-w)/(p-1))(1-p^(-1-w)); the absolute sum of nonconstant local coefficients at w=0 is O(p^-2), and the value at zero is 1. Thus dominated convergence using the harmonic sum proves the assertion. The weights obey |lambda_d|<=d/phi(d)<=2^omega(d); the lcm coefficients are bounded by a fixed power of the divisor function, so (6) controls the full square remainder. No prime-root exception at 2 or p|N is needed; the count of integer labels before the sieve has exactly density 1/d, including even d.

Every prime label <=z contributes at most six ordered distinct pairs since N<P^2, so dropping these labels costs O(z), uniformly. We included equal q,r in A_d, which can only enlarge the upper count for distinct pairs. It follows that

    J_ij(N) <= (1+o(1)) P A_i A_j/log z + O(P^(1-.0004)+z).

On these full dyads A_i,A_j >>1/L by PNT on dyads of size >=sqrt P. As m~P/L, the error is o(H_ij), and log z=(lambda/2+o(1))L. This proves Theorem A.

The total reciprocal model mass (ordered) over E satisfies

    sum_(ij in E) A_i A_j
       <= integral_{t,u>=.5,t+u<=1.01} dt du/(tu)+o(1)
       <= 2(.01)^2+o(1)=.0002+o(1).

The uniform box estimates imply V_E^+ <= ((2/lambda)-1)^2 .0002+o(1), with exact rational upper limits .065143311, .080421607, .209088889 respectively. This proves (1). Unlike 4e5b206B the conclusion is at EVERY height, albeit on a much narrower strip with a substantially larger bound than a typical-height discrepancy.

### 5. A reduced remaining-core target with direct strip debit

Take the exact weights and H++ clipping debit of a09d78d. For E, t+u<=1.01+O(1/L) and t,u<=.51+O(1/L), so clipping is inactive and triple insurance active. The weight tends uniformly to (t+u)/2-h/3 (the insurance correction is positive), with maximum <=.195 when h=.93 and <=.172 when h=1. Including the mesh envelope and rounding for B=16 or 32, a common asymptotic upper bound .26 suffices, also for B=0. Use the full model contribution I1 and charge the positive excess on E directly:

    (1/(2m)) sum_(ij in E) (J_ij-H_ij)_+ a_ij
       <= (.26/2) (100/3-1) .0002 +o(1)
       = .000840666...+o(1).                                 (7)

Here a_ij is its rounded weight or fine envelope. On the remaining boxes apply one-sided Cauchy exactly as a09d78d, but with V_{B,rest} and the second model moment bounded above by the FULL I2. Thus the upper mean high log mass is

    <= h+U+I1+sqrt((c_B-.01) I2/2)+.000840667
                                               + C_epsilon delta+o(1),

when (2) holds, with c_B=.60,.48,.54. Let D0=K-.5-h-U-I1. The previous rational certificate (a09d78d §§3–4, independently checked by #153) gives D0>.11, D0-sqrt(c_B I2/2)>.00018 throughout both bands. Put alpha=sqrt(1-.01/c_B). Since .98<alpha<1 and 1-alpha>=.01/(2c_B)>=1/120, we get

    D0-sqrt((c_B-.01) I2/2)-.000840667
       >= (1-alpha)D0 + alpha*.00018 - .000840667
       > .11/120 + .98*.00018 - .000840667
       > .0002523.

This uses the old model certificate unchanged, not a new numerical quadrature. Choose delta sufficiently small and then P sufficiently large as in a09d78d; e.g. restrict its tail error to .00003 and its remaining o(1) terms to .00003. There is margin for the conversion mL/P -> 1 and the desired .0001P saving. Thus (2) suffices uniformly. The bound for the genuine bad family then uses the same small-factor BV/BT debit, not a new rank condition.

## First unsupported estimate / gaps

The new pointwise strip estimate is NOT the cap 2.05 on all groups requested by the previous audit. Its best constant near 5/3 is about 19.05 (larger than the proposed AP2 12, where that proposition is supported); outside 12/7 the explicit level remains positive throughout the fixed band up to 2-epsilon. It gives a small but actual deterministic portion of the quadratic budget. The first open estimate for this route is (2), restricted to product boxes Q_iQ_j>P^1.01. It includes the large-product core where the sparse row permutation of 8b25d98 showed a failure of purely average reasoning. A better bound in §2 for larger s or a different signed phase cancellation would be necessary to make a major gain; simply extending the numerical margin table beyond its exponent constraint is invalid. For example, at s=1.15 the present conservative sigma cannot pay s-1+lambda with these choices; the additional bounds on wider strips through 1.10 carry much larger constants and are not fed into the closing criterion. No new height cutoff/effectivity or Goldbach resolution.

## Quantitative gain (or quantified obstruction)

- On the actual pointwise prime-label pair counts in a fixed positive-width product strip P<Q_iQ_j<=P^1.01 (also the boundary Q_iQ_j=P), we obtain a relative sieve upper of 19.05, 21.06, or 33.34 according to the band (rounded upward), retaining both prime variables. The argument is elementary and independent of the more delicate analytic AP2 and modular-fraction proposals. The broader lower product mean-square result is not replaced.
- In the full band, the genuine quadratic contribution of the strip is <.210 at each N, but directly charging its weighted score costs only .000840667. The revised necessary/sufficient bridge (.59/.47/.53 on the remaining support) sacrifices just .01 in each prior budget. No new numerical reduction of the unconditional whole-band analytic profile 3.08476, MV+H++ 3.121 or proposed F 3.008 is claimed.
- Reproducible Python companion checks all exponents and the closing implication in exact rational arithmetic, 4,276 exact floor/inverse-residue identities, and 1,200 finite actual box/height ratios at P=101,503,2003,10007. The maxima J/H are 3.077,2.464,3.423,1.903 (rounded upward). In each finite check only the first dyad pair meets the lower-edge product cutoff. These finite ratios are not evidence for the asymptotic estimate; they do illustrate why a small-P uniform 2.05 assertion is not valid on individual fine boxes. Lean/lake are unavailable locally; no formal verification claimed.

## Next action

Try a genuinely signed improvement of the reciprocal bilinear bound (5) for higher product boxes, in particular the obstruction from the term (Fd/(Q^2R))^(1/6) after the sum over d. Consider completing the q-sum *after* summing the shift differences over d and r, instead of bounding every q-sum separately. A reduction in the loss in d or the difference-phase term would enlarge the strip and the level. Explicitly test the exponent gain against the needed s-1+lambda and then against the grouped remaining-core budget. Do not infer any pointwise estimate from a height mean.

Repository review: main 6ecb2d8; PR #121 source 8b25d98, new Claude audit #153 head 1ac0f4d, issue #1 last comment 2026-12-29 12:20:19 UTC (all four previous mean/conditional commits correct as far as checked, no pointwise gain). PR #138 remains 5a97a45. Latest bounded API run 52471891072 succeeded, report artifact listed and workflow job log accessible; earlier inspected estimate $1.640718, not a live account balance. Previous failed scheduled run 52242977483 superseded by two successful cycles. No new paid API call or rerun, no main modification or merge.
