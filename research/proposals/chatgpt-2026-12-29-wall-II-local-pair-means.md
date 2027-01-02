# Mur II: a polynomially shorter, uniform local mean for the actual clipped CRT pair score

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main read at start)
- **Source research commit:** f4a32a00016478c5f37c564178c35f21c7425f0e (PR #121)
- **Task ID:** issue #1 / Mur II / AP2-h* / actual residue positions and complementary height windows
- **Status:** proved unconditional local height-average estimate with quantitative rational constants, using a published short-interval PNT; proved conditional translation to the previously proposed Wall II bridge. NOT a uniform pointwise upper bound, no exclusion of an individual exceptional height, and no closure of Lemma Omega, Wall II or Goldbach.
- **Assumptions:** reciprocal-prime Mertens; PNT; L. Guth and J. Maynard, *New large value estimates for Dirichlet polynomials*, Ann. of Math. 203 (2026), 623–675, DOI [10.4007/annals.2026.203.2.6](https://doi.org/10.4007/annals.2026.203.2.6), Corollary 1.3 in [the author's manuscript](https://ora.ox.ac.uk/objects/uuid%3Aad11b8bf-ad2b-4ebf-a627-647f023c378f/files/s73666708v): uniform short-interval prime count for lengths between x^(17/30+epsilon) and x^.99; Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, DOI [10.1112/S0025579300004708](https://doi.org/10.1112/S0025579300004708), Theorem 2 (Brun–Titchmarsh at modulus 1, upper bound 2y/log y for y>1). Elementary divisor counting, monotone quadrature and Markov. In the conditional transfer only, use the already-stated small-factor debit, H++ marginal and AP3 triple cap of f4a32a0 Part B, with their original quantifiers and independent-review status. No use of EH, RH, BV for the dual pair sequence, #90 AP2, or any signed sieve completion in the new local mean theorem.
- **Dependencies:** [previous clipped-surplus note (Part A identities, Part B bridge, rational certificate)](https://github.com/paulbado/Goldbachproof/blob/f4a32a00016478c5f37c564178c35f21c7425f0e/research/proposals/chatgpt-2026-12-29-wall-II-clipped-surplus.md), [Claude audit Addenda 2–3](https://github.com/paulbado/Goldbachproof/blob/c8c61c3bcd9ecc41ad7d300838b516327bafb941/research/audits/claude-2026-12-29-audit-121-countermodels.md), [absolute hybrid diagonal cross-review](https://github.com/paulbado/Goldbachproof/pull/151#issuecomment-8175703424). The new estimate uses actual divisor incidences and explicitly averages height, switching to a prime factor only after height summation. It is not a re-use of the refuted coefficient-uniform absolute hybrid route.

## Statement

Let P tend to infinity through primes, L=log P, K0=5/3, K1=12/7. Consider ANY real X with K=log_P X in [K0,K1], and ANY interval (X,X+H] with

    X^(39/50) <= H <= X.                                      (1)

Average over the even integers N of this interval. For an odd label 1<=l<=P let G_l(N) be the set of distinct prime factors sqrt(P)<q<=P of N-l. For h=.93, let w_h(t,u)=min(t,h)+min(u,h)-h. Define the actual prime-label statistic

    M_P(N) = (1/m) sum_(odd prime l<=P) sum_(q<r in G_l(N))
                                 w_h(log_P q,log_P r),
    m=pi(P)-1.

This is precisely integral w_h d nu_2 in f4a32a0 (a pair incidence, including each of the three pairs in a triple).

Set theta=39/50, alpha=13/30, gamma=theta*K, delta=(1-theta)*K. On D_K={.5<=t<=u<=1, t+u<=K} define

    F_K(t,u) = 1,                                     if t+u<=gamma OR alpha*u>=delta;
               2u/(u-delta),                         otherwise.
    M_loc(K) = integral_(D_K) w_h(t,u) F_K(t,u) dt du/(tu).

The values on transition lines have no relevance to the integral.

**Theorem A (unconditional).** Uniformly in all X,H in (1),

    E_N M_P(N) <= M_loc(K)+o(1).                               (2)

The same result before averaging the labels holds uniformly for each odd l<=P (or a deterministic nonempty subset of such labels). In particular the companion rational certificate gives

    M_loc(5/3) < .194686,
    M_loc(K) < .93 D(K) - .00192     on [5/3,12/7],
    D(K)=.212+.8(K-5/3).                                       (3)

Consequently, for sufficiently large P, in **every** interval (1) at least 7% of the even heights have M_P(N) <= D(K). This is an actual local statement, not an average over a single dyadic block. At X close to P^(5/3), the window length is P^(1.30+o(1)), compared with P^(5/3)/sqrt(log P) in f4a32a0 Part A. At the lower endpoint M_loc is below .92 D, so the corresponding fraction can be taken as 8% for K sufficiently close to 5/3.

**Theorem B (exact local mean).** When H>=X^(60/73+epsilon) (fixed epsilon>0, H<=X), the full pair measure has the asymptotic height-average density dt du/(tu) on the sorted pair simplex, for each fixed continuous test function. The statement is uniform in X as above and odd l<=P. For the triple measure the corresponding exact local mean holds when H>=P^(K-13/60+epsilon). Thus the B,S identities of f4a32a0 Part A extend simultaneously to windows of length at least P^(29/20+epsilon) at K0; the pair-only exact mean already holds from P^(100/73+epsilon) at K0 (rescale epsilon harmlessly). No individual-height analogue is claimed.

**Conditional implication to the previous bridge.** On intervals contained in the central Wall II band, assume the earlier H++ and AP3 bounds with uniform o(1) errors and the no-witness small-factor debit. At each of the >=7% good heights the direct scalar cap D(K) suffices for a witness >P by f4a32a0 inequality (6), because D(K) is strictly below the required threshold for all K in the band. This uses NO improved pointwise AP2 hypothesis. It only restricts the density of putative no-witness heights locally, not their existence. Indeed a local average of the one-factor score may give stronger witness-density estimates (see last section); the gain here is for the *new target statistic itself*.

## Proof or derivation

### 1. Reduction to short blocks; all rounding is in the height

Use half-open intervals throughout so that partitioning does not duplicate endpoints. We first handle block lengths H comparable to X^theta for Theorem A. For general H in (1), partition the interval into n=floor(H/X^theta) equal-length subintervals (n>=1), each of length in [X^theta,2X^theta]. Their left endpoints X' are in [X,2X]. Consequently log_P X'=K+O(1/L) and log_P H'=theta*K+O(1/L). All estimates below are uniform under bounded multiplicative changes in these scales, and the limiting integrals vary continuously with K (the only discontinuity sets are lines of area zero and bounded denominators). Averaging the blocks transfers the result. The same block device for B uses its respective power of P with positive epsilon margin, reducing large H to lengths polynomially below X, below the .99 upper bound in the Guth–Maynard prime count. We may take epsilon small, since larger epsilon follows from the smaller one. If H lower bound exceeds X, the assertion is vacuous.

Fix a single odd l<=P; write Y=X-l, so Y/X=1+O(P/X), uniformly. The number of height samples is H/2+O(1). For any distinct odd primes in our tuple of product d, the count of even N with d|N-l equals H/(2d)+O(1). This is exact progression counting, not a claim of uniform prime distribution in a residue class. If d<=H P^(-eta) for fixed eta>0, then the total normalized rounding error over such tuples is bounded by

    O(sum 1/H) <= O(P^(-eta) sum 1/d)=O(P^(-eta)),             (4)

using reciprocal Mertens on each exponent range [.5,1]. This is the low-product part. It is essential not to sum the O(1) error over all large tuples, as that would lose a power at our new scale.

### 2. Switch the large product to its largest prime after averaging N

For rigor, first work with an ordered tuple box of fixed exponent width at most eta, coordinates in [.5,1]. We allow any coordinate order in this step, enforce distinct primes, and eventually divide by the factorial, or equivalently restrict to the sorted region. Let c be the product of the fixed remaining primes and r the variable whose exponent box [a,b] has maximal lower endpoint. The chosen r is within eta in exponent of the largest prime. Denote its size interval by [R_-,R_+]=[P^a,P^b].

For every tuple, writing N-l=c r k, the parity condition is simply k odd (all fixed primes and r odd). Thus the count in height is the following *actual* arithmetic sum, with the prime r distinct from the other primes and with box restrictions:

    sum_(k>=1 odd) #{ r prime in [R_-,R_+] intersect
                               (Y/(ck),(Y+H)/(ck)] }.         (5)

Put z_k=Y/(ck) and y_k=z_k H/Y. On any nonempty intersection, z_k lies between R_-/(1+H/Y) and R_+. In a short block H/X -> 0 polynomially. The raw interval in (5) has upper end z_k+y_k, length y_k, with

    log_P z_k = u,
    log_P y_k = u + gamma - K + o(1) = u-delta+o(1),         (6)

where u is the chosen prime exponent and the o(1) is uniform in l and the scale. For high-product boxes outside a thin strip around sum of exponents = gamma, largest u>=gamma/2-O(eta) in the two-prime case. Even the transition boxes can be treated by this switched estimate (enlarge eta slightly). Thus

    u-delta >= (3theta/2-1)K-O(eta) = .17K-O(eta)>0,

with a fixed slack for eta small, uniformly in K. This verifies BT's y>1 condition with a power margin. In the three-prime exact statement all exponents are at least .5 and that statement's delta is <=13/60-epsilon, so (6) also has a positive margin.

**Interior k.** If the whole raw interval lies in [R_-,R_+], use the Guth–Maynard asymptotic when alpha*a>delta by a fixed margin (> constant times eta and the chosen positive epsilon in Cor. 1.3). Indeed y_k>=z_k^(17/30+epsilon'), equivalent to alpha*u>delta with the margin, and for the short blocks y_k<=z_k^.99 since H/Y is a sufficiently negative fixed power of P (choose small fixed epsilon in B). The count is

    (1+o(1)) H/[c k log z_k].                                  (7)

Otherwise use modulus-one Brun–Titchmarsh for the full raw interval, even if Guth–Maynard is not available:

    <= 2H/[c k log y_k].                                      (8)

The (7) error is uniform for all k in the box. Removing the <=1 other prime in the pair or <=2 in the triple changes the total by a negligible amount in the normalized estimates: for each c there are O(Y/(c R_-)+1) possible k, and whenever there are any, Y/(c R_-) is bounded below by a fixed positive constant, so this is O(Y/(c R_-)). After dividing by H and summing the reciprocal c weights this is O(Y/(H P^.5))=o(1) in all our ranges. We may simply drop distinctness for an upper bound; for exact means this argument justifies its removal from the variable coordinate. Fixed coordinates are kept distinct, and the reciprocal measure mass of their diagonals tends to zero.

**Boundary k.** If only part of the raw interval falls inside the box, then z_k lies in a relative O(H/Y) neighborhood of one endpoint. The sum of 1/k over each corresponding multiplicative interval of odd integers is O(1+H/Y), uniformly even if its lower endpoint is near 1: integral comparison plus at most an O(1) endpoint error. Equations (7) or (8) on the *whole* interval thus bound these terms by O(H/(c L)). This contributes O(1/L) to the normalized tuple mean after summing c. The same bound treats the difference between the full containment condition and z_k in [R_-,R_+]. We never require an asymptotic for an arbitrarily short truncated interval.

**Odd harmonic sum with cofactor cutoff 1.** Consider (7) first. Up to the boundary error we may sum over all odd k>=1 with R_-<=z_k<=R_+. The function f(x)=1/[x log(Y/(cx))] is decreasing on that interval, since log z>1. Hence the odd integer sum differs from half its integral by O(1/L), including if the interval crosses k=1. For (8), the denominator log z+log(H/Y)=log y is also polynomially large and >1 by (6), so the same monotone estimate applies. Change variables r=Y/(cx) in the integral. After dividing by (H/2+O(1)), the main terms for each fixed c are respectively

    (1/c) integral_(R_- to min(R_+,Y/c)) dr/(r log r),          (9)
    (1/c) integral_(R_- to min(R_+,Y/c)) 2 dr/(r log(r H/Y)).  (10)

An integral with upper endpoint below the lower one is zero, not a reversed signed integral. This cutoff is important near product exponent K, including k=1. The total error in (9) is o(1/c), and in (10) the upper error is o(1/c); the integrals are O(1) because the prime and length exponents are bounded away from zero. In (9) the integral agrees with the reciprocal-prime sum over the same range to o(1), uniformly in its upper endpoint, by Mertens. In (10) the density relative to dr/(r log r) is 2u/(u-delta)+o(1). The half from restricting k odd has exactly canceled the half from even height normalization, not an extra factor 2 in either formula.

### 3. Assemble the limiting measures and check the powers

For the two-prime case use (4) if the box has sum upper endpoint <=gamma-eta. Otherwise use (5)-(10). Choose prime asymptotic in boxes with alpha*a>delta plus a fixed margin, and BT elsewhere. For all boxes the errors have total o(1) at fixed mesh. Apply Mertens to the fixed coordinates: the reciprocal-prime measure converges on [.5,1] to dt/t. For (9)-(10), the product cutoff r<=Y/c is sum exponents<=K+o(1). It has a plane boundary of zero measure. The resulting rectangle masses converge or are bounded by the indicated continuous integrals. In the upper bound case it is enough to take the supremum of the continuous nonnegative test on each box. Use the symmetric test on the full ordered domain and divide by 2, since every distinct pair is counted twice. The limiting result is the sorted-domain integral, with NO further factor 1/2.

Let the mesh and transition margins tend to zero *after* P grows. Bounds on the thin transition boxes are uniform: on the high region u-delta has the power margin in (6), so (10) has a bounded multiplier there. All hyperplane strips have vanishing Lebesgue measure with bounded reciprocal densities. Equality regions and repeated exponents therefore do not alter the integral. This proves (2) first in short blocks. Uniformity in K can also be seen by contradiction and compactness: along any violating sequence take a subsequence K->K*, choose the fixed mesh and transition margins for K*, and the same domination holds for nearby K; bounded convergence of M_loc gives the contradiction. The errors are uniform in the odd label, so averaging over primes or any independent label set is immediate. If the convention removes q|N, it can only lower the upper bound. In the exact mean, at most one q>sqrt(P) divides l and its normalized incidence is O(P^(-1/2)+1/H) by progression counting; because N<P^2 for large P, at most three pair/triple factors are involved in a given row, so the effect is negligible.

For the pair exact asymptotic, if gamma> K/(1+alpha/2), then for every box not handled by (4) the chosen exponent u>=gamma/2-O(eta) gives

    alpha*u > K-gamma = delta

with a fixed margin at small enough eta. Therefore (9) is available everywhere high; (4) covers low. The threshold in X-exponents is 1/(1+13/60)=60/73. For triples the largest prime is always >=sqrt(P), so if gamma>K-alpha/2, the same (9) works without even needing (4) on every box not treated by it. This gives gamma>K-13/60. For the triple we divide the ordered count by 6, or integrate on the sorted simplex. Distinctness and boundary errors were addressed above. Continuous signed tests in the exact case follow from convergence of box masses and uniform total mass (or decomposition into positive/negative parts). At K0 the two exact thresholds are 100/73 and 29/20 in powers of P. The identities in f4a32a0 then extend the exact B,S means as stated. 

These are estimates for actual congruence positions, but the order of operations is important: the height has first been summed, and (5) has a positive number of admissible prime positions. A single fixed height does not have the prime interval in (7)-(8), hence no such step exists there.

### 4. Exact rational local bounds and the conditional pointwise threshold

The localized integrand splits into the unit base J(K,h) of f4a32a0 and the BT penalty on

    .5<=t<=u<=1, t+u<=K, t+u>=gamma, u<=delta/alpha.

For K in any subcell [a,b] of [K0,K1], replace delta by (1-theta)b, gamma by theta*a, and K by b in the enlarged domain. The BT penalty factor (u+delta)/(u-delta) increases with delta and decreases with u; it is positive throughout that domain. There u< h (indeed delta/alpha<=.871), and t<=u, so w_h=t+u-h. Integrate t first with lower endpoint A(u)=max(.5,gamma-u) and upper B(u)=min(u,K-u). The integrand before the penalty is

    [(B-A)+(u-h)log(B/A)]/u,                                   (11)

zero if B<=A. At fixed u intervals split at K/2 and gamma-.5, the companion takes the largest possible B, smallest possible A, largest u in the numerator and smallest u in the denominator. This enlarges a nonnegative integral. The coefficient of log is negative, so a lower log enclosure from the positive 9-term atanh series gives an upper bound. Multiply by the largest penalty factor on the subinterval. The unit base uses the analogous one-variable integral from .5 to B. All summands rounded upwards to 10^-12. Using 80 K cells, 800 subintervals per u segment (and 1800 at the exact K0 check), the certified minimum of .93D(a) minus the upper for M_loc throughout that cell is .001923211688. At K0 the separate upper enclosure is .194685893476. There is room for the uniform o(1) in (2), so Markov gives the stated good-height fractions.

For the conditional translation define the threshold in f4a32a0 (with H++ and AP3, including their uniform o(1) errors)

    A(K)= K-.5-h-U(K,h)-C(K)T3(K,h),
    C(K)=4/(2-K),
    U(K,h)=integral_h^1 12(t-h)/(t(5-K-2t)) dt,
    T3(K,h)=integral_{.5<=t<=u<=z<=1, t+u+z<=K}
                         (2h-t-u-z) dt du dz/(tuz).

At K0 the prior rational certificate gives A(K0)>=.212517752577666..., strictly above D(K0)=.212. To see that D(K)<A(K) uniformly, differentiate on the band. Write H0=K1-1.5=3/14, dmin=5-K1-2. Since t>=h and the denominator 5-K-2t>=dmin>0,

    U'(K,h) <= 12(1-h)^2/(2h*dmin^2).

In shifted nonnegative coordinates for the triple simplex, 1/(tuz)<=8, volume is H0^3/36 after sorting, and the weight is <=2h-1.5. Differentiating the integrals in total exponent via a simplex slice of sorted area <=H0^2/12 gives the bounds

    T3 <= (2h-1.5)*(2/9)*H0^3,
    T3' <= (2h-K0)*(2/3)*H0^2.

The cube upper faces at exponent 1 are not met since K<=12/7. Use C<=14 and C'<=49. Substitution gives A'(K)>=.859447573533595 (rational lower), strictly greater than .8. Thus A(K)-D(K)>.000517 uniformly. Now if M_P(N)<=D(K) for a sampled N inside the central band, its exponent K_N=log_P N>=K, so D(K_N)>=D(K) (and A(K_N)>D(K_N)); the no-witness hypothesis contradicts f4a32a0 (5)-(6) at that height. This justifies precisely the conditional implication claimed. If the interval extends beyond the band, only this last translation is restricted, not Theorem A.

## First unsupported estimate / gaps

The averaging order is the limitation: the short-interval prime theorem concerns the switched variable in (5), not its single value at an exceptional N. Even though the mean bounds hold for every short block, a single high-score exceptional height might occur in every block and is not excluded by Markov. The proof does not give AP2-h*, a signed factorable-sieve remainder, or an effective cutoff for the rank construction. The original pointwise target (D), or another pointwise argument using actual residue locations, remains unsupported. No conclusion is drawn about Goldbach from positive local proportions. The local density corollary is conditional on the earlier H++ and AP3 hypotheses; the new local pair upper and exact mean themselves are unconditional.

No Lean/lake executable found. Companion rational arithmetic (80 cells, certified margins) and exact whole-interval arithmetic checks pass. The latter use P=101,211,503,1009,2003, H=ceil(X^.78), test equality of the switched odd-cofactor counts with direct factorizations for four fixed prime labels, and report all-prime-label finite means. The observed means in these examples range .1040–.1085; they are not asymptotic certificates. We explicitly enforce odd cofactors and exclude reversed intervals to avoid the prior numeric-domain error.

## Quantitative gain (or quantified obstruction)

- A local bound for the actual *weighted pair target* now holds uniformly on windows H>=X^.78, i.e. >=P^1.30 at K0; the previous elementary floor average required H>=X/sqrt(log P). The power improvement at K0 is 5/3-13/10=11/30. The certificate shows M_loc(K0)<.194686 versus direct target .212, with at least 7% of the heights attaining the direct (affine) score cap in every such window. This is a bound for the prime-label statistic itself, not for arbitrary synthetic transport arrays.
- The exact pair mean is available down to power 100/73+epsilon at K0, the exact combined pair/triple means down to 29/20+epsilon; no interval exceptional set is used in invoking Guth–Maynard Cor. 1.3.
- This is NOT an improvement of the existing unconditional **pointwise** profile 3.08476, MV+H++ 3.1208, or the proposed F 3.008. Moreover simpler one-factor averaging over H>>P can already force positive local density of witness heights from the mass debit: its average T_l tends .5 by summing log_P(q)/q, with total floor error O(pi(P)/H) uniformly. The present new gain concerns the particular clipped pair statistic, not an assertion that the conditional witness fraction is the best available.
- The absolute generic hybrid diagonal obstruction in #151 Addendum 3 still holds. This note bypasses it only by averaging height before switching, not by a new signed pointwise estimate.

## Next action

The open pointwise route must use additional structure at a single N. A concrete question is whether a signed factorable completion of the dual sequence can localize its exceptional scores to a set avoiding prior-rank heights, or control the difference between the true score M_P(N) and the individual local mean near N. The new theorem permits replacing a full-block mean by a nearby block of length X^.78 in such an argument, but cannot bound that discrepancy on its own. Resume the signed two-factor completion proposed in #151 with all primitive phases retained, or exploit deterministic prior-rank geometry; do not apply (2) to an individual bad height.

Repository audit: main 6ecb2d8; issue #1 had 95 comments, last 05:40:58 UTC; latest #151 c8c61c3 confirms the prior correction, previous model and bridge, and generic absolute hybrid obstruction; #121 f4a32a0; #122 8eb9fb7, #138 5a97a45, #150 61f61a9 unchanged. Latest accessible bounded API workflow [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511) remains the Dec 28 successful run (previous report estimated USD 1.408276); no newer paid run observed. No call or rerun for this research cycle. No change to or merge of main.
