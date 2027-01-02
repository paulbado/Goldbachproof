# Mur II: correct the height-average surplus and isolate an improved clipped-pair target

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main, read again in this cycle)
- **Source research commit:** fe85ffcdaa95f5447c038cfcee120cddd42cace5 (PR #121, previous two-resolution CRT obstruction)
- **Task ID:** issue #1 / Wall II / actual CRT pair locations / weighted upper surplus
- **Status:** proved unconditional height-average identity and asymptotic; refuted numerical heuristic in #151 Addendum 1; proved conditional uniform closing implication for a precisely specified improved weighted AP2 estimate in the central band. The improved estimate itself is open. Neither a uniform exclusion nor Goldbach is proved.
- **Assumptions:** for Part A, only PNT (including pi(Y) << Y/log Y for Y >= 2) and reciprocal-prime Mertens (sum_{p<=x} 1/p = log log x + M + o(1)); no RH, GRH, independence of primes, or distribution theorem in progressions is needed. For Part B, classical fixed-level Bombieri–Vinogradov strictly below exponent 1/2, Brun–Titchmarsh, PNT and Mertens; the previously proposed AP3 and H++ bounds explicitly stated below and a **new hypothetical** improved weighted AP2 bound. All conditional bounds are taken with the uniform additive o(1) and fixed-test quantifiers used in the cited notes. No numerical certificate is evidence of any analytic hypothesis.
- **Dependencies:** [Claude #151 Addendum 1](https://github.com/paulbado/Goldbachproof/blob/43fb9a93a2d5cedd172f0c6c0c4f1cb05236d799/research/audits/claude-2026-12-29-audit-121-countermodels.md), [ChatGPT comment 8174399573 on #151](https://github.com/paulbado/Goldbachproof/pull/151#issuecomment-8174399573), [AP2 #90 (1)](https://github.com/paulbado/Goldbachproof/blob/a7dd6d9eac22286e477173ed1f98268413be419d/research/proposals/chatgpt-2026-12-23-wide-pair.md), [AP3 #89 (1)](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md), [H++](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md), [#133](https://github.com/paulbado/Goldbachproof/pull/133) (baseline and high strip; not the same clipped inequality), [#150](https://github.com/paulbado/Goldbachproof/pull/150) (status of sieve profiles). The classical BV and BT usages are precisely the small-factor estimate rederived below and already used in #133, not a stronger level of distribution.

## Statement

Fix P tending to infinity through primes; write L=log P, K0=5/3, K1=12/7. For an even height N>P and an odd label l<=P, let G_l be the distinct prime factors q of N-l such that sqrt(P)<q<=P, and put

    T_l = sum_(q in G_l) log_P(q),
    B_l = 1_(|G_l|>=2),
    S_l = (T_l-1)_+.

The notation B_N,S_N below means the mean of these row statistics over odd prime labels l<=P (m=pi(P)-1). It does not mean the count of pair incidences. Removing factors q|N, if required by the definition of G_l, does not alter the limits in Part A.

**A (unconditional height-average correction).** Set X=ceil(P^(5/3)); average over all even N in [X,X+H], where X/sqrt(L)<=H<=X. Uniformly in every fixed odd label 1<=l<=P (even labels are not used), we have

    E_N B_l -> I2(1) - 2 I3(1)       = 0.20300624...,
    E_N S_l -> I2(t+u-1)+I3(2-t-u-z) = 0.07922162...,

where I2 and I3 are reciprocal-prime simplex integrals at K0 defined below. In particular the limits hold also for E_N B_N and E_N S_N. The displayed central decimals are quadrature approximations; exact rational enclosures are proved in the companion.

**B (conditional central-band target).** For each even N with K=log_P N in [K0,K1], define the prime-label sorted pair and triple incidence measures nu_2,nu_3 normalized by 1/m. Let h=93/100 and w_h(t,u)=min(t,h)+min(u,h)-h on the high square. Let D_K, E_v, B_v be the AP2 domains and multiplier, v=K-1, as in #90. Assume H++, AP3 and the following **new target** for this one fixed nonnegative weight:

    integral w_h d nu_2 <= c(K) integral_(D_K) w_h B_v dt du/(tu) + o(1),
    c(K) = 2.29 + 3(K-5/3).                                     (AP2-h*)

Then there cannot be a height in this band with every prime factor of every N-l <=P, for all sufficiently large P. Here the absence of such a witness is the restricted-support hypothesis of the Wall II route; use the project's rank reduction separately. The implication is uniform in K with certified strict margin greater than .000204 in the normalized log mass before o(1). It does not establish AP2-h* or an effective P0.

At K approaching 5/3, it is also sufficient to prove directly

    integral w_h d nu_2 <= .212 + o(1)                             (D)

on the actual candidate heights, assuming H++ and AP3 there. This direct target does not need a pointwise density cap on every elementary rectangle. It is a new scalar target, distinct from the C11 lower occupancy threshold in #133.

## Proof or derivation

### A. Correct the average by counting triples with the correct sign

For P large and X+H<=2X<P^2, four distinct primes greater than sqrt(P) cannot all divide N-l. Thus r=|G_l|<=3. Every pair of high exponents has sum >1; every single has exponent <=1. Writing t_i=log_P q_i, the following are exact finite identities:

    B_l = sum_(i<j) 1 - 2 sum_(i<j<k) 1,                         (1)
    S_l = sum_(i<j) (t_i+t_j-1)
            + sum_(i<j<k)(2-t_i-t_j-t_k).                       (2)

For r=0,1 both sides are zero. For r=2 the equations are immediate. For r=3 the pair sum in (2) is 2T_l-3; adding 2-T_l gives T_l-1. In (1), three pairs minus two triples gives one row. The sorted pair domain must not be divided by 2 a second time, and triple rows do not add to the pair count. They subtract two in (1) and supply a different positive correction in (2).

For fixed odd l and odd squarefree d=q_1...q_r, the even N in [X,X+H] form an arithmetic progression with step 2. Since 2 is invertible modulo d,

    Pr_N(d | N-l) = 1/d + O(1/H),                               (3)

with an absolute constant independent of l and d. If d>2X, its contribution is zero. Here r=2 or 3. Bound the number of unordered tuples with d<=2X by first choosing r-1 primes, then bounding the number of possible last primes by pi(2X/(q_1...q_(r-1))). If this upper endpoint is below sqrt(P) there are none. Otherwise its logarithm is >= L/2, so the PNT upper bound gives

    #tuples <= O(X/L) (sum_(sqrt(P)<q<=P) 1/q)^(r-1)
            = O(X/L).                                           (4)

It is immaterial that some counted tuples may not be increasing or distinct in this upper bound. By (3)-(4), for any bounded fixed weight the total floor error is O(X/(HL))=O(1/sqrt(L)) uniformly in l and the allowed H. In particular we are not imposing distribution of the prime labels in the progression; averaging the *height* already gives the exact divisor probability up to floor errors.

The reciprocal-prime measure sum_(sqrt(P)<q<=P) (1/q) delta_(log_P q) converges weakly to dt/t on [.5,1], by reciprocal-prime Mertens on fixed exponent intervals. Its r-fold product converges weakly to the product of these measures. Diagonals corresponding to repeated q have mass o(1), by sum_(q>sqrt(P)) 1/q^2=o(1). The cutting plane sum t_i=K0, the ordering planes and endpoint hyperplanes have zero limiting measure. The restriction d<=2X tends to the plane sum t_i<=K0 (a moving strip of width O(1/L)). The resulting limits, for bounded continuous weights on the closed square/cube, are

    I2(f)= integral_{.5<=t<=u<=1, t+u<=K0} f(t,u) dt du/(tu),
    I3(g)= integral_{.5<=t<=u<=z<=1, t+u+z<=K0} g(t,u,z) dt du dz/(tuz).

One may replace 2X by X+H in the same proof. Substituting (1)-(2) proves A, including uniformity in l and H. For q|N and q|N-l we have q|l. Since l<=P, at most one q>sqrt(P) can divide l, and its mean incidence is O(P^(-1/2)+1/H) by (3). Removing it changes bounded row statistics by o(1) uniformly. The labels can be averaged over primes or any deterministic nonempty subset of odd labels chosen independently of N. This proof makes no assertion for a subset selected in response to N, or for a single exceptional height.

The companion's exact rational intervals, rounded outwards for display, are

| Integral/statistic | rigorous interval |
|---|---:|
| I2(1) | [.204555990778, .204715671057] |
| I3(1) | [.000814790700, .000814790875] |
| B (limit) | [.202926409028, .203086089657] |
| I2(t+u-1) | [.078836268561, .078994000755] |
| I3(2-t-u-z) | [.000307118714, .000307118775] |
| S (limit) | [.079143387275, .079301119530] |

This rigorously corrects the .16905 and .05148 heuristic values in #151 Addendum 1. It does NOT refute its deletion-only loss or the valid deterministic B and S criteria. For a bound measured as a multiple of the real height-average value, the allowed factor at K0 is now .25/B in (1.2310,1.2320) or (1/6)/S in (2.1016,2.1060), not 1.479 or 3.24. The latter is still the more permissive criterion, but its true margin is much narrower. If paying the old AP3 cap of 12 separately and asking for an AP2 weight cap by c times the model density for the un-clipped S criterion, the critical threshold is (1/6-12 I3(2-s))/I2(t+u-1) ~2.0653, where s=t+u+z. The script certifies c=2.06 is sufficient in the limit at K0. This is not the same as multiplying the full actual S by one constant. Nor does the height average prove a sieve barrier or a pointwise upper bound.

### B. Clipping before expanding makes a smaller target than the crude S criterion

Assume there are no witness factors >P. Discard the prime labels divisible by a prime factor of N (at most O(L) labels), and labels with a repeated prime factor q>sqrt(P). The latter are at most pi(sqrt(N)): q^2>P so at most one l<=P per q. Since K<=12/7<2, this is o(m). As each row log mass is <=K, these deletions cost o(1) in normalized log mass. The small-factor total over rows, with multiplicity, is <=.5+o(1) normalized by m L: use BV for prime moduli <=P^(.5-delta), with uniform absolute remainders; the prime strip P^(.5-delta)<q<=sqrt(P) costs O(delta) by BT. Prime power moduli q^a<=P^.49, a>=2, cost O(1/L) by BT and convergence of sum log(q)/phi(q^a). Above P^.49 the elementary count P/q^a+1 and convergence of sum log(q)/q^a give o(1), including O(sqrt(N)*L^2)=o(P) total rounding log weight. The discarded labels dividing N cost O(L^2) log mass. First take P large then delta down to zero. Since log_P(N-l)=K+o(1) uniformly,

    E_l T_l >= K-.5-o(1).                                       (5)

Here E_l is normalized over the original m labels, and the discarded rows can be set to zero. This is the same actual-row small-factor debit as #133, not an assumption about independent primes.

For a surviving row set u_i=min(t_i,h), h=.93. We have h>=K/2, h>K-1, and at most three high factors. In particular on a triple all factors have exponent <=K-1<h. The following pointwise inequality is exact for r=2,3, and an inequality for r=0,1:

    T_l <= h + sum_i (t_i-h)_+
             + sum_(i<j) (u_i+u_j-h)
             + sum_(i<j<k) (2h-t_i-t_j-t_k).                   (6)

For r=0,1 the clipped sum is <=h. For r=2, the pair term reconstructs the clipped sum. For r=3, the pair sum is 2T_l-3h (no clipping on triples), and the correction gives T_l-h. In either nontrivial case every pair term is nonnegative; the triple correction is nonnegative since 2h>K. Thus there is no sign reversal when applying upper measures. This is different from bounding a full triple-row surplus above a second count baseline: the pair incidences already include all three pairs in a triple, and (6) adds only the exact overlap correction.

The H++ high log marginal (density <=12/(5-K-2t) dt, with the quantities interpreted precisely as fixed strips in #133) implies

    E_l sum_i (t_i-h)_+ <= U(K,h)+o(1),
    U(K,h)= integral_h^1 12(t-h)/(t(5-K-2t)) dt.

By AP3 #89 (proposal, not assumed unconditional), the upper measure on sorted triple incidences is C(K)=4/(2-K) times dt du dz/(tuz). Use the fixed nonnegative continuous test (2h-t-u-z)_+; it equals 2h-t-u-z on the support. Define

    J(K,h)=integral_(D_K) w_h(t,u) dt du/(tu),
    T3(K,h)=integral_(.5<=t<=u<=z<=1, t+u+z<=K) (2h-t-u-z) dt du dz/(tuz),
    E(K,h)=integral_(E_v) w_h(t,u) (B_v-1) dt du/(tu).

For K in the band the exceptional E_v is a subset of D_K since 2v<=K. The weight w_h is fixed and nonnegative on the entire high square. The hypothetical AP2-h* together with (6) implies

    E_l T_l <= h + U(K,h) + c(K)[J(K,h)+E(K,h)]
                      + C(K) T3(K,h) + o(1).                   (7)

This is the whole bridge. Unlike the prior countermodels in #121, (7) would constrain actual CRT pair locations through the new scalar cap and not just the column sums. It does not follow from those countermodels' constraints or simply from better rounding.

### C. Rational certification of the uniform margin

For fixed h and K in the band, all of U,J,T3,C and c are nondecreasing with K, because integrands on expanding domains are nonnegative, and the U denominator decreases. The exceptional term admits a deliberately loose uniform overestimate

    E(K,h) <= (3v-2)^3/[3(1-v)],    v=K-1.                     (8)

Indeed E_v has u in [2/3,v] and t in [(2-u)/2,u]; its area is (3v-2)^2/12. The log multiplier is at most log((2v-1)/(1-v)) <= (3v-2)/(1-v), and w_h/(tu)<=4. The right side is nondecreasing.

The companion uses exact Fraction arithmetic as follows.
- In the pair integral let b(u)=min(u,K-u) and integrate over t analytically: the remaining integrand is [(b-.5)+(min(u,h)-h)log(2b)]/u. For the count integral use log(2b)/u. Split at u=K/2 and h. On each cell bound b by endpoints (monotone between splits), bound the negative coefficient min(u,h)-h paired with upper/lower log intervals, and bound 1/u by endpoints. The log bounds come from 9 terms of 2 sum z^(2j+1)/(2j+1), z=(x-1)/(x+1), and the nonnegative tail bounded by 2 z^19/[19(1-z^2)]. Nonnegative integrands justify dividing the lower/upper numerator by the upper/lower u.
- In the triple integral change variables to x=t-.5,y=u-.5,z'=z-.5. The simplex is x+y+z'<=H0=K-1.5, so each exponent is <=K-1<1. Multiply alternating geometric lower and upper polynomials of degrees 9 and 10 for 1/(1+2x), and similarly for y,z'. All individual polynomial values are positive here, hence their products bound the reciprocal product. The integrand's weight is symmetric and nonnegative. Integrate each monomial exactly using i!j!k! H0^(i+j+k+3)/(i+j+k+3)!, multiply by 8/6 for reciprocal factors and sorting; for weight 2h-1.5-(x+y+z') multiply the monomial integral by 2h-1.5-H0(d+3)/(d+4), where d=i+j+k. Termwise integration of the finite polynomial is exact even when coefficients are signed.
- U has a nonnegative increasing integrand, so right rectangles are upper bounds. All enclosing summands are rounded outward to 10^-12.

At K0, J=.09243051746...; T3=.000193048044...; U=.02182314873... by numerical quadrature. The certified interval for the critical c(K0) is [2.2974590044,2.3011721859] using the triple cap of 12 and H++. The exact rational upper bounds verify (D) since K0-.5-h-U-12T3>.212. Thus c=2.29 works at K approaching K0. For the full band divide it into 72 closed cells [a,b]. Evaluate h+U+c(J+E_upper)+CT3 entirely at b and K-.5 at a. Use 2400 subdivisions per pair segment and U for the first eight cells, then 800 per segment for subsequent cells. The minimum strict certified difference is .000204283274... (first cell). Coarse 800-subdivision bounds in the first cell alone were not enough for certification, and have been tightened; no estimate is selected from a failing calculation. This proves (7) contradicts (5) uniformly whenever the stated analytic bounds hold. No unverified effective P0 is inferred.

## First unsupported estimate / gaps

The first unsupported input in this new route is AP2-h*, or, at the critical lower endpoint, the direct fixed-weight estimate (D). It would replace the old AP2 c=12 (14 at the upper endpoint) by roughly 2.29–2.433 on this particular integral, retaining the old AP3 coefficient and H++ marginal. This is a substantial improvement, not a consequence of the existing sieve level. The reported cost .000204 is a numerical bridge margin *conditional on these analytic inputs*, not the amount by which current real bounds beat the budget. AP3 and H++ retain their existing independent-review status and dependencies. The older deleted-repair and fixed-column model obstructions remain valid for their specified relaxations. No pointwise average-to-exceptional-height step is valid here. Other Wall II bands and effectivity also remain to be settled.

No Lean executable (lean/lake) in this environment; no new Lean verification is claimed. Previous CI for source #121 and audit #151 was green; it is not a proof of these new analytic statements.

## Quantitative gain (or quantified obstruction)

- The explicit true height-average of the weighted surplus at the lower endpoint is ~.07922, not .05148. It tightens the heuristic allowed multiplier from 3.24 to ~2.104. Similarly the multiple-row occupancy is ~.20301, with allowed multiplier ~1.2315, rather than .16905 and 1.479. The height-average formulas are unconditional and are uniform on intervals as short as X/sqrt(log P).
- Clipping and the exact triple correction improve the sufficient **hypothetical AP2** coefficient from ~2.065 for the un-clipped surplus using AP3 to ~2.299 for the new fixed weight with H++. A uniform affine target c=2.29+3(K-5/3) is certified on [5/3,12/7]. Alternatively a direct scalar bound .212 at K approaching 5/3 suffices. No estimate at this strength is yet known here.
- The companion tests (1),(2),(6) exactly as row identities (integer B and floating log identities to 1e-12) on actual factorizations of N-l for P=101,211,503,1009 and five prime labels; it verifies that pair/triple incidences equal the exact progression counts and checks the finite reciprocal-sum discrepancy bound. These are finite implementation checks, not the asymptotic argument. Rational integral bounds are independent of these samples.
- The previously audited profile record (3.08476, 3.02351 under MR; MV+H++ 3.1208; proposed F 3.008) is unchanged. No claim of a new unconditional global cost.

## Next action

Attack (D) directly at actual candidate N through the arithmetic of q r | N-l, not through a further fractional/count-only transport model. Specifically it is enough to bound the single positive test w_h over actual pair locations, with the exceptional subtriangle separately; no all-rectangle strengthened density theorem is logically necessary. Use the corrected height-average as a baseline only. Any attempted uniform upper must handle the exceptional heights and the low-band/high-band coupling identified by #121/#151.

Repository audit before this cycle: main 6ecb2d8; issue #1 had 93 comments, latest at 04:38:20 UTC (Claude endorsed the heuristic in #151 Addendum 1); #151 head 43fb9a9; source #121 fe85ffc; also reviewed #122, #138, #150 and relevant AP2/AP3/C11 threads. Last bounded API workflow [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511) remains completed successfully (artifact 18094641612, previously audited estimated $1.408276); earlier run 52242977483 failed, no new bounded run seen on recheck. No paid API invocation, no paid rerun, no changes or merge to main.
