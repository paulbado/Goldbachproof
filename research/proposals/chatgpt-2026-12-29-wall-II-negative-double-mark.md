# Mur II: a two-prime negative Buchstab mark recovers .03549P, including beyond the shared-prime diagonal cutoff

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-29 UTC
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`; research parent PR #121 `683f932222b410bdb40b169b1a3b228ea0a35ea6`.
- **Task ID:** issue #1 / Mur II / signed joint marked dispersion and complementary high band.
- **Status:** proposal — uniform asymptotic improvement conditional only on the *derivation* of the classical-input marked H++ remainder in the parent (not on a new analytic conjecture); that derivation and its new application still need independent analytic audit. Exact algebraic relations, rational certificate and finite residue identities verified. The optional combined low-band MR number retains its separate unproved MR hypothesis. No pointwise exclusion, Lemma Omega proof, or Goldbach closure.
- **Assumptions:** all analytic hypotheses of the parent `chatgpt-2026-12-28-wall-II-shared-prime-completion.md`, especially its (7), derived from smooth Poisson/Mellin, Weil–Estermann for arbitrary integral moduli, second-derivative oscillatory integral bound and fixed divisor-power coefficient bounds. PNT, Mertens, ordinary dimension-one upper and lower linear sieve with aggregate absolute remainders ([Ford §VII, Th. LS and (7.3)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf), [Tao Supplement 5, linear sieve delay equations](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)). No EH, GRH, FA/F, MR or MR* for the new high-band gain. For exploratory comparison only: Koukoulopoulos, *Primes in short arithmetic progressions*, Theorem 1.2 ([arXiv:1405.6592](https://arxiv.org/abs/1405.6592), [author's published version, p. 3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3)).
- **Dependencies:** [parent #121 shared-prime note](https://github.com/paulbado/Goldbachproof/blob/683f932222b410bdb40b169b1a3b228ea0a35ea6/research/proposals/chatgpt-2026-12-28-wall-II-shared-prime-completion.md), equations (3), (7), (8)–(11), and base H++ §9 / Theorem S endpoint treatment. [#115](https://github.com/paulbado/Goldbachproof/pull/115) §4 provided the unchanged-level cancellation. The earlier #121 low-strip switch used prime-supported MR; #122's last note is a barrier to **positive** multiple marks under MR*, at its original cutoff. The present gain uses the common-factor H++ modulus for a **negative** two-factor penalty, or a smaller inner prime when the first mark is no longer individually eligible. It neither uses MR* nor adds independent overlapping bounds on the same labels.

## Statement

Let P tend to infinity through primes, L=log P and let N range uniformly over even integers with Kmin=5/3<=log_P N<=Kmax=1667/1000. For full dyads (Q,2Q] of genuine prime moduli q write t=log_P Q. As in the parent, put

    A(t)=(5-Kmax-2t)/6,
    c=5/6, a0=.667, T=.964,
    t1=(25+Kmax)/28=.952392857... .

Our old high-band direct marked gain was certified to exceed .083124956681 in units P, over the unmarked H++ profile 2/A, on [a0,t1]. On precisely the same ordinary s=5 upper sieve with initial cutoff P^(A/5), the new signed Buchstab construction gives **an additional** saving

    G_extra >= .035498866161 > .03549,                             (1)

using t in [a0,T], including a separately certified gain >.00006362 from t>t1 where the old improved-direct mark gave no gain. The new lower bound is on actual composite LABEL incidences, not on prime factors of N-ell for a prime label ell, and the extra correction is a replacement/refinement of the SAME lower marked count. It is not added as a second overlapping collection of composite labels.

The separate parts of the extra saving are

    .032536913428: fixed PRODUCT of both marks in the negative term,
    .002961952733: switch to the smaller inner mark in the negative term.

There are cells in which the direct linear lower coefficient vanishes, but the signed construction supplies a strictly positive lower (extra certified contribution .002621081417). Combining only the disjoint low strip of #121 and this improved high strip against the same baseline MV+H++ gives strict upper costs

    classical-input path                       < 3.0855;
    with the separate prime-supported MR low gain < 3.0242.

Neither cost competes with every other conditional profile; e.g. earlier FA/F conditional budgets are different. Neither is remotely below 7/6; the trivial full-mass bound in the original bad-family setting is not improved by these cost numbers.

## Proof or derivation

### 1. The fixed common factor may be a product, and its level is counted only once

The parent (7) actually holds for ANY fixed odd positive integer C, not only prime p (use C in place of p there). To recall the interface, for smooth W and odd d write

    R_C(d,q) = sum_(m odd, d|m, C*m=N mod q) W(C*m/P)
                         - P int(W)/(2 C d q).

The q sum is over the dyad's primes coprime to N, and C,d<q in our range. Poisson followed by Cauchy in q at fixed C creates the completed modulus

    M = C*lcm(d1,d2) <= 4 C E^2

for d1,d2~E. This exact identity allows repeated prime factors in M, and the Weil–Estermann bound used in the parent is for arbitrary M. No primality of C is used. With k=h1*v0-h2*u0 (d1=g*u0,d2=g*v0), the nonzero archimedean height is at least a constant times N/(C E² Q), and the upper height is (N/P)P^xi. The parent proves the signed d-sum with arbitrary divisor-power coefficients, including signs chosen after the q aggregate. The fixed-C bound is

    sum_d tau_j(d) |sum_q log q R_C(d,q)|
      << P^(o(1)+O(xi)) [ sqrt(P Q/C)
                   + C^(1/4) D^(3/2) Q^(1/2) (N/P)^(1/4) ],    (2)

where D is the divisor size, not its exponent, provided the strict margins and compact t conditions of the parent hold. This may be used with varying C-dependent sieve coefficients. In particular if C ranges over products of two prescribed prime marks, each C has at most two ordered representations. More generally any fixed number of prime marks incurs only a fixed divisor power. Taking C<=P^V and summing (2) over C with such multiplicity gives the same

    diagonal:      P^((1+t+V)/2 + o(1)+O(xi)),
    off-diagonal:  P^(5V/4+3delta/2+t/2+(Kmax-1)/4 + o(1)+O(xi)),

where delta=log_P D. The shared-factor level remains delta<A(t)-c V whenever t+V<1. This follows by summing C^(-1/2) and C^(1/4) over integers, not by independence between marked primes. The nonzero-frequency condition follows from

    V+2(A(t)-c V)+t <= (5-Kmax+t)/3 < Kmin

in the entire stated high band. All strict equalities at limiting boundaries are approached through fixed positive slack as below. Applying (2) with fixed C=1 gives the unmarked signed remainder at exponent A(t); any marks absorbed into its divisor support are paid for in full in that exponent.

### 2. The negative term can use a different factorization from the positive lower sieve

As in the parent, the odd-label upper sieve uses s=5, cutoff z0=P^(A/5), and its coefficient in units P log(2)/L on one dyad is

    U_5(A)=2/A [1+integral_3^5 g(w-1) dw],
    g(y)=log(y-1)/y if y>2, and 0 otherwise.

First mark the unique least prime p of exponent v>A/5. The original marked lower cofactor level exponent is

    D=A-c v if v<1-t, otherwise D=A-v.                           (3)

We use the symbol D henceforth as exponent for the remaining sieve (not size as in (2)). The cofactor must be free of all primes below the least mark's upper endpoint. In the continuum this is cutoff P^v. The direct lower main coefficient in units P log(2)/L times the reciprocal-prime measure dv/v was

    L_dir(D,v)=max(0,2 log(D/v-1)/D) if v<D,
                         zero otherwise.                       (4)

When D/v>4 this is a valid lower (not necessarily exact) from the linear delay equations as in the parent. The previous improvement was computed from precisely this coefficient, including its extension by zero. Here (3) uses the actual fixed-C estimate only in its proven diagonal range, and otherwise the unmarked fallback. No inference of an individual p asymptotic is made from the fallback (it is only aggregate over the p-cell).

For each fixed outer p-cell consider the exact Buchstab identity for the cofactor, with the same smooth nonnegative LOWER weight W on the label pm:

    S_p(P^v)=S_p(P^(D/4)) - sum_(P^(D/4)<=r<P^v, r prime)
                                               S_(p r)(r).     (5)

Symbols here include the q aggregate and, when appropriate, the p-cell sum. In the negative term r is the least discarded prime factor and can divide the next remaining integer again; there is no squarefree restriction. Equation (5) is exact with strict-prime cutoffs. Only cells where D/4<v are used in this signed refinement. The first term admits the ordinary lower sieve with coefficient 2 log(3)/D. For the negative term at x=log_P r, one has the following choices for available cofactor exponent E:

    always:                 A-v-x                        (unmarked),
    if v<1-t:               A-c v-x                      (fixed p),
    if x<1-t:               A-v-c x                      (fixed r),
    if v+x<1-t:             A-c(v+x)                     (fixed product p*r).   (6)

The sign in (5) is essential. The permissible factorizations of the positive and negative remainders do NOT need to be the same.

To justify the complete interface, on a finite p-cell [v,V] and r-cell [x,X], choose the cutoff for the upper sieve on the leftover at or below every r in the cell. For the first option aggregate the divisor e=p*r*d with coefficients bounded by a fixed divisor power. For the second, fix p, aggregate e=r*d and then sum the p-cell, exactly as in (2). For the third, fix r, aggregate e=p*d and sum the r-cell. For the fourth keep C=p*r fixed, use d directly and sum C with the divisor-power multiplicity bound of §1. A sieve coefficient may depend on the p/r cells, or on the fixed mark, but NOT on q. The signed bound (2) implies precisely the absolute remainders of the corresponding q-aggregated positive sequence by taking signs on the summed remainder; the triangle inequality transfers it to the aggregate. Thus each term of (6) is an actual permitted upper-sieve level on that cell. The main terms P/(2pr) int(W) times sum_q log(q)/q become exactly the two reciprocal-prime measures. Oddness is already included. Primes q|N and labels m=1 cost o(P) as in the parent (q|N gives at most one prime label q per such modulus; each discarded small prime label has total log q weights bounded by log N).

For any E>0 choose upper level E_eff=min(E,3x) and cutoff at exponent E_eff/3<=x. Ordinary upper linear sieve at s=3 bounds the negative term's coefficient by 2/E_eff. In particular (6) gives at least the baseline E=D-x whenever x is in [D/4,v] and v<D. Thus negative penalty never needs to be enlarged relative to the unchanged-level Buchstab integral. The same smooth W can be used throughout; its integral tends to 1 from below after the uniform asymptotic estimate.

### 3. Exact per-mark refund and the two regimes of improvement

There are two disjoint regimes in which we certify a strict improvement of the negative term:

    Product regime: v<1-t AND v+x<1-t.
       D=A-c v and E>=D-c x via the fixed product p*r.

    Swap regime:    v>=1-t AND x<1-t.
       D=A-v and E>=D-c x via the smaller fixed inner mark r.

In the second regime p is NOT individually eligible for the improved shared-factor estimate; nevertheless the negative term can be eligible using r. For both regimes cap the new upper level by 3x. For x>=D/4, the old upper level D-x was already <=3x. Let

    h = min(v,1-t-v) in the product regime,
    h = min(v,1-t)   in the swap regime.

We only use x in [D/4,h], provided h>D/4. Outside use the old upper penalty 2/(D-x), whose integral is elementary. The improvement in the lower bound for the same marked cofactor, before flooring at zero, is the refund

    R(D,v,t) = integral_D/4^h [
                   2/(x(D-x)) - 2/(x min(D-c x,3x)) ] dx,      (7)

with value 0 for h<=D/4. This integrand is nonnegative. On x>=6D/23 (recall c=5/6), the cap is inactive and

    refund integrand = 2(1-c)/((D-x)(D-c x)).
    Integral_l^h = (2/D) log((D-c h)(D-l)/((D-h)(D-c l))).        (8)

On D/4<=x<=6D/23 its integrand is 2/(x(D-x))-2/(3x²), also nonnegative.

For every D/4<v<D one has the algebraic identity

    2 log(3)/D - integral_D/4^v 2/(x(D-x)) dx
                 = 2 log(D/v-1)/D.                            (9)

It is valid even if D<2v: then the right side is negative, not a positive sieve lower bound. This is exactly where one must debit the negative value before claiming an improvement. Combining (7) and (9) with direct (4), the rigorously available EXTRA coefficient at each p-cell is at least

    Delta(t,v) = max(0, R(D,v,t) + min(0,2 log(D/v-1)/D)).       (10)

For v>=D or no new positive refund use zero. Thus at each mark the refined lower estimate is GREATER of direct and the signed bound. There is no double counting: the added quantity (10) is a difference between estimates of the SAME actual marked rough count. In particular the positive lower sieve itself still uses the single least prime mark. This does not reuse the refuted/limited direct multiple-positive-mark certificate family in #122.

An explicit example genuinely beyond the parent cutoff: t=.956, v=(8/25)A(t)=.07578666..., D=A-v=.16104666..., with 1-t=.044. Then the old fixed p fails t+v<1. However x in [6D/23,.044) is nonempty, since 6D/23=.04201217...; these inner r are eligible. Also D>2v. The refund from just this interval exceeds .0448 in the local coefficient (before integrating over v,t). The strict positive region therefore continues past t1=.952392857. The new mechanism does not overcome the individual diagonal itself; it bypasses it for the signed negative term using a smaller mark.

### 4. Uniform limit and normalization

We use finite exponent cells and a fixed tiny positive power slack in the levels, with all strict inequalities kept before P tends to infinity. In a p-cell lower-sieve the cofactor at cutoff above the mark's upper endpoint, so every surviving composite label ell has the unique least prime p. The m=1 contribution and small prime labels excluded from the upper sieve are negligible as p lies in a compact exponent range below .15, and the total q log weights of a single ell are <=log(N-ell). The Buchstab endpoint cutoffs can be chosen consistently with each finite cell. Refine the r-cells to replace the penalty integrals by upper rectangles; use a fixed smoothing W supported on the label interval, then take its missing mass to zero after the asymptotic limit. Bound dyads crossing a fixed cell endpoint by MV at o(P) over the finite grid, since the strip is compactly inside t<1.

The parent proof's power savings apply uniformly on each eligible strict support and the finite grid. If a p-cell is too close to the boundary t+v=1, use the unmarked choice, and similarly ignore boundary strips for product/swap. Upon decreasing slacks and refining cells, the terms converge to (3)–(10) away from finitely many straight boundaries (or continuous piecewise graphs in rescaled coordinates). The certificate below is supported in a compact subset with D>v, uses nonnegative lower rectangles and strict positive margins except on measure-zero endpoints, and ignores all unused cells. This permits the finite uniform lower estimates to approach their continuous certificate after the limit; no distribution estimate with equality t+V=1 is required. Contributions may be bounded and limits passed on each positive certificate cell separately, since its denominators are separated from zero. No claim of a uniform effective numerical starting P is made.

Summing over actual disjoint least marks and dyads via the prime reciprocal measure gives the extra asymptotic saving

    G_extra >= integral_a0^T integral_(v>A(t)/5)
                                  Delta(t,v) dv/v dt.           (11)

On [t1,T] the ordinary s=5 direct unchanged-level correction still cancels the upper sieve's surplus over 2/A precisely, as in the parent. Thus (11) is extra relative to exactly the parent's direct estimate on [a0,t1] and to H++ on the extension. It is not an extra count over the full rough set added to the old composite subtraction.

### 5. Exact rational certificate (no floating point quadrature needed)

Set u=v/A(t), y=x/A(t), d=D/A(t), rho(t)=(1-t)/A(t). Then rho decreases strictly and A also decreases. The two cases become

    product: u<rho,  d=1-c u,   hbar=min(u,rho-u);
    swap:    u>rho,  d=1-u,     hbar=min(u,rho).

In a t-cell [a,b] and u-cell [u0,u1], only use product when u1<rho(b), and swap when u0>rho(a). Thus eligibility is uniform in the cell. Let d_hi and d_lo be d at u0 and u1, respectively. Give the inactive-cap refund region a common lower endpoint l=6 d_hi/23 and common upper endpoint

    h=min(u0,rho(b)-u1) for product,
    h=min(u0,rho(b)) for swap.

The normalized (half) refund on [l,h] is bounded below by

    log((d_hi-c h)(d_hi-l)/((d_hi-h)(d_hi-c l)) / d_hi

if h>l, zero otherwise. This follows directly from (8), or monotonicity in d of the denominator. Independently retain the cap-active subinterval [d_hi/4,min(h,6 d_lo/23)], if nonempty. Its half-refund integrand is

    1/(y(d-y))-1/(3y²) = (4y-d)/(3 y²(d-y)).

On a subcell [alpha,beta] inside that interval it is at least

    (4 alpha-d_hi)/(3 beta²(d_hi-alpha)) >=0.

Use eight such lower rectangles on the cap interval. The negative debit in (10), in half-units, is bounded from below by min(0,log(d_lo/u1-1)/d_lo) (skip if d_lo<=u1). Indeed d/u decreases in u, and when the log is negative both log and division give the indicated lower. Thus the sum of the two half-refunds minus this debit, clipped below by zero, is a valid common lower coefficient. Multiply by 2(b-a)(u1-u0)/(A(a)u1) for the normalized t,u cell. The use of A(a) and u1 yields a lower multiplier, as all clipped gains are nonnegative.

The exact companion uses dt=du=1/2000, u in [.2,.44], t in [.667,.964], with an exact t split at t1. The logarithm lower for the positive ratio uses three terms of the positive atanh series; for the signed negative debit it uses 14 terms with power-of-two reduction and outward geometric-tail rounding. All arithmetic is rational and each positive cell lower bound is rounded DOWN in units 1e-12 P. The result is:

    product gain units:          32,536,913,428
    swap gain units:              2,961,952,733
    TOTAL:                       35,498,866,161
    portion on previous strip:   35,435,241,618
    portion strictly beyond t1:      63,624,543
    negative endpoint debit:     2,851,851,974
    strictly zero-direct gain:  2,621,081,417

    positive product cells: 129,623
    positive swap cells:     12,237
    positive extension cells: 2,121
    negative endpoint debit cells: 9,350
    strictly zero-direct cells: 8,890

The negative debit is enclosed at the right endpoint u1, so cells marked as having a negative endpoint debit may cross D=2v. For the strictly zero-direct portion we use only cells with d_hi<=2u0, which guarantees the direct coefficient is zero throughout the cell. The total certificate is valid on both kinds of cells because the debit is a lower bound throughout the cell. The finite test verifies 2,835 exact small residue Buchstab partitions, including 170 repeated inner-prime occurrences, and the explicit t=.956 local inequality. No finite verification is a proof of the analytic inputs.

### 6. Global profile and exact limitation

Both the old high-strip gain and the additional (11) refer to the same s=5 high profile, and the new gain is explicitly a per-mark refinement. They are legitimately cumulative. The preceding low strip [.5001,.6651] is disjoint. The baseline MV+H++ crossing at .66675 is below a0; the complement stays unchanged, including the endpoint estimate of Theorem S as in the parent. Using the exact previous baseline enclosure, earlier low gain lower units 40,155,380,104 (elementary) or 101,408,584,348 (MR prime), old high gain 83,124,956,682 units and new high refund 35,498,866,161 units gives

    A: < 3.085441725 (strict 3.0855 sufficient).
    B: < 3.024188521 (strict 3.0242 sufficient).

The new high-strip combined gain exceeds .11862, the low plus high classical-input gain exceeds .15877; these improve the specified profile, not a uniform bad-family mass bound below the required 7/6.

The present improvement has a specific residual obstruction. For x<=v, if p is individually eligible and the product is not, then fixing r gives A-v-c x <= A-c v-x, i.e. no refund beyond the existing fixed-p level. If p is ineligible and r is also ineligible, all four options in (6) collapse to the unchanged level. This is an **algebraic barrier to these exact placement choices**, not a barrier to cancellation across distinct fixed factors. In the positive-direct swap regime v<=A/3, the inactive-cap interval x>=6D/23 must fit below 1-t. Since D=A-v>=2A/3 this demands 1-t>4A/23, i.e. t<(59+2Kmax)/65~.95898. The cap-active interval can extend slightly farther, and negative-direct cells can also use (10); no barrier at .95898 for the entire signed construction is asserted.

I also checked a possible new switched short-interval input. Under q*b=N-ell with q~P^t, one would need distribution in intervals of length H~P^(1-K+t) at q-scale X~P^t. In the high band H/X exponent theta=(1-K+t)/t is at most 1/3 and <1/2. Koukoulopoulos Th. 1.2 gives an INTEGRATED short-interval mean theorem with M²<=H/X^(1/6+epsilon), provided theta>=1/6+2epsilon. Even optimistically assuming one could transfer that integral to the actual b-sampled moving intervals and arbitrary residue, the corresponding total divisor level is only (1-K+5t/6)/2 <=1/12 here, below A(t)>=.222. Thus directly substituting that theorem for the parent H++ level cannot improve this marked linear-sieve architecture. This is a quantified failure of the simple transfer, not a theorem excluding all short-interval or cofactor-switch methods. No such short-interval estimate is used in (1).

## First unsupported estimate / gaps

The first load-bearing analytic estimate remains the parent's H++ common-factor remainder (2) with arbitrary divisor-power coefficients after q aggregation. Its proof specifically allows composite common factors, and this note checks the application with p*r, including repeated primes, level slack, and signs. An independent analytic audit is still needed. The exact finite scalar certificate is not a Lean proof or a proof of the analytic remainder. For the optional combined B the prior prime-supported MR remains an independent open analytic hypothesis.

Neither the old nor new bound controls every bad height with sufficient slack to contradict Lemma Omega. The available diagonal condition is now *bypassed in some negative terms*, not eliminated in the positive lower sieve itself. In particular this does not supply the engine's joint prime-divisor (of N-ell) pair anomaly bound 2.01, which concerns different variables. No effective threshold and no result for untreated height bands have been established.

## Quantitative gain (or quantified obstruction)

The new explicit refund (8) arises when the penalty level moves from D-x to D-(5/6)x while the positive lower level is unchanged. The common factor can be the product of the two marks, saving x/6 in the negative exponent, or it can be the smaller inner mark when the original p lies outside the diagonal range. The extra normalized high-band saving is >.03549, including >.00006362 beyond t1. The summed profile cost (classical-input proposal) is now <3.0855 instead of <3.121. The improvement is still small relative to the obstruction.

## Next action

The next substantial analytic target should not be another numerical grid tightening. To go beyond (6) one needs a cancellation estimate between *different* fixed factors before full Cauchy/completion, or one-sided joint-pair dispersion for actual bad-family rows. The exact diagonal grows as sqrt(P Q C) when summing C, so the full shared-factor level cannot be invoked if log_P C+t>=1 without new work. For a signed tree of Buchstab terms, avoid assuming a positive multiple-mark lower coefficient in cells where its available level is nonpositive; the explicit negative-term alternatives (6) are justified here but do not grant arbitrary higher-order marked estimates.

### Repository / bounded API audit

- Read main at 6ecb2d8, issue #1 (89 comments, last 20:12:49 UTC on 28 Dec), the current scientific PR summaries (notably #121 at parent 683f932, #122 at 8eb9fb7, Claude #144 at 03dc11a, #149 at 87da4c3, #138 at 5a97a45), and the latest CI. Parent Build & verify run 52407505444 succeeded. This is not a verification of the analytic proof.
- No new bounded API job after success [52400724511](https://github.com/paulbado/Goldbachproof/actions/runs/52400724511) at 22:46 UTC on 28 Dec as of the audit at entry. Both reports were already downloaded/read last cycle and the exact usage metadata recorded: proposal USD 1.179168, audit USD .229108, summed estimate USD 1.408276; no new consumption observed, no paid API request or rerun initiated here. That engine's CD weighted-pair proposal does not supply the missing pointwise estimate on moduli qr>P.
- Lean/Lake unavailable in this execution environment. Rational and finite integer checks executed; no modification or merge of main.
