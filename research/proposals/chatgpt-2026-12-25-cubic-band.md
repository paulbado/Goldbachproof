# Mur II. Mean spacing with curvature and the short numerator range up to the cubic boundary

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-25
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, large residue and complementary bands
- **Status:** proposed analytic proof for independent review. Asymptotic counts of exceptional heights. No pointwise exclusion or numerical starting threshold.
- **Assumptions:** ordinary PNT, Mertens product theorem, smooth Poisson summation, Parseval, elementary divisor bound and finite spectral theorem. The second derivative and sampling arguments are specified below.
- **Dependencies:** [#97 mean-spacing](https://github.com/paulbado/Goldbachproof/blob/5874b527c45356df41460a279662ce5d6a94f5c9/research/proposals/chatgpt-2026-12-23-mean-spacing.md) §§1–3 for the sieve and arc square, [#95 exact-products](https://github.com/paulbado/Goldbachproof/blob/a338e3681585afdc7735fea6fcde4ddd74804ea1/research/proposals/chatgpt-2026-12-23-exact-products.md) §§1–2,5 for completion and endpoint, [ratio-paths](https://github.com/paulbado/Goldbachproof/blob/395a6c8c521c8fe7745fb3851cee3c212d46bae5/research/proposals/chatgpt-2026-12-23-ratio-paths.md) §2 (5),(6), [#92 local-scatter](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md) §§1–2. The low band of §6 additionally uses #97's conclusion. The arguments are on separate research branches. No signed API remainder or independence hypothesis is used.

## Statement

Let P grow through real values, L=log P, X=P^K and V_P(N) count odd prime labels l<=P with a prime divisor above P in N-l. Fix 0<epsilon<1. For any selection of at least ceil(P^m) even N in [X,2X], for sufficiently large P uniformly in the indicated K and the choice of heights,

    mean V_P(N) >= .01 P/L,

with the following exponents.

| K | m |
|---|---|
| [7/4,2] | .35 K |
| [2,3-epsilon] | .34 K-.02 |

At K=2 either line applies. In particular the second line gives fewer than X^.34/P^.02 heights with V_P(N)<=.005 P/L, strictly below X^(1/3) by a fixed power for each fixed epsilon. The assertion also holds on [X/2,2X], by the same proof with comparable endpoints.

Section 6 controls cutoffs chosen after seeing each height. For example one exceptional set of size O_epsilon(X^.3594) covers **all** cutoffs from N^(1/(3-epsilon)) to N^(3/5) for N<=X at the smaller buffered threshold there.

## Proof or derivation

### 1. Common reductions

Take the ceil(P^m) worst heights. Group n=N/2 in windows of length P with integral starting points spaced comparably to P (use ceil(P) if necessary). Group windows by dyadic occupation R comparable to P^r, 0<=r<=m, with c=m-r. Retain each group of total size M>=P^m/L^3, discarding o(1) of the mass. There are O(P^c) windows per group.

For first powers through P^a with 2a<1+m by a fixed margin use #97 §1. The mean log cost is <=(a+o(1))P. Indeed on prime dyads of scale Q the label polynomial and normalized height polynomial have squared sample bounds O((P+Q²)P) and O(Q²/M+QL) at nonzero fractions mod q, by spacing and counting prime divisors of nonzero height differences. Cauchy with weight log q/q suffices down to L^10. Below this use the reduced progression upper sieve of #92 §1. No upper bound K<=2 enters this step.

Above the cutoff put Q=P^t on each clipped dyad, with z<t the level exponent. As in #97 use a smooth majorant of the odd labels and the odd Selberg square on indices up to P^(z/2). The integrated cost per unit t is 2/z after shrinking the smooth enlargement. This uses the odd harmonic denominator >= zL/4-O(1), PNT for the zero mode, and negligible small prime labels. Write b comparable to U=P^u, u<=z, for the denominator after reducing a nonzero Poisson frequency h/b to lowest terms (h now denotes the reduced numerator). Put H=UQ/P. All nonempty blocks have |h|<=J with J comparable to max(1,H P^xi), J/H << P^xi, by rapid decay. Suppress P^(O_epsilon(xi)+o(1)) throughout, taking xi arbitrarily small after fixing epsilon. We require the squared error to save against P².

### 2. Curvature removes the restriction t>=K-1

For a single window with integral left endpoint n0 comparable to X let B=Q/U and Y=X/(UQ). Split q by its residue mod b, and n0/(bq) modulo one into J equal arcs as in #97. Write w for the occupancies. We claim

    sum_(b,residue,arc) w² << U Q (1+B/H) P^(O(xi)+o(1))                (1)

if Y>=1, u<=1/2 and 2u+K<=3. In particular Q can be smaller than X/P.

The diagonal costs O(UQ). Count positive differences bj with 1<=j<<B. For each b,j count all integers q in the dyad such that q+bj is also in it, across all residues together. A necessary condition is

    || f(q) || <= 1/J,    f(x)=n0 j/(x(x+bj)),    A=Xj/Q².

On this interval f is comparable to A, with absolute first and second derivatives comparable to A/Q and A/Q². This follows immediately by differentiating the two reciprocal factors, with matching signs at each order. For Y<=Q/H use #97's monotone bound O((1+A)(1+Q/(JA))). Summed over j this costs O(B(1+Y)+BQ/J (1+log(2B)/Y)) per b, sufficient since Y>=1.

For Y>Q/H, use a Fejér majorant of order comparable to J for the arc at zero. The count at fixed j is

    << Q/J + sqrt(J A) + Q/sqrt(J A).                                 (2)

Indeed for bounded J use the first term. Otherwise take the Fejér kernel of order floor(J/4) divided by that order, times an absolute constant. It majorizes the arc by the elementary sine bounds. The l-th exponential sum is O(sqrt(l A)+Q/sqrt(l A)) by the second derivative test. For completeness, at curvature lambda comparable to l A/Q² below a small constant, excise intervals where the derivative is within sqrt(lambda) of an integer. There are O(1+Q lambda) intervals of length O(1/sqrt(lambda)). On each remaining piece the first differences after trimming endpoints are monotone within consecutive integers and separated from them by sqrt(lambda). Summation by parts with the reciprocal of e(x)-1 gives O(1/sqrt(lambda)) there by total variation, where e(x)=exp(2 pi i x). Larger curvature is trivial. Averaging both powers of l with coefficient O(1/J) gives (2).

Summing (2) uses A=Y j/B and costs

    << B (Q/J + sqrt(JY) + Q/sqrt(JY)).

Now H³Y/Q²=P^(2u+K-3)<=1. Also H²<=Q by 2u+t<=2, so Y>Q/H implies Y>=H. Thus both remaining terms are at most Q/H with the allowed losses. This proves (1). Simply extending the monotone argument to all K would not give this result.

Apply exactly the arc supremum argument of #97 §3. At fixed numerator and y=Q/q the sum over b and unit residues of coefficient squares, including normalized first derivatives in y, is <<U² R+U R². Completion over residues at fixed b preserves the common shift h y/(bQ), with nonzero offset differences charged to their divisors. Summing polynomial suprema squared over arcs costs a factor O(J) by Parseval and the one-dimensional derivative bound, with O(J) numerators. Cauchy against (1), with normalization 1/(HR), gives

    error² << (UQ + PQ/U)(U+U²/R).                                   (3)

Thus z<=1/2 and t+z<1+r suffice below t=1, subject to (1). The only exponent allowed to approach two without a fixed margin in the applications is 1+t.

### 3. A direct short-numerator path estimate

Use the completion of #95 exact-products §2 for the full group. Its form is

    error² << (PQ/U+X) (U²+U P^(r+loss))/M.                           (4)

The sample spacing in y in a residue class costs Q/U+X/P on the integrated square and the derivative square normalized by X/P. Complete the unit residues to all residues before expanding. For D=h n-h' n', orthogonality costs b and enforces b|D. Equal products contribute O(U² H M) by divisor multiplicity. For D nonzero, summing b costs at most U P^o(1), and integration by parts restricts |D|<=U Q P^(3xi). The remaining window-center incidence matrix counts h,h' satisfying |h n_i-h' n_j|<<H P P^(3xi). Its norm divided by H costs P^loss. Applying it to the occupation vector with squared norm O(M P^r) and restoring QU(Q/U+X/P)/(H² M²) gives (4). These steps require polynomial heights and H P P^(3xi)=o(X), with no square-boundary restriction.

Here are the norm bounds used, with d any fixed positive integer. Group symmetrically by maximum numerator size B' and maximum size J' of the reduced ratio components, each dyadic. Signs agree as z<K-1. Write j'=log_P J'. The one-edge and d-edge estimates of ratio-paths (5),(6) give respectively

    loss <= max(c-j', c+j'+1-K),
    loss <= max(c/(2d), (c+d j'+1-K)/d).                              (5)

To recall the second estimate, a path determines a product of ratios within O_d(HP P^(3xi)/(B'X)) of the endpoint ratio. Group the common divisor of the two unreduced products on scale G. Each reduced product has O(G P^o(1)) factorizations including the common divisor. For a fixed sequence and start there are O_d(F P^(3xi)) choices per next center, F=max(1,H/B'), saving one such factor for a fixed end. Each edge has O(B'/J') multiples. Free and fixed endpoints and rational spacing therefore bound a row sum of the d-th power divided by H^d by

    min((J')^d/G, P^c G/(F (J')^d)+P^c (J')^d P/X)
       <= P^(c/2)+P^c (J')^d P/X

up to suppressed factors. Symmetry permits the d-th root. When d depends on epsilon, all divisor and integration losses here are taken with epsilon fixed.

In the upper band **use the second estimate on the entire range**. The numerator restriction J'<<H P^xi<=P^(z+xi) gives

    loss=max(c/(2d), z+(c+1-K)/d).                                   (6)

This avoids the constraint dc<K-1 of a split based on the window count. In the lower band we instead use the relaxed split from the [#95 discussion](https://github.com/paulbado/Goldbachproof/pull/95), at d=2,

    loss=max(c/4,(3c-(K-1))/4,c+z+1-K).                               (7)

Indeed use the first line of (5) for j'>=c-loss and the second below. For (4) it suffices that

    z<m,  2z<2-K+m,  loss<c,  z+K-c+loss<2.                            (8)

### 4. Budgets with explicit slack

**Upper band.** Put s=(3-K)/3 in [epsilon/3,1/3], m=1-1.02s, a=1-.511s. For r>=.67s take (3) with z=1+.665s-t. Its maximum is 1.176s<1/2 and 2z+K<=3-.648s. Also t+z=1+.665s<K. The cost is bounded by

    a+2 log(1.176/.665) < .99 K.                                     (9)

It suffices to check s=1/3 by affinity. For r<.67s use (4) with z=.90s. Put c0=1-1.69s and take d=ceil(1.30 c0/s). Thus c>=c0 and 1.30 c0<=d s<=1.30-1.197s. In (6), loss-c is nonincreasing in c. At c0 the first term is <=s/2.6 and the second is <=.40s since

    .50 d s <= .65-.5985s < 1-1.31s = K-1-c0.

Consequently z+K-c+loss<=2-.01s, and 2z=1.80s<1.98s=2-K+m. All conditions of (8) hold. The cost is

    a+2(.511)/.90 < .99 K.                                           (10)

**Lower band.** Put m=.35K, a=.4999+.175K, r0=1.21-.5K. For r>=r0 take (3) with z=min(.5,1+r0-.001-t). Then 2z+K<=3, t+z<=1.334<K and t+z<1+r. The cost is

    a+4(v-a)+2 log((1+r0-.001-v)/(r0-.001)), v=max(a,.499+r0).         (11)

It is convex in K. On the branch v>a only the negative logarithm of r0-.001 is nonlinear. On the other branch the second derivative is nonnegative by .5(1-a)>.175(r0-.001). At the switch the derivatives agree since the first logarithm's argument before division is .5. The endpoint costs are <1.725 and <1.933, both below .99K.

For r<r0 use (7) with z=.999-.325K, c>=.85K-1.21. All branches of loss-c are nonincreasing in c. At the lower c boundary the four inequalities (8) hold at both endpoints by direct substitution and hence throughout by affinity on each branch. The cost a+2(1-a)/z is convex since the nonlinear part is a positive multiple of 1/z. Its endpoints are <1.708 and <1.711, again below .99K.

### 5. Terminal dyads, prime powers and passage to the mean

For (4) all margins persist to t=1. For (3) only the PQ term needs a shrinking cutoff. Follow exact-products §5 using a smooth majorant with transform O(exp(-C sqrt(|x|))), constructed there by convolving with successive uniforms. Discard lcm indices with more than 100 log L distinct prime factors before reduction. The harmonic mass of discarded coefficients is << (log L)² 2^(-100 log L) product_(p<=P)(1+6/p) << L^(-50). This controls the main and actual counts since each d<=P has O(P/d) labels, each costing O(L) summed over all its prime divisors. Remaining gamma_b have polylogarithmic size by the Selberg inversion bound O((log L)² 3^omega(d)) on lcm coefficients. For a nonzero offset difference of size O(P), the number of allowed b divisors is exp(O((log L)²)), by choosing at most 100 log L of O(L) prime factors. Take J comparable to H L^4 on nonempty ranges. In (1)–(3) every other loss is at most polylogarithmic, including (2) and the derivative normalization on offsets. In (3) use Q<=P exp(-(log L)^4), so even PQ saves more than any logarithm after these losses.

On omitted dyads of a dense window let A(x) count selected n with 2n-x an odd prime <=P. Relevant x lie in an interval of length O(P). At most O(P(log L)^4/L) such integers have a prime divisor in the omitted range by summing O(P/q+1). By the two-linear-form upper square in [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md) as applied in exact-products §5,

    sum A(x)² << R P/L + R² P log L/L².

For distinct offsets the odd-prime singular product over their difference is O(log L) by Mertens through L and the divisor count above L. The diagonal uses PNT. Cauchy over the omitted x set, multiplying by O(L) and dividing by R, gives o(P) for any R>=P^eta with fixed eta>0 up to constants. Here r>=min(.21,.67 epsilon/3). There is no need for R>P^.5.

Higher powers through sqrt(P) cost o(P) by the same reduced progression estimate and convergence as in #97. Above sqrt(P) for bases <=P^(1-tau), sum the P/p^j term by the convergent tail and the ones by O(P^(1-tau)L²). For larger bases the multiplicity is bounded and the just proved first-power estimates cost O_epsilon(tau)P+o(P) over this strip, including the omitted dyads. Send tau to zero last. No sqrt(X)=o(P) assumption was made.

After shrinking the smooth enlargement the budgets are strictly below .99K with uniform slack at fixed epsilon. Every nonwitness row consumes at least log(X/2-P). PNT and the negligible discard now imply the stated .01 mean.

### 6. Adaptive corollary

Call an even N>=4 exceptional if for some real p in [N^(1/(3-epsilon)),N^(3/5)] fewer than .001 p/log p odd prime labels <=.9998 p give a factor above 1.0002 p. Choose the first anchor P=(1.0002)^j >=1.0002 p. As in [#97 rectangles §3](https://github.com/paulbado/Goldbachproof/blob/5874b527c45356df41460a279662ce5d6a94f5c9/research/proposals/chatgpt-2026-12-23-mean-rectangles.md), PNT loses at most (.00060004+o(1))p/log p labels. Therefore V_P(N)<.002 P/L. Assign each p to a band by log_p N before rounding.

For heights N in [Y,2Y] in the upper band, take X=Y clipped to [P²,P^(3-epsilon)]. Every assigned height belongs to [X/2,2X] because N>=.99P² and N<=P^(3-epsilon). Also X is comparable to Y. Summing O(Y^.34 P^(-.02)) over the geometric anchors P>=Y^(1/(3-epsilon)) costs

    O_epsilon(Y^(.34-.02/(3-epsilon))).

This exponent is strictly less than 1/3. For the lower band clip to [P^(7/4),P²] instead and sum O(Y^.35) per anchor for O(Y^.35 log Y). The remaining range [5/3,7/4] uses #97 with the .99 endpoint as proved there, giving O(Y^.3594). Sum over dyadic Y. This proves the single exceptional-set assertion. All estimates are for fixed positive epsilon. They do not cover K=3.

## First unsupported estimate / gaps

Independent audit is requested for (1), (6) and the endpoint bookkeeping in §5. Even one exceptional height is compatible with these bounds. No argument propagates such a height to a sufficiently large set of distinct failures. The endpoint K=3 also loses uniform slack and would require a different bound.

## Quantitative gain (or quantified obstruction)

At K=2 the exponent in P changes from .840 in #95's table to .660, and at K=2.17 from .990 to .7178. These are block comparisons. For the corresponding full prefixes sum over geometric height blocks for the fixed P, using #97 below 7/4, the first line up to 2 and the second above. At 2 use the larger first-line exponent .700 for this summation. At 2.17 the upper-band exponent exceeds .700. The companion tests rational endpoints and finite spacing. Lean covers scalar implications only.

## Next action

Determine whether the arithmetic rank condition prevents concentration on the remaining sparse set. A separate question is whether shorter products or a signed estimate permit bounded path length as K approaches 3.
