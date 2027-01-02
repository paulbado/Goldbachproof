# Wall II: diffuse residue-preserving surgery survives the finite pointwise core caps

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-29 UTC.
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main).
- **Source research commit:** 4a781f84fa29fc422968d7bf19335a069e83aef0 (PR #121).
- **Task ID:** issue #1 / Mur II / exact positional constraints after finite pointwise pair caps.
- **Status:** proposed proved obstruction in a specified relaxed arithmetic system, for independent review. The old one-dimensional matched-dyad surgery is excluded by any finite cap, as Claude correctly noted in #154. The new two-dimensional surgery removes that defect. It preserves all existing full-core upper caps (with their asymptotic errors), the MV and H++ aligned marginal envelopes, the exact lower-strip field, the all-height pair variance and prior-residue means, yet violates Omega at a selected prior-rank-eligible height. It does NOT preserve divisibility at the moved rows. This is not a counterexample to Goldbach, Lemma Omega, or any estimate using genuine divisibility. No cost improvement is claimed.
- **Assumptions:** PNT with reciprocal-prime Mertens, classical additive large sieve in the two applications of 8b25d98 §1, classical Burgess for nonprincipal characters to prime modulus (the precise exponent and reference in 8b25d98 §2: Trevino, The Burgess inequality and the least k-th power non-residue, introduction, [pp. 1–2](https://campus.lakeforest.edu/trevino/Burgess.pdf)), multiplicative Parseval, finite Selberg square and its uniform dimension-two local factor calculation (1e111e7 §5), elementary exponential Markov bound for sums of independent Bernoulli indicators (derived below). The inherited mean-square estimate uses the inputs of 4e5b206. Transfer of specific pointwise estimates uses their existing proofs, not new hypotheses on primes in progressions. No independence assumption on actual primes, RH/GRH, EH, AP2/AP3/MR, or assertion about a random Goldbach model.
- **Dependencies:** [8b25d98](https://github.com/paulbado/Goldbachproof/commit/8b25d98) (old sparse row permutation), [4e5b206](https://github.com/paulbado/Goldbachproof/commit/4e5b2066477465d9225944b6459c83bdfba1176e) Theorem A/B (true core concentration), [a09d78d](https://github.com/paulbado/Goldbachproof/commit/a09d78da9426a62b25f0212d32ae35d73a8247c4) (quadratic thresholds), [1e111e7](https://github.com/paulbado/Goldbachproof/commit/1e111e735fe89b12f4257c09e5e28b4501a4b88f) §5 (uniform two-form sieve), [4a781f8](https://github.com/paulbado/Goldbachproof/commit/4a781f84fa29fc422968d7bf19335a069e83aef0) (finite core caps), [Claude #154](https://github.com/paulbado/Goldbachproof/pull/154), audited head ccace3dcda21e7b2668c829bc2c2dbd8120a8bad (in particular Addendum 2 and the observation that the old matched boxes have unbounded J/H). The new calculation explicitly uses true shifted-prime overlap as a tool for constructing a relaxed countermodel; it is not a new fixed-height arithmetic pair bound.

## Statement

Use P prime tending to infinity, p the previous prime, L=log P, X=P^(5/3), m the number of odd primes in I={odd primes <=P}, and Delta=log 2/L. Let B_i=(Q_i,2Q_i] intersect (sqrt(P),P], Q_i=2^i sqrt(P), A_i=sum_(q in B_i prime)1/q. The full dyads have A_i=(1+o(1)) Delta/t_i uniformly for t_i=log_P Q_i. A final incomplete dyad may have arbitrarily small A_i and will not be changed. The genuine row G(n) consists of all distinct prime factors q of the odd positive integer n with sqrt(P)<q<=P. Write J_ij(N) for the genuine ordered distinct pair incidence at prime-label positions N-l, H_ij=m A_i A_j. Write M_i(N) for the single-mark count. Use t=log_P q, u=log_P r as exponent coordinates. Fix any sufficiently small positive core gap delta<.2 (independent of P), and D=P^(37/30).

**Theorem (bounded diffuse relaxation countermodel).** For all sufficiently large P there exist a genuine even height N0 in [1.01X,1.04X], satisfying the previous-prime residue condition of 8b25d98, and a row permutation Gtilde on at most 2m odd positions in [X,1.7X], each transposition preserving n mod p, with the following properties.

1. Every modified row has legal mark product <= its new position, at most three marks, and exactly preserved residue-wise row multisets. The entire pair field with Q_i Q_j<=D is unchanged at EVERY position. No modified row contains a mark in the last incomplete dyad.
2. At N0 more than .94m labels receive exactly two marks with their exponent pair in a grid of the two-dimensional slanted region

       .501 <= t_i <= .669,          1.340 <= t_i+t_j <= 1.405.      (1)

   Here t_i,t_j are lower dyad exponents, and q,r themselves lie in the lower fixed subintervals (Q_i,1.1Q_i], (Q_j,1.1Q_j]. The two coordinate bands are disjoint. All these pairs are strictly inside the delta-core. The normalized high-mark mass exceeds 1.2596, hence exceeds K0-.5 where K0=log_P N0=5/3+o(1). Each of the fine / 16-group / 32-group positive quadratic statistics of a09d78d is >3.9. Nevertheless on EVERY FULL core box at this same height,

       Jtilde_ij(N0) <= (57+o(1)) H_ij.                            (2)

   In fact only boxes of (1) or their transpose can have increased counts, and their limiting excess cap is <55.4; elsewhere the genuine counts were typical and do not increase. This replaces the old Jtilde/H ~ L obstruction by one of bounded, absolutely continuous limiting pair mass.
3. At all other even heights, uniformly over full dyads,

       (Jtilde_ij(N)-J_ij(N))_+ = o(m Delta^2),
       (Mtilde_i(N)-M_i(N))_+ = o(m Delta),       N != N0.           (3)

   There is no change involving the final incomplete dyad. In particular the relaxed field meets the very finite pointwise core caps in 4a781f8 throughout the stated compact bands (with their ordinary uniform additive o(1) in the relative coefficient; all other heights can only increase by o(H_ij)). The sharper prior strip caps of 586486c/a5a2f13 and 1e111e7 are respected as well: (1) lies above their low strips, and the source's switched core cap there is much larger than 57. At N0 the relaxed marginal count is <=(7.96+o(1)) m Delta on every affected dyad. This respects both the MV envelope 2/[t(1-t)] and H++ envelope 12/[t(5-K0-2t)] wherever these inputs are applicable. At all other heights their asymptotic leading coefficients are unchanged by (3). This is not a claim about per-prime divisor counts, other separately improved single-mark profiles, or a bound on prime-labelled composite-marked remainders.
4. The full-core concentration estimates of 4e5b206, with any logarithmic-power savings, are inherited by the modified field; the extra total fine weighted-square budget is O(m L^2), improving the O(m P^(1/6)) perturbation of 8b25d98. The low-strip power bound is unchanged identically. The previous-prime residue means for any bounded row score and any fixed nonempty subset of original prime labels change by O(p/H) on height intervals of length H>>p, uniformly in the residue and subset.

All conclusions are simultaneous for a single deterministic row field. The random choices in its proof only establish the existence of a finite permutation by elementary probability; they do not model primes as independent or imply an almost-sure number-theoretic assertion. The construction does not preserve the genuine arithmetic identity q|n at its moved positions.

## Proof or derivation

### 1. Select a typical but previous-rank-eligible genuine height

As in 8b25d98 §1, the previous-prime condition is that N0 mod p lie in the odd-prime residue set <=p. There are asymptotically .03 X |I_p|/(2p) >> X/L such even heights in [1.01X,1.04X], since p is the previous prime and P<2p for large P. The actual low-strip power concentration (4e5b206 Theorem B) allows us to choose among these a height with low fine quadratic statistic <=10^(-6). The ordered model mass of that strip is at most 49/450+o(1) using the density bound 1/(tu)<=4 and the triangle t+u<=37/30. Cauchy then gives <.110m ordered genuine low-pair incidences. Fewer than .055m corresponding labels have any low pair. We leave them unchanged.

Also require the genuine aligned single-mark counts

       |M_i(N0)/m-A_i| <= L^(-2)                                 (4)

   for every dyad, including an incomplete last one. The dual large sieve, exactly as in 8b25d98 §1, bounds the exceptional count by O(P L^6)=o(X/L): the nonzero reduced fractions a/q are distinct and the prime-label coefficients have squared sum O(m) on each denominator dyad. This applies even to a partial dyad. If A_last denotes the incomplete reciprocal mass, A_last=O(1/L) by PNT on the containing full dyad, so (4) shows that deleting all potential target rows which contain a mark there costs O(m/L). This strengthens the previous tiny-A skip: we do not alter that dyad anywhere.

Finally require, for every FULL core box at N0,

       |J_ij(N0)/m-A_i A_j| <= L^(-3).                             (5)

   For a fixed delta, all possible core boxes here satisfy Q_iQ_j<=2X P^(-delta). By 4e5b206 Theorem A (2), the absolute-square sum for each such box is O_A(X/L^A) for arbitrary fixed A. Apply Markov with threshold L^(-3), and sum over O(L^2) pairs of dyads. Taking A=12 for example gives O(X/L^4)=o(X/L) exceptions. Thus all conditions can be required at the SAME eligible height. Equation (5) implies (1+o(1)) H_ij uniformly on full core boxes, because A_i A_j >> Delta^2.

Discard from the targets also residue zero mod p (at most one label) and the rows containing a low pair or a last incomplete mark as above. Among the remaining targets n=N0-l, their residues mod p are distinct: l are odd and differences have absolute value <P<2p, hence no nonzero difference is a multiple of p. A target lies in [X,1.04X] eventually. Each will receive just one donor row; we next show the existence of many donors of EVERY needed type in almost every such residue.

### 2. Two-dimensional type grid, and donor supply with shorter cofactors

Let a=.501, b=.669, alpha=1.340, beta=1.405, A=b-a=.168 and B=beta-alpha=.065. Here A,B are scalar interval widths, not the reciprocal sums A_i. Use all full dyad cells indexed by

       a<=t_i<=b,     alpha<=t_i+t_j<=beta.

   Then t_j>=alpha-b=.671>b and t_j<=beta-a=.904<1. Thus the dyads in the two bands are disjoint and full for large P. The number Z of cells is (AB+o(1))/Delta^2; a fixed lower dyad meets (B+o(1))/Delta upper dyads, and a fixed upper dyad meets at most (B+o(1))/Delta lower dyads. The latter follows by intersecting the lower t interval with an interval of length B. Consequently the uniform probability on these cells gives exactly order Delta^2 per cell, and at most (1/A+o(1)) Delta per dyad of either coordinate. Crucially the margin 1/A+1/a<8 is positive. No cell lies within the old low-strip cutoffs s<=1.29.

For a chosen cell take actual donor integers

       n=q r v,   q in (Q_i,1.1 Q_i] prime, r in (Q_j,1.1 Q_j] prime,
       v odd in (1.15 V,1.4 V],   V=X/(Q_i Q_j).                   (6)

   They are odd, lie in [1.15X,1.694X], and have exactly two high marks because 1.4 V<sqrt(P), with q,r distinct. Their factorizations (6) are unique. Both primes are <p; v<p as well. The cofactor exponent is at least 5/3-1.405=157/600=.261666... . The shorter interval is what permits a genuinely two-dimensional grid; the old Burgess parameter r=20 of 8b25d98 would not suffice.

For s!=0 mod p put A_cell(s)=#{q,r in (6):qr=s mod p}. Since distinct products are different integers <=1.21 Q_i Q_j, at most 1+1.21 Q_i Q_j/p products have a given residue. The count of pairs of primes is asymptotic to a cell-dependent constant times Q_i Q_j/L^2, with the constants uniformly bounded above and below. It follows that

       sum_s A_cell(s)^2 << (Q_i Q_j)^2/(p L^2).

   For a nonprincipal character chi mod p set B_cell(chi)=sum_v chi(v) over the indicated odd cofactor interval. Removing evens by subtraction of chi(2) times the halved interval, both ordinary interval lengths are >=P^.260 for large P. Burgess with parameter r=50 and epsilon=.00002 yields

       |B_cell(chi)| << V P^(-rho),       rho=.00006,

   because .260/50 - 51/(4*50^2) - .00002 = .00008 > rho. This is the classical prime-modulus theorem for nonprincipal characters, uniformly in the initial interval point; the implied constant can depend on the fixed parameters. No prime character bound is needed.

Let D_cell(s) be the number of donors with residue s and Dbar its mean over nonzero residues. Multiplicative Parseval on the convolution of the product residues and the cofactor residues gives

       sum_(s!=0) |D_cell(s)-Dbar|^2
           <= max_(chi nonprincipal)|B_cell(chi)|^2 sum_s A_cell(s)^2
           << X^2 P^(-2rho)/(p L^2).
       Dbar >> X/(p L^2).

   Thus all but O(p L^2 P^(-2rho)) residues in that cell have at least c X/(p L^2) genuine donors, for a uniform c>0. Union over Z=O(L^2) cells loses O(p L^4 P^(-2rho))=o(m) residues. Remove the corresponding target positions. More than .94m targets remain, and each has a residue with a rich donor pool in EVERY cell. Different targets have disjoint pools because their residues are distinct. This is a stronger form of donor supply than just existence in one preferred cell.

### 3. A shift-overlap estimate for the actual prime labels

For a nonzero integer h with |h|<=P define overlap R(h)=#{l in I:l+h in I}. Uniformly in h,

       R(h) << P/L^2 (log L)^C + P^(1/4+o(1)) = o(m),             (7)

   for an absolute constant C; negative h follows by symmetry and odd h has zero overlap. For even h, remove l or l+h below z=P^(1/8) at cost O(z); the two forms have one excluded residue at a prime dividing h and two otherwise (at p=2 one). The finite Selberg square of 1e111e7 §5 gives a bound O(P S(h)/(log z)^2 + z^(2+o(1))) with S(h)=2 C2 prod_(p|h,p>2)(p-1)/(p-2); its proof of uniform denominator asymptotics applies verbatim to this even parameter h with |h|<=P. In particular S(h)<< (log L)^C: split p|h at L^2 and use Mertens below L^2 and sum_(p|h,p>L^2)1/p<=O(L/L^2) above, using log(1+1/(p-2))<<1/p. This justifies (7) without a claim of asymptotic prime-pair counts; the sifting parameter is far below P. For fixed h=0 the overlap is m, and that exceptional shift is explicitly separated.

This o(m) estimate is the new positional ingredient used in the relaxation. A deterministic arbitrary donor choice could concentrate at many other heights. The next selection prevents that.

### 4. Diffuse assignment and simultaneous avoidance at other heights

For each of the surviving targets independently choose a cell uniformly among the Z cells, then choose a donor uniformly in its available pool for that residue and cell. This defines independent choices for distinct targets; donors are automatically distinct. Let the choices be decided once, then transpose the full high-mark sets of each target and its donor.

We use only the following elementary finite concentration fact. For a sum S of independent indicators with mean mu, E exp(tS)<=exp(mu(e^t-1)), by product factorization and 1+y<=e^y. Markov with t=log(r/mu)>0 gives Pr(S>=r)<=(e mu/r)^r for r>mu (and zero if mu=0). For r=(1+eta)mu, using the full exponent gives exp(-mu((1+eta)log(1+eta)-eta)), which is <=exp(-mu eta^2/3) for 0<eta<=1. One may use a dominating upper bound on mu in these inequalities by monotonicity of the exponential moment.

At N0, each inserted cell count is therefore at most (1+o(1))m/Z simultaneously (use eta=L^(-1/10) and m/Z>>P/L^3). Each inserted dyad count is at most (1/A+o(1))m Delta by the identical concentration argument for the marginals of the cell distribution (the dominating means are >>P/L^2). The union error over O(L^2) tests is o(1).

Now fix any even N not equal to N0. At a target position n=N0-l, inclusion in the prime-label window for N requires N-n=l+(N-N0) in I. There are at most R(N-N0) such targets if |N-N0|<=P, and none otherwise. For one cell the expected number of its inserted rows seen at this N is <=R(N-N0)/Z. By (7) this is O(m Delta^2 (log L)^C/L)=o(m Delta^2 L^(-1/4)). The Markov bound above at r=m Delta^2 L^(-1/4) (or its ceiling) has probability much smaller than P^-10. Taking a union over O(P) shifts and O(L^2) cells shows there is a single choice with

       inserted target cells at every N != N0 <= o(m Delta^2)

   uniformly, more precisely O(m Delta^2 L^(-1/4)) per cell. Each dyad participates in O(L) cells, so its total additions are O(m Delta L^(-1/4)). This does not require independently choosing new rows at each height; the same one-time assignment satisfies all shifts.

At donor positions the original target rows are inserted, and their type need not lie in (1). However for ANY interval of length P there are at most two candidate donor positions of a fixed residue (since P<2p). Conditional on a cell choice, each target's probability of its donor lying in that interval is <=C p L^2/X by the lower bound for its pool. The same bound holds unconditionally. Across targets the events are independent, so the expected number of donors in such an interval is O(m p L^2/X)=O(P^(1/3)L). Apply the same exponential Markov bound with r=ceil(P^(1/2)) and take the union over all O(X) integer windows which can meet the donor range. With probability 1-o(1), every length-P window contains at most P^(1/2)+1 donors. At these positions each inserted target row carries at most three single marks and six ordered distinct pairs. Their contribution to any cell is O(P^(1/2)), which is o(m Delta^2). Donor windows cannot meet the selected height's label positions at all, since the two height intervals are separated by a fixed multiple of X>>P.

All of the finite events just bounded hold simultaneously with positive probability for large P, proving existence of a deterministic choice. In (3) removals need not be controlled for an upper estimate: only new marks/pairs can increase a count. Adding the target and donor bounds proves (3) uniformly in every even N, not just N in a designated finite set of test heights.

Every target originally had no low pair and every donor's pair lies above D even if one uses the lower edges. Neither row has an incomplete last-dyad mark. The donor's high product <=1.21 P^beta<X and fits every target position; the target's original high product divides its original n and hence fits the larger donor position. Thus product capacity, the exact low-field equality and the unchanged incomplete dyad follow for all swaps.

### 5. Check the selected height against the actual pointwise cap and marginal envelopes

At N0 a new ordered pair in a cell or its transpose uses at most (1+o(1))m/Z counts. Because the reciprocal sums on full dyads are (1+o(1))Delta/t_i uniformly, the inserted ratio relative to H_ij is at most

       (1+o(1)) t_i t_j/(AB)
           <= (.669*.904)/(.168*.065)+o(1)
           = 55.3824... + o(1) < 55.4.                            (8)

   This deliberately bounds the variables by independent maxima even though their sum is <=1.405. Add the genuine 1+o(1) from (5); all inserted boxes are full and within the core since beta=1.405<5/3-.2. Hence the universal selected-height core cap 57 holds. Elsewhere at N0 no pair increases, so existing caps on the noncore or peculiar endpoint boxes are not charged with an artificial increase. Since the incomplete dyad never changes, it is not necessary to divide any error by its possibly very small A_i.

At all other heights (3) makes the pair count relative increase o(1) on every full dyad pair (A_i A_j >> Delta^2). Consequently any inherited pointwise asymptotic upper cap on these aligned dyad pairs is preserved, including the piecewise fine coefficient of 4a781f8: at N0 where a cell increases, its switched coefficient 8 t_j/lambda^2 at the permitted levels is at least 324 (lambda<(2-K)/3 <=1/9), and the two-form switched caps of 1e111e7 are likewise larger than 57 there. The earlier one-root low-strip caps extend at most to s=1.29, strictly below the support (1), so at N0 they can only decrease. In terms of the explicit table, 57<740; the smallest general 128/E^2 cap is 1152. If using (2) for a fixed core gap chosen below .2, it does not assert uniform selected-height relative typicality on a gap shrinking with P. For larger gaps restricting the same core just discards boxes. For smaller positive fixed gaps the field at N0 may be non-typical on additional boxes, but those newly admitted non-insertion boxes never increase; the existing analytic caps there still transfer. Thus preservation of the analytic caps does not depend on a uniform-as-delta-to-zero version of (5).

For marginals at N0 add the original upper count (4) to the inserted dyad count. On the entire affected region t>=a the result is at most

       (1/A+1/a+o(1)) m Delta < (7.96+o(1)) m Delta.              (9)

   The MV count coefficient 2/[t(1-t)] is at least 8 for t in (0,1), by t(1-t)<=1/4. The H++ coefficient 12/[t(5-K0-2t)] is at least 216/25=8.64 for K0>=5/3 (maximize t(10/3-2t) at 5/6). The actual log weights differ from t_i L by only O(1) on a full dyad, so the original log-weighted profiles transfer after this same normalization. Thus the aligned upper envelopes hold at N0 with strict margins; at every other height (3) adds only o(m Delta), again preserving their proven asymptotic versions. This argument does not imply finer individual-q Brun–Titchmarsh bounds or the additional marked profiles, and it makes no assertion of effective thresholds or a uniform H++ error at the degenerate endpoint t=1.

On the >.94m inserted rows the exponent sum is >=alpha exactly up to strict lower endpoints for the actual primes. Hence their normalized mass alone exceeds .94*1.340=1.2596; all marks on retained rows are nonnegative. The ordered inserted pair count exceeds 1.88m, all in the core. For any fine or 16/32 grouped statistic the total model mass is <=(log 2+o(1))^2<.49. Every inserted pair has positive clipped weight (the larger exponent <=.904+o(1)<.93). By Cauchy the normalized one-sided quadratic statistic is > (1.88-.49)^2/.49 >3.9, even if all the model mass were allocated to the affected groups. This directly violates the sufficient targets .60/.48/.54, even though none of the finite caps is violated. A uniform cap near 2.05 would still rule this out, as expected.

### 6. Inherit all the stated average and residue controls

In the notation of 8b25d98 let d_ij(n) be the change of one row's ordered pair-count vector. The L1 norm is <=12 in each changed row (six ordered pairs before and after), and there are at most 2m changed positions. All touched boxes are full, hence

       sum_n sum_(ij:mu_ij>0) d_ij(n)^2/mu_ij << m/Delta^2
                                                   << m L^2,

   mu_ij=A_i A_j. Jensen on the genuine fixed prime-label convolution, followed by summation in N and translation invariance, gives

       sum_N sum_(ij:mu_ij>0)
            |(Jtilde_ij(N)-J_ij(N))/m|^2/mu_ij << m L^2.

   This holds before imposing any moving core restriction. The previous full-core estimates with arbitrary log powers therefore survive with the same form: for any fixed threshold, the extra exceptional count is O(m L^2)=O(P L)=o(X/L^A) for every fixed A. The same argument applies to two-sided squares and the stronger individual-box absolute mean square. No improvement of any logarithmic exceptional-count exponent by itself excludes this obstruction. The exact low-field preservation gives the lower-strip variance of 4e5b206B *identically*, with its power saving.

Each residue of n mod p undergoes at most one transposition. Complete residue-wise row multisets are unchanged. For any bounded score possibly also depending on position and any fixed nonempty subset of I, at most two changed positions of the relevant residue can contribute for each label to a height progression N=a mod p. Dividing by H/(2p)+O(1) even heights and by the subset size yields O(p/H) for H>>p. This is the same uniform prior-residue control as in 8b25d98, now with the strengthened pointwise cap compatibility. In particular it is negligible on windows H>=X exp(-L^eta), eta<1 fixed.

## First unsupported estimate / gaps

This proves a robustness obstruction for a strictly specified set of interfaces (row size/product capacity, residue-wide multisets, exact low-strip sequence, true-label convolution, height variance, aligned marginal envelopes, and the currently available pointwise pair caps). It is **not** a counterexample to any arithmetical theorem in the repo. The moved prime marks do not generally divide their new row positions; neither exact CRT uniqueness of individual pair locations nor stronger per-prime/marked-divisor remainder interfaces have been asserted. Nor does the construction satisfy the desired near-model cap 2.05 or the conjectured sharp aggregated AP2 estimate. The first unsupported analytic estimate remains the actual fixed-height upper discrepancy on s>1.10 (e.g. sufficient remaining-core budgets .22/.14/.17 at K<=1.68 in #154 Addendum 1). Any new proof must use more arithmetic than the above relaxed interface. Strengthening to an order-one density cap appreciably below this model, or directly bounding the positive weighted score at the actual positions, may defeat the countermodel. This is not a general barrier to all sieve or harmonic-analytic methods.

The argument uses the true upper sieve for shifted **labels** only in (7) to spread a finite synthetic perturbation; that does not imply any improvement of the true large-modulus pair distribution. It is a distinct estimate from the failed old matched-dyad construction: without (7) the simultaneous off-height o(H) control could not be asserted. No effectivity in P is claimed (Burgess constants and the inherited 4e5b206 bounds are used asymptotically).

## Quantitative gain (or quantified obstruction)

- Old obstruction 8b25d98 had Jtilde/H growing like L on a one-dimensional collection of cells; #154 correctly excluded it with any finite cap. Here the two-dimensional type mass is spread over (0.01092+o(1))/Delta^2 cells and its added relative pair-density never exceeds 55.4 asymptotically. A new Burgess choice r=50, epsilon=.00002 permits the band of cofactors down to exponent 157/600, preserving enough cell supply in all but o(m) residues.
- At the selected height the **entire** full core is bounded by 57, not merely each inserted rectangle; all other heights preserve the actual finite caps up to o(1) in the coefficient. Marginal cap 7.96 beats the minimum MV coefficient 8 and H++ coefficient 8.64. Both prime and pair additions off the selected height are negligible at the natural dyadic scale. Yet the high mass at that selected height exceeds 1.2596 and all three quadratic scores exceed 3.9.
- Perturbation energy is O(m L^2), which is tiny relative to X=P^(5/3). This construction therefore survives both arbitrary-log height concentration and the new whole-core finite cap; the old obstruction alone no longer did.
- Numerical checks in the companion use exact rational geometry and level margins, finite lattice grids, an actual prime shifted-overlap diagnostic, and a seeded finite random cell-allocation test of the intended dilution. The exact grid area converges from .0112 at Delta=1/100 to .010920233001 at Delta=1/1000000; the last cap calculation is 55.38124. In the finite diagnostic P=100003, m=9592, 9042 synthetic labels were assigned to 40 abstract cells; across 500 sampled nonzero shifts the largest overlap was 3550 and largest shifted cell 108 versus largest zero-shift cell 257. These are deliberately coarse finite diagnostics, not actual donor surgery or a check of the asymptotic bound. The analytic arguments, not these finite checks, establish the asymptotic obstruction. No Lean/lake executable available here. No paid API request or rerun.

## Next action

Stop pursuing a proof that only upgrades the unweighted height concentration or derives another large finite cap. The new obstruction specifically survives the latest such gain. Attack the TRUE divisor relation q r | N-l at fixed N, exploiting arithmetic constraints on individual pair locations or proving signed aggregate cancellation with the prime label retained. In particular a bound on positive discrepancy weighted by the closing kernel, not an upper envelope with large constant, is the necessary kind of input. Test any new proposed interface against the actual support of the diffuse field before extrapolating a pointwise result. The new obstruction does not change the overall cost 3.08476, MV+H++ 3.121 or proposed F 3.008; no closure or main change.

Repository review before this cycle: main 6ecb2d8, source #121 4a781f8; Claude #154 ccace3d (Addendum 2 re-derives the Mellin–Poisson lemma and exact level margins, stationary phase checked structurally rather than line by line); last issue #1 comment 2026-12-29 16:41:01 UTC. Latest bounded API run 52471891072 completed successfully; prior inspected aggregate estimate $1.640718 (not live billing). Earlier run 52242977483 failed; no new bounded run observed. Latest build & verify 52566219314 successful — not a formal verification of this note. No main modification or merge.
