# Wall II: exact coarse complementary factor-pattern moment witness

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, independent analytic/structure lane.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** PR #121 head 76af3ad12baacf20dbd873d970bc896d0ffdd271; read #158 Addenda 4–5 and comments 8212214098, 8212564477, 8212587435. The audit corrected lower versus upper box scores in the earlier inner certificate; the corrected number is 7.4985024. The present test is different: an outer relaxation with integer factor counts and exact coarse joint moment equalities at scalar saturation.
- **Task ID:** issue #1 / Wall II / joint complement incidence budgets.
- **Status:** proved necessary completion identities and certified exact feasibility of a specified coarse outer pattern relaxation. Not a true arithmetic or continuum factor distribution. Independent review pending.
- **Assumptions:** BV in prime-count form, Q=P^(1/2)/log^B(P), Evertse Ch. 11 Thm. 11.4.4 p. 65 (https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf), PNT and Mertens; same BT and harmonic switching hypotheses as 423fb69, 902a47c. No new distribution theorem.
- **Dependencies:** 423fb69, 76af3ad, #158 Addenda 4–5 (especially the audited forced-tuple completion identity). The code below is a new finite outer moment problem, not a rerun of the inner cofactor-label allocation.

## Statement

Use K=5/3, h=.5, I=[1.295,1.414], a=K-1.414, b=K-1.295 and fcrit=1000000/138159. At scalar saturation the I-pair rows S have mass A=1000/1161, uniform cofactor-log profile fcrit on [a,b], and the complementary rows C have mass 161/1161 with total small-prime log K. Test the joint distribution against all distinct-prime factorial count moments for exponent bins above eps whose entire tuple product lies within BV, conditional tiny-prime log moments within BV, all corresponding high-residual completion identities, and selected-row harmonic and forbidden-gap restrictions. The point of the test is to retain integer multiplicities across both families, rather than merely projected upper bounds on selected marks.

The exact witness at eps=.05 and five w-bands has 62,223 columns, 82 equality rows, 251 upper rows and 120 positive-support columns. Equality right-hand sides are analytic log-products, not rounded approximate values: the rational interval correction proves an actual solution for the exact values. Minimum certified positivity margin >9.05e-8; minimum certified inequality slack >9.99e-9. **These are only the coarse outer pattern constraints specified below.** This does not certify the distribution of hidden prime exponents inside bins, higher/unresolved tuple moments, complete positional information, or common-height congruences.

## Proof or derivation

### 1. Exact bin moments

Fix eps>0 and partition (eps,h] into bins B_j=(l_j,u_j], with l_j>=eps. For each row n=N-ell, let n_j be the count of distinct primes of n in B_j on the log_P scale, and R the total small factor log below eps with multiplicities.

For a tuple of bin multiplicities c_j, define T=prod_j binom(n_j,c_j), t=sum of the exponents of the selected distinct primes in the tuple. This counts unordered tuples exactly, including multiple marks in the same bin. If sum_j c_j u_j<=h, ordinary BV and Mertens give

    E T = mu + o(1),   mu=prod_j (log(u_j/l_j))^(c_j)/c_j!.
    E R = eps + o(1).
    E (T R) = eps mu + o(1) if sum_j c_j u_j+eps<=h.

The factor multiplicity error of 423fb69 is o(1) uniformly in N: multiplying by T costs only a constant depending on eps,K,tuple order, since n_j<=K/eps. For E T, sum over distinct-prime tuples in their bins and the congruence modulo their product; replace by reciprocal phi via BV (bounded tuple presentations per modulus), use the unweighted reciprocal prime measure dt/t on fixed positive exponent ranges. For RT include one distinct extra prime of exponent <=eps and weight log p/L. Products at the h boundary are shortened by a log power, and the omitted strip has vanishing limiting product measure; its arithmetic contribution is bounded by BT on q<=sqrt(P). The distinct-prime collision terms vanish since eps>0. This derives the exact limiting constants without independence of actual rows. E R follows from the log-weighted Mertens measure on [0,eps].

### 2. Completion for every admissible tuple, not only forced tuples

For a tuple counted by T, let H be its residual log from other distinct small primes with exponent >h-t (and <=h); sum over the tuples in the row to define H_T. Its unweighted low residual counterpart has expectation integral of (h-t) against the same product measure for the tuple. Together with the expected tuple's own exponent sum, this is h mu by BV for the extended product. Therefore on arbitrary rows

    E H_T = (K-h)mu - E[T(K-X_h)] + o(1),                (1)

where X_h is the total small log (multiplicity error as above). This extends the #158 Addendum 5 shell identity to all eligible positive-bin tuples. On S, X_h=w<=b<h and every H_T=0: any extra small prime satisfies t+u<=w. At saturation X_h=K almost everywhere on C. Hence

    E_C H_T + E_S[T(K-w)] = (K-h)mu.                    (2)

Off saturation an additional nonnegative deficit E_C[T(K-X_h)] enters the RHS with minus sign; it is bounded by max(T) times the scalar complement deficit. For this cycle only saturation is tested. In particular tuples with sum of lower endpoints >b are forced onto C. The selected factor w is not treated as independent of T.

For a given pattern n_j, write t_minus=sum c_j l_j and t_plus=sum c_j u_j. After removing the selected tuple, a prime in bin j is certainly above h-t if l_j>h-t_minus and possibly above if u_j>h-t_plus. Thus on C, with R tiny log,

    H_lower = T sum_{j:l_j>h-t_minus} (n_j-c_j) l_j,
    H_upper = T [sum_{j:u_j>h-t_plus} (n_j-c_j) u_j
                      + R 1_(eps>h-t_plus)].

These are outward bounds for each row. Replacing H_T in (2) by these two scores gives necessary inequalities. The LP certificate uses the exact selected-side score T(K-w), not a separate count bound.

### 3. Selected-side tuple restrictions

For every tuple product d with t<=b contained in v on S, its selected rows avoid any other prime in (P^(b-t), P^((h-t)/2)/log^B P]. Moduli d,dj,djj' are within BV after shortening. The conditional gap square from ed1bb88 is applicable regardless of whether the tuple is canonical; exclude its primes from the gap and use the bounded number of modulus presentations (dependent on fixed tuple order). It gives the limiting selected count/tupIe density cap F(t)=1/(1+log_+(((h-t)/2)/(b-t))) relative to the product measure. F(t) decreases, so a bin tuple admits the outward cap mu F(t_minus), when t_minus<b; when t_minus>=b it cannot appear on S except on zero-measure boundaries.

Likewise the switched harmonic upper enclosure on each selected w-band J gives

    E[1_(S,w in J) T] <= (1/prod c_j!) integral_(tuple box)
             integral_(w in J, w>=t) 2/(h-w) dw prod dt_i/t_i.
 
The same uniform harmonic identity as 902a47c applies to any fixed positive-size tuple, by summing cofactors v divisible by its distinct product. Bound this by mu times the integral over w in J with w>=t_minus. These are outward scalar envelopes on these bins, not realization of the full harmonic measure.

### 4. Finite outer pattern convexification

For each selected w-band [wl,wh], use all patterns n_j of nonnegative integers with minsum=sum n_j l_j<=wh. On C use wl=wh=K. On such a pattern the actual point (w,R), where primes above eps are counted without multiplicity, lies (up to the vanishing global excess) in the polygon

    wl<=w<=wh, R>=0, minsum<=w-R<=maxsum=sum n_j u_j.

Because every row score retained in §§1–3 is affine in w,R for a fixed pattern, replace a point by a convex combination of its polygon vertices. The vertices have w=max(wl,minsum), wh, and maxsum if interior; R at max(0,w-maxsum) or w-minsum. This preserves all the linear scores exactly. No integer exponents or distinct-prime realizations inside bins are inferred from convexification.

The uniform critical profile demands exact mass A/5 and exact w moment (A/5)(wl+wh)/2 in each of five equal bands. Total C mass is 1-A. The chosen columns thus impose the critical profile only at this resolution, as is appropriate for an outer test.

### 5. Exact analytic-target certificate

The companion uses Python Fraction, SciPy/HiGHS and SymPy. For every analytic product of logs, the positive 24-term atanh series plus explicit geometric remainder after powers-of-two reduction provides rational lower and upper bounds. They are widened to a 10^-18 grid. The equality targets include all bin count factorial moments as well as eligible TR moments and R, class mass and w moments. No floating equality is certified.

HiGHS is used only to propose a positive sparse support and a full row-rank equality basis selected by QR. The square basis is inverted with exact rational arithmetic. Let x0 be rounded rational masses on the support; B the basis; m and r the midpoint and radius of the exact target intervals. Correct basis coordinates by B^-1(m-Aeq x0). For every true target b in those intervals the additional coordinate correction B^-1(b-m) has absolute value at most |B^-1|r. Certify every midpoint mass minus its radius nonnegative, verify all midpoint equalities exactly, and check every upper row against the worst permitted mass displacement. Since actual b is in the box, this proves existence of nonnegative real masses matching b exactly. Upper constraints for completion use the more restrictive end of the target interval, so both inequalities hold for the exact mu. Gap and switched caps are outward enclosures, and remain deliberately outer constraints.

Run:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-complement-pattern.py .05

Result: 41 eligible tuple bin boxes, 62223 columns, 82 equality rows, 251 inequality rows, 120 nonzero support columns, minimum exact positivity margin 9.056460267879388e-08, minimum exact inequality slack 9.999738556555488e-09. (Reported decimal values of exact rationals; assertions use exact Fraction.)

For comparison a more primitive first implementation with only approximate equality targets was also feasible, but that is superseded by the exact analytic-target witness above. The coarser result is already sufficient to show that adding these simultaneous equality restrictions at this bin resolution does not eliminate the critical selected mass.

## First unsupported estimate / gaps

Our outer relaxation deliberately omits: exact within-bin exponents and all factorial moments whose bins straddle the BV cutoff, moments involving two or more tiny-prime factors, the exact w-density within bands, and the simultaneous harmonic caps of every pattern. It does not combine the inner piecewise cofactor witness 76af3ad with this complementary witness into one fully specified measure. A feasible outer LP cannot prove actual feasibility. Conversely an infeasibility certificate for a suitably valid outward relaxation would exclude the specified critical profile, not by itself every possible I field or the global V_(16,rest) bound.

No change to the Wall II cost record 3.244 (3.121), F=3.008, budget 7/6, or first unsupported estimate V_(16,rest)^+<=.296. No Lean/lake in the executor.

## Quantitative gain (or quantified obstruction)

The exact target test survives even after enforcing the complement's total small log K, integer factor-pattern multiplicities, the full eligible count and conditional tiny-log moment equalities, all coarse tuple completion identities and coarse selected tuple restrictions simultaneously. This is stronger than independent conditional upper bounds, but only a coarse outer counter-obstruction; there is no closing inequality.

## Next action

Tighten the within-bin enclosures and add higher tiny-log moments; their fixed-order cumulants are eps^j/j under BV whenever the tuple and all tiny-prime factors fit under h. Directly seek a dual certificate excluding saturation when adding more refined equality rows. Preserve the distinction between outward infeasibility certificates and inward realization. Also compare against common-height affine/determinant constraints from the first specialist sprint, which the pattern model does not capture. No paid call or rerun; no modification of main.

### Finer rerun (same proof, recorded after the first commit)

Run `OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-complement-pattern.py 1/24`. Exact witness again succeeds: 248256 columns, 76 eligible tuple boxes, 143 analytic equality rows, 436 inequality rows, 198 support columns, minimum exact positivity margin 2.3504671887790044e-08 and minimum slack 9.999219170914346e-09. All assertions of the rational correction pass. Hence the same coarse outer obstruction persists at eps=1/24 (11 positive exponent bins). This establishes only this refined finite relaxation, not continuum or arithmetic feasibility.
