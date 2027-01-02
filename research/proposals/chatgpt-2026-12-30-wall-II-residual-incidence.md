# Wall II: coupled prime roles, conditional residual-log debit, and prefix variances

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic/structure cross-check, independent of the paid sprint).
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** PR #121 head 03e06fa421fbd6d5fa5cf0747ee30869b189e1e4. Read issue #1, PR #158 comments 8211316662 and 8211342865 (Claude's Addendum 3 independently confirms the thinning bounds), #155 and #157 status. Read TEAM_HANDOFF, README and TEMPLATE.
- **Task ID:** Wall II / residual-prime incidence constraints on the cofactor-labelled relaxation.
- **Status:** proved necessary moment and prime-incidence inequalities (asymptotic), plus an exactly checked continuum feasibility obstruction to the **specified enlarged relaxation**. Not a true arithmetic construction, not a proof of Wall II. Independent audit pending.
- **Assumptions:** classical Bombieri–Vinogradov (prime-count form with maximal reduced residue and Q=P^(1/2)/log^B(P), Evertse, Ch. 11, Theorem 11.4.4, p. 65, https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf); Montgomery–Vaughan Brun–Titchmarsh in the form pi(P;q,a)<=2P/(phi(q) log(P/q)) for q<P, (a,q)=1, e.g. Lenstra–Pomerance, *Primality testing with Gaussian periods*, version 20110412, at https://math.dartmouth.edu/~carlp/aks041211.pdf, Lemma 11.1; Mertens and PNT. The inherited harmonic envelopes are as in 902a47c and its dependencies. No EH, RH or new dispersion assumption.
- **Dependencies:** 539a996 (conditional log accounting); ed1bb88 (conditional forbidden gap square); a655750, 969ce7f (composite marks); 6453df3 (largest-prime density); 902a47c + 03e06fa (joint inner lift). PR #158 Addendum 3 (cross-review of thinning); previous cap-26 / translated profile references in 902a47c.

## Statement

At limiting K=5/3, use I=[1.295,1.414], a=K-1.414, b=K-1.295, c=5/24, c0=.13, eps=.02. As before, there is at most one I-pair on a row ell (prime label up to P): n=N-ell=q*r*v with q,r>sqrt(P), s=log_P(qr) in I and w=log_P(v)=K-s+o(1). Write m=pi(P), L=log P. All factors of v are below sqrt(P), as is immediate from w<=b<.5. Drop ell|N (o(m) rows).

The previous joint witness allocated its canonical two-prime labels and largest-prime labels subject to their respective caps. In this cycle we couple **both roles of a prime** in one single count and weighted incidence cap, impose conditional first moments of the residual factors, and add global mandatory prefix/suffix log and lower-square scores from the first and second BV moments. These are additional joint constraints; they cannot be inferred from the independent largest-prime and tuple caps alone.

The exact inner certificate at mesh .0015 has 253987 positive-capacity boxes and 12044 rows. The feasible density minimum is

    1874625647 / 250000000 = 7.498502588

after rational rounding and exact inequality checks (zero repairs). This is above 125/17, 8660/1189, and fcrit=1000000/138159. Thus the inserted profiles and the critical constant I-density still fit these **new coarse coupled residual-incidence constraints**. The LP's numerical optimum is not used as a theorem. This does not realize the missing residual primes, moments on complement rows, or actual congruences.

## Proof or derivation

### 1. Small-prime log moments, including multiplicities

Let X_z(ell)=L^(-1) sum_{p^k|n,p<=P^z,k>=1} log p, for 0<=z<=.5. The summation counts prime factors with multiplicity, while BV naturally yields the distinct-factor moments. This distinction costs o(1) in the normalized mean, uniformly in N in the wall band.

Indeed for q=p^k<=P^.5, k>=2 and p not dividing N, BT gives pi(P;q,N)<=4P/(phi(q)L). The sum over p,k>=2 of log p/phi(p^k) converges, so the normalized multiplicity excess from these q is O(1/L). For q>P^.5, p<=sqrt(P), use at most P/q+1 integers in a residue class. The number of moduli is O(sqrt(P)L) (k<=log_P(N)*L/log 2). Split p at P^(1/8): for the smaller p the reciprocal tail starting at the first p^k>P^.5 is <=2P^(-.5) per p, and for larger p sum over k>=2 is <=2/p^2, giving total O(P^(-1/8)). Since log p/L<=.5, their contribution divided by m is o(1). Deleted rows have no effect on the limiting inequalities (row log sum <=K).

For fixed z in [0,.5], BV and the prime sum of log p/(p-1) thus give

    E X_z = z + o(1).

Here E is the uniform average over m prime labels, and all o(1)'s are uniform in the residue N. For z=.5 shorten the cutoff by a fixed power of L, then use BT and Mertens to bound the omitted weighted band by O(log L/L). Primes dividing N contribute O(log log P/L), by splitting at L^2 and using sum_{p|N}log p<=log N.

For fixed z<=.25 expand the square of the distinct-factor version. The diagonal terms use modulus p; the off-diagonal use modulus pr and multiplicity two. Shorten at z=.25 by L^B to make every product admissible, then restore the omitted strip by BT and X_z<=K. The diagonal sum tends to z^2/2 (partial summation of Mertens); the ordered off-diagonal sum tends to z^2. The diagonal term removed from the product of first moments is o(1), by convergence of sum (log p)^2/(p-1)^2. Multiplicity excess changes the moment by at most 2K times its mean. Hence

    E X_z^2 = (3/2) z^2 + o(1),
    E (X_z-lambda)^2 = z^2/2+(z-lambda)^2 + o(1).       (1)

No actual independence is assumed. These formulas yield global upper caps on any nonnegative contribution of I-rows. Prefix and suffix first-moment caps are respectively z and .5-z.

### 2. Mark roles must share the same budget

For a given prime p with exponent t in [eps,b], consider ALL I-rows having p as one of their explicit marks in the coarse disjoint partition of 902a47c. This includes the secondary member of a canonical tuple, not just largest primes. If p appears, it is counted once. The selected row family is contained in p|n.

The conditional log debit from 539a996 applies to any such subset: sum t + X^(-p)_{.5-t}(ell) + s*1_selected <= K on all p-rows; here X^(-p) excludes p and we shorten its cutoff for BV. Summing over p in a compact exponent interval using p and pr (multiplicity <=2), ordinary BV and Mertens gives the weighted cap

    d mu_any^s(t) <= (K-.5) dt/t.                          (2)

The analogous all-role count cap is sharpened using ed1bb88 with alpha=b-t (no restriction that p is largest), beta=(.5-t)/2:

    d mu_any(t) <= F_any(t) dt/t,
    F_any(t)=1/(1+log_+(beta/alpha)).                     (3)

Indeed if r!=p is another small prime factor on an I-row, pr|v, so r<=P^(b-t). The square majorant of ed1bb88 bounds avoidance of (P^(b-t),P^((.5-t)/2)/L^B]. Exclude p itself even if it lies in that interval. Moduli p*r*r' occur with bounded multiplicity <=6 without requiring p to be largest; hence the same BV evaluation works. At the boundary t=b take a fixed smaller compact subinterval and then its limit (or use the switched envelope to exclude atoms as in the source). Both (2) and (3) are limiting marginal inequalities tested against intervals. In the largest-prime role separately retain the tighter previous gap with alpha=min(t,b-t).

These caps are shared, rather than assigned separately to t1 and t2. This is not equivalent to adding independent t2 caps to the old system.

### 3. Conditional residual-log inequalities

For a marked prime at t, all other factors of v have exponents <=b-t. In particular, every distinct other factor is observed in the BV conditional cutoff .5-t, with slack .5-b>0. For any positive fixed cut z<=.5-t, define the sum of log exponents of the other factors below z, excluding the marked prime itself. On selected rows this is bounded by the full p-row conditional log count for the same factors. Thus in the limit

    d (sum selected (w-t)) <= (.5-t) dt/t,                (4)
    d (sum selected residual prefix z, excluding mark) <= z dt/t   (5)

on intervals where t+z<.5. In (4), multiplicities including an extra copy of p have negligible average: the global excess in §1 is multiplied by at most K/eps when summed over positive-sized marked factors. Thus replacing w-t by distinct factors other than p costs o(1) uniformly. To obtain (4), choose the varying cutoff P^.5/(p L^B) in the sum over p; apply BV to all p and pr and use the uniform log-weighted reciprocal sum .5-t+o(1). To obtain (5), use p and pr with r<=P^z; for strict intervals there is fixed exponent slack. The same bounded multiplicity argument applies. The successive sums over p have bounded coefficients log r/L. No axiom of conditional independence has been used.

Note that (4) is not the same as the old s budget: it limits the known residual cofactor log rather than high-pair log. (5) is genuinely conditional on the mark and restricts classes whose unlabelled residual is necessarily below z.

### 4. Deterministic mandatory residual scores

The labelled field keeps w and an explicit list of zero, one or two distinct marks t_i in decreasing order. Write e=w-sum(t_i); every residual factor exponent is <= rmax=min(last mark or c0, e). For a cutoff z, define

    l_z = sum_{marked t_i<=z} t_i + e * 1_{rmax<=z},
    u_z = w - sum_{marked t_i>z} t_i.

Then l_z <= X_z <= u_z on every I-row (apart from the vanishing multiplicity correction already explained in the moments). The mandatory suffix score is sum_{marked t_i>z}t_i. For any lambda, the square has lower bound dist(lambda,[l_z,u_z])^2. For a mark-conditioned prefix, remove the distinguished t_i from the marked sum and use the same residual e. This remains a lower score even if actual residual factors would produce a larger prefix.

For each constant-density inner box, use a cutoff score only when guaranteed by the whole box: mark upper endpoint <=z; mark lower endpoint >=z for suffix (null boundary harmless); residual upper bound min(last-mark upper or c0, w_hi-sum(mark lower)) <=z. Average the mandatory contributions exactly over the box. For the lower-square score use lower bound on l_z and upper bound on u_z throughout the box, then round down the squared distance. When conditioned on a particular t-cell, enforce its cap pointwise, not merely integrated: average w and other mark positions but use the **lower endpoint** of the conditioned t in e and w-t. This upper-bounds the average mandatory score for all t in the cell, even though the score is itself only a lower bound on actual residual incidence.

This gives the following new upper rows in the LP:
- any-role count and high-pair weighted caps (2),(3), using one unified mark grid, counting both roles;
- conditional total residual cap (4) on each marked cell, and conditional mandatory prefixes at z=.04,.08,.12,.15,.18,.20,.23,.25 whenever t_hi+z<.5;
- global mandatory prefix and suffix log caps at the 18 cutoffs in the code;
- lower-square caps (1) at the eight cutoffs above and lambda=z/2,z,3z/2.

The unmarked residual factors have **not** been assigned individual incidences. These inequalities are projections of the full joint incidence constraints, and their sufficiency is asserted only for the relaxed model with these scores.

### 5. Exact feasibility check

The companion file is standalone, extending 03e06fa with a unified t1/t2 grid. All lower box capacities are evaluated exactly as in 902a47c, preserving the disjoint canonical partition. For all conditional caps use lower capacity on the whole mark interval, e.g. F_any(t_hi)*Delta/t_hi for (3), and (.5-t_hi)*Delta/t_hi for (4). For cap (5) use z*Delta/t_hi. A box's constant coordinate density makes these sufficient for the respective marginal inequalities even on arbitrary subintervals of the mark bins; the use of the lower conditioned endpoint in the mandatory log scores handles their dependence on t. For global prefix/suffix use exact average of the lower score. Square scores are rounded down, so they are still valid lower scores; their RHS is rounded down when necessary (more restrictive). All cutoffs are rational.

With Q=6000000 and S=10^12, coefficients are integers divided by 2Q, and masses by S. HiGHS suggests feasible masses. Rounding down by a factor .999, then exact integer row checking, proves the witness and does not use floating feasibility tolerances. Rowwise repair is monotone for all positive upper rows. At mesh .0015:

    variables=253987, upper/coverage rows=12044
    floating suggested minimum=7.5060099073333335 (not a theorem)
    exact repairs=0
    certified minimum=1874625647/250000000

This contains both previous inserted constant profiles and fcrit by downscaling independently in w. All scores have nonnegative coefficients, so downscaling preserves the upper inequalities. A finite supplementary arithmetic check on P=1009,3001,10007 with five even N near P^(5/3) each found 376 actual arithmetic I-rows and 6392 prefix/suffix interval score checks, with no violations (SymPy factorization). The finite checks do not establish the limit theorem; its proof is in §§1–4.

### 6. Relation to the independently reviewed thinning repair

PR #158's Addendum 3 confirmed the upper loss .065+.018 for enforcing all previously omitted dominant k>=3 tuple caps and that the small t2<.02 extended two-prime caps are redundant. Applying that same thinning to this new coarse witness preserves all upper constraints on the **original coarse labels and scores** (nonnegative integrands). The density remaining is at least 7.498502588-.083>7.4155>125/17, including fcrit. This statement does **not** extend the new coupled any-role caps to newly exposed additional marks in the refined k>=3 tuples. To do so would require adding their incidences rather than merely thinning. No claim about a complete factor-level lift is made.

## First unsupported estimate / gaps

- The full joint arithmetic moment problem is still open. In particular, the omitted primes inside the residual e and the complementary rows must realize exact first and pair incidence measures, not just upper caps for selected coarse marked rows.
- At critical fcrit the I-row mass A=1000/1161 and their small log w consume only 1873/6966 of the total .5; the complementary mass 161/1161 would need X_.5=K almost surely, since the scalar high-pair budget saturates. The present certificate does not show that such complementary factor patterns satisfy the conditional BV identities.
- A further necessary test follows from (1): for the complement C of mass 1-A, Cauchy–Schwarz on X_z-z gives
      |E[1_I X_z]-Az| <= z sqrt(A(1-A)/2)
  for z<=.25. In the critical field the lower bound is ((1000-sqrt(80500))/1161)z. Full joint enforcement should use both first and second moments, not just the lower-square scores on I.
- The transfer target V_(16,rest)^+<=.296 remains open. No improvement to the final global cost (3.244, 3.121 at upper height, F=3.008, budget 7/6 in the current record) is claimed. No effectivity threshold or Lean check: lean/lake unavailable in this executor.

## Quantitative gain (or quantified obstruction)

The new quantitative obstruction is the single feasible lower density 7.498502588 under **coupled** prime mark roles, conditional residual log caps and global prefix/suffix/variance constraints, whereas the cap-26 insert needs 7.352941... and the critical level needs 7.238037.... Separate class LPs did not certify this. It rules out closing this specific relaxed system merely by these additional BV moment inequalities. It is neither a counterexample to a stronger arithmetic claim nor certification of the retained genuine positional field (whose possible density .6 still exceeds the spare guaranteed capacity).

## Next action

Build a coarse **outer** pattern LP for the complementary rows at scalar saturation: exponent bins with integer multiplicities, total small log K, exact first moments and joint pair moments wherever the bin-product lies strictly within the BV level. Rows with a pair of small factors of combined exponent >b and <=.5 must be in the complement. Test the full combined budget by an outward discretization and certifiable dual if infeasible. This attacks the missing equality constraints, rather than repeating the same projected upper caps.

Sprint monitoring: on this cycle, main remains 715bb7ab; scheduled-runs query for that SHA returned an empty list, so no wallii-sprint artifact or JSON cost was accessible. Absence of the record is not evidence of a key failure or zero spend. No external paid API call, rerun, change to the schedule/plafonds or main.
