# Mur II: a simultaneous joint-cap countermodel with a genuine small-factor core

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / factorial hierarchy, joint deficits and the collective pair target from API cycle 10
- **Status:** exact finite certificate and proved abstract continuous **binned-test** obstruction. Not an arithmetic bad family, not a full continuous factorial countermodel, not a proof or disproof of (42) for actual prime rows.
- **Assumptions:** permutation-cycle factorial identity (derived below), elementary integer/rational arithmetic. The arithmetic comparison uses the limiting proposed F, AP2, AP3 caps at K=5/3 and the API cycle 10 target, explicitly identified below. No conjectural analytic estimate is used to construct the countermodel.
- **Dependencies:** [#68](https://github.com/paulbado/Goldbachproof/blob/0350be1c9ee516480771e337bf62db1290aefb34/research/proposals/lattice-refinement-2026-12-22/README.md) (old lattice hierarchy, only F cap); [#65](https://github.com/paulbado/Goldbachproof/blob/46f4d06d2cf2b8f3d545d90affd5790bf2e26c6a/research/proposals/chatgpt-2026-12-22-multicore-hierarchy.md) (F and PD(1) factorial identity); [#75](https://github.com/paulbado/Goldbachproof/blob/e07b7dd149c037385aa99dbb774ceed12b1b4c73/research/proposals/chatgpt-2026-12-23-full-pair.md) (AP2 density 12/(tu) in limiting triangle); [#89](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md) (AP3 density 12/(tuz)); [#106](https://github.com/paulbado/Goldbachproof/pull/106) and [#107](https://github.com/paulbado/Goldbachproof/pull/107) for motivation. [API cycle 10, run 51907136504](https://github.com/paulbado/Goldbachproof/actions/runs/51907136504), artifact 17895629955, proposal (42) and audit §§3–4. Audit does not endorse (42).

## Statement

Let K=5/3, n=32, Delta=5/96, m=15. The following are simultaneous:

1. There is an exact, strictly positive rational probability law on 1020 integer partitions of n, all parts <=19. It satisfies all 684 marked factorial identities with marked integer mass <=m, just as in #68, **and** 7 marginal, 43 pair and 4 triple cap constraints with strictly positive slack. All its partitions pack into two integer bins of capacity 19. Over .999982 of its probability mass admits a packing with a part >=3 on either side.
2. That lattice certificate can be converted into an abstract random partition of the *real* mass 5/3 with infinitely many small parts and continuously randomized macro parts. Put beta=(561459/1000000)Delta=.02924265625, H_j=sum_(i<=j)1/i, H_0=0, x_j=beta exp(H_j), I_j=[x_(j-1),x_j). The resulting law has exact reciprocal-product factorial identities for every product of whole I_j cells with sum of their integer indices <=15. It also matches all finite mixed tests of these macro cells and continuous micro-factor tuples of total mass <beta. In particular every product of whole macro cells fully supported in total size <5/6 satisfies the exact continuous reciprocal-product **box-integral** identity. This does not assert the corresponding identity for arbitrary subintervals or arbitrary test functions up to 5/6.
3. The integrated F, AP2 and AP3 caps on these macro cells hold with maximum respective utilization <.817, <.991 and 0. The AP2 and AP3 comparisons use the ordered simplex, including cells at the boundary and repeated bin indices, rather than a rectangular approximation that ignores the mass constraint.
4. Every real partition fits into two bins of size .9998, and a fraction >.999982 admits such a packing with a part >.099 on both sides. The expected total mass in parts >1/2 is >1.16835, in particular >7/6. There are never three parts above 1/2. The probability of **two** parts above 1/2 and no pair in the API central rectangle [.615,.625] x [.625,.635] is >.47517. The central rectangle is actually empty in this law, including every subbox of it. This is compatible with the required collective lower count .2463 in the API audit. It violates the proposed closing upper .246 at the **binned size-law level**, not at the level of actual arithmetical rows or arbitrary pointwise pair-density constraints.

## Proof or derivation

### 1. New exact lattice feasibility with the joint constraints

For an integer partition p of 32 let C_j count occurrences of j. The certificate consists of positive integer weights w_p of sum D (312 decimal digits in D), supported on partitions with each j<=19. Define z(a)=product_j j^(a_j) a_j!, for any multiplicity vector a. The verifier checks by integer arithmetic all identities

    z(a) sum_p w_p product_j binom(C_j(p),a_j) = D
    for sum_j j a_j <=15.

Thus E product_j (C_j)_(a_j) = product_j j^(-a_j) for ordered distinct marks (falling factorial notation). All identities including the empty one are verified, not inferred from equality within floating-point tolerance.

For the marginal cap on cells above 2/3 we use the conservative constant 383/50=7.66 < min F(t)/t =1296/169 for F(t)=12/(13/3-3t). For order r=2,3 consider tuples of cell indices j_1<=...<=j_r with centers >1/2 and sum j_i<=32. Their unordered incidence mass is E product_j binom(C_j,a_j). The integrated proposed cap is the integral of 12/(t_1...t_r) on the ordered simplex. For cell intervals [a_i,b_i], the verifier uses the conservative lower bound

    12 Vol({a_i<=t_i<=b_i, sum t_i<=K}) / (prod_i b_i * prod_j a_j!).

Here the a_j! on the right denotes the factorial of the CELL MULTIPLICITY (not the lower endpoint); the division accounts for cells repeated on an ordered simplex. The volume is exactly

    (1/r!) sum_{S subset {1,...,r}} (-1)^|S|
         (K-sum_i a_i - sum_{i in S}(b_i-a_i))_+^r.

The factor 12 is the limiting coefficient from #75 and #89 at K=5/3. We intersect each interval with (1/2,1] or (2/3,1] as appropriate. If the lattice center is below the relevant lower threshold, it contributes no incidence. For the old midpoint bins of width Delta, the peak cap utilizations are .813995 (marginal), .980001 (pairs, rounded up), and zero (triples). The more demanding log-cell comparisons are in §3.

The certificate is NEW. Directly reusing the #68 n=32 certificate fails the pair-cap test, notably the (16,16) boundary cell. We solved a restricted linear feasibility problem using the union of supports from the old certificate and an exploratory LP. Each column (partition type) is scaled by the inverse of the largest normalized factorial coefficient, so every probability variable in the scaled system is in [0,1]. This prevents a numerical solver from dropping tiny matrix entries which are multiplied by enormous relative-to-permutation-density variables. The feasible restricted numerical solution had 1020 positive coordinates. We used QR selection of a rank-684 basis with relative column scaling, fixed remaining coordinates on a fine rational grid, and recovered the exact basis via modular inversion at 65521, p-adic lifting, and rational reconstruction. Positivity, all equality constraints and every cap were then checked exactly, independently of the optimizer. A full n=34,m=16 search timed out with proper scaling; a restricted n=31,m=15 solve reported infeasibility, without a certified dual. Neither is a mathematical obstruction.

### 2. Convert lattice counts into genuine continuous box-test identities

Use the logarithmic endpoints in the statement, so

    integral_(I_j) dt/t = H_j-H_(j-1)=1/j

EXACTLY, not a Riemann-sum approximation. The support is separated from zero by beta. For every j<=19 the certificate checker proves (with rational exponential enclosures)

    x_(j-1) + beta/2 + eps < j Delta < x_j - eps,
    eps=1/100000.

Thus any macro part j Delta, optionally decreased by beta/2 and perturbed by at most eps, stays in I_j. These endpoint tests use the positive exp Taylor series through degree 48 and its geometric remainder; interval endpoints are enclosed in multiples of 10^(-12).

Sample p from the certificate. Its total macro mass is K. Choose an integer packing with both capacities 19, giving side masses in [13,19]Delta. If possible choose one with a part j>=3 on each side. Such a choice is possible on probability >.999982. We now decrease TWO selected macro parts by beta/2 each and insert an independent PD(1) partition of the mass beta (the micro core).

If a side contains at least two macro parts, select two on the same side and append the entire micro core to that side. For p containing two index-12 parts, they must lie on different sides since 24>19, and each side also has another part since 12<13. Select one of those index-12 parts and another on its side. If the partition has exactly two macro parts, select both of them and append the micro core to the originally smaller side. Then continuously jitter all macro sizes by amounts summing to zero, each of magnitude <eps. For k macro parts, for instance, sample the first k-1 jitters independently uniformly in [-eps/k,eps/k] and set the final jitter to minus their sum. The part order can be randomized afterward. Total mass is exactly K, all parts remain positive and the macro law is non-atomic on the corresponding sum hyperplanes. There are at least two macro parts.

The micro PD(1) law can be constructed by stick-breaking: successively take an independent uniform fraction of the remaining mass beta, then rank the resulting parts. Its ordered distinct-part factorial intensity on tuples of sum <beta is prod dt_i/t_i. One proof is to count marked ordered cycles of lengths k_i in a uniform permutation of M letters: the factorial expectation is prod(1/k_i) when sum k_i<=M, by choosing the cycles and permuting the rest. The size-biased first cycle length is uniform, conditional on its complement the remaining permutation is uniform, giving convergence to the uniform stick-breaking law. For fixed compact tuple supports bounded away from zero and total mass <beta, the discrete expectations converge by Riemann sums, and the marked counts are uniformly bounded by the total mass divided by the minimum coordinate. This proves the identity first on boxes and then on bounded Riemann-integrable tests there (and positive measurable tests by measure extension).

All micro parts lie in (0,beta) almost surely. The independent micro factors do not affect any macro bin counts. Therefore for any whole-bin marked multiplicities with total index <=15 the ordered distinct macro factorial expectation is exactly the reciprocal-product *integral* over those bins, by §1 and log(I_j)=1/j. For any additional independent micro tuple test of total mass <beta, the expectation factorizes and matches the product integral exactly. This is a continuous law with infinitely many small factors, unlike a plain lattice law. A whole macro-cell product whose entire support is in total size <5/6 has its center sum <5/6=16 Delta, so its integer marked mass is at most 15. No claim is made for proper subintervals inside a macro bin. Nor is the full micro hierarchy up to 5/6 asserted: only the tuple mass <beta is certified there.

### 3. Packing and all joint caps after redistribution

In the same-side subtraction case, adding the micro mass restores that original side sum before jitter. The jitter costs at most 32 eps on either side, and 19 Delta+32 eps<.9998. In the two-singleton case the larger side only decreases before jitter, and the smaller side grows to at most K/2+beta/2+32 eps<.9998. All partitions are therefore packable. A part j>=3 stays >.099 even if decreased by beta/2 and jittered. This proves the clean-packing fraction by the exact subset-sum test on the certificate. This is a factor-size condition, not the arithmetic deficiency condition; no labels, gcds, residues or grids are supplied.

The macro parts remain in their chosen I_j cells. No macro center below 1/2 or 2/3 can cross above the relevant threshold under the permitted shift: the decrease only helps, and the jitter is much smaller than every center-to-threshold gap. Consequently incidences on the clipped bins are bounded above by the corresponding lattice incidences. Use rational inner intervals with lower endpoints rounded UP and upper endpoints rounded DOWN, and use the rounded-UP upper endpoints in denominators. By nonnegativity these yield lower bounds on the true integrals of the cap density over the simplex. The same 54 tests as in §1 now give maximum cap ratios .816602251, .990912487 and 0 (all decimals rounded up). Thus even the logarithmic cell-integral constraints hold. The absence of triple incidences above 1/2 here is exact, not a numerical smallness claim. As every partition packs, it also contains no three parts whose two smallest sum to more than the packing capacity (the proposed extra triple region of #106).

We have not shown that the macro jitter is distributed according to the reference density WITHIN any cell. It is concentrated in a proper subinterval, and the full AP2/F density bounds on arbitrary finer boxes are not claimed. This distinction is essential to the status of the obstruction.

### 4. Direct comparison with API cycle 10 (J6)

Every macro part of index j>=10 stays above 1/2, since 10 Delta-beta/2-eps>1/2. Every j<=9 stays below 1/2. Every micro part lies below 1/2. From the first-moment identities for the nine low indices we obtain BEFORE subtraction

    E(sum of high macro masses) = K - 9 Delta.

Subtraction and jitter decrease this by at most beta+32 eps. The resulting lower bound, exactly 22432397/19200000=1.1683540104..., exceeds 7/6. So the small-base log-budget constraint used in the API collective argument is also respected.

A part in the interval [.615,.635] must have index 12: indices through 11 are smaller even after positive jitter; indices starting at 13 stay above .635 after subtraction. A pair in the central rectangle therefore requires two index-12 parts. The special selection in §2 decreases one of those by beta/2, putting it below .615 even with jitter. Hence the central rectangle and **all its subboxes** have zero pairs. This is stronger than the proposed J6 cap of 36 on that rectangle.

The exact verifier finds probability of precisely two parts above sqrt-scale >.47517, probability of three such parts zero. It follows that the fraction with two large parts outside the API rectangle is >.47517, exceeding .2463 and the intended closing cap .246. Thus the explicitly certified **finite cell constraints**, even with all the displayed joint caps and small-factor/packing conditions, do not force the closing cap. The full continuous AP2 density constraints on arbitrary boxes, prime residue couplings, and the infinitely many finer factorial tests remain separate and could still give a contradiction. There is no arithmetic claim about deficiency or about a concrete N.

### 5. Reproducible verification and API status

Run python verify.py in this directory. No SciPy or optimizer is required; it checks the compressed rational certificate using only the Python standard library, all 684 identities, uniqueness and positivity, both 54-cap systems, exact subset-sum conditions, and all rational geometric margins. No Lean executable was available. The verifier is finite arithmetic, not a kernel proof of analytic inputs.

API cycle 10 completed both calls successfully on the same base. Read proposal.md, audit.md and both JSON usage reports from artifact 17895629955. The proposal's J6 central rectangle is 0.615<=x<=0.625, 0.625<=y<=0.635, with claimed coefficient 36. Its audit explicitly leaves (42) unproved. Estimated costs were 1.099120 and 0.233852 USD, total **1.332972 USD**; the upper-check estimates sum to 3.035900 USD. No failure or anomalous consumption was identified in this run. No external paid calls or reruns were made here.

## First unsupported estimate / gaps

The result is a rigorous obstruction to a finite size-only relaxation, not an assertion that all limiting smooth partitions satisfying every factorial moment and full AP2/AP3 densities exist. Subcell bounds on the jittered macro distribution are NOT certified. The hierarchical box identities have a finite macro resolution and a micro total-mass cutoff beta; they cannot be extended by claiming a mesh tends to zero. The arithmetic conditions on prime residues, private powers, support of the rank chain and the actual grid counts of #106/#107 are not encoded. The proposal (42) at fixed N remains open and needs a stronger arithmetic or finer-test estimate. This does not address the effective threshold.

## Quantitative gain (or quantified obstruction)

The old exact n=32 lattice model had only the F cap and violates a pair cap. This new certificate supplies exact simultaneous pair/triple controls, near-perfect balanced packing, a genuine independent small-factor core (with mixed box test identities), the large-base mass required by the API, and no central pair at all. In particular >.47517 outside-rectangle two-large-factor rows remain permitted by these explicit binned constraints, versus the .246 upper sought in cycle 10. The log-bin construction upgrades finite factorial values to exact continuous reciprocal-product *box integrals*, not mere approximations, and permits all entire macro boxes contained below 5/6. It does not establish feasibility under arbitrarily fine partitions or unrestricted analytic upper caps.

## Next action

Use a rigorously relaxed **finer-bin dual** including the full AP2 cap (any cell after refinement), and test an arithmetic condition coupling the two large bases to the small part product or to previous-rank congruences. A dual must have a verified margin after refining bins, rather than declare success from a numerical infeasible message. The API central rectangle alone is demonstrably not sufficient at this resolution.
