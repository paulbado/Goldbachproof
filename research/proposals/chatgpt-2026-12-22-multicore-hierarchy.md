# Wall II: finite multi-core obstruction and effective universal factorial hierarchy

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / universal factorial moments (comments 7963781334, 7963791798)
- **Status:** proved abstract obstruction for a larger class of models; effective arithmetic exceptional-set theorem for explicit tests. No structural representation of arbitrary BadFamily is established.
- **Assumptions:** classical additive large sieve and dual in Montgomery–Vaughan form, effective PNT/Mertens, Montgomery–Vaughan Brun–Titchmarsh, Akbary–Hambrook arXiv:1309.2730v2 Cor. 1.4 (1.3), p.3, https://www.cs.uleth.ca/~akbary/EBVT-Final.pdf (primary text checked). Proposition F v3 limiting marginal cap on the critical block (research/proposals/claude-2026-12-16-factorable-dispersion.md, Iwaniec Acta Arith. 37 (1980), Th.1 p.309) is assumed for the model comparison.
- **Dependencies:** issue #1 comments at 19:00–19:01 UTC; PR #60 permutation-cycle factorial identity, #61 F marginal, #63 central cap; PR #64 CI success (run 51134102071), not used analytically here.

## Statement

Put K=5/3, b=79/100 and theta=4/5. A finite multi-core model is a random partition of K consisting of C independent PD(1) cycle partitions scaled to random masses m_i (conditional on the masses and appendages), and an arbitrary finite collection of distinguished parts v_j. Allow C=0, dependence among masses and appendages, and any number of appendages. Every part is <=1 almost surely. Suppose all positive m_i,v_j are at least a, where 0<a<=1/100. Suppose the log-weighted marginal on [b,K-b] is bounded by F(t)=12/(13/3-3t). Then **four explicit factorial tests of total exponent <=.8 cannot all match the reciprocal-product baseline at normalized error delta(a)>0**, even if there are many cores and multiple appendages. The constants below are deliberately conservative.

The arithmetic version holds for ANY fixed bounded test f supported on t_i>=epsilon>0, sum t_i<=theta, of arbitrary fixed order r, not restricted to this model. In any compatible progression of H terms in the critical block with modulus D<=P^C0, the normalized discrepancy from its reciprocal-product integral exceeds a fixed tolerance only at

    O((H L^2 + P^(2 theta) L)/P)                         (1)

heights, L=log P. This improves the H L^3 term in the 19:00 comment and makes its lower-modulus part effective. For theta=.8 and H~P^(2/3) the four tests are jointly typical outside O(P^.6 L) heights in each prior-rank class. No BadFamily exception bound at exponent .6 follows without a structural representation theorem.

## Proof or derivation

### 1. Four finite tests eliminate all uniformly nondegenerate multi-core models

Use the standard PD(1) factorial intensity for a core of mass m: ordered distinct marks t_1,...,t_s have density 1/(t_1...t_s) when their sum is <m, zero when >m. It is obtained by scaling the uniform permutation cycle law, whose discrete ordered factorial moment is 1/(h_1...h_s) whenever the sum of cycle lengths <=n. Independence between cores is conditional on all masses. Each m_i<=1 necessarily: if m_i>1 with positive probability, a PD core has positive probability of a part >1 by its first intensity. Similarly v_j<=1 by support.

Set B=ceil(K/a), r=ceil(1/a)+1, D0=1+3 B^r and delta=a/[100(1+D0)]. All counts of cores are <=B. For each test divide the unweighted ordered count by the reciprocal-product integral over its support. Its target is 1.

Tests 1 and 2 are respectively the first and ordered distinct second moments on J=[a/8,a/4]. No appendage can be marked, every one- or two-mark assignment within a core fits since 2(a/4)<a, and across distinct cores independence gives the product intensity. Their normalized expectations are E C and E C^2 (the same-core contribution is C, the cross-core contribution C(C-1)). If both differ from 1 by at most delta, then

    Pr(C != 1) <= E(C-1)^2 <= 3 delta.                 (2)

Test 3 is the ordered r-th moment on J_r=[b/r,theta/r]^r. Each marked part <a, the sum is in [b,theta]. For any core assignment its density relative to the baseline is at most 1, and there are C^r assignments. On C=1 with m<b it is zero; on C=1,m>=b it is at most 1. Write G={C=1,m>=b}. From (2) and matching test 3 within delta,

    1-delta <= Pr(G)+3 delta B^r,
    Pr(G^c) <= D0 delta.                              (3)

Test 4 is the first count on [a,b), normalized by M=log(b/a). On G the unique core contributes exactly M to the conditional expected count; every appendage count is nonnegative. Thus matching this test within delta gives E(number of appendages in [a,b)) <= M(1+D0)delta <= .01, since M<=1/a. All appendages >=a. Combining with (3), with probability >=.98 there is one core of mass >=b and no appendage below b. There must be an appendage because m<=1<K, and there is at most one because 3b>K. Its size must lie in [b,K-b]. Hence the expected number of parts in [b,K-b] is >=.98.

But the F cap there gives

    E count <= integral_b^(K-b) F(t)/t dt
            <= 93600/134393 < .70.                    (4)

The denominator t(13/3-3t) is concave, hence min at an endpoint, exactly 134393/90000 at K-b=263/300 (the interval length is 13/150). This contradicts .98. All tests have sum exponent <=theta=.8 and minimum coordinate bounded strictly away from zero for fixed a. They are explicit Riemann-integrable tests. An exact full-hierarchy law is therefore impossible in this class for *every* a>0. For very small a the tolerance is impractically small but positive. This generalizes #63 beyond a single appendage, rather than assuming all models have the same structure.

Small-core exact variant: if appendages are uniformly bounded away from zero, C is finite a.s. with E C^2 finite, but core masses need not have a positive lower bound, let J=[x,2x] shrink to zero in tests 1,2. Conditional normalized moments tend to C,C^2 and are bounded by C,C^2, so dominated convergence gives C=1 a.s. under exact matching. Choose r large enough that theta/r is smaller than the appendage lower bound. Test 3 then gives m>=b a.s.; test 4 excludes smaller appendages exactly. (4) still contradicts. No fixed tolerance uniform over this wider class is asserted.

### 2. Effective arithmetic hierarchy, log improvement

Use the 19:00 comment's notation, with I the odd primes <=P and A(u)=sum_{ell in I} e(-u ell). Group ordered tuples by squarefree product Q<=P^theta, with bounded coefficient w_Q and at most r primes >=P^epsilon. The zero-mode baseline is sum_Q w_Q/Q, tending to the reciprocal integral by Mertens, diagonals negligible. Regroup by reduced denominator d; b_d=sum_{Q:d|Q} w_Q d/Q is bounded uniformly by repeated Mertens over [P^epsilon,P^theta]. The nonzero part is sum_{d>1}(b_d/d) sum_{(h,d)=1} A(h/d)e(hN/d).

For d<=Z=sqrt(P)/L^10 use the exact inclusion-exclusion primitive identity from the comment, then group by k|d. Coefficients remain bounded because sum_{d:k|d} k/d is bounded over the same rough products. For k>1 every prime factor of k exceeds P^epsilon > L^10. Thus AH Cor.1.4 with x=P,Q=Z,Q1=L^10 bounds the TOTAL maximal reduced-residue counting errors by O((P/L^10+sqrt(P)Z+P^(2/3)Z^(1/2)+P^(5/6)L)L^(9/2))=o(P/L), effective. Replacing phi(k) by k costs O(P^-epsilon |I|) using sum 1/k=O(1). For k not coprime to N, rows must have ell a prime divisor of N of size >=P^epsilon. There are O(1/epsilon) such rows on the critical block, each with O_{epsilon,r}(1) relevant product divisors of N-ell; the baseline terms are O(|I|P^-epsilon) by the reciprocal harmonic bound with one specified factor dividing N. k=1 has exact zero discrepancy.

For Z<d<=sqrt(P) use the primitive identity and BT on coprime k<=sqrt(P): each term (k/d)n_N(k) is O(P/(d L)). The sum of 1/d over the shell is O_{r,epsilon}(log L/L) by fixing all but the final prime, Mertens over the short multiplicative range, and the bounded harmonic sums in the others. Noncoprime rows have the same O(1) bound after grouping; their baseline is negligible. Thus the entire low range is uniformly o(|I|), effectively for these explicit tests.

For each dyad R<d<=2R, R >= sqrt(P)/2, the first additive sieve gives squared coefficient norm O(|I|). Delete all test primes dividing the progression step (including 2); there are O(C0/epsilon) and each affects at most P/q+1 rows, each row has <=O(1/epsilon) relevant prime factors (N~P^(5/3)). The normalized error is o(1). Then multiplication by the step preserves reduced denominators and distinct points.

NEW LOG SAVING: group ALL high denominators sqrt(P)<d<=min(sqrt(H),P^theta) together into one block. Their total energy is O(|I| L), since the coefficient sets for dyads are disjoint. Spacing >=1/H gives height-squared norm O(H |I| L). Above max(sqrt(P),sqrt(H)), each dyad has squared height norm O(R^2 |I|); their L2 norms sum geometrically to O(P^theta sqrt(|I|)). Combining the two pieces and dividing by |I|^2 gives (1). If H<P there is no grouped block. If P^theta<sqrt(H), omit the high dyads. The asymptotic baseline for the explicit rectangular tests is effective by effective Mertens; for an arbitrary Riemann-integrable function no computability modulus is asserted.

For actual arithmetic rows distinct vs multiplicity marks differ on o(1) proportion at fixed positive scale: for q>=P^epsilon, q^2<=P/2 use n_N(q^2)<=P/q^2+1 and BT or integer counts split at sqrt(P); for q^2>P/2 there is at most one row and q<=sqrt(2X)=O(P^(5/6)). More explicitly q<=sqrt(P/2) contributes O(P sum_{q>=P^epsilon} q^-2+sqrt(P)), and the rest O(P^(5/6)); divide by |I|. The bounded number of marks per such row makes the replacement negligible. No passage from density-one to pointwise is justified.

## First unsupported estimate / gaps

There is no theorem putting every BadFamily size law in the finite multi-core class (even allowing random m_i and appendages). The universal arbitrary-partition dual certificate of the 19:00 comment remains open. F is a source analytic input and the elementary certificate is not its formalization. No explicit P0 is computed. The exact small-core variant requires uniformly positive appendage floor and E C^2 finite; these cannot be silently dropped. The rank-class bound concerns tests only, not actual families.

## Quantitative gain (or quantified obstruction)

For any fixed a the four-test obstruction is uniform over C=0,1,2,... and all finite appendage counts. It excludes even multiple independently fragmented subpartitions, with cutoff .8 <5/6 and finite margin a/[100(2+3B^r)]. The effective arithmetic hierarchy saves one log in the H-term, giving O(P^.6 L) exceptional test heights per rank in the critical band. This is weaker in exponent than #63's .5304 but applies to a strictly larger class and arbitrary-order tests. The arithmetic Omega budget itself is unchanged.

## Next action

Try a universal dual inequality without independent PD-core assumptions; do not iterate the one-appendage architecture without a new estimate. No paid API calls or main modifications.
