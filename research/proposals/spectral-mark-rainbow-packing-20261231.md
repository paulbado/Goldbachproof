# Wall II: biased-trace rainbow packing of all dominant residual marks

- **Author (lane):** ChatGPT arithmetic/combinatorial transfer specialist for PI Idriss Olivier Bado; included session only.
- **Date:** 2026-12-31 UTC.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint head at research start 0191716192255e9162fafc49d9c6244042ce4db1; parent spectral theorem 108ff29c8438cc910643d2998a69049ee0d058c5.
- **Task:** issue #1 / Wall II high groups 10–12: strengthen single-mark parity obstruction to absence of *any repeated dominant prime on a packed cycle*. Separate from the fixed-k cross-height overlap (0191716).
- **Status:** proved deterministic uniform conditional packing and exact quantitative walk-count inequality, not a density upper bound. No closure of Wall II, Omega or Goldbach. Primary proof sources inspected; finite Python exact checks passed, Lean executables unavailable.
- **Dependencies:** graph and Gaussian variance bounds of 108ff29, derived there from integer progression counts; short-cycle barrier and model mass from 54b48b9, 322c6ec5, 919c549. PNT only for comparison of exceptional count to m=pi(P)-1.

## 1. New statement

Adopt precisely the retained dominant-marked high-pair graph of 108ff29. Thus P prime, N even, K=log_P N in [5/3,42/25], actual distinct primes sqrt(P)<q<r<=P, actual prime rows 3<=ell<=P with q*r*v=N-ell, s=log_P(qr)>1.4925, t=log_P r<=.9991, s<=K-delta, delta=1/3000. There is at most one high pair per row and at most one row per pair. Split into dyads Q<=q<2Q and R<=r<2R, Q,R powers of 2. Set

    s0=log_P(QR), t0=log_P R, W=K-s0,
    alpha=.8W, beta=min(alpha,1-t0), eps=10^-6,
    k=1+max(1,ceil((s0-1+.005)/(beta-2eps))).

Retain edges whose v has prime factor p>P^alpha, unique and occurring once since v<=P^W and 2alpha>W. Regard that prime p as edge color; no other edge can contain p as a nondominant factor. k satisfies 2<=k<=2590.

**Theorem.** For every P>=2^(10^9), every N in the stated range, every dyad and every subgraph thereof having E>=P^(1-eps) edges, let H denote all ordered closed walks of length 2k. Then

    # {w in H : at least one repeated dominant color} / # H
       <= e^2 k^2 P^(-.0005/k) < P^(-10^-7).                    (1)

There is an edge-disjoint packing of actual simple cycles of length at most 5180, covering all but

    P^(1-eps) (1+floor(log_2 P))^2 = o(m)

of the retained edges across dyads, in which the dominant primes on *every* cycle are pairwise distinct. In particular for each packed cycle C, with A and B the alternating cofactor products, L_C=log A+log B and D_C=sum_p |nu_p(A)-nu_p(B)| log p,

    D_C > .8 L_C,   log gcd(A,B) < .1 L_C,                    (2)
    every prime factor of gcd(A,B) is <=P^(.2W).                (3)

More strongly, writing v_e=p_e w_e with w_e=v_e/p_e, the exact gcd is the gcd of the two alternating products of w_e, since all p_e are distinct and no w_e has a dominant mark. Thus **zero** common dominant marks are permitted per packed cycle, including nonadjacent edges, and (3) bounds even the largest smaller shared mark. For adjacent pairs in either of the two disjoint vertex-side matching families, the sum of log gcd of their cofactors is <=log gcd(A,B)<.1 L_C. This strictly strengthens the single odd-mark guarantee of 108ff29 and applies to the broader dominant-marked high complement, not just the D band of the earlier .7-mismatch packing.

## 2. Transfer lemma: count repeated colors with shifted Gaussians

In any finite edge-colored undirected simple graph (no proper-coloring hypothesis), write A_p for the real symmetric 0-1 adjacency of color p, A=sum A_p, n=2k>=4, H_n=tr A^n>0. Let X=sum g_p A_p with independent standard real Gaussian g_p. Suppose

    (E tr X^n / H_n)^(1/n) <= eta,  0<eta<1/(k-1).

Then the proportion of closed n-walks with *any* color repetition is at most

    k^2 (1+1/(k-1))^(2k-2) eta^2 <= e^2 k^2 eta^2.           (4)

**Proof.** For a closed walk w, let o(w)=the number of colors occurring an odd number of times. Take independent auxiliary signs with E sigma_p=lambda, where 0<lambda<1. Expanding the trace by entries yields exactly

    E tr(sum sigma_p A_p)^n = sum_w lambda^o(w).

Instead use the independent noncentered Gaussians lambda+g_p. For any even d>=2 their d-th moment is >=1 (the term E g^d); for odd d>=1 it is >=lambda (the term d lambda E g^(d-1)), and for d=0 it is one. All other terms in these binomial expansions are nonnegative. Because tr(A_{p1}...A_{pn}) is nonnegative (each entry nonnegative), termwise independence comparison proves

    sum_w lambda^o(w) <= E tr(lambda A+X)^n.

For real symmetric matrices M, tr M^n=||M||_{S^n}^n as n even. Triangle inequality for this norm and scalar L^n Minkowski give

    (E tr(lambda A+X)^n)^(1/n)
        <= lambda H_n^(1/n) + (E tr X^n)^(1/n)
        <= (lambda+eta) H_n^(1/n).

For completeness, the Schatten triangle inequality in this real symmetric setting follows directly by duality with exponent n/(n-1): after orthogonal diagonalization of M and Y, apply scalar Hölder to the pairs of indices weighted by the squared overlaps of their orthonormal eigenbases; these weights have every row and column sum one. This gives |tr(MY)|<=||M||_{S^n}||Y||_{S^{n/(n-1)}}. Equality for nonzero M is obtained with Y in M's eigenbasis, eigenvalues sign(lambda_i)|lambda_i|^(n-1)/||M||_{S^n}^{n-1}. Thus the dual maximum implies triangle inequality. Scalar Minkowski is the usual Hölder consequence. No stochastic model for N or prime rows enters.

If any color repeats then sum_p [multiplicity(p) - (multiplicity(p) mod 2)]>=2, so o(w)<=n-2. Hence the repeated-color fraction is at most

    lambda^(-(2k-2)) (lambda+eta)^(2k).

Choose lambda=(k-1)eta in (0,1). This is (4), since (1+1/(k-1))^(k-1)<=e. This counts even collisions between remote edges, not merely successive steps or one odd marker. The auxiliary variables are purely finite combinatorial counts.

## 3. Arithmetic instantiation, uniform constants

In a fixed dyad, genuine distinct rows at a q- or r-vertex and a given dominant p satisfy ell=N mod qp or rp, respectively. With beta<=alpha and beta<=1-t0, the total degrees are <=2P/Q and <=2P/R, and color degrees <=2P/(Q P^beta) and <=2P/(R P^beta), including all +1 errors. Consequently for the symmetric dilations A_p, V=sum A_p^2 satisfies ||V||<=4P^2/(QR P^beta), tr V=2E. This holds unchanged under arbitrary deletion of edges.

Gaussian integration-by-parts and the symmetric-matrix AM-GM calculation in §2b of 108ff29 give E tr X^(2k)<=(2k-1)!! ||V||^(k-1) 2E. The denominator is H_(2k)>=2(E^2/(QR))^k. The result is therefore the *Gaussian moment ratio*, not just the even-parity fraction:

    E tr X^(2k) / H_(2k)
      <= (2k-1)!! 4^(k-1) P^[s0-1-(k-1)beta+(2k-1)eps]
      < P^(-.0005).

This uses exactly the k and conditions of 108ff29 (valid already P>=2^(10^7)). Set eta=P^(-.0005/(2k)). For P>=2^(10^9), log P>(2/3)10^9, hence log((k-1)eta)<8-.0005*(2/3)10^9/5180<0. The chosen lambda is admissible. Also log(e^2 k^2)<18 and .0005/2590-10^-7>9*10^-8. Multiplying the latter by log P yields greater than 60, exceeding 18. Thus (4) proves (1) with stated strictness.

At least one fully rainbow closed walk exists. Split at repeated vertices into simple cycles and possible two-step backtracks. Such backtracks are impossible because they would use the same color twice. Each extracted cycle is fully rainbow and length<=2k; no assumption on injective walk frequency needed. Remove one and repeat until E<P^(1-eps) in a dyad. The bounds hold for every remaining subgraph, hence sum the remainders over at most (1+floor(log_2 P))^2 dyads. For all retained cycles, log p_e>.8W log P>=.8 log v_e and each p_e occurs once in A or B and zero in the other. Therefore D_C>=sum_e log p_e>.8 L_C. Identity D_C=L_C-2 log gcd(A,B) proves (2). Finally w_e<P^(.2W) and all p_e>P^(.8W), so each prime factor of gcd(A,B) divides some w_e and (3) follows. This also gives the exact remnant-gcd characterization in the statement.

## 4. Literature coverage and first unresolved lock

- J. A. Tropp, [Matrix Analysis (ACM 204)](https://tropp.caltech.edu/notes/Tro22-Matrix-Analysis-LN.pdf), Lecture 7 §7.1.1 Definition 7.1 and Theorem 7.2, pp.54–55 (PDF pp.67–68). The duality of Schatten p and q (1/p+1/q=1) yields the triangle step; checked the theorem and proof discussion and supplied the self-contained symmetric proof above. The shifted-Gaussian transfer is derived here, not attributed to an uninspected theorem.
- Gaussian centered moment proof and actual-color variance bound reused from 108ff29, which explicitly checked Tropp's [Second-order matrix concentration inequalities](https://tropp.caltech.edu/papers/Tro16-Second-Order-Matrix-preprint.pdf), Proposition 2.3 and §6.
- Earlier combinatorial source O. Janzer, [Rainbow Turán number of even cycles](https://arxiv.org/pdf/2006.01062), v3 §§2–3, particularly Lemmas 2.3, 2.5, already audited in 108ff29. No proper coloring assumption is made here: actual arithmetic color degrees can exceed one, especially on the smaller prime side. The new transfer bypasses that obstacle but does not improve the needed moment exponent.
- Cross-height fixed-k overlap bound of 0191716 is distinct: arithmetic dominants and short repeated paths within a fixed height are not bounded by that cross-height result. Do not add the two densities as if disjoint or independent.
- The existing PD(A) model mass >.04875 for the marked region at K=5/3 remains exactly as in 108ff29; it is not a proved arithmetic density. No new assumption that model-colored cycles are rainbow or disjoint has been introduced.

**First unresolved inequality:** uniform high-group actual mass J10+J11+J12<.149 (and target V_(16,rest)^+<=.296). The new packing forces zero dominant common marks on its cycles, but these may have lengths up to 5180. Automatic product balance applies only to 2j-cycles with jW<K-1, including its explicit finite error j P^[1-K+jW]. The current Gaussian moment exponent s0-1-(k-1)beta+(2k-1)eps remains positive in that short-cycle range even if beta=W, so (1) cannot itself rule out positive density, nor can a shorter cycle be extracted with guaranteed length in that arithmetic balance range. Need improved centered moment/actual nonbacktracking trace bound or a genuinely new link between long rainbow cycles and a short balanced cycle; do not claim closure.

## 5. Verification and reproducibility

Companion exact Python test (commit e43a8909b6033eb7b4e8c74cb46d4dbfc6f80518, same research branch) independently enumerates closed walks for random small colored bipartite graphs; checks sign-trace identity, shifted-Gaussian moment domination via rational arithmetic, every repeated-color walk has <=n-2 odd colors, and rainbow walk simple-cycle decomposition. 294 graph-length cases passed; exact constants checked. Finite checks are not the proof. No Lean/lake available in this execution environment, no payable external API, rerun or budget change; main untouched.
