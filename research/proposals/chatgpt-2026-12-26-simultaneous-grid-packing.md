# Mur II: simultaneous packing through many allocations of one deficient row

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / joint deficits / quantitative grid saturation at a deterministic height
- **Status:** proposal for independent review. The graph transfer below is unconditional given the stated eligible collection; the direct arithmetic corollary uses classical prime estimates. The stronger .958 threshold is conditional on the analytic proposals cited below. Not closure of either wall.
- **Assumptions:** PNT, reciprocal-prime Mertens, [Akbary–Hambrook, arXiv:1309.2730v2, Cor. 1.4 (1.3), p.3](https://arxiv.org/pdf/1309.2730#page=3); for the direct arithmetic corollary only, Montgomery–Vaughan Brun–Titchmarsh ([Theorem 2, Mathematika 20 (1973), 119–134](https://doi.org/10.1112/S0025579300004708)) and the elementary switched two-linear-form Selberg estimate of [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md), also reproduced for d=1 in [#107 §2](https://github.com/paulbado/Goldbachproof/pull/107).
- **Dependencies:** [#103 supplement](https://github.com/paulbado/Goldbachproof/blob/a1701bd3f3077eb4713905a8278a4d1fbb60c922/research/proposals/chatgpt-2026-12-26-grid-control.md) (redistribution; its random coloring of labels does not give the packing below), [#106](https://github.com/paulbado/Goldbachproof/pull/106) (one fixed split, and packing loss), [#107](https://github.com/paulbado/Goldbachproof/pull/107) (pooling different splits for rectangle energy). The strong corollary separately assumes #106 and [the small-residual supplement, 1436a3d](https://github.com/paulbado/Goldbachproof/blob/1436a3d93bd23ceb661eb23cb5b5c8a08f64afd1/research/proposals/chatgpt-2026-12-26-small-residual.md), including their analytic upper bounds. The control comparison uses [#105](https://github.com/paulbado/Goldbachproof/pull/105) and [its full-chain supplement, 2d886d0](https://github.com/paulbado/Goldbachproof/blob/2d886d05f7434f6000f8df08e23bed6cad7b31c5/research/proposals/chatgpt-2026-12-26-full-chain.md) only as stated, not in the new transfer proof.

## Statement

Let P grow through primes, L=log P, and let N be any even height with 5/3 <= log N/log P <= 1.73. A label l is an odd prime <=P, and its row is N-l. Deficiency always means having no private prime power in the **original full family** of these rows, not just among selected labels.

Take any collection S of labels, possibly depending arbitrarily on P,N. Each must be deficient and admit a split N-l=xy with x,y<=P^h0, each carrying a prime above P^.099 and with no such prime dividing both. Use any one of the following three rows of parameters.

| initial capacity h0 | final capacity h | first dimension k | second dimension m0 | grids per allocation G |
|---:|---:|---:|---:|---:|
| .999999 | .9999991 | floor(.033 L/log L) | floor(P^.055) | floor(P^.0000008) |
| .9995 | .9996 | floor(.033 L/log L) | floor(P^.055) | floor(P^.0003) |
| .9975 | .9976 | floor(.030 L/log L) | floor(P^.055) | floor(P^.0023) |

**Transfer theorem.** Except for o(P/L) labels in S, uniformly in N and S, each anchor admits at least floor(L^.69/4) *different unordered allocations* of its factors into two sides. There are G grids of dimensions k by m0 through each such allocation, **simultaneously** satisfying:

1. All cells are N-l_ij=x_i y_j with distinct labels from S within each grid, all axis entries <=P^h, and every entry has a prime divisor above P^.099. Both anchor entries are composite.
2. The grids, including grids from different allocations, have pairwise disjoint label sets outside the one anchor. Every nonanchor axis entry has large-prime support disjoint from that of **every other nonanchor entry in the entire family**, and from the anchor row. Here large-prime support means primes >P^.099. Large primes on the anchor itself stay on their original sides in every allocation. Repetition of anchor primes among anchor entries is required, not prohibited.
3. All grids use the same orientation of the two anchor sides (interchanging the sides globally is allowed). The simultaneous choice is for a single anchor; it need not be consistent across different anchors.

**Direct arithmetic corollary.** In the narrower band 5/3<=K<=1.667, let V count labels for which N-l has a prime divisor >P, and suppose V=0. For the second row of parameters, more than .362 P/L anchors satisfy the transfer conclusion; for the third, more than .206 P/L do. For the first row, using the small-residual direct estimate of the supplement to #106 gives more than .427 P/L, and **if** its proposed analytic extension of the wide triple estimate is granted the count exceeds .958 P/L. The last two numerical thresholds use separately the stated strict margins from the small-residual supplement. All conclusions are asymptotic and no individual exceptional height is excluded from the quantifier.

## Proof or derivation

### 1. Uniform multiplicity of eligible splits

Write J=log L and e=h-h0>0. Choose primes in

    L^12 < q <= P^(e/(2J)).

On all but o(P/L) labels the number of distinct such factors of N-l is >=floor(.999 J), and none of these primes occurs squared. Here is the uniform proof, including the moving upper endpoint. The reciprocal main sum over q not dividing N is J-2 log J+O_e(1)=J+o(J) by Mertens. Removing q|N costs at most O(L/L^12), since log N<=1.73 L. For each prime and each pair of distinct primes the moduli are below P^.4 for large P, and their least prime factor exceeds L^12. Apply Corollary 1.4 with x=P, Q=P^.4 and Q1=L^12. Its total reduced-class count error is O(P/L^7), since the other terms are bounded by a fixed power below P times powers of L. The ordered pair product has multiplicity at most two. Remove labels dividing N (O(L) labels, each with O(L) factors and O(L²) ordered pairs). Nonreduced classes then contribute nothing. Replacing pi(P) by the number of odd prime labels also costs o(1) after normalization. Thus the first moment of the count is J+o(J), the second factorial moment J²+o(J²), and its variance is o(J²). Chebyshev with a fixed fractional tolerance proves the assertion. For squares sum P/q²+1 over the indicated primes to obtain O(P/L^12+P^(e/(2J)))=o(P/L). These exceptional rows are estimated before selecting S.

Fix an eligible split per remaining label and select floor(.999 J) of the small factors. Place each independently on either side, leaving all other prime powers as they were. Their product is <=P^(e/2), so both axes stay below P^h. Exclude the two extreme allocations putting all selected factors on the same side. Every remaining allocation has composite axis entries and unchanged large-prime supports. Unique factorization makes the ordered splits distinct; their unordered splits also differ since a large prime on the original first side distinguishes it from the second side in all allocations. There are at least

    2^floor(.999 J)-2 > B=floor(L^.69)

choices for large P, using .999 log 2>.69. Keep exactly B split edges per label. This differs from using B separate graphs, one edge per row in each. We will pool them.

### 2. A robust edge lemma for the pooled graph

Write eta=.099. For each parameter row let alpha be the coefficient in k, g the exponent in G, and set a=.0436 in the first two rows, .0396 in the last. Put c=1.315. The following strict scalar inequalities will be used:

    c alpha < a,
    g < 1-h,
    .055+g+a < eta,
    eta < (2-1.73)/2.

We work with an arbitrary graph of split edges from the allowed family with both axes <=P^h. Assume for the moment that ALL large primes on first-side vertices lie in a set disjoint from the large primes on second-side vertices. This is obtained by coloring in §3, not assumed of S.

Partition first-side integers into bins [U,U(1+P/N)), starting at (N-P)/P^h and stopping at P^h. Use the whole last interval for nominal integer counts. The compatible second-side interval is [(N-P)/(U(1+P/N)),N/U]. Both lengths grow at least as a fixed constant times P^(1-h), their product is comparable to P²/N, and the bin count is <=3(N/P)L eventually. In particular the product of the two nominal integer counts is <=8P²/N; the sum over all bins of these products is <=24 P L. These constants follow from the length U P/N and the second length 2(P/U)/(1+P/N), with rounding errors relatively o(1). Sort the two nominal vertex counts in a bin as n<=m; orientation is part of the bin data. Then n >> P^(1-h) and m >> P^.135. Vertices must have a large prime as in the statement, but the nominal counts include all integers.

For a fixed vertex, in an interval of u consecutive integers, at most O(1+u P^-eta) distinct integers share any large prime with it or equal it: there are at most floor(h/eta) large prime bases in the vertex, and each such prime hits at most 1+u/q integers. The same bound applies if that vertex belongs to another interval. Call this a conflict. All constants here can be fixed over the three parameter choices.

Define an edge (x,y) in its bin (smaller side first) to be robust if there exists a subset D of its y-neighborhood containing x, of size d>=n/(100 L^c), with the following property. Among the d^(k-1) ordered completions of x by k-1 elements of D, at least half have no conflict anywhere within the k-tuple, and the tuple has at least m P^-a common neighbors in the graph restricted to this bin. This definition is MONOTONE on adding edges, because the witness subset D is allowed to stay unchanged.

We claim that the number of nonrobust edges in any such graph is less than ceil(P/L^.315), for sufficiently large P. If there were that many, restrict to the nonrobust edges. Some bin has edge density >=1/(24 L^c). Discard from star counting vertices y with degree d_y<n/(100 L^c). At most m n/(100 L^c) edges are lost, leaving >=mn/(48 L^c). By convexity, with discarded degrees set to zero, the sum of d_y^k is at least m(n/(48 L^c))^k. Among these ordered stars the fraction with a same-side conflict is o(1) uniformly: at each retained center the fraction is

    O(k²(1+n P^-eta)/d_y) = o(1).

The number of stars whose tuple has fewer than m P^-a common neighbors in this restricted graph is at most n^k m P^-a. Dividing by the lower bound for total stars gives

    P^(-a+c alpha+o(1)) = o(1).

Here (48 L^c)^k=P^(c alpha+o(1)). Thus more than half the ordered stars are good. Averaging by y and by the first tuple entry x gives one edge robust in the restricted graph, with D its full neighborhood there. Monotonicity makes it robust in the original graph, contradiction. This is an absolute bound on bad **edges**, not a bound on bad prime labels. Pooling B allocations changes the exponent of the guaranteed bin density from approximately 2 to 1.315.

### 3. Simultaneous construction through an anchor

Suppose a fixed positive normalized fraction of S violates the transfer conclusion along a sequence of P,N. Delete the o(P/L) exceptions of §1 and keep B allocations per violating row as there. Color all primes >P^eta independently with two colors, retaining a row if its chosen first-side large primes all have color 1 and all second-side large primes color 2. Every row has at most 18 such primes, with disjoint supports on its original sides, so some coloring retains at least 2^-18 of those rows. The coloring probability is used only for this finite existence argument: it is not a hypothesis on N or primes in progressions.

Each retained row still has all B split edges. Distinct rows cannot give the same ordered split. Now the graph satisfies the cross-side condition in §2, even for vertices in different bins. The edge count is >> (P/L) B >> P/L^.31, where the constant may depend on the chosen positive fraction. Since the number of nonrobust edges is O(P/L^.315), their proportion tends to zero. Some retained row has at least B/2 robust allocations. At least half of these have the same orientation (bin's smaller side corresponds to the same original anchor side). Keep at least ceil(B/4) such allocations.

We next choose G grids for each kept allocation, in any order, never reusing nonanchor vertices and never allowing a conflict between nonanchor vertices on the same original side. At each step use the robustness witness D for the chosen anchor edge. Its current bin has dimensions n,m. The number of previously selected grids is at most B G, and each used at most k-1 nonanchor entries on this same small side. Excluding proposed completion entries that conflict with any of these costs at most this fraction of all d^(k-1) completions:

    O(k² B G (1+n P^-eta)/d)
      = P^(g-min(1-h,eta)+o(1)) = o(1).

This also excludes equality. Every good tuple already avoids the large primes of the current anchor x. All current and previous small-side anchor entries have the same large-prime support by §1, so there is no need to exclude additional primes coming from those entries. Choose a good unblocked tuple, possible because the original good fraction is >=1/2. It has at least m P^-a common neighbors. Include the anchor y (it is adjacent to the tuple by definition of D), then greedily select m0-1 other neighbors. Avoid conflicts with y, the entries being selected, and the previous large-side nonanchor entries. At each step the total number blocked is

    O((B G+1) m0 (1+m P^-eta))
      = o(m P^-a),

by m >> P^.135 and .055+g+a<eta<.135. Again the anchor y protects exactly the large-prime support of all large-side anchor allocations. All vertices on different original sides are automatically conflict-free by the coloring.

The resulting rows are all edges in the original graph, hence labels from S. For distinct cells in a single grid their products cannot agree: a prime >P^eta belonging to a differing entry is absent from all other entries of the grid. Across grids, any cell other than the anchor contains a nonanchor entry with its own large prime, absent from every other grid's entries. Hence its product cannot occur in another grid, proving simultaneous label disjointness. That also proves all required large-prime support conditions. The anchor allocations remain distinct unordered splits. We constructed the required family through one of the assumed violating anchors, a contradiction. The arbitrary positive-fraction argument proves the uniform o(P/L) loss claimed in the statement.

### 4. Direct arithmetic comparison including stricter capacities

For the narrower band put B0=1.667, v=B0-h0 and r=2h0-B0. The direct eligible fraction at V=0 is at least

    1 - T - U/3 - .000541 - o(1),                                   (1)
    T = (8/h0) [1/(1+h0-B0)-1/(2-B0)],
    U = log(.5/r) + 2 log(v/(1-v)).

This is the direct calculation of #106 §§1,5 with h0 substituted; no extended triple sieve is used. In detail, #107 §2 at d=1 gives the uniform top strip cost T+o(1) for any of these fixed capacities (the cofactor is polynomially large, and the two-form progression length is >=P^(1+h0-B0-o(1))). Delete witness rows first if present. With all remaining primes <=P^h0 each nondeficient row requires a distinct owner prime, hence at most pi(P^h0)=o(P/L) rows are nondeficient. Remove squares of primes >P^.099 at the same negligible cost, using the sum of P/q²+1 up to sqrt(N).

If an item of size log_P q is >=v, both it and the complement fit in two bins of capacity h0. Otherwise put at most two items >r on separate sides, placing smaller items successively on the lighter side. The new load on that side is at most (B0+r)/2=h0. Thus every packing failure contains at least three distinct primes in the window (r,v). Counting incidences through .5 contributes log(.5/r)+o(1) by Cor. 1.4 up to sqrt(P)/L^12, and BT on the terminal vanishing strip; above .5 BT contributes 2 log(v/(1-v))+o(1) by partial summation. This yields U/3. Nonreduced prime bases can affect only O(L) labels.

Any packed side has size at least (N-P)/P^h0, of log_P size >.666 for large P. If that side has no prime >P^.099, its small distinct factor mass is >.666-o(1), except for o(P/L) labels. Extra multiplicities are negligible on average: for powers <=sqrt(P)/L^12 apply BT and the convergence of sum_q log q sum_(j>=2) 1/phi(q^j), divided by L; for larger powers use integer counts P/q^j+1 and the summable reciprocal tail plus O(P^(B0/2) L) powers. First powers of primes <=L^12 cost o(1) in normalized average by BT as well. The fifth factorial moment of the remaining log weights through .099 is <=.099^5+o(1), since products of five distinct primes have exponent <=.495 and least prime >L^12; use Cor. 1.4 and partial summation. On a row with mass >.666 the fifth ordered distinct statistic is >=product_(i=0..4)(.666-i*.099). The ratio is <.000541, with fixed slack to absorb a vanishing mass error. With squares above eta already removed, the two packed sides have disjoint large-prime supports. This proves (1), and deleting o(P/L) anchors in the transfer does not use any of the strict margin.

The adjacent script bounds the logs by rational series; at h0=.9995 the right side without o(1) exceeds .36222, at h0=.9975 it exceeds .20613. For h0=.999999 the small-residual supplement to #106 separately proves a direct margin >.42249 under V L/P<=.005 increasing by .005-V L/P, and a margin >.95307 under its further hybrid estimates. Applying the transfer to the eligible splits there gives .427 and conditional .958, respectively, with the stated small relaxation of capacity. There is no need to assert that the earlier chosen grids themselves already have the new property.

### 5. Control and finite checks

The witness-rich control in #105, including the full owner-chain supplement in its later version if granted, supplies >.110 P/L deficient marked anchors with split capacities .999 at heights with V L/P>.399, simultaneously with the specified rank tests. The transfer applies to that selected collection because every such anchor already admits an eligible split, and each new cell is still a member of this marked collection. Thus (conditional only on that earlier control) these heights have >.109 P/L of the new simultaneous anchors in the second parameter row, including all the same rank conditions on N. An unconditional cap below .109 on this property cannot distinguish those controls. The new theorem is about any chosen set of eligible labels, so no independence is assumed between the rank and grid properties.

A finite control checked by the adjacent script uses P=1000000000039, N=100128797861668087786 and anchor l=602538330241, with initial split (9973000995,10039986691). Move the factor 3 to the second side to obtain (3324333665,30119960073). Here are two distinct 2-by-2 grids through each split, given by the nonanchor entry on each axis:

    initial split:     (9973001049,10039986653), (9973001009,10039986705)
    moved factor:      (3324333661,30119960253), (3324333671,30119960125).

All 13 labels are distinct except for the common anchor; all nonanchor large-prime supports are mutually disjoint and avoid the anchor. Every prime power in every selected row is shared by another prime label (the auxiliary labels 7 and 911 suffice together with the grid labels). N-83 is a prime >P, certified by the complete factorization of N-84 and the order test with base 5. We do not claim the enormous asymptotic grid dimensions or the moving cutoff in §1 are realized at this sample. The finite example checks arithmetic support and intersection structure, not the asymptotic bin dimensions, orientation test, or a BadFamily. The script uses only the Python standard library, trial division for the small primes, and exact rational constants and modular exponentiation for the witness.

## First unsupported estimate / gaps

The transfer theorem is a stronger necessary structure, not an upper bound. To close the narrower band it would suffice to exclude the second-parameter structure on more than .362 P/L anchors at a height with V=0 (or use the stronger first-parameter bound once the proposed hybrid estimates are independently accepted). A universal prohibition that ignores V is not justified, and the control comparison explains why a very small cap would be false. The graph proof has not been independently audited or formalized in Lean; no Lean executable was available in this environment. There is no explicit numerical P0. The first row's final capacity is .9999991, slightly relaxed from .999999, and the number of grids per allocation is a little smaller than in the previous single-allocation supplement. This is offset by simultaneously different allocations, support disjointness and larger first dimension; it is not a literal inclusion in every earlier grid statistic. Neither the transfer nor the control resolves the large-module/residue estimate (42) of API cycle 10.

## Quantitative gain (or quantified obstruction)

Previous constructions either gave polynomially many grids through one allocation, or disjoint grids through many allocations with a log-sized first axis of coefficient .015 and without disjoint large-prime supports across allocations. Pooling the B splits and using a monotone robust-edge criterion gives both requirements at once. The density loss in robust star counting is 1.315 alpha rather than 2 alpha or 2.69 alpha. The first dimension increases from .020 (single allocation) to .033, a factor 1.65, while keeping the second dimension P^.055. In the stricter third row >.206 P/L anchors each have floor(L^.69/4) allocations with P^.0023 grids per allocation and the stated global disjointness. This raises the polynomial exponent of the simultaneous multiplicity well beyond .0000009 while keeping a positive absolute anchor fraction by an entirely direct packing estimate.

## Next action

Use the global disjointness of nonanchor prime factors across different allocations to study a conditional incidence budget at V=0. An upper bound only on the unrestricted edge or rectangle count has the matching-order obstruction of #107. The new statistic retains the repeated large support of the anchor and separates each independent nonanchor support. No paid API call or rerun was made; cycle 10 (run 51907136504) remains the latest scheduled completed run on the base, with estimated cost $1.332972 as previously recorded in #108.
