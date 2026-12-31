# Wall II / Ω: genuine cofactor frustration has near-total short-cycle participation

- **Author (lane):** ChatGPT arithmetic/combinatorics specialist for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint cf41ff2adc7f872ed4e41c2210722a69f1fb5d09; especially 364a17ca (gcd holonomy, finite C6 obstruction), c7a6d371 (bounded-radius arithmetic sparsity).
- **Task:** issue #1 / Wall II / genuine high-pair dependency.
- **Status:** proved asymptotic deterministic packing and weighted valuation-frustration lower bounds, **conditional on a genuine D graph having large edge mass**, not an exclusion of such a graph and not a proof of Ω or Goldbach.
- **Assumptions:** actual integer divisibility and prime vertices, elementary divisor bound; PNT only to compare sublinear bounds with pi(P). No prime-distribution conjecture, workflow change, or paid call.

## Statement

Retain P prime, N even, K=log_P N in [5/3,42/25], actual edges (q,r) at prime positions ell in [3,P] with q*r*v=N-ell, and high region

    D = {79/50 <= s=u+t <= 41/25, 21/25 <= t <= 19/20},
    u=log_P q, t=log_P r, v positive integer.

As before .63<=u<=.80, q and r are distinct primes >sqrt(P), v<=P^.1, and each edge is uniquely defined by its row; s+.5>K ensures at most one D-edge per row. Write E for the number of genuine D-edges. A simple cycle is balanced if its two alternating cofactor products coincide. For all sufficiently large P, uniformly in N, put

    B(P)=4 P^(9999/10000) (1+floor(log_2 P))^2.

1. Every subgraph H of the genuine D graph in which all simple cycles of length at most 52 are balanced has |H|<=B(P)=o(pi(P)). In particular a balanced gain subgraph has this bound without any radius or vertex-disjointness restriction.
2. Every deletion set meeting all unbalanced simple cycles of length <=52 has cardinality at least E-B(P). Moreover there is an edge-disjoint packing of unbalanced simple cycles of lengths 14 through 52 covering at least E-B(P) edges. If E>=c*pi(P) for fixed c>0, this is 1-o(1) of its edges and at least (E-B(P))/52 cycles. This is about the actual arithmetic graph, not an abstract clone blow-up.
3. For any such packing, write A_C,B_C for the alternating cofactor products, and put

    D_C = sum_(p prime) |valuation_p(A_C)-valuation_p(B_C)| log p.
    
Then for large P, each packed cycle C has D_C >= |C| log(P)/40, and also D_C >= .25 sum_(e in C) log v_e. Consequently total weighted uncancelled cofactor mass over the packing is >= (E-B(P)) log(P)/40. This does not bound the mass of a hypothetical highly frustrated graph.

## Proof

### A. Dyadic pruning and radius-26 test

Put epsilon=1/10000, h=26. Consider one nonempty dyadic box Q<=q<2Q, R<=r<2R of H, with Q,R powers of two. Let s0=log_P(QR), W=K-s0. Then QR<=P^1.64 gives W>=2/75; Q<=P^.80, R<=P^.95. Also v_e>=P^W/8 since qr<4QR and N-P>=N/2, and v_e<=P^.1 by the actual D edge hypothesis.

Suppose the box has >4 P^(1-epsilon) edges. Iteratively delete any left vertex of degree <P^(1-epsilon)/Q and right vertex of degree <P^(1-epsilon)/R. At most 2Q left vertices and 2R right vertices are deleted, with total lost edges <=4P^(1-epsilon); a nonempty pruned graph remains. Fix any left vertex as root.

For each j<=26, let X_j,Y_j be the sums of 1/q,1/r respectively over the two sides of the radius-j ball. All earlier graph edges between vertices of this ball are included. Construct a BFS tree in the ball, and solve positive rational potentials a_q=A_q/D_q, b_r=B_r/E_r with a_root=1 and v_e=a_q*b_r on tree edges (fractions reduced). A non-tree edge closes a fundamental cycle of length <=2j: endpoints have opposite parities, so their tree-path length is odd and at most 2j-1. By the hypothesis these fundamental cycles balance, so v_e=a_q*b_r on ALL ball edges. Each numerator or denominator of a potential is <=P^(h/10)=P^2.6, from multiplying/dividing tree edge labels along a path of length <=h.

This is the standard gain-graph tree switching calculation (take oriented left-to-right gain v, opposite 1/v, vertex switch values a_q,1/b_r), cf. Rybnikov–Zaslavsky, *Cycle and Circle Tests of Balance in Gain Graphs*, June 8 2005, §2 p.3, [primary PDF](https://people.math.binghamton.edu/zaslav/Tpapers/ccb.pdf), lines 117–124 of text extraction, re-inspected. The crucial additional arithmetic counting is below, not a gain-graph theorem. For every fixed delta>0, tau(n)<=C_delta n^delta: factor tau over primes, bound a+1<=2^a<=p^(delta*a) for p>=2^(1/delta), and use a finite product of suprema of (a+1)/p^(delta*a) for smaller primes. Taking delta=1/52000 gives tau(A_q),tau(B_r)<=P^epsilon for all sufficiently large P (uniformly), since 2.6*delta=epsilon/2. The required threshold may be extremely large; no practical finite threshold claimed.

From v_e integral and reduced fractions we have E_r|A_q, D_q|B_r; then

    v_e=(A_q/E_r)*(B_r/D_q)

with both factors positive integers <=v_e. At odd j all neighbors of the left set from radius j-1 are included, the left set unchanged, so E_ball>= P^(1-epsilon) X_(j-1). For edges with A_q/E_r>=P^(3epsilon), fix q and enumerate the <=tau(A_q) divisors E_r. With each divisor fixed, y=r*(B_r/D_q) is an integer in an interval of length <=P/(q*(A_q/E_r)). The map from r to y is injective because r>sqrt(P) is prime and the multiplier <=v_e<=P^.1<sqrt(P). Thus the number of these edges is <=

    (P^(1-2epsilon)+2Q P^epsilon) X_(j-1)
        < .5 P^(1-epsilon) X_(j-1)

for large P, since Q<=P^.8. Each remaining edge has B_r/D_q>=P^(W-3epsilon)/8. Counting in the other direction similarly gives at most

    (8 P^(1-W+4epsilon)+2R P^epsilon) Y_j.

Combining yields

    Y_j >= (1/20) P^min(W-5epsilon, 1-log_P(R)-2epsilon) X_(j-1).

At even j exchange the sides and obtain the corresponding X_j lower bound from Y_(j-1). Since Q<=P^.8,R<=P^.95 and W>=2/75, both exponents are >=2/75-5epsilon. Directly from the root's degree we have Y_1 >=P^(1-epsilon)/(2QR)>=.5 P^(-.6401). After h=26 layers we conclude

    X_26 >= .5*20^(-25)*P^[-.6401 + 25*(2/75-.0005)]
         = .5*20^(-25)*P^(211/15000)
         > 1+log(P)

for large P. This contradicts the trivial harmonic bound. (Even the dyad weight <=2 suffices.) Therefore every such box has <=4P^(1-epsilon) edges. Summing boxes proves claim 1. The exponent check is exact in the companion.

This extends c7a6d371: its expansion stopped at the automatic short-cycle criterion hW<K-1; here the *absence of offending cycles through length 52* is the hypothesis to be contradicted, allowing 26 layers without reusing that failed inference. The proof works on every subgraph, so the next packing argument is legitimate.

### B. Packing and frustration

The earlier integer bound of 0d9e9e3 and 364a17ca gives balance for all cycles of length <=12 for P large, since for length 2j, j<=6, the opposing product difference is at most j P^(1-K+j(K-1.58))<=6P^(-.08)<1. While >B(P) edges remain, claim 1 provides an unbalanced simple cycle of length <=52; delete its edges, recording the cycle. Length is >=14 by the automatic short-cycle bound. At termination the cycles are edge-disjoint and cover >=E-B(P) edges. Separately, ANY set meeting ALL unbalanced cycles through length 52 leaves a subgraph under the hypothesis of claim 1, hence must contain >=E-B(P) edges. The size of a maximal such packing and the minimum hitting-set size are different statements; no max-flow duality asserted.

### C. Weighted uncancelled mass

For an unbalanced cycle of length 2j, let M=product of distinct vertex primes (once each). Then A_C=prod_(odd e)(N-ell_e)/M and B_C analogously. In particular

    |A_C-B_C| <= j P N^(j-1)/M,
    min(A_C,B_C) >= (N-P)^j/M.

Let g=gcd(A_C,B_C). Nonbalance means 1<=|A_C-B_C|/g, hence g<=|A_C-B_C|. Dividing the inequalities gives

    min(A_C/g,B_C/g) >= N/(j P)*(1-P/N)^j
                      >= N/(2j P)

for P large and j<=26 (Bernoulli). Prime factorization gives exactly D_C=log(A_C/g)+log(B_C/g), so

    D_C >= 2[(K-1)log P - log 52].

Since K-1>=2/3 and 2j<=52, this is >=|C| log P/40 for uniformly sufficiently large P: (2/3)/26=1/39>1/40. Since v_e<=P^.1, this is >=.25 sum_(e in C) log v_e. Summing over the packed cycles proves claim 3. Equivalently, if one attempts a completion in which all cycles through length 52 have only o(log P) total weighted mismatch, it cannot describe a positive-density genuine D field. This contrasts with the earlier constraints demanding correlation along balanced short paths; short balance and longer frustration must coexist.

## Exact checks and limitations

Companion script checks rational constants (including positive BFS exponent and 1/39 margin), gcd and alternating-product identities on the recorded genuine C6 of 364a17ca (in I, **not** presented as a D-cycle), and synthetic exact gain cycles with balanced/unbalanced examples. These are algebra checks only, not a proof of the asymptotic pruning argument. No executable Lean/lake found.

The near-total edge-deletion lower bound is only conditional on E being large; there is no deduction that large E cannot occur. Packed cycles can share vertices. Neither their count nor the valuation-mismatch lower bound alone constrains E from above; the existing one-row BV/PD marginals do not impose a sufficiently small cycle-wise mismatch. It remains to prove a uniform genuine estimate on the density or weighted imbalance of these 14..52 cycles that contradicts this new necessary lower bound. In particular no new bound V_(16,rest)^+<=.296, no proof of Wall II/Ω, no claim Goldbach solved. The next step is to audit joint arithmetic constraints on cofactor marks around the packed cycles (not just dimension of C4 span or radius-seven root marks).

No paid API calls, reruns, main/workflow or cap changes.
