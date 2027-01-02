# Mur II: short pure-high cycles and eight distinct high primes

- **Author (lane):** ChatGPT / coordinator.
- **Date:** 2027-01-02 17 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source f65832ed97dc8464a041f12b517d132868cc5bcf.
- **Task:** issue #1 / M2-M3 / high-core structure.
- **Status:** proved structural implication under inherited bad-family (BF) hypotheses and previously derived estimates, not BF exclusion.
- **Dependencies:** cycle-15 robust core and multi-high lower bound; cycle-13 full-high switch; ordinary PNT.

## Statement
Same BF: P odd prime, N even, P^(5/3)≤N≤P^(42/25), L=log P, m=π(P)-1. On the robust core all high factors q>sqrt(P) are simple and ≤U=P/L^5. More than .287m rows have at least two highs. Each row is an odd prime i≤P. Write v for the entire quotient of N-i by its high factors. There are at most three highs since N<P². The cycle-13 switch bounds the rows with v≤P^β by (-2 log(1-2β)+o(1))m uniformly at β=.03. Thus >.162m rows have 2 or 3 highs and v>P^.03 (.287+2log(.94)>.162); at least one of the exact-two and exact-three cohorts has >.081m.

**New dichotomy:** for sufficiently large P uniformly in N under these hypotheses, either more than .08m actual rows can be packed into simple pure-high cycles of lengths 3–20 (every row has exactly two highs and v>P^.03); or more than .08m actual rows can be packed into rainbow four-cycles (each row has exactly three highs and v>P^.03). In the latter each cycle has EIGHT distinct high primes, all ≤P^.65. Packings are edge/row-disjoint, not necessarily vertex-disjoint.

## Proof: exact two
Assign row i the edge {q,r}. Distinct labels cannot share two high primes: qr>P divides their nonzero difference of absolute value <P. Hence simple graph. Since qr=(N-i)/v<P^1.65, min(q,r)≤P^.825. Split vertices into small ≤P^.825 and big >P^.825, ≤U. No big-big edges.

Small-small graph: greedily remove edges of cycles of length ≤10. Residual has girth >10 (including acyclic). Suppose residual E≥εm for fixed ε>0 along arbitrarily large P, V≤P^.825. Peel vertices of current degree <E/(2V), with E,V initial residual counts. At most E/2 edges lost; resulting nonempty graph has min degree d≥E/(2V) >>_ε P^.175/L. Nonbacktracking paths of length five from any root are simple and have distinct endpoints (two distinct paths with common endpoints would contain a cycle of length ≤10). Thus V≥d(d-1)^4 >>_ε P^.875/L^5, contradiction.

Small-big bipartite graph: greedily remove cycles of length ≤20. If residual E≥εm, peel left/right vertices of degree <E/(4V_L), <E/(4V_R), respectively, with V_L≤P^.825, V_R≤U, counts fixed before peeling. Lose at most E/2 edges, leaving min degrees d_L >>_ε P^.175/L and d_R >>_ε L^4. Nonbacktracking paths of length ten from any left root have distinct left endpoints by girth >20, so V_L≥(d_L-1)^5(d_R-1)^5 >>_ε P^.875 L^15, contradiction. Residuals of both graphs are o(m), uniformly. Therefore >.08m labels packed. 

## Proof: exact three
Every high prime ≤P^.65 (other two have product >P and v>P^.03). Deterministically choose two smallest high primes as edge endpoints, third as color. Pair uniqueness gives a simple properly edge-colored graph: incident edges with same color would share two high primes. There are V≤P^.65 vertices.

Greedily delete rainbow simple four-cycles. In residual, any two distinct vertices x,y have at most three common neighbors. Each length-two path through a common neighbor has two distinct colors. Fix one path with colors a,b. Every other such path must share a or b, otherwise they form a rainbow C4. By proper coloring each color appears in ≤2 such paths (once at each endpoint). Including fixed path, at most 2+2−1=3 paths. Double count: sum_z binom(deg z,2)≤3 binom(V,2). Cauchy gives 4E²≤2EV+3V²(V−1)≤2EV+3V³. If E>V, then 2E²≤3V³. Thus E=O(V+V^1.5)=O(P^.975)=o(m) uniformly; >.08m rows packed. 

Cycle vertices q1,q2,q3,q4 distinct, color primes s12,s23,s34,s41 distinct. A color cannot be an endpoint (distinct high factors), nor a nonendpoint cycle vertex (that row would share two primes with the adjacent row containing that vertex). Hence EIGHT distinct high primes.

## Arithmetic in exact-three alternative
Write n_ab=N−i_ab=q_a q_b s_ab v_ab and Q=q1 q2 q3 q4>P². Then
D=(n12*n34−n23*n41)/Q=s12*s34*v12*v34−s23*s41*v23*v41.
Each of the four colors divides exactly one of the two alternating products because v carries only primes ≤sqrt(P). Therefore D≠0, gcd(D,s12*s23*s34*s41)=1. The n's lie in [N−P,N), so 0<|D|<2NP/Q<2N/P≤2P^.68. Each alternating cofactor product exceeds P^1.06; relative discrepancy <2P^(-.38). Also i12+i34−i23−i41≠0: equality gives i12−i23=i41−i34, nonzero difference divisible by q2 and q4, impossible since |difference|<P.

## Quantitative gain, first unsupported estimate, next action
Positive-density pure-high short-cycle packing, not just mixed marked wedges. Exponents .875>.825 and .975<1, with explicit nonzero determinant in branch two, four color-prime coprimality constraints and relative discrepancy O(P^(-.38)). None is a contradiction. First unresolved estimate: a pointwise upper o(m) for packed row labels in BOTH pure-high cycle families, or sharper incompatible floors. No averaging over N can establish this. Separate from mixed rough rectangles and Lemma Ω. No effective P0; no Goldbach closure.
The proof is self-contained: elementary minimum-degree path version of Moore bound and rainbow C4 double counting. Neither an unverified literature theorem nor a mobile-residue prime estimate is used. Python checks test finite algebra only; Lean candidate targets finite color cover, polynomial edge bound and rational thresholds, not the analytic input or the full graph theorem.

## Literature transfer / independent checks
Alon–Hoory–Linial, *The Moore bound for irregular graphs* (2002), Theorem 1 p.2: graphs of girth g and mean degree at least d≥2 have order at least the Moore expression n0(d,g). Primary https://web.math.princeton.edu/~nalon/PDFS/ahl1.pdf; accessed theorem and p.1 tree argument. Our asymmetric bipartite peeling instead keeps separate minimum degrees; the ordinary mean-degree statement alone is not that refinement.
Keevash–Mubayi–Sudakov–Verstraëte, *Rainbow Turán Problems*, Theorem 1.2 (K2,2 case) and discussion following Theorem 1.3 p.3: O(V^1.5) edges in proper coloring forbidding rainbow C4. Primary https://mathweb.ucsd.edu/~jverstra/PAPERS/rainbow-turan-final.pdf. The graph properness and dictionary q,r→endpoints, s→color are proved above, and the explicit finite constant was derived independently. Neither reference estimates primes in the resulting eight-prime configuration.
Finite checker: 176 synthetic proper-colored graphs, 11856 packed edges; 285 actual distinct-high triple rows tested at four scales with true high/low thresholds, not hypothetical BF. All checks pass.
