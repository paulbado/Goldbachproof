# Mur II — genuine second-generation gcd cut and directed prime-label cycles
- **Author (lane):** ChatGPT arithmetic_actual, coordinator/referee; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 source 2195b00ab51d0c5417570e85bc52916f32068277.
- **Task ID:** issue #1 genuine M2/M3 arithmetic, not factor-only or rank-only graph models.
- **Status:** unconditional uniform paper proof of second-generation divisor bound and directed-cycle enumeration. Does not give a joint saturation contradiction; no assumption of generic graph cycle scarcity. 
- **Assumptions/dependencies:** elementary CRT, odd spacing, unique factorization, fixed-order divisor bound (Tao *254A Notes 1*, §3 Lemma 30 and proof, https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ reopened). Ordinary PNT only for o(pi(P)). Earlier factor-product cycles arith16–18, internal-wedge-obstruction explicitly not reused as rarity claims. Existing M23RowCount, M23DoubleCharge and WilliamsonResidual for arithmetic context.

## Statement — actual child gcds
P prime, P<N<P² even, I all odd primes <=P. Actual arc i→q means q is an odd prime in (sqrt P,P], q|N-i, i in I. At most three arcs leave any i, by product divisibility. Every unordered high pair {q,r} occurs in at most ONE row because qr>P and two distinct rows differ by <P. Here the child row N-q is itself a required row if BadFamily holds; no fake divisibility.

For real sqrt P<=A<=B<=P and D>=1, number of actual high-pair occurrences q<r, q<=A,r<=B with gcd(N-q,N-r)>D is bounded by
    AB/(4 floor D) + B(1+log B)/2.                           (1)
For any fixed eta,delta>0, all but O(P^(1-min(eta,delta)) log³P) actual high pair occurrences with max(q,r)<=P^(1-delta) satisfy
    gcd(N-q,N-r)<= qr/P^(1-eta).                              (2)
(The power claim nontrivial for 0<eta,delta<1.) Consequently for K=log_P N<=1.68, all but O_eta(P^(1-min(eta,.32)) log³P) triple rows q1,q2,q3>sqrt P satisfy
    lcm(N-q1,N-q2,N-q3) >= (1-P/N)^3 N P^(3-3eta).            (3)
Every child pair in those triples has gcd<=P^(.18+eta); for eta<.32 their high prime-factor sets are pairwise disjoint. This is a pointwise uniform theorem on actual rows, not an exceptional-height law. The exceptional objects are pairs/rows at EACH N.

## Proof
Every such gcd d is odd, >D and divides q-r; hence d<=B/2. For a fixed d, q comes from N mod d and is odd, so at most 1+A/(2d) choices. Given q, distinct r in same class and odd (q itself in larger interval), at most B/(2d) other choices, since the entire interval [1,B] contains <=1+B/(2d) elements of the class. Ignore primality, sum over ALL integers d>D; union bound, integral tail sum_{d>D}d^-2<=1/floor D and sum_{d<=B}1/d<=1+log B. Uniqueness of pair-to-row gives (1), without event-independence.
Partition q,r into dyads [Q,2Q),[R,2R) intersected with eligible band; q<r. Failure of (2) implies d>QR/P^(1-eta). Since Q,R>=sqrt P/2 this threshold >=P^eta/4 eventually >2. Applying (1) with A=2Q,B=2R (truncate at P if needed) costs O(P^(1-eta)+R log P) per dyad. R<=P^(1-delta), O(log²P) boxes. This proves (2) with absolute explicit elementary finite sum in (1).
If triple, product q1q2q3 divides N-i, so each qi<N/P<=P^.68 and each qiqj<N/sqrt P<=P^1.18. Apply (2) with delta=.32 to all three pairs. Since each failing pair identifies at most one row, same error for triple rows. Product of three gcds <=(q1q2q3)^2/P^(3-3eta)<=N²/P^(3-3eta). For positive a,b,c, lcm(a,b,c)>=abc/(gcd(a,b)gcd(a,c)gcd(b,c)) prime-power by prime-power (exponents sorted u<=v<=w: u+v+w-(u+u+v)=w-u<=w). Numerators >=(N-P)^3. This proves (3). 
For pair row the same reasoning yields lcm(N-q,N-r)>=(N-P)^2 P^(1-eta)/(qr). On the previous local polygon s<=1.31 the gcd exponent <=.31+eta whenever max exponent bounded away from 1. This is an actual two-generation condition absent from the generic AP/L² countermodel. It does not say either child has high factors. Under BadFamily both child complements are <P-smooth, but (3) alone is compatible with their prime-power union.

## Directed cycles on labels, not on factor-grid vertices
For distinct prime labels i1,...,ik (k fixed >=2), a genuine directed closed cycle obeys i_j+a_j i_{j+1}=N cyclically, with positive integer a_j. In Wall II N>=P^(5/3), a_j>1 for large P (for finite statement require N>2P). Put A0=prod a_j. Substituting cyclically gives (1-(-1)^k A0)i_j=N times an integer. Distinct prime labels are coprime, so N|1-(-1)^k A0. For product of labels >=Y, A0< N^k/Y. For a fixed ordered coefficient tuple the cyclic linear equations have nonzero determinant because A0>1, hence at most one ordered tuple of labels. Thus the EXACT finite upper bound for ordered cycles is
    sum_{2<=d<N^k/Y, d=(-1)^k mod N} tau_k(d).
Since d<=P^(2k) and tau_k(d)<=tau(d)^(k-1), divisor bound gives O_{k,zeta}((1+N^(k-1)/Y)P^zeta) for every fixed zeta>0, uniform N in sector. For K<=1.68:
- triangles all vertices >P^.80: O(P^(.96+zeta))=o(m) when zeta<.04;
- reciprocal arcs all high: O(P^(.68+zeta))=o(m);
- reciprocal arcs with product >=P^1.295: O(P^(.385+zeta)).
Even sharper exact 2-cycle relation: i+a q=N, q+b i=N imply (a-1)q=(b-1)i, hence a=1+c i,b=1+c q with c integer >=1. Therefore N=i+q+c iq and (ci+1)(cq+1)=cN+1. N even, i,q odd, a,b odd, hence c even >=2, so iq<N/2. This is not true for the old unrelated bipartite cycles, and no generic inequality about those was invoked.

A further finite cut: in high graph any out-neighborhood of depth H of one vertex has <=1+3+...+3^H vertices. For a core C of prime labels <=P^(1-delta), the number of high pairs with both in one core out-neighborhood is <=|C| (1+3+...+3^H)^2/2 by pair-to-row uniqueness. Taking H=floor(delta log P/(4 log3)) gives O(P^(1-delta/2))=o(m); in particular high pairs both in C for which one reaches the other in <=H are rare. This does not imply that aggregate high weighted mass forces directed cycles or a shared ancestor; a small sublinear sink core may absorb a large number of inbound arcs.

## Tests / first unsupported step
Companion graph script verified 720 heights, 298680 genuine rows, 200973 arcs, 63840 exact double rows, 111 reciprocal cycles, 49 directed triangles (3 above .80), and pair uniqueness. For eta=1/10, 844 triple rows were checked for the gcd premise using exact integer powers; 713 satisfied it and all 713 passed the lcm implication exactly. Witness P=101,N=2272, i=11,q=17,a=133,b=205,c=12; triangle P=101,N=2270,(13,61,47), coefficients(37,47,171). Finite diagnostics not a proof of positive-density or infinite statements. Exact arithmetic Lean module for two/three cycle congruence separately submitted for kernel checking; the analytic/graph counting claims remain paper only. 
The first unsupported step is a saturation-dependent lower bound forcing many short directed cycles, shared child factors, or too-large second-generation lcm. The predecessor conditions and generic large sieve do not force this; sink-core phenomenon remains. Continue with actual low-mass bounds for selected child label rows rather than repeating failed unsigned wedge scarcity. No main edit, paid calls, paid rerun, or workflow change.
