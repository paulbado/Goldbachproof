# Mur II — coprime rough rectangles with synchronized signed gaps

**Cycle 17, 2 January 2027 — PROVED structural refinement conditional on the cycle-16 BF setup, not BF exclusion.** Source commit `f65832ed97dc8464a041f12b517d132868cc5bcf`; predecessor `research/proposals/wallii-coprime-rough-c4-20270102.md`. No external analytic input or paid call. The proof uses actual odd-prime row/mark occupancy, not an arbitrary unlabelled graph.

## Hypotheses and inherited fork

Same BF parameters: K = log N/log P in [5/3,1.68], m = pi(P)-1, L = log P, h=2/3, gamma=10^-8, beta=.00205, rho=.02, U=P/L^5. Rows are odd prime labels i<=P; a high prime q>P^h and canonical rough mark d>P^beta satisfy qd | N-i. All prime bases of d exceed P^gamma. Cycle 16 gives either marked overload weight >=.0006m on large (necessarily prime) marks d>P^rho, or an oriented distinct-row subcollection of small marks P^beta<d<=P^rho of weight >=.0003m. Retain weights in [0,1]. Work on the second branch. Set J=ceil(1.68/gamma), theta=41/1000, T=P^theta.

**Refined fork:** in that second branch there exist row-disjoint coprime rectangles with total marked weight >.00029m, for all sufficiently large P uniformly in K. Each has four distinct prime labels i_ab, q_a d_b | N-i_ab, distinct q1,q2 in the same width-T subinterval of a dyad R<=q<2R, coprime d1<d2, and the SAME SIGNED nonzero integer multiplier

    a = (i11-i12)/(2q1) = (i21-i22)/(2q2).

In particular 0<|q1-q2|<=T. All four factors q1,q2,d1,d2 are pairwise coprime (high primes exceed the small marks). Equal absolute multipliers alone would not suffice.

## Proof of refined packing

Divide each dyad (R>=P^h/2) into half-open bins of width T (last possibly shorter). In a bin let E be the current number of distinct oriented rows, Q the number of active q's, D<=P^rho the number of candidate marks, e_q the number of rows at q.

From actual odd-row CRT spacing, a q,d fiber has multiplicity at most M=1+P/(2R P^beta); odd labels in this fiber differ by multiples of 2qd. At most H=J(1+P/(2R P^gamma)) other rows at a fixed q have marks sharing a prime with a given row: its mark has at most J prime bases, and for a shared base p>P^gamma all such labels are congruent modulo 2qp. These are the inherited cycle-16 estimates.

Orient each unordered pair of rows at the same q with coprime marks by d1<d2; color the pair by (d1,d2,a), where a=(i1-i2)/(2q). This is an integer because q divides the label difference and the difference is even. There are at most A=P/R possible signed nonzero a's. At fixed q and fixed color there are at most M pairs: given i1 in its mark fiber, i2=i1-2qa is uniquely forced. This replaces the unsynchronized M^2 multiplicity by M.

Greedily remove four rows whenever two distinct q's in a bin have the same color. At termination each color occurs at at most one q, with at most M copies. Therefore the terminal coprime unordered pairs count is at most D(D-1)AM/2; its lower bound is

    [sum_q e_q^2 -(1+H)E]/2 >= [E^2/Q -(1+H)E]/2.

For a nonempty bin,

    E^2 <= Q(1+H)E + QD(D-1)AM,
    E <= Q(1+H) + D sqrt(QAM).

The last implication follows from x^2<=bx+c with x,b,c>=0: x>b+sqrt(c) would give x(x-b)>c. Empty bins contribute zero. Summing Q over bins in a dyad gives at most 2R, and over O(L) dyads the first term costs O(P/L^4 + L P^(1-gamma)), using R<=U.

For sufficiently large P, R>=T>=1. There are at most 2R/T bins and each Q<=2T. Thus the sum of the second terms over a dyad is at most

    2D(R/T) sqrt[2T(P/R)(1+P/(2R P^beta))]
    <= 2sqrt(2) D sqrt(RP/T) + 2DP/sqrt(T P^beta)
    <= 2sqrt(2) P^(1+rho-theta/2) + 2P^(1+rho-(theta+beta)/2).

The exponents are .9995 and .998475, both strictly less than 1. The terminal total is O(P/L^4 + L P^(1-gamma) + L P^.9995)=o(m), using the same prime-count asymptotics as the predecessor. Constants depend only on fixed exponents/J, uniformly in K. Since row weights are at most 1, removed weight >.00029m eventually. Deletion ensures row-disjointness.

## Arithmetic identities and the nonzero-determinant restriction

Write u_ab=(N-i_ab)/q_a, integral; then u_a2-u_a1=2a for both high primes. The two column differences are equal and divisible by the two coprime marks, so

    u11-u21 = u12-u22 = k d1 d2,   k integer.

Writing n_ab=N-i_ab, exact expansion gives

    det(n_ab) = 2a q1 q2 d1 d2 k.

The additive alternating gap now has a quantitative shortness bound:

    0 < |Delta| = |i11-i12-i21+i22| = 2|a| |q1-q2|
    <= PT/R <= 2 P^(1123/3000).

Here 1123/3000=1-h+theta. For x=min(q1,q2), the index is bounded by

    |k| d1 d2 = |u11-u21|
    <= N|q1-q2|/(q1 q2) + P/x
    <= NT/x^2 + P/x.

The P/x term (rather than 2P/x) holds because i11/q1 and i21/q2 both lie in [0,P/x]. Thus if x>=2P^(1-2beta)=2P^.9959, using d1d2>P^(2beta),

    |k| < (1/4) P^(K+theta-2+2beta) + 1/2 <= 3/4 < 1,

since K+theta-2+2beta<=-.2749. In that upper subrange k=0 and the rectangle is rank one in reflected products: N-i_ab=q_a u_b, u2-u1=2a, d_b|u_b. There is no guaranteed positive weight above this threshold. On lower bands k!=0 is permitted, with the displayed explicit uniform index bound. Nonzero additive Delta is NOT sufficient for nonzero determinant.

## Numerical checks and scope

Exact integer checker `goldbach_arith17_check.py` tests 400 even targets at P=200,500,1000,2000,4000 with relaxed small-scale cutoffs q>sqrt(P), prime marks 3<=d<=sqrt(P), and bins of width R. Observed 713 actual colored rectangles, all nonzero k. Verified their identities and terminal counting inequality. This is a sanity check, not a test of .00029m at the true asymptotic cutoffs.

Explicit finite rank-one counterexample to the algebraic implication "nonzero Delta implies nonzero determinant" (relaxed mark bounds and width T=2): P=20000, N=15248880, q1=3527, q2=3529, d1=7, d2=29; row matrix (15767,8713;7129,71). All six row/high-prime labels are prime; a=1; u1=4319=7*617, u2=4321=29*149; determinant zero, Delta=-4. It does NOT satisfy the true asymptotic small-mark interval. It shows rank-one impossibility is not a bare algebraic consequence of real prime labels and coprime marks.

## Coverage / first remaining lock

- Cycle-16 coprime packing: inspected, strengthened by signed-color and high-prime bin refinement, new relative to predecessor; no claim of literature novelty.
- CRT and finite packing: elementary supplied argument using predecessor's prime-count/rough hypotheses, no additional external theorem.
- M2/M3 analytic, Hughes theorem, Lemma Omega and the large-prime mark fork remain distinct and are not audited here.
- **First unresolved lock:** bound genuine synchronized reflected-prime rectangle count/weight (both k=0 rank-one and k!=0 indexed families) uniformly for every even N in BF interval, exploit the two simultaneous short gaps and true prime labels. Divisibility of det alone is not enough. No Goldbach closure.
- Lean: local executable unavailable (which lean returned nothing); finite checker is not a formal proof.
