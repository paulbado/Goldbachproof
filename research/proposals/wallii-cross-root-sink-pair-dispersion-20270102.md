# Mur II — quantitative cross-root sink-pair dispersion and all-high triangle cut

- **Author (lane):** ChatGPT arithmetic/combinatorics specialist; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, 06 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source 94618112561936b4662fad04e4d80754df4493e7.
- **Task ID:** issue #1, actual second-generation concentration across distinct roots, plus depth-three cyclic-return obstruction.
- **Status:** unconditional pointwise finite/paper upper estimates, with explicit constants, no BadFamily contradiction; no new Lean proof claimed. The essential interval uniqueness already has a verified Lean lemma in source.
- **Assumptions:** prime factorization, arithmetic progression spacing, geometric sums; fixed-order divisor bound for the triangle corollary only; PNT only for interpreting powers relative to m. Primary reference for divisor bound: T. Tao, *254A Notes 1: Elementary multiplicative number theory*, §3 Lemma 30 and proof, https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ (reopened, lines 565–568). No external analytic distribution hypothesis. 
- **Dependencies:** wallii-terminal-child-gcd-20270102.md for the actual-graph setup and prior depth-two result; wallii-second-generation-gcd-20270102.md for cyclic coefficients; Goldbach/M23RoughCollision.lean, `terminal_interval_unique` (source CI 53252959993) for exact narrow interval injection. The quantified cross-root estimate below is new, not an extrapolation of a generic graph rarity assertion.

## 1. Statement: uniform multiplicity per prescribed ordered pair of sinks

Let P be prime, N even, P < N < P², I the odd prime labels ≤P. Put m=|I| and

    G(i)={q in I: q>sqrt(P), q divides N-i}.

At most three high prime children per label (four distinct high primes have product>P²). A pair q<r of high children belongs to at most one row, since qr>P, and two labels differ by <P. For high s,t in I (allow s=t), define F(s,t) to count actual tuples (i,q,r) with q<r in G(i), s in G(q), t in G(r). Distinct i need not be disjoint as graph roots. Then

    F(s,t) < 51 (N/P)^(2/3),                                 (1)
    F(s,t) <= 102 (N/(s t))^(2/3) + 6 sqrt(N/(sqrt(P) s))
                + 6 sqrt(N/(sqrt(P) t)) + 1.                 (2)

These bounds are for all prescribed pairs simultaneously and thus for adaptive cores depending on N,P. They include terminal q,r, no deletion of high child labels, no assumption of random positions.

## 2. Proof of (1)

For q,r with common owner i set v=(N-i)/(qr), positive integer. If q and v are given, all admissible r lie in the interval [(N-P)/(qv),(N-3)/(qv)], of length ≤P/(qv)<sqrt(P)<t. They also satisfy r congruent N modulo t because t divides N-r. Thus at most ONE r, recovering i uniquely by i=N-qrv. The same argument interchanging q and r uses s as modulus. Unlike the terminal split in the previous note, this works everywhere because both second-generation sinks are high. This is exactly the integer statement of the existing Lean `terminal_interval_unique` with k=qv and g=t (or k=rv,g=s); the analytic summations themselves are not formalized.

Partition q,r into dyads [Q,2Q),[R,2R), Q=sqrt(P) x, R=sqrt(P) y, x,y nonnegative powers of 2, x<=y because q<r. Truncate at P. There are at most 1+Q/s <=2x eligible q satisfying q≡N mod s (since Q>=sqrt(P)), and at most 2y eligible r. Ignoring primality preserves upper bounds. Thus at most 4xy pairs. Alternatively each of at most 2x q values gives at most N/(QR) possibilities for positive integer v (no ceiling loss); for each of them r is unique by the interval injection. Writing W=N/P, the dyad contribution is therefore at most

    min(4xy, 2W/y).

Sum over all powers of 2 with 1<=x<=y, extending beyond P only to enlarge. Let z=W^(1/3)>1.

If y<=z, use sum_{x<=y} x <2y. The contribution summed over such y is at most 8 sum_{y<=z} y² <= (32/3) z².

If y>z, split x at a=W/(2y²). The sum over x<=a is at most 4y*2a=4W/y (zero if a<1). The number of remaining x satisfying a<x<=y is at most 1+log_2(y/a)=2+3log_2(y/z); this inequality also holds if a<1. Their contribution is at most 2W/y times that number. The combined contribution for this y is at most (W/y)(8+6log_2(y/z)). Write y=y0 2^k where z<y0<=2z and k>=0. Then W/y<=z² 2^(-k) and log_2(y/z)<=1+k. Summing yields <= z² sum_{k>=0}(14+6k)2^(-k)=40 z². Total <=(152/3)z²<51 z², proving (1). No logarithmic dyadic loss.

## 3. Proof of (2): increased savings for large sinks

Split into four disjoint cases q>=s or q<s, r>=t or r<t. If both q>=s and r>=t, dyadically partition starting at s and t instead of sqrt(P): Q=sx,R=ty. The same argument, now counting via either fixed (q,v) or fixed (r,v), gives each dyad <=min(4xy,2 W'/max(x,y)) with W'=N/(st). If W'<1 this case cannot occur (qr<N), and W'=1 also gives no pairs. Otherwise sum over x<=y and x>=y (the diagonal may be counted twice, harmless) as in §2; total <102(W')^(2/3).

If q<s, the progression q≡N mod s contains at most ONE positive q<s. Holding it fixed, for r>=t use dyads [ty,2ty) with y a power of 2. There are at most 2y possibilities for r, and at most N/(qty) possibilities for v, each determining r uniquely. Set W''=N/(qt); if W''<1 the case is empty. For y<=sqrt(W''), the sum of 2y is <=4sqrt(W''); for y>sqrt(W''), the sum of W''/y is <=2sqrt(W''). Since q>sqrt(P), this gives <=6sqrt(N/(sqrt(P)t)). The symmetric q>=s,r<t case contributes <=6sqrt(N/(sqrt(P)s)). If both small there is at most one candidate q and one candidate r, hence by pair ownership at most one i. This proves (2).

## 4. Adaptive cross-root concentration consequence

For any U subset of the high prime labels, count roots i which have q<r in G(i) with G(q) intersect U and G(r) intersect U. They contribute to at least one F(s,t) with (s,t) in U². Therefore

    # roots absorbed through both branches into U <= 51 |U|² (N/P)^(2/3).    (3)

This is strictly stronger than just bounding predecessor pairs in APs: the cofactor interval couples them through the true owner row. For K=log_P(N) in [5/3,42/25], the exponent of N/P term is at most 34/75. If at least c m roots (fixed c>0) are absorbed through both branches, (3) forces |U|>=sqrt(c m/51) P^(-17/75)=P^(41/150-o(1)). Every U of size <=P^(41/150-delta), any fixed delta>0, is therefore incapable of absorbing both branches of a positive proportion of roots, uniformly at every height, however chosen.

For U consisting of s>=P^theta, .5<=theta<=1, (2) gives at most

    115 |U|² P^alpha(theta), 
    alpha(theta)=max(2(42/25-2theta)/3, (42/25-theta-1/2)/2, 0).

At theta=.8, alpha=.19; a positive proportion requires U of size P^(.405-o(1)). This does not assume U fixed in advance or independent of the graph. It is a genuine cross-root bound, unlike the previous depth-two within-row disjointness. It does not exclude larger sublinear cores, or a core carrying only one branch per many roots. No lower bound on the number of absorbed roots under BadFamily is supplied.

## 5. All-high directed triangles are uniformly sparse without an .80 cutoff

As a separate depth-three partial cut, let C3 count ordered cycles i->q->r->i with all three labels high and distinct. Split into cycles with min label <=sqrt(N) and those with all labels >sqrt(N). For the first class, start at such a small vertex: at most 3²=9 choices of the next two vertices; multiply by three rotations to count all ordered cycles. Thus <=27 pi(sqrt(N)) (including prime 2 harmlessly).

For the second class put i+a q=N, q+b r=N, r+c i=N. Substitution yields (1+abc)i=N(1-a+ab), and analogous equalities for q,r. Distinct prime labels i,q are coprime, so N divides 1+abc. Also abc iqr=(N-i)(N-q)(N-r)<N³ and iqr>N^(3/2), hence abc<N^(3/2). There are at most 1+sqrt(N) integers d=abc in the latter range with d≡−1 mod N. For a fixed positive coefficient triple (a,b,c), the system has nonzero determinant 1+abc, so at most one ordered label triple. The count for a fixed d is at most tau_3(d)<=tau(d)^2 by prime-power factorization: binom(e+2,2)<=(e+1)^2 for each prime exponent e. In the elementary effective divisor bound use C_e=prod_{p<2^(1/e)} (1-p^(-e))^(-2), as in the prior all-terminal sibling note. Since d<P³, tau_3(d)<=C_(zeta/6)^2 P^zeta for any fixed zeta>0. Consequently

    C3 <= 27 pi(sqrt(N)) + (1+sqrt(N)) C_(zeta/6)^2 P^zeta.

Uniform O_zeta(P^(21/25+zeta)) in the sector, no lower cutoff .80 on cycle labels. Taking zeta<.16 gives o(m) root labels in genuine directed triangles. Root return after exactly three steps is thus sparse (non-high roots <=sqrt(P) can be discarded; shorter repeats at root already controlled by previous depth-two note). This does NOT bound a root's probability of reaching a reciprocal pair at its child; a sparse cycle set can have many inbound arcs. Nor does it bound merges of two branches late in depth three.

## 6. Verification and first unsupported estimate

Companion check script (exact integer powers) over 160 even heights with P=101,503,1009,2003,5003,10007,20011,50021 in the prescribed Wall II band: 197680 roots, 44274 genuine sibling pairs, 20710 ordered second-generation sink-pair occurrences; all interval key injections (both directions), per-cell weighted maximum bounds and total (1) checked. The maximum observed repeated sink pair has multiplicity 3, at (P,N,s,t)=(50021,74998312,3253,313); finite data cannot infer a uniform O(1) bound. Also 36 ordered directed triangles with exact coefficient congruence. No finite count used as infinite proof. Lean toolchain unavailable locally; prior verified interval uniqueness is only the finite nucleus, not the complete new estimate. 

**First unsupported estimate / next action:** show that global near-saturation under BadFamily forces second-generation sink concentration into a core below the exponents above, or derive a much stronger angular/weighted cross-root dispersion inequality that prevents concentration even into larger sublinear cores. In particular the bound on high triangle returns does not by itself prove full depth-three rooted label injectivity. No pointwise closure of M2/M3, no Lemma Ω implication or Goldbach solution. No paid calls, reruns, workflow changes, or main edits.
