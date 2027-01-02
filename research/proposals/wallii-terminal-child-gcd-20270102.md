# Mur II — all-terminal sibling gcd cut, sparse diamonds and depth-two label injectivity

- **Author/lane:** ChatGPT arithmetic specialist; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, 05 cycle.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source 7adcb2a8e52bcdaf23af43b725db8ba55c81870c.
- **Task:** issue #1, actual high-product M2/M3 incidence and second-generation constraints.
- **Status:** unconditional uniform finite/paper arithmetic estimates, effective bounds with elementary divisor constant. No saturation contradiction and no proof of pointwise M2/M3 closure. Numerical diagnostics only; Lean analytic/counting proof not yet checked.
- **Dependencies:** previous wallii-second-generation-gcd-20270102.md §§1–2 supplied the odd CRT count and directed two-cycle count; this extends its relative gcd theorem through the terminal r≈P band and gives a sharper absolute-cut theorem for every pair row. Elementary divisor bound, triangle inequality, unique factorization; Tao, *254A Notes 1*, §3 Lemma 30 and proof, primary https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ reopened. The constant in that proof is made explicit below. PNT only for interpreting o(pi(P)) in the corollaries. No earlier generic wedge scarcity argument or unsigned generic graph rarity claim reused.

## 1. The actual incidence set and a new terminal count

P prime, N even, P<N<P², I odd prime labels <=P. Write G(i)={q prime: sqrt(P)<q<=P, q|N-i}. At most three children per label because N<P². Let E be the set of unordered high-factor pairs q<r in G(i), with the owner i recorded. Each pair has at most one owner (qr>P and two labels differ by <P). For each (q,r) in E put v=(N-i)/(qr) a positive integer. Exact inequalities:

    N-P <= qrv <= N-3,
    (N-P)/P <= qv <= N/r.

The **new terminal injection** is this: for fixed integers q,v with qv<=N/R, a divisor g>D of N-q and a pair r>R with g|N-r, all possible r lie in a single progression N mod g intersected with

    [(N-P)/(qv),(N-3)/(qv)] intersected with (R,P].

The interval has length <=P/(qv), so at most 1+P/(qv D) possibilities. If D>=P²/(N-P), there is at most ONE because g>D>=P/(qv). In either case the recovered r specifies i=N-qrv uniquely. This counts actual pairs and their owner labels, without any prime distribution hypothesis. The same proof works for adaptive thresholds provided every admitted g exceeds the full interval length.

Let T=max_{q in I} tau(N-q). For real 1<=D and sqrt(P)<=R<=P, the number E_D of actual pairs with gcd(N-q,N-r)>D satisfies

    E_D <= R²/(4 floor D) + R(1+log R)/2
         + T[(N/R)(1+log(N/R)) +(P/D)(1+log(N/R))²].      (A)

When D>=P²/(N-P) the last P/D term may be DELETED. If counting only pairs sharing a prime s>D, use T'=floor(log N/log D) for D>1 instead of T (or number of such primes in N-q); for D>=sqrt(P), use T'=3. Proof of small-r term: for q<r<=R the gcd d is odd, divides r-q, and d<=R/2; for each d>D at most (1+R/(2d)) choices of q among odd integers N mod d and at most R/(2d) other such r. Sum over all integers d>D and use integral tail and harmonic bounds. The large-r term follows from the new injection, sum_{qv<=X}1 <=X(1+log X), and sum_{qv<=X}1/(qv)<=(1+log X)^2. All constants explicit, real thresholds allowed.

For any zeta>0 one elementary effective constant is

    T <= C_(zeta/2) P^zeta,
    C_e = product over primes p<2^(1/e) of (1-p^(-e))^(-2).

Indeed e_p+1<=2^e_p<=p^(e e_p) at larger primes; at smaller p, (e_p+1)p^(-e e_p)<=sum_{j>=0}(j+1)p^(-e j)=(1-p^-e)^(-2). Multiply. No exceptional modulus, no reliance on an ineffective zero-free region.

## 2. Absolute gcd cut and all sibling diamonds

Fix Wall II band K=log_P N in [5/3,42/25]. For P sufficiently large N-P>=P^(3/2). Use D=P^theta, R=P^((K+theta)/3), with theta=.4 or .37. Then D>=P²/(N-P) eventually (e.g. enough P>=2^(1/(theta-1/3)), since N>=P^5/3>=2P for P large). R is between sqrt(P) and P. Dropping the last term of (A), the exponents of R²/D and N/R coincide:

    2(K+theta)/3-theta = (2K-theta)/3.

For theta<=K/2 this exponent also dominates R. Thus for every fixed zeta>0,

    # {actual pair occurrences with gcd(N-q,N-r)>P^.4}
        <<_zeta P^(74/75+zeta) (1+log P);
    # {actual pair occurrences with gcd(N-q,N-r)>P^.37}
        <<_zeta P^(299/300+zeta) (1+log P).                (B)

The latter uses zeta<1/300 for o(pi(P)); the former has a larger .01333 power margin before zeta. These are pointwise in N, not exceptional heights. For all but o(m) paired rows, m=pi(P)-1, every paired child gcd <=P^.37 (or .4). In particular lcm(N-q,N-r)>=(N-P)^2/P^theta. For triple rows the previous relative cut remains stronger numerically.

Most useful is common high-prime children. Put theta=1/2, T'=3, R=P^((K+1/2)/3). Then D=sqrt(P)>=P²/(N-P). Equation (A) yields explicitly

    # {actual sibling pairs sharing a prime >sqrt(P)}
       <= 4 P^(143/150) (1+log P)                         (C)

for sufficiently large P (in fact P>=64 suffices for all stated size comparisons if N is in band): floor D>=D/2; R<=P^(.726667)<P^(143/150); N/R<=P^(143/150). Thus all but o(m) rows have pairwise disjoint G(q) for q in G(i), including ALL double rows including the terminal band, not just triples or low pairs. Analogous non-high threshold theta>2K-3 gives for a shared prime >P^theta an O_theta(P^((2K-theta)/3)log P) estimate whenever D>=P²/(N-P); the more general (A) also covers smaller theta. No claims for a generic graph.

## 3. Remove terminal exclusion from the relative cut

For every fixed 0<eta<1 and P^eta>=8, let E_eta count actual pairs with

    gcd(N-q,N-r)> qr/P^(1-eta).

Split at r=sqrt(N). For r<=sqrt(N) use dyads [Q,2Q),[R,2R), Q<=R, Q,R>=sqrt(P)/2, R<=sqrt(N). Then D=QR/P^(1-eta)>=2. The parent's odd-CRT calculation with A=min(2Q,P), B=min(2R,P) gives <=2P^(1-eta)+sqrt(N)(1+log P) per dyad pair. For r>sqrt(N), qv<sqrt(N); every admissible g exceeds (N-P)/(vP^(1-eta)), which exceeds the interval length P/(qv) because q>sqrt(P) and N-P>=P^(3/2). Thus the NEW injection has at most one r per (q,v,g). This resolves the prior max(q,r)<=P^(1-delta) restriction without any terminal prime distribution theorem. With L=1+floor(log_2 P),

    E_eta <= L²[2P^(1-eta)+sqrt(N)(1+log P)]
               + T sqrt(N)(1+log sqrt(N)).                (D)

So E_eta=O_{eta,zeta}((P^(1-eta)+P^(K/2+zeta))(1+log P)^3), uniformly in N. Choose zeta<1-.84=.16 for o(m) at every fixed eta>0. For every good pair, simultaneously with (B) outside their union of exceptions:

    gcd(N-q,N-r) <= min(P^.37, qr/P^(1-eta)),
    lcm(N-q,N-r) >= (N-P)^2 max(P^(-.37), P^(1-eta)/(qr)).

In particular the former terminal cutoff is unnecessary even for the stronger product-dependent bound. For a row let d_i=|G(i)|, S_i=sum_{q in G(i)}log_P q, and B_i=sum_{q<r in G(i)}log_P gcd(N-q,N-r). Since every exception has log_P gcd<=1, and ordinary RHS log_P(qr)-1>=0, summing (D) yields the exact budget

    sum_i B_i <= sum_i [(d_i-1)S_i - binom(d_i,2)]
                     + 3 eta m + E_eta.                   (E)

(This includes d_i=0, where S_i=0.) Since eta can be taken arbitrarily small after P→∞, this is a uniform asymptotic joint second-generation gcd budget across all actual rows, with no double/triple terminal deletion.

The absolute cut also yields for double rows a stronger uniform-by-row lower LCM bound (N-P)^2 P^(-.37) than the older relative lower when qr>P^(1.37-eta). For triples, same earlier argument yields (N-P)^3/N² P^(3-3eta). These estimates alone are compatible with BadFamily, which bounds the permitted primes, not the lcm across distinct complements.

## 4. Transitive sibling folds are sparse; depth-two rooted label trees

For any actual pair q<r, suppose q→r or r→q in G. If the source <=sqrt(N), the total number of directed high arcs from such source labels is <=3 pi(sqrt(N)), since each pair has unique owner. Since qr<=N, the source of q→r is always <=sqrt(N). If r→q and r>sqrt(N), then qv<sqrt(N) and r≡N mod q. The interval for r has length <=P/(qv)<q because q²>P; for fixed q,v at most one r. Thus

    # {actual sibling pairs with an arc between them}
       <= 3 pi(sqrt(N)) + sqrt(N)(1+log sqrt(N)).           (F)

No generic triangular sparsity hypothesis. In (F) pi counts all primes (harmless). This excludes a transitive closure among siblings even when one is terminal.

Now for each label i build the rooted high-factor tree to depth 2, i, its children q in G(i), and all their children s in G(q), retaining the labels with multiplicity. If a label repeats, then at least one of:
(a) root i<=sqrt(P), excluded only to count reciprocal arcs via high products;
(b) root i in G(i); i|N so at most 3 such high roots;
(c) reciprocal arc i→q→i, both high;
(d) arc between siblings (F);
(e) common grandchild of distinct siblings (C).
A child self-loop q→q implies q|N and q|N-i, hence q=i and was already case (b). Within a child set no repetitions by definition. Cases (d),(e) count at most their number of distinct owner rows. For (c), parent 7adcb2a8 directed 2-cycle result gives product of cofactor labels a b≡1 (mod N), 2<=ab<N²/(iq)<N²/P, and unique solution (i,q) to pair of linear equations for fixed (a,b). At most (1+N/P) possibilities for ab and tau(ab)<=C_(zeta/4) P^zeta as ab<P^4. Thus O_zeta(P^(K-1+zeta)) reciprocals for high root/child. With e.g. zeta=.1, all errors (a)–(d) are smaller than (C).

Therefore in this band, outside O(P^(143/150)(1+log P)) individual roots (uniformly for each N), the depth-two high-prime label expansion is genuinely injective. For each good root the child and grandchild sets are pairwise disjoint, and the exact size of its two-step neighborhood is d_i+sum_{q in G(i)}d_q. The prime log mass of the distinct second-generation labels equals sum_{q in G(i)}S_q. This new pointwise statement is materially stronger than the earlier triple-only child disjointness and does not assert that generic graph wedges or actual local double-wedges are scarce. No claim about deeper levels, high-factor existence of the children themselves, or edges between final leaves.

## 5. Numerical tests and next lock

Companion goldbach_arith05_check.py runs exact integer tests across 160 even heights for P=101,503,1009,2003,5003,10007,20011,50021 with 197680 actual prime rows and 44308 actual high pairs. Verified unique ownership, interval/cofactor identities, exact relative threshold eta=1/10 and absolute theta=.4, terminal injection for 15 relative and 320 absolute failures, 36 terminal diamond pairs and 58 terminal fold pairs; 194243 roots meet sufficient conditions for label injectivity; all 339 repeated-label roots accounted for by the listed exceptions. Finite checks deliberately find genuine diamonds/folds, so a claim of no exceptions at small P is false. Witness terminal diamond: P=101,N=2226,i=43,q=37,r=59, shared prime 11. Nontrivial terminal fold: P=503,N=34184,i=113,q=41,r=277,v=3, q≠r≠i. These are diagnostic checks, not proofs of infinite cardinality estimates. Lean toolchain unavailable locally, no formalization claims of these estimates.

**First unsupported step:** derive lower second-generation joint high mass/branching (or mandatory directed defect recurrence) on the actual size-biased distribution of children under global BadFamily near saturation. The new good roots are locally injective trees but can conceivably feed into common small cores across different roots; pairwise disjoint child sets within a row do not imply disjoint across rows. Thus direct tree size on bounded depth is not a contradiction. Prior local wedge scarcity remains refuted; neither Goldbach nor Lemma Ω nor M2/M3 uniform moment bound is closed. No paid calls, no workflow rerun/change, no main edit.
