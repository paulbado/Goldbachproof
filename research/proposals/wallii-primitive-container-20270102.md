# Mur II — audit of sprint structure, multiplicity-weighted triple concentration, and primitive-container obstruction

- **Author/lane:** ChatGPT arithmetic/structure audit, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, cycle 07.
- **Base main:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research:** PR #121 cfda0e28563f2bf92165bd82a05bf73a50c7c75f.
- **Sprint input:** run 53262820179 artifact 18451333581, current structure.md and referee.md (both explicitly UNVERIFIED), no new paid call.
- **Task:** issue #1, genuine cap-26 primitive star compatibility and pointwise cross-column concentration.
- **Status:** new unconditional *paper* arithmetic inequalities; exact randomized relaxed-model counter-obstruction; finite diagnostics only; not formally verified in Lean and not a pointwise mass debit.
- **Dependencies:** elementary CRT, gcd, integer parity and factor spacing; sprint structure Theorem 1 re-derived below; Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), pp.64–94, p.69 Cor.1 (3.5),(3.6), Cor.3 (3.8),(3.9), https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf (opened primary proof locus); elementary subset counting and exponential moment (proof below). No BV, EH, Hughes, zero-free region, or imported analytic mass estimate.

## 1. Audit and exact conventions

P is prime and N is even, P^(5/3)<=N<=P^1.68. I is the odd prime labels <=P, m=|I|, L=log P. The support is

    P^.501<=q<=P^.647, P^.648<=r<=P^.913,
    P^1.295<=qr<=P^1.414, q,r prime,
    qr | N-ell for some ell in I.

Each pair has unique ell since qr>P. Two different supported pairs cannot share a row: their union has at least 3 primes and product >=P^(1.295+.501)>P^1.68. Let S_r be the genuine q-neighborhood; write v_q=(N-ell)/qr, A_q=q v_q. Then

    W=P^.385, rho=(1-P^(-2/3))^(-1),
    V_r=min(W,P^1.179/r), D_r=2P^(-2/3) W V_r, d_r=P/r.

All v_q positive odd, <=V_r; A_q in [(N-P)/r,(N-3)/r]. Actual v_q are distinct for each r: if two agree at v, the row separation is >=rv >=(N-P)/P^.647>P for sufficiently large P. Each A_q distinct too, by unique high key/owner, and odd; hence n_r<=1+(P-3)/(2r). Similarly each q has at most 1+(P-3)/(2q) supported columns, since those columns use distinct rows in the odd progression N mod q.

For any nonempty S of actual neighbors, consider the admissible set A(S) of positive integer coordinates z_q<=W with max(qz_q)/min(qz_q)<=rho. It is height-free. Every actual cofactor vector on S lies in A(S). Choose anchor q0 with maximal actual v0 on S. For any z in A(S), |v0 z_q-z0 v_q|<=D_r since ratios of cross-products lie within [rho^(-2),rho²] and 1-rho^(-2)<=2P^(-2/3). If vectors nonproportional, h=gcd(v0,z0)<=D_r. For each determinant b multiple h with |b|<=D_r, the equation v0 y-z0 x=b pins x to one residue mod v0/h. In [1,v0] it has at most h values; total at most h+2D_r<=3D_r. Distinct actual v imply |S|<=3D_r. Thus every S larger than 3D_r has exactly one primitive cofactor direction, valid also against height-free alternative vectors. For actual v=g e the vector e is primitive; all alternatives proportional to e have integral multiplier. This re-derives the sprint theorem rather than endorsing output.

Verified sprint exponents: D_r/d_r<=2P^(-77/750), the unweighted B5 direction-ambiguity exponent -77/3000, B3 for r<=P^.66 exponent -53/600. The referee sharpening is correct: for two different columns realizing a common primitive e, their odd multipliers rg,r'h differ by >=2 (distinct since r'>W and g<=W). Hence q e_q<=(P-3)/2, rg>=2(N-P)/(P-3), and the common-neighbor cap is

    |S_r∩S_r'| <= max(3min(D_r,D_r'), 1+(P-3)^2/[4(N-P)]).

This sharpens the leading constant .5 to .25. The clone edit lower bound is valid for the specified surrogate, not every field. The referee's noncloned randomized model does evade numerical overlap tests, but below we quantify its much stronger failure of actual cofactor compatibility.

## 2. New: all-column weighted triple concentration, uniform at each height

For r<=P^.66 define the *multiplicity-weighted* ordered triple count

    T(r)=sum_{r'!=r} (|S_r∩S_r'|)_3,

where (n)_3=n(n-1)(n-2) for n>=3, otherwise 0. This counts each repeated triple once per alternative column, unlike the sprint U_3(r), which counts a triple only once even if many alternatives exist.

**Theorem.** For sufficiently large P (P>=2^150 suffices for the elementary size comparisons), uniformly at every even height in the prescribed sector and all r<=P^.66,

    T(r) <= 108 d_r³ P^(-13/120) + 2 d_r³ P^(-1/75)
         <= 110 d_r³ P^(-1/75).                             (A)

No prime distribution or height averaging enters. In populated stars n_r>=d_r/L^B (fixed B), the average number of *other columns* per ordered genuine triple is O_B(L^(3B) P^(-1/75))=o(1). This is stronger than mere uniqueness outside a small exceptional set since it controls multiplicity as well.

**Nonproportional part.** In a triple repeated in r', select an anchor of maximal actual v_q (<=3 coordinate positions, <=n_r choices), where the two actual vectors on that triple are nonproportional. For each fixed anchor q0, available r' are supported neighbors of q0. As q0 r>=P^1.295, their number is at most P/q0<=Pr/P^1.295 (the odd progression bound and q0<=P^.647 justify dropping the +1). Once r' is fixed, so is z0; the determinant proof in §1 allows at most 3D_r distinct actual v entries on the other two coordinates. Distinct actual v means at most (3D_r)^2 ordered choices. With n_r<=d_r and D_r<=2P^(31/300),

    T_nonprop(r) <= 3d_r (Pr/P^1.295)(3D_r)^2
                 <= 108 P^(.705+2*31/300)
                 = 108 P^(547/600)
                 <= 108 d_r³ P^(-13/120).

Here d_r³>=P^1.02 and 1.02-547/600=13/120. No counting of arbitrary alternative z vectors or assumption of primitive uniqueness was needed.

**Proportional part.** For any actual ordered triple write its gcd g=gcd(v_1,v_2,v_3), inner positive odd integers a_i=q_i v_i/g, outer multiplier M=rg. If another column realizes proportional cofactors, its multiplier M'=r'h is odd and distinct. Indeed equality would force r'|g<=W<r'. This distinctness extends to *every* such alternative column, so their count is at most the number of other odd integers in the interval

    [(N-P)/a_max,(N-3)/a_max],

because all placements lie in this interval (using a_max only). With G=(N-P)/(rP) and a_max >=(N-P)/(rg), their count is <=(P-3)/(2a_max)<=g/(2G), and existence of at least one alternative forces g>=2G. For any exact triple gcd g, all A_i are distinct odd multiples of g in an interval of length <d_r, forcing d_r>4g. The number of eligible integers is <=1+d_r/(2g)<=d_r/g, hence at most (d_r/g)^3 ordered triples with this gcd. Summing the multiplicity bound and overcounting by all integers g,

    T_prop(r) <= (d_r³/(2G)) sum_{g>=ceil(2G)} 1/g²
              <= d_r³/(2G²)       (G>=1)
              <= 2d_r³ P^(-1/75),

using integral tail 1/(ceil(2G)-1)<=1/G and G>=(1/2)P^(1/150)>=1. This proves (A). Crucially all alternative columns are counted, even if a triple has other nonproportional alternatives as well; the split classifies each (triple,r') individually.

### Biclique sharpening

For k>=2 distinct columns r_j all containing S with |S|>=2 and |S|>3min_j D_rj, compare all their vectors with the minimum-D column. They all realize the same primitive e and have distinct positive odd multipliers M_j=r_j g_j (distinctness as above). Thus max M_j-min M_j>=2(k-1). All products M_j a_i (a_i=q_i e_i) lie in [N-P,N-3], giving a_i<=(P-3)/(2(k-1)). Each M_j>=(2(k-1)(N-P))/(P-3), and distinct positions in any column are spaced by >=2 M_j. Consequently

    (k-1)(|S|-1) <= (P-3)^2/[4(N-P)].                    (B)

In particular for any prescribed k columns, their common q-neighborhood is bounded by the max of 3min D and 1+(P-3)^2/[4(k-1)(N-P)]. This is a deterministic multi-column compatibility cut on actual prime keys. It does not imply a global edge-mass bound via Kővári–Sós–Turán: the required forbidden dimensions grow as powers, and sparse balanced graphs already pass weaker overlap conditions.

## 3. New height-free primitive-container/entropy bound

This addresses explicitly the referee's noncloned control, not another numerical codegree cap.

Fix a full dyadic q interval Q<q<=2Q inside the lower-corner rectangle .641<=log_P q<=.645, so all q>W. Let `U_Q` be its prime keys, M_Q=|U_Q|. For every integer anchor a in [1,floor(2QW)] define

    C_a={q in U_Q : there exists integer 1<=z<=W with a<=qz<=rho a}.

Every nonempty admissible neighborhood in this dyad is contained in one C_a by anchoring at its minimum product qz. Unlike actual-height incidence counts the containers do not depend on N, r, primitive multiplier or prime positions. For distinct q,q' in U_Q, products qz and q'z' cannot agree: q divides q'z' would force q|z' with 0<z'<=W<q. Choosing one z per q thus gives an injection into the integer interval [a,rho a]. Therefore

    #containers <=2QW,
    |C_a|<=floor((rho-1)a)+1 <=4QW P^(-2/3)+1.

Rosser–Schoenfeld Cor.3 (3.8), p.69 gives M_Q>=3Q/(5log Q) for Q>=20.5. Since Q>=P^.641 and W=P^.385, for sufficiently large P,

    |C_a|/M_Q <= 9 L P^(-169/600),                         (C)

where .385-2/3=-169/600. The factor +1 above is <=Q P^(-169/600) eventually. In particular the fraction of d-element neighborhoods that are admissible among all d-subsets of U_Q is <=

    2QW * (9 L P^(-169/600))^d                             (D)

(by union over C_a and binomial ratio <=(|C_a|/M_Q)^d). This is a strong sparsity/entropy bound on identified prime keys; it does not use whether the admissible cofactor direction is unique. Imposing uniqueness, multipliers, primality and shared N only removes more possibilities.

### Uniform edit obstruction on the balanced noncloned surrogate

Use the sprint rectangle .641<=u<=.645, .655<=t<=.659, with density c=.875/(.146*.119). Both product endpoints 1.296,1.304 lie within support. Full dyads Q,R contained in this rectangle lose O(1/L) of area. Prescribe in each cell e(Q,R)=nearest integer to c m (log 2)^2/L². Thus the total relaxed edge count is

    E_rect=(.000014/.017374+o(1))m >(.000805+o(1))m.

For each R dyad, divide e(Q,R) into almost equal integral loads d for its r primes (difference <=1), independently for each Q. Each column then draws a uniformly random d-subset of U_Q, independently across (Q,r). These are simple graphs of the prescribed cell counts and balanced column loads. Cor.1 and Cor.3 of Rosser–Schoenfeld give d<=C P^.345, with absolute C, since R>=P^.655 and m<=1.25506P/L. All loads fit into U_Q as M_Q>=.6P^.641/L.

Consider j=ceil(P^.08). For a fixed C_a, the chance that a random column sub-neighborhood meets it in >=j keys is at most

    binom(|C_a|,j)(d/M_Q)^j <= (e |C_a| d/(j M_Q))^j
                           <= (C' L P^(-1/60))^j,

where .345-169/600-.08=-1/60. Proof: for any specified j distinct keys, chance all lie in a uniform d-subset is (d)_j/(M_Q)_j <=(d/M_Q)^j; sum over all j-subsets. With <=P^.659 columns, O(L) q dyads, <=2P^1.03 containers per dyad, the union failure probability tends to zero (eventually C'L P^(-1/60)<=P^(-1/120)). Thus simultaneously for EVERY column and every dyad, and ALL possible admissible cofactor vectors independently of N, fewer than j selected keys can survive in a compatible sub-neighborhood.

Any genuine field at any allowed common height must have its retained edges in such sub-neighborhoods by (C), so the number of original edges which it can retain is

    O(P^.659 L P^.08)=O(P^.739 L)=o(m).

Therefore this noncloned surrogate, unlike the .5 E_rect clone obstruction, requires at least

    E_rect-o(m) >(.000805-o(1))m                          (E)

edge deletions in any repair to a genuine common-height field. The same conclusion holds even allowing a separate height for each column.

For completeness this same surrogate can satisfy the numerical overlap tests and small-prime marginal balance:

* For any fixed prime key q in a full (Q,R) cell, the row load is a sum of independent Bernoullis, mean mu=e(Q,R)/M_Q >>P^.355/L² (using Cor.3 upper bound M_Q<=1.4Q/log Q and m>=P/(2L)). For 0<eps<=1 the elementary exponential-moment estimate is Pr(|Y-mu|>eps mu)<=2exp(-eps² mu/3): use E exp(tY)<=exp(mu(exp(t)-1)), optimize at t=log(1±eps), and the scalar inequalities (1+eps)log(1+eps)-eps>=eps²/3 and eps+(1-eps)log(1-eps)>=eps²/2, obtained by integrating log(1±x) (the endpoint eps=1 by limit). Taking eps=P^(-.01) and union over <=P^.645 primes and O(L²) cells gives simultaneous relative o(1) row-balance.
* For distinct columns condition on one with <=C L P^.345 total neighbors. Each fixed j' distinct subset belongs to the second with probability <=(C L P^(-.296))^j' (across dyads use independence, within dyads the exact subset ratio above). With j'=ceil(P^.06), the probability of overlap >=j' is <=(C L² P^(-.011))^j', since .345-.296-.06=-.011. Union over <=P^1.318 pairs tends to zero. This ensures all codegrees <j' and the full repeated-triple multiplicity per column O(P^(.659+3*.06))=O(P^.839), below even the stronger new bound (A), whose RHS exponent at worst r=P^.659 is 3*.341-1/75=1.00966... .
* All three bad-event probabilities vanish; hence there exists a simultaneous degree-balanced, low-codegree, low-repeated-triple *noncloned* field violating primitive compatibility by (E). No assertion of probabilistic independence in the actual arithmetic graph is made.

This is a new obstruction to arbitrary degree-balanced models even after the numerical overlap repairs suggested by the referee. It does not supply a global density debit: the family of sparse containers still has ample capacity to select specially correlated stars simultaneously, and the random field is not guaranteed to satisfy every other condition of the original cap-26 donor.

## 4. Numerical tests / proof status

Companion script tests the actual cap-26 support with exact powers on 96 even heights at eight prime P from 503 to 100003. It verifies distinct owners, cofactor uniqueness, spacing, common-star determinant and proportional coincidence bounds on 8629 edges, 8106 nonempty stars and 7087 overlapping-column pairs. There were no shared triples in this finite sample, so it is NOT a numerical test of the asymptotic weighted triple tail. Exact container checks with rational rho on five cubical P test 108287 anchors and 17119 sampled compatible subsets; 1000 synthetic odd product rectangles test the scalar spacing identity. All passed. The script deliberately distinguishes actual prime graphs from synthetic arithmetic nuclei.

No local lean/lake executable; no formal proof claim. The preceding CI-certified M23RoughCollision.terminal_interval_unique and M23PathPacking are reusable for interval/collision parts; the determinant count, weighted sum and container entropy are not yet formalized.

**First unsupported estimate / next step:** convert the entropy obstruction into an upper bound for the simultaneous actual mass of *special compatible*, highly correlated stars at a common N. It is not enough to count an unconstrained random field or rule out one surrogate, and the weighted multiplicity upper bound alone supplies no mandatory lower concentration under BadFamily. Need positive-density lower deficit forcing forbidden multi-column common neighborhoods or a genuine bilinear arithmetic packing bound for the special interval-product containers. No cost ledger change, no closure of Wall II, M2/M3, Lemma Omega or Goldbach.
