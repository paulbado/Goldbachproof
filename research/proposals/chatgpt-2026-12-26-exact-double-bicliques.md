# Mur II: exact-double bicliques with rank-one cofactors and large simultaneous multiplicity

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / joint deficits, conditional single-height incidence bound, critical and complementary bands
- **Status:** proposed quantitative theorem **conditional on the previously proposed AP2/AP3 upper bounds** identified below, with a direct combinatorial transfer and a separate unconditional witness-rich mean control. No extension of the triple estimate below sqrt(P), no deterministic exclusion.
- **Assumptions:** PNT, Mertens, divisor bounds, [Akbary–Hambrook, Cor. 1.4 (1.3)](https://arxiv.org/pdf/1309.2730#page=3) and Montgomery–Vaughan Brun–Titchmarsh. For the arithmetic lower bound at arbitrary heights, grant the precise (1) and weighted penalty bound in [#90](https://github.com/paulbado/Goldbachproof/blob/a7dd6d9eac22286e477173ed1f98268413be419d/research/proposals/chatgpt-2026-12-23-wide-pair.md) and (2) in [#89](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md); at K tending to 5/3 one may instead grant [#75 (1)](https://github.com/paulbado/Goldbachproof/blob/e07b7dd149c037385aa99dbb774ceed12b1b4c73/research/proposals/chatgpt-2026-12-23-full-pair.md) without the semiprime penalty. These are analytic research inputs, not assumed classical theorems. Claude's audit in [#94](https://github.com/paulbado/Goldbachproof/pull/94) checks #89 and #90 as far as stated there, explicitly not re-deriving every hybrid step.
- **Dependencies:** [#109](https://github.com/paulbado/Goldbachproof/blob/cf4764695b7eb8cdb7f578d846e64f690195fa25/research/proposals/chatgpt-2026-12-26-simultaneous-grid-packing.md) for small-factor allocation and the monotone robust-edge method (revised constants and simplified conflict proof below). Compare [#96](https://github.com/paulbado/Goldbachproof/pull/96) for a different decorated-cycle statistic and [#107](https://github.com/paulbado/Goldbachproof/pull/107) for rectangle energies without exact-double restriction. No use of the new analytic extension in #106 or any API conjecture.

## Statement

Let P grow through primes, L=log P, N even, K=log N/L. A label l is an odd prime <=P, deficient when no prime power on the row N-l is private in the original full family. Let V be the number of labels whose row has a prime factor >P. An exact double is a row with precisely two distinct prime factors >sqrt(P), each of exponent one, both <=P; the remaining cofactor is sqrt(P)-smooth. For each parameter row below take an exponent h0 for initial axis capacity, h=h0+.0001 for final capacity, a for an internal common-neighbor threshold, k=floor(alpha L/log L), m0=floor(P^beta) and G=floor(P^g).

| upper K (lower is 5/3) | h0 | alpha | beta | g | a | c0 |
|---:|---:|---:|---:|---:|---:|---:|
| 1.667 | .980 | .025 | .110 | .0198 | .0330 | .015 |
| 1.667 | .985 | .030 | .110 | .0148 | .0396 | .043 |
| 1.667 | .990 | .040 | .100 | .0098 | .0528 | .070 |
| 1.69 | .995 | .040 | .095 | .0048 | .0528 | .053 |
| 12/7 | .999 | .040 | .085 | .0008 | .0528 | .015 |

Write A for the number of anchors (distinct deficient labels) with the following property, using the parameters in one row. There are at least floor(L^.69/4) different unordered factorizations of the anchor into two sides, equivalently different attachments of its cofactor pieces to its two distinguished primes >sqrt(P). Through EACH allocation there are G grids, simultaneously:

    N-l_ij = x_i y_j = q_i r_j a_i b_j,
    size k by m0,   x_i,y_j<=P^h.

Each x_i=q_i a_i and y_j=r_j b_j has precisely one prime >sqrt(P), to the first power. The q_i,r_j are all distinct, including across the two sides. All rows are deficient exact doubles, and all labels are distinct except for the common anchor shared between grids. Moreover the projected bipartite prime graphs (edges q_i r_j without their cofactors) have **no common vertices outside the two anchor primes** across the entire family. For each grid its cofactor matrix satisfies the exact identities

    m_ij m_i'j' = m_ij' m_i'j,    m_ij = a_i b_j.                   (R)

The anchor edge is the only repeated projected edge; in particular each pair of primes identifies at most one label, since their product exceeds P. Different allocations of its cofactor preserve the two anchor primes and their product. These are simultaneous rank-one cofactor bicliques, not just cycles of distinct primes or arbitrary-factor grids.

Under the AP2 and AP3 inputs above, uniformly for the full indicated band,

    (V+A)L/P > c0                                               (1)

for sufficiently large P. No exceptional set of N is allowed. The transfer from a specified eligible label set to these grids, and the witness-rich mean control in §4, do not assume those AP2/AP3 inputs.

In particular near five thirds with V=0, more than .043 P/L anchors have floor(L^.69/4) distinct allocations with P^.0148 grids per allocation (integer floors understood), and second dimension P^.110. The first row sacrifices some anchor count to achieve P^.0198 grids per allocation. This compares with P^.0023 and P^.055 in #109, whose grids did not require exact doubles or rank-one cofactors of distinct large-prime edges.

## Proof or derivation

### 1. Force exact doubles which can be split without any new hybrid triple sieve

Normalize a count by L/P throughout. Discard the V witnesses. On the other rows the full log mass is K(1-v_P)+o(1), where v_P=VL/P and pi(P)L/P=1+o(1). The contribution of first powers of primes <=sqrt(P) is <=.5+o(1) uniformly in N. For clarity, very small primes <=L^12 contribute o(1) by BT, while Akbary–Hambrook (1.3) applied up to P^(.5-epsilon) with least prime >L^12 gives the main log sum (.5-epsilon)+o(1) after partial summation. BT across the remaining epsilon strip costs O(epsilon). Let epsilon decrease after taking the limsup. Labels dividing N cost O(L) rows, with entire mass O(L²/P) in normalized log units (equivalently, normalized counts of log_P weights). Extra prime powers together contribute o(1): up to sqrt(P) use BT and the convergent sum of log(q)/phi(q^j) for j>=2, divided by L; above sqrt(P) use P/q^j+1 and the reciprocal tail of the same weighted convergent series with q^j in the denominator, plus O(P^(K/2) L²)=o(P) rounding cost. Repeated primes >sqrt(P) affect at most O(P^(K/2)) rows since their squares exceed P. All of these estimates concern the original label family and hence also any subset.

Thus, summing over retained rows, the normalized excess (sum of distinct high-prime log_P sizes minus 1, with negative values replaced by 0) is at least

    K - 1.5 - (K-1) v_P - o(1).                                  (2)

The coefficient of v_P is K-1 rather than K: the baseline 1 is charged only for the nonwitness rows, at most 1-v_P+o(1) in normalized count. Rows with zero or one high prime have zero excess; there are at most three high primes as K<2. By #89 (2) the triple excess is <=C(K)(K-1.5)^3/9+o(1), C(K)=4/(2-K).

On exact doubles order sizes t<=u. Their excess is w=t+u-1>=0. Define b=K-h0. If b<=u<=h0 then the split x=r (the larger prime), y=(N-l)/r has both sides <=P^h0, and each carries exactly one high prime. Neither the extended triple sieve below sqrt(P) nor an arbitrary bin-packing condition is necessary.

We bound the loss of double excess from u<b or u>h0 by the **pair** cap, not by charging all rows in the top prime strip. The lower square .5<=t<=u<=b has upper base integral

    D(K,h0)=C(K) [(b-.5) log(2b) - (log(2b))²/2].

Indeed integrate (t+u-1)/(tu) over half of the square [.5,b]^2 (dropping t+u<=K only increases this positive integral). For the correction B_v of #90, let v=K-1, s=3v-2. Its support E_v has area s²/12: put a'=v-t>=b'=v-u>=0, then 2a'+b'<s; coordinates a'-b',b' form the simplex with sides s/2 and s/3. On it w<=2v-1, 1/(tu)<=4, and B_v-1<=log((2v-1)/(1-v)). Thus one can use the smaller of the total penalty bound from #90 and the pointwise estimate:

    E(K) = min(1/300, C(K)*4*(2v-1)*log((2v-1)/(1-v))*s²/12).

This is zero at 5/3. The correction is absent at u>=h0 because h0>v in all parameter rows. On the upper strip h0<=u<=1 we have (t+u-1)/(tu)<=1/u since u<=1, and .5<=t<=K-u. Therefore the top loss is at most

    T(K,h0)=C(K) [(K-.5) log(1/h0) - (1-h0)].

These upper integrals are applicable to the intervals and weights: fixed strip boundaries have area zero and the additive o(1) in the cell measure bounds permits continuous majorants and then arbitrarily small enlargements. Unlike a relative estimate on shrinking boxes, no uniform microscopic asymptotic is invoked. The surplus from the lower square and upper strip is subtracted before dividing by the maximal excess K-1.

Let S be all exact-double labels with b<=u<=h0. From (2) and the above deductions,

    |S| L/P + v_P >=
       [K-1.5 - D(K,h0)-E(K)-T(K,h0)-C(K)(K-1.5)^3/9]/(K-1) - o(1).     (3)

If the numerator after subtracting (K-1)v_P is negative, the implication is harmless. All rows in this set are already free of witnesses (high prime factors exactly two, total K<2). Remove rows with private powers, at most pi(P^h0)=o(P/L) since all prime bases in their rows are <=P^h0 and each prime base can be a unique maximum on at most one label. The chosen split is eligible for §2. Note that the earlier top-strip bound proportional to 1-h0 with a two-form constant near 72 would lose all the mass at h0=.98; the paired weighted charge here costs only T in (3), and yields positive mass even at that capacity.

The companion certifies the scalar margins in (3) over each whole interval, not merely at K=5/3. To do so split [5/3,B] into cells [A,D0] of length <=1/50000. Every cost above is nondecreasing in K: the lower-square integral increases with b, the top with K by its positive integrand, the penalty by its explicit product (or the constant cap), and the triple term by inspection. Evaluate costs at D0 and K-1.5 at A, and divide the positive lower numerator by D0-1. Use rational enclosures for all logs. The verified uniform lower bounds, before the o(1) loss, exceed .0155, .0437, .0708, .0537 and .0152 respectively. This is also why one must track the actual K in (3) instead of replacing the lower mass K-1.5 by 1/6 throughout the wide band.

### 2. Pool cofactor allocations, then extract genuine prime bicliques

Here is the generalized transfer for **any** chosen set S of deficient exact doubles admitting initial splits into separate large primes with both axes <=P^h0. All but o(P/L) of those labels satisfy the grid conclusion; the loss is uniform in N and S. We adapt #109, avoiding any η=.099 limitation.

Put e=h-h0=.0001, J=log L. Exactly as in #109 §1, use the first and second factorial moments on q in (L^12,P^(e/(2J))] from Akbary–Hambrook, with products below P^.4 eventually and reduced residue classes. They give J+o(J), J²+o(J²) for the count of distinct such prime factors on the uniform label set (primes dividing N removed, costing o(1)). The number of rows with a squared prime in this range is o(P/L) by the sum P/q²+1. Hence all except o(P/L) labels have floor(.999 J) distinct squarefree small factors in the range. Their product is <=P^(e/2). Move any subset between the sides of the chosen split, excluding the two allocations putting all selected factors on one side. This gives at least B1=floor(L^.69) distinct ordered and unordered splits for large P since .999 log 2>.69. They keep their respective large primes unchanged and both axes <=P^h. Both anchor entries are composite. Keep B1 edges for each eligible row.

Suppose a positive normalized fraction of S contains violating anchors. Keep only them and pool their split edges. Independently color primes >sqrt(P) with two colors and retain the rows whose first-side prime has color 1 and second-side prime has color 2. Each such row has probability 1/4 of retention, so some coloring keeps a positive fraction and all B1 allocations of those rows. This is a finite existence argument, no random hypothesis on primes.

As in #109, partition first-axis integer sizes into [U,U(1+P/N)) starting at (N-P)/P^h. Second-axis compatible interval is [(N-P)/(U(1+P/N)),N/U]. Use the nominal vertex counts (all integers) n<=m sorted separately per bin. The number of bins is <=3(N/P)L; n m<=8P²/N and n >> P^(1-h), m >> P^((2-B)/2) for upper height exponent B. The sum of nominal products is <=24 P L. In addition **both interval lengths are O(P^(1+h-5/3))=o(sqrt(P))**. Indeed the upper endpoints of both variables are O(P^h) and their relative widths O(P/N). Thus a prescribed prime >sqrt(P) can divide at most one integer of either bin interval, regardless of any cofactor. This is the improvement over the earlier conflict estimate. Two different entries of the same side automatically have different large primes; the coloring ensures disjointness between sides even in different bins.

Set c=1.315. An edge (x,y), with smaller side first in its bin, is robust if its y-neighborhood contains a subset of size d>=n/(100 L^c) including x, of which at least half of the d^(k-1) ordered completions of x are conflict-free k-tuples with at least m P^-a common neighbors in that bin. Robustness is monotone on adding edges because the subset may remain unchanged. As in #109 §2, if at least ceil(P/L^.315) edges were nonrobust, restrict to those; some bin has density >=1/(24 L^c). Vertices on the larger side of degree >=n/(100 L^c) give at least m (n/(48 L^c))^k ordered stars by convexity. The fraction with a repeated smaller-side vertex is O(k² L^c/n)=o(1); distinct vertices cannot share a prime above sqrt(P) in this bin. Tuples with too few common neighbors contribute at most n^k m P^-a stars, fraction P^(c alpha-a+o(1))=o(1). Averaging over center and first entry gives a robust edge of the restricted graph, contradiction. Thus the nonrobust count is <ceil(P/L^.315).

The retained split graph has >>P B1/L edges, so all but o(1) of those edges are robust. Some violating row has at least B1/2 robust allocations and at least B1/4 with the same orientation of its first and second prime sides in the smaller/larger intervals. Keep those allocations. We build G grids through each.

For any robust edge, among its candidate tuples anchored at x, excluding all nonanchor smaller-side vertices that share their prime >sqrt(P) with a previously used nonanchor entry of that side blocks at most O(k B1 G) vertices in the current interval, each old prime hitting at most one integer. The fraction of all completions lost is O(k² B1 G/d)=P^(g-(1-h)+o(1))=o(1). All current/old anchor entries on the smaller side have the same large prime, already excluded by the conflict-free tuple requirement. Choose a good unblocked tuple. Among its >=m P^-a common neighbors, take anchor y and choose m0-1 further vertices greedily. Excluding all previously used larger-side nonanchor primes and all new choices costs O(B1 G m0)=P^(g+beta+o(1)), negligible because

    c alpha<a,    g<1-h,    a+beta+g<(2-B)/2.                     (4)

The companion checks all three inequalities exactly for the five rows. Old anchor entries on the larger side are protected by the same prime as y. All cross-side large-prime conflicts are ruled out by coloring. Therefore all nonanchor projected prime vertices across the grids are disjoint and avoid both anchor primes. This also forces the desired disjointness of labels: a cell outside the anchor contains a nonanchor prime unique to its grid, while within a grid every pair of distinct high primes is a different integer product >P and can correspond to at most one label. All labels come from the chosen S. Removing the two high primes in any cell gives the outer product a_i b_j, which proves (R). The constructed family through the violating anchor contradicts its choice, proving the uniform o(P/L) loss. With §1 it establishes (1).

### 3. Why this is a different constraint from the unrestricted rectangle bound

The projected graph uses ONLY high-prime vertices; a row determines a unique edge, independent of its many factorizations. A family promised above consists of many complete bipartite subgraphs sharing exactly the anchor edge and whose other vertices are globally disjoint. Furthermore each biclique admits the exact cofactor matrix (R). A count of ordinary cycles, or even a rank-one identity on arbitrary factors, does not impose this joint condition of prime projection, global disjointness, and repeated different allocations. The stronger multiplicity P^.0198 does not rely on improving the triple sieve into the low-factor region used by #106. It follows from the paired top-strip loss and the fact that congruences modulo a prime >sqrt(P) admit at most one point in an axis interval of length o(sqrt(P)).

### 4. A direct witness-rich mean control for the NEW statistic

There are also abundant witness-rich examples; a purely universal small upper bound will not suffice. Fix a dyadic block [X,2X] inside [P^(5/3),P^1.667]. Count exact doubles with q in (P^.51,P^.64], r in (P^.75,P^.88], m odd, and N-l=q r m. Here m<P^.408 and q r<=P^1.52, so for large P no other high prime occurs and both capacities in every table row hold via the split (r,qm). For fixed label and q,r the number of odd m with N in the block is X/(2 q r)+O(1). Sum and divide by the count of even heights and normalize by L/P. The rounding error is O(P^1.52/X)=o(1), and the pair is unique. The mean eligible score is at least

    log(.64/.51) log(.88/.75) - o(1) > .03629-o(1).

Removing nondeficient rows costs o(P/L) uniformly since all their prime bases <=P^.88. The transfer in §2 costs o(P/L) uniformly, so the same lower mean holds for A L/P in each parameter row.

For completeness we show V L/P>.399 for all but o(X) even heights without a top-strip pointwise estimate. Put F(z)=sum_(l prime odd <=P) e(-l z). For first-power prime bases q in Q<q<=2Q with q<=P, odd q, the log mass through this dyad, divided by P, is its constant term plus a Fourier polynomial in N with coefficients log(q) F(j/q)/(P q), 1<=j<q. On the even progression N=2n the nonzero frequencies 2j/q are distinct reduced fractions separated by >=1/(4Q²) modulo one. Their total coefficient squared norm is O(1/Q), because completion gives

    sum_(j mod q) |F(j/q)|² <= q pi(P)(P/q+1),

and sum_(Q<q<=2Q) 1/q² <<1/(Q log Q). The additive large sieve (equivalently the disjoint arc sampling argument of #105 §4 and its dual) bounds the mean squared deviation over the block by O(1/Q+Q/X). Summing the L² norms of dyads with Q>=L^12 gives o(1) uniformly. First powers through L^12 have normalized mean o(1) by counting divisibility on the even progression; the prime 2 cannot divide odd N-l. The constant term for all q<=P is 1+o(1) by Mertens in log-weighted form. Extra prime powers cost o(1) uniformly as in §1 (or by elementary mean counting). Thus outside o(X) heights the whole mass through P is <=1+.0005, say. If V L/P<=.399 the nonwitness rows alone contribute at least .601*(5/3)-o(1)>1.0016, impossible there.

Delete the o(X) exceptional heights in the mean for A, using A L/P<=1+o(1). If fewer than .005 of the even heights had both V L/P>.399 AND A L/P>.031, the retained mean would be <=.031+.005+o(1), contradiction. This gives a **new witness-rich control at >.031 normalized exact-double simultaneous anchors**, in every parameter row. In particular the wide-band .015 necessary threshold cannot be met by a universal cap <=.015 that omits V=0. No appeal to AP2 or AP3 is made for this control. No statement is made about the absence of witnesses at these heights.

### 5. Exact finite illustration and API status

The standard-library companion verifies the scalar bounds and (4) by rational arithmetic. A finite illustration at

    P=1000000000039, N=100760429942010541132, l=607781133067

has two factor allocations (9983353515,10092843971) and (3327784505,30278531913), with the factor 3 moved between sides. The nonanchor axis pairs in two 2-by-2 grids for each allocation are

    (9983353573,10092843933), (9983353489,10092843959),
    (3327784521,30278531815), (3327784515,30278531857).

All 13 grid labels are distinct odd primes <=P outside the common anchor. Every axis has exactly one prime >sqrt(P), to the first power, and all nonanchor high primes are distinct from each other and both anchor primes. Shared prime powers are verified in the label union supplemented by labels 7 and 79. The cofactor matrices satisfy the rank-one identities. The row N-71 is a prime >P, checked by the order certificate from the complete factorization of N-72. This is a finite arithmetic control, not attainment of the asymptotic dimensions or a bad family.

Lean was not executable in this environment. The previously recorded cycle 10, run 51907136504, remains the latest scheduled completed API run on the base, estimated cost $1.332972. No paid API calls or reruns were made.

## First unsupported estimate / gaps

Even granting the audited-as-far-as-checked pair and triple inputs, (1) is a necessary same-height structure only. The missing step is a **conditional upper bound on participation in these rank-one cofactor bicliques at V=0**; e.g. an upper bound <=.043 P/L with the second parameter row would exclude that critical band asymptotically. The fourth and fifth rows extend the constraint to higher K, not the exclusion. The witness-rich mean control refutes an unrestricted small cap at the .015 threshold. The family can be selected independently for each anchor and no global disjointness across distinct anchors is claimed. No effective P0 or formal Lean proof of the analytic inputs is supplied.

## Quantitative gain (or quantified obstruction)

The paired excess budget subtracts the lower square logarithmic integral and a *pair-weighted* endpoint strip, instead of deleting all top-prime rows. This allows h0=.98 with a positive exact-double eligible fraction. On these rows each axis interval is shorter than sqrt(P), so the same-prime conflict obstruction is far weaker than in #109. The new second dimension grows from P^.055 to P^.110 while the simultaneous multiplicity per allocation can grow from P^.0023 to P^.0198, at the stated different anchor thresholds, axis capacities and first dimensions. The cofactor rank-one condition in the actual high-prime graph is retained; ordinary unrestricted rectangle energy does not see it. The source AP2/AP3 remain proposals, but the new scalar and graph implications do not use the below-square-root hybrid extension in #106.

## Next action

Seek a same-height upper estimate on the number of anchors in the high-prime graph supporting polynomially many vertex-disjoint rank-one cofactor bicliques through different cofactor allocations. Restricting only the unweighted pair measure or its marginals loses precisely the cofactor coupling retained in (R). The first closing gap remains conditional on witness scarcity. Complementary bands and effectivity are separate. Main is not to be merged on this evidence.
