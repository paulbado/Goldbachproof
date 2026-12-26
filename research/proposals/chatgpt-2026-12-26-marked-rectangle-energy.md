# Mur II: divisor-marked rectangle energy at one height

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / joint deficits, deterministic large residues, rectangle identity after PR #106 (79be482cb5d6bf8a0d4345a5ad0b15ec67d04112)
- **Status:** proposed quantitative theorem and matching-order obstruction, for independent analytic audit. Not a proof of Mur II or Goldbach. All thresholds are asymptotic.
- **Assumptions:** PNT, Mertens, ordinary Bombieri–Vinogradov (BV, as stated in [Maynard, *Primes in arithmetic progressions to large moduli I*, (1.1)](https://ora.ox.ac.uk/objects/uuid%3Ada3b7279-d413-4ab1-962e-afa5d67507c2/files/s6w924c97m)), [Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, Theorems 1 and 2](https://doi.org/10.1112/S0025579300004708) (large sieve and Brun–Titchmarsh). We state the exact forms used below.
- **Dependencies:** elementary two-linear-form Selberg square and constant from [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md), reproduced in sufficient detail below. The mean-height calculation in §6 is the mechanism of #97, rederived here. No triple-sieve envelope from #106; no AP2, AP3, EH or conjecture on prime tuples.

## Statement

Let P tend to infinity through primes, L=log P, and N even with P^(5/3)<=N<=P^1.667. A label is an odd prime l<=P, a row m=N-l, a witness is a label for which m has a prime divisor >P. A deficient row has no prime power dividing it alone among the rows. Write V for the number of witnesses, and F=phi(N)/N.

Define T(P,N) to count **ordered axis quadruples** (x1,x2,y1,y2) of positive integers at most P^.9998, with all four numbers

    l_ij = N - x_i y_j

distinct odd primes <=P. Define T_def as the subcount in which all four rows are deficient and each axis entry has a prime divisor >P^.099, with no such prime dividing two entries. We prove the following proposed estimates with absolute positive constants c,C, for all sufficiently large P, uniformly in the indicated N:

    V=0  ==>  T_def(P,N) >= c F^4 P^3/(N L^3).                    (A)
              T(P,N)     <= C F^(-4) P^3/(N L^3).               (B)

Moreover the lower bound in (A) holds for representations with gcd(x1,x2), gcd(y1,y2)<=L^6. Consequently the number of distinct ordered label matrices in this subcount is >=c_theta F^4 P^3/(N L^(3+theta)) for every fixed theta>0. The log exponent in (A) is -3, not -7 as for the elementary one-split-per-label Cauchy bound.

**Control.** For every dyadic block [X,2X] inside the indicated band, for all sufficiently large P there exists an even N in that block with V>.2 P/L and T_def(P,N)>=c' P^3/(N L^3) for an absolute c'>0. Thus an unconditional little-o bound at the scale in (A), even on deficient rectangles with the indicated disjointness, is false. Neither (A) nor (B) asserts an asymptotic equality for T. The control makes no assertion about all individual heights.

## Proof or derivation

### 1. Count marked incidences, rather than rows

Set

    B=1.667, b=.9975, e=.0023, h=b+e=.9998,
    r=2b-B=.328, v=B-b=.6695, s=.499-e=.4967, eta=.099.
    D=P^e, Dset={d<=D: mu(d)^2=1, gcd(d,N)=1},
    H=sum_(d in Dset) 1/phi(d).

A mark is a pair (l,d) with d in Dset dividing N-l. BV in the form sum_(q<=P^.499) max_(gcd(a,q)=1)|pi(P;q,a)-pi(P)/phi(q)| <<_A P/L^A for every fixed A gives total mark count (1+o(1)) M, where M=PH/L. Removing l=2 costs at most D. All errors below are uniform in N. In particular e L F <= H << L. For the lower bound, group sum_(k<=D,gcd(k,N)=1) 1/k by rad(k); the full sum over integers with radical d is 1/phi(d). Every positive integer factors uniquely as a part supported on primes dividing N times a coprime part. Thus the coprime harmonic sum is at least F times the unrestricted one. For the upper bound expand d/phi(d)=sum_(a|d) mu(a)^2/phi(a), and sum 1/d up to D; the series sum mu(a)^2/(a phi(a)) converges. By Mertens F >> 1/log L.

We may delete all labels dividing N, at cost O(L) rows, and rows divisible by q^2 for any prime q>P^eta, at most O(P^(1-eta)+P^(B/2)) rows (sum P/q^2+1 up to sqrt(N)). Each row has at most tau(N-l)=P^o(1) marks, so both costs are o(M). Once all prime factors of a row are <=P^b, deleting all nondeficient rows costs <=pi(P^b) rows: for each prime base at most one row has a private power. This also costs o(M).

### 2. The top prime strip, with all the small divisor marks retained

Assume V=0. For q>P^b dividing a retained row write N-l=q u with q<=P. Necessarily d|u. As in #77 §1, for each u coprime to N the number of prime pairs (q,N-uq) on an interval of length Z=P/u is at most

    (8+o(1)) S_N(u) P/(u log^2(P/u)),
    S_N(u)=2 C2 product_(p>2,p|Nu) (p-1)/(p-2),
    C2=product_(p>2)(1-1/(p-1)^2).

Here u must be odd since N is even and l odd. The bound follows from the Selberg square at R=sqrt(Z)/L^20 with roots 1 at 2 and at odd p|Nu, and 2 otherwise. The denominator for all odd primes having 2 roots is asymptotic to log^2 R/(4 C2), by dividing its Dirichlet series by zeta(1+t)^2 and convolving with sum_(n<=R) tau(n)/n ~ log^2 R/2. Changing one odd prime from 2 roots to 1 reduces the denominator by at most the factor (p-2)/(p-1) (split it into terms with and without p). The optimal square coefficients satisfy |lambda_a|<=3^omega(a), so the CRT error is <<R^2 log^10(2R); the prime values <=R cost O(R). The resulting error is o(Z/L^2) since Z>=P^(1+b-B).

The following weighted first moment is crucial; the condition d|u is not discarded:

    sum_(u<=t, d|u, gcd(u,N)=1) S_N(u)
       = t/phi(d) + O(P^o(1) sqrt(t)).

Indeed write u=d k and expand the additional factors as a sum over squarefree odd a|k coprime to dN with coefficient g(a)=product_(p|a) 1/(p-2). Counting admissible k divisible by a costs an error O(2^omega(N)). For any fixed small xi>0, g(a)<<_xi a^(-1+xi), so the sum of errors and the omitted Euler-product tail are O(P^o(1) sqrt(t)), uniformly on the polynomial t-range in use. The leading constant is exactly 1/phi(d): use C2 product_(p>2)(1+1/(p(p-2)))=1; the local d factor is p/(p-1), and the factors at primes dividing N cancel with F, including 2. This argument also proves the unmarked version d=1. Since u lies between (N-P)/P and N/P^b, partial summation against P/(u log^2(P/u)) and summation over d<=D give an o(M) total error (the lower endpoint is >=P^(.666+o(1)), much larger than D^2). Endpoints cause o(M), uniformly in K=log N/L. Thus the cost of marks hit by the top strip is <=(T0+o(1))M, for the conservative constant

    T0=(8/b)[1/(1+b-B)-1/(2-B)] < .182181.

In fact the factor 1/b can be omitted; we retain it for slack. There is no use of BV beyond P^.499.

### 3. Pack, and bound the marked loss

For a remaining row regard log_P q, with multiplicity, as items of total size <=B (the total is log_P(N-l)). Each item <=b. If an item is >=v, it and its complement fit into two bins of capacity b. If at most two items exceed r, put them in separate bins and add the smaller items successively to the lighter bin: for an item w<=r, the new load there is at most (B+w)/2<=b. Therefore packing failure requires three items in (r,v). They are distinct primes, having already discarded large repeats.

For each d, all such primes q are greater than D, hence coprime to d. For r<log_P q<=s use BV for dq<=P^.499; the distinguished q is unique (two such primes would give dq>P^(2r)>P^.499). The total expected incidence normalized by M is log(s/r)+o(1). For s<log_P q<=v, use the Brun–Titchmarsh bound pi(P;dq,N)<=2P/[phi(d)(q-1)log(P/(dq))]. Partial summation and Mertens give normalized upper bound 2 integral_s^v dt/[t(1-e-t)]+o(1). Thus divide total by three. The cost of packing failures is <=(C0+o(1))M where

    C0=(log(s/r)+(2/(1-e))*log(v(1-e-s)/(s(1-e-v))))/3
      < .620452.

Now discard marks for which some balanced packing (both sides <=P^b) has a side all of whose prime factors are <=P^eta. Such a side has log_P size at least 5/3-b-o(1)>.669. Count its small prime mass by the distinct first powers of q<=P^eta not dividing d, plus at most e for primes in d, and the extra multiplicities. The mean of the first-power statistic

    sum_(q<=P^eta, q|N-l, q not dividing d) log q/L

over all marks, divided by M, is <=eta+o(1). For this use BV on dq<=P^(e+eta) with at most O(L) multiplicity per modulus qd, Mertens sum log q/(q-1), and the bounds on H. Nonreduced q|N cannot occur on retained labels.

The mean extra-multiplicity mass is o(1). For q^j<=P^.1, j>=2, use BT on lcm(d,q^j). For q not dividing d the conditional sum of extra logs is bounded by a constant times sum_q sum_(j>=2) log q/phi(q^j)<infinity. For q|d, it is bounded by a constant times sum_(q|d) log q/(q-1)=O(log L), uniformly (split at L^2, use Mertens below and sum log q<=eL above). Divide by L. For q^j>P^.1 sum P/q^j+1 over these powers <=P^B: dyadic counting of powers with j>=2 gives O(P^.95 L^2+P^(B/2)L^2) before multiplication by P^o(1) possible marks per row. The normalized log weights are bounded by B. That contribution is o(M). Remove marks whose extra mass exceeds .002, at cost o(M).

Every remaining smooth-side mark must have the first-power statistic >.66, since 5/3-b-e-.002>.66. Markov bounds these marks by (.099/.66+o(1)) M. The total loss is hence bounded by

    T0+C0+.15+o(1) < .953+o(1).

All discarded contributions are counted negatively, whether or not they overlap. In particular at least .04 M marks remain for large P. There is no probabilistic assumption about individual rows.

### 4. Inject the surviving marks into a graph

For each surviving label fix ONE ordered balanced packing xy=N-l, x,y<=P^b. Each side has a prime factor >P^eta by §3. For each surviving mark d|xy, toggle one copy of every prime dividing d from one side to the other: the direction for each prime is fixed from the initial split (move x to y if it divides x, otherwise y to x). This is defined even if that small prime occurs on both sides. Distinct squarefree d give distinct ordered pairs by unique factorization. Each new side is <=P^b d<=P^h. All its large prime supports are unchanged. Large primes cannot divide both sides, by the previous deletion of repeated q^2.

Thus the number E of distinct ordered edges (x,y) with labels in the surviving collection satisfies

    E>=.04 M >= .04 e P F >= .00009 P F.

The edges all correspond to deficient rows. Unlike choosing only one factorization per row, E has the order of P times a slowly varying factor. No assumption on the number of prime divisors of a typical particular row is needed.

Partition the possible x into geometric intervals [U,U(1+P/N)), beginning at (N-P)/P^h, clipped at the right endpoint. For x in one interval all possible y lie in [(N-P)/(U(1+P/N)), N/U]. Let n,m be the nominal numbers of integer vertices in the two intervals (unclipped for an upper bound). Both are >=constant times P^(1-h), and n m<=8P^2/N eventually, also n,m<=O(P). There are J<=3(N/P)L bins. An edge has a unique bin. In each graph the count of ordered homomorphic 4-cycles (repeated vertices allowed) is at least E_bin^4/(n^2 m^2), by Cauchy–Schwarz twice. Sum and use Holder:

    sum hom4 >= E^4/(1728 P N L^3).

Configurations with a repeated x or y cost at most O(J(P^2/N)^2 P^(-(1-h))), negligible against this lower bound. For distinct integers in an interval of length n, the number of pairs with gcd>R=L^6 is <=sum_(R<d<=O(n))(n/d+1)^2 <<n^2/R+n log(2n). Thus the number of all configurations with a gcd>R on either side is

    << (P^3/N) [L/R + L^2 P^(-(1-h))].

Again this is negligible compared to F^4 P^3/(N L^3). Each of the four surviving vertices has a large prime, unique among the four (the gcd bounds handle the same side, and the four graph edges handle opposite sides). Hence no two products coincide, and the rows are deficient. This proves (A), with for example any sufficiently small fixed c<(.00009)^4/3456.

For an ordered matrix of four products the primitive axis ratios are determined. Every representation factors its common gcd G=gcd(m11,m12,m21,m22) into the two axis gcds; each choice determines the entire representation. Here G<=L^12, so the multiplicity is <=tau(G)<<_theta L^theta for each theta>0. This gives the claimed distinct-label lower bound. The exact additive relation on all these rectangles is

    Delta=l12+l21-l11-l22=(x2-x1)(y2-y1) != 0,
    (l12-l11)(l21-l11)=(N-l11) Delta,
    |Delta| <= P^2/(N-P).

The test script verifies the identity, uniqueness of toggles including a prime on both sides, capacity conditions, and multiplicity. The identity gives integer factorization of the discrepancy; treating the two differences as independent would lose this information.

### 5. Uniform upper bound with the same log exponent

For any ordered rectangle with distinct axes, x2/x1 lies between (N-P)/N and N/(N-P). Bin x1 as in §4; x2 is in an enlarged interval around U of length O(UP/N). All y entries are in the original y interval of length O(P/U). Denote nominal integer counts in these enlarged intervals by n,m. Both have length >=constant times P^(1-h), and n m<<P^2/N.

Fix distinct x1,x2. Count y in the interval with both N-x1 y and N-x2 y prime (positive, <=P). Let A=2N x1 x2 |x1-x2|. At any odd prime not dividing A the two forms exclude precisely two residues of y. Omit all other primes from the sieve. The Selberg square at R=m^(1/3), with the root count 2 for the retained primes, gives an upper bound

    << (m/L^2) product_(p>2,p|A)(1-2/p)^(-1).

Indeed the full odd-prime denominator is >>log^2 R as in §2; omitting p loses at most the factor 1-2/p by separating multiples of p. The CRT error O(R^2 log^10(2R)) and the O(R) solutions having a prime value <=R are negligible uniformly since m is a fixed positive power of P. The constant can depend on h, now fixed. This does NOT assume a prime-pair asymptotic in y.

Square this bound to count ordered common-neighbor pairs. Write f(t)=product_(p>2,p|t)(1-2/p)^(-2). By submultiplicativity it suffices to sum f(x1) f(x2) f(|x1-x2|), times f(N), over the x pairs. For any interval of n integers in [1,O(P)] with n>=constant times P^(1-h),

    sum f(t)^3 << n.

For proof expand f(t)^3=sum_(d|t) a(d) with squarefree nonnegative coefficients a(p)=(1-2/p)^(-6)-1=O(1/p). Then sum a(d)/d converges and sum_(d<=O(P)) a(d)<<L^C1 by Mertens, for an absolute C1. Counting multiples costs at most n/d+1. The same estimate applies to the sum over differences in a range of length O(n), and each difference has multiplicity O(n). Holder gives O(n^2) for the sum over x pairs of the three f factors. Finally f(N)<<F^(-4): the odd local factor divided by (1-1/p)^(-4) is 1+O(1/p^2).

The rectangle count per bin is consequently <<F^(-4)(n m)^2/L^4. Sum over J<=3(N/P)L to obtain (B). This averaging of the singular factors is essential: taking their maximum individually incurs spurious powers of log log P.

### 6. Matching-order control at heights with many witnesses

This part is independent of V=0. Fix a full dyadic block [X,2X] in the band. Average over its even heights. For each odd l<=P prime, q prime in (P^.8,P^.82], and odd squarefree d<=D, consider ordered edges

    N=l+q d z,    x=q d, y=z odd.

For fixed l,q,d the allowed z form an interval of length X/(qd), and the number of odd z is X/(2qd)+O(1). Both x,y are <=P^h, and y>=P^(.84) eventually. The errors summed over l,q,d are O(P^(1+.82+e))=o(XP). Each edge is counted only once: l is determined, q is the unique factor of x in this band, and d=x/q. Thus the mean edge count is

    (1+o(1)) pi(P) sum_(P^.8<q<=P^.82) 1/q
                         * sum_(d<=D,d odd,squarefree) 1/d  >> P.

The last sum is asymptotic to (4/pi^2)log D by elementary squarefree inclusion-exclusion. Uniformly in these intervals the conditional mean of log_P of the part of z supported on primes <=P^eta is at most eta+o(1), by counting odd multiples of each prime power, mean sum log p/(p-1), and dyadic power counting for the endpoint errors (upper endpoint <=P^.867). Smooth z then cost less than .13 of this mean edge count by Markov. Delete all repeated large primes and all nondeficient rows at each height, costing o(P) edges uniformly as in §1, since an edge count per row is <=tau(N-l). All remaining edges have a large prime on either side, disjoint between them. This yields mean >=c2 P edges for a fixed c2>0.

For completeness, the large sieve assures that the heights with V<=.2 P/L in this block number <ceil(P^1.2) for large P. Suppose otherwise and select M0=ceil(P^1.2) of them. For primes q in a dyad [Q,2Q] above L^12 and up to P^b the weighted incidence sum of q|N-l over the selected heights has principal contribution M0*pi(P) sum log q/q. Divide its discrepancy by M0 P. Using additive characters and Cauchy gives an upper bound

    << L sqrt((1+Q^2/P)(1/M0+L/Q)).

In detail the sum over nonzero a/q of the squared label exponential sums is <<(P+Q^2) pi(P) by the large sieve. For height sums, complete over a mod q: the diagonal contribution is O(Q^2 M0) and the off-diagonal contribution O(Q M0^2 L/log Q), since a nonzero difference <=P^B has O(L/log Q) prime divisors in the dyad. The displayed bound follows, including the log q/q weights. Summation over O(L) dyads gives o(1), since b<1 and 2b<1+1.2. Primes below L^12 and higher powers cost o(P) per height by BT and the power tail as in §1 and §3 (nonreduced bases have only l=q). Thus the mean log mass of first powers through P^b is at most (b+o(1))P. The remaining strip up to P costs at most (T0+o(1))P by the unmarked version of §2; that estimate does not require V=0. Yet the nonwitness rows at each of these heights alone have total log mass >=(.8-o(1))(5/3)P. Contradiction, since b+T0<1.18<4/3.

Deleting these exceptional heights changes the block mean edge count by o(P): each height has at most P^(1+o(1)) possible edges, and P^1.2/X is a power saving. There is consequently a witness-rich even N with E>=c3 P. Apply the same Cauchy lower bound and gcd deletions of §4 with this E to prove the control. In particular even the subclass of rectangles with all four rows deficient and all large prime supports disjoint does not have a uniformly smaller log exponent on the full band.

## First unsupported estimate / gaps

The immediate sufficient estimate on this narrow critical band is a **witness-scarcity-dependent** bound T_def < c F^4 P^3/(N L^3), uniformly under V=0, where c is the valid lower-bound constant in (A). For example a uniform o(F^4 P^3/(N L^3)) under V=0 would suffice. The unrestricted upper sieve (B) reaches the correct log exponent but neither its constant nor its dependence on F yields a contradiction. The control in §6 excludes getting the requisite saving from an unrestricted rectangle bound, even if deficiency and large-prime disjointness are imposed. It does not exclude a saving using the previous ranks, witness scarcity, or another structure.

The marked-incidence losses, the uniform Euler-factor averages and the mean-height control require independent review. The external analytic inputs are classical theorems, not hypotheses such as EH. The proof uses asymptotic constants; it does not supply a numerical P0. No conclusion is drawn beyond this narrow height band. The Python companion checks finite algebra and rational margins only; no Lean executable was available, and the analytic proof is not formalized.

## Quantitative gain (or quantified obstruction)

The small squarefree divisor marks convert a guaranteed positive proportion of packed rows into Omega(P phi(N)/N) distinct balanced edges at a single deterministic height. This removes four powers of log P from the previous one-edge-per-row rectangle lower estimate. The resulting exponent -3 agrees with the unconditional two-form upper sieve and is attained in order of magnitude even by some witness-rich heights. The obstruction identifies the necessity of a new statistic rather than a higher-precision estimate of the same unrestricted energy.

## Next action

Use the exact discrepancy factorization jointly with witness scarcity along the first-failure rank chain. The target is a fixed-height saving beyond the energy already forced in witness-rich controls, not an average over N and not just a tighter unconditional constant. Check whether conditioning on the *absence of a prime above P* in every label forces a quantitative restriction on the residual prime supports in the four axes that fails in §6.
