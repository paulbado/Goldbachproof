# Mur II — sparse deterministic rank set for near-diagonal prefix records

- Lane: arithmetic / rank geometry, PI Idriss Olivier Bado; 2027-01-02 08 cycle.
- Source: PR #121 ef1efa5beda8281d19b568fa9dd79fc4650d6299; M23RankCuts.lean, M23RankTerminal.lean and wallii-terminal-rank-tail-20270102.md; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. This extends the single terminal tail to all prefix-record transitions and makes a height-independent exceptional set in the rank variable. Not a new assertion of BadFamily existence.
- Status: exact elementary paper deduction, plus asymptotic consequences of cited prime-gap bounds. The finite transfer itself does not need an analytic hypothesis. Prior terminal-tail theorem CI verified; no certificate for the estimates below asserted. No paid calls/reruns.
- Primary-source audit: D.R. Heath-Brown, The differences between consecutive primes III, JLMS 20 (1979), 177–178, DOI https://doi.org/10.1112/jlms/s2-20.2.177 (publisher record accessible, PDF behind subscription). Its classical bound G2(x) <<_epsilon x^(23/18+epsilon) is quoted with exact quantifiers in J. Maynard, On the difference between consecutive primes, https://arxiv.org/pdf/1201.1787, §2.5 eq. (14), printed p.4. Maynard proves the stronger G2(x)<<_epsilon x^(5/4+epsilon) in Theorem 3.1, printed p.5, §5 proof to p.38, explicitly acknowledging A. Peck's 1996 Oxford thesis earlier proof. The 5/4 consequence below uses that result; no claim of full re-verification of the 41-page proof. Julia Stadlmann, https://arxiv.org/pdf/2212.10867, Theorem 1 p.1 and §2 proof reduction concluding PDF page 9; Oxford DPhil Topics in sieve theory (2024), chapter 2 Theorem 2.1, p.18, DOI 10.5287/ora-jnn4zn1d1, gives exponent 1.23+epsilon. That stronger result is listed separately as an optional literature input, not accepted as freshly certified or needed for the proof. We audited the exact global sum of squares, its short-interval proof reduction, and how it maps into our rank variables; there is no theorem on reflected/dispersed primes imported here. Constants in the **finite** estimates explicit; no claim of numerical effectivity of analytic implicit constants.

## Setup, record transitions

Let P>=5 be a prime with actual FirstFailure(P), and N even with BadFamily(P,N) and P^(5/3)<=N<=P^(42/25). Let p be its previous prime. For each odd prime i<=P take m(i) to be the largest prime divisor of N-i, which exists (N-i composite positive under BadFamily), and is <P. Scan prime indices in increasing order and record precisely those i_t at which the prefix maximum increases, including i_1=3. Write r_t=m(i_t), b_t=(N-i_t)/r_t.

For every prime q<=p, the established firstFailure_rank_cut gives a prime label i<=q and a prime divisor r>=q of N-i. Thus M(q)=max_{i<=q}m(i)>=q. In particular r_final=p is attained at an index <=p. All records have i_t<=r_t: at i_t<=p apply M(i_t)>=i_t; there is no record after p since M(p)=p is the maximal allowed prime. For successive records (i0,r0,b0),(i,r,b) we have i>i0, r>r0, b0>b since N-i<N-i0, and the b's are odd so b0-b>=2. Further, if g(r0)=nextprime(r0)-r0, then

    i <= nextprime(r0)=r0+g(r0).                          (1)

Indeed if nextprime(r0)<i then nextprime(r0)<=p because r0<p, and M(nextprime(r0))=r0<nextprime(r0), contrary to the preceding rank cut. This uses actual FirstFailure; false for arbitrary BadFamily or arbitrary incidence graphs.

The exact transition identity, with d=r-r0 and e=i-i0, is

    db = r0(b0-b)-e.                                     (2)

Put R=3P/4 and D=P²/(10N). Consider every transition whose **new** r>=R, not just transitions already lying wholly in the high band. Necessarily

    d >= 2D.                                            (3)

If r0>=2P/3, then r0(b0-b)-e >= 4P/3-(P-3) > P/3, and b=(N-i)/r <4N/(3P), so d>P²/(4N)>2D. Otherwise r>=3P/4 and r0<2P/3 give d>P/12>=P²/(5N)=2D, since N>=P^(5/3) and P>=5 imply N>(12/5)P.

## Exact sparse-length and height-independent rank-set bound

Call a high record near-diagonal when r>=R and r-i<=D. The first record i=3 cannot be near-diagonal at such r (r-3>=3P/4-3>P/10>D for P>=5). For each near-diagonal high record, equations (1) and (3) imply

    d = (r-i)+(i-r0) <= D+g(r0),
    g(r0) >= d-D >= D,
    d <= 2g(r0).                                        (4)

Define G2(x)=sum_{q prime<=x} g(q)^2. The previous-record moduli r0 in (4) are distinct. Hence

    sum_{near-diagonal high records} d
       <=2 sum_{r0 distinct, g(r0)>=D} g(r0)
       <= 2 G2(P)/D = 20 N G2(P)/P².                     (A)

For the coverage statement, partition (0,p] by record increments (0,r1], (r1,r2], ...; assign each interval to its ending record. This measures the length of the rank axis supported by the prefix maximum, not the number of primes in each interval. Clip at [R,p] if p>=R. The contribution of near-diagonal high records is bounded by (A); thus all but at most this length is assigned to early records r-i>D (including the first if high).

More significant: fix X>=5 and allow **all** prime P in [X,2X], all heights in the sector, and all such records. Let d0=X^(8/25)/10, and define the deterministic integer set

    E_X = union_{q prime<=2X, g(q)>=d0} ([q,q+2g(q)] intersect Z).

Here X need not be an integer. D=P²/(10N)>=P^(8/25)/10>=d0. By (4), every near-diagonal high record r, regardless of N or P in the dyad, lies in E_X. Since each inclusive interval contains 2g+1<=3g integers,

    |E_X| <= 3/d0 G2(2X) = 30 X^(-8/25) G2(2X).         (B)

This exceptional set depends **only on the ordinary prime gaps**, not on the moving height or residue. Neither a prime gap upper bound for each q nor averaging over N is required: applying global G2 to the distinct predecessor gaps is sufficient.

Asymptotic forms:
- Heath-Brown classical published exponent 23/18 gives (A) O_epsilon(P^(431/450+epsilon)) and (B) O_epsilon(X^(431/450+epsilon)), with 431/450=.957777...<1. In particular the covered rank-length of near-diagonal records is o(P) for epsilon<19/450; p/P→1 by PNT, so in actual FirstFailure the early records necessarily support at least (1/4-o(1))P of clipped rank length.
- Peck/Maynard 5/4 gives exponent 93/100=.93, saving .07. Optional Stadlmann stronger input would give .91; this is not relied upon.
- Expanded to p near-global: the terminal record is r=p, i=j. For p>=3P/4 and j with p-j<=D we have (p-j)(h+2)<=D(N/p+2) <= 2P/15+P²/(5N)<p+3. Thus j belongs to the previously certified terminal-tail set. For each fixed P and odd h there is at most one such j (hence one N). Under (B) the number of possible P in [X,2X] supporting even a single near-diagonal terminal height is <=|E_X|, by the injection P↦its previous prime p∈E_X. The number of pairs (P,N) satisfying these conditions is <=|E_X| * (1+(2X)^(17/25)), since p>=P/2 and h<N/p<=2P^(17/25). Thus Heath-Brown gives O_epsilon(X^(737/450+epsilon)) pairs (=X^1.637777...), and Peck/Maynard gives O_epsilon(X^(161/100+epsilon)). These are power savings over the old dyadic bound O(X^(1.68)/log X) from terminal-tail uniqueness without conditioning ranks. We restrict to the **inner** near-diagonal subtail p-j<=D, not the entire previous tail. The asymptotics are statements about hypothetical first-failure pairs (and necessary conditions derived from exact rank cuts), not actual counterexample families; no claim that a fixed first failure is excluded by a density result.

## A complementary sum of early owner lead distances

For all transitions with r>=R, (1) gives r-i>=d-g(r0). When clipping at R, each contribution is at most d; first-record contribution (if r1>=R) is <=r1-R<=r1-3. Number L of high transitions is at most 1+N/(2R), because their odd positive cofactors strictly decrease by >=2 and b<N/R. Cauchy on the distinct previous primes bounds sum g(r0)<=sqrt(L G2(P)). Sum only over early transitions (r-i>D); by (A), the omitted near-diagonal contributions total at most 2G2(P)/D. Hence the deterministic necessity

    sum_{early high records} (r-i) >= (p-R)_+ - 2G2(P)/D
                         - sqrt((1+2N/(3P))G2(P)).                (C)

The first record, if high, is early and handled by the clipped contribution as above. Under Heath-Brown exponent 23/18, the square-root error is O_epsilon(P^(881/900+epsilon))=o(P); using 5/4 improves to .965. Combined with (A), (C) implies a lower bound (1/4-o(1))P on the actual **early-record-weighted lead budget**. An analytic upper bound o(P) for this specific sum would suffice for closure of this rank sector, but nothing here proves such an upper bound.

## Checks, exact early-owner obstruction

Companion script wallii-record-prime-gaps-20270102-check.py tested 160 sector heights, 994 actual allowed-factor prefix records and 498 eligible high transitions, with exact identities and (3); no near-diagonal record in this random sample. Directed exact arithmetic check found P=23,N=190, records (i0,r0,b0)=(3,17,11), (i,r,b)=(19,19,9) and g=2=d. Here the near-diagonal local lemma is exercised; all products and given primes are genuine. This is only an allowed-factor record sequence, not BadFamily.

The record constraints alone cannot rule out early owner j=3. For each sufficiently large prime P and its predecessor p, choose any odd h in [P^(5/3)/p,(P^1.68-3)/p]. Then N=3+ph is even in the sector and row 3 actually has all factors <P, since h<P. With the map m(i) restricted to largest available prime factor <P (0 if none), the sole prefix record is (3,p,h) and every earlier prime rank q<=p is covered by row 3. The whole high band is assigned to that early record, and (A)–(C) impose no contradiction. Other rows may be prime or have factors >=P: the example deliberately does NOT establish BadFamily. At P=1009,p=997,h=103,N=102694 actual allowed-factor singleton verified; labels 17,41,47 have no allowed prime divisor, so BadFamily fails. This is an exact obstruction to proving closure using only prefix/rank coverage and cofactor ordering without additional information on the complements of other rows.

**First unsupported estimate / next work.** Need an upper estimate for earliest owner lead distances in the actual joint deficits geometry, or a direct exclusion of BadFamily from rows not used by the record chain. No implication from global square-gap bounds to pointwise all-height closure, no strengthened Lemma Omega, no Goldbach proof. To extend the finite bounds in Lean, one can formalize (1)+(2)+(3) -> (4), injection of predecessor moduli, then sum inequality (A) as an explicit Finset inequality. No analytic prime-gap theorem assumed as an axiom.
