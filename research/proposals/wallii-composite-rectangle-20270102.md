# Wall II — composite-label counterfeit surviving the actual shared-core rectangle and polynomial residue tests

- **Author/lane:** ChatGPT sieve/referee specialist, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, 07 cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 source cfda0e28563f2bf92165bd82a05bf73a50c7c75f.
- **Task ID:** issue #1, audit sprint run 53262820179 artifact 18451333581, deficits lane Theorem C and referee next experiment 2.
- **Status:** proved quantitative counter-obstruction to local residue tests alone (not a counterexample to actual prime positions nor BadFamily). Pointwise existence at a constructed height for each sufficiently large P. No claim of a global cost improvement, Mur II/M2/M3/Ω closure or Lean certification.
- **Dependencies / primary sources:** sprint deficits.md Theorem B (with explicit correction (15)) and Theorem C, referee.md §2; arithmetic mark support (1) of structure.md. Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. **6** (1962), 64–94, p.69 Corollary 1 equations (3.5)–(3.6), p.70 (3.30), p.71 (3.32), [primary PDF](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf), reopened and equations checked (3.30 by screenshot). Below, binomial rectangle bound is rederived without a black-box Kővári–Sós–Turán input. No BV, EH, Hughes, Dickson/prime tuples, or new API call.

## 1. Audit of the new deficits proposal

Theorem B as initially stated for arbitrary S is false; the proposal itself later corrects to smooth S in (15), as the referee emphasizes. The rectangle argument in Theorem C is logically valid for smooth marked sets and yields simultaneous, not separate-witness, recurrence. Initial large-power deletion uses actual primality of positions. **However Steps 2–4 of the combined peeling require neither primality of labels nor a distribution estimate for primes**, once prime powers above T are absent. This matters for the referee's suggested extension test, which only uses residue tests over small primes. We construct actual q,r prime labels and smooth complements at a common N; all candidate positions are composite and evade every residue test below a polynomial cutoff. Consequently the combinatorial and local CRT constraints cannot alone force a pointwise positive mass debit.

We do not replace S by composite positions in any asserted theorem about BadFamily. The relaxation is deliberate only for a counter-obstruction to a proof using these constraints without further primality input.

## 2. Statement with fixed cutoff

Write L=log P, X=P^(5/3), H=P/L^4, T=P/L^12. For every fixed 0<sigma<1/2 put b=(sigma+1/2)/2. For every sufficiently large prime P there exists even N in [X,2X] and an actual marked set S of **distinct composite semiprimes** i∈[3,P], with

    |S| >= [log(b/sigma)/300672] P/L,                        (1)

such that each i has one marked factorization

    i = N-q r v,   P^.52 < q <= P^.54,
                   P^.85 < r <= P^.87,   v positive odd,

where q,r are ACTUAL primes, v<sqrt(P), and every prime power dividing N-i is <=T. Each i=p ell for ACTUAL distinct primes p,ell>P^sigma. Thus for every prime s<=P^sigma, s∤i, simultaneously on the whole S. The marks lie strictly inside cap-26 support and the eligible sector of deficits (34): P^(K-1)L^12 <= r <= T (K=log_P N). All labels are actual distinct integers, with q/r individually prime, and N-ar=i exactly with a=qv.

After deleting at most 2002 P/L^3 positions, a simultaneous core C⊆S enjoys the divisor multiplicities (13) and complete marked rectangles of Theorem C, with

    k=floor(.016 L/log L),  h>=ceil(P^.08/L^2).              (2)

For each surviving edge there is one rectangle containing it, same height N, same original positions and original cofactors. The small coordinate is a=qv in this subband; hence the rectangle has k distinct a=qv rows (all q distinct) and h distinct prime r columns, exactly the orientation of the referee's proposed CRT test. In particular |C| is bounded below by a positive constant (depending on sigma) times pi(P)-1. No candidate i in this core is prime. These are exact arithmetic counterfeit rows for the local tests, not a general arbitrary bipartite construction.

## 3. Quantitative counting of actual factorizations

For a<b positive fixed and aL large enough, Rosser–Schoenfeld (3.5)–(3.6), partial summation gives

    sum_{P^a < p <= P^b} 1/p
       >= log(b/a) - 1.25506/(a L).

Indeed the integral of pi(t)/t² over the interval is at least log(b/a) and the lower boundary contributes at worst -pi(P^a)/P^a. For q,r ranges of (1), at L>=1024 the sums are respectively at least .5 log(27/26) and .5 log(87/85). Use all odd v with qrv∈[X,3X/2]. The v interval has length X/(2qr); number of odd v is at least X/(4qr)-1 >= X/(8qr), because qr<=P^1.41 and X/(qr)>8. On that interval

    v <= 1.5 P^(5/3-1.37) < sqrt(P).

Thus each n=qrv has exactly two distinct high prime factors q,r in the indicated disjoint bands, uniquely determining q,r,v; no pair-counting overcount. If M denotes the set of such integers n, then

    |M| >= (X/32) log(27/26) log(87/85) >= X/37584.         (3)

For the rational lower constant use log(1+x)>=x/(1+x) at x=1/26 and x=2/85.

For any even height of the form N=n+i, i odd in [3,P], we have X<=N<=1.5X+P<=2X<=P^1.68 for L>=1024. The q,r exponent ranges and product [1.37,1.41] are within (1) of the structure lane. At L>=1024:

    r >= P^.85 >= 2 P^(2/3) L^12 >= (N/P)L^12;
    r <= P^.87 <= T;
    a=qv=n/r <= 1.5 P^(5/3-.85) <= T.

The inequalities at L=1024 follow directly from .183333... L>=12 log L+log 2 and .13 L>=12 log L; the a inequality follows from .183333... L>=12 log L+log 1.5, and thereafter the margins increase by differentiation. Prime q,r each occurs once in n and v<sqrt P<T. Thus *all* prime powers dividing n are <=T, not merely the two labels.

## 4. Candidate composite positions passing all polynomial-cutoff residue tests

Take every pair of primes

    P^sigma < p <= P^b,       P/(2p) < ell <= P/p.

For sufficiently large P, P/(2p)>p and ell>p; the pairs give distinct semiprime integers i∈(P/2,P]. In particular i is odd and has no prime divisor <=P^sigma. To count ell, set x=P/(2p). For log x>=5, Rosser–Schoenfeld (3.5)–(3.6) give

    pi(2x)-pi(x) >= x/log x * [2/(1+log 2/log x)-1.25506]
                 >= x/(2 log x) >= P/(4pL).

Together with the reciprocal-prime estimate of §3 the set I of such i satisfies

    |I| >= (P/(8 L)) log(b/sigma).

For any n∈M and i∈I put N=n+i. This counts pairs in the common height interval [X,2X]. Since N even, there are at most X possible heights. At each fixed N the map (n,i)→i is injective by n=N-i and uniqueness in (3). Pigeonhole gives some N with at least |M||I|/X distinct i, establishing (1). For example sigma=1/4 has b=3/8, giving constant log(3/2)/300672 > 10^-6. On every such edge i=N-ar is a genuine, specific odd composite integer in [3,P]; all are coprime to the product of every prime <=P^sigma.

All prime factors and individual positions here obey the indicated arithmetic equations, not merely exponent bin counts. Of course I is not the original odd-prime labels; the point is precisely that local residue tests cannot distinguish this mass from the prime-position requirement.

## 5. Explicit simultaneous rectangle peeling for this counterfeit

We give constants for the inherited combinatorial argument. Since P^5/3<=N<=P^1.68, take eps=8/25. Every occurring prime power is already <=T, so the initial sieve deletion in Theorem B is unnecessary. For each integer d<=T delete one position if its complement is divisible by d and there are fewer than ceil(P/(dL^4)) current such positions. Charging to one witnessing d, the first charge has <ceil(P/(dL^4)) positions available and later counts only decrease. Hence total divisor charges <= P(1+log T)/L^4 <=2P/L^3.

For marks n=a r with a,r<=T, partition positions into intervals of length H and factors into dyads [A,2A),[B,2B), A<=B. For each dyadic pair, partition axes into integer blocks of lengths U=ceil(H/B), V=ceil(H/A); U,V>=L^8, and V>=H/sqrt N>=P^.16/L^4. Here A<=sqrt N by AB<=n<=N. We may count full blocks even with overhang. An occupied block has some marked product n. Every other integer point in it differs in each coordinate by <H/B or H/A respectively, and lies below 3A or 3B (because AB>(N-P)/4 and H<<AB imply U<=A,V<=B). Its product displacement is at most 5H. For a fixed position interval and dyadic pair, all occupied block points thus lie in a product strip of width <=11H, a first coordinate between A and 3A. For each such coordinate at most 1+11H/A second coordinates occur, so total area <=3A(1+11H/A)<=36H since A<=T<=H. With fixed A, at most 5 dyadic B satisfy (N-P)/4<AB<=N. Over at most 1+L/log 2 A-dyads and 1+P/H position intervals, the full occupied block area is <=1000 PL.

In a block define k=floor(.016L/log L), h=ceil(sqrt V). If a graph on U,V vertices is K_{k,h}-free, count k-subsets of neighbors of each V-side vertex:

    sum_{j=1}^V binom(d_j,k) <= (h-1) binom(U,k).

Use binom(d,k)>=(d-k+1)_+^k/k!, then Jensen to obtain E<= (k-1)V+(h-1)^(1/k) U V^(1-1/k). For L>=1024, k>=2, log V>=.128L, and (k-1)/U<=L^-4. Also (h-1)/V<=1/sqrt V; since k<=.016L/log L, the second normalized term is <=L^-4. Hence at most 2UV/L^4 edges in a rectangle-free block.

Delete any marked edge not in a surviving such rectangle, interleaving divisor deletions. For a fixed block, the graph consisting only of rectangle-charged edges is rectangle-free: the earliest deleted edge of an alleged complete rectangle would have had every other edge present. Total rectangle charges <=2000P/L^3. Together the two charges prove the claimed <=2002P/L^3. At stopping h>=P^.08/L²; every surviving position has all divisor incidences required by (13), hence internally shared prime powers. No use of primality of i in this proof.

Here a<r (since a=n/r<=1.5 P^(5/3-.85)<P^.85 for L>=1024), so k rows a and h prime columns r. Distinct a in one block differ by <H/R where the r band starts at R≥P^.85/2. This is <sqrt P, whereas two different a=qv with same q differ by at least q>sqrt P. Hence q labels in the rectangle are distinct. All marks remain actual original products, and the positional identities (37)–(39) hold exactly. Each i remains composite and P^sigma-rough. In particular any CRT count of allowable columns for all tested primes s<=P^sigma, when applied to this rectangle (regardless of worst-case row residue concentration), must permit the guaranteed number of columns. It need not apply to an arbitrary row set; the construction selects such a set adaptively at the same N.

## 6. Moving cutoff near the square-root boundary

A sharpened non-macroscopic version permits a cutoff nearly sqrt P. For any fixed A0>0 define z=sqrt P/L^A0. In §4 replace the p band by z<p<=sqrt P/2, retaining ell∈(P/(2p),P/p]. Uniqueness holds (ell>p), and all i have both prime factors >z. For sufficiently large P,

    sum_{z<p<=sqrt P/2}1/p >= log[(.5 L-log2)/(.5 L-A0 log L)]
                               -1.25506/(.5 L-A0 log L)
                           >= A0 log L/(2 L).

For the final inequality use .5L-A0log L>=.25L, A0log L>=2log2, log ratio >=(A0log L-log2)/(.5L-log2)>=A0log L/L, and A0log L>=10.041. The same ell estimate gives |I|>=A0 P log L/(8 L²), and after averaging as above some N has |S|>=A0 P log L/(300672 L²). Since log L * L→∞, the 2002P/L³ peeling cost is smaller than half this count eventually. It follows that nonempty actual complete rectangles of (2) exist even with all their composite labels passing every prime test <=sqrt P/L^A0. This variant gives only o(m)-scale guaranteed mass (a lower bound, not an upper bound); do not use it to certify a macroscopic counterfeit.

For comparison, taking all i coprime to Q=product_{p<=L/10}p (not all composite) gives |I|>=P/(16 log(L/10)): Rosser–Schoenfeld (3.32) Q<=P^.101624, (3.30) Q/phi(Q)<=4 log(L/10) at L>=1024, and count complete CRT periods. Then some N has >=P/[601344 log(L/10)] distinct smooth marked candidates. This overdense variant is weaker in cutoff and may include genuine prime labels; the polynomial-cutoff composite construction above is the relevant obstruction.

## 7. Finite check and first unsupported estimate

Companion goldbach_sieve0707_check.py gives a small exact arithmetic example at P=1,000,003, N=10,296,195,030, with cutoff floor(P^(1/4))=31:
- rows a1=81779=1543*53, a2=81781=1669*49;
- prime columns r1=125897,r2=125899;
- corresponding positions 464267=199*2333, 300709=83*3623, 212473=179*1187, 48911=59*829.

All q,r are prime, q/r are in their exact exponent bands, positions distinct and odd, both factors of every position exceed 31, N in the stated exponent sector, marked products smooth below P. It checks 2,131,390 distinct n over the specified construction band (56 possible q, 3362 possible r), without a repeated factorization. This finite example only illustrates the residue counterfeit: it is much below the astronomical threshold needed for T,H and the asymptotic rectangle guarantee; no assertion those hold at this P.

**First unsupported estimate / next action.** One must distinguish genuinely prime i from composite semiprimes of the same arithmetic geometry. Specifically, a uniform mass debit on prime positions surviving the extendable-mark property needs an actual primality-sensitive analytic bound or sieve beyond the roughness-only tests; for every fixed sigma<1/2 the tests through P^sigma, even combined with exact q,r labels, full internal B2 recurrence, C rectangles, and common-height cofactor/position identities, are compatible with positive mass of composite counterfeit positions. A residue test up to sqrt(P) would of course forbid these composites, but a uniform analytic estimate at that cutoff is precisely not justified by combinatorial CRT counts. No arithmetic obstruction to *genuine* prime-position rectangles has been proved. No inference about all other positions at the same N; S is not a BadFamily. No Lean executable available locally; finite algebra/CRT sums could be formalized separately, not the analytic assertions. No paid API calls, reruns, main or workflow changes.
