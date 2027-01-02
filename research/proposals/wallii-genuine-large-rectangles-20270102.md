# Mur II — positive-density genuine-prime rectangular cores, including polynomial mixed differences

- Lane: ChatGPT harmonic/transfer/referee, PI Idriss Olivier Bado; 2027-01-02 08 cycle.
- Source: PR #121 ef1efa5beda8281d19b568fa9dd79fc4650d6299, `wallii-composite-rectangle-20270102.md` and `wallii-small-mixed-differences-20270102.md`; sprint 53262820179 deficits theorem B (corrected smooth case) and C.
- Status: unconditional elementary quantitative counter-obstruction with **genuine prime positions**, uniform for each sufficiently large P in the precise height-proportion sense below. No assertion of a BadFamily, no Lean certification, no Goldbach closure. This is different from the previous semiprime (pseudoprime-position) countermodel and from the previous upper bounds on C4.
- Primary source: J. B. Rosser and L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, p.69 Cor.1 (3.5)–(3.6), https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=6 ; reopened equations in primary PDF. Uses only their explicit pi bounds, elementary averaging and elementary K_{k,h} counting re-derived below. No unproved prime-distribution result, no heuristics.

## 1. New statement

Let P be prime, L=log P>=10^6, X=P^(5/3), m=pi(P)-1, T=P/L^12, H=P/L^4. Among the even integer heights N in [X,2X], at least 1/60 of them have a subset C of at least m/61 distinct **odd prime positions** i<=P with factorizations

    N-i=qrv=ar, a=qv, q,r prime,
    P^.501<q<=P^.647, P^.680<r<=P^.913,
    P^1.295<qr<=P^1.414, v positive odd,
    a,r<=T, every prime power dividing N-i <=T.

The marks on C can simultaneously be made divisor-shared in the precise sense: for every integer d<=T dividing the complement of any i∈C, at least ceil(P/(dL^4)) rows in C have d dividing their complements. Moreover each marked edge (a,r) lies in a complete genuine marked rectangle within one position interval of width H (allowing large/small axes transposed), of side sizes k=floor(.016 L/log L) and h>=ceil(P^.08/L²), with all marks in C.

**Polynomial mixed difference.** Every retained prime position lies in an actual 2x2 rectangle whose mixed difference D=|(a'-a)(r'-r)| satisfies D >= P^.079. More quantitatively there are at least

    |C| k ceil(P^.08/L²)/16

distinct unordered 2x2 rectangles entirely in C with D>=P^.079. Thus the unconditional uniform assertion that o(m) distinct prime positions have extendable eligible marks in such rectangles, even after insisting on polynomially large D and simultaneous shared-divisor recurrence, is false. The counter-obstruction addresses the unsolved intermediate/large-determinant sector of the thin mixed-difference note. It does NOT disprove a bound conditional on BadFamily, or a cap larger than this positive fraction, or the earlier legitimate upper estimates for rectangle count.

## 2. Explicit arithmetic supply

Write exponents in thousandths. Partition u in [501,647] into intervals (A,B] of step 5, last interval truncated at 647. For each use t in (C,D] with C=max(680,1295−A), D=min(913,1414−B). These are 30 nonempty disjoint rectangles on the q axis, inside cap-26 support and strict in the lower product bound. Each prime sum obeys for 0<a<b≤1 and P^a≥17:

    sum_{P^a<p<=P^b} 1/p >= log(b/a) - 1.25506/(aL).

By Abel summation the integral term pi(t)/t² is at least integral dt/(t log t) by Rosser–Schoenfeld (3.5), the upper endpoint is nonnegative, and the lower endpoint costs at most (3.6). Applying log(b/a)>= (b−a)/b, each one-variable error is <=3/L (smallest a≥.501). The exact rational grid sum

    R = sum_{30 strips} ((B-A)/B)((D-C)/D)
      = .033746130407... > 337/10000

is certified by the companion integer-rational script. All factors exceed 3/L and are less than 1. Hence, for the union Q of the 30 prime-pair rectangles,

    S = sum_{(q,r)∈Q} 1/(qr) >= R−180/L > .0335.

For each (q,r)∈Q take all positive odd v satisfying X+P <= qrv <= 2X−P. There are at least (X−2P)/(2qr)−1 such v. Since 1<v<=2P^(5/3−1.295)<sqrt(P), the pair q,r is recovered uniquely as the two high prime factors of n=qrv, in disjoint bands, so these products n are all distinct. Let M be their set. The number of prime pairs is at most P^(.647+.913)=P^1.56, whence

    |M| >= (X−2P) S/2 − P^1.56.

For every n∈M and odd prime i<=P, N=n+i is even and X<=N<=2X. For each N, a prime position i can be counted at most once, by uniqueness of n and mark. Thus summing the actual marked row counts M_N over the even heights J gives exactly |M|m. Since J<=X/2+1,

    (1/J) sum_N M_N/m >= ((X−2P)/(X+2)) .0335 − 2P^1.56/(X+2) >= 1/30.

For example at L>=10^6 the two losses (2P+2)/X and 2P^1.56/X are each <1/10000, giving .03339665>1/30; monotonic thereafter. Since 0<=M_N<=m, if fraction f of heights have M_N>=m/60, then 1/30<=f+(1−f)/60, so f>=1/59>1/60. This is a positive-proportion statement about actual heights, not just a forced singleton height.

All these marks are smooth in the required sense: r<=P^.913<=T, a<=2P^(5/3−.680)<=T, and q,r do not divide v, so each prime power in v is <=v<sqrt(P)<=T. The bound 2P^(5/3−.680)<=T is equivalent to (1+.680−5/3)L>=12 log L+log 2, valid at L>=10^6 by monotonicity. Also N<=2X<=P^1.68. Prime i is genuine (unlike the preceding counterfeit with composite i); no primality approximation is used.

## 3. Shared core and exact rectangle deletion

Take any height with M_N>=m/60 and the actual marked set S_N just constructed. Delete a position whenever a divisor d<=T of its complement has fewer than ceil(P/(dL^4)) such positions remaining. Charge to one witnessing d. When first charged, the available count is <P/(dL^4), and subsequent counts decrease; summing gives <=P(1+log T)/L^4<=2P/L³ charges. Divisors include all prime powers, but there is no large-power correction here, since smoothness was established.

Interleave a rectangle deletion: divide i into intervals of length H, factor coordinates a,r into dyads [A,2A),[B,2B), orient by A<=B, then full integer blocks of side lengths U=ceil(H/B), V=ceil(H/A). For equal dyads orient a first. If orientations share a given ordered dyadic pair, use their union in the corresponding integer grid; each edge has exactly one prime coordinate and one composite coordinate (v>1), so a complete rectangle with both sides >=2 necessarily has all rows of the same type and all columns of the opposite type. Thus its genuine prime column interpretation is unchanged. Each mark is a distinct edge, and all its products/positions are distinct. We have A<=sqrt N, U,V>=L^8 and V>=P^.16/L^4. In an occupied block any point lies within 5H in product of its marked point: coordinate displacements are <H/B and <H/A and all block points have coordinates <=3A,3B (use AB>(N−P)/4≫H). For fixed position interval and dyadic pair all full occupied blocks thus lie in a product strip of width <=11H. Their total lattice area is <=3A(1+11H/A)<=36H since A<=T<=H. For each A there are at most 5 B dyads because (N−P)/4<AB<=N. Sum over <=1+L/log 2 A-dyads and <=1+P/H position intervals: full occupied block area <=1000 PL.

For each block set k=floor(.016L/log L), h=ceil(sqrt V). The size k is fixed independent of block, and h>=ceil(P^.08/L²). A K_{k,h}-free graph in the integer block has count E bounded by counting k-subsets of neighbors of V-side vertices:

    sum_{j=1}^V binom(d_j,k) <= (h−1) binom(U,k)
    implies E <= (k−1)V+(h−1)^(1/k) U V^(1−1/k).

Indeed binom(d,k)>=(d−k+1)_+^k/k! and Jensen yield this. Normalize by UV. First term <=L^-4 since U>=L^8; second <=V^(-1/(2k))<=L^-4 since log V>=.128L at L>=1024. Delete any edge not in a surviving K_{k,h} and charge that edge as a rectangle charge. In each block the subgraph consisting of rectangle-charged edges is K_{k,h}-free: the earliest deleted edge of a putative rectangle would have all other rectangle edges present at its deletion, contradiction. Hence <=2000P/L³ rectangle charges total.

At termination, interleaved costs are <=2002P/L³. Since m>=P/(2L) from (3.5) at the indicated P, loss <=4004m/L² < m/(60*61), so |C|>=m/61. Every survivor has the claimed shared divisor recurrence and a genuine marked rectangle. No property beyond smoothness is required; this is why the previous local-composite counter-obstruction's peeling applies now to the true-prime set. The operations are deterministic for each given N; only the selection of a positive proportion of N came from exact counting.

## 4. Large mixed differences without additional sieving

For any e=(a,r) in C choose one of its surviving K_{k,h}; the k and h odd values in each coordinate are distinct. If k>=8, among k sorted rows, at least k/2 lie at rank distance >=floor(k/4) from the given row: there are at most 2 floor(k/4)−1 at smaller distance. Each such row lies at integer distance >=2 floor(k/4)>=k/4. The h analogous values give >=h/2 choices at distance >=h/4. Choosing any such pair creates a valid 2x2, with D>=kh/16. Using k>=.008L/log L and h>=P^.08/L² gives

    D >= .0005 P^.08/(L log L) >= P^.079,

where the last inequality follows from .001 L >= log(2000 L log L), valid and increasing in margin at L>=10^6. This argument also works if the h-side is the a-axis. Each marked edge has >=k h/4 such rectangles; any unordered rectangle has exactly four edges and is counted at most four times. Hence the asserted lower count. No equilibrium or independence assumption.

The earlier thin mixed estimate (A) can further remove every label of every D<=L^(4−eta) rectangle, at cost o(m), followed by re-peeling (for fixed eta>0). The polynomial-large witnesses above do not need this step or its nonnumeric implicit threshold. This is not a contradiction to that thin-D estimate or the full-band upper C_PR: the new lower count is of order >=P^1.08 divided by logarithms, while full-band upper scale is P^1.32–P^1.333 divided by logarithms. The main point is that *label mass* in actual large-D extendable rectangles is positive, rather than that total rectangles contradict a count upper bound.

## 5. First unsupported step and coverage

The new theorem excludes an attempted unconditional o(m) label bound for genuine prime positions with eligible marks, even with exact divisor sharing and polynomial-mixed-difference rectangles. It is a strengthening of the previous local-residue counterfeit obstruction: we actually exploit primality, and the existence of a positive mass is not hypothetical or a generic graph.

It does **not** show that any of these heights is a BadFamily: unmarked prime positions can have private prime powers, N may have a Goldbach representation, and no saturation statement on all rows is claimed. A uniform upper cap specifically under BadFamily, or a quantitative *joint* deficit comparing this mass to other simultaneous sectors, is still unresolved. The count also does not obstruct a uniform upper bound of, e.g., .1m. Next derive a saturation-sensitive inequality involving the unmarked complement (not merely local rectangle incidence). No new API calls; no workflow modifications. No local Lean executable; paper proof and finite diagnostics only. Prior primary source was used for explicit prime-counting bounds, not for a hidden distribution theorem. The companion script verifies the rational grid threshold, exact product uniqueness and height averaging at a small P, and actual small rectangles; it is not an asymptotic certificate.

Test output (2027-01-02):
- 30 exact rational grid cells, R=0.03374613040720359; R−180/10^6>0.0335 verified by Fraction.
- P=1009: 1,458 distinct marker products, 168 odd prime positions, 244,944 exact product/label height pairs, maximum 17 positions at a height. No repeated owner or pair-count discrepancy.
- P=100003: 80 sampled even heights, 26,803 genuine marked edges and one genuine rectangle, N=226545246, a=31403,b=31405,r=7211,s=7213, labels 83791,20981,98213,35407, mixed D=4. All exact prime and product checks passed. The example is far below the theorem's effective peeling threshold.
- Rank-distance check for k=8,...,128 on evenly spaced odd values passed; arbitrary gaps of at least two can only increase distances.
