> Coordinator audit: the full-band prime-label rectangle sieve of 2027-01-02 (wallii-prime-label-rectangle-sieve-20270102.md) already proves the same log-power ceiling, including small labels. Accordingly this is an independent rederivation, a refined explicit local factor W_N and a direct connection to the latest rank-one packing, NOT a new five-log improvement over the best previous result. The comparison in the note is only with cycle19's deterministic no-primality ceiling.

# Mur II — genuine prime rank-one rectangle ceiling: five logarithmic powers saved

- **Author/lane:** ChatGPT arithmetic specialist, PI Idriss Olivier Bado, 2027-01-02 cycle20.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR121 596198640e99c1054fdcea568482736393e82f20.
- **Task ID:** issue #1 / synchronized small-mark branch, rank-one grids.
- **Status:** proved paper uniform upper bound and exact finite sieve lemma; conditional consequence for prior packing; no closure, no effective numerical P0, no local Lean.
- **Dependencies:** wallii-arith-cycle19-20270102.md (rectangle-count to weighted grid size), wallii-synchronized-rough-growing-grids-20270102.md (packing); PNT and Mertens only. Selberg finite square proved directly below, no moving-target AP theorem.

## Statement

For P prime, P^(5/3)<=N<=P^(42/25) even, L=log P, U=P/L^5, x>=.90 fixed, let R'_x count unordered q1<q2 in [P^x,U], u1<u2 positive odd integers, q1,q2 prime, and all four labels N-q_a u_j prime in (P^.03,P]. Define W_N=prod_(p|N,p>=5)(1+2/(p+1)). Then uniformly

    R'_x << P^3 W_N^2/(N L^5) << P^3 (log L)^4/(N L^5).         (1)

The constant can be taken uniform in x>=.90. Previous cycle19 deterministic rectangle ceiling O(P^3/N) did not use primality of labels. This is a five-log improvement (with a loglog fourth-power loss) and applies to actual rank-one grids after negligible deletion. No claimed parity lower bound.

## Finite three-root sieve, all coefficients allowed

Fix u=u1<v=u2. Any q of interest belongs to an interval I of length at most H=P/u. The three forms are q, N-u q, N-v q. Put z=floor(P^.03), restrict sieve primes to 5<=p<=z. If p|N and p|uv, one reflected form is identically divisible by p, so no prime solution with labels >z. Otherwise define nu(p) as the number of forbidden roots of q(N-u q)(N-v q) modulo p. Then 1<=nu<=3, nu=1 for p|N, and nu=3 outside p|Nuv(v-u). These statements follow by inverting nonzero coefficients modulo p; when p divides a coefficient but not N, that form is a nonzero constant. For squarefree d supported on the available primes, CRT gives nu(d)=prod nu(p) distinct forbidden residue combinations and the count satisfying the congruence d|q(N-uq)(N-vq) differs from |I| nu(d)/d by at most nu(d), even for a clipped interval.

With D the squarefree divisors supported by these primes and bounded by z, let f(d)=nu(d)/d, g(p)=f(p)/(1-f(p)), g multiplicative, G=sum_(d in D)g(d). The exact nonnegative Selberg square bound is

    #sifted <= H/G + z^6.                                     (2)

For proof put h(d)=1/g(d), Y_k=sum_(d in D,k|d) lambda_d f(d). Multiplicative identity f([d,e])=f(d) f(e) sum_(k|gcd(d,e))h(k) diagonalizes the main quadratic form to sum h(k)Y_k^2. Set Y_k=mu(k)g(k)/G. Divisor inversion gives lambda_d f(d)=mu(d) sum_(k in D,d|k)g(k)/G. In particular lambda_1=1, quadratic value 1/G, |lambda_d|<=g(d)/f(d)=prod_(p|d)(1-nu(p)/p)^(-1)<= (5/2)^omega(d). For a sifted q the square of the divisor sum is 1; otherwise nonnegative. The total absolute termwise CRT error is <=sum_(d,e in D)|lambda_d lambda_e|nu([d,e]) <= (sum_(d<=z)(15/2)^omega(d)1_D(d))^2 <= (sum_(d<=z)d^2)^2<=z^6, since every prime divisor >=5. Thus (2) is finite, explicit and needs no cancellation. Primes q and both labels >P^.03 all lie in the sifted set.

## Uniform denominator and averaging discriminant losses

Use y=z^(1/12). On all squarefree products of p in [5,y], put nonnegative weights prod_(p|d)nu(p)/p. Their sum is Z=prod_(5<=p<=y)(1+nu(p)/p). Normalize by Z. Under this finite probability, E(log d)=sum [nu(p)/(p+nu(p))] log p<=3(log y+O(1)), by first Mertens theorem. For sufficiently large z this is <=(log z)/2, hence at least half of Z occurs on d<=z by Markov. Since g(p)>=nu(p)/p, G>=Z/2. By second Mertens theorem and sum 1/p^2<infty, prod_(5<=p<=y)(1+3/p) >> log^3 y >> L^3.

Define W(n)=prod_(p|n,p>=5)(1+3/p). For p|N, the factor lost from the full three-root product is exactly (1+3/p)/(1+1/p)=1+2/(p+1). For p not dividing N but dividing uv(v-u), loss <=1+3/p. Thus

    G >> L^3/[W_N W(u) W(v) W(v-u)].

The power slack for the error is strict: if the interval is nonempty and q>=P^.90, then u<=N/P^.90, hence H=P/u>=P^(1+.90-1.68)=P^.22. Since z^6<=P^.18, z^6=o(H/L^3) uniformly. Equations (2) and preceding bound give

    C(u,v):=# qualifying q << (P/u) L^-3 W_N W(u)W(v)W(v-u).     (3)

For any X>=1, sum_(n<=X) W(n)^6 << X, uniformly. Indeed expand W(n)^6=sum_(d|n) a(d) with a(p)=(1+3/p)^6-1=O(1/p), a squarefree multiplicative, nonnegative, supported p>=5. Sum divisors and use floor(X/d)<=X/d to obtain upper X prod_p(1+a(p)/p)<infty times X. This is the mechanism to remove all growing factors associated with the variable discriminants.

For u in a dyad [V,2V), any admissible v=u+b satisfies 1<=b<=B:=floor(2PV/(N-P)), by q u>=N-P, q v<=N-3. If B=0 no pair; otherwise B<=V for large P. Over this entire rectangle of integer u,b (ignore odd restrictions), Hölder with exponents (3,3,3) gives

    sum_(u,b) W(u)^2 W(u+b)^2 W(b)^2 << V B.

For first and third factors use moment bound on u<=2V or b<=B and multiplicity B or <=2V respectively. For middle factor u+b<=3V, multiplicity <=B for each fixed sum, so its cube sum is O(VB) too. For each pair (u,v) the number of rectangles is at most C(u,v)^2/2. By (3), dyadic rectangle count

    << (P/V)^2 L^-6 W_N^2 VB << P^3 W_N^2/[(N-P)L^6].

Sum over O(L) dyads (u<=N), using N-P~N. This proves first bound (1). Finally Mertens on p<=L yields prod_(p<=L)(1+2/(p+1)) << (log L)^2; for p|N and p>L, sum 1/p<=log N/(L log L)<=1.68/log L, thus W_N<< (log L)^2 uniformly. This proves second bound (1).

## Consequence for earlier rank-one packing

In row-disjoint k-column genuine grids (fixed k>=2), discard the q-row if one of its labels is <=P^.03. Across all grids this deletes <=k P^.03 labels, o(m); remaining actual labels all >z. Let E=sum kB_j>=delta m after deletion (fixed delta>0), B_j remaining high-prime rows. As in cycle19, row-disjointness ensures that their rectangles are distinct, and sum k B_j(B_j-1)<=4R'_x/(k-1). Hence their size weighted by labels has upper average

    1 + O_(delta,k)(P^(2-K) W_N^2/L^4)
    <= 1 + O_(delta,k)(P^(2-K)(log L)^4/L^4).

Compared to previous O(P^(2-K)L), this saves L^5/(log L)^4. But the cycle19 guaranteed rank-one exponents .082 at x=.90 and .262 at x=.99 are still below 2-K >= .32. No fixed positive lower density in those bands is ensured, and the larger-prime-mark and nonrank-one branches are separate. A logarithmic saving alone cannot bridge the exponent gap. Need a power-saving bound or much larger packed grids (or a different proof). This is the first unresolved lock.

## Bibliography, checks and scope

Tao, 254A Notes 1: Elementary multiplicative number theory, Nov 23 2014, first Mertens theorem (23), proof lines 245–252 and second Mertens theorem 15 lines 255–289, primary notes https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ . Reopened primary proof. Only these ordinary full-prime sums (and ordinary PNT for m~P/L) are used; no character or reflected prime distribution. Local CRT and Selberg square, including moving N/coefficient uniformity, proved here. Related earlier one-root diagonalization in chatgpt-2026-12-29-wall-II-BV-product-slabs.md §2; new here: three linear forms grouped by a common u pair, averaged discriminant loss and rank-one rectangle count. This is not an imported assertion of higher-dimensional asymptotic prime counts.

Companion goldbach_arith20_check.py executed: 423 exact nondegenerate finite systems (rational weights, diagonal energy, CRT-error upper bound); 77 identically obstructed systems discarded; previous finite genuine rank-one counterexample checked. Numerical tests not asymptotic proof. Lean/lake unavailable locally. No claim regarding Type II, Hughes, Lemma Ω, or Goldbach closure, no paid calls/rerun/push by this lane.
