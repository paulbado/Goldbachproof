# Mur II. A packing bound across arbitrary translates from close height pairs

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic concentration of exceptional heights across ranks
- **Status:** proposed proof for independent audit. No prescribed-height exclusion, numerical P0 or closure of Lemma Omega.
- **Assumptions:** [Akbary–Hambrook, Corollary 1.4 (1.3), p.3](https://arxiv.org/pdf/1309.2730) with the least prime cutoff, ordinary PNT (e.g. modulus one in the unconditional Siegel–Walfisz display preceding (1.1) of [Dey–Savalia, p.1](https://arxiv.org/pdf/2301.12669)), partial summation, elementary divisor bound and Parseval.
- **Dependencies:** [#85 sparse-rank](https://github.com/paulbado/Goldbachproof/blob/bf9fc93ba010f401813363a0e121000b555ed5c2/research/proposals/chatgpt-2026-12-23-sparse-rank.md) §§1,2,4 for elementary sampling, small primes and the label sieve. Compare [grouped-rank](https://github.com/paulbado/Goldbachproof/blob/bf9fc93ba010f401813363a0e121000b555ed5c2/research/proposals/chatgpt-2026-12-23-grouped-rank.md). We replace the counting of residue-class arcs by a weighted Fejér integral. No assumption on the AP2 or AP3 proposals or H++.

## Statement

Let P tend to infinity through primes, L=log P, K=5/3, X=P^K. For even integers N in [X,2X] set

    V(N) = #{odd primes l<=P with a prime q>P dividing N-l}.

Let w_N be any nonnegative probability weights on these heights. Define

    A = sum_N w_N²,      B = sum_(0<|N-M|<=P) w_N w_M,

with ordered pairs in B. For any line of the table, under

    A <= P^(-m) L^(-6),       B <= P^(r-m),                             (1)

the weighted mean of V is at least b P/L for all sufficiently large P, uniformly in the weights.

| m | r | b |
|---|---|---|
| 2/3 | .380 | .0015 |
| .700 | .455 | .0053 |
| .750 | .540 | .0044 |
| .800 | .620 | .0115 |

There is no common step or residue hypothesis. In particular take the set E of **all** heights in this block with V(N)<=.0014 P/L. For any partition of the height axis into consecutive half-open intervals I of length P,

    sum_I min(#(E intersect I), floor(P^.38)) < P^(2/3) L^6.             (2)

Thus, apart from fewer than P^(2/3) L^6 individual points, all of E is confined to at most (1+o(1)) P^(43/150) L^6 intervals of length P. This also bounds the number of exceptional heights in the union of any floor(P^.38) residue classes modulo any integer >=P, even with the classes selected after observing E. More generally, choose a different set of up to floor(P^.38) exceptions in **each** interval. It is the total selected count that is bounded. In a single rank with step comparable to P the exponent .658 of #85 is stronger. Summing #85 over P^.38 residues would instead give exponent 1.038.

## Proof or derivation

### 1. The weighted discrepancy

Use e(x)=exp(2 pi i x) and F(x)=sum_N w_N e(Nx). For any set of primes in a clipped dyad Q<q<=2Q with sqrt(P)<Q<=P, let R_d be the difference between the following two quantities for d<=Z<=sqrt P:

    sum_N w_N sum_q log(q) #{1<=l<=P : d|l, q|N-l},
    (P/d) sum_q log(q)/q.

Here labels are positive integers. We claim

    sum_(d<=Z) |R_d| << P^o(1) [ Z + sqrt((X+Q²) Z (Z A+B)) ].           (3)

The bound holds with any fixed powers of the divisor function on the left. The diagonal costs ZA inside the last parenthesis. The off-diagonal costs B only once.

For use below, the reduced fractions j/q with 1<=j<q have spacing >=1/(4Q²) on the circle. A polynomial G of frequencies of absolute size <=U, U>=1, satisfies

    sum_(q,j) |G(j/q)|² << (U+Q²) integral |G|².                        (4)

Indeed use intervals of length 1/U around the samples, with overlap O(1+Q²/U). Bound each value by the mean of the squared modulus plus the integral of 2|G G'|, then use Cauchy and Parseval.

Let J=floor(P/d). The unnormalized geometric sum has the majorant

    |sum_(i=1 to J) e(ix)| <= 16 sum_(H dyadic,1<=H<=J) K_H(x),
    K_H(x)=|sum_(0<=i<H) e(ix)|²/H.

For ||x||<=1/4 take the largest dyadic H<=min(J,1/(4||x||)), with the obvious convention at zero. Then K_H>=4H/pi² by the sine formula. The geometric sum is at most min(J,1/(2||x||)), so the constant suffices. Else use H=1. The kernels have integral one.

In the Fourier expansion of R_d the zero frequency costs O(1) by PNT. For each nonzero frequency x=j/q the absolute contribution is bounded by (16 log(2Q)/Q) times the sum of |F(x)| K_H(dx). Apply Cauchy over d,H,q,j with one kernel in each squared sum. By (4) with U=P, the first sum of kernels is O(Z L Q²). In the second sum apply (4) at U=3X to the polynomial

    F(x) H^(-1/2) sum_(0<=i<H) e(i d x).

Its degree is at most 2X+P. By orthogonality the integral of its square modulus is exactly

    A + sum_(N!=M, d|(N-M)) w_N w_M (1-|N-M|/(dH))_+ .              (5)

Because dH<=P, each distinct close pair is charged at most O(L tau(|N-M|)) times across **all** d,H. Nonnegativity allows us to discard the triangular weight. The second sum is therefore at most P^o(1) (X+Q²)(ZA+B). Combining proves (3). Crucially no estimate of tau at zero is made. Distinct indices with the same height have to be merged into one w_N first.

### 2. Exact mass through the lower cutoff

Fix a small positive s<.001 and put a=(1+m)/2, theta=a-s. Through sqrt P the first powers of prime divisors of all N-l with odd prime l<=P cost at most (.5+o(1))P pointwise, by #85 §2. To spell out the application, take x=P, Q1=L^10, Q=sqrt(P)/L^10 in Akbary–Hambrook. On prime moduli above Q1 through Q the sum of maximal reduced-residue count errors is o(P/L) by (1.3), since the terms before the L^(9/2) loss are O(P/L^10+P^(11/12)+P^(5/6)L). The main term follows by weighted prime Mertens. The two omitted strips cost o(P) by the elementary reduced-class upper bound O(P/(phi(q)L)) from #85 §4. Primes dividing N allow only l=q and their total cost is O(L).

Above sqrt P denote by G the sum of e(-l x) over the odd prime labels and put n=G(0). The centered first-power log sum on a dyad is

    sum_(q,j) (log q/q) G(j/q) F(j/q).

By (4) twice and Cauchy its absolute value is O(L sqrt(n (X+Q²) A)). For Q<=P^theta, X<=P^(1+m) and n<<P/L, so even the sum of O(L) such errors is O(P/L^(3/2)) under (1). This is the reason for retaining logarithms at m=2/3. By PNT and partial summation the weighted mean log mass through P^theta is at most (theta+o(1))P.

### 3. Sieve on the remainder

For theta<=t=log Q/L<=1 put

    f=1+m/2-t,     lambda=min(f,2f-r)-3s,    Z=P^lambda.

Here lambda is positive and <=.5. In the squared cost in (3), X+Q²<=2P^(2t+2s) since a>=K/2. The two exponents are bounded by

    2t+2s+2lambda-m <= 2-4s,     2t+2s+lambda+r-m <= 2-s.

Thus the absolute remainder sum saves a power of P. Apply the elementary Selberg square in #85 §4 to the integer labels with cutoff sqrt Z. In brief the main quadratic form for divisor coefficients c_b on squarefree b<=sqrt Z equals sum_j phi(j) (sum_(j|b) c_b/b)². Setting the inner sums to mu(j)/(phi(j)G0) with G0=sum_(j<=sqrt Z) mu(j)²/phi(j) gives c_1=1, |c_b|<=b/phi(b) by inversion. Grouping harmonic terms by radicals gives G0>=log(sqrt Z). The lcm multiplicities and coefficient bounds cost only fixed divisor powers in (3). Small prime labels through sqrt Z contribute O(sqrt Z L) by the row log bound. PNT now gives at most

    (2 log 2/lambda+o(1)) P/L

for each dyad including the last clipped one. Higher prime powers contribute o(P) even pointwise. For powers through sqrt P use the same progression bound as above and convergence of the weighted reciprocal series for exponents >=2. Above sqrt P use P/q^j+1, summing the first term by the convergent tail and the ones by O(sqrt(2X) L²)=o(P). Primes dividing N are again negligible.

Sum the dyads, take the large P limit and then s down to zero. The total supported log mass divided by P is bounded above in the limit by

    C=a+integral_a^1 2 dt/min(f,2f-r)
     =a+2 log(.5/r)+log(r/(m-r))     if r<=.5,
     =a+log((1-r)/(m-r))              if r>=.5.

Indeed f decreases from .5 to m/2 and every listed r exceeds m/2. The companion uses the positive series for log with geometric tail to verify K-C>K b+.00004 for every line. The total row log mass divided by P is K+o(1) and bases above P cost at most (K+o(1))L per witness row. This proves the claimed mean bound.

### 4. Packing and obstruction

If (2) fails choose exactly the capped number of exceptions from each interval and use uniform weights on the selected set of size M. Every selected height has at most 3 floor(P^.38) selected neighbors at distance <=P. Thus A=1/M and B<=3 P^.38/M satisfy (1) for large P, a contradiction. The same argument works with the other rows of the table and any strictly smaller witness threshold. In particular the first line is a bound on the entire block after truncating local multiplicities. No assumption that different intervals use consistent translates is required.

## First unsupported estimate / gaps

A dense set of M distinct heights inside one interval of length P has B=1-1/M with equal weights. The off-diagonal part of (3) then only gives a level below 2-2t, collapsing at t=1. The missing step is a saving on these close pairs or a separate restriction on the heights inside the high-occupancy intervals. Concentration does not exclude a single exceptional height.

## Quantitative gain (or quantified obstruction)

At m=2/3, r=.38 the cost is <1.664059. This yields the exponent 43/150 for the number of intervals with at least P^.38 exceptions, allowing the logarithmic factor in (2). At m=.8, r=.62 the same exponent for the heavy intervals decreases to .18 for a larger occupancy threshold and tolerates .0115 witnesses in normalized units. Neither is an absolute exceptional count without the cap.

## Next action

Retain cancellation in the contribution of nonzero close differences. In (5), an upper bound uniform over all height pairs individually need not improve the average over d. The companion tests 48,000 kernel inequalities and 120 weighted identities, and scans 41,823 heights for nine primes. The smallest scaled witness count observed was about .34834 at P=29, N=380. Lean treats only finite inequalities. No finite verification supports an inference of uniform asymptotics.
