# Mur II. Removing the assumed ceiling at 9.70 and retaining a positive fraction of witnesses

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#101 at d26593e](https://github.com/paulbado/Goldbachproof/tree/d26593e129e6437ec6ecf870828d40913db2cdc4)
- **Task ID:** issue #1, deterministic complementary band with no a priori ceiling
- **Status:** proposed analytic proof for independent review. All starting thresholds are asymptotic. No proof of Wall II.
- **Assumptions:** Matveev in the real rational case as in [Bugeaud–Mignotte–Siksek, arXiv:math/0403046, Theorem 9.4 p.16](https://arxiv.org/pdf/math/0403046#page=16), PNT, Mertens, Montgomery–Vaughan Brun–Titchmarsh, elementary congruencing, and the inputs in [#101](chatgpt-2026-12-26-periodic-vmvt.md) for bounded heights.
- **Dependencies:** the initial argument adapts Bado's [CC reconstruction §§A.5–A.7](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/theorem-W-dependencies.md) to **deletion of witness rows**. The growing-height argument uses the finite grid in #101 §1 with an elementary moment estimate proved here, plus [quotient-square §§1–3](https://github.com/paulbado/Goldbachproof/blob/7a68ef3ecc27dc21ea0c4c5c08a7734a76ef403b/research/proposals/chatgpt-2026-12-25-quotient-square.md) for the local density and elementary square. No Theorem W, preliminary height bound, MRSTT estimate or moving-order use of a fixed-order mean value theorem is assumed.

## Statement

For P sufficiently large and **every even N>=P^9.70**, write L=log P, K=log N/L and let V_P(N) count odd prime labels l<=P such that N-l has a prime divisor strictly above P. The proposed estimate is

    V_P(N) >= .0001 P/L.                                                  (1)

In particular any BadFamily with P sufficiently large must have N<P^9.70. The quantifier is simultaneous in N. A numerical threshold in P is not claimed. The lower bound for K>=200 below does not use the compact-band estimates of #101.

## Proof or derivation

### 1. Preliminary height control after deleting witnesses

Suppose V_P(N)<.0001 P/L. Keep only the P-smooth rows. There are at least .999 P/L for all sufficiently large P. Put w=1+log L. Their product divided by their lcm has logarithm at most C P w for an absolute C. Indeed each term (n(q^j)-1)_+ log q in the repetition count requires q^j<=P/2 by parity and q not dividing N. BT bounds the sum for j>=2 by O(P) using sum_(j>=2) 1/phi(q^j)=1/(q-1)². For first powers on (P/2^(i+1),P/2^i] with i>=1 the cost is O(P/i) by BT and the PNT upper bound for theta. There are O(L) such blocks. These bounds apply to every subset of the labels.

For each prime present assign its entire maximum power to one row attaining that maximum, breaking ties arbitrarily. Divide the chosen row by this power, simultaneously for all primes. The product of the residual integers C_l is exactly the preceding product/lcm. At most 2CPw/(KL) rows receive no prime, since each of those retains log size >=KL/2.

Fix an absolute A>=max(100C,10) and put H=A L w. It suffices to consider K>100 A w. Let M be the number of retained rows, Z the number with no assigned prime, and R the number of available odd primes <=P. We have R-M=V_P(N) and Z<=.001 P/L. If U primes are unused and E is the number of assignments in excess of one on nonempty rows, then U+E=R-M+Z. At most 2E primes are assigned on rows with more than one assignment. Thus all but at most 2(R-M+Z) primes are sole assignments. At most CPw/H rows have log C_l>H. By PNT there remain at least .4 P/L distinct primes P/2<q<=P, with distinct labels, satisfying

    N-l_q=C_q q^b,       1<=C_q<=exp H,       b>=1.                        (2)

This step does not require uniqueness of a private certificate or all rows to be smooth.

For two such representations, the ratio of their right sides minus one is nonzero of absolute value <=P/(N-P). Use the rational numbers q, r and C_q/C_r with exponents b_q,-b_r,1, dropping the last if it equals one. The logarithmic heights and absolute logs are at most L,L,H and the exponents at most 2K. The real-field Matveev estimate gives

    (K-1)L-O(1) << L² H (1+log(2K)).

In particular K=O_A(L² w²), by monotonicity of x/(1+log(2x)) for large x. Thus b<=2K is at most a fixed polynomial in L.

Here are the remaining divided-difference details to clarify the uniformity in K. Set d=ceil(4Aw), h=P^(1/(2(d+1))). For (2) we have b>=K-Aw-o(1)>2d+2. Suppose d+1 increasing integers q_i occur at fixed b in an interval of length h. For f(x)=N/x^b, its values at the nodes are C_i+e_i with 0<e_i<=P(2/P)^b. On their convex hull 1<=f<=2 exp H. The absolute divided difference of order d equals |f^(d)(xi)|/d! at an intermediate point. It lies between P^(-d) and

    2 exp(H) (2(b+d)/P)^d <= P^(-d/2)

for sufficiently large P, since 2(b+d)<=P^(1/8). The divided difference of the errors is bounded by P(2/P)^b 2^d/d! < P^(-d)/4 by integral spacing. Hence the divided difference of the C_i is nonzero and <=2P^(-d/2) in modulus. Multiplying by the integer Vandermonde product gives an integer of modulus at most 2P^(-d/2) h^(d(d+1)/2)<1, impossible. The total number of such primes in (2) is now O_A(L² w² d(1+P/h))=o(P/L), a contradiction. Thus under failure of (1) we may assume K<=100 A w.

### 2. A moment estimate with explicit dependence on the degree

The following coarse form of classical congruencing suffices. Let d>=2, D=d(d+1)/2, s=D+10d³. For integer X>=1, write J_(s,d)(X) for the number of equal sums of like powers through degree d with s variables on each side in [1,X]. Then

    J_(s,d)(X) <= exp(O(d^9)) X^(2s-D+.01).                               (3)

All constants in this section are absolute. For r=D+jd, 0<=j<=10d², prove the estimate with error exponent Delta_j=D(1-1/d)^j. At j=0 use the trivial bound. Small X<=exp(C0 d^4) are covered at each step by the trivial bound and an exp(O(d^6)) factor. Otherwise choose d³+1 primes in [X^(1/d),2 X^(1/d)] greater than d by PNT with a sufficiently large absolute C0.

Solutions with two equal entries among the first d variables on either side contribute at most d² X J_(r-1,d)(X). This follows by orthogonality, bounding the duplicated exponential sum by X and the other 2r-2 sums by their absolute moment. Hölder bounds that moment by J_(r,d)^(1-1/r). If these solutions account for half the total, J_(r,d)<=(2d² X)^r suffices since r>=D. Otherwise count the rest with a factor two.

For each remaining solution one chosen prime p separates the first d entries on both sides internally. Indeed their two Vandermonde products together have absolute product <=X^(d(d-1)), so fewer than d³+1 chosen primes divide it. For this p put F equal to the exponential sum over first d-tuples distinct modulo p, and S the ordinary sum. The count with this separation is the integral of |F|² |S|^(2r-2d) over the unit d-torus. Split S by residues modulo p and use the power-mean inequality. This costs p^(2r-2d-1) times the sum of p corresponding integrals in which the remaining variables on both sides are in one fixed class c.

Centering all variables at c preserves the system by the binomial theorem. For any fixed first d-tuple on the left (<=X^d choices), the first d-tuple on the right has prescribed centered power sums modulo p^i in degree i. Lift the prescribed sums to modulus p^d in at most p^(d(d-1)/2) ways. For each lift there are at most d! ordered residue tuples: Newton identities determine the multiset modulo p and the Jacobian determinant is, up to sign, d! times the Vandermonde, a unit. Each step in lifting the tuple solves an invertible linear system modulo p. Since p^d>=X each residue has at most one representative. The remaining inhomogeneous system after dividing the centered variables by p has at most J_(r-d,d)(ceil(X/p)) solutions by Cauchy on the representation function.

Combining gives the recurrence, up to factors exp(O(d³ log(2d))) per step,

    J_(r,d)(X) <= p^(2r-2d) X^d p^(d(d-1)/2) J_(r-d,d)(ceil(X/p))

with the maximum over selected primes understood, unless the small-X or repeated-entry bound already applies. The exponent of p after substitution is d²-Delta_(j-1); using p<=2X^(1/d) yields Delta_j as claimed. The ceiling costs at most 2^(2r). At most 10d² steps and the stated small-X bound fit within exp(O(d^9)), while D exp(-10d)<.01. This proves (3). We use this weaker explicit estimate to avoid any inference of uniformity from fixed-degree sharp VMVT.

### 3. Equidistribution for growing heights

It remains here to handle 200<=K<=100 A w. Put

    k=ceil(2K),    z=10^(-6)/k³,    delta=z²/1000,    a=1-delta.

Thus zL and delta L dominate any fixed power of log L. For P^a/2<=Q<=P, a subinterval of (Q,2Q] of length T and any modulus m<=P^(2z), the count of integers x with x=c mod m and floor(N/x)=b mod m is

    T/m² + O(P^(1-30z)),                                                  (4)

uniformly in both residues. For m=1 this is immediate. On x=c+mn the second event is an arc of length 1/m for N/(mx) modulo one. We give details of the needed exponential sum because k grows.

For 1<=r<=P^.1 let f(n)=rN/(m(c+mn)), M=Q/m and F=rN/(mQ). Use a full integer interval of length comparable to M containing the partial interval with x comparable to Q. The absolute kth derivative is between lambda and A0 lambda with lambda=exp(O(k log k)) F M^(-k) and 1<=A0<=exp(O(k)), by the exact derivative formula. Use H=floor((A0 lambda)^(-1/k)). Uniformly

    M>=P^.99,    P^.4<=H<=P^.6,    M lambda=o(1).

Indeed log_P M is between 1-delta-2z+O(1/L) and 1, and log_P F is between K-1-2z+O(1/L) and K-.9+delta+O(1/L). The log contribution O(k log k)/L is negligible.

Use the finite Taylor grid of #101 §1 with period one, degree d=k-1 and s=D+10d³. Its sum of squared occupancies is <=exp(O(k log k)) M H. To see this, for each starting n use only coordinate k-1. The derivative of that coordinate has magnitude between lambda/(k-1)! and A0 lambda/(k-1)!, with constant sign. Its full variation is less than one, so at most three integer translates of the test arc can meet it. The number of other points is O(1+(k-1)! H^(1-k)/lambda), as claimed since H^(-k)<=2^k A0 lambda.

The grid has H^D cells. The congruence-to-equality factor is <=(2s+1)^d. The phase removal costs O(k²) by partial summation (coordinate errors and Taylor remainder). Using (3) in the Hölder step of #101 now bounds the sum by

    exp(O(k^9)) [ H + M (H^1.01/M)^(1/(2s)) ] <= P^(1-100z).

Indeed 2s<=22 k³, H^1.01/M<=P^(-.384) and k^9=o(z L) uniformly. All derivative and moment constants just displayed are absorbed here. For (4) use the integral-one Fejér kernel of order floor(P^.1) on the arc enlarged or contracted at each end by P^(-.05). Its tail outside that distance is O(P^(-.05)), and nonzero Fourier coefficients of the smoothed indicator are O(1/r). Adding or subtracting the tail gives bounds even at endpoints. This proves (4).

### 4. A thin strip and a contradiction

For a fixed integer h>=0 sieve x and N-x(floor(N/x)-h) on the subinterval of (4). As in quotient-square §2, the density at a prime p of at least one divisibility is (2p-1)/p² for all N, with exactly one admissible quotient residue when x is nonzero modulo p and all residues when x vanishes. Multiply by CRT. Use the upper Selberg square on indices up to Z=P^z. Its denominator is asymptotic to (log Z)²/2 as proved there. This ordinary one-variable limit is uniform here since Z tends uniformly to infinity. A coefficient at index i is bounded by 4^omega(i)<=i², so a pair costs at most P^(4z). There are at most P^(2z) index pairs and <=P^(4z) residue pairs per lcm. Thus (4) costs at most O(P^(1-20z)) in total error. Uniformly this gives <=3Q/(zL)² pairs of primes both above Z.

A prime incidence q|N-l on that interval has h=floor(l/q)<=P/Q. Sum over at most delta L/log 2+1 dyads, using sum Q<=2P. The normalized first-power log cost in P^a<q<=P is at most

    3 delta/(z² log 2)+O(1/(z² L))+o(1) < .005.

Small labels <=Z cost at most Z K L before normalization. Since each valuation in the strip is <=K/a, its full cost is <.006 KP.

Below P^a the first powers cost at most

    [ .5+2 log(.5/delta)+o(1) ] P.

Use the small-prime input of #101 up to sqrt(P)/L^10, then BT. For the moving endpoint, partial summation with sum_(p<=x) log(p)/(p-1)=log x+O(1) costs O(1/(delta L))=o(1) beyond the integral. The lower endpoint displacement costs O(log L/L). Nonreduced bases dividing N have only one label and cost O((KL)²) even including powers. Higher powers cost o(P) by BT through sqrt P and the convergent tail thereafter, with the ones bounded by O(P^a KL). The bracket excluding o(1) is <.75 K for all K>=200: use k<=2K+1, check .5+2 log(5 times 10^14 times 401^6)<150 and compare derivatives 24/(2K+1)<.75.

Thus the total cost is <.76 KP. But if (1) fails, the retained rows alone consume at least (.999-o(1))KP, a contradiction. For 9.70<=K<=25 use #101 (1), whose margin .005 yields (1) on dividing by 25 with room. For 25<=K<=200 its last budget is below K-1, which also suffices. This completes the proposed proof.

## First unsupported estimate / gaps

Independent review is requested for the deletion argument, the growing-degree constants in (3)–(4), and the bounded range of #101. The proof does not evaluate a numerical P0. The remaining pointwise band below 9.70, particularly K near 5/3, is open. There is no passage from finite ranks to the asymptotic conclusion without effectivity.

## Quantitative gain (or quantified obstruction)

This yields a proposed positive fraction of witnesses for all heights above the new cutoff simultaneously, including heights with K unbounded as P increases. It does not use #58's effective phase estimate or the intermediate 959 ceiling. The price is a strip of width only 10^(-15) k^(-6) at growing heights.

## Next action

Audit the moment recurrence and the compact transition before attempting a smaller cutoff. The companion tests owner assignments under arbitrary deletion, lifting with distinct residues and the scalar margins. There is no Lean formalization of this supplement.

## Finite checks and a limit on strengthening

The companion verified 12,000 allocation identities, 940,112 internally separated residue tuples and 1,260 sampled heights. At each tested P the minimum witness count in the sample was exactly one below the number of labels. A literal all-label conclusion would in fact be false for arbitrarily large prime P, since N=P^b+3 for any integer b>=10 is even and the label 3 gives P^b. This does not obstruct a positive proportion.
