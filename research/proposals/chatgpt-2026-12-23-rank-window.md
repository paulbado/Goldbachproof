# Mur II. Empty divisor windows at many heights in every prescribed prime rank

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, obstruction to localizing the large factor in a uniform single-height result
- **Status:** proposed counter-obstruction for a narrow interval only. No counterexample to Goldbach or to a full-band witness theorem.
- **Assumptions:** ordinary PNT in the form log(product of primes <=y)~y. For the longer window only, [Ford, Green, Konyagin, Maynard and Tao, Long gaps between primes, Definition 1, (1.2) and (1.3)](https://arxiv.org/pdf/1412.5029) on covering consecutive offsets. We use the covering formulation, not just the existence of large gaps somewhere in the primes.
- **Dependencies:** motivated by [#79](https://github.com/paulbado/Goldbachproof/pull/79) at f7a34def6951ddfcef56a8b35ff7bde1e95c3e42. The proof does not depend on that proposal.

## Statement

Let P tend to infinity through primes, L=log P, K>1 and max(1,K/2)<t<K fixed. Put

    X=P^K, Q=P^t, Z=X/Q,     0<c<min(K-t,t-1).

Let p be any prime comparable to P, j ANY residue modulo p. Write log_i for the ith iterated natural logarithm and

    F(L)=L log L log_3 L / log_2 L.

For some constant b=b(c)>0 there are at least P^(K-1-2c-o(1)) distinct even heights N in [X,2X], N congruent to j modulo p, such that **simultaneously for every prime row l<=P**, N-l has no integer divisor at all in

    [Q, Q + b (Q/Z) F(L)].                                         (1)

The interval is fixed before choosing the residue or the heights. The conclusion also holds with width (c/8)(Q/Z)L by a simpler construction independent of the long-gap theorem.

At K=5/3 and t=4/3 this excludes a prescription of a large divisor within a window of width b P F(log P), even allowing composite divisors. For example c=1/12 gives >=P^(1/2-o(1)) such heights in **each** prime rank class. Taking c smaller makes the exponent approach 2/3 at the cost of a smaller fixed constant in the window. The full dyad (Q,2Q] is much wider.

## Proof or derivation

Take y=floor(c L) and M the product of the primes up to y. Thus M=P^(c+o(1)) is even and coprime to p. Select one residue U0 modulo M and an integer H such that

    gcd(U0+i,M)>1     for all 1<=i<=H.                              (2)

For the elementary variant take U0=1 and H=y-1. For the longer version (1.2) in the cited paper gives H=floor(b1 F(L)) with some b1=b1(c)>0 for all large P. Indeed for each prime r<=y choose a residue a_r so that the residues cover 1 through H, then set U0=-a_r modulo r simultaneously. In both cases H=P^o(1) tends to infinity. Set W=H Q/(4Z). This is at least the claimed width for suitably small b, or at least (c/8)(Q/Z)L respectively.

Choose each U in [1.1 Z,1.3 Z] congruent to U0 modulo M. There are >> Z/M choices. For each such U take the heights

    (U+H-1) Q <= N < (U+H) Q,    M | N,    N = j mod p.              (3)

The intervals lie in [X,2X] eventually and are disjoint as U varies. Each supplies Q/(pM)+O(1) even heights by CRT, a quantity tending to infinity by a fixed power. This step keeps the prescribed rank residue.

If N-l=q u with Q<=q<=Q+W and 2<=l<=P then

    u < U+H,        u >= ((U+H-1)Q-P)/(Q+W) > U,

since U W/Q<=1.3 H/4 and P/Q=o(1). Thus d=gcd(u,M)>1 by (2), and d divides l. It is essential not to discard small prime rows without checking them. A prime l is possible only when d is prime and l=d.

For each candidate u with d prime, delete from (3) the heights N congruent to d modulo u. Along the progression (3) the period of this extra condition is u/gcd(u,pM). Even when u might exceed p we can use the following bound. If p does not divide u, the period is u/d >= 1.1 Z/M. The fraction deleted is O(M/Z+pM/Q) for this u. The case p dividing u requires additional care, so first remove every U for which p divides any of U+1,...,U+H. Among the admissible U this costs a proportion

    O(H(1/p+M/Z)) = o(1),

by CRT in the U variable. This leaves the preceding period estimate applicable for every candidate. Summing over at most H possibilities for u costs o(1) of the heights of each retained U since c<K-t and c<t-1. This removes the small-prime loophole even for l=2 and j=0.

Consequently >> (Z/M)(Q/(pM)) = X/(p M²) heights remain. The argument excluded all integer divisors in the window. No estimate for primes in a short interval or for pairs of primes has been used.

## First unsupported estimate / gaps

Nothing here excludes a witness outside (1). A detour through one common small factor for each possible cofactor cannot cover an entire dyad by this argument. In fact for any N in [X,2X] and interval of length proportional to Z, inclusion-exclusion counts the integers coprime to N as length times phi(N)/N plus O(2^omega(N)), which is positive for large P. To see this directly, r=omega(N) satisfies r!<=N, so r=O(L/log L), while phi(N)/N>=2^(-r). The presence of coprime cofactors does not settle either prime condition.

## Quantitative gain (or quantified obstruction)

The obstruction holds for a growing window and polynomially many heights per prescribed rank, without any primality requirement on q. This explains why a uniform rank-segment theorem cannot be localized in both height and divisor by asserting existence in every such window. It is consistent with #79.

The exact script constructs a finite instance using P=1000000000039, p=999999999989, M=210 and U0=1, H=9. For j=53 the example N=111390172998774708150 has no integer row divisor in [10000000000520001,10003000000520118], a window of width 3P. For the five tested residues 2141 of 2142 candidates pass the complete test. A separate stress check at P=10007, N=4812054 finds no prime witness even in the full critical dyad, by checking all 223 candidate incidences. This last example is finite only.

## Next action

Seek a pointwise argument that sums over a broad band of cofactors while preserving coprimality with N. A single fixed narrow window as in (1) cannot suffice.
