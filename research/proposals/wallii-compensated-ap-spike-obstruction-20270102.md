# Pointwise obstruction: a compensated spike invisible to every polylog AP test
- **Date:** 2027-01-02 UTC. **Author/lane:** ChatGPT coordinator, harmonic/referee.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; row-density-law-20270102.md synthetic example used uncompensated m changes (error O(d/log P)); direct short AP proof e7130832a1235c7ae26d72316934cd8c2d46cc5e; local first moment b190a362640d4cce47a4ec4f63f59e450e14c28b.
- **Status:** unconditional countermodel to an *abstract inference* from bounded row function and small-modulus ordinary AP law to pointwise prime-weighted bound. Not actual factor function, not counterexample to Lemma Omega/Goldbach. New estimate: arbitrary log-power error, all d≤log^A P simultaneously for each fixed A, all heights, even with a spike at any prescribed allowed target. 
- **First lock:** exploit actual arithmetic structure beyond these AP tests and generic L².

## Statement
Fix any even target N0 in Wall-II band. Let L=log P, z=exp(sqrt L), Cramer_z(x)=V(z)^−1 1_{(x,prod_{p≤z}p)=1}, V(z)=prod_{p≤z}(1−1/p). Define bounded function G on integers by
 G(n)=1/2 + [Λ(N0−n)−Cramer_z(N0−n)]/L if 1≤N0−n≤P, and G(n)=1/2 otherwise.
Then for sufficiently large P, 0≤G≤3/2, and on actual heights n≈N0 this is even below log_P n. For every fixed A,M>0, uniformly over all integers N and d≤L^A, b mod d,
 Σ_{1≤ell≤P,ell≡b mod d} G(N−ell) = P/(2d)+O_{A,M}(P/L^M).
Yet at the one prescribed even target
 (L/P) Σ_{ell odd prime≤P} G(N0−ell) = 3/2+o(1).
This is above the saturated budget K−.5 throughout 5/3≤K≤1.68. Arbitrary fixed log-power AP errors thus cannot by themselves exclude an exceptional height, not even with a positive bounded row profile and the same generic Fourier localization.

## Proof
1. Mertens gives V(z)^−1=O(log z)=O(sqrt L), while 0≤Λ(x)≤L for x≤P; hence 1/2−O(L^-1/2)≤G≤3/2. For n in eligible product support log_P n≥5/3−o(1), hence G≤log_P n for large P.
2. Uniformly for any integer subinterval J⊂[1,P] and any residue a mod d, d≤L^A, claim
 Σ_{x∈J,x≡a mod d}(Λ(x)−Cramer_z(x)) = O_{A,M}(P/L^M)
for every fixed M. If gcd(a,d)>1, all x in this progression have a prime factor≤d≤z, and Cramer_z(x)=0. Only prime powers of primes dividing gcd(a,d) can contribute Λ, totaling O((log d)log P). For a unit residue, SW gives ΣΛ=|J|/φ(d)+O(P/L^M) (subtract uniform prefix estimates; short prefixes x≤P/L^(M+2) trivial). For Cramer use classical combinatorial fundamental lemma: Tao, *254A Notes 4*, Lemma 17 and Cor 19 (proof and hypotheses inspected), https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/; for dimension one g(p)=1/p for p∤d, 0 otherwise, weights ± supported squarefree r≤D=P^1/4 with relative error O(e^-s), s=log D/log z=√L/4. Mertens bounds dimension constants uniformly as omitted primes only decrease the inverse product. For r coprime d CRT count is |J|/(dr)+O(1); for r not coprime d zero, generic density also zero. Sum rounding errors O(D). After multiplying by V(z)^−1, main is |J|/φ(d) because all p|d lie below z, and errors O(Pe^-s+Dsqrt L)=O(P/L^M) for every fixed M. This proves claim, including uniform intervals of arbitrary length. For the convention p<z rather than p≤z choose cutoff between primes (or adjust harmless last prime).
3. In the AP sum at arbitrary N, correction support gives x=N0−N+ell in a subinterval J⊂[1,P], x≡N0−N+b mod d. Use claim divided by L; constant baseline contributes P/(2d)+O(1). This proves all polylog AP tests with arbitrary log saving using single z, not different profiles for each A.
4. At N0, G evaluated on odd prime labels equals 1/2+(log ell−Cramer_z(ell))/L. By PNT, (L/P)m→1 and Σ_{ell odd prime≤P} log ell/P→1; Cramer contribution ≤m O(sqrt L)/P=O(L^-1/2)=o(1). Therefore normalized sum tends to 3/2. Truncating any block I−[1,P], L² norm squared ≤(9/4)(B+P), so the same local Fourier discrepancy argument gives only log-sparse exceptions, compatible with this spike.

## Limitations and consequence
Unlike previous uncompensated synthetic alteration, **all ordinary AP discrepancies are arbitrarily log-small even for d growing as any fixed power of log P**. No appeal to a random model. This is an explicitly constructed bounded real function not the prime-factor count or actual multiplicative row field. Cannot be used as evidence against truth of Goldbach; it pinpoints why an improved small-AP / generic local L² transfer, without a new deterministic correlation conditioned on the actual factorization, cannot be a uniform Wall II closure. No paid calls, reruns or main edits.

## Finite diagnostics
Computed true Λ and rough model and maximum AP correction over full interval [1,P], d≤floor(log² P). Floating log weights, not an asymptotic proof. Output:
```
P=10007 z=20 Gmin=-0.134796040 Gmax=0.865203960 spike=0.841360884 APmax=0.004816477 uncompensated=0.108734700
P=100003 z=29 Gmin=-0.049922109 Gmax=0.950077891 spike=0.942373512 APmax=0.002740580 uncompensated=0.086910851
P=1000003 z=41 Gmin=0.001133318 Gmax=1.001133318 spike=0.999806075 APmax=0.001673874 uncompensated=0.072353258
```
The model is negative at first two small P, and target spike still below 7/6 even at P=1000003. This is consistent with the asymptotic-only claim; no finite-effective threshold. Compensated AP deviations much smaller than uncompensated spike in these test sizes.

## Stronger discrete countermodel: genuine prime-valued weights, not divisibility
For all large P choose three distinct primes sqrt P<q1<q2<q3≤2sqrt P (PNT). Put s_j=Σ_{i≤j} log_P q_i for j=0,1,2,3 (s_0=0). Then s_3>1.5 and s_3≤1.5+3log2/L<5/3−o(1). For all integer n in the finite domain of possible N−ell (positive, length <P²+P), G(n)∈[0,1.5] lies in convex hull of the four s_j. Independently for each n round to the two nearest s_j with probabilities giving expectation G(n); the corresponding row contains exactly j distinct chosen primes, each in J, so has 0–3 actual prime-valued exponent weights and product ≤n from the geometric bound. These marked primes need not divide n.
For each eligible N and AP d≤P,b mod d, sum of at most P independent rounded weights differs from its expectation by ≤10 sqrt(P log P) except probability ≤2P^−50 by Hoeffding (range length ≤2). There are O(P^4) such AP tests; also include the one prime-label sum at N0. By the union bound there exists one deterministic rounded field satisfying every test simultaneously. The additional error O(sqrt(P log P)) is O(P/log^M P) for every fixed M. At N0 the normalized prime sum changes by O(L sqrt(P L)/P)=o(1), preserving the spike 1.5+o(1). This proves the obstruction even for discrete rows obeying the geometric log-product/cardinality conditions of M23DoubleCharge. It still does not satisfy actual high-prime divisibility or any per-prime incidence constraints; no claim about genuine arithmetic. No random assumption about primes, just probabilistic construction of a deterministic synthetic countermodel.
