# Langlands release triage: conductor uniformity and exact character cost of forbidden-gap squares

- **Author (lane):** ChatGPT, for PI Idriss Olivier Bado (independent analytic lane).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (latest main read).
- **Source research commit:** a06bf8a9dbc67033bd9512b7285da2714f3ee020 (PR #121 weighted gap moments).
- **Task ID:** issue #1 / Mur II / external Langlands formalization and transfer.
- **Status:** proved elementary Fourier identity and conditional quantitative obstruction to one proposed transfer; no claim of proof of GRH or Goldbach.
- **Assumptions:** elementary character orthogonality and PNT; only the explicitly conditional application uses ordinary Dirichlet GRH and its uniform prime progression estimate, Montgomery–Vaughan, *Multiplicative Number Theory I*, Thm 13.7 and Cor. 13.8 (https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=444).
- **Dependencies:** previous weighted-gap note; external https://github.com/constantterm/gln at 2e2c0bfdd88e (the checked commit as identified by Andrew Sutherland), and https://math.mit.edu/~drew/gln/ plus https://math.mit.edu/~drew/gln/challenge/Challenge.lean (read directly).
 
## Statement
 
The anonymous release contains a Mathlib RH conjunct in `Results.riemann_hypothesis_standard_and_pairs`, and claims much broader automorphic zero and tensor-product statements. MIT independent verification as displayed on 30 Dec (page updated 29 Dec 15:31 UTC) has 5 of 8 checks passed, one comparison running and two without verdict due to checker capacity. The page explicitly distinguishes syntactic verification against the author's challenge from interpretation of its definitions. We did not build the external library or reproduce its claimed proofs. The exported solution is 99.7 GB; no full download attempted.

For the specific Goldbach transfer, the challenge's `PrimeSum` definition (search for "def PrimeSum (a : Pl K") asserts a square-root-log-squared big-O at infinity for fixed trace data. It does not in that definition supply a constant uniform over growing conductors, still less a joint additive error. The `GrandRiemannPairs` definition concerns tensor parameters at the *same* place. This is not a theorem on primes at the two distinct arguments ell and N-ell. A potentially useful transfer requires conductor-uniform estimates, and a character decomposition with controlled norm or cancellation. The following computes exactly the cost of an existing gap-square score under the simplest such transfer.

Let d be squarefree, Q the product of a disjoint finite set G of distinct odd primes p, all coprime to N, also (d,N)=1. Work on the finite abelian group U=(Z/(dQ)Z)^*, via CRT. Put m_p=p-1, z_p(u)=1_(u=N mod p), Z=sum z_p, lambda=sum 1/m_p, s2=sum 1/m_p^2, c=(1+lambda)^(-1), W=(1-cZ)^2 and F=1_(u=N mod d) W.

Use probability-normalized Fourier coefficients on U. Then
  mean(W)=c-c^2 s2,
  ||hat W||_1 >= 2 c^2 sum_{p<r}(1-1/m_p)(1-1/m_r),
  ||hat F||_1=||hat W||_1,
  mean(F)=(c-c^2 s2)/phi(d).
The lower bound here is on the character norm, NOT the actual prime error.

## Proof or derivation

The normalized Fourier coefficients of z_p all have modulus 1/m_p; principal coefficient is 1/m_p. Translate u by N to make all distinguished residues the identity. Then the nonzero coefficients of W are real and have support on at most two local nonprincipal characters. Indeed,
  W=1+(-2c+c^2)sum z_p+2c^2 sum_{p<r} z_p z_r.
At trivial character the value is 1-2c lambda+c^2(lambda+lambda^2-s2)=c-c^2 s2. At a character nonprincipal only at p it is
  (-2c+c^2+2c^2(lambda-1/m_p))/m_p
  = -c^2(1+2/m_p)/m_p.
At a character nonprincipal exactly at p,r it is 2c^2/(m_p m_r). All others vanish. Thus in fact
  ||hat W||_1 = c-c^2 s2
     +c^2 sum_p (1+2/m_p)(1-1/m_p)
     +2c^2 sum_{p<r}(1-1/m_p)(1-1/m_r).
The CRT product with the d-residue indicator multiplies the Fourier norms; the indicator on (Z/dZ)^* has norm 1 and mean 1/phi(d).

For a check in exact integers, take G={5,7,11}: lambda=31/60, c=60/91. For supports encoded by bitmasks 0 through 7, the coefficient numerators with common denominator 1987440 are [1223760,-324000,-192000,72000,-103680,43200,28800,0], with multiplicities [1,3,5,15,9,27,45,135]. These were verified by direct enumeration of the 2^3 identity/nonidentity categories, using the sums 1 and -1 for any nonprincipal character on those categories and 1 and m_p-1 for the principal. The resulting norm is 7631280/1987440. No floating computation is needed. No Lean formalization is claimed.

### Conditional consequence for the proposed Langlands/GRH transfer

Let A,B,t be fixed positive exponents with A<B<1/2, G all primes P^A<p<=P^B except dN, d of bounded number of distinct prime factors in fixed positive ranges, d asymptotically P^t on a log scale. Suppose log N=O(log P). PNT/Mertens give k=|G|~P^B/(B log P), lambda->log(B/A), s2=o(1), phi(d)~d. Removing p|N or d affects these asymptotics by O(1) primes in the positive exponent range. Therefore
  ||hat F||_1 / mean(F) >= (c+o(1)) phi(d) k^2.
 
Under Dirichlet GRH, prime-weighted character sums for primitive conductors <=d P^(2B) have nonprincipal error O(sqrt(P) log P log(d P^(2B) P)); the principal is centered by P, using RH. The nonzero characters here are supported at d and at most two gap primes. One can use their smaller conductors even though Q is a very large product: subtract the contributions of the excluded primes of dQ, costing O((k+omega(d))log P) per character, which is o(sqrt(P)) for fixed B<1/2. Thus character-wise triangle inequality gives an error *allowance* on the weighted sum of F equal to a uniform constant times sqrt(P) log^2(P) ||hat F||_1, up to the negligible per-character exclusions. Compared to the main term P mean(F), this allowance scales at least as P^(t+2B-1/2+o(1)). In particular this method of estimating the square by absolute character errors cannot certify an asymptotic when t+2B>1/2. This is precisely the exponent boundary on the d times two-gap-prime moduli in the preceding BV argument, not a new beyond-half-level theorem. It is not claimed that the true error has this size, or that GRH logically precludes sharper estimates.

More generally, for a weight f on U_m, GRH gives a useful main-term-relative error if
  ||hat f||_1 / mean(f) = o(sqrt(P)/log^2(P))
for polynomially bounded conductors (and controlled omitted primes). If f is the indicator of a multiplicative coset of a subgroup of index J, all its Fourier mass lies on J characters of modulus 1/J, so the ratio is J. This can handle large *ambient moduli* with small index, but a single prescribed invertible residue has J=phi(m), and grouping actual Wall II rows into such cosets without losing the deficit is a new unresolved structural requirement. For a fixed residue, the usual GRH progression error at m~P^0.64 exceeds the principal size by the power factor P^0.14 up to logs; at m~P^0.9 the factor is P^0.4. Tensor-product automorphy alone does not supply the required cancellation.

## First unsupported estimate / gaps

No conductor-uniform beyond-half dispersion or signed additive prime correlation has been extracted from the anonymous release. The challenge's formal status and semantic bridges of its broader assertions remain to be independently reviewed. The Mathlib RH conjunct is a particularly clear target, but an RH statement is not itself a uniform Dirichlet GRH statement. Even assuming standard Dirichlet GRH, the calculation above refutes the proposed *absolute character-cost* transfer, not Langlands, GRH, or the actual deficit inequality. Mur II and Lemma Omega remain open.

## Quantitative gain (or quantified obstruction)

Exact spectral cost of the already used gap square has a quadratic term in the gap cardinality, with explicit coefficient 2c^2 per distinct pair after local normalization. The resulting conductor-based triangle estimate has the same exponent barrier t+2B=1/2. A genuine gain would need cancellation of the character-weighted zero sums or a structural low-index / low-Fourier-norm compression compatible with the selected marked rows.

## Next action

Track the MIT verification and separately inspect the uniformity of the actual analytic representations behind the prime-sum claims, not only their headline names. Focus on low-cost signed weight combinations or averaged explicit-formula zero sums over the specific moduli and residue N; neither is provided by the fixed trace bounds observed here. Continue independent joint-deficit analysis without assuming the anonymous results. No paid API call, rerun, or main modification.
