# Wall II — trace compression on relative primitive lattices
- Author: ChatGPT, transfer lane, for PI Idriss Olivier Bado.
- Date: 2027-01-01 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; research PR #121 head 1af0298e20c4232d41da34b74e62bc84869349ab.
- Task: M2/M3, uniform reflected moving shift; follow-up to wallii-fast-shift-robust-deficits-20270101.md §1.
- Status: proved finite-dimensional comparison and lattice identities; quantitative transfer conditional on the previously derived fast-box estimate and Hughes model moment theorem. No reflected Theorem 12, M2/M3 or Goldbach closure. Lean scalar and algebraic components supplied, CI pending.

## 1. Signed trace compression (unconditional finite-dimensional lemma)

Let H be a finite-dimensional complex Hilbert space, P an orthogonal projection, T any operator, B=PTP restricted to ran P. For every real R≥1,
```
Tr_ran P ((BB*)^R) ≤ Tr_H P (TT*)^R P.                 (C)
```
Proof: take an orthonormal eigenbasis e_i of BB* on ran P and eigenvalues a_i≥0. Then a_i=||PT*e_i||²≤||T*e_i||². Let f_j be an orthonormal eigenbasis of TT* with eigenvalues b_j≥0. Write w_ij=|<e_i,f_j>|²; each row sums to 1. Thus a_i≤Σ_j w_ij b_j and by convexity of t↦t^R on [0,∞), a_i^R≤Σ_j w_ij b_j^R. Sum over i, use Σ_i w_ij=||Pf_j||². Constant 1, no absolute-value replacement of signed kernel entries. R can depend on x. Compression with root weights other than orthogonal projection is not asserted.

Do not replace (C) by a pointwise diagonal inequality: for T=[[3,3,3],[3,3,-1],[2,-3,-2]], P=diag(1,1,0), R=2, compressed diagonals are (648,648) whereas the restriction of (TT*)² has (1035,587). The second diagonal inequality fails; the trace holds.

## 2. Relative primitive classes remove the shear gcd issue

Primary source: Scott D. Hughes, arXiv:2612.15815v1, §8 Lemma 31 (i)–(v), Lemmas 32–35, §4 Theorem 24, equations (4.2), (4.5), (8.1)–(8.15). https://arxiv.org/html/2612.15815v1 . The preprint's model moment theorem is used as a conditional input, not certified here. Let ν≠0 be an integer and P0=(u,v) primitive. Complete to g=[[u,c],[v,d]]∈SL2(Z), 0≤c<u. Then
L(P0)={Q: ν|det(P0,Q)} = g diag(1,-ν) Z².
For primitive Q∈L(P0), g^-1 Q=(z1,-ν z2), with gcd(z1,ν)=1, so L(Q)=L(P0), by reducing det modulo ν. Thus primitive positions partition into classes, and the kernel (8.1) is block diagonal when the major arcs are the ν-preimages and (D,ν)=1.

For each class, extend the set of available intermediate vertices to *relative primitive* points Q=gE z with gcd(z1,z2)=1 inside the same ambient window. Retain all exact list divisibility constraints and the signed kernel, interpreted by determinant and the ν-preimage arcs, without requiring gcd(z1,ν)=1 on these intermediate vertices. Intrinsic goodness: choose W_Q∈L with det(Q,W_Q)=-ν (exists since z primitive); W_Q,1/Q_1 mod 1 is independent of this choice since W changes by an integer multiple of Q in L. For ambient primitive Q it equals -ν c_Q/Q_1 mod 1, by det(Q,W_Q+ν(c_Q,d_Q))=0. Thus goodness is the same on original vertices. Formula (8.2) extends by the same determinant and arc substitution to relative primitive vertices; the prime lines for p∤ν remain valid because z is primitive. Any weights on original vertices must be extended by their identical defining expressions, not by assuming arbitrary weights equal 1.

Apply (C) with T the extended operator per class and P projecting to the original good ambient primitive vertices. The sum of compressed traces is bounded by the sum of extended moment diagonals over **only original primitive roots**, each counted once. This avoids the otherwise invalid operation of deleting the coprimality condition inside an alternating signed path sum. No claim of a per-root inequality: it is the class trace that is used.

## 3. Quantitative box transfer for both aspect ratios

Write m=min(A,B), E0=1+|ν|/(AB). Input from prior note §1: if A≤B, |ν| polynomial in A and |ν|>2A^(1/50), S squarefree, the count in a box in (u/A,v/B,r=c/u,{νr/S}), g≡g0 mod S, has product-volume main term AB/(ζ(2)|SL2(Z/S)|), error O_C(AB S² A^(-1/100)). Only the fast coordinate is needed. When A>B, swap the two rows and exchange the completion by
g_tilde=[[v,v-d],[u,u-c]], det=1; r_tilde=1-r-1/(uv).
This is an involution modulo S, with proper canonical completion for u,v≥2. Thus
{νr/S}={ν/S-ν r_tilde/S-ν/(Suv)}.
Partition the normalized (u,v) box into O(h^-2) rectangles of side ≤h=m^-1/400. On each freeze the last correction, whose variation is O(E0 h) for coordinates bounded away from zero. Sandwich the fast arc by enlargement and erosion (split circular wrap). Main volume error O(AB E0 h); total counting error O_C(AB S² h^-2 m^-1/100). Consequently for both aspect ratios and any normalized box and fast arc,
error O_C(AB S² E0 m^-1/400). Constants uniform in g0 and arc endpoints.

## 4. Relative-primitive paths; conditional quantitative transfer

In the source window [A,16A]×[B,2B] assume A,B≥x^(1/6), |ν|>2m^(1/50), |ν|≤m^C, E0=x^o(1). Use A=d0 Y M and B=N' in §8. Restrict to list primes p∤ν; all prime products S, number and absolute mass of paths, path-coordinate bounds, and derivative allowances below must be x^o(1), as in the fixed-band U3 regime. These are explicit prerequisites, not estimates for an arbitrary growing band.

Use κ=floor(νr), θ={νr}, shear z'=(z1-κz2,z2), τθ(z')=z1'-θz2'. For s=u/A,t=v/B the exact windows are
1≤sτθ≤16, 1≤tτθ-ν z2'/(ABs)≤2.
All rays have positive τ and τ ratios in [1/16,16]. A path from e1 has determinant-step bound from (4.3)–(4.5), whence |z2'|≪R d0Y and |z1'|≤16+|z2'|; the number and mass bounds must be applied to this sheared model. Relative primitivity is invariant under the integral unimodular shear; ambient gcd restrictions have already been dealt with by compression.

For a primitive sheared vertex take w' with det(z',w')=1 of size O(1+|z'|) (Bezout); goodness is a condition on τθ(w')/τθ(z') modulo 1. Its derivative is -1/τθ(z')², with absolute value bounded above and below by constants on the relevant window. Thus each goodness boundary occupies a slab of thickness O(h) per endpoint, and there are x^o(1) endpoints. Each first-coordinate window boundary similarly has nonzero derivative in s when it matters; the second window boundary has derivative τ in t. On a grid of side δ=x^-1/18000, the union of boundary cubes has volume δ x^o(1) since coordinate/derivative bounds are x^o(1). The argument also applies to signed sums: bound only the discrepancy on boundary cubes in absolute value, not the full sum.

Let j=κ mod S. In the sheared coordinates the row for prime lines is (u,uκ-νc); its residue depends only on g mod p and j mod p. For each p∤ν and given projective line exactly p(p−1) matrices in SL2(F_p) give it (the row map is an invertible linear transform). The fast arc r_S={νr/S}=(j+θ)/S integrates θ uniformly. Summing the box estimate over at most S³ congruence classes and S j-values (the sharper product bound S^4 suffices, take S^6 for the error) gives
AB/ζ(2) × volume × ∏_{p|S}(p+1)^(-1)
with error O_C(AB S^6 E0 m^-1/400), and zero main term for incompatible lists. Here |SL2(Z/S)|≤S³, so S^6 is safe. m≥x^(1/6), hence the box error AB x^-1/2400+o(1). Summed over O(δ^-3) cubes, AB x^-1/4000+o(1); boundary error AB x^-1/18000+o(1). Multiplying by absolute path mass x^o(1) preserves the power error. The resulting trace upper bound is the continuous model integral with error AB x^-1/18000+o(1), constant from (C) equal to one. This avoids a loss |ν| from the many shear cells. Conditional on the source's uniform model moment estimate (Theorem 24) for the resulting finite primitive set with these windows, it supplies the corresponding moment bound (8.10), as R log log x=o(log x) in the model range. The same box estimate for the positive bad-state count (8.7) uses enlargement only and no signed compression. Exact coefficient and window matches with (4.1)–(4.5) still need independent audit.

## 5. Two further potential losses in §8

(a) slope partition: replace the source intervals of width 1/(d0 Y M²) by width |ν|/(d0 Y M²) *within each lattice class*. Edges have |det|≪|ν|d0Y, so neighboring intervals remain O(1) in number when u≍d0YM. For a primitive fixed root P in one interval, another ambient primitive position Q in that interval has det(P,Q) a multiple of ν of size O(|ν|d0Y); thus O(d0Y) possible multiples. For each, solutions differ by integer multiples of P, giving O(1) possibilities in the fixed window. The state multiplicity remains O(d0Y L^{O(K0 J)}). Consequently the source's cardinality/Hölder step may be performed by class and interval without an extra |ν|. This is a local partition argument; any global factor from the number of nonempty classes must be retained in the sum of their sizes (not multiplied by a worst-case class count).

(b) absolute comparison sum in (8.1): preimage arc integrals vanish unless ν|t. Write t=bk'-aℓ'=ν j, |j|≪Y. Fix k'; since gcd(a,ν)=1, j belongs to one residue modulo a≍Y, hence O(1) choices, then ℓ' determined. Symmetric for fixed ℓ'. Thus the usual divisor-square Cauchy estimate is not multiplied by |ν|. This only repairs this counting step, conditional on the stated determinant support and band restrictions.

## 6. Referee checkpoint and first remaining lock

The source major arcs Mν now have denominators up to |ν| L^A. The short-modulus character argument (8.13)–(8.15), including the q^6 losses, cannot be used with a polynomial ν merely by substituting a moving N. This is separate from signed model moment compression and remains the first analytic lock after auditing the moment transfer. Need a new uniform major-arc estimate or a different decomposition, with exact residue/denominator sums. Reflection, endpoints and the whole amplifier must still be audited. No claim of M2, M3, Lemma Ω or binary Goldbach.

## Bibliographic coverage / tests
| Source | Exact location | Contribution / limitation |
|---|---|---|
| Hughes 2612.15815v1 | §8 Lemma 31 (i)–(v); §§4,8 | determinant and projective lines; model moment and large-modulus transfer not independently established |
| Mathlib Analysis.Convex.Jensen; Analysis.Convex.Mul | ConvexOn.map_sum_le, convexOn_pow | scalar weighted spectral inequality, not yet full operator formalization |
| prior PR #121 note | fast-shift §1 | conditional quantitative equidistribution input, both aspect ratios above |

Exact numerical reproduction: T and P in §1 give 1296≤1622; individual diagonal 648>587. See accompanying Lean module for scalar Jensen and determinant identities; no new axioms. Lean CI status pending at time of commit. No paid call or rerun.

