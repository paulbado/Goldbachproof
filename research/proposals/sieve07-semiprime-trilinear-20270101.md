# Candidate extra squarefree BT range via smooth Type I2 (referee lane, Jan 1 2027)

Status: derived transfer including nonunit and equal-dilation degeneracies from primary Löffel theorem; no Goldbach, Wall II or Omega closure. This note is asymptotic, not effective. Source ancestry: sieve06-semiprime-referee-20270101.md; parent `d4903d7b086b2f055f146286f3fd8b90bbc26926`; #121 cycle base `44c574a76bddc2d7825f8e198d8eb5536a59c4a3`; main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`. This candidate remains unrefereed, not an input to any certified angular bound. Exact primary sources:
- Xi–Zheng, *On the Brun–Titchmarsh theorem I*, arXiv:2404.01003v4, §§3, 6.4 (6.15)–(6.17), §8.3: https://arxiv.org/html/2404.01003v4
- B. Löffel ETH thesis 2016, DOI 10.3929/ethz-a-010782363, Theorems 2.3.2 and 3.3.2, printed pp.23,34 (PDF pages indexed 23,34): https://www.research-collection.ethz.ch/server/api/core/bitstreams/6232ec23-2fbd-40ad-9248-40dc1c4c8b4b/content
- Löffel 3.3.2 assumes squarefree d, d-primeperiodic (d,M0)-good trace, smooth compact dyadic weights with derivative bounds. For d^(3/4)≤Y≤d^(3/2), Y/4≤AB≤Y and any η<1/8, it bounds a smoothed product sum by ≪ Y(1+d/Y)^(1/2)d^(-η), for bounded weight derivative constants and t=0. Theorem 2.3.2 supplies good property for products of geometrically isotypic Fourier sheaves of bounded conductor, with parameter polynomial in conductor. Use this exact restricted range, not unrestricted prime-to-composite extrapolation.

## 1. Elementary local identity

For odd prime s, normalized Kl(z;s)=s^(-1/2) sum_{x∈F_s^×} e_s(x+z/x). Define K_s(z;a,b)=s^(-1/2) sum_u Kl(au;s)Kl(bu;s)e_s(-zu). Orthogonality gives K_s(z)=s^(-1/2) sum_{x,y nonzero: a/x+b/y=z} e_s(x+y).

For ab≠0 and z≠0 solve y=bx/(zx−a), put v=x−a/z. Then x+y=(a+b)/z+v+ab/(z²v); exclusion x=0 removes exactly v=−a/z, whose phase is zero. Therefore
K_s(z;a,b)= e_s((a+b)/z) Kl(ab/z²;s) − s^(-1/2)
K_s(0;a,b)=s^(-1/2)(s·1_{a=b}−1).
For exactly one of a,b zero, K_s(z)=−s^(-1/2)e_s((a+b)/z) for z≠0 and zero at z=0. Both zero gives K_s(z)=s^(-1/2)1_{z=0}.

For ab≠0 let G_s(z) be the middle-extension trace of the rank-2 sheaf obtained by pulling back the rank-2 Kloosterman sheaf by z→ab/z² and tensoring with the Artin–Schreier character of (a+b)/z. On G_m it is geometrically irreducible: the pullback is along a degree-2 finite étale map (odd characteristic), so the image of the geometric fundamental group has index ≤2 in the original image; its Zariski closure is still SL_2 because SL_2 is connected. Rank-one twisting preserves irreducibility. It has bounded conductor uniformly in nonzero a,b,s (tame pullback doubles Swan at the punctures; tensor with a rank-1 simple-pole sheaf adds at most a bounded Swan, singularities only 0,∞). It is not geometrically an additive rank-one sheaf (rank 2). Thus it satisfies Löffel 2.3.2 with an absolute goodness parameter. Its value at 0 has magnitude ≤2 by the middle-extension weight bounds. No assumption a≠b here. For exactly one zero, the rank-1 inverse Artin–Schreier sheaf is irreducible and non-additive-linear by its pole at 0; hence gives a good trace of bounded conductor too (zero value at 0, given wild ramification). Uniformly,
K_s = G_s + c_s + d_s 1_{z=0} (ab≠0), |c_s|=s^-1/2, |d_s|≤sqrt(s)·1_{a=b}+3;
or K_s=−s^-1/2 G_s when exactly one zero; or the displayed delta for both zero. This is independent of any heuristic statistical independence of local sums.

## 2. Semiprime smooth bilinear estimate for Xi–Zheng §6.4

Take q=pr, p,r odd distinct primes, p≤X^.071, X^.5≤q≤X^.525, r≤X^.5 (thus r≥X^.429). Restrict to t≥.51 if desired to ensure p→∞ (p≥X^(t−.5)); the intended angular tail has t≈.524. In sieve06 notation use J instead of L for the short sieve variable, M≥X^.36, H=X^(-1+ε)MJq, K=X^εq/M, B≍HJ, C≍J². Both H≥1 (else discard empty block) and J≥1; H/J≤1, B≪q, C≪q. Hence 2K<r and all distinct nonzero k_i within |k_i|≤K are distinct nonzero modulo r. We only need pairs of *unit* k_i in trilinear expansion, so actually ab≠0 locally at both primes; zero-dilation formulas above are included for completeness, not needed to re-handle sieve06 nonunit original k.

Let w_b,w_c be fixed smooth cutoffs majorizing the support |b|≤4HJ, c∈[J²,4J²]; w_c has positive support. For k1≠k2, Poisson in b gives
T2(k1,k2) = (B/√q) sum_{ell∈Z, c unit} w_b_hat(B ell/q) w_c(c/C) K_q(ell c;ak1,ak2)
with the usual unit scaling of local arguments absorbed into a,b (CRT factors normalized transforms; nonzero/equal tests unchanged). Separate ell=0, where K_q(0)=q^-1/2 c_q(k1−k2), bounded by gcd(k1−k2,q)/sqrt q. The contribution is ≪ BC gcd(k1−k2,q)/q.

For ell≠0 truncate |ell|≤X^ε q/B with rapid decay, then smooth dyadic partition positive and negative ell. Negative sign is absorbed in local argument. Fourier-derived weight on each block has derivative bounds uniform if |ell|≲q/B; beyond that use rapid decay and polynomial derivative bounds, or absorb X^O(ε) in the Type I2 estimate (Löffel has polynomial dependence on derivative scale). Put Y0≍(X^ε q/B) C≍X/M, hence Y0≳q and Y0≤X^.64 up to harmless X^O(ε), which is strictly below r^(3/2)≥X^.6435 for sufficiently small ε. Each summand after CRT expansion from §1 is a bounded-conductor trace at each good prime times a constant or an indicator of divisibility. Remove (c,q)=1 by inclusion-exclusion (four terms). For G_p G_r with no removed divisibility, use Löffel at modulus q on dyad products AB≥q^(3/4): introduce a fixed smooth W(mn/Y)=1 over the product support after boundedly many subdivisions so that Y/4≤AB≤Y. Shorter dyads bounded trivially ≪q^(3/4), sufficient since Y0≥q. The sum of resulting bounds is ≪ X^O(ε) Y0 q^(-η) (η<1/8). The estimate applies also if local arguments are multiplied by fixed units, uniformly.

In every term losing the p-factor through an indicator p|ell c, impose p|ell or p|c by inclusion-exclusion; the corresponding scale product is at most Y0/p, unless no nonzero integer survives (then zero). The p-amplitude is ≤sqrt p+3. Terms from the constant c_p cost p^-1/2 without scale reduction. Apply Löffel at modulus r, with product ≤Y0≤r^(3/2). For the indicator term total upper scale Y0/p≥r; smaller product dyads below r^(3/4) are again covered trivially. This gives ≪ X^O(ε) Y0 p^-1/2 r^-η≪ X^O(ε)Y0 q^-η for either term. If removal of c multiples p also removes the p-trace, the p amplitude is bounded and scale reduced by p; same estimate. Additional divisibility restrictions can only reduce scales. For loss of the r-factor, K_r has no large spike since k1≠k2 mod r; constants cost r^-1/2, and deltas or removal of r multiples cost r^-1 in available scale. Bound p-factor by O(sqrt p), then r^-1/2 sqrt p ≪q^-η on the stated range (r exponent ≥.429, p≤.071). No cancellation or trace theorem for the modulus p alone required. Counts of positive or negative *nonzero* multiples on dyadic l and positive multiples c cost O(scale/d) if nonempty because then scale≥d/2. This is the reason to split ell=0 beforehand.

It follows that
T2(k1,k2) ≪ X^O(ε) [BC gcd(k1−k2,q)/q + C q^(1/2−η)]
for all off-diagonal pairs. Sum gcd over off-diagonal by writing gcd=∑_{d|gcd}φ(d), count positive nonzero differences ≤2K divisible by d as O(K/d); hence sum≪K²τ(q). Diagonal T2≪BC by Weil and bounded cutoffs. Thus
T2 ≪ X^O(ε)[BC K + BC K²/q + C K² q^(1/2−η)].

## 3. Sieve transfer and the actual improved exponent

Keep b=h1 j2−h2 j1≠0 and c=j1 j2 explicitly rather than collapsing to modular v. Energy T1=Σ_{b,c}|ρ(b,c)|²≪(HJ)² X^ε, using the divisor bound for j1j2=c: for fixed b and denominator pair the number of h solutions is O(1+H gcd(j1,j2)/J); summing over all tuples and using Σ_{j1,j2} gcd(j1,j2)≪J² log J yields asserted bound. This works directly without needing any small rational collision threshold.

Cauchy gives |Σ_unit|≤(M/√q) (T1 T2)^1/2; use the inherited prefactor X²/(MJ²) to bound R². Since BC K²/q≤BC K (K≤q), substituting H,K,B,C yields
R² ≪ X^O(ε)[ X^(1/2) M J² q^(3/2) + X J q^(7/4−η/2) ].
For M≤X^(.36), earlier raw Weil argument applies (sieve06), since n≤1/8 and t≤.525 give .36+.25+2.5*.525=1.9225<2. For the zero and nonunit k terms apply sieve06 as written; n≤1/8 and r≤X^.5 give its safe strict savings after decrements. The geometric main term/smoothing is unchanged. For M0=X^(1−t−δ), J0=X^(n−δ), η→1/8 after fixing desired sieve tolerance, one can therefore take
n_tri(t)=min{(1−t)/4,1−27t/16}
on .51≤t≤.525. Choose δ>0 then η sufficiently close to 1/8 that its loss is <δ/2, and ε small enough relative to δ and the .0035 upper-range slack; uniform asymptotic BT constant 2/(1−t+n_tri(t)) plus arbitrarily small fixed additive tolerance. Independent of reduced residue a.

This strictly improves the moment cap n_6(t) on a short portion of the tail (e.g. t=.523: n_tri=.1174375 versus moment .116375; t=.52374: .11618875 vs .1160975). Take the maximum with the proved sieve06 cap and compare angular quadrature only after referee confirms the cited theorem and conductor reasoning. Do not assume further closure. This is a reconstruction of literature transfer with explicit treatment of degeneracies, not a new primary analytic theorem or an effective onset bound. First remaining lock: pointwise W and the other deficit bands; separately independent audit of Löffel's sketch and geometry underlying good sheaves before use in a global proof.

- Coordinator audit: local identity verified separately; candidate transfer requires independent full review of the squarefree trace theorem, dyadic weight scales and Cauchy prefactor before using the gain. No paid calls, Lean unavailable, main/workflow unchanged. Companion finite checks are diagnostics only.
