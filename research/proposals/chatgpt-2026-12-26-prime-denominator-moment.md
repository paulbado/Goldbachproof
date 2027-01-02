# Mur II: prime-denominator moment by collision partitions; a uniform rough 2/3-prime strip

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / dispersion with a prime-marked factor
- **Status:** unconditional proposed analytic proof of a restricted moment and its marked remainder; self-contained argument subject to mathematical review, not a Lean-verified analytic theorem. Conditional status of the general-denominator result is unchanged. No Wall II closure.
- **Assumptions:** standard Fourier inversion/Poisson summation, divisor bound, PNT and Mertens, classical dimension-one linear sieve with absolute divisor remainders. NO assumption of Pouly's proposed Theorems 2.1 or 9.1, EH, FA/F, or distribution of primes in large progressions.
- **Dependencies:** project definitions and exact Richert-weight transfer in [#120](https://github.com/paulbado/Goldbachproof/pull/120), Part B, and [#115](https://github.com/paulbado/Goldbachproof/pull/115). Those parts are repeated below where material. Brice Pouly, [*Moments of modular fractions and the Brun–Titchmarsh inequality for almost all moduli*, Hexagon 2612.06898v1](https://hexagonmath.org/pdf/2612.06898v1), §§4–6, 8–9 (24 Dec 2026): source of the complementary-divisor strategy and the analytic interface. We present the needed estimates in the prime-only setting, replacing the entire general shared-prime argument (§7) by a partition/row-energy argument. This is a proof of a restriction, not a certification of his general theorem. The author of that preprint explicitly describes its analytic arguments as proposed, not human-verified.

## Statement

Write e(t)=exp(2πit), e_q(t)=e(t/q). Let R≥1, 1≤Z≤H≤R, and a_(p,h) be common complex rows indexed by primes R<p≤2R and integers 0<|h|≤H. Each row is supported on one interval of length at most Z (or at most Z+1 consecutive integers), and has variation norm at most 1, including jumps to zero. For t real, put

    A_p(q,x,t) = 1_(p,q)=1 sum_h a_(p,h) e_q(x h inv_q(p)) e(t R h/(H p)),
    F(q,x,t) = sum_p A_p(q,x,t).

For fixed integer j≥1, Q≥1/2, T≥1, Y=2+Q+T+R+H, and every ε>0,

    (1/T) integral_(−T)^T sum_(Q<q≤2Q) (1/q) sum_(x mod q, x≠0)
         |F(q,x,t)|^(2j) dt
    <<_(j,ε) Y^ε (ZR)^j [Q+R^j+H R^(2j)/(Z Q T)].               (M)

For j≥2, sharp t=0, with arbitrary numerator interval I and denominator interval J selected separately at each (q,x),

    sum_(q∼Q) (1/q) sum_(x≠0) max_(I,J)
         |sum_(p∈J,(p,q)=1) sum_(h∈I) a_(p,h)e_q(x h inv_q(p))|^(2j)
    <<_(j,ε) (2+Q+R+H)^ε (HR)^j [Q+R^(2j)/Q].                 (MM)

Here the full original rows may have arbitrary support in 0<|h|≤H and bounded variation; split the two signs if necessary.

**Marked remainder.** For X≥2, fixed k≥2, σ>0, Q≥X^(1/2), V≤Q^(1/k), 1≤M≤(X^k/Q^(k+1))^(1/(k−1)) X^(−σ), and common |β_p|≤1 on primes p≤V, let

    R_q(d;a,y) = 1_(d,q)=1 (#{l≥1: l≤y/d, dl≡a mod q} − y/(qd)).
    sum_(q∼Q) max_(a unit) sum_(m≤M) sup_(y∈[0,X], J interval)
         |sum_(p≤V,p∈J) β_p R_q(mp;a,y)| <<_(k,σ) X^(1−σ/200). (MR)

**Project consequence.** Keep precisely the original C(N)=C_2(N)+C_3(N) of #115/#120, i.e. log-q-weighted actual odd labels ell≤P, q|N−ell, Ω(ell)=2 or 3 with multiplicity, all factors exceeding P^u(t) for t=log_P Q and full dyads q∼Q. On the strip .5001≤t≤.5301, and mark exponents .1501≤log_P p≤.2476, let C_strip count those incidences having at least one such mark. Uniformly for all admissible N, 5/3≤K≤1.667,

    liminf_(P→∞) inf_N C_strip(N)/P > .00075.                    (C)

Unlike the .00023P bound in #120 Part B, this larger strip bound does not grant the proposed external general-denominator moment. It does NOT imply the global correction threshold.

## Proof or derivation

### 1. Smoothing, geometric bounds and small real sums

Use a fixed nonnegative smooth weight W supported on [1/2,3], at least 1 on [1,2]. Use a fixed nonnegative Schwartz function φ at least 1 on [−1,1], with smooth compactly supported Fourier transform. Such φ can be constructed from the square modulus of a suitably rescaled inverse Fourier transform of a smooth nonnegative bump. Let dμ denote T^(−1)φ(t/T)dt times the sum of W(q/Q)/q over q and nonzero x mod q. Its mass is O(Q). We prove (M) for μ. All constants below depend only on j,ε and fixed smooth cutoffs. Powers Y^ε may change by an arbitrarily small amount; take smaller ε at each of the finitely many uses. All induction scales and integration truncations used below are polynomially bounded in Y, so the final exponent can be chosen as stated.

Uniformly for x≠0 and |t|≤Y^A, where A is fixed,

    sum_p |A_p| <<_(ε,A) Y^ε R,     sum_p |A_p|² <<_(ε,A) Y^ε ZR. (1)

Indeed a row, by summation by parts and the finite geometric progression formula, is bounded by a constant times min(Z,1/||α||), with α=x inv_q(p)/q+tR/(Hp). Choose an integer z≡x inv_q(p) mod q with |pz+tRq/H|=pq||α||. For ||α||≤2^l/Z, pz lies in an interval of length O(2^l qR/Z) and is congruent to x mod q. There are O(1+2^l R/Z) such integral products, none zero. Their magnitude is polynomial in Y. Each has at most Y^ε possible p by the divisor bound. Partition the distances dyadically and sum the majorants O(Z/2^l); since Z≤R the result is O(Y^ε R) after absorbing logarithms. The same argument applies if the smallest distance is zero. The second inequality follows from the first and |A_p|≪Z. Tails outside |t|≤Y^A (A chosen sufficiently large, e.g. A=10) are smaller than any fixed negative power of Y after integration with φ, by Schwartz decay and the trivial polynomial bound.

For s=2j let each h_i range over such a row support with either sign, and define

    y=sum_i R h_i/(H p_i),   Δ=sum_i h_i prod_(l≠i) p_l,
    Dprod=prod_i p_i,        U=H R^(s−1)/Q,
    Δ/Q= U (Dprod/R^s) y.

No distinctness assumption is needed for the following real-frequency counting estimate, for L≥1 polynomial in Y:

    #{(p_i,h_i): |y|≤1/L}
       << Y^ε [(ZR)^s H/(Z L) + R^s].                           (2)

To prove it, take a smooth compactly supported nonnegative real-frequency majorant χ with Fourier transform nonnegative everywhere and bounded below by 1 on [−1,1] (rescaled autocorrelation of a bump). Integrate the product of unweighted row sums in the real characters e(tRh/(Hp)) against χ(t/L)/L. Absolute values bound it by the integral of the s-th power of their rowwise ℓ¹ sum. At real t the latter sum is

    << Y^ε [ZR/(1+Z|t|/H)+R].

For rows whose nearest integer to tR/(Hp) is zero, use the geometric progression majorant min(Z,O(H/|t|)). For all other rows the integer product pz is nonzero, lies within O(2^l R/Z) of tR/H on the l-th distance scale, and has at most Y^ε prime divisors. Summing as in (1) gives the R term. Now integrate (1+Z|t|/H)^(−s) over the real line (s≥2); its integral is O_s(H/Z). This proves (2). If 1/L is replaced by c/L for any fixed c, the same estimate holds with a changed constant.

Two consequences, obtained by dyadic decomposition of |y|≤s and (2), are

    sum_tuples min(1,Q/|Δ|) << Y^ε B_j(Q,T),
    (1/Q) #{tuples: |y|≤O(1/T)} << Y^ε B_j(Q,T),               (3)

where B_j(Q,T) denotes the right side of (M) without Y^ε and the summand at Δ=0 is 1. In the first bound, for U≥1 the counting bound gives (ZR)^s H/(ZU) times O(log Y), plus R^s times O(log Y). The first equals Q Z^(2j−1) R≤Q(ZR)^j, and R^s≤(ZR)^j R^j. For large |y| where the threshold in (2) exceeds 1, use the trivial count (ZR)^s; H/Z≥1. For U<1 the same first bound follows trivially from (ZR)^s. In the second bound (2) gives (ZR)^s H/(ZQT)+R^s/Q, dominated by B_j since Z≤R and Q≥1/2.

### 2. Distinct denominators: centered complementary modulus

Expand the moment as a signed sum of s=2j row factors, absorbing conjugation by negating the corresponding h and conjugating its coefficient. Write Dist for the contribution with pairwise distinct p_i. Then (Dprod,Δ)=1: modulo p_i the single surviving term is h_i prod_(l≠i)p_l, nonzero because 0<|h_i|≤H≤R<p_i. In particular Δ≠0.

Integration in t supplies the factor φhat(−Ty). Orthogonality over nonzero residues supplies the expression

    sum_(q≥1) W(q/Q) [1_(q|Δ) − 1_(q,Dprod)=1 /q].

The gcd restriction in the first term is automatic. In the divisor sum change q to the signed divisor d=Δ/q. For the two harmonic sums, Möbius inclusion-exclusion and the compact smooth support give, for either weight W(m/B) or W(B/m),

    sum_(m≥1,(m,Dprod)=1) weight(m)/m
      = (φ_Euler(Dprod)/Dprod) integral_0^∞ W(u)du/u
         + O(τ(Dprod) min(1,1/B)).

For justification, for each r|Dprod apply the one-dimensional integral comparison to the smooth function weight(m)/m with m divisible by r; it contributes 1/r times the integral and error O(min(1/r,1/B)). Summing the errors gives the displayed bound even for B<1. In the complementary harmonic sum take B=|Δ|/Q and only d of the sign of Δ. Thus the two main terms are identical, and their errors, with φhat restricting |y|≪1/T, are dominated by (3). Recombine using orthogonality:

    Dist = sum_(distinct tuples) (product coefficients)
           sum_(d≠0,(d,Dprod)=1) φhat(−Ty) W(Δ/(dQ))
              (1/|d|) sum_(x mod |d|, x≠0)
                         e_|d|(x sum_i h_i inv_|d|(p_i))
           + O(Y^ε B_j).

This formula keeps the zero-frequency subtraction. In particular it does not separately upper-bound the positive congruence count, which would lose the gain. Modulus 1 contributes zero to the centered sum.

Split |d| into dyads D<|d|≤2D, D≥1/2. On nonzero terms |d|≪_j U/T. Fix the sign of d, let S=max(1,U/D), and write ℓ=log(Dprod/R^s). Then DS≍_j U, T≪_j S. In variables v=Sy and ℓ, the weight φhat(−Tv/S) W((U/(dS))e^ℓ v), with a smooth cutoff in ℓ equal to one for 0≤ℓ≤s log 2, has uniformly bounded derivatives of every order and fixed compact support. Fourier inversion separates it as

    (1/S) integral_(t,w∈R²) b_d(t/S,w) e(ty)e(wℓ) dt dw,

with |b_d(z,w)|≪_B (1+|z|+|w|)^(−B), uniformly in d. Signs are included in d. The common row multiplier e(w log(p/R)) has modulus 1.

Remove distinctness inside this separated expression exactly, before taking absolute values, with the following elementary Rademacher identity. Independently for every pair i<l, assign independent signs ε_(i,l,p) to all primes p in the row family. Then

    1_(all p_i distinct)
      = E prod_(i<l) [(1+ε_(i,l,p_i))(1−ε_(i,l,p_l))].

Each pair gives expectation zero for equality and one for inequality. For each realization, the extra multiplier in each row depends on p only, is common to all d,x,t, and has magnitude at most 2^(s−1). Thus after normalization the sum factors into s row sums of the same admissible kind. This makes the prime support usable without divisors shared only partially.

We induct on j; set B_0(D,S)=D and use the mass bound for order zero. Bound two of the s factors by (1) (the real phase row signs or complex conjugates do not alter the bound). For each t shell of radius 2^l S, use Hölder on the remaining 2j−2 factors, using the induction bound at (D,2^l S). The smooth integration factor 1/S and the rapid decay give a convergent sum of shell estimates; the induction majorant is nonincreasing in T so B_(j−1)(D,2^l S)≤B_(j−1)(D,S). Integrate w by the same decay. Although b_d can vary with d, its absolute majorant is common; no row is allowed to depend on d. Large t,w tails are negligible by polynomial trivial bounds. Hence each dyad costs

    << Y^ε R² B_(j−1)(D,S).

For j=1 this is R²D≪H R³/(QT), which is bounded by B_1. For j≥2 divide the bound by (ZR)^j. Its three terms are

    (R/Z)D ≪ H R^(2j)/(ZQT),
    R^j/Z ≤ R^j,
    H R^(2j−1)/(Z² DS) ≪ Q/Z² ≤ Q.

These use only D≪U/T and DS≍U. Summing dyads with a logarithm absorbed in Y^ε proves |Dist|≪Y^ε B_j.

### 3. New simplification: exact partitions of repeated primes

For prime rows, the nondiagonal part needs NO smaller-denominator, same-order induction. Let Π_s be the lattice of partitions of the s indices. For a partition π put

    μ(π) = prod_(B∈π) (−1)^(|B|−1)(|B|−1)!.

The indicator of pairwise distinct p_i is sum_π μ(π) times the indicator that all indices within each block B share the same prime. Equivalently expand the product over pairs (1−1_(p_i=p_l)); grouping by connected components gives this identity. All partitions other than the discrete one have at most s−2 singleton blocks.

The full integrand |F|^(2j) minus the distinct contribution is therefore a fixed finite combination of partition terms. A singleton contributes F or its conjugate. For a nonsingleton block of size b its factor is sum_p A_p^u conj(A_p)^v, u+v=b, bounded by

    sum_p |A_p|^b ≤ (sum_p |A_p|²)^(b/2) ≪ Y^ε (ZR)^(b/2).

Here the actual sign convention is immaterial, since the original moment has j copies of F and j of its conjugate. If r is the number of singleton blocks, then r≤2j−2 and the absolute partition contribution under μ is bounded by

    << Y^ε (ZR)^(j−r/2) integral |F|^r dμ.

For j=1, r=0 and the mass bound gives O(Y^ε ZR Q). For j≥2, use Hölder and the order 2j−2 induction estimate on the full moment at (Q,T). With a=r/(2j−2),

    (ZR)^(j−r/2) [B_(j−1)(Q,T)]^a Q^(1−a)
       = [ZR B_(j−1)(Q,T)]^a [(ZR)^j Q]^(1−a) ≤ B_j(Q,T).

Both factors inside brackets are ≤B_j, directly from its definition and R≥1. The negligible tails in (1) are handled as before. Combining the distinct and repeated contributions proves (M) for the full smoothed measure, starting with j=1, hence also the claimed sharp-domain inequality. The prime restriction is essential: for composite denominators, a shared prime does not force full equality of rows. This argument grants no claim on the missing general case.

### 4. Both interval maxima and t=0

The frequencies Rh/(Hp) have magnitude at most one. Choose a Schwartz reproducing kernel ψ whose Fourier transform equals one on [−1,1]. Then any fixed restricted sum evaluated at t=0 is its convolution against ψ. Hölder with |ψ| majorizes its 2j-th power by a convolution of the 2j-th powers. Taking the maxima inside and summing dyadic t shells makes (M) with T≥1 applicable; the rapid tail and monotone majorant yield the bound with T=1 for fixed short rows.

For denominator intervals, decompose a common ordered range into binary blocks. Each interval is a disjoint union of O(log R) such blocks, at most two per level; the power of the maximum is bounded by a logarithmic factor times the sum of 2j-th powers over these blocks. At a fixed level use independent random signs on its disjoint blocks: for complex block sums v_B,

    sum_B |v_B|^(2j) ≤ (sum_B |v_B|²)^j
                       ≤ E |sum_B ε_B v_B|^(2j).

The row multipliers ε_B are common to all q,x, so the fixed-row bound applies to that expectation. This incurs only logarithmic factors. For numerator intervals similarly decompose into binary blocks at scale Z, after separating positive and negative h. There are O(H/Z) blocks. For each, the short-row bound with the denominator maximum already proved applies (cutting a row increases the variation norm by at most an absolute factor). At T=1, the total scale majorant is

    (HR)^j [(Z/H)^(j−1)(Q+R^j) + (Z/H)^(j−2) R^(2j)/Q].

Since j≥2 both exponents are nonnegative. Summing levels and using 2R^j≤Q+R^(2j)/Q proves (MM), with logarithms absorbed. The maxima may differ across q,x because every manipulation before averaging was pointwise. No unreduced numerator reduction is needed (p>R≥H).

### 5. Poisson yields the marked remainder (MR)

We give the analytic bridge rather than assume the external theorem. Fix k,σ; write η=σ/100. For each q,m and chosen unit a, replace 1_(0,y/X] by a smooth function P0 supported in [−1,2], with derivatives ||P0^(l)||∞≪_l X^(lη), uniformly, chosen after q,m,a. First prove the estimate with the sharp count replaced by the smooth count in l and the main term (X/(qmp)) P0hat(0). By Poisson on the congruence class of l (with an immaterial sign in the transform convention),

    R_smooth(q,mp) = X/(qmp) sum_(h≠0)
                      P0hat(hX/(qmp)) e_q(a inv_q(m) h inv_q(p)),

zero if (mp,q)>1.

Split m,p into dyads M1,V1, retaining the original range and allowing truncated endpoint blocks; the p=2 case can be put into (1,2]. Put H0=M1 V1 Q/X. By integrations by parts truncate the smooth signed h dyads at H≪X^(2η)H0, with error O_B(X^(−B)) after all polynomially many sums. Indeed MQ/X ≤ X^(−σ)(X/Q²)^(1/(k−1))≤X^(−σ), so the maximum |h| is less than V1 for X sufficiently large. If there is no h scale with |h|≥1, the tail estimate alone suffices.

For a retained signed h block introduce u=log(|h|V1/(Hp)) and b=sgn(h)HX/(qmV1). With a fixed compact cutoff in u equal to one throughout its relevant range, expand P0hat(b exp(u)) in its real Fourier integral. Since |b|≪X^(2η) and the moments of P0 on its bounded support are uniformly bounded, its coefficient c_(q,m)(t) satisfies

    |c_(q,m)(t)| ≪_l X^(2lη)(1+|t|)^(−l).
   
Thus the integral costs O(X^(4η)), and restricting it to |t|≤X^(3η) loses O_B(X^(−B)) after choosing l large enough. The resulting common rows have the form

    β_p (V1/p)(p/V1)^(−it) V0(h/H)(|h|/H)^(it),

where V0 is a fixed smooth dyadic cutoff; a convention-dependent factor 2π is harmless. Their variation norm is O(1+|t|)≤O(X^(3η)), by differentiation in h on an interval separated from zero. The true height is a fixed multiple of H and is ≤V1 for sufficiently large X. The denominator coefficients are common even though P0 and the interval J may vary per q,m. The functions c_(q,m) were bounded by a common absolute majorant before applying the moment.

Because m≤M≤Q, for each q their values a inv_q(m) are distinct nonzero residues among m coprime to q. Since V1^k≤Q, apply (MM), multiply by O(Q) to remove 1/q, and then use Hölder over O(QM1) points. The contribution is bounded by

    << X^(ε+8η) X/(QM1V1) (QM1)^(1−1/(2k))
                      [Q²(H0 V1)^k]^(1/(2k)).

The costs are X^(4η) for the Fourier integral, X^(3η) for normalizing variation, X^η for replacing H by H0, and X^ε from the moment. After division by X, the 2k-th power of the algebraic factor (excluding X^(ε+8η)) equals M1^(k−1)Q^(k+1)/X^k≤X^(−(k−1)σ). With ε=η the exponent loss .09σ is smaller than (k−1)σ/(2k)≥.25σ, leaving a power saving after summing all logarithmically many blocks. This proves the smooth estimate with saving at least η.

For the endpoints convolve the indicator with a nonnegative kernel of radius X^(−η). The absolute error is bounded by two nonnegative smooth endpoint bumps of integral O(X^(−η)), satisfying the same derivative bounds, even if their supports overlap. Apply the smooth estimate with |β_p| to their counts, plus their main terms of total size O(X^(1−η)(log X)²). Thus the sharp version costs O(X^(1−σ/200)). This holds uniformly over the individually chosen y,J and a for each q. Fixed divisor-power multiplicities in m are allowed at cost X^ε, shrinking the saving. This completes (MR) without using a general-denominator theorem.

### 6. Unconditional marked Richert transfer with enlarged strip

Take X=P and the project's original dyads and labels. Use k=2, σ=.0005; t=log_P Q, δ=2−3t−.001, M=P^δ. On a fixed mark cell v≤log_P p≤V0 in [.1501,.2476] with V0<t/2, (MR) applies with β_p the indicator of that cell and gives the full absolute remainder for the odd marked cofactor. In fact for odd d,p,

    R_odd,q(dp;N,P) = R_q(dp;N,P) − R_q(dp;N inv_q(2),P/2).

This identity counts the odd labels ell=pm with d|m, m odd, and main term P/(2qdp). Restrict q to prime q∤N, with weight log q, and put Z_q=P/(2q)sum_p 1/p. Then the absolute sum over d≤P^δ of all errors in the cofactor divisor counts from Z_q/d, with any fixed divisor power on d, summed over q with weight log q, is O(P^(1−c)) for some c>0. Uniformity in N follows from the maximum over reduced a. Excluded q|N are O(1) and altogether cost o(P), counting even all labels. Here only prime support in (MR) is required.

Let z=.15,w=.375,h=1−v, η0=3−h/w>0, and sieve m by all odd primes below P^z. On the survivors use the weight

    Wm=1−(1/η0) sum_(P^z≤r<P^w, r prime, r|m) (1−log_P(r)/w).

For squarefree m with ≥3 prime factors, the indicated sum is at least 3−log_P(m)/w≥η0; discarded factors r≥P^w would have nonpositive summands. Thus Wm≤0 on them, and Wm≤1 on every m. Drop m=1 and nonsquarefree m at aggregate positive cost o(P): m=1 forces ell≤P^.2476; nonsquarefree survivors force ell divisible by r² for prime r≥P^.15, giving O(P^.85) possible labels by the elementary sum of reciprocal squares. A label has bounded mark multiplicity and O(1) large prime divisors of N−ell. The original cutoff u(t)=2λ(t)/7 is strictly below .15 on the strip, as checked from #115's affine branches (uniform K in [5/3,1.667]); so every remaining label really belongs to C(N). Boundary primes where an equality is possible have negligible total contribution.

The ordinary lower dimension-one sieve, normalized by 2Z_q/log P, gives coefficient 2 log(δ/z−1)/δ (2<δ/z<4). To upper bound the term subtracted by the weight, split r into fixed exponent cells [b,b+e]. Apply the upper sieve on m/r with divisor level P^(δ−b−e−small slack) and cutoff the minimum of P^z and the square root of that level. Then its sieve parameter is between 2 and 3 because δ−z<3z; the main coefficient normalized as above is 2/(δ−b−e−small slack). The combined divisor r times the upper-sieve divisor stays ≤P^δ. The full absolute divisor remainder absorbs the multiplicity of such decompositions, bounded by a fixed divisor power. Refining the cells and slack after taking the uniform asymptotic limit gives the normalized weighted subtraction

    I(δ) = integral_z^w 2(1−b/w)/(b(δ−b)) db
         = (2/δ) log(w/z) + 2(1/δ−1/w) log((δ−z)/(δ−w)).

All denominators positive. The lower coefficient of actual cofactor Ω=1 or 2 is therefore

    B(δ,v)= (2/δ) log(δ/z−1) − I(δ)/(3−(1−v)/w).

On the entire grid used below δ∈[.4087,.4987], hence 2z<δ<4z, δ>w, δ−z<3z. The first term is increasing in δ (derivative has sign δ/(δ−z)−log(δ/z−1)>0 for δ/z≤4), I decreases in δ by its positive integral formula, and the denominator of its subtraction increases with v. Therefore the worst coefficient per rectangle is at its upper t and lower v corner.

Use the grid t_i=.5001+.0005i, 0≤i≤60 and v_j=.1501+.0025j, 0≤j≤39. For each cell keep only a positive certified lower B at (δ=2−3t_(i+1)−.001,v_j). Mertens for the marks and PNT on the q dyad give a log-q-weighted main term per dyad

    ≥ (P/log P) (log 2+o(1)) B(δ,v_j) log(v_(j+1)/v_j).

Errors uniform on the fixed compact parameter ranges, and there are only finitely many grid cells. On each q all labels counted positively have Ω(ell)=2 or 3, so are counted by at most three marks across the disjoint v-cells. Divide by 3. Discard dyads crossing strip boundaries, only O(1) per t-cell. Riemann summation over the full dyads (mesh log 2/log P) yields

    liminf inf_N C_strip(N)/P
       ≥ (1/3) sum_(i,j) (t_(i+1)−t_i) max(0,B(worst corner))
                                        log(v_(j+1)/v_j) > .00075.

The companion certifies this strict inequality by rational log enclosures and tests the collision algebra, congruence switch, and the odd-count identity. The strict margin permits all uniform o(P) terms (and the fixed additional sieve approximation/slack chosen sufficiently small). This is an asymptotic bound for actual labels, not a heuristic expected density.

## First unsupported estimate / gaps

The analytic derivation (M)–(MR) is proposed for independent review. In contrast to #120 Part B, it does not assume the new external theorem as a black box. In particular §3 replaces the same-order induction on general composite denominators; that case remains unaudited. Part A of #120 uses general factorable coefficients and is STILL conditional, not implied by this prime-only proof. The bound (C) is very far from the global correction threshold. No effective global threshold for P is supplied by the asymptotic sieve proof, no exceptional N is removed, and no Goldbach theorem is asserted. Lean/Lake not installed in the accessible environment; finite exact tests are not a formal analytic proof. No paid API use or rerun. Main unmodified.

## Quantitative gain

A new prime-only moment proof via exact equality partitions and pointwise row energy, with a full marked remainder power saving. The strip of actual rough 2/3-prime incidences increases from the previous conditional >.00023P to >.00075P with no external conjectural theorem in the proof. The relevant remaining problem is not positivity on this narrow strip but a sufficiently large uniform correction across the full band, or a substantially improved unconditional upper budget.

## Next action

Audit the complementary switch and scale uniformity independently, especially the common-coefficient condition in (MR); then optimize cofactor weights and combine prime-supported marks with the ordinary upper sieve on larger strips. The global BadFamily correction and the general-denominator factorable upper sieve remain the first major missing estimates. Do not apply the prime-only collision argument to composite denominators.

## Supplement: disjoint least-prime subtraction gives a stronger unconditional low-band prime upper estimate

Keep the same actual log-q-weighted large-modulus prime incidence convention, and define S_prime(T;N) as the sum of log q over full prime-modulus dyads with t in T=[.5001,.6501], all odd *prime* labels ell≤P satisfying q|N−ell. We derive, independently of FA/F and any general-denominator moment,

    limsup_(P→∞) sup_N S_prime(T;N)/P
        ≤ integral_T 2/(1−t) dt − .034.                       (U)

The strict gain is relative to the ordinary Brun–Titchmarsh main coefficient for this band, not the global #120 conditional budget. This uses ALL rough composite labels; some may have more than three factors. It must **not** be added to a separate subtraction of C_2+C_3 on the same band without checking overlap.

**Upper sifted count.** Put a(t)=1−t−.001 and z(t)=a(t)/3. For odd labels ell≤P and q∤N prime, the trivial per-divisor remainder is O(1); summed over d≤P^a and q∼Q with log q weight, it is O(P^(.999) log P). Since primes q exceed P^z, the density for odd d supported on primes below P^z is exactly 1/d. The dimension-one upper sieve with parameter s=3 has e^(−gamma)F(3)=2/3; by Mertens the log-weighted upper coefficient for all rough labels is 2/a(t) per dyad, in units P log 2/log P. Prime labels below the cutoff cost o(P) on this entire compact band (at most O(P^(max z) log P) across all dyads, by the bounded number of prime divisors >P^.5001 of N−ell); q|N likewise cost o(P).

**Disjoint lower composite count.** Use dyadic t mesh cells t_i=.5001+.001i, 0≤i≤150, and a reciprocal-mark grid v_j=.0025j, 0≤j≤100. Keep only cells with v_j≥z(t_i), v_j>0, and choose k among 2,…,20 for which v_(j+1)<t_i/k and δ_k(t_(i+1))>2v_(j+1), where

    δ_k(t)=(k−(k+1)t)/(k−1)−.001
          = a(t)−(2t−1)/(k−1).

Use the k giving maximum δ_k(t_(i+1)) among those admissible. Then (MR) with σ=.0005 applies on this whole t cell to the prime indicator in the v-cell and gives the full absolute cofactor remainder at level P^δ_k(t), even with divisor multiplicities and parity restriction as in §6. Sieve the cofactor m by odd primes ≤P^v_(j+1), so that for every survivor m>1 the marked prime p is the unique least factor of ell=pm. Every such ell is rough for the initial cutoff on this t cell; boundary equality, if present, is removed at o(P) cost. Thus counts from the distinct v-cells are disjoint, without any division by three. No restriction on Ω(m) is required for this particular prime upper bound. The lower linear sieve at s=δ_k(t)/v_(j+1) has 2<s≤3, since δ_k(t)≤a(t), v_(j+1)>v_j≥z(t_i)≥z(t). The same computation of the odd main mass as §6 yields the lower coefficient

    b_ij = (2/δ)log(δ/v_(j+1)−1) log(v_(j+1)/v_j),
    δ=δ_k(t_(i+1)),

per dyad in units P log 2/log P. Monotonicity in δ used here follows from the same derivative on 2≤s≤3. Drop m=1 at o(P) cost. Subtract these true composites from the upper sifted count: pointwise in the height N, the difference bounds the actual prime count, without making an independence assertion.

The rational companion certifies, for the displayed grid,

    sum_(i,j) (t_(i+1)−t_i) b_ij > .03613,
    sum_i (t_(i+1)−t_i)
          [2/a(t_(i+1))−2/(1−t_(i+1))] < .001724.

The second is an upper rectangle sum for the nonnegative increasing slack loss. Taking full dyads and the uniform asymptotic limsup gives (U), since .03613−.001724>.034. Only finitely many fixed k and cutoff configurations are used. This is another consequence of the prime-supported theorem, not of the still-unverified general factorable upper sieve. It gives a uniform strip budget improvement exceeding .034P, but not the total saving required for Mur II.
