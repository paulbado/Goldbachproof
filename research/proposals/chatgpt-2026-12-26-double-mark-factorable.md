# Mur II: general-denominator moment audit and a double-mark factorable Richert correction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / uniform actual two-/three-prime deficits
- **Status:** proposal, with an independently reconstructed analytic argument and exact scalar certificate; analytic proof still needs independent external/human review. No Wall II closure.
- **Assumptions:** standard divisor bound, Fourier inversion/Poisson, PNT, Mertens, and H. Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), 307–320, [Theorem 1 (7)–(9), pp.308–309](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf), DOI 10.4064/aa-37-1-307-320. We use the arbitrary factor split and coefficient independence stated in that theorem. No EH, GRH, FA/F, or unproved distribution hypothesis is assumed in the derivation, but the moment proof itself is a proposed argument, not formal certification.
- **Dependencies:** [#115](https://github.com/paulbado/Goldbachproof/pull/115) for C(N), λ,u, [#120](https://github.com/paulbado/Goldbachproof/pull/120) for the earlier conditional Richert correction and the ordinary unmarked factorable interface, [#121](https://github.com/paulbado/Goldbachproof/pull/121), head f96426d7c164e34845cf96cd8e09dfa053fa60c8, §§1–2,4–5 for geometric counts, centered switch, maxima and Poisson. Brice Pouly, [*Moments of modular fractions and the Brun–Titchmarsh inequality for almost all moduli*, Hexagon 2612.06898v1](https://hexagonmath.org/pdf/2612.06898v1), §§4–9 (24 Dec 2026) is the source of the full moment strategy including §7. The present audit explicitly reconstructs the non-prime-denominator steps missing in #121, rather than treating his proposed result as established by publication. The new arithmetic application below is the simultaneous factorable *double marking*, not a priority claim over Pouly's modular-fraction moment.

## Statement

Keep the definition of C(N)=C_2(N)+C_3(N) in #115, i.e. log-q-weighted incidences of odd labels ell≤P with multiplicity-counted Ω(ell)=2 or 3, least factor exceeding P^u(t), and q|N−ell for prime q on full dyads q∼Q, t=log_P Q. The fixed profile is

    λ(t)=max((14−1.667−10t)/14,1−1.667/6−t/2)−.0005,
    u(t)=2λ(t)/7.

Let C_low^least(N) be its restriction to .5001≤t≤.5551, and least prime factor between P^.1501 and P^.24885. Uniformly for even N in P^(5/3)≤N≤P^1.667,

    liminf_(P→∞) inf_N C_low^least(N)/P > .007.                 (A)

This is more than nine times the previous certified >.00075 strip lower from #121 (the strips are not identical; the current lower applies to genuine labels with unique least mark). No claim that the actual count increases, or that different strip lower bounds can be added. The 1.916P sufficient correction of #120 still requires its FA/F hypotheses and a global lower bound. The present one is far from it.

The analytic bridge is the full-denominator version of (M), (MM), (MR) in #121. In reduced, short-row form let R,H,Z,Q,T satisfy 1≤Z≤min(R,H), R≥1, Q≥1/2, T≥1, allowing H>R. Let a_(n,h) be common bounded-variation rows supported in intervals of length ≤Z and 0<|h|≤H. Define

    A_n(q,x,t)=1_(n,q)=1 sum_(h,(h,n)=1) a_(n,h) e_q(x h inv_q(n)) e(t R h/(H n)),
    F_r=sum_(R<n≤2R,r|n) A_n,   F=F_1,
    B_j=(ZR)^j (Q+R^j+H R^(2j)/(ZQT)),   B_0=Q.

With the positive smoothed measure μ of #121 §1, for every fixed j≥1 and ε>0,

    integral |F|^(2j) dμ <<_(j,ε) Y^ε B_j,   Y=2+Q+T+R+H.    (M*)

At full lengths H≤R and j≥2 the arbitrary numerator and denominator interval maxima of #121 (MM) hold for **all** common rows, including unreduced fractions. Then the arbitrary common sequence |β_n|≤1, not only prime-supported, is permitted in (MR):

    sum_(q∼Q) max_(a unit) sum_(m≤M) sup_(y∈[0,X],J)
          |sum_(n≤V,n∈J) β_n R_q(mn;a,y)|
        <<_(k,σ) X^(1−σ/200),                              (MR*)

for fixed k≥2,σ>0, Q≥X^.5, V≤Q^(1/k), M≤(X^k/Q^(k+1))^(1/(k−1)) X^(−σ). Here R_q(d;a,y)=1_(d,q)=1(#{l≥1: l≤y/d, dl≡a mod q}−y/(qd)). This has the same statement as Pouly Theorem 9.1; we verify its dependencies in the following extension/audit of #121.

## Proof or derivation

### 1. Extension of the geometric bound: all divisors r

Use the variation norm sup|a|+sum|a(h+1)−a(h)| ≤1. Subsequencing by a fixed integer does not increase it. For |t|≤Y^A, x≠0, and r≤2R,

    sum_(r|n) |A_n| <<_ε Y^ε (Z+R/r).                       (1)

If (r,q)>1 the sum is zero. Expand 1_(h,n)=1 by Möbius; for f|n, f>Z, at most one multiple of f lies in the row interval, contributing ≤sum_(r|n) τ(n) ≪Y^ε R/r in total. For f≤Z put n=fm,h=fl. With u0=r/(r,f) we have u0|m; the row length in l is ≤Z/f, and its phase is α=x inv_q(m)/q+tR/(Hm). Choose an integer z0≡x inv_q(m) mod q with |mz0+tRq/H|=qm||α||. This product mz0 is nonzero and lies in a unique residue class modulo qu0 since (q,u0)=1. At distance scale |mz0+tRq/H|≤2^l qR/Z there are O(1+2^l R/(Zu0)) products, each with Y^ε factor pairs, because magnitudes are polynomial in Y and nonzero. The finite geometric row majorants are O((Z/f)2^(−l)), with a single central bin and O(log Y) bins. Thus the total is at most Y^ε times

    sum_(f≤Z) (Z/f)(1+(R/Z)(r,f)/r) ≪ (Z+R/r) Y^ε,

using sum_(f≤Z)(r,f)/f ≤ τ(r)(1+log Z), proved by summing over common divisors. This works if H>R, if x is nonunit, and if a row crosses zero (the term h=0 is zero).

For fixed A0 the following pointwise consequences hold:

    sum_(r≤2R) τ(r)^A0 |F_r| ≪ Y^ε R,
    sum_(r>R/Z) τ(r)^A0 |F_r|² ≪ Y^ε ZR.                  (2)

The first follows by reversing divisibility and using (1) at r=1; the second follows from |F_r|≪Y^ε Z in that range. This includes composite r. Polynomial tails in t outside |t|≤Y^A with fixed A>1 can be made O(Y^(−B)) inside any fixed-degree integral by Schwartz decay.

### 2. Pairwise coprime denominators: centered switch, including general support

The count of real small sums in #121 §1, equations (2)–(3), holds unchanged with *all* denominators R<n≤2R. Its proof drops the coprimality and weights before counting real sums: for each interval of integers of length Z, the nonzero nearest-integer product nz0 has at most Y^ε integer divisors, not merely prime divisors. The z0=0 case has the same majorant min(Z,O(H/|t|)). Consequently the stated count and the dyadic harmonic error bounds apply when H>R as well.

For tuples with pairwise coprime n_i and (h_i,n_i)=1, put Dprod=prod n_i and Δ=sum_i h_i Dprod/n_i after absorbing signs. Modulo n_i the single term is a unit, so (Δ,Dprod)=1, Δ≠0. This is needed BEFORE switching moduli; it would fail for short rows without the reduced-fraction condition. The harmonic main terms, substitution d=Δ/q and Fourier separation of the weight in #121 §2 apply verbatim, because they only use these properties and the real small-sum count. In particular d can be composite, the class sum excludes zero and the coprimality (d,Dprod)=1 is equivalent to the separate restrictions (d,n_i)=1.

Replace the prime-only random signs removing distinctness by the following identity for each pair i<l. Assign independent signs ε_f of mean zero indexed by f≤2R. Then

    E[(sum_(f|n_i) μ(f) ε_f)(sum_(g|n_l) ε_g)]
          = sum_(f|gcd(n_i,n_l)) μ(f) = 1_gcd(n_i,n_l)=1.

Use independent families on every pair. The extra multipliers on each row are common to moduli/residues and depend only on that denominator, with size at most τ(n)^(2j−1). Normalize them away at a subpolynomial cost (this section uses only order j−1, not the same-order bootstrap). Now the proof of #121 §2 after Fourier separation works unchanged with (1) at r=1 and the order j−1 induction bound at all parameters, all reduced rows. On a complementary block D<|d|≤2D with S=max(1,U/D), U=H R^(2j−1)/Q, its cost is

    Y^ε R² B_(j−1)(D,S) ≪ Y^ε B_j(Q,T)

since D≪U/T and DS≈U. At j=1 use mass B_0=D; for j≥2 the three scale comparisons after division by (ZR)^j are (R/Z)D≪H R^(2j)/(ZQT), R^j/Z≤R^j and H R^(2j−1)/(Z² DS)≪Q. Thus the total pairwise coprime part is O(Y^ε B_j). The added tuples in the separated sums need NOT be coprime; no second complementary switch is made on those tuples.

### 3. General collision audit: explicit same-order contraction and the large-lcm term

Unlike prime support, partial gcd-sharing cannot be handled by equality partitions. We independently rederive Pouly §7. Let s=2j, η>0 fixed small, and initially restrict denominators to all prime factors >p0. Define K(Y0)≥1 as the supremum (also over common rows) of

    ||F||_s / [(YR)^η B_j^(1/s)]

over these restricted denominators and admissible parameters with Y≤Y0, or 1 if the supremum is smaller. Use the fixed smoothed measure μ; K is finite by trivial estimates and B_j bounded below. Define R0=R/Z. For any positive integer r≤R0,

    ||F_r||_s ≤ K(Y0) (YR)^η B_j^(1/s) τ(r) r^(−1/2−η).   (3)

If r contains a prime ≤p0, F_r=0. Otherwise n=rm. Impose (h,m)=1, expand (h,r)=1 by Möbius, put h=fl for f|r with f≤H, and in the new row impose (m,f)=1 and retain (l,m)=1. The new parameters are R′=R/r,H′=H/f,Z′=max(1,Z/f), Q′=Q,T′=T. The new residue is x f inv_q(r); for (r,q)=1 this permutes nonzero residues since f|r, and otherwise the term vanishes. The exact real phase is tR′l/(H′m). The new coefficients are common, their variation has not increased, and their denominator support is again p0-rough. Because r≤R/Z and f≤H, 1≤Z′≤min(H′,R′). Also Z′≤Z, H′/Z′≤H/Z, Y′≤Y and direct termwise comparison gives B′_j≤r^(−j)B_j. The factor (Y′R′)^η≤(YR)^η r^(−η) adds the extra power in (3). Summing the ≤τ(r) divisors costs no hidden Y^ε at this same order. This exact bookkeeping is essential.

Expand the noncoprime indicator by the finite Möbius product over pairs, i.e.

    1−prod_(i<l) 1_(gcd(n_i,n_l)=1)
       = −sum_(d_il|gcd(n_i,n_l), not all d_il=1) prod_(i<l) μ(d_il).

Each squarefree edge assignment d_il gives r_i=lcm_(l≠i) d_il and the signed integral of a product of F_(r_i) or their conjugates. It is valid to take absolute values AFTER this expansion; bounding just the union by nonnegative indicators in the original complex sum would not justify it.

For all r_i≤R0, Hölder and (3) give K^s (YR)^(sη) B_j times the sum of products of b(r_i)=τ(r_i)r_i^(−1/2−η), over nontrivial edge lists. For each prime p>p0, a nonempty chosen edge set meets at least two vertices. Its total weight is bounded by C_s p^(−1−2η), with C_s=2^s(2^(s(s−1)/2)−1), because each r_i is squarefree and τ contributes at most 2^s at that prime. Extending the edge lists to unrestricted squarefree integers gives bound

    prod_(p>p0)(1+C_s p^(−1−2η))−1
       ≤ exp(C_s p0^(−2η)/(2η))−1.

For example choose integer p0≥(4 C_s/η)^(1/(2η)), rounded up: the exponent is ≤1/8, and exp(1/8)−1<1/4. The small-r collision is therefore at most (1/4) K^s (YR)^(sη) B_j. No Y^ε is hidden in this term. This explicit cutoff is deliberately immense, not an effective global P threshold for the project.

For a large r_i, put

    L0²=sum_(r≤2R) τ(r)^(s−1)|F_r|²,
    Lbig²=sum_(R0<r≤2R) τ(r)^(s−1)|F_r|².

Pointwise in (q,x,t), select an index with r_i>R0 and sum squarefree edge variables over their finite domains. A variable d_il enters only the two nonnegative vertex factors; apply Cauchy–Schwarz to that variable, replacing each of these factors by its partial ℓ² norm. Successively eliminating edges produces the product of ℓ² norms over all incident edges at each vertex (successive squares and sums commute). For given lcm r of s−1 incident divisors, there are at most τ(r)^(s−1) such edge lists. Extending by zero for lcm>2R and summing over the s possible indices bounds the large-lcm contribution by

    s integral Lbig L0^(s−1) dμ.                            (4)

This graph contraction works on arbitrary edge lists, not just a pair of equal full denominators.

By (2), Lbig≪Y^ε (ZR)^(1/2) pointwise on |t|≤Y^A. From (3) and Minkowski in L^(s/2), the small-r part of L0 has norm L^s at most

    K(YR)^η B_j^(1/s) [sum_(r≥1) τ(r)^(s+1) r^(−1−2η)]^(1/2).

The sum converges by the fixed-degree divisor bound; the large-r part is also bounded by the same order using (2), mass O(Q), B_j≥Q(ZR)^j, with ε<η and K≥1. Therefore ||L0||_s≪_(η,s) K(YR)^η B_j^(1/s).

For s≥4 the identical change of variables using the order s−2 induction, not K, gives ||F_r||_(s−2)≪Y^ε τ(r) r^(−1/2) B_(j−1)^(1/(s−2)) for r≤R0. Minkowski and sum_(r≤2R) τ(r)^(s+1)/r≪Y^ε, plus (2) for large r, give

    ||L0||_(s−2)≪Y^ε B_(j−1)^(1/(s−2)).

Using (2) and Cauchy–Schwarz on L0^(s−1)=L0^j L0^(j−1) in (4), the whole term is at most

    C K^j (YR)^(jη) Y^ε [ZR B_j B_(j−1)]^(1/2)
       ≤ C K^j (YR)^(jη) Y^ε B_j.

At j=1 the factor L0^0 has norm given by the square root of mass O(Q), giving the same expression with B_0=Q. Tails in t are negligible without K. Choose the lower-order losses and pointwise losses to give ε<jη; all constants independent of Y0. The coprime part in §2 uses lower-order induction only and is O(Y^ε B_j) with ε<sη. After division by (YR)^(sη)B_j, taking the supremum gives (increasing the first constant for K=1)

    K^(2j) ≤ C1 + K^(2j)/4 + C2 K^j.

The positive-root bound on K^j is finite and uniform in Y0. This closes the same-order inequality without presupposing its value. It also clarifies why a bare harmonic r^(-1) bound with no reserved η cannot be absorbed.

Restore arbitrary denominators by the unique decomposition n=rm with r supported on primes ≤p0 and m p0-rough. For r≤R0, the derivation of (3) applies to this slice (r is now smooth, m rough). Its norm sum is finite after factoring out (YR)^η B_j^(1/s), since sum_(r p0-smooth) τ(r) r^(−1/2−η) is a finite-prime convergent product. For r>R0, (1) gives pointwise O(Y^ε Z) and the number of such smooth r≤2R is O_p0((1+log(2R))^π(p0)); these are admissible since Z≤sqrt(ZR) and B_j≥Q(ZR)^j. The pointwise bound holds for the sliced row family too, by setting unwanted rows to zero. Absorb logarithms by Y^ε, and choose η and these exponents arbitrarily small. For every order this proves (M*) by induction, with no assumption on the original denominator factors.

### 4. Maxima and removal of reduced-fraction condition

For reduced fractions apply #121 §4 (Fourier reproducing kernel, denominator binary-tree random signs, numerator tree; for j≥2 the powers (Z/H)^(j−1) and (Z/H)^(j−2) are nonnegative). This argument uses only (M*) and admits H≤R at full length. To restore unreduced fractions at full length, write g=gcd(h,n), h=g l,n=g m. In each slice 1≤g≤H the rows a_(gm,gl) have variation ≤1 and (l,m)=1; intervals become I/g,J/g. If (g,q)>1 the slice is zero. The modular fraction becomes l inv_q(m), R′=R/g,H′=H/g≥1 and H′≤R′. The reduced full-length (MM) at the new scales has norm at most g^(-1) times the original norm majorant, since H′R′=HR/g² and R′^(2j)≤R^(2j). Sum over g in norm (maxima also obey the triangle inequality), absorb log H in the arbitrary small exponent. Thus the unrestricted (MM) follows. The short-row reduced condition in (M*) is not removed prematurely, as doing that can produce identical fractions h/n=1 across all rows.

Apply the Poisson argument of #121 §5 with arbitrary n in place of primes p. It uses only |β_n|≤1 and the full (MM): inverse outer indices m distinct mod q because M≤Q; denominator rows common; integration in the Fourier parameter of the smooth cutoff costs X^(4η'), variation normalization X^(3η'), and the inflated numerator length costs X^η', for η'=σ/100. The block cost is precisely

    X^(ε+8η') X/(Q M1 V1) (Q M1)^(1−1/(2k))
                     [Q²(H0 V1)^k]^(1/(2k)),  H0=M1 V1 Q/X.

After dividing by X and taking the algebraic part to the power 2k the ratio is M1^(k−1)Q^(k+1)/X^k≤X^(−(k−1)σ). The loss ε+8η'=.09σ is less than (k−1)σ/(2k)≥.25σ. Smoothing endpoints and all logarithmic scales cost O(X^(1−η')log²X) as in #121, hence (MR*) with σ/200. Small blocks n=1 can be handled directly (a length-one denominator row contributes at most one per q,m, total QM≤X^(1−σ)); other dyads satisfy the moment scales. If coefficients are bounded by any fixed divisor power, divide by their supremum X^o(1) and shrink the saving. This proves the analytic interface required below. We have now reconstructed the general-denominator steps of Pouly's argument; the prime-only proof in #121 did not imply these on its own.

### 5. New factorable marking: allocate one prime to EACH factor

Let a≤t≤b be a small fixed exponent cell inside [.5001,.5551], and v≤log_P p≤V a fixed prime-mark cell. Put

    μ=2−3b−.001,  ν=a/2−.001,  Δ0=μ+ν−V,
    z=V+.0001.

Use k=2 and σ=.0005 in (MR*), so the common inner support is n≤P^ν, outer m≤P^μ. For odd labels ell=p m0≤P with odd cofactor m0 and ell≡N mod q, the sequence on m0 has reference mass Z_q=P/(2q) sum_(p in cell)1/p, and density 1/d on odd divisors d without q. Its remainder at d is sum_p R_odd,q(pd;N,P). The odd remainder is the exact difference R_q(pd;N,P)−R_q(pd;N inv_q(2),P/2), as in #120/#121. The region q|N contributes o(P) to log-weighted counts, and all q∤N have reduced residues.

Apply Iwaniec Th.1 to this cofactor sequence with sieve factor sizes P^μ and P^(ν−V), level P^Δ0, provided V<ν and 2z<Δ0. Its bounded factored coefficient pairs α_(d1,l), β_(d2,l) are independent of q and a (same sieve parameters and odd sieve primes). In each signed remainder, group n=p d2 and m=d1. The common β'_n=sum_(p d2=n, p in cell) β_(d2,l) has |β'_n|≤τ(n) and n≤P^ν, while m≤P^μ. Apply (MR*) to the signed sum, allowing the bounded outer coefficient and the log q weights. Thus the aggregate remainder is O(P^(1−c)) for some fixed c>0. This is a **factorable** level and NOT an assertion of absolute individual d-remainder control up to P^Δ0.

For the Richert term, mark also a prime r with b_r≤log_P r≤b_r+e, r≥P^z, and regard m0=r m1. The reference for divisibility in m1 is Z_q/r and the exact remainder at d is sum_p R_odd,q(p r d;N,P). Apply Iwaniec's upper sieve with split sizes P^(μ−b_r−e) and P^(ν−V), level P^(Δ0−b_r−e), cutoff min(P^z,P^((Δ0−b_r−e)/2)), on the sequence m1. Choose the same fixed split and cutoff for every r in the cell. This is possible for w<μ when r≤P^w. Its coefficients are common to r as well as to q because the theorem's (9) coefficients depend on the sieve parameters, not the input sequence; divisibility support on fixed odd sieve primes may be inserted in each factor. Sum these signed upper remainders with the nonnegative weights (1−log_P r/w). Group

    outer m = r d1,  α'_m = sum_(r d1=m) (1−log_P r/w) α_(d1,l),
    inner n = p d2,  β'_n = sum_(p d2=n) β_(d2,l).

Then |α'_m|≤τ(m), |β'_n|≤τ(n), and the **same** (MR*) applies. The remainder is bounded only after grouping, not by summing an uncontrolled individual estimate for every r. This avoids the erroneous inference of a full absolute divisor remainder at the product level. Use the original, unrestricted signed form (9), with its separate coefficient supports, before taking absolute values. We do not impose the optional additional condition on the product mn, because that could couple the two factors. Define zero-density terms for even divisors and those sharing q; their true count and remainder are zero. The true product d1d2, whether or not squarefree, has reference density 1/(d1d2) in the odd sequence whenever coprime to q. The density hypotheses (1),(2) of Iwaniec hold uniformly by Mertens and sum_(r prime≥w) 1/(r(r−1))≪1/log(3w) for the odd prime set. All parameters (and the finite coefficient families for fixed sieve approximation) can be held fixed within the t,v and r cells, so the common inner sequence requirement is not violated.

### 6. Least mark Richert inequality: no division by three

Fix w with z<w<min(μ,Δ0), h=1−v and η0=3−h/w>0. On the cofactors m0 with all prime factors >P^z use the same weight as #120,

    W(m0)=1−η0^(−1) sum_(P^z≤r<P^w prime,r|m0)(1−log_P r/w).

A squarefree cofactor with Ω(m0)≥3 has W≤0, a consequence of m0≤P^h and all omitted summands being nonpositive. Always W≤1, so after removing m0=1 and nonsquarefree m0 we obtain a lower bound for Ω(m0)=1 or 2. The removal costs o(P) uniformly in N in log-q-weighted incidence: m0=1 forces ell small; surviving nonsquarefree m0 implies ell divisible by a prime square ≥P^(2z), of which there are O(P^(1−z)) labels by sum_{r≥P^z}P/r². Each label has only O(1) marked factors and large q divisors of N−ell. The cutoff is >V, hence p is the UNIQUE least factor of ell. This is a stronger combinatorial condition than #121, eliminating the factor-three loss. Since v≥.1501>u(t) on the band, the counted labels really occur in C_low^least.

For 2z<Δ0<4z, the normalized lower linear-sieve main in units 2Z_q/log P is (2/Δ0)log(Δ0/z−1). The upper estimate for the r-marked cofactor in §5 has sieve parameter between 2 and 3 because Δ0−z<3z; the main coefficient is thus 2/(Δ0−b_r−e). Refine the finitely many r exponent cells and let e tend to zero after the uniform liminf. The normalized weight subtraction is no greater than

    I=(2/Δ0)log(w/z)+2(1/Δ0−1/w)log((Δ0−z)/(Δ0−w)),

the integral of 2(1−r/w)/(r(Δ0−r)) from z to w. Thus for each cell the normalized true Ω(m0)=1 or 2 coefficient is bounded below by

    B= (2/Δ0)log(Δ0/z−1) − I/(3−h/w).                     (5)

The lossless density integral is per dyad (P/log P)(log 2+o(1)) B log(V/v), by Mertens and PNT on q. There is no mark multiplicity across cells because p is unique least. All cutoffs and exponent splits are fixed for a t-cell and mark-cell; the power-saving remainder is uniform over all N. The sieve approximation parameter is fixed sufficiently small after choosing the numerical margin, then P→∞; r-cell refinement is a finite subsequent choice, not a growing-order moment assumption. Delete partial dyads at exponent boundaries with no loss except nonnegative terms in a lower bound.

### 7. Rational certificate and summation

Use t_i=.5001+.0005i, 0≤i≤110, v_l=.1501+.00125l, 0≤l≤79. For each t-cell set a=t_i,b=t_(i+1), and each mark cell v=v_l,V=v_(l+1). Retain only cells with V<ν, 2z<Δ0<4z, where μ,ν,Δ0,z are as in §5. Choose w from {.29,.31,.33,.35,.37,.39,.41,.43,.45} subject to the inequalities in §6; keep the maximum nonnegative certified lower coefficient (5). The companion uses rational log enclosures, lower rounding at 10^12, and proves

    sum_(i,l) .0005 max(0,B_certified) log(v_(l+1)/v_l) > .007.

The exact certificate returns a lower sum .007193855303 (3,494 positive grid cells). Its finite identity checks pass 4,096 general collision indicators, 46,665 contraction/inverse-phase identities, 115,664 scale comparisons and 56 signed double-mark grouping identities. The log-q dyads have exponent mesh log 2/log P, so summing the full dyads and all disjoint least-mark cells proves (A). The strict margin covers fixed sieve approximation errors and uniform o(P), including removal of q|N. No independent model of residues or heights, or passage from average N to every N, is used.

## First unsupported estimate / gaps

The proposed analytic proof (M*)–(MR*) requires independent review; in particular the exact same-order contraction and coefficient commonality in §5 are important audit points. We found no contradiction in §7 of Pouly's proof and have reconstructed the missing composite-denominator case, but this is not a claim of human/formal validation or priority on his theorem. The new weighted double-mark application is the quantitative novelty. The global C(N) lower bound on every putative BadFamily remains far out of reach. The general factorable theorem supplies a larger level, not a prime asymptotic or a removal of the parity problem. No effectivity threshold for P and no claim to close Mur II. Lean/Lake absent; exact arithmetic tests are finite algebra/scalar checks only. Main unchanged; no paid API call or rerun.

## Quantitative gain

The exact C label correction is now bounded below by >.007P on a slightly enlarged low strip, with unique least-prime marks instead of dividing by three, using a larger factored cofactor level and a second marked prime in the opposite factor. Compare #121's >.00075P. No addition of these overlapping bounds is permitted. The remaining uniform correction target is much larger.

## Next action

Extend factorable marking by using other orders k and alternative placements of marked variables, or a positive weighted combination of low-degree products across the complementary t band. Audit the upper/lower sieve coefficient interface independently. For the C-based proof the first target is still an all-height global deficit bound, not the existence of a positive low-strip correction.

## Supplement: same-cutoff upper budget, conditional on the remaining FA/F inputs

There is a separate, compatible improvement of #120 A by optimizing the moment order instead of using only k=2. This one **retains** the entire unaltered C(N) of #115; it does not subtract any new composite count twice. On the dyads of a fixed exponent cell [a,b] use the full (MR*) with an order k among 2,…,9, σ=.0005, fixed exponents

    μ_k=(k−(k+1)b)/(k−1)−.0005,   ν_k=a/k−.0005,
    Dexp=μ_k+ν_k.

Keep positive split exponents only and maximize Dexp. On a cell where Dexp/u(a)>3.5, the unmarked factorable upper sieve at split P^μ_k,P^ν_k, with exactly the original cutoff P^u(t), is available. Let s0=min(5,floor(100 Dexp/u(a))/100). Since u decreases in t, the actual sieve ratio at all t in the cell is at least s0. For s0>3.5 monotonicity of F gives a lower bound on the coefficient gain per unit t of

    [e^(−gamma)F(3.5)−e^(−gamma)F(s0)]/u(a).

For 3.5≤s≤5 use the exact delay formula from #120 §2. On x∈[0,2] the integrand log(1+x)/(2+x) is increasing: derivative numerator (2+x)/(1+x)−log(1+x) is positive there. Left and right rectangle sums with step .001, using the rational logarithm enclosures, thus certify the two required function bounds.

Sum the cellwise gains on t_i=.5001+.0005i, i=0,…,300, retaining only positive certified gains. The companion obtains >.026405320942 (rounded down; active orders precisely 2,3). Thus the previous certified budget <3.098226P, **assuming the same FA/F bounds as #115 on the remaining dyads and its endpoint inputs**, decreases by >.026P. Uniformly in N in the original narrow band this gives the strengthened conditional estimate

    Sigma_large(N) ≤ 3.073P − C(N) + o(P).
    C(N)≥1.907P on all hypothetical BadFamilies is sufficient,   (B)

since 3.073−1.907=1.166<7/6. At a failure the same log-mass argument as #115 forces C(N)≤(1.906334+o(1))P, a deficit of at least .0557P against the certified generic mean benchmark >1.96206P. The new upper estimate uses the reconstructed analytic moment and Iwaniec's unmarked factorable sieve, but the global baseline still invokes FA/F and endpoint hypotheses; it is not an unconditional wall closure. Compare #120 A's 1.916P sufficient target. The independent .007P strip lower in (A) is a partial lower bound for this same C(N), not an additional upper-budget reduction. All cutoffs stay fixed to the original u(t).
