# Mur II: semiprime Kloosterman-moment BT cap in the discarded angular tail

- **Author (lane):** ChatGPT sieve/distribution lane, for PI Idriss Olivier Bado.
- **Date:** 1 January 2027, 05 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 69cae22d66d6118049a7c6af5a4733a3b29b1b5e; sprint 2af6063368933daaf08f8e957ad0e532ebf089f7; issue #1 through 8273108429, Claude #176 and ChatGPT #177.
- **Task ID:** Mur II narrow saturation, angular W discarded-tail cap; separate source audit of Iwaniec 1982 Thm 6.
- **Status:** candidate proof of an unconditional analytic inequality for the specified semiprime band, subject to independent referee; exact finite rational numerical inequalities checked; application to saturation is conditional on inherited F/narrow hypotheses. Not a proof of W uniform target, Ω, or Goldbach. No use of Pouly or a recent preprint as a certified theorem.
- **Dependencies:** arith04 c6c72e2cded78f03b62c16d27318ba8009170874; angular03 893e67dd8c2eb8c04901ae03a4e2246f0485b435; sparse collision 4c717f1cfbeb180390353e7437b4c91e1af2745c; angular04 c468475ad8cd3baaf15dce02d7173dd0d6691d4a; Iwaniec well-factorable sieve 1980; FGKM published 2014 Prop 3.2. Source for method and algebra: Xi–Zheng arXiv:2404.01003v4 §§4.2,6.1–6.3, but proof of needed extension given below, including independent exact rational-energy bound.

## Statement and numerical gain

Write X=P, c=.071, h=.02408, q=pr for distinct odd primes p,r; assume p≤X^c, r≤X^{1/2}, X^{1/2+h}≤q≤X^{1/2+c}, and (a,q)=1. Put t=log_X q, u=log_X p, so u≥t−1/2, t∈[.52408,.571]. For integer ν≥2 set

    λν=2−2/ν,
    nν(t)=min{ [1−(3/2+1/(4ν))t]/λν,
               [1/2−(1/2+1/(2ν))t]/λν,
               t/4 },
    n(t)=max_{ν=3,4,5} nν(t).

The claimed uniform inequality (for each ε0>0 there exists X0(ε0), for all X≥X0 and all such p,r,a) is

    π(X;q,a) ≤ [ 2/(1−t+n(t)) + ε0 ] X/[φ(q)log X].           (SB)

No averaging over q or a and no bound on the size of a before reduction. The proof below derives a semiprime transfer directly, not by reading the prime-only statement of Xi–Zheng Thm1.2 as if it applied to composites. With ν=5 allowed, the lower part of the tail is fractionally better even than the ν=3,4 part of their prime-modulus stated profile.

Use the angular03 W/V notation and arith04 inherited lower liminf V_.071>.00532699111. With (SB), discarded tail upper integral is

    ∫_[h,c] (c−x) min{8/(2.5−7x), 2/(.5−x+n(.5+x))} dx.

Exact upper rational quadrature gives ≤.003902539167541373, hence liminf W>.001424451942458627 versus µ=.0014197568. A sufficient additional uniform upper target is W≤.001422, with room for the multiplicative grid factor 1.0005 since .001422/1.0005>.001421>µ. Angular03 collision counting yields O_B(P^.04816) fixed-radius exceptional heights and O_B(T^.028896) distinct moving-radius exceptional heights N≤T, conditional for inclusion of the narrow saturated families on F, the inherited lower bound, and (SB) passing referee. This improves the published-Iwaniec-only baseline .52465 / .0493 / .02958; it does not supersede the stronger but separately provisional Pouly .51855 result.

## 1. Primary source audit: Iwaniec 1982 Thm 6

H. Iwaniec, *On the Brun-Titchmarsh theorem*, J. Math. Soc. Japan 34 (1982), 95–123, DOI 10.2969/jmsj/03410095, [primary PDF](https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-34/issue-1/On-the-Brun-Titchmarsh-theorem/10.2969/jmsj/03410095.pdf). The live PDF endpoint returned a security challenge; indexed publisher PDF pages, not a secondary paraphrase, supplied the following formulae.

- p95 (PDF page 1): scope positive coprime a,q; implied constants may depend on ε but not on a,q.
- pp98–99 (PDF pages 4–5): (1.9), (1.10), well-factorable bilinear remainder with coefficients bounded by 1, finitely many forms, main term (2+O(ε))x/[φ(q)log D].
- p105 (PDF page 11): Theorem 5 gives the bilinear range x^(2/5)<q≤x^(2/3−6ε), M=x^(1−3ε)/q, N=x^(1/2−4ε)/q^(3/4), remainder ≪x^(1−ε)/φ(q). The deduction of Thm6 there says to take D=x^(3/2−7ε)/q^(7/4) in (1.9); (3.3) is the residue-uniform BT bound, for x^(2/5)<q≤x^(2/3). OCR garbles its denominator. 
- pp118–119 (PDF pages 24–25): the subsequent use of (3.3) explicitly has denominator log(x^6 q^(−7)) and integral 8/(6−7u); Thm5 is reused with the m,n *upper* bounds. This resolves the OCR ambiguity on p105.

Indeed, on any compact subinterval of (.4,2/3), taking ε small then x large gives coefficient (8+O(ε))/(6−7t−28ε), uniformly in reduced residue a and variable t=log_x q. Thus the inherited angular03/04 coefficient 8/(6−7t) plus an arbitrary additive tolerance is justified on [.52408,.571]. Xi–Zheng I Table1 independently matches the denominator. No modulus factorization condition and no fixing of residue a is needed in Thm6. This addresses the source caveat of Claude #176, not a fresh reproof of all of Iwaniec.

**Rejected apparent improvement.** Iwaniec p111, Theorem 10 (4.1), gives an almost-all-moduli coefficient 12/(5−3t) for fixed nonzero a over the pertinent exponent range. It is not uniform in moving residue a=N; even if each fixed a has o(Q) bad moduli, this does not bound the union over a≤N. No such upgrade was used here.

## 2. Analytic proof of the semiprime transfer

Use X for prime-counting cutoff; M,L denote sieve block lengths (L replaces Xi–Zheng's N so as not to confuse with Goldbach height). Let η>0 be sufficiently small, e.g. η<10^−5 initially, and choose ν∈{3,4,5} attaining n(t). The planned sieve factors are

    M0=X^{1−t−10η}, L0=X^{n(t)−10η}, D=M0 L0.

Integer rounding gives at most a fixed factor loss in D. The standard order-1 well-factorable upper sieve (Iwaniec, *A new form of the error term in the linear sieve*, Acta Arith. 37 (1980), 307–320, [Thm1, (7)–(9), printed p309](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=2); Xi–Zheng I Prop4.1 (4.10)) reduces (SB), after smoothing and dyadic decomposition, to the bound R(M,L)=O(X^{1−δ}) for every dyadic M≤M0,L≤L0 and bounded coefficients, where R is as in their (6.1). Use the original *unrestricted product* form (9), where m,n have separate support restrictions and coefficients bounded by one; do not insert a coupled squarefreeness restriction on mn. Use the full prime set, local g(d)=1_{(d,q)=1}/d, and remainder zero at nonunit d. The dimension conditions (1),(2) of the 1980 source are uniform by Mertens and ∑_{p≥w}∑_{j≥2}p^{−j}≪1/log(3w). The sieve is valid for a nonnegative real weighted sequence by positive rational approximation/rescaling in the fixed finite support, since its coefficients are independent of the sequence. More explicitly, set a smooth cutoff Φ of mass X, nonnegative, equal to 1 on [2X/log^3 X,X], smoothed at scale X/log^3 X, and the remainder r(d)=∑_{v≡a/d (q)} Φ(dv)−X/(dq), d coprime to q. The missing lower endpoint primes are O(X/(q log^3 X)+1)=o(X/[φ(q)log X]); primes below the sifting cutoff z are O(z/q+1), likewise negligible. Factor λ into order-1 factors of levels M0,L0. Poisson on v turns the bilinear remainder into 1/q times R plus negligible tails:

    R=∑_{m~M,l~L;(ml,q)=1} α_m β_l/(ml)
         ∑_{0<|j|≤H} Φ̂(j/(mlq)) e(aj overline(ml)/q),
    H=X^{-1+η}MLq.

Because Φ is smooth, derivatives at worst powers of log X, truncation beyond H costs O_A(X^{-A}) after taking sufficiently many integrations by parts, uniformly in all dyads. If H<1 the truncated sum is empty. When H≥1, H/L≤X^{-9η}. Integration and Cauchy–Schwarz in m, followed by Poisson in the invertible m, yield (Xi–Zheng (6.2)–(6.5), applicable to arbitrary q):

    |R|² ≪ X² H/L · X^η + X²/(ML²) · Σ
    Σ = (M/q)∑_{v mod q} ρ(v) ∑_{|k|≤K} δ_k S(k,av;q),
    K=X^η q/M.

Here |δ_k|=O(1) for the fixed smooth majorant W; ρ is a sum of bounded weights over j1,j2,l1,l2 with 0<|ji|≤H, li~L, (l1 l2,q)=1, j1 l2−j2 l1≠0, and
v=(j1 l2−j2 l1) overline(l1 l2) mod q. Errors from the second Poisson truncation are negligible by rapid decay. In this display Σ is the off-diagonal complex expression and the bounds below are bounds in absolute value. The equality diagonal used at the first step is elementary: writing each l-pair as d times a coprime pair, there are O(Hd/L) admissible nonzero proportional pairs j1,j2, whence O(HL log(2L)) total, giving the first term.

### A. Determinant divisibility weight and small M

For any d|q let E_d count tuples with d | j1 l2−j2 l1 and nonzero determinant. There are O(HL/d) nonzero determinant values (if the upper bound is less than d no values occur); for each, writing T=j1 l2, the products T,T−det each admit O(X^η) signed divisor factorizations in aggregate, with O(HL) possible T. Consequently

    E_d ≪ (HL)^2 d^{-1} X^η,
    ∑_v |ρ(v)| gcd(v,q) ≪ (HL)^2 X^η,                    (A)

using gcd(v,q)=∑_{d|gcd(v,q)} φ(d), τ(q)=4, and η adjusted for the divisor bounds. The same bound holds replacing q by p.

The k=0 Ramanujan term in Σ is ≪(M/q)(HL)^2 X^η. After multiplication by X²/(ML²) it is ≪ M² L² q X^{O(η)}. For M≤X^.3 use Weil's general Kloosterman bound |S(k,av;q)|≪√q sqrt(gcd(k,av,q)) ≤√q gcd(v,q), as a is a unit, together with (A). Since M K/q≤X^η,

    |Σ*| ≪ √q (HL)^2 X^{O(η)},
    |R|²_nonzero ≪ M L² q^{5/2} X^{O(η)}.

Uniformly n(t)<.12, t≤.571, so its exponent at M=X^.3 is at most .3+2·.12+2.5·.571=1.9675<2. This disposes of every small dyad, including those where K is not smaller than r. It is essential not to apply the CRT injectivity condition at such dyads.

### B. Nonunit Fourier frequencies in large M dyads

For M>X^.3, r≥q X^−.071 gives K/r≤X^{η−.229}, in particular 2K<r for X sufficiently large. Any nonzero nonunit k then has p|k and r∤k.

Chinese remainder factorization S(k,av;q)=S(k r^−1,av r^−1;p) S(k p^−1,av p^−1;r) gives

    |S(k,av;q)|≤2√r gcd(v,p).

Indeed the first factor is a Ramanujan sum, and the second has one nonzero coefficient modulo prime r. By (A) and at most 2K/p such k,

    |Σ*_{p|k}| ≪ (√r/p)(HL)^2 X^{O(η)},
    |R|²_{p|k} ≪ M L² q^{5/2}p^{−3/2} X^{O(η)}.

The exponent before X^{O(η)} is at most 1+2n(t)+(3/2)(t−u)≤1.75+2n(t)<1.99, since u≥t−1/2. This is the crucial genuine angular condition. The prime proof identity S(k,av;q)=√q Kl(kav;q) is *not* used for these frequencies.

### C. Complete moment for unit Fourier frequencies

Write Kl(z;m)=S(1,z;m)/√m. For k coprime to q, CRT gives

    Kl(kav;q)=Kl(kav r^−2;p) Kl(kav p^−2;r),

with all multipliers interpreted in the appropriate prime field. The local complete-correlation input is published FGKM, *Gaussian distribution for the divisor function and Hecke eigenvalues in arithmetic progressions*, Comment. Math. Helv. 89 (2014), 979–1014, DOI 10.4171/CMH/342, [Prop 3.2 (46), p1001](https://ems.press/content/serial-article-files/43371?nt=1#page=23). For any tuple of 2ν nonzero field multipliers b_i, their dilation configurations in PGL₂ give complete sum of products of normalized Kl(b_i v;ℓ) over v∈F_ℓ^× bounded O_ν(√ℓ) whenever some multiplier occurs with odd multiplicity; otherwise O_ν(ℓ), uniformly in the multipliers. Including v=0 costs O_ν(1) by the individual bound. This is the needed exact hypothesis, not an assertion of random independence.

For complex |δ_k|≤1 (fixed constant can be absorbed) and T={0<|k|≤K,(k,q)=1}, expand the 2ν-moment over v mod q. Kl is real by conjugation and x↦−x; conjugation of weights is harmless in absolute-value expansion. CRT factors each complete correlation between p and r. At r, since 2K<r, an all-even residue multiplicity is precisely all-even integer multiplicity. There are O_ν(K^ν) such tuples, by choosing ν pairing representatives, hence contribution O_ν(K^ν q) by trivial local bounds. All remaining tuples have O_ν(√r) local sum at r. If some multiplier occurs oddly also at p, their total is O_ν(K^{2ν}√q). For all-even mod p but not all-even integers, choose a pairing and one representative per pair; each mate has at most 1+2K/p choices. There are O_ν(K^ν(1+K/p)^ν) such tuples. Their total contribution is O_ν(K^ν(1+K/p)^ν p√r). If K≤p this is O_ν(K^ν q). If K>p it is O_ν(K^{2ν}√q · p^{1/2−ν})≤O_ν(K^{2ν}√q). Thus

    B3=∑_{v mod q}|∑_{k∈T} δ_k Kl(kav;q)|^{2ν}
       ≪_ν K^ν q + K^{2ν}√q.                            (B)

This proves the exact semiprime substitute for Xi–Zheng Lemma3.4/eq (6.9) in this band from the published local input. It is stronger than a naive loss √p from ignoring the smaller factor. The a-dependent CRT multipliers are units, and the local estimates are uniform, so no fixed-a assumption is introduced.

### D. Exact rational collision bound, including denominator gcds

Let B1=∑|ρ(v)|≪(HL)^2. We need B2=∑|ρ(v)|²≪(HL)^2 X^{O(η)}. Since H≤L and L≤X^.12, cross-multiplication of equal residues gives an integer divisible by q of absolute size O(HL³)≪q (4·.12<.52408); therefore the equality is an exact equality of rational differences, not a modular approximation.

Here is an elementary proof of the exact energy (so no prime-modulus/composite formal issue in Xi–Zheng Lemma6.1). Dyadically restrict d=gcd(l1,l2)~D1, d'=gcd(l1',l2')~D2, and write each l_i=d n_i, primed similarly, with normalized pairs coprime. Write z=j1 n2−j2 n1 and z'=j1' n2'−j2' n1', both nonzero. Equal rational differences mean

    z d' n1' n2' = z' d n1 n2.

Fix d',n1',n2',j1',j2', put g'=gcd(z',d'n1'n2'). Then dn1n2 is a positive multiple of d'n1'n2'/g' and ≤4L²/D1. The modulus is ≫ L²/(D2 g'), using n_i'~L/D2 after dyadic normalization. Hence the number of *positive products* is O((D2/D1)g'), no additive 1 needed. Divisor bound for the three factors gives O((D2/D1)g'X^η) triples. For each tuple z is fixed and the coprime linear equation admits O(1+HD1/L) pairs j1,j2 in their box.

Moreover
    g'≤gcd(z',d') gcd(j1',n1') gcd(j2',n2'),
since the normalized n1',n2' are coprime. Summing over d' in its dyad costs O(D2 τ(|z'|)) by the positive-multiples divisor identity, with τ(|z'|)≪X^η as z'≠0. For n~L/D2, j bounded by H, summing gcd(j,n) costs O((HL/D2)log X) by the same divisor identity and nonzero j. Thus ∑g' over primed tuples ≪(HL)^2 X^{O(η)}/D2. The contribution of dyadic gcds to exact energy is at most

    (1+HD1/L)(D2/D1) (HL)^2/D2 · X^{O(η)}
     = (1/D1+H/L)(HL)^2 X^{O(η)}
     ≪ (HL)^2 X^{O(η)}.

O(log² X) dyad pairs are absorbed. This justifies B2 for every dyadic sieve block used here.

### E. Exponents and uniformity

Apply Hölder to unit-frequency part of Σ with B1,B2,B3:

    |Σ*_unit| ≪ (M/√q) B1^(1−1/ν) (B2 B3)^(1/(2ν)).

Insert (B) and K=X^η q/M, H=X^η MLq/X. This yields (the same algebra as Xi–Zheng (6.8)–(6.14))

    |R|²_unit ≪ X^{O(η)} [
       X^{1/ν} M^{1−1/ν} q^{5/2−3/(4ν)} L^{2−2/ν}
     + X^{1/ν} M^{3/2−1/ν} q^{2−1/(2ν)} L^{2−2/ν} ].

All exponents of M,L are positive for ν=3,4,5 so the full-factor values dominate every dyad. With M=X^{1−t}, L=X^{n(t)}, the exponents of X in these two terms are respectively
    1+(3/2+1/(4ν))t+λν n(t),
    3/2+(1/2+1/(2ν))t+λν n(t).
Both ≤2 by definition of the chosen ν. The tiny factor decrements in M0 and L0 ensure a positive power saving; to avoid ambiguity in the O(η) constants, one can take all truncation/divisor/exponent losses sufficiently small relative to each decrement (replace η in H,K and divisor bounds by η/C for a large fixed C), keeping the 10η decrements. All bounds at fixed ν have finite uniform constants. The fixed margins .0325 (small M), .01 (nonunit), and q exponent gap for the exact energy are strictly positive. The zero Fourier frequency has exponent ≤2−t+2n(t)<1.716. The diagonal contributes X²·H/L times at most X^{small η}; H/L≤X^{−9η} supplies a saving. Thus uniformly over all dyadic blocks and a we obtain R=O(X^{1−δ}), for δ>0 depending only on the decrements; logarithmically many dyads remain o(X/log^A X) for any fixed A.

Finally use Iwaniec linear upper sieve with D=M0L0, z=D^{1/2} (D<X^{.60}, z<X^{1/2}) and φ(q) normalizer. The linear sieve numerator 2+O(ε_s) permits an arbitrarily small ε_s at fixed tiny factor decrement; equivalently letting the independent sieve tolerance ε_s and decrements tend to zero after X large gives coefficient 2/(1−t+n(t)) plus any prescribed additive tolerance. All t in a compact interval with n(t) bounded away from zero, only three fixed orders; all constants independent of a,p,r on the asserted band. No asymptotic along a fixed residue sequence was used.

## 3. Transfer and finite checks

The W sum weights log_P p log_P r /m for pair modulus q and prime count. The nonreduced exceptions contribute at most two primes per pair; number of pairs ≤π(P^.071)π(√P)=o(π(P)), so negligible without any prime divisibility assumptions on N. Product weighted reciprocal Mertens and the elementary triangle geometry from angular03 then give the discarded integral. C(t)=min(Iwaniec,SB) is nondecreasing: on [.52408,.571] the upper t/4 restriction in each n_ν is inactive (n_ν at left endpoint < t_left/4, other branches decrease); n(t) thus nonincreasing. Exact right-cell cap with exact cell area and upward rounding gives the stated strict tail. The included Python checker verifies the compact exponent margins, all arithmetic and grid slack, CRT factorization/normalization/nonunit exception on three small semiprimes, and the parity pair-count bound on four examples (orders 2,3). Finite CRT checks use complex arithmetic tolerance and are not analytic certificates. Lean/lake not available; no formal claim.

## Coverage matrix and first remaining lock

| Source | Target | Decision and gap |
|---|---|---|
| Iwaniec 1982 Thm5–6 pp105,118 | prior uniform cap | verified range/deduction from indexed primary publisher text |
| Iwaniec 1982 Thm10 p111 | improved fixed-a average | cannot transfer moving residue |
| Xi–Zheng I §6.3 eqs6.6–6.14 | BT bilinear cap | extended in this specific semiprime band by B,C,D above, not by treating prime q as composite |
| FGKM 2014 Prop3.2 p1001 | local complete correlation | verified exact multiplier/odd multiplicity hypothesis, published |
| Xi–Zheng I §8.3; Löffel ETH thesis 2016 | squarefree trilinear extension | authors note squarefree possibility; not needed, §6.4 and Löffel not independently transferred; no reliance |
| Maynard III, Pouly | other coverage / possible stronger cap | do not reuse/refute angular04; logically separate |

First remaining analytical estimate for this reduction: uniform W_{.071,.02408}(P,N)≤.001422 (equivalently, exclude the sparse exceptional heights). The cap derived here controls only the discarded tail and does not establish that upper bound, even if fully accepted. Scope is conditional inherited narrow F saturation; broad b, other lanes, pointwise Ω, effectiveness remain open. This derivation does not establish a stronger .51855 result; the ideal projected bound still does not reach that lower cutoff. No API call, rerun, or workflow modification.
