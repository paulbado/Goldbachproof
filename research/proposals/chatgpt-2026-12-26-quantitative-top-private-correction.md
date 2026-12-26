# Mur II: quantitative top-range sieve and correction of the private-power target

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / rank-deficit correction
- **Status:** quantitative implications proved *conditional on the existing analytic Proposition 16.2χ* as stated in the repository (not independently human- or Lean-verified); elementary correction unconditional. No uniform witness lower bound, no Mur II closure.
- **Assumptions:** P prime tending to infinity; N even, P^(5/3) <= N <= P^(12/7). Standard Selberg upper-bound sieve, weighted Mertens and Vaaler approximation; explicitly assume the uniform effective version of Proposition 16.2χ in the base repository.
- **Dependencies:** [prop-16-2-chi-top-range.md §§2,7](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/prop-16-2-chi-top-range.md); [WilliamsonMurII.lean](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/Goldbach/WilliamsonMurII.lean); [#112 (equation (3) only)](https://github.com/paulbado/Goldbachproof/pull/112). No use of #112's interpretation of its tiny threshold as a Mur II closing criterion.

## Statement

Let L=log P, m=π(P)-1, x_i=N-ell_i with ell_i the odd primes <=P, and n(q^a) the number of rows divisible by q^a. Put

    Σ_top = sum_{P/L<q<=P} log(q) n(q),
    J = sum_{q>=P} log(q) n(q),
    V = number of rows divisible by a prime q>=P.

All q in these sums are prime. Uniformly over the indicated band, conditional on Proposition 16.2χ,

    Σ_top <= (760+o(1)) P log L/L.                                  (1)

This gives an explicit growing top range and rate, rather than the unspecified diagonal choice in Corollary B1. For each real 1<=B<P define W_B and the polynomial filter C_B exactly as in #112. Then

    0 <= C_B - J <= (760+o(1)) P log L/L.                           (2)

The o(1) is independent of B and N. Let b be the number of nondeficient rows (existence of a private prime power, as in Lean). Then

    0 <= b - V <= (760+o(1)) P log L/L^2.                           (3)

Thus a BadFamily has J=V=0, and at least m-(760+o(1))P log L/L² deficient rows. The all-deficient case is neither required nor implied. In particular a sufficient signed-filter inequality for ruling out BadFamily in this band is now C_B > 761 P log L/L for all sufficiently large P and all N in the band. No proof of that lower bound is claimed.

## Proof or derivation

### 1. Scope correction to #112

The actual Lean predicates are BadFamily (every x_i is composite and all its prime divisors are <P), Private (some prime power occurs in just one row), Deficient (not Private), and MultipleDeficits (at least two deficient rows). BadFamily and MultipleDeficits do not assert that all rows are deficient.

Moreover the previous-rank condition forces a private prime! Let p be the prime immediately preceding P. Bertrand gives p>(P-3)/2 for P>=5 (small endpoints also direct). PreviousRankConditions supplies an odd prime j<=p with p|N-j. If another odd label shares that residue, their nonzero even difference is at least 2p>P-3, impossible. Thus n(p)=1, while p<P and hence p is *not* a witness counted by J. For B=P^t, fixed t<1, all sufficiently large hypothetical first failures satisfying the previous conditions have W_B>=log p. The tiny positive threshold in #112, eq. (5), is then automatically met on such a hypothetical failure, not a contradiction. The polynomial detector and local Smith identity remain valid. We withdraw the use of mere W_B>0 to rule out the actual BadFamily/MultipleDeficits. We do not claim to have found an actual BadFamily.

### 2. Quantitative version of top-range Theorem B

Write Q={prime q:P/L<q<=P}. Use the exact dual multiset and densities in B.1–B.3 of the cited source, with T=L, D=floor(P^(1/760)), H=floor(P^(3/760)). For all sufficiently large P, q>D². Use r_e for the signed rounding error at each odd squarefree e<D². The two endpoint fractional parts each equal a periodic residue function times a reciprocal phase after Fourier expansion. Even N gives odd b in the dual x_i=bq; the combined congruence class mod 2e exists for every residue of N, even noncoprime ones. Explicitly,

    A_e = Xcal/e + r_e,
    Xcal=(P-3)/2 * sum_{q in Q} log(q)/q
        = (P/2)(log L+O(1)).

Weighted Mertens with O(1) suffices; the 3DL small-prime correction and 6L integer-endpoint correction of B.1 and B.4 remain valid since log N/log(P/L)<3 eventually. The Selberg bound is

    Σ_top <= Xcal/G(D)+sum_{e<D²,e|Pi(D)} 3^omega(e)|r_e|+3DL,
    G(D)>= (log D)/2,
    sum_{e<D²}3^omega(e)<=D²(1+2log D)².

Here the first two expressions use the same odd-prime sieve as B.3; the weight is nonnegative.

Two refinements to B.4–B.5 matter when D,H grow.

* Fourier: the Vaaler approximation to the centered sawtooth with zero value at integers has coefficients -(2πih)^(-1)W(h/(H+1)), where W(t)=πt(1-|t|)cot(πt)+|t|, and 0<=W(t)<=1 for |t|<=1. The absolute-error majorant is (2(H+1))^(-1) times the Fejér kernel, with nonconstant coefficients bounded by 1/(2(H+1)). (W is even; on t<=1/2 use 0<=πt cot(πt)<=1, and on t>=1/2 use u=1-t and W=t(1-πu cot(πu)).) Thus the termwise triangle inequality costs O(log(2H)), not H, on the maximum of the exponential sums. The original sawtooth's integer values change only the endpoint correction bounded above. Reference: J. D. Vaaler, *Some extremal functions in Fourier analysis*, Bull. Amer. Math. Soc. (N.S.) 12 (1985), 183–216; see also the explicit formulation in Baier–Zhao, [Lemma 2.2](https://www.impan.pl/shop/en/publication/transaction/download/product/82887#page=4).
* Characters: for each h, G_h(q)=exp(-2πihβ_q/(2e)) on units modulo e, of modulus one. Orthogonality gives sum_chi |hat G_h(chi)|²=1 for the normalized coefficients. Cauchy–Schwarz bounds sum_chi |hat G_h(chi)| by sqrt(phi(e))<=sqrt(e), including e=1. The analogous other endpoint uses the inverse sign, also modulus one.

Split Q into O(log L) open intervals I⊂(3X/4,X) with P/L<X<=2P, plus endpoints. For every 1<=|h|<=H, every e<D², every character, and both signs, the phase parameter has |Y|=|h|(N-3)/(2e) or |h|(N-P)/(2e). The exact hypotheses of Proposition 16.2χ hold eventually:

    e<D²<=X^(1/10),
    0<|Y|<=H P^(12/7)<(P/L)^2<X²,
    rho=|Y|/X>=P^(2/3)/(5e).

In particular the analytic constant is independent of the increasing e and H. Let T_h denote either endpoint sum, with the log(q) weight. Prop. 16.2χ, followed by the sqrt(e) character loss, summation over intervals, removal of prime powers and endpoint handling, implies for an absolute fixed A

    |T_h| ≪ L^A (P e P^(-1/3)
                 + P e^(1/2+1/62) P^(-1/248)
                 + sqrt(P) sqrt(e)).

All logarithmic factors (including X>=P/L in the negative power) are absorbed in L^A. Removal of prime powers costs O(sqrt(P) L²) per character, a safe elementary bound before character summation. Each interval endpoint costs O(L), even with characters. No asymptotic in h or fixed modulus is being assumed.

Multiplying by the Fourier coefficient l1 bound, adding the constant term O(P/H) and 6L, and using the weighted sieve error sum:

    Σ_top <= P(log L+O(1))/log D
      + O(L^A [P D²/H + P D^4 P^(-1/3)
                + P D^(3+1/31) P^(-1/248)
                + sqrt(P) D³ + D² + D]).

A may increase by an absolute fixed amount; all estimates are uniform. With d=1/760 the five relevant exponents relative to P are 2d-3d, 4d-1/3, (3+1/31)d-1/248=-1/23560, -1/2+3d, and 2d-1 (the last also dominates d-1). All strictly negative. Thus the whole error is o(P/L^a) for any fixed a. Since log D=(1/760)L+o(1), this proves (1). This is asymptotic; no explicit usable finite P0 is extracted.

The constant 760 is a conservative choice: the same argument allows any fixed a>752 instead of 760 (D=P^(1/a), H=P^(3/a)) and gives a+o(1) in (1). In a general fixed band N<=P^(2-epsilon), also require 3/a<epsilon. Taking a→752 in this family of statements is valid for a limsup, but does not give one uniform error estimate in a. The bottleneck is the modulus loss and the 1/248 saving, not a sharp constant.

### 3. From top-range mass to a genuine witness

All q>=P that divide any row occur in exactly one row by the difference bound, and q²>N since N<=P^(12/7)<P². No row has two distinct such factors. Consequently they are included exactly once in W_B for every B<P and V<=b. To bound W_B-J:

* First powers q<=P/L: at most θ(P/L)=O(P/L) weighted singleton mass.
* First powers P/L<q<P: bounded by Σ_top.
* Powers q^a, a>=2, with unique owner: total weight <=sum_{2<=a<=log N/log 2} θ(N^(1/a))=O(sqrt(N) log N)=o(P log L/L).

Thus 0<=W_B-J<=(760+o(1))P log L/L. Equation (3) of #112 controls C_B-W_B by 4m log N/P⁴ (or zero for exact interpolation). Combining proves (2).

For the owner count, every base prime q can have at most one private owner: if two distinct rows carried private powers q^a, q^b, the smaller exponent would divide the other row too. Owners of private powers based on q<=P/L are therefore at most π(P/L)=O(P/L²). The remaining private owners with q<P are at most sum_{P/L<q<P} n(q) <= Σ_top/log(P/L). The latter counts even those owners whose private power is a higher power. Together with V<=b this proves (3). In BadFamily no q>=P divides any row, so J=V=0. This inference uses no probabilistic model.

## First unsupported estimate / gaps

The analytic Prop. 16.2χ inherited from the repository is explicitly conditional here: its separate-model/self-audit is not independent expert verification. The Selberg and Vaaler steps above do not repair any possible gap there. No effectivity threshold for the resulting asymptotic has been computed. Lean and Lake executables were unavailable in this environment. The exact finite companion checks 14,343 even-height families and 3,411 previous-rank instances, the multiplicative form of W_B=J+pollution, the owner-count inequalities, and all rational exponent constraints. One sample (P,N,p,j)=(101,2234,97,3) has p private but p<P; this is not a BadFamily counterexample. These checks validate the identities, not the asymptotic analytic bounds.

The first new unsupported estimate is C_B>761 P log log P/log P uniformly in the indicated band (or another sufficient improvement for J directly). Equation (2) makes this a legitimate sufficient criterion; it is not established. For Lemma Ω itself the unresolved middle interval (sqrt P,P/log P] remains of logarithmic width comparable to log P. This top improvement alone cannot remove it; the complementary bands and effectivity remain open.

## Quantitative gain (or quantified obstruction)

A fixed-top o(P) and an unspecified diagonal range become a uniform O(P log log P/log P) for P/log P<q<=P. A hypothetical BadFamily must have all but O(P log log P/log²P) rows deficient, despite a compulsory private previous prime under PreviousRankConditions. This replaces the false inference from a positive singleton statistic by a witness test with a quantified contamination budget.

## Next action

Seek a signed moment lower bound of order P/log^c P with c<1 (or positive linear order), or exploit the new sparse set of nondeficient owners to derive a deterministic joint-deficit obstruction. Do not reuse the tiny #112 positivity criterion as a BadFamily contradiction. The full middle-interval dispersion and proof of the analytic input still require work. No paid external API call, no workflow rerun, and no change to main.
