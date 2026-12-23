# Mur II. A two-sided local second moment for the unsplit covariance in one row

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [PR #93, a32aec2](https://github.com/paulbado/Goldbachproof/tree/a32aec2532a4ce108528713bbfb32fb154f04945)
- **Task ID:** issue #1, Mur II, signed dispersion before Cauchy in the determinant
- **Status:** proposed analytic proof, independent check requested. The lower bound uses a particular class of smooth label weights. No exceptional height is excluded.
- **Assumptions:** smooth Poisson summation, CRT, divisor estimates, one-dimensional quadratic stationary phase. No sieve theorem, prime distribution hypothesis or Kloosterman bound is needed here.
- **Dependencies:** [product energy, (1) and §1](chatgpt-2026-12-23-product-energy.md) and [#81 §1](https://github.com/paulbado/Goldbachproof/blob/9f1d9875731ceaeaef250f6580958a45cf7f5dba/research/proposals/chatgpt-2026-12-23-determinant-shifts.md) for the reciprocal transform. This supplement keeps all nonzero Poisson indices, both determinant signs and all stationary frequencies.

## Statement

Use the example of #93, with natural scales

    X=P^(5/3), Q=P^.98, R=P^(2369/9000), S=P^.019,
    H=R S Q/P, U=R H, J=X U/Q², V=X U/(R² S Q)=P^(2/3).

Fix odd squarefree A in [R,2R). Let (a,s) range over any subset of the odd squarefree integers in [R,2R) x [S,2S) with A,a,s pairwise coprime. Put M=A a s. Use a fixed nonzero nonnegative smooth w supported inside (1,2), and a real smooth compactly supported label weight W with Fourier convention exp(-2 pi i x t). Define

    F_b(h,q) = W_hat(h P/(2 b s q)),      k = h1 a - h2 A,
    C_as(n) = sum_(q integer, (q,M)=1) w(q/Q)
                sum_(h1 h2 nonzero) (-1)^(h1+h2) F_A(h1,q) conj(F_a(h2,q))
                                  e(n k inv_q(M)/q).

This is the smooth integer q covariance after the first Cauchy of #81, with external normalization removed. The q^(-2) factor from that application can be included as (q/Q)^(-2) in w. The height is 2n. Use the norm squared D^(-1) sum_n psi((n-n0)/D) |.|² of #93 with n0 in [X,2X], P^.84 <= D <= X/2. Coefficients b_as are arbitrary complex constants independent of n. Then

    || sum_(a,s) b_as C_as ||²
       << P^o(1) Q H² (1 + Q J/D) sum_(a,s) |b_as|².                    (A)

If s is fixed, D >= P^1.22 and W_hat(t) = e(-t/2) L(t) with L real nonnegative and L(0)>0, then

    || sum_a b_as C_as ||² >> P^(-o(1)) Q H² sum_a |b_as|².             (B)

For instance take W to be the translate to centre 1/2 of the autocorrelation of a nonnegative smooth bump with positive integral. A wide enough bump followed by scaling gives a majorant on [0,1], with no assertion of an optimal integral. Both bounds are uniform over the indicated rows, subsets and coefficient vectors. The fixed-s local mean square therefore has scale Q H² up to subpowers per unit of coefficient energy. Section 4 gives a simultaneous upper bound (D) with A also variable.

## Proof or derivation

### 1. Orthogonality in reduced denominators

Truncate both indices to 0 < |h_i| <= H P^xi with arbitrarily small fixed 0 < xi < .0001. All subsequent O(xi) exponent losses can be absorbed in an arbitrary epsilon by choosing xi sufficiently small. Schwartz decay gives an error smaller than any prescribed negative power, even after summation over polynomially many terms and normalizing sum |b_as|²=1. Since H/R=P^(-.001), the map to k is injective on this box and k is nonzero. Indeed A divides the difference of first indices for any collision, and A would divide h1 for k=0.

By reciprocity the frequency in n is

    -k inv_M(q)/M + k/(M q)  mod 1.

The reduced denominator outside A of its first part is d=as/gcd(as,k). Unequal d give distinct rational parts separated modulo one by at least 1/(A a s a' s'), which is >> P^(-(3 log_P R + 2 log_P S)) with exponent 7449/9000 < .84. The corrections are O(P^(-1+xi)). Thus the squared norm is the sum of squared norms over d up to arbitrary power saving by smooth Poisson in n. This step uses the exact q sum, so there is no stationarity approximation to sum across different d.

For a given d at most O(P^o(1) R S/d) pairs occur, by counting multiples and factoring. Write C_as,d for the part in that class. For fixed a,s let g_a=gcd(a,h2), g_s=gcd(s,k), so as/d=g_a g_s. The factors are uniquely determined by d,a,s. The number B of representations in that class satisfies

    B << H² P^(2xi)/(g_a g_s).

Indeed h2 is a nonzero multiple of g_a and h1 is in one class modulo g_s given h2, with g_s <= 2S << H. Consequently the Cauchy cost R S/d in this class is cancelled by its sparsity. There are only P^o(1) classes per pair. It remains for (A) to prove

    || C_as,d ||² << P^(O(xi)+o(1)) B Q (1+Q J/D).                       (C)

For fixed s the exact orthogonality argument also works with the label a/gcd(a,h2), the denominator outside A s. In particular the class labelled a is private to this a, since there is no other multiple of a in [R,2R). It consists precisely of (h2,a)=1. For the lower bound we can drop all other classes after squaring.

### 2. A uniform bound on the complete covariance of a slice

In fact (C) holds for any subset of B representations independent of n. Treat positive k first, splitting k into dyads U' and writing J'=X U'/Q², V'=X U'/(M Q). The reciprocal completion gives, for each representation and each positive stationary frequency y,

    Q/sqrt(M) K_n(k,y) integral f(x) e(nk/(M Q x) + y Q x/M) dx,

with K as in #93 and f(x)=(-1)^(h1+h2) w(x) F_A(h1,Qx) conj(F_a(h2,Qx)). The negative and zero frequencies and all y outside a fixed enlargement of y comparable to J' contribute negligibly. Indeed outside that range the derivative has magnitude >> V'+|y|Q/M, where V' >> P^.14 even at k=1. All fixed derivatives of f are uniformly bounded by Schwartz decay. Repeated integration by parts sums over the omitted frequencies. A nonempty stationary range requires J' >> 1 in the sense of a positive constant lower bound.

Put x* = sqrt(n k/y)/Q. The leading term is

    sqrt(Q/J') K_n(k,y) e(2 sqrt(n k y)/M + 1/8)
                           sqrt(J' x*/(2 y)) f(x*).

The second derivative at x* is 2 y Q/(M x*). Uniform remainder per term is O(sqrt(Q/J') |K_n(k,y)| / V'). For clarity, after factoring nk/(MQ) from the phase, write 1/x + z x = 2 sqrt(z) + ((sqrt(z)x-1)/sqrt(x))². This is a smooth change of variable with derivative bounded away from zero on the support for z in a compact positive interval. The quadratic integral follows by Fourier inversion against the Fresnel kernel. Replacing its multiplier e(-t²/(4T)) by one for T=nk/(MQ) costs O(T^(-1) integral t² |f_transformed_hat(t)| dt) inside the leading factor, uniformly finite by smooth compact support. The leading amplitudes have n derivatives O_j(X^(-j)) since x* depends smoothly on n/X in a compact range.

The normalized D-window norm of K_n(k,y) is O(|c_g(y)|/sqrt(g)) for g=gcd(k,M), by complete periods and the CRT formula in #93, as D >> M. Summing this upper bound over y comparable to J' costs O(J' P^o(1)) by |c_g(y)|/sqrt(g) <= sqrt(gcd(g,y)) and the divisor bound. The stationary errors in a dyad with B' representations thus have norm

    << P^o(1) B' sqrt(Q J') / V' = o(sqrt(B' Q))

for B'>0, since sqrt(B') <= O(H P^xi) and sqrt(J')/V' << J/V. Here H J/V has exponent -1551/9000. For the leading sum apply (1) of #93 at U',J'. The squared coefficient envelope after grouping is at most P^o(1) B' J' by injectivity, the divisor bound on product multiplicity and the same gcd calculation with squared weights. The main term is bounded by that envelope times Q/J'. This proves (C) after summing the dyads since J' << J P^xi. The other sign follows by reversing both indices and conjugating, using real W. This proves (A).

### 3. A lower bound without discarding the rest of the signed sum

Fix s and one private class from §1. Take positive k and select **all** leading terms with g=gcd(k,M)=1 and odd product p=ky in a fixed band [c1 UJ,c2 UJ] specified below. Denote their sum by T, with the common scale sqrt(Q/J) restored. In this band k is comparable to U and y to J whenever f(x*) is nonzero, because x* lies in (1,2). Thus (1) of #93 applies directly with fixed enlarged ranges.

Every contribution at the same selected product has the same complex argument when nonzero. Indeed A,a are odd, so (-1)^(h1+h2)=(-1)^k=-1. At q*=Q x* one has

    h1 P/(2 A s q*) - h2 P/(2 a s q*) = P sqrt(p/n)/(2 M).

The Fourier phases therefore multiply to e(-P sqrt(p/n)/(4 M)), independent of the representation. All remaining amplitude factors after extracting the common unit and K are nonnegative. In the grouped diagonal in (1) the squared sum dominates the sum of individual squares.

To quantify its size choose small fixed c>0 and take h1 and -h2 in [cH,2cH]. There are H² P^(-o(1)) choices with k odd and coprime to M. First choose h2 coprime to a. Given h2, exclude one residue for h1 at each prime of A and of s, and require parity opposite to h2. Inclusion-exclusion has error at most 2^omega(2As) in the latter count, with density phi(2As)/(2As), and similarly for the former count. Here 2c U <= k <= 8c U. For each n and each such pair there are >> J positive integers y odd with x* in a fixed closed subinterval where w is bounded below, since y=nk/(Q² x*²) ranges over an interval of length comparable to J. Both transform arguments have magnitude at most c and L is bounded below there for small c. The band [c² UJ/4, 256 c² UJ] contains all these products for X/2 <= n <= 5X/2. Take these constants as c1,c2. Consequently the main term of ||T||² is at least Q H² P^(-o(1)), using phi(M)/M=P^(-o(1)) and the bump mass.

It remains essential to control the inner product with the omitted terms. The stationary errors have norm smaller than H sqrt(Q) by a power by §2. For positive k in the larger product band [c1 UJ/2,2 c2 UJ], use #93 (1) on the union with T. Its grouped diagonal has no cross contribution between T and its complement, by selection of whole (g,p) classes. The error for the squared norms, and hence for the real part of the cross term by subtraction, is at most

    Q H² P^(2xi+o(1)) Q J/D,    Q J/D <= P^(-71/9000).

Outside the larger band, unequal rational frequencies remain separated by 1/M up to corrections O(P^(-1+xi)). At equal rational frequencies the derivative of the phase difference has size >> V/X because the square roots of products are separated by a fixed multiple of sqrt(UJ). The same derivative lower bound holds against every negative-sign term, since the square roots then add. Higher derivatives satisfy the corresponding scale bounds. Smooth Poisson gives arbitrary power saving as D V/X >= P^.22. This proves (B) by expanding the squared norm of T plus the remainder, retaining its nonnegative remainder square, and using the private-class orthogonality of §1.

### 4. Simultaneous variation of both outer factors

One can also bound the whole coprime block with a smaller loss than Cauchy over the R possible rows. Write C_Aas for C_as with its first index displayed, M0=R² S and Z=max(1/P,1/D). For arbitrary constant coefficients on admissible triples,

    || sum_(A,a,s) b_Aas C_Aas ||²
      << P^o(1) M0² Z Q H² (1+Q J/D) sum_(A,a,s) |b_Aas|².              (D)

For fixed s the multiplier M0² Z can be replaced by M0² Z/S. No separation estimate for distinct real phases at individual heights is asserted.

To prove this, use the exact reciprocal frequencies of §1 again. Group by the **whole** reduced denominator d=M/g, where g=gcd(M,k), and split g into dyads [G,2G). This costs at most a logarithm by Cauchy. In the fixed-s case split also by g_s=gcd(s,k), at divisor cost. Group further by the rational part alpha modulo one. For a given alpha let T_alpha be the sum of all its terms, including their small real corrections. The distinct alpha are separated by a constant times G²/M0². In the fixed-s case the denominators share the factor s/g_s, so the spacing improves by that factor using the least common multiple.

Inner products for distances exceeding P^(2xi) Z are negligible by smooth Poisson, since each real correction is O(P^(-1+xi)). For all nearer pairs use twice the product bounded by the sum of squares of norms. The resulting multiplier on sum_alpha ||T_alpha||² is

    O(1+P^(2xi) M0² Z/G²)

with the second term multiplied by g_s/s for fixed s. Within one d, distinct rational parts differ by at least 1/d, much larger than P^(2xi) Z. Thus sum_alpha ||T_alpha||² recombines up to negligible error into the sum over d of squared norms of the exact denominator slices, without any restriction on q other than the original coprimality. All negligible errors here are uniform after normalizing the squared coefficient norm to one, as there are only polynomially many summands.

For each d there are at most G P^o(1) triples, since M=d g and the number of ordered factorizations of M is P^o(1). Pay this cost by Cauchy. For each triple in the slice, g_A=gcd(A,k) divides h1 and g_a=gcd(a,k) divides h2. Thus B << H² P^(2xi) g_s/G by counting nonzero multiples, even without enforcing the congruence at s. Apply (C) and note that each triple appears at most a divisor number of times. The extra cost after sparsity is at most, apart from P^(O(xi)+o(1)),

    min(2S,2G) (1+M0² Z/G²) << S + M0² Z,

or, for fixed s,

    g_s (1+M0² Z g_s/(s G²)) << S + M0² Z/S.

Both first terms are absorbed, since M0²/P has exponent 818/9000 and M0²/(S P) has exponent 647/9000, both above .019. Letting xi be arbitrarily small proves (D). This uses only fixed coefficient vectors throughout.

### 5. A local count of large values for this block

Normalize |sum b_Aas C_Aas| by M0 H² sqrt(Q J), with |b_Aas|<=1 and a single fixed vector throughout the interval. For any interval of n in [X,2X] of length at most Q J, (D) implies that the number on which this ratio exceeds P^(-e/2) is at most

    P^(e+.001+o(1)).

Indeed take a smooth bump bounded below on the interval at scale D comparable to Q J, centred appropriately. Chebyshev gives at most

    P^(e+o(1)) (Q J) (M0²/P) / (M0 H² J)
      = P^(e+o(1)) Q M0/(P H²),

and the last factor equals P^.001 exactly. The estimate is uniform in the position of the interval. The normalization absorbs only a bounded multiple of M0 triples. The inequality also holds with e a fixed real number and the right side interpreted as an upper bound, possibly trivial.

For comparison with #81, the outer size bound from this coprime block at that ratio is, up to subpowers,

    P/(R S Q) sqrt(Q S) sqrt(M0 H² sqrt(Q J) P^(-e/2))
       = P^(1+(.301-e)/4).

This is direct substitution without determinant Cauchy. Thus at e=.302, outside at most P^(.303+o(1)) heights per interval, the displayed contribution has a power margin .00025. This is a comparison for a fixed smooth enlarged covariance block only. The coprime off-diagonal is not itself a nonnegative Cauchy square. In bounding the full square one must also handle its other pieces, and no union over height-dependent sieve coefficients or weights is justified here.

## Quantitative gain (or quantified obstruction)

With fixed s and unit coefficients on L0 admissible values of a, the norm is sqrt(L0 Q) H up to subpowers for D >= P^1.22. The estimate works for arbitrary fixed phases on those coefficients. For one pair the squared saving relative to H^4 Q J is exactly 6809/9000 up to subpowers. The coherent odd products show why cancellation inside every signed product class cannot be assumed. For varying s the upper bound still pays only the squared coefficient norm. These are height averages after the q enlargement.

## First unsupported estimate / gaps

No conclusion at a prescribed height follows. The proof does not sum A without loss, treat common factors between A and a, or supply a lower bound for an arbitrary label weight or for the original prime q sum. Choosing the coefficient vector separately at each height would invalidate the norm comparison. There is no Lean formalization of this supplement.

## Next action

Improve the close-frequency step in §4, which costs P^(818/9000) for D >= P and varying s. The original row-by-row Cauchy cost would be P^(2369/9000). The accompanying [finite tests](chatgpt-2026-12-23-product-energy.py) exercise the CRT, period, collision and stationary-phase identities.
