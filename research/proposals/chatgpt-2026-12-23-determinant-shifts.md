# Mur II. Shifting the determinant rather than the dual frequency near the upper endpoint

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, well-factorable dispersion, signed coefficients in Proposition J and the t tending to 1 obstruction
- **Status:** proposed proof for independent review. The analytic estimate for a signed block uses classical prime Kloosterman bounds. Its sieve consequence uses the linear sieve theorem as in F. No numerical threshold or proof at a single prescribed rank of the full witness assertion.
- **Assumptions:** prime Weil bound as in docs/hooley-large-residue.md §4, Poisson summation and ordinary PNT/Mertens. For the application use [Iwaniec 1980, Theorem 1 p.309 (7)–(9)](https://doi.org/10.4064/aa-37-1-307-320) in precisely the form transcribed in F §A. The scan was unavailable on recheck. The additional exceptional-count inputs are stated in §6.
- **Dependencies:** F v3 in research/proposals/claude-2026-12-16-factorable-dispersion.md, docs/hooley-large-residue.md §11 (determinant multiplicity), [#80 §§1–2,4,6](https://github.com/paulbado/Goldbachproof/blob/ac2776a44cb3738b4a13cbe69aeec85a2c7d9827/research/proposals/chatgpt-2026-12-23-dual-shifts.md) for the stationary reduction and elementary shift inequality. This argument does not use #80's numerical profile or the unweighted correlation bound in [#73](https://github.com/paulbado/Goldbachproof/pull/73).

## Statement

Let P tend to infinity, L=log P, N even, n=N/2, K=log N/L in [5/3,1.68], Q=P^t. Fix tau>0 and take theta=.9045<=t<=1-tau. Set

    Delta=.0034+.05(t-.91),
    lambda=1-K/6-t/2+Delta.

Uniformly on this compact range the proposed pointwise profile is

    sum_(Q<q<=2Q prime) log(q) n_N(q) <= (2/lambda+o(1)) P log(2)/L,     (1)

where n_N(q) counts odd primes l<=P with q dividing N-l. The gain over F tends to .0079 in level as t tends to one. This is a limit of profiles on compact intervals, not (1) at t=1. At K=5/3 the limiting coefficient changes from 9 to 2/(2/9+.0079), less than 8.70.

The shift variable is now the determinant k=h_1 v-h_2 u. It has more room than the Poisson frequency y near t=1. Two periods suffice after changing the direction of Cauchy. The cost of repeated representations of k must be included.

## Proof or derivation

### 1. Reduction and stationary phase

Set eta=min(10^-5,tau/2), xi=eta/10, sigma=1-t-eta, rho=lambda-sigma. As in (2) of #80, treat the signed sum of r_(as)(q) against bounded factorized coefficients gamma_a delta_s on odd squarefree a<=P^rho, s<=P^sigma with (a,s)=1 and prime weights of size <=log(2Q). The discrepancy is for a fixed smooth compactly supported weight W on odd labels l with l=N mod q and as dividing l. Its Poisson expansion is

    P/(2asq) sum_(h nonzero) (-1)^h W_hat(hP/(2asq)) e(h n inv_q(as)/q).

For dyads a~R, s~S use E=RS and H=16 E Q P^(xi-1), retaining 0<|h|<=H by rapid decay. Cauchy on (q,s) costs O(Q S P^o(1)) in the first squared factor, with P/(2EQ) outside. Enlarge q to a smooth integer dyad in the nonnegative second factor, keeping (q,s)=1 and (a,q)=1. For fixed s and a_1=g u, a_2=g v with g their gcd, put

    m=g u v,    M=ms,    k=h_1 v-h_2 u.

Here M is squarefree, since both a_i are squarefree and both coprime to s. The diagonal k=0 costs O(R H log(2R)) tuples by counting multiples of the primitive pair (u,v) for h_1,h_2. After the outer square root the diagonal bound is P^(xi/2+o(1)) sqrt(P Q S) <= P^(1-(eta-xi)/2+o(1)).

For each nonzero k the phase in q is e(nk inv_q(M)/q) on (q,M)=1. All smooth weights have uniformly bounded derivatives in q/Q, including the two transforms at h_i P/(2a_i s q) by Schwartz decay. Divide k by sign and into dyads |k|~U. Write J=n U/Q² and V_k=n|k|/(M Q). The exact reciprocal completion is

    Q/M sum_l Kl(-nk,l;M) integral w(x) e(nk/(MQx)-lQx/M) dx.

Here Kl(A,l;M) sums e((A inv_M(z)+l z)/M) over reduced residues z, and w may depend on h_1,h_2. We have V_k >> P^.20 from K-2rho-sigma-t>.20. By §2 of #80, only l=-sign(k)y, y~J positive, matters. If the range is empty the integral sum is negligible. Otherwise J is bounded below. Up to a negligible nonstationary remainder, the contribution per representation is

    sqrt(Q/J) sum_(y~J) K(k,y) b_(h_1,h_2)(y/J)
                         e(sign(k) 2 sqrt(n|k| y)/M),                     (2)

plus an error bounded in absolute value by

    O(P^(-.20) sqrt(Q/J) sum_(y~J) |K(k,y)|).

We use K(k,y)=Kl(-nk,-sign(k)y;M)/sqrt(M). Indeed the stationary phase in x is given by 1/x+zx with z=y Q²/(n|k|), and the change of variable (sqrt(z)x-1)/sqrt(x) makes it exactly quadratic up to the constant 2 sqrt(z). All derivatives of b in its displayed variable are uniformly bounded since |k|/U is bounded above and below. Factors (U/|k|)^(1/2) are included in b. The common compact y/J support can be chosen with a smooth cutoff identically one on the possible stationary range.

Write G_y=sqrt(gcd(y,M)). The classical prime Weil and trivial zero-coefficient bounds give |K(k,y)|<=P^o(1) G_y by CRT, **uniformly in k**, even if n has a common factor with M. We have sum_(y~J) G_y² << J P^o(1) by counting multiples of each divisor of M in the positive range. Thus the trivial size per representation is O(sqrt(QJ) P^o(1)), with a power saving .20 for the error.

### 2. Separating the representation weights and paying for multiplicity

Expand b in a Fourier series on a fixed interval in y/J containing the support in its interior. The coefficients for mode l are O((1+|l|)^(-2)) uniformly for every representation, by two integrations by parts. Hence for a fixed mode the remaining y twist has modulus one and is independent of k. Sum the absolute coefficient envelope at the end. No regularity in k is asserted or needed.

For each fixed a_1,a_2,s and sign write c_k for the sum of bounded coefficients at k after extracting that envelope. If the U block is nonempty then U<<RH/g. Any two representations differ by (u z,v z), z integral. Thus

    sum_(|k|~U) |c_k|² << H² (1+Hg/R),
    U (1+Hg/R) << RH + H².                                            (3)

The first uses the maximum multiplicity times the total number of representations. In the second inequality it is essential to use the shorter k range at large g. Apply Cauchy in k. In the second factor extend the square to **all** k of the fixed sign in the dyad, using the separated y sum. This replaces a sparse determinant set by an interval only after removing c_k.

### 3. The cross sum in k

We show that for any twist |z_y|<=1, under the conditions of §4,

    sum_(|k|~U, fixed sign)
      |sum_(y~J) z_y K(k,y) e(sign(k) 2 sqrt(n |k| y)/M)|²
        << P^o(1) U J² P^(-e0).                                        (4)

Expand in y_1,y_2. The diagonal costs O(U J P^o(1)), admissible when J>>P^e0. For the rest split M into the two coprime factors

    d_1=a_1 s,        d_2=a_2/g.

CRT splits the product K(k,y_1) conjugate(K(k,y_2)) into two functions of k with periods d_1,d_2. Their bounds multiply to at most P^o(1) G_(y_1) G_(y_2). This uses the Weil bound separately at the prime factors before multiplying. Normalize the functions by their bounds. In the variable x=|k| the remaining phase is

    f(x)= +/- 2 sqrt(n x) (sqrt(y_1)-sqrt(y_2))/M.

Use H_1=floor(P^(2e0)), H_2=floor(P^(4e0)), with d_i H_i<=U. For clarity the elementary shift estimate is as follows. Normalize sums by U. Average over translations d_1 h, 0<=h<H_1 after extension by zero. The first periodic function is unchanged. Remove it by Cauchy over the enlarged interval of length O(U), expand and separate the zero difference. The remaining periodic factor at each nonzero difference still has period d_2, so repeat this argument with d_2. Jensen bounds the normalized absolute sum by a constant times

    H_1^(-1/2)+H_2^(-1/4)
      + (mean_(h_1,h_2) |pure phase sum divided by U|)^(1/4),

using 1<=h_i<H_i and denominator H_1 H_2. These shift indices are unrelated to the initial Poisson indices. The pure sum is on the intersection of four translated intervals. Its phase is the double difference of f. The absolute second derivative is comparable to F_h/U² where

    F_h = (n/(Q U)) (|y_1-y_2|/J) h_1 h_2.

Indeed the fourth derivative has constant sign on this scale. Multiply the original scale sqrt(n U J) |y_1-y_2|/(M J) by d_1 d_2 h_1 h_2/U² and use d_1 d_2=M and J=n U/Q². This exact cancellation of M permits the long shifts.

By the second derivative bound proved in §4 of #80, the normalized pure sum is O(sqrt(F_h)/U + 1/sqrt(F_h)). Use the means of h_i^(1/2) and h_i^(-1/2), and put F0=n H_1 H_2/(Q U). If

    P^(8e0) << F0 << U² P^(-8e0),                                     (5)

the normalized off-diagonal is << P^(-e0) (J/|y_1-y_2|)^(1/8), before restoring the periodic bounds. Summing the kernel against G_(y_1) G_(y_2) costs << J² P^o(1) since its row sums are O(J) and 2ab<=a²+b². This proves (4) without requiring either frequency to be a unit.

Combining (2)–(4), the sum over all representations in the U block for fixed a_1,a_2,s is bounded by

    P^o(1) H² sqrt(QJ) P^(-e0/2) sqrt(1+R/H).                         (6)

The stationary error is smaller, since e0<.05. This argument requires no assumption of independence of the two Poisson indices.

### 4. Exponents in every dyadic block

Put

    u0=lambda+rho+t-1+xi,   j0=K+u0-2t,   G=6 Delta+.000030.

Take b>=0, a>=0 with E=P^(lambda-b) and U=C P^(u0-a) for a fixed sufficiently large absolute C. Then J is comparable to P^(j0-a). Also R/H<<P^(eta+b) because S>=P^(sigma-b). Restore P/(2EQ), the first Cauchy cost and at most R² S choices of a_1,a_2,s in the second factor. The bound from (6) becomes

    P^o(1) P/(E Q) sqrt(Q S) R sqrt(S) H (QJ)^(1/4) P^((eta+b-e0)/4)
      << P^(lambda-b+xi+3t/4+(j0-a+eta+b-e0)/4+o(1)).                (7)

Four times the excess exponent over one before o(1) is

    6 Delta + 2 eta + 5 xi - 3b - a - e0.

When a>=G use the trivial per-representation bound, corresponding to e0=0 with no multiplicity loss needed. Otherwise use e0=G-a. Both cases give a saving at least .00000125 before o(1) on the off-diagonal. The diagonal saving remains (eta-xi)/2.

The sufficient inequalities for the shifts and (4)–(5) are

    u0 > lambda + 2G,       u0 > rho + 4G,      j0 > G,
    3u0 > K-t + 14G,        K-t-u0 > 2G.                               (8)

Indeed replace u0 by u0-a and G by G-a. All inequalities persist. Now d_1<=P^lambda, d_2<=P^rho, and F0 has exponent K-t-(u0-a)+6e0. This gives exactly (5). The checker verifies (8) at every vertex of the closed box in K,t,eta, with slack at least .01383. These tests are affine. The corner t=1 is used only for algebra, not to assert a positive sieve factor sigma there. The extra condition K-2rho-sigma-t>.20 also holds. The finitely many signs and logarithmically many boxes do not exhaust any power saving.

### 5. From dispersion to (1)

Use the linear sieve implementation in F §A and #80 §6 at level P^lambda, factored as P^rho P^sigma, and sift at P^(lambda/2). The odd local density is 1/d for squarefree products of the sieving primes because q exceeds the sieve level. The odd Mertens product and F(2)=exp(EulerGamma) give the coefficient 2/lambda for the smooth majorant after letting its integral approach one. Layer-cake on unimodal weights preserves the signed remainders as the sieve coefficients are independent of q and the superlevel. The small prime and q dividing N terms are negligible. Equation (7) and the diagonal estimate handle every bounded factorized piece with a fixed power margin for each fixed tau.

### 6. Integrated budget and exceptions

The limiting top cost is

    C(K) = (40/9) log(lambda(K,theta)/lambda(K,1)),
    K-theta-C(K) > .0012,          5/3<=K<=1.68.                       (9)

Indeed lambda has t slope -.45. The left side of the inequality is concave in K since C is the integral of 2/lambda. The companion checker bounds the endpoint logarithms by alternating series. In particular at K=5/3, C(K)<.760966 against the F-only value 4 log(1+3(1-theta)/(3-K)), improving the cost there by >.01759.

For the actual exceptional-count corollary we use [#71](https://github.com/paulbado/Goldbachproof/pull/71) II only for the last tail of width tau, at most 2 log(1+tau/.039)+o(1) in units of P. Sum (1) on dyads to 1-tau, then let tau decrease to zero. Boundary dyads may be included in full at o(P) cost by the compact bounds with a slightly extended interval (strict margins). This gives C(K)+o(1) uniformly. Use [#64](https://github.com/paulbado/Goldbachproof/pull/64) §§3–4 for the higher powers and the variance of the low mass. Its independent inputs here are Akbary–Hambrook Cor. 1.4 (1.3) for the small first powers, Brun–Titchmarsh, prime Mertens and the additive large sieve and dual. No top estimate from #64 is needed.

For any interval in this K band, modulus D0<=P^47, any residue, and H0 even heights in that residue, these inputs give low first powers up to P^theta of mass <=(theta+.0004+o(1))P outside

    O(H0 L²/P + P^.809 L)                                              (10)

exceptions, since 2theta-1=.809. Higher powers contribute o(P) and the full row mass is (K+o(1))P. Thus outside (10) more than .0007P in log mass comes from prime divisors >P. Since each row costs at most 1.68 L, at least .0004 P/L distinct rows have actual witnesses. The exponent improves the .8144 result in #71 on this smaller K band. In a single critical rank class H0 can be smaller than P^.809, so (10) need not even give a nontrivial exception count there.

## First unsupported estimate / gaps

A pointwise budget for the lower part through theta is missing. The variance argument used in (10) cannot control a designated exceptional height. The exponent margins in (8) rely on the stated K and t ranges. For smaller t the upper inequality for the differenced phase becomes restrictive. No assumption of cancellation beyond the two shifts or of a finer sieve decomposition is made.

## Quantitative gain (or quantified obstruction)

This gives a proposed gain over F persisting in the limiting top profile, despite the short Poisson frequency. It comes from a longer summation variable and a quantified representation loss. It does not close the overall 7/6 budget. The script checks rational inequalities, 1,638,320 ordered determinant representations, and 1,000 complex CRT comparisons including 741 nonunit tests. Lean checks scalar identities and inequalities only.

## Next action

Independently check the Fourier separation before determinant Cauchy, (3), and (5)–(7). A useful further target is the corresponding argument at intermediate t with a third period split.
