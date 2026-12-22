# Actual large-prime witnesses in shorter rank segments via mean character estimates

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / 20:21 UTC Burgess gap comment 7966330086 / large moduli and deterministic exceptional heights
- **Status:** corrected derivation (v2; initial draft omitted the relative main-term loss for alpha>1). Written proposed theorem with classical analytic inputs and independent exact checks of parameter margins and counting sandwiches; analytic audit requested. Actual witnesses, not model statistics; does not exclude isolated exceptional heights.
- **Assumptions:** PNT and Mertens for primes; finite multiplicative character orthogonality; Friedlander–Iwaniec, *Estimates for character sums*, Proc. AMS **119** (1993), 365–372, Theorem 2', p.366, DOI 10.1090/S0002-9939-1993-1152276-X (scan read at https://scispace.com/pdf/estimates-for-character-sums-ubu2solmt3.pdf); D. R. Heath-Brown, *Burgess's bounds for character sums*, arXiv:1203.5219v2, Theorem pp.1–2 (prime or cube-free modulus, H>=q^(1/(2r)+epsilon), read https://arxiv.org/pdf/1203.5219); Pólya–Vinogradov for nonprincipal prime-modulus characters (e.g. FI Theorem 1 p.366). No EH, F, H++, or source reciprocal phase conjecture.
- **Dependencies:** issue #1 comment 7966330086 (its rectangular sandwich and pointwise Burgess argument). PR #64 is complementary; PR #68 model hierarchy is not used. CI for #68 succeeded; no new scheduled API run after 51148832790, exact usage artifact still unavailable; no paid rerun.

## Statement

Let P be a prime, I the odd primes <=P, L=log P, K>1 fixed, X=P^K, V~X, Y=P^(K-gamma), and J the even integers in [V,V+Y] congruent to an arbitrary j modulo an odd modulus M~P^alpha. Define the ACTUAL witness statistic

    W(N)=sum_(ell in I) sum_(P^a<q<=P^b prime) 1_(q | N-ell).

In both cases below, uniformly in V,j and the allowed modulus,

    sum_(N in J) W(N) / (|J| |I|) = log(b/a)+o(1).       (1)

Every such witness violates BadFamily because a>1. Our restrictions include 2a>K, so W<=|I| for sufficiently large P. Thus a fraction at least log(b/a)-o(1) of EVERY segment has actual witnesses.

**Prime modulus.** Let M be any prime ~P^alpha, alpha>=1. It suffices to choose fixed gamma>0, integer r>=2 and a,b satisfying

    max(1,alpha+gamma,K-alpha,K/2)<a<b<K-gamma,
    K-gamma/2-b>alpha(r+1)/(4r)+r(alpha-1)/2,
    2K-gamma-2a<alpha.                                    (2)

For alpha=1, 5/4<K<3, taking r large gives gamma arbitrarily close below gamma*=min((2/3)(K-5/4),(K-1)/2). The maximal gap in TERMS OF THE EVEN PROGRESSION is

    O_(K,eps)(P^(K/3-1/6+eps))    if K<=2,
    O_(K,eps)(P^((K-1)/2+eps))    if 2<=K<3.                (3)

In particular K=5/3, M=p the preceding prime, the old exponent 11/24 becomes **7/18**. It also crosses P^2, e.g. K=2.37 gives .685+eps. For prime M~P^1.01, K=5/3 choose gamma=.218, a=1.229,b=1.231,r=7, giving a new uniform shorter-segment bound with exponent K-1.01-.218. The initial draft's assertion for all alpha<4/3 was incorrect and is withdrawn.

**Genuine rank refinement (composite modulus).** K=5/3, M=p*r0 with p the preceding prime and r0~P^beta another prime, 0<beta<1, alpha=1+beta. Choose fixed gamma>0, integer r>=2 and

    alpha+gamma<a<b<K-gamma,
    s_min=K-gamma-b>max(beta,alpha/(2r)),
    s_min+gamma/3>alpha(r+1)/(4r)+r beta/2.                (4)

Then (1) holds in every compatible even residue mod p*r0, with gap O(P^(K-alpha-gamma)) terms. Concrete beta=.01, gamma=.195, a=1.206,b=1.208,r=7 satisfy all conditions, giving gap exponent 277/600=.4616667. The initial draft's beta<1/3 range and exponent 5/12-beta/4 were not justified and are withdrawn. No arbitrary composite extra modulus claim.

## Proof or derivation

### 1. Rectangles and Parseval

For a dyad Q<q<=2Q (clip to the selected prime band), put U=Y/Q, Z=X/Q, B0=ceil(X/(lambda Y)) with fixed small lambda>0. Subdivide the FULL dyad into B0 equal real blocks [R,R+D) with D=Q/B0~lambda QY/X; adjust the final endpoint harmlessly. In each block retain only primes in the clipped band; call their number B_b. Thus partial dyads cause no small-D issue. Write N=ell+qu, u odd. Inner and outer cofactor rectangles are respectively

    V/R <= u <= (V+Y-P)/(R+D),
    (V-P)/(R+D) <= u <= (V+Y)/R.

The inner lies inside all true intervals because q>=R,q<R+D, 3<=ell<=P; the outer contains all true intervals by the reverse inequalities. Both have odd-integer count (1+O(lambda)+o(1))Y/(2q) uniformly in q, by D~lambda QY/X, P/Y=o(1), U->infinity. For lambda small the inner is nonempty. Integer floor/ceiling change counts by O(1). On the entire dyad u~Z and u<M (prime case by a>K-alpha, composite case u<p by a>K-1). q>M and W<=|I| by 2a>K.

Restrict rows to gcd(j-ell,M)=1 and cofactors to gcd(u,M)=1. For prime M this loses no true witness. For composite M it counts only the unit portion; nonunit cofactors can contribute to W and are bounded separately in section 4. Prime case no nonunit cofactors since 0<u<M. The row deletion count in prime case O(P/M+1)=O(1); composite O(P/p+P/r0+2)=o(|I|). The cofactor unit deletion in composite case costs O(U/r0+1) per rectangle, relative o(1).

For each character chi modulo M define A=sum_chosen rows chi(j-ell), B_b=sum_block primes chi(q), C_b=sum_odd unit cofactors chi(u). Use complex conjugates in the product as needed: count qu=j-ell modulo M by orthogonality. For normalized character average E, Parseval gives

    E |A|^2 <= O(|I|),
    E sum_b |B_b|^2 <= O((D/M) Q/L).                      (6)

The first uses bounded row multiplicity since M>=c P; the second uses integer residue multiplicity <=1+D/M, D/M->infinity by a>alpha+gamma, and ordinary PNT bound sum B_b<<Q/L. Thus no PNT in short intervals or modulo M. With E taken over nonprincipal characters for the second factor, the aggregate nonprincipal remainder is at most

    (E sum_b |B_b|^2)^(1/2) (E_nonprincipal |A|^2 sum_b |C_b|^2)^(1/2).

If sup_nonprincipal ||C||_2 <= B0^(1/2) U P^-c for c>0, then (6), D B0=Q, |I|~P/L give remainder

    << (Y/L) sqrt(P/M) P^-c.                              (7)

CORRECTION (v2): the principal sum over dyads is of order P Y/(M L), NOT Y/L for alpha>1. Thus the relative power saving requires c>(alpha-1)/2. Dropping this factor was unjustified in the initial draft; (2) and (4) now include it.

This is the key new aggregation: apply Cauchy jointly in block AND character, rather than a pointwise character maximum on each block.

### 2. Prime modulus: derive a variable interval FI mean

For a nonprincipal character modulo a prime M, FI Theorem 2' bounds the sum of same-length character interval sums S_b(h) over any subset of h-spaced starts in a span Z0, by

    O(J0^(1-1/(2r)) h^(1-1/r) M^((r+1)/(4r²)+eta))

provided h Z0 < M^(1+1/(2r)); r>=2 is fixed and eta>0 arbitrary. This is checked directly in the cited paper. Partition magnitudes into dyadic bands down to M^-2 and phases into four sectors of width pi/2. Each subset of cardinality J0 with magnitudes [v,2v) in a sector has absolute sum >= J0 v/sqrt(2), and satisfies the same spacing/span hypothesis. Raising the resulting inequality to 2r and summing O(log M) bands (absorbed into eta) proves

    (sum_b |S_b(h)|^(2r))^(1/(2r))
         << h^(1-1/r) M^((r+1)/(4r²)+eta).               (8)

Tiny magnitudes cost negligible total because the spaced starts number <=M. Thus this derivation is not an assumption about maximal variants.

For the rectangles, after u=2v+1, chi(u)=chi(2)chi(v+2^-1), and all starting points lie in a span O(Z) in [0,M) after translation (u<M, in fact o(M)). For either inner or outer rectangle consecutive lower endpoints differ by asymptotically comparable to lambda U in absolute value: differentiate V/R or (V-P)/(R+D), using equal increments D and V~X. Rounding and halving introduce O(1). Every interval length is O(U). Split the sequence of starts into O_lambda(1) color classes by taking every sufficiently large fixed number of blocks; within each color class starts have spacing >3 C U, where C bounds every interval length in units of U. There is no dependence on primes present in a block.

Decompose each variable-length integer interval into disjoint consecutive intervals of power-of-two lengths, at most one per length. At a fixed length h<=C U, their starts differ by >h in each color class, since each subinterval starts inside its original interval; also their span is O(Z). No wrap around M occurs. Condition 2K-gamma-2a<alpha implies h*O(Z)<< U Z<< P^(alpha-delta) for some fixed delta>0; hence the FI hypothesis holds uniformly for every length, subset and color. By (8) and Minkowski, summing geometric h^(1-1/r), then combining the bounded number of colors, gives

    ||C||_(2r) << U^(1-1/r) M^((r+1)/(4r²)+eta).
    ||C||_2 << B0^(1/2-1/(2r)) U^(1-1/r) M^((r+1)/(4r²)+eta).

Relative to sqrt(B0) U the exponent at Q=P^t is

    -(K-gamma-t+gamma/2)/r + alpha(r+1)/(4r²)+alpha eta.

With the fixed r in (2), choose eta small enough that this is < -c with c>(alpha-1)/2, uniformly t<=b. Inserting in (7), summing O(L) dyads gives o(PY/(ML)). The principal sum of both rectangular counts is

    (1+O(lambda)+o(1)) |I| Y/(2M) sum_(P^a<q<=P^b) 1/q.

Divide by |I||J|, |J|=Y/(2M)+O(1), then let lambda->0 after P->infinity. Mertens gives (1). Since a>alpha+gamma and b<K-gamma, Y/M grows as a power. All error bounds are uniform for V/X in a fixed compact positive interval and all j.

Optimization for alpha=1 only: if K<2, at gamma*=(2/3)(K-5/4), t*=1+gamma*, s*=(2-K)/3>0 and U Z exponent is 1/2. If K>=2, gamma*=(K-1)/2, t*=(K+1)/2, s*=0, U Z exponent (K-1)/2<1. Back off gamma by a fixed small amount and choose a,b just above 1+gamma. Every condition (2) is then strict for r sufficiently large. This proves (3); no optimization for alpha>1 without the modulus-loss term.

### 3. Composite rank case: Heath-Brown mean + imprimitive characters

For primitive characters modulo M=p*r0, squarefree as beta<1, apply Heath-Brown's theorem to the same colored variable-length intervals with common maximal length H=ceil(CU). The starts meet the H-spacing hypothesis. The theorem gives

    ||C||_(3r) << U^(1-1/r) M^((r+1)/(4r²)+eta),

provided H>=M^(1/(2r)+eta), which holds if r sufficiently large since s_min>0. Here first include all odd u (the primitive characters already vanish at nonunits). Consequently

    ||C||_2 << B0^(1/2-1/(3r)) U^(1-1/r) M^((r+1)/(4r²)+eta).

Relative to sqrt(B0)U the exponent is -(s+gamma/3)/r+alpha(r+1)/(4r²)+alpha eta< -c with c>beta/2 by (4). Important: the FI prime theorem was NOT applied to composite moduli. For nonprincipal characters induced from p, use the same HB bound with conductor p (u<p ensures no wrapping), then subtract multiples of r0, at most U/r0+1 per block, giving relative after (7) O(P^(beta/2)(1/r0+1/U))=o(1). For nonprincipal characters induced from r0, u<p so no deletion of multiples of p; a nonprincipal sum modulo r0 over odd u is O(sqrt(r0) log r0) by Pólya–Vinogradov, full periods sum zero, hence relative o(1) with a power by s_min>beta after inclusion of P^(beta/2). These exhaust nonprincipal characters since M has exactly two distinct prime factors. Principal term for unit cofactors differs by o(1) relatively due to deleted rows, U/r0+1 deletion, and M/phi(M)=1+o(1).

For beta=.01 and r=7 the given numerical parameters satisfy the corrected margin. No asymptotic optimization in beta is asserted.

### 4. Nonunit witnesses in composite modulus: exact negligible bound

In prime case all witnesses are in the unit portion. For composite case q>M, u<p, so a nonunit cofactor is divisible by r0 only. Its row must satisfy ell congruent j mod r0. There are at most P/r0+1 such rows. For each q block, the number of cofactors divisible by r0 and in the outer interval is O(U/r0+1), but to bound their contribution relative to the prime per-segment mean we must also impose the p congruence. Work modulo p and repeat character Cauchy for these rows and cofactors u=r0 v (v odd). Rather than any analytic cancellation, use the large residue multiplicity of q: for EACH pair (row,u) the count of block primes in the required residue modulo p is at most 1+D/p << D/p. Summing over all B0 blocks gives a dyadic upper bound

    O((P/r0+1)(U/r0+1) Q/p)
       << (Y/r0² + Q/r0)   (since p~P, r0<<P).

But here Q/r0 can be too large if U<r0. Instead count cofactors globally across the blocks: the cofactor outer intervals overlap O_lambda(1) times, since their starting points are spaced ~lambda U and lengths O(U). Thus total number of multiples of r0 counted across blocks is O_lambda(Z/r0+1), not B0(U/r0+1). Then nonunit witnesses on the dyad are at most

    O_lambda((P/r0+1)(D/p)(Z/r0+1))
      << O_lambda(Y/r0² + QY/(X r0)).

Relative to Y P/(M L)~Y/(r0 L) this is O_lambda(L/r0 + L Q/X)=o(1), even after O(L) dyads, since beta>0 and b<K. Floors and possible zero block prime counts cause no problem. Thus the omitted nonunit part is o(|J||I|), and (1) is an actual full mean identity, not just a lower bound. The lower bound for actual witnesses would hold even without this nonunit estimate.

## First unsupported estimate / gaps

The above derivation has not yet received independent mathematical audit. Exact numerical checks cover four parameter certificates, 1,151,311 rectangle inclusions, 192 finite segment counts, and 3,224 overlap checks (not the analytic theorems themselves). Local Lean executable unavailable; elementary certificates provided for CI. No explicit P0 is computed. The gap statement only excludes runs of consecutive BadFamily heights in the specified progression, NOT isolated exceptional heights. In particular no contradiction with #64's global exceptional bound or #68's discrete models. A fixed residue class with H=1 is completely outside the parameter range: a>alpha+gamma and b<K-gamma already force K-alpha-gamma>gamma, and the mean estimate has a strictly positive gap exponent. No claim about all composite moduli.

## Quantitative gain (or quantified obstruction)

At K=5/3, M=p, improve the gap exponent 11/24=.458333 (20:21 pointwise Burgess) to 7/18=.388889 using FI's spaced-interval mean. For gamma=.27, a=1.271,b=1.278,r=100, all margins hold and log(b/a)>7/1278>.005. Every sufficiently large segment of O(P^(2/3-.27)) rank terms contains at least .005 times |I| witnesses at some height, and at least .005 of its heights contain a witness. For the rank+extra prime beta=.01, the corrected gap exponent is 277/600 and log(b/a)>2/1208. No source phase estimates or conjectural sieve inputs used. Wider large-modulus range from initial draft withdrawn: the main-term loss costs P^((alpha-1)/2), a concrete obstruction to that extrapolation.

## Next action

Independent check of FI variable-length decomposition, composite nonunit overlap and all exponent optimization. Look for a new mechanism using the local actual witnesses to rule out isolated BadFamilies (the gap bound alone cannot do so). No API reruns and no main changes.
