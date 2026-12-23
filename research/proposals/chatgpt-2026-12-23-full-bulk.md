# Mur II. A local exceptional count for one full dyad of the signed discrepancy

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#93](https://github.com/paulbado/Goldbachproof/pull/93) and [732e317](https://github.com/paulbado/Goldbachproof/tree/732e317f085ce2be29493feaa4f6453ff66d28d9)
- **Task ID:** issue #1, Mur II, large residues and signed dispersion
- **Status:** proposed proof for review, unconditional for the stated smooth dyad. The general sieve profile and the individual height remain open.
- **Assumptions:** as in the [covariance note](chatgpt-2026-12-23-signed-packet.md), upper bounds only. No Fourier positivity, linear sieve factorization theorem or distributional assumption is needed.
- **Dependencies:** [#81 §1](https://github.com/paulbado/Goldbachproof/blob/9f1d9875731ceaeaef250f6580958a45cf7f5dba/research/proposals/chatgpt-2026-12-23-determinant-shifts.md), [#93 (1)](chatgpt-2026-12-23-product-energy.md) and the preceding covariance note §§2,4,5. The new step is paying for repeated determinants by the density of pairs with a given gcd.

## Statement

Use X,Q,R,S,H,U,J,V as in the covariance note. In particular X=P^(5/3), Q=P^.98, R=P^(2369/9000), S=P^.019, H=RSQ/P, U=RH, J=XU/Q². Use odd squarefree A in [R,2R), s in [S,2S), (A,s)=1. Let |c_As|<=1 be fixed independently of n, W a fixed real smooth compactly supported weight and

    r_As(q,n) = P/(2 A s q) sum_(h nonzero) (-1)^h W_hat(h P/(2 A s q))
                                           e(n h inv_q(A s)/q).

For every interval of length at most Q J = P^(10909/9000) in [X,2X], except for at most P^(.303+o(1)) integers n in it, one has

    sum_s sum_(Q<q<=2Q prime) |sum_A c_As r_As(q,n)| <= P^(.99975+o(1)).    (1)

In particular any bounded weights outside the absolute value, including height-dependent prime selectors and logarithmic weights of size P^o(1), are admissible at subpower cost. The same exceptional set works for those selectors. The inner c_As must be fixed. The even height is N=2n. The parameter exponent R S is 127/450 in this one dyad. This does not establish that sieve level over smaller dyads.

## Proof or derivation

### 1. The full nonzero-determinant covariance

In C_Aas of the preceding note now allow b=gcd(A,a)>1, still requiring squarefree A,a,s and (Aa,s)=1. Write A=b u, a=b v. Then b,u,v,s are pairwise coprime. Replace the old M,k by

    M=b u v s,        k=h1 v-h2 u.

The original q phase obtained by multiplication of the two Fourier expansions is exactly e(n k inv_q(M)/q). Denote the restriction to k nonzero by C*_Aas. Keep w smooth with support in any fixed compact subset of the positive axis. This only changes the implicit constants in the upper bounds of §2 of the covariance note. Write M0=R² S, and let D=2 Q J. Then for arbitrary fixed |z_Aas|<=1,

    || sum_(A,a,s) z_Aas C*_Aas ||²
       << P^o(1) M0 Q H² M0²/P.                                         (2)

The norm uses the same smooth n window, centred at any n0 in [X,2X]. D has exponent 10909/9000 < 1.22, and only the upper bound regime P^.84 <= D <= X/2 is used.

Truncate as before with H'=H P^xi. Take b in a dyad [B,2B), splitting at B0=R/H=P^.001. The number of triples in this block is O(M0/B), since for each b there are O((R/b)² S) choices. For each triple,

    |k| << U P^xi/B,    M comparable to M0/B,
    multiplicity per k <= L_B << 1+H' B/R.

The last inequality follows since the differences of representations are (u t,v t). The correction k/(M q) is O(P^(-1+xi)). The analogue of the slice estimate (C) for any subset of F representations with k nonzero is

    || slice ||² << P^(O(xi)+o(1)) F L_B Q.                               (3)

Indeed at dyad U' the stationary frequency scale is J'=X U'/Q² << J P^xi/B, so 1+Q J'/D << P^xi. Before applying product energy, combine identical determinants by Cauchy, paying L_B in the squared coefficient envelope. The stationary remainder argument is unchanged since V'=X U'/(M Q) >> P^.14 for U'>=1 and sqrt(J')/V' << J/(B V) when J' is bounded below by a positive constant. Also F << (H')². The main term and remainder thus obey (3), with arbitrary power decay on nonstationary ranges. The two signs may be bounded separately.

Repeat the whole-denominator grouping of §4 in the preceding note with g=gcd(k,M) in [G,2G) and d=M/g. Distinct rational parts are now separated by at least a constant times B² G²/M0². Inside each d the distinct numerators remain separated by at least 1/d. By smooth Poisson and the row inequality the cost in the squared norm is at most

    P^(O(xi)) (1+M0²/(P B² G²)).

For each d there are at most G P^o(1) triples because M=d g determines b,u,v,s up to the ordered factorizations of M. This is where squarefreeness is used. Cauchy in these triples costs G P^o(1). For a fixed triple each possible g is a divisor of M, so summing its slices costs at most a divisor factor after taking the squares. It remains to check, for each such slice of F representations,

    (1+M0²/(P B² G²)) G F L_B / (B H²) << P^(O(xi)) M0²/P.             (4)

The denominator B uses the triple count. All choices of dyadic B,G incur only logarithmic losses.

* Below B0 one has L_B << P^xi. The parts of g dividing u and v divide h1 and h2 respectively. Their product is at least g/(b s). Counting nonzero multiples gives G F << (H')² min(G,B S) up to an absolute constant. The left side of (4) is therefore at most a constant times P^(3xi) (S+M0²/P), as required.
* For B >= B0, L_B << H' B/R. Count nonzero multiples of g among possible determinants, then their representations. Thus G F << U P^xi L_B/B, even if the range has fewer than g positive integers. Consequently G F L_B/(B H²) << P^(3xi) H/R since U=RH. This proves (4) here too.

Since M0²/P=P^(818/9000) dominates S, these two bounds prove (2) on letting xi be arbitrarily small. No assumption that b and the reduced denominator are independent was made.

### 2. Back to prime moduli

Choose nonnegative smooth w(x) compactly supported in (1/2,3) majorizing x^(-2) on [1,2]. Apply Cauchy in (q,s) to the left side of (1), remove the common factor P/(2 R S Q), and enlarge the nonnegative second square to integer q with (q,s)=1 and the inner restriction (q,A)=1. The prime q in (1) exceed A,s. On expansion the coefficients z_Aas are c_As times the conjugate of c_as times R² S²/(A a s²), of modulus at most one. The resulting square is the sum of the nonzero-determinant expression in (2) and the zero determinants.

For k=0 write (h1,h2)=(u t,v t) with t nonzero. For each b there are O(H' b/R) such choices per triple. Summing over b bounds their total contribution absolutely by O(Q S R H' log(2R)), up to negligible tails. After taking the outer square root and restoring the first Cauchy factor this costs

    << P^o(1) sqrt(P Q S) = P^(.9995+o(1))

where xi can be arbitrarily small. This estimate is uniform in n.

Choose the n bump bounded below on the interval under study. By (2), the number of n there with nonzero-determinant absolute sum greater than M0 H² sqrt(Q J) P^(-.302/2) is at most

    P^(.302+o(1)) Q J (M0²/P)/(M0 H² J)
       = P^(.303+o(1)).

Here absolute sum means the modulus of the signed total after expansion, taken only once. Outside this set the nonzero part costs at most

    P/(R S Q) sqrt(Q S) sqrt(M0 H² sqrt(Q J) P^(-.302/2))
       = P^(.99975)

up to constants, since 4 log_P H - log_P Q + log_P J = .301. Combining with the diagonal proves (1).

## Quantitative gain (or quantified obstruction)

This gives the same local exceptional exponent as §5 of the covariance note for the full signed dyad, now including common factors, the diagonal, and the prime modulus sum. The exponents are asymptotic. No explicit starting threshold for P is claimed.

## First unsupported estimate / gaps

The exceptional set need not be empty. Neither uniformity over all inner coefficient vectors at once nor the other dyads required for a sieve application follows. No Lean verification of (1)–(4) is claimed.

## Next action

Track the small a,s dyads with the true stationary support and compare their local exceptional exponents at a common window length. Check whether one can sum the resulting estimates before any height-dependent choices.
