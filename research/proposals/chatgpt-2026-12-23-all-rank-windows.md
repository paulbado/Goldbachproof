# Mur II. Every window for arbitrary rank steps through P^1.1668

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic rank refinements, actual prime witnesses
- **Status:** proposed proof for independent review. All windows in the stated range, no isolated-height exclusion. No explicit P0.
- **Assumptions:** ordinary PNT and [Akbary–Hambrook, Corollary 1.4 (1.3), p.3](https://arxiv.org/pdf/1309.2730). The elementary short progression and two-form upper sieves are specified below.
- **Dependencies:** [#83](https://github.com/paulbado/Goldbachproof/pull/83) at 62de7718a64cd419190f2738d59d77b8dd279565 for elementary sampling and Selberg inversion, [#77](https://github.com/paulbado/Goldbachproof/pull/77) at 638990b3e0fb23d77a4887353e685fc28301f0c3 §1 for the switched two-form calculation. No H++, Iwaniec factorization, #80–81, character cancellation, or averaging over the starting point. The rank-mass companion gives a second argument at the critical block and further results for shorter windows with exceptions.

## Statement

Let P tend to infinity through primes and L=log P. Fix any positive constants c,C. Let D be **any even integer** with cP <= D <= C P^1.1668. Let H>=ceil(P^.4998). Take any progression of even integers N=n+iD for 0<=i<H inside

    P^(5/3) <= N <= P^1.90.

For the odd primes ell<=P let V(N) count distinct rows N-ell with some prime divisor strictly greater than P. Uniformly in all these choices, for sufficiently large P,

    (1/H) sum_i V(n+iD) >= .0028 P/L.                               (A)

In particular at least .001 of the terms have at least .0008 P/L witness rows, since V<2P/L eventually. Every such divisor is private. This includes any compatible rank modulo 2p, p the preceding prime, further restricted by an arbitrary congruence modulo d<=P^.1668, using D=lcm(2p,d). There are no excluded residues. The progression length is in terms, not in units of height. At the maximum step and minimum H the span is O(P^1.6666)=o(P^(5/3)), so this has content in every such class even in the critical dyadic block.

## Proof or derivation

### 1. Direct bound for one prescribed progression

Write I for the prime label set and m=|I|. Let n_N(q) count labels congruent to N modulo q. Put a=.66690, b=.99978. The new estimate is

    (1/H) sum_i sum_(P^a<q<=P^b prime) log q (n_(n+iD)(q)-m/q)
       << L³ sqrt(m) (D/P^a + P^b/H) = o(P).                        (B)

Indeed, for a clipped dyad R<q<=2R, define e(t)=exp(2 pi i t),

    A(t)=sum_(ell in I) e(-ell t),   F(t)=sum_(0<=i<H) e(i t)/H.

The discrepancy on this dyad is exactly

    sum_(q,r) (log q/q) e(n r/q) A(r/q) F(D r/q),

with 1<=r<q. There is no assumption that q is coprime to D. To avoid a log H loss when H is arbitrarily large one can use the height bound H<=1+P^1.90/D, so log(2H)<<L.

Divide the circle into DH intervals of length 1/(DH) indexed by jH+s for 0<=j<D and 0<=s<H. For fixed s, the sum over j of the maxima of |A| on these intervals is O(D sqrt(m)). In detail, choose one maximizing point in each closure. Each arc of length 1/P contains O(1+D/P) such points. Average |A|² over an arc of length 1/P around each point and add the integral of 2|A A'| there. The overlap bound and Parseval give total squared values O((P+D)m). Apply Cauchy and D>=cP.

The reduced fractions r/q have mutual distance at least 1/(4R²), so each interval contains O(1+R²/(DH)) samples. On each interval |F(Dt)|<=C0/(1+min(s,H-1-s)) by the finite geometric sum, including the endpoint arcs. Multiply these three bounds and sum in s. The dyad costs at most

    O((L/R)(1+R²/(DH)) D sqrt(m) log(2H))
      = O(L² sqrt(m) (D/R+R/H)).

Sum over dyads to get (B). This step retains the full progression in the geometric sum before taking absolute values. The two powers, using m<=P, are at most .99990 and .99998 respectively. Even a prime q dividing the step is covered by the first term in the arc count. The estimate works for arbitrary label subsets with the corresponding m. For the full I, the centered main term is (b-a+o(1))P by PNT and partial summation.

### 2. The deterministic outer bands

Here and below K=log N/L is the actual exponent, varying with the term. The log of the row product equals (K+o(1))P uniformly. Bases dividing N contribute only on ell=q, hence O(L²) counting powers. On other bases the log mass with exponent j>=2 is o(P). Up to q^j<=sqrt P the progression upper bound is O(P/(phi(q^j)L)), summable with log q since sum_(j>=2) 1/phi(q^j)=1/(q-1)². Above sqrt P use P/q^j+1. The weighted series tail is vanishing and the contribution from the ones is O(sqrt(N) L²)=o(P).

First powers through P^a cost at most

    (.5+2 log(.5/(1-a))+o(1)) P.                                  (C)

Indeed for primes L^10<q<=sqrt P/L^10 use Akbary–Hambrook at x=P, Q1=L^10, Q=sqrt(P)/L^10. The least prime factor of q is q. The summed maximal reduced-residue counting error is O((P/L^10+sqrt(P)Q+P^(2/3)sqrt(Q)+P^(5/6)L)L^(9/2))=o(P/L). Weighted PNT gives the .5. The omitted bands below sqrt P cost o(P) by the upper sieve and partial summation. For a reduced class modulo d=q^j<=P^a the bound is (2+o(1))P/(phi(d) log(P/d)). To see this, sieve interval indices of length U=P/d at z=sqrt(U)/L^4 by the Selberg square as in #83 §1. The reciprocal main denominator is at most d/(phi(d) log z) by grouping integers by radical and excluding the factors of d. The rounding error is O(z² (log L)²) from |lambda_l|<=l/phi(l)<<log L. Restore the <=z small primes. Partial summation from .5 through a now integrates 2/(1-t), giving (C).

For P^b<q<=P the cost in units of P is at most

    8 (1/(1+b-K)-1/(2-K)) + o(1).                                  (D)

Here is the uniformity check for the extension of #77 §1. Write N-ell=u q with u in [(N-P)/P,N/P^b]. Rows with ell dividing N are negligible. Otherwise u is odd and coprime to N. Sieve q and N-uq in a q interval of length Z=P/u, using log q<=L. Throughout, Z>=P^.09978 and u>=P^(.66) eventually. For p|uN there is one forbidden root and otherwise two. The two-form Selberg square with divisor support below sqrt(Z)/L^20 gives count at most

    (8+o(1)) S(u) Z/log² Z,
    S(u)=2 C2 product_(odd p|uN) (p-1)/(p-2),
    C2=product_(p>2)(1-1/(p-1)²).

For the constant, #77 §1 gives the reference denominator asymptotic log²(sqrt(Z)/L^20)/(4 C2). Changing an odd prime to one forbidden root reduces the denominator by at most the factor (p-2)/(p-1) in the lower bound. Its rounding error O(Z L^(-30)) and small-label cost O(sqrt Z) remain negligible. The elementary Euler-product expansion there gives sum_(u<=x,(u,N)=1) S(u)=x+O(P^o(1) sqrt(x)), uniformly since N<=P^1.90. Partial summation against L/(u log²(P/u)) over this polynomial interval proves (D). Neither the upper endpoint 1.667 in the grid consequence of #77 nor its grid hypotheses are used.

### 3. The margin survives averaging

The first-power log mass from primes above P on any row is <=1.90 L. Combining (B)–(D) with the full log product gives

    (1/H) sum_i 1.90 L V(n+iD) >= P (min_K g(K) - o(1)),
    g(K)=K-.5-2 log(.5/(1-a))-(b-a)-8(1/(1+b-K)-1/(2-K)).

This is concave in K on the entire stated interval since the difference of reciprocals is the integral from b to 1 of (1+t-K)^(-2) dt. The endpoint gaps exceed .00560 and .078 respectively by rational upper logarithms in the companion. Since 1.90 times .0028 is .00532, (A) follows.

## First unsupported estimate / gaps

The argument needs D/P^a and P^b/H strictly below sqrt P by a power. With H=1 the second condition fails throughout the relevant high range. There is no elimination of a specified bad height. No effective threshold for absorbing the vanishing terms has been extracted.

## Quantitative gain (or quantified obstruction)

The step exponent 1.1668 exceeds 7/6 by 1/7500. There is no factorization requirement, even on the extra rank modulus. In the unrefined prime rank the earlier #79 exponent 1/3 up to logs is stronger for gaps. Its small extra-modulus clauses do not supply this assertion for every composite refinement of size P^.1668. This result uses only a direct first moment on each individual progression.

## Next action

Audit the two-parameter estimate (B), the small slack at its upper endpoint and the switched constants. Then target shorter windows by exploiting signed cancellation across the occupied arcs. The companion is chatgpt-2026-12-23-rank-mass.py. The Lean portion in #83 checks related packing algebra only.

## Finite diagnostic

The companion samples 840 progressions on seven P between 29 and 601, testing endpoints and powers with integer inequalities. It sieves the multiples of primes >P and uses full label sets. The minimum observed average V times L/P was about .61927. These small cases do not test absorption of the very small power savings in (B). The separate 995,142 tests with the optional flag concern the other, shorter windows in the rank-mass note.
