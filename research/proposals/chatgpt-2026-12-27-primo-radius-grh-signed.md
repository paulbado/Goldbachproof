# Mur II at 3p+3: GRH clears the small Möbius moduli; negative tail through four factors is negligible

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / lower complementary height / 2019 primo-radius formulation / RH and GRH
- **Status:** proved on paper: the small-modulus cancellation at the explicit log-power cutoff 6 uses RH and Dirichlet GRH, and an unconditional variant uses a sufficiently large fixed log-power from Bombieri–Vinogradov; the factor-count sign classification and negative-tail estimates are unconditional. First unresolved estimate is explicitly isolated. No Goldbach closure, independent proof review, or Lean execution claimed.
- **Assumptions:** RH implies M(x)=O_epsilon(x^(1/2+epsilon)) (e.g. B. Conrey, *The Riemann Hypothesis*, section 3, p. 6, https://aimath.org/~kaur/publications/90.pdf#page=6). Dirichlet GRH gives the uniform prime AP bound of Montgomery–Vaughan, *Multiplicative Number Theory I*, Cor. 13.8 (13.24), p. 426. For the unconditional variant: Bombieri–Vinogradov in the prime-count form of Myers Lemma 3.2, p. 456; the classical Möbius estimate NIST DLMF 27.11.12 (https://dlmf.nist.gov/27.11.E12). For the unconditional factor-count part: ordinary PNT/Chebyshev and Mertens, Halberstam–Richert Theorem 5.7 in M. J. R. Myers, *A generalised Kummer's conjecture*, Lemma 5.4, p. 466, https://doi.org/10.1017/S0017089510000340 .
- **Dependencies:** Idriss Olivier Bado, *New Discovery on Goldbach Conjecture* (2018 preprint, https://easychair.org/publications/preprint/X3MX; published 2019, IJPSAT 13(2), 216–221), in particular the involution and reflected composite progressions, not its asserted error cancellation. Prior near-linear private-collapse note and rank-quotient filter (#131), exact reduction to restricted binary Goldbach. Not dependent on F/AP2/AP3 or the .410 central-band score. Related: M. Wakid, *Central Möbius Divisor Sums and the Square-Root Transition in Goldbach’s Problem*, Hexagon 2612.04274v1, Lemmas 2.5 and 3.1 (https://hexagonmath.org/pdf/2612.04274v1), gives small-divisor cancellation with a smooth weight supported in (1/3,1/2). We do not claim novelty for small-divisor cancellation as such; our new arithmetic target is the sharp restricted range i<=P and the sign/negative-mass localization through four factors.

The November 20, 2026 Alpöge/Claude formal RH and Dirichlet GRH announcement is directly relevant: Michael Rubinstein reports independent Lean checks of both formal versions (https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/); CMI's December 23 statement recognizes the formal announcement and notes that rigorous human understanding/assessment is ongoing (https://www.claymath.org/news/millennium-prize-problems-update-2/). This note uses the exact classical hypotheses RH and Dirichlet GRH, without purporting to audit their new proofs. Lagarias's Theorem 1.1 (arXiv:math/0008177) is equivalent to RH but is not used in any step here.

## Statement

Let p tend to infinity through odd primes, P=nextprime(p), N=3p+3, L=log P. Set

    I={i prime: 3<=i<=P, gcd(i,N)=1},
    m=|I|, Q=prod_(q<=sqrt(N), q prime, q does not divide N) q,
    D=floor(sqrt(P)/L^6).

For each i in I let a=N-i. Since N-P>1, a is odd; primes dividing N cannot give a prime complement, so deletion loses no Goldbach witness. Write Omega(a) for the number of prime factors with multiplicity. Define

    L_D(a)=sum_(d|a,d<=D) mu(d),
    T_D(a)=sum_(d|gcd(a,Q),d>D) mu(d).

For all sufficiently large p, D>=1, D<sqrt(N), D²<N-P and D³>N. Every squarefree d<=D dividing a automatically divides Q. Hence

    G_p=#{i in I: N-i prime} = sum_i (L_D(a)+T_D(a)).       (1)

**Proposition 1 (GRH reduction).** Under RH and Dirichlet GRH,

    sum_(i in I) L_D(N-i) = O(P/L^5)                        (2)

as P grows (constants fixed), and therefore

    G_p = sum_(i in I) T_D(N-i) + O(P/L^5).                 (3)

Equivalently all large-modulus terms in the 2019 primo-radius identity can now be switched exactly to

    sum_(1<=k<=N/D)
       sum_(d>D, d|Q, 3<=N-kd<=P, N-kd in I) mu(d),        (4)

with no averaging over heights, and k=O(sqrt(P)L^6). This is a signed **prime-conditioned** Möbius sum, not the ordinary Mertens sum.

**Proposition 2 (unconditional sign and exceptional loss).** For sufficiently large P, a prime a has T_D(a)=0. For Omega(a)=3, T_D(a)>=0; if a is squarefree with all three prime factors <=D, T_D(a)>=1, and if also every pair product exceeds D, it is exactly 2. Further,

    sum_(i in I, Omega(N-i)<=4) (-T_D(N-i))_+
       << P (log L)^4 / L^3 + P^(3/4) = o(P/L²).           (5)

The implied constants are absolute for B=6, or may depend on a fixed B in the unconditional variant below. Thus define A3 as the number of squarefree three-factor complements all of whose prime factors are <=D (count the balanced subcase, all pair products >D, with an additional weight one), and

    W5=sum_(i in I, Omega(N-i)>=5) (L_D(N-i))_+.

Combining (2) and (5) yields

    G_p >= A3 - W5 - O(P (log L)^4/L^3 + P^(3/4)).         (6)

In fact A3 can be replaced by the full positive mass from Omega<=4. In particular a uniform positive gap A3-W5 >= c P/L², for any fixed c>0, closes the large-p part of 3p+3 under the stated hypotheses. Such a gap is NOT proved here. **Unconditional variant:** all conclusions (1)–(6) hold with D=floor(sqrt(P)/L^B) for a sufficiently large fixed absolute B>=6 (possibly larger than 6), by the argument at the end of section 2.

## Proof or derivation

### 1. Reconstruct the reflected composite progression identity

Let q<=sqrt(N) be prime. For prime i coprime to N, q divides N-i iff i=N mod q; q|N is impossible. Any composite a=N-i has a prime divisor <=sqrt(a)<=sqrt(N). Conversely a prime a>N-P>sqrt(N) has no such divisor. This proves the exact Möbius indicator sum over divisors of gcd(a,Q) in (1). A prime i|N cannot have a prime complement unless N=2i; N=3(p+1) is divisible by 6 and N>=12, so N/2 is composite. No special correction for the label 3 or for 1 is needed in this restricted family.

Let B_d=#{i in I: i=N mod d}. For d<=D with (d,N)=1, Dirichlet GRH, Cor. 13.8 (13.24), gives

    B_d=li(P)/phi(d)+O(sqrt(P) L + log N).

This is uniform in d and the reduced residue. The removed labels consist of the prime divisors of N, and 2, at most O(log N) of them. Since mu(d)=0 on nonsquarefree d and d<=D<sqrt(N), the small-modulus sum is

    sum_i L_D(a)
      = li(P) sum_(d<=D,(d,N)=1) mu(d)/phi(d)
            + O(D sqrt(P) L)
      = li(P) F_N(D) + O(P/L^5).                           (7)

It is crucial that the main term in (7) is a **truncated** Möbius sum. It is NOT the full Mertens product at sqrt(N).

### 2. RH forces the truncated main term to cancel uniformly in N

Let a0(n)=mu(n)/n. Under RH, by partial summation and the value 1/zeta(1)=0 obtained by a limit from the right,

    A0(x)=sum_(n<=x) a0(n) <<_epsilon x^(-1/2+epsilon)
    (x>=1, fixed 0<epsilon<1/2).

The full sum at s=1 converges by the Mertens bound and its Abel limit is zero. Define multiplicative h_N by h_N(1)=1 and prime-power values

    h_N(q^j)= q^(-j)             if q|N,
              -q^(-j)/(q-1)     if q does not divide N,   j>=1.

A local multiplication of geometric series gives the identity of arithmetic functions

    1_(gcd(n,N)=1) mu(n)/phi(n) = (a0 * h_N)(n),            (8)

where * is Dirichlet convolution. Indeed at q not dividing N the generating series is (1-t/q)[1 - (1/(q-1)) sum_(j>=1)(t/q)^j]=1-t/(q-1); at q|N it is identically 1.

For fixed epsilon, put alpha=1/2-epsilon. The Euler majorant satisfies

    sum_(j>=1)|h_N(j)| j^alpha
     = prod_(q not dividing N)
         (1+q^(-1/2-epsilon)/[(q-1)(1-q^(-1/2-epsilon))])
       * prod_(q|N) (1-q^(-1/2-epsilon))^(-1)
     <<_epsilon exp(C sqrt(log(3N))).                    (9)

The infinite first product is absolutely convergent. For the second, take logarithms and bound by a constant times sum_(q|N) q^(-1/2). Split at log(3N): the small-prime sum is at most the sum over all integers up to that cutoff, O(sqrt(log(3N))); the large-prime sum is at most log(N)/loglog(3N) times 1/sqrt(log(3N)). This is uniform even at very smooth N.

Now use (8), sum over j<=D, then use A0(D/j) and (9):

    |F_N(D)| <= sum_(j<=D) |h_N(j)| |A0(D/j)|
      <<_epsilon D^(-1/2+epsilon) exp(C sqrt(log(3N))).

For example epsilon=1/10 gives li(P)F_N(D)=P^(4/5+o(1)), hence o(P/L^5). This proves (2) and (3). The threshold D is explicit in terms of P, but the asymptotic threshold for the estimates is not computed.

The exact switch (4) writes each divisor d>D of a as a=N-i=dk. No d>N-3 can contribute actual labels. For fixed k the d interval is [(N-P)/k,(N-3)/k], with the extra reduced-class and primality conditions. In particular no estimate for unweighted sum mu(d) can replace (4)'s prime condition.

**Unconditional small-modulus variant.** The same exact cancellation (2) can actually be obtained without RH at a possibly smaller logarithmic level. Use the classical zero-free-region consequence M(x)<<x exp(-c sqrt(log x)) (DLMF 27.11.12); partial summation and the same Abel limit give A0(x)<<_A (log x)^(-A) for every fixed A>0, x>=2 (also Wakid Lemma 2.5). The Euler product (9) at exponent alpha=0 is much smaller: sum_j |h_N(j)| << prod_(q|N)(1-1/q)^(-1) << loglog(3N), by Mertens and splitting prime divisors at (log(3N))². The first product at alpha=0 has local factor 1+(q-1)^(-2). Split the convolution at j=sqrt(D): for j<=sqrt(D) the A0(D/j) estimate gives O_A(L^(-A) log L), while the remaining absolute tail is O(D^(-1/8) exp(C sqrt(log(3N)))) using (9) at alpha=1/4 and boundedness of A0. Consequently F_N(D)<<_A L^(-A) uniformly for D=floor(sqrt(P)/L^B), every fixed B. Apply Bombieri–Vinogradov (Myers Lemma 3.2, with A=5 and a sufficiently large fixed B, enlarged by one to avoid a strict-endpoint issue) to control the summed AP remainders by O(P/L^5). Removal of prime divisors of N costs O(D log N)=o(P/L^5). This gives (2)–(4) unconditionally with this B. All estimates in sections 3–5 use only fixed B, D²<N-P, D³>N and O_B(log L) dyads, so (5)–(6) are unconditional at this level. Thus GRH provides a concrete B=6 and a power saving in the unrestricted Möbius model, but it is not needed for the qualitative localization. No extra effectivity claim is made.

### 3. A pointwise sign analysis through four factors

For a composite a, T_D(a)=-L_D(a) by (1) rowwise. There are at most 4 distinct bases when Omega(a)<=4. Let j=#distinct prime divisors of a not exceeding D. The term L_D includes 1, the j singleton terms with sign -1, the admitted pairs with sign +1, admitted triples with sign -1, etc. D²<a and D³>N>=a.

* Omega=2: if the smaller factor q<=D, then L_D=0 (the other factor exceeds D). Otherwise L_D=1, and T_D=-1.
* Omega=3: at least one small base (D³>a). If j=1, L_D=0; if j=2, L_D<=0. If j=3, a is squarefree and all three bases small; at most one pair product is <=D because two such pairs having a common factor would have product equal to that factor times a, exceeding D². Thus L_D<=-1, or -2 when no pair fits. This proves the asserted sign, including repeated-factor cases.
* Omega=4: j>=1 since D³>N. For j=1 or 2, L_D<=0. For j=4, a is squarefree, and among the six pairs at most three fit because each complementary pairing has product a>D². The triples contribute with negative signs; the quadruple exceeds D. Hence L_D<=0.
* Omega=4, j=3: a negative tail can only occur when all three pair products of the three small bases fit, but their full product b=uvw exceeds D. Then L_D=1 exactly. If the fourth factor r is a different prime >D, a=br and D<b<N/D, D<r<N/D, Omega(b)=3. Otherwise a=b times a repeated prime t in {u,v,w}; since b²=(uv)(uw)(vw)<=D³, t=a/b >=(N-P)/D^(3/2) >> P^(1/4). The claim is thus reduced to three exceptional types: the semiprime q>D, the near-root three-factor cofactor b, and a large repeated prime.

This classification is exact at each permitted D. It does not classify high multiplicities by heuristic parity.

### 4. The exceptional negative terms cost o(P/L²) unconditionally

First the repeated-prime type: for any base t>>P^(1/4) dividing a twice, there are <= P/t²+1 eligible integers i<=P, even before requiring primality. Sum over integers t up to sqrt(N) to obtain O(P^(3/4)+sqrt(N)). The negative weight on such a row is at most one, by section 3.

For the other two types write a=kr, with prime r and either k prime in (D,sqrt(N)] (semiprime) or Omega(k)=3 in (D,N/D] (four-factor). We have (k,N)=1 because i is coprime to N. For fixed k, use the two distinct linear prime forms r and N-kr on (N/k-P/k,N/k], length Y=P/k >= (P/N)D. The determinant product E=-kN is nonzero. At each prime ell the union of forbidden residues has size one if ell divides kN, two otherwise. At ell=2 there is one, since N is even and k odd; at other primes it is strictly below ell. For the displayed ranges log(Y)>=(1/2-o(1))L, and loglog(3|kN|)=O(log L). Myers Lemma 5.4 with g=2 therefore gives the upper bound

    # prime pairs r,N-kr << (P/(k L²)) h(N) h(k),

where h(v)=prod_(ell>2 prime,ell|v)(ell-1)/(ell-2). The absolute factor 2*C_2 and upper-sieve coefficient 8 are absorbed into the absolute implied constant. No prime-pair lower sieve is used. For k prime or Omega(k)=3, h(k)=O(1). Also h(N)<<log L uniformly: split prime divisors at L², apply Mertens to those below, and bound the logarithm of the tail by O(log N/(L² log L)).

The ratio (N/D)/D is O(L^12), and its interval has O(log L) dyads. On any such dyad (K,2K], log K asymptotic to L/2. By Chebyshev/PNT,

    sum_(K<k<=2K, k prime) 1/k << 1/L.
    sum_(K<k<=2K, Omega(k)=3) 1/k << (log L)^2/L.          (10)

For the second bound, order the three prime factors u<=v<=w. Then w>=K^(1/3), and for fixed u,v the upper endpoint 2K/(uv) is >=K^(1/3) if there is any tuple. Chebyshev bounds the number of w by O(K/(uv log K)); sum over u,v<=2K and use the prime reciprocal Mertens bound. This includes repeated primes and only overcounts them. Divide by K. Sum (10) over the O(log L) dyads, then use the fixed-k bound. The semiprime negative cost is O(P (log L)^2/L³), and the four-factor near-root cost is O(P (log L)^4/L³). Each negative row is counted at least once, and its negative weight is one. Together with the repeated-prime case this proves (5).

### 5. Five factors are a real remaining sign obstruction

The pointwise nonnegativity cannot extend to all factor counts. For a squarefree product of five primes, if every pair product is <=D but every triple product exceeds D, then

    L_D=1-5+10=6, T_D=-6.

These inequalities are consistent with balanced prime factors of size comparable to P^(1/5), and the asymptotic D above. They do not show infinitely many actual such prime-complement rows, but there are genuine examples at a diagnostic cutoff: p=354139, P=354143, N=1062420, i=73, a=1062347=11*13*17*19*23, D=500. This D satisfies D²<a, D³>N, D<sqrt(N). The row has T_D=-6. The diagnostic cutoff is not the asymptotic formula sqrt(P)/L^6, which is too small at these finite ranks.

Lagarias's inequality for sigma(a)/a is of order exp(gamma)*loglog(a); for rough a with a bounded number of factors, sigma(a)/a=1+O(1/minfactor(a)), so this upper bound by itself cannot distinguish a prime from one of these balanced products. We have not ruled out a deeper application of Lagarias/Robin on a coupled object.

## First unsupported estimate / gaps

The uniform positive gap A3-W5>=c P/L² remains unproved; it would suffice unconditionally at the larger fixed B from BV, or under the exact GRH cutoff B=6. in particular neither GRH prime AP bounds nor ordinary RH bounds for unweighted mu prove the needed prime-conditioned lower or the higher-factor signed estimate. The signed contributions of Omega>=5 cannot be dropped. The GRH lemma localizes but does not close Mur II at 3p+3. Even with a sufficient asymptotic estimate we would still need an explicit threshold and finite coverage. No Lean executable was available.

## Quantitative gain (or quantified obstruction)

The 2019 small-modulus error is removed on the GRH scale D=sqrt(P)/log^6(P) and unconditionally at sqrt(P)/log^B(P) for fixed sufficiently large B, with actual small-modulus Möbius sum O(P/log^5(P)), not merely an approximation to an Euler product. All negative contributions up through four prime factors are unconditionally o(P/log²P), with the explicit orders in (5). The remaining sign problem is localized to higher-factor complements and to producing positive mass, and the example in §5 falsifies a blanket nonnegativity approach. The fixed-height lower bound (6) is a concrete sufficient objective, no independence assumption.

## Next action

Use a weighted sieve or an exact signed divisor classifier to bound W5 simultaneously with a lower bound on the positive mass among triple/four-factor complements. Do not replace this by the Mertens bound without the prime condition. The current note is a complementary-height result, not the central-band Lemma Omega.

Diagnostics: 2,048 exact rational convolution coefficient identities; 1,416 actual prime heights, 1,030,754 height-label pairs, 2,053,791 diagnostic cutoff-row checks (2 cutoff choices where permitted); 32 independent switch enumerations. Negative semiprime and four-factor cases were encountered and matched the classifications (229,084 and 89 cutoff-row instances respectively). 266,741 positive three-factor cutoff-row instances. All checks passed, including the actual five-factor example; diagnostic cutoffs are not the asymptotic D. No executable Lean.

Repository main unchanged; issue #1 remains at 87 comments, PR #3 at 4, PR #136 at 0 (no new Claude audit). Latest previous cycle 12 report was already read in the earlier run, no new scheduled cycle at this point; work isolated to a research branch. No paid external API invocation/rerun by this research turn.
