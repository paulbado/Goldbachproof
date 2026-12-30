# Mur II at 3p+3: absolute parity cancellation through a growing factor-count range

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 UTC
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / lower complementary height / signed primo-radius / follow-up to #137
- **Status:** proved on paper (unconditional upper bounds and exact reduction); pending independent review, no Lean execution. The new bound controls genuine prime-conditioned rows, uniformly at the designated height, but not the entire remaining signed sum. No Goldbach or Mur II closure is claimed.
- **Assumptions:** ordinary PNT (in particular nextprime(p)/p -> 1), Chebyshev's bound, prime reciprocal Mertens formula, and the uniform upper sieve for two distinct linear prime forms in Myers, *A generalised Kummer's conjecture*, Glasgow Math. J. 52 (2010), 453–472, Lemma 5.4, p. 466 (Halberstam–Richert Theorem 5.7), DOI 10.1017/S0017089510000340, https://arxiv.org/abs/0908.0879. For the final Goldbach identity with the small-cutoff error, use PR #137 Proposition 1 and its unconditional BV variant (sufficiently large fixed B); alternatively its RH + Dirichlet GRH variant at B=6. No RH/GRH is used in the new upper bounds. All implied constants below are independent of p and N; they may depend on fixed B and any fixed multiplicity parameter explicitly indicated.
- **Dependencies:** PI Idriss Olivier Bado, *New Discovery on Goldbach Conjecture*, 2019, IJPSAT 13(2), 216–221, reflected progression idea; #137 (head 82d94a98af0b299a6a487d7c8b67791dcf1da4db), not its 2019 unsupported error cancellation. Related central-divisor estimates: M. Wakid, *Central Möbius Divisor Sums and the Square-Root Transition in Goldbach’s Problem*, Hexagon 2612.04274v1, Theorem 1.2, https://hexagonmath.org/pdf/2612.04274v1. Our estimate below is restricted by factor count, with a different absolute row score, and does not assert improvement of Wakid's unrestricted estimates. No reliance on the central-band .410 score or F/AP2/AP3.

## Statement

Let p tend to infinity through odd primes, P=nextprime(p), N=3p+3, L=log P, ell=log L. In particular 2P<=N<=4P for sufficiently large P. Let B>=6 be fixed, D=floor(sqrt(P)/L^B), and

    I={i odd prime <=P: gcd(i,N)=1},
    a=N-i,  P<=a<=N,
    U(a)=sum_(d|a, d<=D) mu(d),
    C(a)=#{d|a: d>D and a/d>D}.

Write Omega(a) for prime factors with multiplicity, q_min and q_max for smallest and largest prime factors of a, and

    H(N)=prod_(r|N, r>2 prime) (r-1)/(r-2).
    R=floor((7/20) ell), y=exp(L^(1/100)).

For a composite a define the discard condition E(a):

    Omega(a)<=R AND
    [Omega(a) even OR mu(a)=0 OR q_min(a)<=y OR q_max(a)>D].

**Theorem A (unconditional absolute estimate, growing complexity).** Uniformly for the above p,

    sum_(i in I, a composite, E(a)) |U(a)| <<_B P/L^(2+1/50).       (1)

In particular this removes *every* even factor count up to a growing threshold, not merely a fixed list of even values, including nonsquarefree rows in the same range. It also removes *all* rows with a small or very large prime factor in that range. The actual logged saving in the proof before absorbing polyloglog factors is at least 0.0299 for the small-factor contribution and 0.0399 for the central contribution.

**Theorem B (fixed-complexity compactness).** Fix integer m>=3. For 0<epsilon<=1/(8m), uniformly for p sufficiently large in terms of m,B and for epsilon in this interval,

    sum_(i in I, Omega(a)=m, q_min(a)<=P^epsilon) |U(a)|
      <<_(m,B) H(N) P/L² * epsilon (1+log(1/epsilon))^(m-3)
          + O_m(P^(1-1/(4m))+sqrt(P)).                           (2)

This allows the fixed-m contribution to be studied on a compact logarithmic factor simplex, with an explicit vanishing normalized error as epsilon decreases. This is an absolute estimate for the true signed score, not an estimate for all nearly-prime complements.

**Corollary (exact residual).** Write G=#{i in I:a prime}. Under the unconditional small-cutoff estimate of #137 (B sufficiently large), or its RH/Dirichlet GRH version B=6, Theorem A and the estimates below give

    G = 2 B3 - 6 B50 - 4 B51 - 2 B52 + 2 B54
          - W_odd - W_big + O_B(P/L^(2+1/50)),                   (3)

where B3 counts squarefree triprime complements with all prime factors in (y,D] and C(a)=0, B5j counts squarefree five-factor complements with all factors in (y,D], C(a)=0, and exactly j of their ten two-factor products >D. Here W_odd is the *signed* sum of U(a) over squarefree complements with odd 7<=Omega(a)<=R, all factors in (y,D], with NO restriction on C(a). W_big is the signed sum over all complements with Omega(a)>R. Both sums are on the actual primes i in I. Formula (3) is valid for sufficiently large P (in particular R>=5). It gives a precise one-sided quantitative target:

    2 B3 + 2 B54 - 6 B50 - 4 B51 - 2 B52 - W_odd - W_big
           >= c P/L²                                            (4)

for some fixed c>0 would close this sufficiently large-p family. (4) is **not** proved here. Neither W_odd nor W_big can be discarded on parity grounds.

## Proof or derivation

### 1. Uniform sieve input and a weighted multiset estimate

Define h(r)=(r-1)/(r-2) for odd primes r, and h(k)=prod_(r|k) h(r) for odd k (h(1)=1). Let h*(k)=prod_(r^e||k) h(r)^e, so h(k)<=h*(k) and h* is completely multiplicative on odd integers.

For fixed odd k with gcd(k,N)=1, look at the prime forms v and N-kv on ( (N-P)/k, N/k ], an interval of length Y=P/k. The determinant product is -kN. At 2, there is one forbidden residue; at odd r dividing kN there is one, otherwise two. Thus the product in Myers Lemma 5.4 is exactly 2 C_2 H(N) h(k), with C_2 the usual twin prime constant. (Since gcd(k,N)=1 the two finite products have disjoint primes.) For k<=4P/Z, where Z=P^(1/(3R)), we have log Y>=L/(3R)-log 4; the error in that lemma is O(R ell/L)=o(1) uniformly since |kN|<=16P². Consequently

    #{v prime: 3<=N-kv<=P, N-kv prime} << H(N) h(k) R² P/(k L²). (5)

We may include i not in I for upper bounds, but only apply the sieve to k coprime to N from actual rows. In later positive reciprocal sums, after applying (5), we enlarge the set of k and drop coprimality and product constraints. No prime-pair lower sieve or uniform lower bound is asserted.

A prime variable u>=Z in a multiplicative interval (A,BA] with ratio B>=1 contributes

    sum 1/u << R (1+log B)/L,                                   (6)

by splitting its intersection with [Z,N] into O(1+log B) dyads and applying Chebyshev. The same bound holds with h(u)/u since h(u)<=2 for odd primes. This does not require a PNT in short intervals.

Let z=7/40. A multiset of remaining prime factors corresponds uniquely to an integer, so for one or two such multisets one may use an Euler product without an ordering factor. By Mertens and h(r)=1+1/(r-2),

    M= sum_(3<=r<=N prime) h(r)/r = ell+O(1),
    K(z)=prod_(3<=r<=N prime) (1-z h(r)/r)^(-2)
        = exp(2z M+O(1)) << L^(2z).                             (7)

The O(1) is uniform, since zh(r)/r<=2z/3<1 and sum 1/r² converges. In particular for any nonnegative integer e and any pair of odd integers b,c with prime factors <=N and Omega(b)+Omega(c)<=R-e-2,

    sum h*(b)h*(c)/(bc) <= z^(e+2-R) K(z).                        (8)

Indeed each admissible summand times z^(Omega(b)+Omega(c)) is at least z^(R-e-2) times the unweighted summand; all summands are nonnegative. If R-e-2<0 the sum is empty. Importantly, b and c are allowed to be nonsquarefree and to share prime factors. This is an upper bound by all multisets, not a claim that their resulting products satisfy the row equations.

Finally H(N)<<ell uniformly: the factor for r is (1-1/r)^(-1) times a convergent-product correction 1+O(1/r²). Apply Mertens below L² and log-product <=O(log N/(L² log L)) above it. Put

    beta=2z -(7/20) log z = 0.9600392567705179... < 0.9601.

Since R<= (7/20) ell, z^(-R)K(z)<<L^beta. The inequality beta<0.9601 is certified by the rational log series in the companion script. (1) uses only beta<0.9601, not the displayed rounding.

### 2. Remove large squares

If a row has a prime r>y with r²|a, the count of integers i in [1,P] in that residue class is <=P/r²+1. Sum even over all integers r with y<r<=sqrt(N). This bounds the number of such rows by O(P/(y-1)+sqrt(P)). When Omega(a)<=R, the absolute score is at most 2^R. Therefore their total absolute score is

    O(2^R (P/(y-1)+sqrt(P)))=o(P/L^A)                           (9)

for every fixed A, since y=exp(L^.01), R<=.35 ell. When needed, a central-divisor count is at most tau(a)<=2^Omega(a), so the same estimate applies to C(a). In all the remaining rows, any prime exceeding y occurs exactly once.

### 3. Central-divisor incidence bound

We show, **without a squarefree or parity assumption**,

    sum_(i in I, 2<=Omega(a)<=R) C(a)
      <<_B H(N) P R³ (1+ell) L^(beta-3)
             + O(2^R(P/(y-1)+sqrt(P))).                        (10)

Discard the large squares by (9). Every counted incidence d has D<d<=N/D and D<a/d<=N/D. Since D>=P^(1/3) for large P, each of d and a/d has a prime factor >=Z=P^(1/(3R)). Choose their largest prime factors u,v, respectively, and write d=u b, a/d=v c. These factors exceed y for sufficiently large P (since L/(3R)>L^.01), and thus are distinct and each occurs once. Even if we count more choices of u,v than just the largest, the incidences are bounded above: the full tuple (u,v,b,c) determines a and d. It also determines i=N-a.

For fixed b,c,u, let k=u b c; (5) applies because actual v>=Z and a<=4P. For fixed b,c the permissible u lies in (D/b,N/(Db)] and u>=Z. Its ratio is N/D²=O_B(L^(2B)) (the floor changes only a bounded factor). By (6) the weighted reciprocal contribution is O_B(R(1+ell)/L). The remaining multiset count has Omega(b)+Omega(c)<=R-2. Bound it by (8) with e=0 and apply (7); bound h(k)<=h(u)h*(b)h*(c). Thus the incidence sum satisfies (10). In fact (10) is O_B(P/L^(2+.02)) because H(N)<<ell, R=O(ell), and 1-beta>0.0399.

The argument uses the actual prime row relation to count v, via (5). A raw divisor estimate on all integers a would not give the second factor 1/L.

### 4. Small prime factor: exact finite difference

For any prime q|a let e>=1 be its full exponent, b0=a/q^e. Partition the squarefree divisors according as q is present or absent. Exactly,

    U(a) = sum_(d|b0, D/q<d<=D) mu(d).                           (11)

If q<=y and Omega(a)<=R, then d>=D/y>=P^(1/3) for sufficiently large P, and

    b0/d >= P/(q^e D) >= P/(y^R D) >= P^(1/3),

since R log y=o(L). After excluding large squares by (9), both d and b0/d therefore have distinct single prime factors u,v>=Z>y. Write d=u b, b0/d=v c. Now k=q^e u b c, and Omega(b)+Omega(c)<=R-e-2. We bound |U| by the number of these incidences (ignoring the sign and the squarefree restriction on d). The choice of a small prime factor can be fixed, e.g. its smallest; summing over all q<=y only overcounts the resulting nonnegative bound. The full tuple determines the counted incidence.

Use sieve (5) in v and reciprocal estimate (6) in u, with u in (D/(q b),D/b]. The interval ratio is q, not P. The total upper bound is

    << H(N) P R³/L³ * z^(-R) K(z)
       * sum_(q<=y odd prime) sum_(e>=1) z^(e+2) h(q) (1+log q)/q^e
    << H(N) P R³/L³ * L^beta * (1+log y).                       (12)

Here h(k)<=h(q)h(u)h*(b)h*(c), and (8) accounts for the full multiplicity e. Terms e>R-2 are empty; extending the positive geometric sum is safe. The final prime sum is O(1+log y) by Chebyshev and h(q)<=2. This also works when q is repeated. For log y=L^.01, (12) is O_B(P/L^(2+.02)), since 1-beta-.01>0.0299 and all powers of ell are absorbable into the spare .0099. Combining with (9) proves this bound for every low-complexity small-factor row.

In particular every nonsquarefree row with Omega(a)<=R belongs either to (9) or to (12). No squarefree assumption has been made on the remaining multiset products in (8).

### 5. Even parity and large prime factors

If a is squarefree composite of even Omega(a), then mu(a/d)=mu(d) for every d|a. Since D²<a, the low divisors d<=D and their partners a/d<=D are disjoint. The remaining divisors are precisely those counted by C(a). The full Möbius sum vanishes, hence

    2 U(a) = -sum_(d|a, d>D, a/d>D) mu(d),
    |U(a)| <= C(a)/2.                                          (13)

This does not need every individual prime factor <=D. It holds exactly even at endpoints d=D or a/d=D (they belong to the low or partner family).

For any composite a with r=q_max>D, put k=a/r>1. Divisors of a <=D cannot contain r, so U(a)=U(k). The entire Möbius sum of k is zero, and

    |U(a)| = |sum_(d|k, d>D) mu(d)| <= C(a),                     (14)

because a/d>=r>D for each counted divisor. Repeated factors r cause no problem for the equality of the low sums. By (10), (13) and (14), both these classes have negligible absolute score for Omega<=R. Together with sections 2 and 4, this proves (1).

### 6. Fixed-complexity refinement

Let Omega(a)=m>=3 be fixed and q its smallest prime factor, q<=P^epsilon with 0<epsilon<=1/(8m). Split off rows with any square r²|a, r>=P^(1/(4m)); these have absolute score O_m(P^(1-1/(4m))+sqrt(P)) by the elementary count of section 2. For the rest use (11). As d>D/q and b0/d>=P/(q^e D), both sides are >=P^(1/3) for sufficiently large P depending on m,B only. Therefore the selected u,v>=P^(1/(3m)) are distinct and not repeated.

Repeat the two-prime argument with m in place of R. All remaining at most m-e-2 prime factors (with multiplicity) are >=q; they may be summed as ordered factors for an upper bound. Since h(k)<=2^m, it is bounded uniformly in p. Their reciprocal sum is at most

    O_m((1+log(L/log q))^(m-3))

by prime Mertens, because e>=1 and q<=P^(1/(8m)). Thus the normalized bound after summing u in its ratio-q window and v by (5) reduces to

    sum_(q<=P^epsilon prime) (1/q) ((1+log q)/L)
                     (1+log(L/log q))^(m-3).                    (15)

Partition t=log q/L into bands epsilon/2^(j+1)<t<=epsilon/2^j, j>=0. On each nonempty band the sum of prime reciprocals is O(1) uniformly, by Mertens (or dyadic Chebyshev); 1+log q<<log q for q>=2. The remaining weight is O_m(epsilon*2^(-j)(1+log(1/epsilon)+j)^(m-3)). Summing the geometric tail proves (2), even if epsilon depends on P; if P^epsilon<2 the sum is empty. This does not provide uniformity in unbounded m; that separate issue is handled in (1) only for the stated smaller growing cutoff.

### 7. Exact sign formula on the surviving rows

With the notation of #137, for a composite row the upper-tail T_D(a)=-U(a), while for a prime U(a)=1, T_D(a)=0. The small-cutoff estimate of #137 gives G=-sum_(i in I,a composite) U(a)+O_B(P/L^5). By (1), after discarding E(a), every remaining composite with Omega<=R is squarefree of odd multiplicity, all primes in (y,D]. We further discard every remaining row with C(a)>0 **only for fixed m=3 or 5**: for those two m, |U(a)|<=2^m, so (10) suffices. A mere bound on C(a) does not bound |U(a)| for odd Omega. For growing odd m>=7 we do NOT assert this stronger discarding using (10) alone.

Here is a quantitative bound which does supply it at a slightly more limited complexity: for each fixed m the count of such incidences obeys O_(m,B)(H(N) P (1+ell)^(m-1)/L³) via (5),(6) and summing the remaining m-2 prime reciprocals. Multiplication by 2^m is harmless only at fixed m. In the growing range, we can instead use weighted multiset argument with an additional factor 2^m: it leads to the exponent alpha*(1+log(4/alpha)) rather than alpha*(1+log(2/alpha)), which exceeds 1 at alpha=.35. This is not sufficient to discard all growing odd central rows.

**Thus W_odd includes all central rows in the stated growing odd range.** The definitions of B3 and B5j retain C(a)=0; their fixed-m error is O(P/L^(2+.02)) by (10) and the fixed bound 2^5.

For squarefree three-factor rows with all singleton primes <=D, no pair product can be <=D: its complementary singleton would make a<=D². Thus U=1-3=-2 exactly on the whole triprime class, not just a balanced subcase. This also simplifies the definition of A3 in #137.

For squarefree five-factor rows with all primes <=D, C(a)=0, all empty/singleton divisors are admitted and all quadruples/quintuples exceed D. Each complementary pair/triple has exactly one admitted member. Let j be the number of two-factor products >D. Then the admitted pair count is 10-j, triple count j, and

    U=1-5+(10-j)-j=6-2j.                                      (16)

Any two large pairs must intersect: otherwise each large pair is >=a/D because C(a)=0, and their product is >=(a/D)^2>a. A pairwise-intersecting graph of edges on five vertices is contained in a star or a triangle (take two meeting edges; an edge avoiding their common vertex must join their other endpoints; then every subsequent edge is in that triangle). Thus j<=4. Scores U for j=0,1,2,3,4 are respectively 6,4,2,0,-2. This proves (3) with the precise convention above.

The sign difficulty survives away from all central boundaries: balanced squarefree products of 2k+1 primes with logarithmic sizes close to 1/(2k+1) have U=(-1)^k binom(2k,k), by the alternating binomial identity. In particular odd factor counts congruent to 1 modulo 4 have positive U and negative upper-tail score. This is a pointwise shape obstruction, not a lower bound for counts of these actual prime-complement rows.

## First unsupported estimate / gaps

The sign inequality (4), with W_odd including ALL central rows at odd m>=7, is open. In particular the new growing range cuts off at R=floor(.35 loglog P), not the full high-factor range; W_big can have either sign. Nor does this prove a positive lower bound for B3. Uniform cancellation outside the small-cutoff range would require new input on primes jointly with factorized complements, not just RH/GRH or Lagarias. Even after a positive asymptotic gap, an effective threshold and finite coverage are required. The main central band of Mur II and Lemma Omega remain open.

## Quantitative gain (or quantified obstruction)

The previous PR bounded the negative score through Omega=4. Theorem A controls absolute scores on the much larger growing parity, squareful and small/large-factor classes with explicit power of log P; this holds at each designated height, not only on average. The mechanism is complement symmetry plus a two-prime sieve *and* a weighted multiset sum, preserving the prime-pair factor 1/L². Theorem B gives an additional uniform compactness estimate for each fixed factor count. Neither theorem resolves the odd balanced sign competition.

More generally the central and small-factor proof uses any fixed alpha>0 with z=alpha/2 and beta=alpha(1+log(2/alpha))<1, choosing the exponent in log y below 1-beta. The proof of (7) works for 0<z<1. We chose alpha=.35 and log y=L^.01 to leave explicit slack .0299 before absorbing loglog factors. This is a ceiling of the present absolute multiset estimate, not an optimal ceiling for the actual arithmetic problem.

## Next action

Attack the signed difference between the three-factor and five-factor profiles on the compact simplex of (2), and the growing-odd and high-factor residuals in (3). A lower sieve for triprime complements alone is insufficient (balanced five-factor U=6 is real). A promising concrete test is a multi-cutoff linear combination: choose a lower cutoff P^t (t<1/2), derive its low-sum cancellation, and optimize weights against the exact odd-profile scores, including the semiprime loss introduced by the lower cutoff. Require an explicit quantitative margin rather than assuming random parity. No paid external API calls or paid workflow reruns were made, and main is untouched.

### Reproducibility and repository/API check

Companion script: `chatgpt-2026-12-27-primo-radius-growing-parity.py`. Run with Python 3, no external packages or network. Executed successfully:

- exact rational logarithm bound beta<.9601, 45 multiset Euler-product inequalities;
- 100,000 attempted rational five-factor shapes and 19 balanced binomial identities; all five possible scores realized, with examples printed;
- 479,970 integer/cutoff rows (1,286,576 exact prime-factor finite differences), including 146,095 squarefree even rows;
- 1,437 actual p heights, 3,183,853 row/cutoff checks, 5,957,072 exact prime-factor finite differences, 1,449,630 squarefree even rows, and 179,313 squarefree triprime all-small cases; the actual balanced five-factor example in #137 is reproduced.

These are finite diagnostic cutoffs D with D²<a, not the asymptotic cutoff or a verification of analytic estimates. In particular R=.35 loglog P reaches meaningful factor counts only at very large P. No explicit effective P0 and no executable Lean environment were available.

Main SHA was unchanged on read; issue #1 and Claude audit #98 have no new pointwise closure, and #137 is the immediate scientific dependency. The latest accessible bounded API workflow run 52065671641 (completed 06:03 UTC on 27 Dec 2026) reports success, with two API calls completed and no proof status change. Its usage artifact exists (17958159761), but two download attempts plus retry from this environment returned HTTP 503; actual token/cost totals could not be verified. No paid calls/reruns were initiated, and no anomaly is inferred from this transient artifact delivery error.
