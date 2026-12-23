# Mur II. A fixed-height cycle test with distinct primes and cofactor companions

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, joint deficits at a single height
- **Status:** proposal for independent review. Finite combinatorial implication proved below, arithmetic application conditional on the indicated estimates of #89. No exclusion of exceptional heights.
- **Assumptions:** Only the weighted mass, two strip estimates and reference sums stated below from [#89, wide-core §§1–3](https://github.com/paulbado/Goldbachproof/blob/25100424d33dc983393841ee4b71008e22a5ad62/research/proposals/chatgpt-2026-12-23-wide-core.md), before its pruning. In particular their analytic dependencies include [#89, wide-triple (2)](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md), H++ §9 and Akbary–Hambrook Cor. 1.4 (1.3) as used there. No additional distribution estimate. The matrix argument uses the finite spectral theorem, Hölder and weighted AM–GM.
- **Dependencies:** The cited commits are outside main. The present calculation uses neither the later exceptional-set estimates nor an independence hypothesis. Companion files are WilliamsonRainbow.lean (finite lift and scalar inequalities only) and the same-stem Python test.

## Statement

Let P tend to infinity through primes, L=log P, N even, K=log N/L in [5/3,7/4]. Use rows N-l for odd primes l<=P. Suppose at most .005 P/L rows have a prime factor above P. A deficient row has no prime power private to it in this original family.

For a fixed parameter z from the table take **all** deficient rows

    N-l = q r m,   sqrt(P)<q<r<=P^(1-1.01z),   m>=P^z,
    q,r prime,   gcd(m,Nqr)=1,   every prime factor of m <= sqrt(P).

Use vertices q on the left and r on the right. Give the edge e=(q,r) color m. There is at most one edge per pair since qr>P. Put t=log q/L, u=log r/L and w_e=t+min(u,.93)-.93. Then .07<=w_e<=t<=.875.

Use exactly D1,D2,D3 from the linked wide-core Statement. More explicitly integrate w(t,u)/(tu) on .5<t<u<1, t+u<K. Its marginals in t,u and s=t+u are Q(t)/t, R(u)/u and B(s) respectively. For the last marginal integrate in t with u=s-t. Define the regularized denominators with b=10^(-6)

    H_q=P(Q(t)+b)/(qL),    H_r=P(R(u)+b)/(rL),
    H_m=P(S_N(m) B(K-log(m)/L)+b)/(mL²).

Here S_N(m) is the product over primes p of p/(p-1) for p|Nm and 1-1/(p-1)^2 otherwise. Only used m occur and all are coprime to N. A prime appearing on both sides has two different denominators.

Count ordered closed walks with 2k edges, either starting side, counting the initial vertex only once in the list. Require all 2k physical primes distinct even across the sides, and all 2k colors distinct. For **each** edge choose another row f of the same color from the same family. All 4k primes on the companion rows must be mutually distinct and disjoint from the cycle primes. In particular all 4k labels l are distinct. Let Z_clean be the sum over these decorated cycles of the product over their 2k edge positions of

    w_e w_f / (sqrt(H_q H_r) H_m).                                   (1)

For each line and each fixed integer k at least the indicated minimum, uniformly for sufficiently large P under the above hypotheses,

    Z_clean > c^(2k).

| z | minimum k | c | pre-collision lower bound on spectral radius |
|---|---:|---:|---:|
| .01000 | 76 | 1.10 | 1.104 |
| .00500 | 151 | 2.63 | 2.64 |
| .00100 | 751 | 4.37 | 4.374 |
| .00005 | 15001 | 4.84 | 4.845 |

The threshold for P may depend on k. No growing-k assertion is required. In particular at k=151 there must be configurations of 604 distinct rows with 906 distinct window primes, including 302 distinct cofactor values shared in pairs.

## Proof or derivation

### 1. Analytic interface and trimming

Write normalised sum for L/P times an ordinary sum, J=.09255+(K-5/3)/4. In wide-core §3, **before** the endpoint cuts in (4), the normalised exact-double weight is at least 2.20 J+.00068-o(1). We use the two density upper bounds (1) and (2) of that note only on the following fixed strips.

* At u>1-1.01z one has t<=K-u<=.766. The incidence bound 9.6 costs at most 9.6(1.01z)(.766)+o(1) in weight.
* On the remaining rows with m<P^z, t+u>=K-z-o(1). Thus t>=K-1+.01z-o(1), u>.82, so the high-high estimate applies with fixed slack, e.g. .005z. At each t the u width is at most z+o(1), and the t span at most 1-K/2<=1/6. The density 4/((2-K)tu) times w<=t is bounded by 16/.82. The cost is at most 16z/(6(.82))+o(1).

The sum is <10.7z+o(1). Private powers cost o(1) since a base <=P^(1-1.01z) can have a unique strict maximum on only one row. Repeated window factors cost o(1) since a square above P hits at most one row per base, with base <=sqrt(N). Also discard l|N at negligible cost. There is no additional factor >P on a double since K<2. This leaves the family above, up to harmless additions. Write W for its normalized weight and M_i for the normalized sum of H over used vertices in role i. Then for large P

    W >= 2.20 J+.000679-10.7z,    M_i <= J+.000002.                   (2)

Indeed wide-core §3 gives J+o(1) before adding b. The extra costs are bounded by b(log 2+o(1)) for primes by reciprocal-prime Mertens and b(K-1+o(1)) for m by the harmonic sum, since m<P^(K-1). This argument does not need a mean estimate on a sparse subset of m.

### 2. Lift by a companion before taking a trace

Let d_m=sum_(e of color m) w_e and put

    A_e = w_e d_m/(H_m sqrt(H_q H_r)).

Let A be the symmetric adjacency matrix using A_e in both directions, with zero diagonal. Let A_m denote its color-m part. On the vector h of square roots of prime denominators the Rayleigh quotient is

    2S/(M_1+M_2),    S=(L/P) sum_m d_m²/H_m >= 2a W - a² M_3,

by summing (d_m-aH_m)²/H_m. Use a=1.05,1.62,2.09,2.20 in table order. Substitution of (2) beats the last column, checked at J=.09255,.114 since after clearing denominators the comparisons are affine. In particular Z=tr(A^(2k)) is at least that column raised to 2k. This trace counts (1) before exclusions, including unrestricted choices of companions.

### 3. Sparsity in the weighted matrix

Throughout this section o(1) in an exponent absorbs powers of L and absolute constants. Each integer v among the vertices and colors has at most 1+P/v incident rows by counting labels in one class. In particular d_m/H_m=O(L²). For a prime p and a used color m the number of rows containing both is at most 1+P/(pm) by coprimality. Hence coordinatewise

    A h <= P^o(1) h,    A_m h <= P^(-z+o(1)) h,

since (1+P/(pm))/(P/p)=p/P+1/m <= 2P^(-z). Consequently

    ||sum_m A_m²|| <= P^(-z+o(1)).                                  (3)

Indeed apply the sum to h and use both inequalities. A nonnegative symmetric matrix C with Ch<=D h has norm at most D by diagonal similarity and the maximum row sum. In particular every (A²)_ii is at most this bound since each edge has a single color. Finally

    T=tr(A²) <= P^(K-1-z+o(1)),                                     (4)

since there are at most P rows and A_e² <= P^o(1) qr/P² with qr<=N/P^z.

### 4. Removing repeated colors and repeated physical primes

For prescribed distinct edge positions of the same color their trace contribution is

    sum_m tr(A_m A^a A_m A^b),      a+b=2k-2, a,b>=0.

In an orthonormal eigenbasis of A, bound each term (A_m)_{ij}² λ_i^a λ_j^b by replacing the eigenvalue product by

    (a |λ_i|^(2k-2)+b |λ_j|^(2k-2))/(2k-2).

By symmetry this bounds the sum by tr((sum_m A_m²) A^(2k-2)), at most P^(-z+o(1)) tr(A^(2k-2)) by (3) and positivity of the even power.

For two prescribed vertex positions at cyclic distance l, adjacent matches are impossible. Otherwise 2<=l<=2k-2. Sum (A^l)_{ij}(A^(2k-l))_{ji} over i,j representing the same prime. Write U_i(x)=(|A|^x)_{ii} using spectral absolute value. Cauchy bounds each absolute entry by sqrt(U_i(x)U_j(x)). Log convexity by Hölder gives

    U_i(l) U_i(2k-l) <= U_i(2) U_i(2k-2).

Thus the product is bounded by the average of the right sides for i and j. Each i has at most two matches, including itself. This costs at most twice the same bound as for colors, including across the two roles.

By Hölder, tr(A^(2k-2)) <= T^(1/(k-1)) Z^((k-2)/(k-1)). Summing over position pairs, the fraction lost is at most

    O(k²) P^(-z+o(1)) (T/Z)^(1/(k-1))
       <= P^((K-1-kz)/(k-1)+o(1)) = o(1).                           (5)

Here k is fixed and kz>3/4. Trace (4), in place of the number of vertices, saves a quarter in the required length at the upper endpoint.

### 5. Removing collisions of companions

For a fixed surviving cycle choose companions successively. At each step fewer than 6k physical primes are forbidden. For a prescribed one p the weight of forbidden choices divided by H_m is at most

    (1+P/(pm))/H_m <= b^(-1) L² (m/P+1/p) <= P^(-1/4+o(1)).

To make this a relative bound, first delete from A all colors with d_m/H_m < P^(-1/8). This deletion can equivalently be performed **before §4**. It loses at most P^(-1/8) W in S, hence leaves the strict spectral bounds of §2 intact for large P (the affine tests have fixed positive slack and W=O(1)). All upper bounds (3)–(4) persist. For every retained color the forbidden fraction is now O(k) P^(-1/8+o(1)). Multiplication over the fixed number of choices leaves 1-o(1) of the weight. This proves the table, with slack. The choice f=e is excluded automatically.

## First unsupported estimate / gaps

At z=.005 and k=151 the first missing estimate on this route is a uniform upper bound on the clean sum, for example limsup Z_clean^(1/302) <= 2.63 over the stated band. The proof actually forces liminf >=2.64 along any infinite sequence of low-witness heights, conditional on (2). An averaged upper bound allowing a single exception would not suffice. No such upper bound, effective cutoff, or conclusion outside this band is claimed.

## Quantitative gain (or quantified obstruction)

The same-height degree obstruction now forces closed configurations after discarding every repeated color and all unintended prime coincidences. The exponent in (5) at z=.005, k=151 is at most -1/30000 before the o(1). Each factor (1) is at most b^(-2)L³ m sqrt(qr)/P² <= b^(-2)L³ P^(-3/4), since m qr<=N and qr>P. Thus in this case the number of ordered configurations exceeds (2.63 b² P^(3/4)/L³)^302. This does not assert disjointness between different configurations.

## Next action

For a cycle write m_i for its successive colors and l_i for its successive labels. The alternating products obey exactly

    product_even (N-l_i) / product_odd (N-l_i) = product_even m_i / product_odd m_i.

The left side is 1+O_k(P/N). An upper estimate would have to exploit the prime labels, the companions and this near equality together. Dropping the companions or treating the ratio as an exact equality is unjustified.

## Supplement. Forcing uncancelled prime factors on every cofactor

The alternating ratio admits a stronger test at longer lengths. The only extra analytic ingredients are [Akbary–Hambrook, Lemma 3.1(b),(f), equations (3.3) and (3.11)](https://arxiv.org/pdf/1309.2730), namely a logarithmic prime sum and Brun–Titchmarsh. This supplement is independent of the numerical verification of the first table.

For each of the four z, keep the same c and take any fixed integer k with **kz>7.5**. Put y=z/10. Impose these additional restrictions on the clean sum.

* In each m the part supported on primes <=P^y is at most P^(.85z).
* The complementary parts are squarefree and pairwise coprime across cycle edges. Each such part is at least P^(.15z). The companion of an edge still has the very same m.

The restricted sum still exceeds c^(2k) for sufficiently large P. Thus, for example, z=.005, k=1501 forces 6004 distinct rows. In lowest terms **both** numerator and denominator of the alternating ratio exceed P^1.125. In particular the ratio cannot equal one, although its distance from one is O_k(P/N). Both facts can coexist.

### A. An eighth factorial moment

For p<=P^y put x_p=log p/L. Let U be the sum of x_p over distinct such p dividing m. If U>=8y, the sum of products of x_p over ordered lists of eight distinct such divisors is at least 8! y^8. Indeed after j choices the remaining sum is at least (8-j)y, for j=0,...,7.

For any such list its product d of primes is <=P^(8y), and d|N-l with (d,N)=1. Bound the normalized number of labels by 2/((1-8y) phi(d)) using (3.11). The sum of the eighth moment over normalized rows is at most

    2/(1-8y) (sum_(p<=P^y) x_p/(p-1))^8 <= 2y^8/(1-8y)

by (3.3) for sufficiently large P. Consequently the loss in W from U>=8y is at most

    (7/8) 2/((1-8y) 8!) < .000044.                                 (6)

Repeated prime powers contribute o(1) to the normalized sum of (log m-log rad(m))/L. For powers p^j<=sqrt(P), j>=2, apply (3.11) and sum 4 log p/(L phi(p^j)), a convergent sum times 1/L. Above sqrt(P) use 1+P/p^j. The reciprocal tail with log p converges to zero, and there are O(P^(.375) L) possible powers since m<P^(.75). Thus removing rows with repeated contribution above .05z costs o(1). We may also remove all m divisible by the square of any p>P^y, since this alone contributes at least y>.05z. Each removal here depends only on m.

Subtract .000044 from the W lower bound in (2), absorbing o(1) with the original slack. In table order the resulting spectral lower bounds are strictly above 1.103, 2.64, 4.372 and 4.843 by the same affine calculation. Use the deletion of low d_m/H_m before taking traces as in §5.

### B. Overlapping color classes

Replace the individual matrices A_m in the color-collision test by C_p, the sum of A_m over all m divisible by p, for P^y<p<=sqrt(P). A row occurs at most .75/y times in this system, so sum_p C_p h <= (.75/y) A h. At each prime vertex v the number of rows of C_p there is at most 1+P/(pv) since v>sqrt(P). Hence C_p h <= P^(-y+o(1)) h, giving

    ||sum_p C_p²|| <= P^(-y+o(1)).

The trace sum over p upper bounds the weight of any collision by positivity, even with multiple counting. The earlier vertex test is unchanged. As (4) still holds, the relative collision loss is at most

    P^((K-1-z)/(k-1)-y+o(1)) = o(1)

because ky>.75 and z>=y. Every retained m has a prime above P^y, so this also excludes repeated m. Companion selection works as before. The only repeated large factors allowed in the cofactor slots occur within their prescribed edge-companion pairs.

### C. Consequences and limitation

For any partition of the 2k cycle edges into two sets of k, reduction of the ratio of their cofactor products leaves at least P^(.15zk) on each side. All prime factors above P^y in a given cofactor survive, since the other cofactors avoid them. In particular this holds for the alternating ratio, and .15zk>1.125. Also the 4k integers N-l of the configuration are multiplicatively independent. In an integer exponent relation, a fresh prime on each companion kills its exponent first. Then a prime above P^y in each cycle cofactor kills that cycle exponent since it is <=sqrt(P) and does not divide any other cycle cofactor.

This rules out a reduction based on exact product identities among the rows of such a configuration. The first gap is still an upper bound, now on the restricted sum at one of these longer lengths. The prime factors called fresh here are relative to the selected configuration only. None is asserted private in the full height.
