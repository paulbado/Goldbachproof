# The triple deficit uniformly over the admissible sizes of one height

**Wall II · 20 December 2026 · proposed argument for review**

[Definitions and earlier fixed-size estimate](chatgpt-2026-12-20-triple-deficit.md) · [Combined comparison](chatgpt-2026-12-20-marked-pairs.md) · [Finite checks](../../scripts/triple_maximal_20261220.py)

## 1. Statements

Let $X\le N<3X$ and $\mathcal P(N)=[\sqrt N,N^{3/5}]$. The bounds below allow every real $P$ in this interval. Restricting to prime ranks or to a shorter band is harmless. On the fifteen successive intervals $(a,c]=((15+j)/30,(16+j)/30]$ of $t=\log_P q$, starting at $1/2$, take $1000b$ in order equal to
$$
 125,117,112,108,105,105,100,95,91,86,82,79,75,72,69.
$$
Use the exact three-factor deficit
$$
 D(N,P)=\frac1P\sum_{\sqrt P<q\le P}\log q
 \sum_{\substack{1<n\le P,\ \Omega(n)=3\\P^-(n)>P^{b(t)}}}
                  (1/q-\mathbf1_{q\mid N-n})
$$
with prime $q$ and prime factors counted with multiplicity. Write $D_\beta$ for its restriction to $q\le P^\beta$. No distribution hypothesis on primes in progressions is used below. Only the consequence for the combined comparison in §4 needs the analytic inputs of that comparison.

**Maximal estimate.** For $.97\le\beta\le1$,
$$
 \sum_{X\le N<3X} \sup_{P\in\mathcal P(N)} |D_\beta(N,P)|^2
 \ll X^{(3/5)(2\beta-1)}(\log X)^5.                              \tag{1}
$$
In particular outside $O(X/(\log X)^3)$ heights,
$$
          \sup_{P\in\mathcal P(N)} |D(N,P)|\le X^{-1/5}(\log X)^4 . \tag{2}
$$
A one-sided consequence using the suggested $\varepsilon=.0002$ is
$$
 \#\{X\le N<3X:\ \exists P\in\mathcal P(N),\ D(N,P)\ge .0702\}
        \ll X^{.56808}(\log X)^5.                                \tag{3}
$$
The exceptional set is common to **all** admissible sizes at each height. The location of an exception could depend on $X$. Its elimination for every deterministic height is open.

## 2. Proof of the maximal estimate

First take a block $Y\le P\le2Y$, with $Y$ dyadic and large, and let $I$ be any interval of $H$ consecutive integer heights. Put $L=\log(2Y)$. We prove
$$
 \sum_{N\in I}\sup_{Y\le P\le2Y}|D_\beta(N,P)|^2
              \ll (H/Y)L^7+Y^{2\beta-1} L^5 .                     \tag{4}
$$

**Two orderings of the same rows.** Work in one cell $(a,c]$, shortening its upper endpoint to $\min(c,\beta)$ and ignoring empty cells. Put
$$
 \mathcal A=\{1<n\le 2Y:\Omega(n)=3,\ P^-(n)>Y^{.069}\}.
$$
Then $|\mathcal A|\ll Y/L$. For example, after fixing two prime factors $p,r$ the last one is bounded by $2Y/(pr)$, which must be at least $Y^{.069}$. The prime count is $O(Y/(prL))$ and each reciprocal prime sum on $(Y^{.069},2Y]$ is bounded. For $n\in\mathcal A$ let $s_n=\max(n,(P^-(n))^{1/b})$. The indicator of eligibility is exactly
$$
 \mathbf1_{n\le P}-\mathbf1_{s_n\le P}.
$$
Consequently it is a difference of prefixes in two fixed orders on $\mathcal A$. This handles a strict threshold even at equality. Tie-breaking is arbitrary since a whole tied group enters simultaneously. For a fixed dyad $Q<q\le 2Q$ the eligible primes are an interval in their natural order. A dyad meeting the query satisfies $Q>\sqrt Y/2$ and $Q\le(2Y)^\beta$.

For a fixed row block $A$ and a fixed prime block $B$ in this dyad put
$$
 F_{A,B}(N)=-\sum_{q\in B}\frac{\log q}{q}
        \sum_{h=1}^{q-1}e(hN/q) \sum_{n\in A}e(-hn/q),
 \qquad e(u)=\exp(2\pi i u).
$$
This is the corresponding numerator by orthogonality. The fractions with $0<h<q$ are separated on the circle by $1/(4Q^2)$. Apply the [additive large sieve, Theorem 1 and its dual](https://www.renyi.hu/~gharcos/large_sieve.pdf) on the height interval. It gives
$$
 \sum_{N\in I}|F_{A,B}(N)|^2
   \ll (H+Q^2)\frac{L^2}{Q^2}
          \sum_{q\in B}\sum_{h=1}^{q-1}\left|\sum_{n\in A}e(-hn/q)\right|^2 .
$$
Sum first over a disjoint family of prime blocks at the same scale. The large sieve in the index variable bounds the entire double sum by $O((2Y+Q^2)|A|)$, since the indices are supported in $[1,2Y]$ regardless of their sorting order. Now sum over a disjoint family of row blocks in either one of the two orders. Using $Q^2\gg Y$ gives
$$
 \sum_{A,B}\sum_{N\in I}|F_{A,B}(N)|^2\ll(H+Q^2)YL.              \tag{5}
$$

**Taking the maximum.** Pad the row and prime lists with empty entries to powers of two. A prefix is the disjoint union of at most one canonical dyadic block of each length. A difference of prefixes uses at most two blocks per length with signs. Thus, for fixed $Q$, the cell numerator for any $P$ is a signed sum of $O(L^2)$ block contributions. Cauchy costs $O(L^2)$ in the square. After this step enlarge the sum of squares to all canonical block pairs and both row orders, with bounded multiplicity for the prefix signs. This bound is independent of $P$ and remains valid for a different maximizing query at every $N$. At each of the $O(L^2)$ pairs of block lengths the families are disjoint as required in (5). Dividing by $Y^2$ gives a squared maximal norm at most
$$
                        O((H+Q^2)L^5/Y)
$$
for one dyad and one cell. Sum the norms by the triangle inequality. There are fifteen cells and $\sum_Q(\sqrt H+Q)\ll L\sqrt H+Y^\beta$ on dyadic scales. Squaring proves (4).

Finally the admissible blocks satisfy $\sqrt X/2\le Y\le(3X)^{3/5}$. Bound the square of the supremum by the sum of the block suprema squared and use (4) with $H\le 2X+1$. The first terms have geometric sum $O(X^{1/2}(\log X)^7)$. The second have geometric sum $O(X^{(3/5)(2\beta-1)}(\log X)^5)$, which absorbs the first for the indicated $\beta$. This proves (1). Applying it at $\beta=1$ and dividing by $X^{-2/5}(\log X)^8$ proves (2).


## 3. Spending part of the threshold

Set $\beta=.9734$. The omitted range is inside the final cell. By nonnegativity of its actual mass and the [reference calculation](chatgpt-2026-12-20-triple-endpoint.md),
$$
 D(N,P)-D_\beta(N,P)
 \le (1-\beta)H_3(1000/69)+o(1)
 \le .0266\cdot 2.638667+o(1)
 =.0701885422+o(1).
$$
The error is uniform in $N$ because only the reciprocal term remains. Thus at an exception in (3), some admissible $P$ has $D_\beta(N,P)>.00001$ for all sufficiently large $X$. Use (1) and $(3/5)(2\beta-1)=.56808$. The exponent in (3) applies to the count of possible exceptional **heights**, with no extra factor for searching over $P$.

## 4. What tends to zero and when the cardinality vanishes

Take $X=2^j$. One explicit probability space is $u$ uniform in $[1,2)$ with $N_j=2\lfloor uX/2\rfloor$. More generally $N_j$ may have any coupling across scales provided it is uniform on the even integers in $[X,2X)$ for each $j$. Each probability below is summable in $j$. Only the first Borel–Cantelli lemma is needed.

* For the single height $N_j$, (2) fails with probability $O(j^{-3})$. Thus almost surely the bound in (2) holds for every sufficiently large $j$. Deterministically the same conclusion with an absolute constant holds off a set of even heights of finite reciprocal sum, by summing the exceptional counts of (2) divided by $2^j$.
* Let $J_j(\theta)$ consist of the next $\lfloor X^\theta\rfloor$ even integers starting at $N_j$, including it. Each height in $[X,3X)$ belongs with probability at most $2X^{\theta-1}$ for large $j$. Let $Z_j$ count the heights of $J_j(.43)$ admitting any $P\in\mathcal P(N)$ with $D(N,P)\ge .0702$. By (3),
$$
              \mathbb E Z_j\ll X^{-.00192}(\log X)^5 .
$$
Therefore $Z_j=0$ almost surely for all large $j$. This is eventual vanishing of the actual count on the specified random windows.
* If $\theta\ge0,\ \gamma>0,\ \theta+2\gamma<2/5$, (1) gives
$$
 \Pr\left(\max_{N\in J_j(\theta)}\sup_{P\in\mathcal P(N)}
                   |D(N,P)|>X^{-\gamma}\right)
       \ll X^{\theta+2\gamma-2/5}(\log X)^5 .
$$
In particular on windows of $\lfloor X^{1/3}\rfloor$ even heights the full absolute deficit is at most $X^{-1/40}$ eventually almost surely. The exponent in the probability bound is then $-1/60$.

**Transfer to the combined comparison.** Retain the same profile. Write $D_{=2}$ for its exact two-factor deficit and $W_1$ for the prime witness mass. Assume the analytic inputs of [marked pairs, (2)](chatgpt-2026-12-20-marked-pairs.md), which give
$$
                 W_1+D_{=2}+D>.07023 .
$$
Subtracting (2) of this note yields, almost surely for all large $j$, simultaneously at every admissible size of $N_j$,
$$
         W_1+D_{=2}>.07023-X^{-1/5}(\log X)^4>.0702.
$$
The same final inequality holds eventually on $J_j(1/3)$ using $X^{-1/40}$. On the longer windows $J_j(.43)$ the one-sided threshold alone gives $W_1+D_{=2}>.00003$. These are conditional consequences of the previous comparison. Vanishing on a random window does not exclude an exceptional height chosen adversarially.

## 5. A limitation of the raw second moment

There is also a reason to avoid expecting a direct second-moment estimate divided by a fixed squared threshold to prove eventual emptiness for every interval. For any interval of $\lfloor P^{1.9}\rfloor$ consecutive integers and either $\beta=1$ or $\beta=.9734$,
$$
                \sum_{N\in I,\ N\ {\rm even}} |D_\beta(N,P)|^2
                  \gg P^{3/4}.                                      \tag{6}
$$
This does not imply the existence of even one exception above a fixed threshold.

To verify (6), use the exact Fourier expansion in §2 on $N=2m$. The nonzero frequencies are reduced fractions $2h/q\bmod1$ with distinct odd prime denominators across moduli, and are distinct also for a single modulus. Their coefficients have total absolute value $O(P)$, for instance by the row count $O(P/\log P)$ and the individual weight $(\log q)/(Pq)$. Choose $Q=P^{.85}$ and select $Q<q\le2Q$. They lie in one cell for all sufficiently large $P$. The common row count $T$ satisfies $T\asymp P/\log P$. Put $J=\lfloor Q/(10\log P)\rfloor$. Among the selected primes at most $2J+1$ divide some $T+j$ with $|j|\le J$, since these integers are positive and smaller than $Q^2$. By the prime number theorem $\gg Q/\log P$ primes remain.

For each remaining prime let $r=T\bmod q$. Both $r$ and $q-r$ exceed $J$. If $n_a$ are the row counts in the residue classes and $S$ is the exponential sum of the row indicator, then
$$
 \sum_{h=1}^{q-1}|S(h/q)|^2=q\sum_{a\bmod q}n_a^2-T^2
            \ge r(q-r)\gg Q^2/\log P .
$$
The inequality follows by distributing $T$ integers as evenly as possible. After multiplying by $(\log q/(Pq))^2$ and summing, the squared coefficient mass on the selected frequencies is $\gg Q/P^2$.

On the consecutive $m$ allowed by $I$ choose a translated convolution of 100 uniform probability measures on $\{0,\ldots,\lfloor P^{1.9}/400\rfloor-1\}$. This nonnegative window fits and has maximum $O(P^{-1.9})$. A difference of distinct frequencies involving a selected one has distance at least $1/(2QP)$ from the nearest integer. The geometric progression estimate makes the Fourier transform of the window at such a difference $O((QP/P^{1.9})^{100})$. The total off-diagonal error involving selected terms is therefore $O(P^{-3})$ by the absolute coefficient bound. Keep the unselected square as a nonnegative quantity. The weighted moment is $\gg Q/P^2$, which proves (6) after division by the maximum window weight.

The [checker](../../scripts/triple_maximal_20261220.py) tests prefix decompositions, eligibility with ties, rational size cutoffs, residue counts and numerical exponents. The asymptotic estimates are analytic arguments, not consequences of the finite tests.
