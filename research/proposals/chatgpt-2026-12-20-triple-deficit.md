# Exact three-factor deficit at integer heights

**Wall II · 20 December 2026 · analytic estimate and finite certificate for review**

[Finite checker](../../scripts/triple_window_20261220.cpp) · [Reference and its lower-order terms](chatgpt-2026-12-20-triple-endpoint.md) · [Divisor projections](chatgpt-2026-12-20-triple-model.md) · [Global subtraction](chatgpt-2026-12-20-triple-subtraction.md)

## 1. Quantity and scope

Throughout, $D_{=3}$ counts **exactly** three prime factors, with multiplicity. Set $L=\log P,\ M=P/L,\ t_q=\log_P q$. Use the original [fifteen cutoffs](chatgpt-2026-12-20-marked-pairs.md) for $\sqrt P<q\le P$. On the intervals $((15+i)/30,(16+i)/30]$ in order, $1000b$ is
$$
 (125,117,112,108,105,105,100,95,91,86,82,79,75,72,69).
$$
With $T_b(n)=\mathbf1_{1<n\le P,\ \Omega(n)=3,\ P^-(n)>P^b}$ put
$$
 D_{=3}(N,P)=\frac1P\sum_{\sqrt P<q\le P}\log q
       \sum_{n\le P}T_{b(t_q)}(n)\left(\frac1q-\mathbf1_{q\mid N-n}\right).
$$
Here $q$ is prime. Write $D_{=3}=R(P)-X(N,P)$. The limit of $R(P)$ is $.9440501394851939\ldots$. A pointwise upper bound at $.07023$ would require a lower bound on $X$ of at least $.8738201394851939\ldots-o(1)$. The value $.07023$ is a benchmark borrowed from a combined test. Its use here does not assert sufficiency for the combined test.

## 2. An unconditional distribution bound

Let $I$ be any interval of at most $P^{1.9}$ consecutive integer heights. For all sufficiently large $P$ one has
$$
 \boxed{\#\{N\in I:D_{=3}(N,P)\ge .070\}
    \ll P^{.947}\frac{(\log\log P)^2}{\log P}.}                       \tag{1}
$$
The constant is independent of the location of $I$. For an interval of length $H$ without this restriction multiply the right side by $1+2H/P^{1.9}$ by subdivision. In particular throughout $P^{5/3}\le N\le P^2$ the exceptional count is $O(P^{1.047}(\log\log P)^2/L)$. This argument requires neither GRH nor the proposed signed levels. It allows an exception at a specified height.

### Local density of fractions

Let $X$ be either $\lceil P\rceil$ or $\lfloor P^{1.9}\rfloor$ and $P^{.96}\le Q\le P$. There are at most
$$
    O\left(\frac{Q^2}{X}\frac{\log\log P}{L}\right)                \tag{2}
$$
fractions $h/q$ with prime $Q<q\le2Q$, $1\le h<q$ in any arc of radius $1/X$. Approximate its centre by $a/v+\beta$ with $(a,v)=1,\ 1\le v\le\sqrt X,\ |\beta|\le 2/(v\sqrt X)$ using Dirichlet approximation. Work with representatives on the real line, allowing an integral translate of the fraction at the circle boundary. Let $U=\max(1,X|\beta|)$. Then
$$
 0<|k|=|hv-aq|\le 4vQU/X,\qquad k\equiv-aq\bmod v.
$$
The nonzero condition holds since $q>v$. For each $k$ the allowed $q$ are in a reduced progression modulo $v$ and an interval of length $O(Q/U)$ by $|k-vq\beta|\le 2vQ/X$. For $U=1$ use the original interval. The length parameter $Q/U$ divided by $v$ is at least $Q/(2\sqrt X)\gg P^{.01}$. The Brun–Titchmarsh inequality therefore gives $O(Q/(U\varphi(v)L))$ possibilities, each determining $h$. Summing over the nonzero integers $k$ and using $v/\varphi(v)\ll\log\log P$ gives (2). The case $v=1$ is included.

Consequently the operator $(a_n)\mapsto(\sum_n a_n e(hn/q))_{q,h}$ on any interval of length at most $X$ has squared norm $\ll Q^2(\log\log P)/L$, also for any subset of these frequencies. Indeed partition the circle into $X$ intervals of length $1/X$. Taking the points in each interval in order, separate equal ordinal ranks in nonadjacent intervals using at most three colors around the circle. This gives $O(1)$ times the bound (2) in separated families, each with squared norm $O(X)$ by the additive large sieve. The adjoint has the same norm. The two classical inputs here can be taken from [Montgomery and Vaughan, The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf).

### Proof of (1)

Discard $P^{.9735}<q\le P$ by nonnegativity of actual incidences. The cost in the **upper** bound is no more than
$$
 .0265 H_3(1000/69)+o(1)<.06993
$$
by the last cell of the reference calculation and Mertens. Indeed $H_3(1000/69)<2.638667$. The remaining sum must therefore be greater than $.00007$ at any exceptional height.

In one dyadic block $Q<q\le2Q$ restricted to one profile cell, put $S(\alpha)=\sum_n T_b(n)e(n\alpha)$, where $e(x)=\exp(2\pi i x)$. Orthogonality gives the exact contribution
$$
 -\frac1M\sum_{q}\frac{t_q}{q}\sum_{h=1}^{q-1}
           S(-h/q)e(hN/q).                                        \tag{3}
$$
All fractions are distinct. For $Q\ge P^{.96}$ apply the preceding operator bound twice, once on the indices and once on the heights. The diagonal weights have norm at most $1/Q$ and $\|T_b\|_2^2\ll M$. Thus the $\ell^2(I)$ norm in (3) is
$$
             \ll \frac{Q\log\log P}{L\sqrt M}.
$$
Summing the norms geometrically up to $P^{.9735}$ and squaring gives $O(P^{.947}(\log\log P)^2/L)$. Split the last partial dyad at the cutoff where necessary.

For smaller blocks the usual spacing $1/(4Q^2)$ gives squared norm for (3) at most
$$
 O\left(\frac{(P+Q^2)(P^{1.9}+Q^2)}{M Q^2}\right)\ll P^{.92}L
$$
since $Q\gg\sqrt P$. For instance one may start dyadic blocks at $\sqrt P$ and split at the finitely many profile boundaries. The squared sum of the smaller norms is $O(P^{.92}L^3)$, absorbed into the preceding bound. Chebyshev's inequality gives (1).


## 3. A pointwise result on a finite rectangle

For every **real** $23055\le P\le26169$ and every even $18000000\le N\le690000000$ the [integer checker](../../scripts/triple_window_20261220.cpp) gives
$$
           D_{=3}(N,P)<.0674937009381556 .
$$
There is a unique maximizer, $P=23563,\ N=246032820$. Here $P$ is prime and $P^{5/3}\le N\le P^2$. The [independent direct evaluation](../../scripts/triple_endpoint_20261220.py) at this pair gives 1558 incidences and
$$
      .0674937009381555<D_{=3}(246032820,23563)<.0674937009381556.
$$
The rectangle contains every even height in the target band at these sizes. Its endpoints were chosen to keep exactly two distinct least-prime restrictions throughout. This is a finite calculation without a GRH assumption.

### Grouping and rounding

On this interval $2<P^{.069}\le P^{.108}<3<P^{.112}\le P^{.125}<5$. Hence the rows contain exactly three factors, are odd, and must also be coprime to 3 when $q^5\le P^3$. Call the latter the stricter group. Prime powers in the index are allowed. The recurrence $\Omega(j)=1+\Omega(j/P^-(j))$ counts with multiplicity.

The computation encloses every logarithm with integer arithmetic. Reduce $q=2^h v$ with $1\le v<2$. Sum the terms of $2\sum_{j\ge0}x^{2j+1}/(2j+1)$ through degree 31 at $x=(v-1)/(v+1)$ and at $1/3$, the latter multiplied by $h$. Each power is rounded down at scale $2^{50}$. Its error in integer units is at most $1+1/9+\cdots=9/8$, and division costs less than one further unit before the factor 2. The omitted tail costs less than one unit at this scale. Each of the two series loses fewer than 100 units. As $h\le14$, the combined lower sum differs by less than 1500 units. At the coarse scale $S=8192$ rounding down gives weights $z_q$ with $z_q\le S\log q<z_q+2$. At the final scale $2^{40}$ replace 2 in this bound by 3. For the reciprocal mass additionally round outwards at scale $10^9$ after the division by $q$.

### Covering all heights and parameters

For each subinterval $[A,B]$ the first upper bound for the reciprocal numerator uses $n\le B,\ \sqrt A<q\le B$, with the stricter group only for $q^5\le A^3$. A lower bound for the actual numerator uses $n\le A,\ \sqrt B<q\le A$ with the stricter restriction whenever $q^5\le B^3$. After subtraction use divisor $A$ if the upper numerator is positive and $B$ otherwise.

To evaluate the latter counts, write $N=2m,\ n=2i+1,\ N-n=2j+1$. Thus $i+j=m-1$. For each group take the convolution of its triple indicator at $i$ and the sum of $z_q$ over its primes dividing $2j+1$. A block of $2^{16}$ consecutive values of $j$ supplies $2^{16}-\lfloor A/2\rfloor$ consecutive heights. Only output positions $\lfloor A/2\rfloor$ and higher are read, where the cyclic convolution agrees with the required ordinary sum because $0\le i\le\lfloor A/2\rfloor$. The two endpoint values of every block are also checked directly by divisibility.

The transforms work modulo the prime $998244353$. Trial division and $3^{(998244353-1)/2}\equiv-1$ certify the roots of the required power-of-two orders. The sum of logs from any one complement is at most $\log(690000000)<21$. Multiplying $21S$ by the number of odd triples up to $A$ gives less than the modulus, checked in each interval, so the residues determine the nonnegative integer outputs. Integer products used in the final directed divisions have signed 128-bit intermediates.

Any bound reaching $.063$ triggers a second pass with $p=\lfloor P\rfloor$ and both upper endpoints for the indices and the moduli reduced to $p$. The lower and upper cutoffs in the groups continue to use the safe block endpoints. New incidences enter at $p=\max(n,q)$. A third pass at any remaining candidate recomputes the entire sum by the progressions $n\equiv N\bmod q$. The active range of $p$ is $\max(n,q)\le p\le q^2-1$. In the reciprocal upper bound an index divisible by 3 is allowed only when $q^5>p^3$. For the actual lower bound a multiple of 3 is kept only when $q^5>(p+1)^3$. These choices cover the full real interval $[p,p+1)$ including a possible internal change of group. For this upper bound division by $p$ is used only to bound a positive deficit, taking zero as an upper bound whenever the numerator is nonpositive.

| Range of $P$ | Heights in second pass | Heights in direct pass | Final upper bound rounded up |
|---|---:|---:|---:|
| 23055–23500 | 2843 | 19 | .066970 |
| 23500–24000 | 10752 | 11 | .067494 |
| 24000–24500 | 6884 | 4 | .065583 |
| 24500–25000 | 4938 | 30 | .063885 |
| 25000–25500 | 2430 | 3 | .064874 |
| 25500–26000 | 3703 | 1 | .066332 |
| 26000–26169 | 6 | 1 | .064726 |

All seven passes cover the same 336000001 even heights. Outside $N=246032820,\ \lfloor P\rfloor=23563$ the highest directed cap in the direct pass is $.06749083667$, below the lower bound at the indicated maximizer. On that one bin the group test stays constant, as checked prime by prime, and the numerator is positive and constant. The deficit decreases strictly with $P$ there. This proves uniqueness. The independent evaluation enumerates nondecreasing prime triples and uses the original fifteen cells by integer power comparisons.

To reproduce the finite part from the repository root, run

~~~sh
g++ -O3 -std=c++17 -fopenmp scripts/triple_window_20261220.cpp -o /tmp/triple_window
OMP_NUM_THREADS=6 /tmp/triple_window
python3 scripts/triple_endpoint_20261220.py
~~~

The finite verification and (1) address different quantifiers. Neither proves a bound below $.07023$ for **every** prescribed height as $P$ tends to infinity. The [real model](chatgpt-2026-12-20-triple-model.md) illustrates why control of small index divisors alone is insufficient. Its coefficients are not the integer divisibility indicators in (3).
