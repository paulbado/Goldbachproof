# Excluding restricted support up to height $4\cdot10^{18}$ in the residual band

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, finite part of the residual band
- **Status** Computational implication for review
- **Assumptions** The published record bound for minimal Goldbach partitions from T. Oliveira e Silva, S. Herzog and S. Pardi, [Math. Comp. 83 (2014), 2033–2060](https://doi.org/10.1090/S0025-5718-2013-02787-1), section 2.1, Table 4. See also the [author's record list](https://sweet.ua.pt/tos/goldbach.html).
- **Dependencies** [Integer checker](../../scripts/finite_residual_20261219.cpp) for the lower range. No dispersion or pair estimate.

## Statement

Let $N\le4\cdot10^{18}$ be even and $P\ge7$ real with
$$
 P^{5/3}\le N<P^2.
$$
There is an odd prime $\ell\le P$ for which $N-\ell$ has a prime divisor **strictly larger** than $P$. In particular, the whole specified residual band is clear for $7\le P\le2\cdot10^9$. This applies already to restricted support, without first failure, PRC or deficiency hypotheses.

## Proof

Write $p(N)$ for the least odd prime $\ell$ such that $N-\ell$ is prime. The relevant fact in the published computation is the bound $p(N)\le9781$ for every even $6\le N\le4\cdot10^{18}$. Existence alone would give no upper bound of this size.

If $p(N)\le\sqrt N$, then $p(N)<P$ and
$$
 N-p(N)\ge N-\sqrt N>N^{3/5}\ge P.
$$
The strict inequality follows from $N^{-1/2}+N^{-2/5}<1$ for $N\ge6$ (at 6 the two terms are below $1/2$). This settles all $N\ge9781^2$ in the stated range.

The checker computes $p(N)$ afresh by the sieve of Eratosthenes for every even $6\le N\le9781^2=95\,667\,961$. For the 73 heights with $p(N)>\sqrt N$, put $h=\lfloor P\rfloor$. The interval $[h,h+1)$ meets $(\sqrt N,N^{3/5}]$ exactly when
$$
 (h+1)^2>N,\qquad h^5\le N^3 .
$$
Indeed $\sqrt N<N^{3/5}$, and these are the two cross inequalities. For each such integer $h\ge7$, it suffices to find an odd prime $\ell\le h$ with a prime divisor of $N-\ell$ exceeding $h$. Such a divisor is at least $h+1>P$. The checker tests primality using its sieve and computes largest prime factors by exact trial division when necessary. It uses 128-bit products for the two power comparisons. The loop stops at the first $h$ with $h^5>N^3$, well before $2^{17}$, so there is no overflow.

## Reproduction and quantitative result

~~~sh
g++ -std=c++17 -Wall -Wextra -O3 scripts/finite_residual_20261219.cpp -o /tmp/finite
/tmp/finite
~~~

~~~text
even heights 47833978, largest minimum 1093, first seen at 60119912
above sqrt 73, last at 63274
extra floors 6996, without prime complement 1026, without witness 0
~~~

The middle count in the last line matters. For 1026 of these pairs $(N,h)$, the witness uses a **composite** complement. A test looking only for prime complements would have left these cases unresolved. The checker exits with a nonzero status if it fails to find a partition in its initial search or a required witness.

The cutoff $P\ge7$ avoids genuine exceptions to the strict inequality with smaller real thresholds. For instance, $N=30$ and $P=6$ have complements $27,25$ at odd prime indices.

## Limits and next action

Only the range below $9781^2$ is recomputed here. Above that cutoff the claim depends on the published computation, which has not been repeated or formalized here. The argument does not prove the proposed upper bound on weighted pair incidences. For $N>4\cdot10^{18}$ the obstruction remains even if the hypothesis is strengthened to first failure. A single witness at each such height and threshold would suffice.
