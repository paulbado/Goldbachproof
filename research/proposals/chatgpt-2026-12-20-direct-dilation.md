# Direct bounds for each dilation and a separate count of prime witnesses

**Wall II · 20 December 2026 · argument and computation for independent review**

[Definition](chatgpt-2026-12-20-b-dilated.md) · [Individual summands](chatgpt-2026-12-20-ds-heights.md) · [First-rank exclusions](chatgpt-2026-12-20-cofactor-exclusion.md) · [Rational bounds](../../scripts/check_direct_dilation.py) · [Complete count](../../scripts/witness_ntt.cpp) · [Independent check](../../scripts/check_witness_direct.cpp)

## 1. Direct bound for the signed summand, with no averaging

For every even integer $N$ with $P^{5/3}\le N\le P^2$ set $K=\log_P N$. Use the actual first crossings and the three exclusions in the definition of $D_{s,N}$. The following bounds apply to **every admissible step** and every crossing, including those selected by either arithmetic certificate.
$$
 \begin{aligned}
 7\le P\le 3\cdot10^{18}&\quad\Longrightarrow\quad D_{s,N}<.391,\\
 7\le P\le 5\cdot10^{18}&\quad\Longrightarrow\quad
       D_{s,N}/(K-1)^2<.926 .
 \end{aligned}                                                     \tag{1}
$$
These are bounds on individual summands. They do not give a constant upper bound on their sum. In this range the smoothing scale is small and the zero-shift coefficient is small too. Hence (1) cannot be used with the asymptotic comparison to infer a finite positive lower bound for the witness mass. Section 3 proves a direct lower bound for the latter on a separate finite interval.

Let $L=\log P$, $t=t(N)>\sqrt P$, $A=P/t$, $H=A^2/L^{12}$, and $I$ be the set of odd primes through $P$, of size $m$. For the list $R'_N$ frozen at $N$ put
$$
 x_q(y)=\frac{\log q}{P}\left(\#\{\ell\in I:q\mid y-\ell\}-m/q\right),
 \qquad X(y)=\sum_{q\in R'_N}x_q(y).
$$
All moduli in the list are prime to $N$. As $H<P/L^{12}$, one has $H<.124$ throughout (1), with numerical details below. In particular $A/L^8=\sqrt H/L^2<1$. The first cut retains all ordered pairs of distinct moduli, since their summed frequency has reduced denominator $qr$, the step is coprime to $qr$ and $1/H>1/2$. For both signs the second cut also retains them, since the scaled distances are positive integers and $H<1$. The third cut has no integer $d$ to check.

For $e(u)=\exp(2\pi\mathrm i u)$, direct integration gives the absolutely convergent Fourier series
$$
 H(1-H\|u\|)=H-H^2/4+
   \frac{H^2}{\pi^2}\sum_{\substack{k\in\mathbb Z\\ k\ {\rm odd}}}
                      \frac{e(ku)}{k^2}.
$$
The coefficient of the constant is $H-H^2/4$. Applying the series to the defining sum, the coefficient at shift $k$ multiplies exactly
$$
 X(N+ks)^2-\sum_{q\in R'_N}x_q(N+ks)^2.
$$
Indeed the finite nonzero-frequency expansion of each real $x_q$ is precisely the column of the definition. All Fourier coefficients of the multiplier are nonnegative, so dropping the equal-column subtractions gives an upper bound.

## 2. Bounding all shifts

Use $C=1.26$ when $L\le40$ and $C=1.04$ when $L>40$. The explicit inequalities (3.6) and (3.2) of [Rosser and Schoenfeld, 1962, p. 69](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=6) give $\pi(P)\le CP/L$ and hence $\sum_{q\le P}\log q\le CP$. The unsigned reference part of $X$ is at most
$$
 \frac mP\sum_{q\le P}\frac{\log q}{q}\le C(1+C/L).
$$
Indeed use $P/q\le\lfloor P/q\rfloor+1$ and $\log(\lfloor P\rfloor!)\le PL$. At the center the incidence part is bounded by $m\log N/P\le CK$, by factoring each nonzero $N-\ell$. Since $L\ge\log 7>1.94$, $1+C/L<5/3$. Consequently $|X(N)|\le CK$.

For $k\ne0$, factor the nonzero $N+ks-\ell$ in absolute value. Each has size at most $P^2(1+|k|)$. A possible zero arises at just one $\ell$ and costs at most $C$ from the sum of prime logarithms. Thus
$$
 |X(N+ks)|\le C\left(3+\frac{\log(2|k|)}{L}\right).
$$
The two-sided odd weights $1/(\pi^2 k^2)$ have mass $1/4$, and their second moment of $\log(2|k|)$ is below $10/9$. For the latter, $\sum_{k\ge1}(\log(2k)/k)^2<5$ by isolating 1 and 2 and integrating from 2 to infinity. Minkowski now yields the direct estimate
$$
 D_{s,N}\le C^2\left(HK^2+H^2(3/2+1.06/L)^2\right).
$$
Use $K\le2$ in the unscaled bound. For the normalized one use $K/(K-1)\le5/2$ and $1/(K-1)\le3/2$. The function $e^L/L^{12}$ decreases up to 12 and increases thereafter. The rational checker verifies the following upward roundings, including endpoint comparisons via Taylor series.

| Range | Upper bound on $H$ | Unscaled | Normalized |
|---|---:|---:|---:|
| $7\le P\le e^{40}$ | .015 | .097 | .153 |
| $e^{40}<P\le 3\cdot10^{18}$ | .086 | .391 | .624 |
| $e^{40}<P\le 5\cdot10^{18}$ | .124 | .576 | .926 |

The uniform limit $H\to\infty$ in the earlier asymptotic argument follows from $t\le P^{.996}$. It is precisely why this small-$H$ calculation cannot prove the asymptotic maximum estimate.

## 3. A direct lower bound independent of dilation

For **every even integer** in the closed interval
$$
 4\,000\,000\,044\,000\,000\,122\le N\le4\,000\,000\,044\,067\,108\,984
$$
there are at least **1,786,578 distinct odd primes** $\ell\le201326595$ such that
$$
 N-\ell=bq,\qquad 1\le b\le307,\quad q\ \text{prime}.
$$
This interval begins at the next even integer after the [earlier computation](chatgpt-2026-12-20-prescribed-rank.md). The present check is self-contained. There are $2^{25}=33554432$ heights. The minimum is attained at $4\,000\,000\,044\,033\,857\,026$. The sum of the counts is 64,771,895,219,594.

For every real $\sqrt N\le P\le N^{3/5}$ all these indices are less than $P$, and
$$
 q\ge\frac{N-201326595}{307}>e^{37}>145\cdot10^9>N^{3/5}.
$$
Since two such prime factors could not fit into one complement, the witness mass from the original prime rows obeys
$$
 \boxed{\qquad W_1(N,P)\ge
       \frac{1\,786\,578\cdot37}{145\cdot10^9}>.0004558854.\qquad}
$$
This exceeds both .00023 and .0004 without any error term. The same set of witnesses works for all allowed $P$ at a given height. These are large prime divisors. A row with $b>1$ need not give a Goldbach representation.

## 4. Verification of the count

Let $n=2^{27}$, $w=n-2^{25}$, $F$ be the first height and $c=2w+3=201326595$. Form two zero-one arrays of length $n$. The first marks $u=(\ell-3)/2$ for odd primes $\ell\le c$. The second marks $v$ if $F-c+2v=bq$ as in §3. For odd $b\le307$ sieve the interval of possible odd quotients $q$. All of them exceed $2000000011$, and the greatest possible quotient is below $2000000012^2$. Thus a sieve by primes through $2000000011$ is exact. Distinct representations of one marked value are impossible since both possible large prime factors would exceed its square root. The array totals are 11,148,379 and 23,238,927 respectively.

In their cyclic convolution the coefficient at $w+i$ is the desired count at $F+2i$. Indeed $u+v=w+i$ is equivalent to $\ell+bq=F+2i$ and $u+v\le w+n-1<w+i+n$, so there is no wraparound for any output used. The computation uses an exact number-theoretic transform modulo $2013265921$. The program checks primality by trial division and verifies the order of the transform root by powering. All coefficients are below the modulus since even the total number of prime indices is smaller. Modular products fit in 64 bits and sums of two residues fit in unsigned 32 bits. The full cyclic sum is checked against the product of the input counts. Both runs, with eight threads and six threads respectively and different compiler options, agree.

The separate verifier sieves the prime indices and strikes out each $\ell$ for which $N-\ell$ has a prime factor in $(307,2000000011]$. Divide out the prime factors through 307, rejecting the row if their product exceeds 307. Otherwise the remaining factor is above 2000000011 and has no prime divisor through that bound, so is prime. Conversely every desired row passes. All seven independent counts agree, including the minimizing height and both endpoints. These spot checks supplement the exhaustive transform.

Run at the repository root with assertions enabled.

```sh
python3 scripts/check_direct_dilation.py
g++ -std=c++17 -O3 -fopenmp -Wall -Wextra scripts/witness_ntt.cpp -o /tmp/ntt
OMP_NUM_THREADS=6 /tmp/ntt
g++ -std=c++17 -O3 -fopenmp -Wall -Wextra scripts/check_witness_direct.cpp -o /tmp/direct
OMP_NUM_THREADS=6 /tmp/direct
```
