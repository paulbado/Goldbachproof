# A common witness for the residual band and a guide to the remaining case

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, only the band $P^{5/3}\le N\le P^{2-\epsilon}$
- **Status** Proposals for review. Pointwise exclusion at unbounded heights remains open.
- **Assumptions** Prime number theorem and the dual additive large sieve in the form below, H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134. The second estimate additionally uses the analytic inputs of [the pair mean square](chatgpt-2026-12-19-pair-mean.md).
- **Dependencies** The first estimate is independent of the project's dispersion results. The final checklist links the separate arguments.

## One set of rows works for every threshold at a given height

For $X\le N\le2X$, take odd primes $\ell\le\sqrt X$ and primes $q>(2X)^{3/5}$ dividing $N-\ell$. Every such row works for **all** real $P$ with $P^{5/3}\le N\le P^2$, since
$$
 \ell\le\sqrt X\le\sqrt N\le P\le N^{3/5}\le (2X)^{3/5}<q.
$$
A row can contain at most one such prime, since $q^2>2X$ and the same strict inequality holds for the product of any two such primes.

Write $Q=(2X)^{3/5}$. For sufficiently large $X$ the following two assertions hold.

| Common witnesses per height | Prime divisor range | Number of exceptional heights in $[X,2X]$ |
|---|---|---|
| $\ge 2\sqrt X/\log^2 X$ | $(Q,2Q]$ | $O(X^{7/10}\log^2 X)$ |
| $\ge \sqrt X/\log X$ | $(Q,X^{99/100}]$ | $O(X^{1-c})$ for some absolute $c>0$ |

These estimates optimize different quantities. The first needs only a short dyadic interval of prime divisors. The second supplies at least half the asymptotic number of prime indices up to $\sqrt X$. The estimates address the stronger common-witness condition. A bad rank would have no common witness. Failure to find a common witness alone would not imply any bad rank.

### Proof of the first estimate

Let $I$ be the indicated set of odd prime indices, $m=|I|$, $e(x)=\exp(2\pi i x)$, $A(\alpha)=\sum_{\ell\in I}e(-\ell\alpha)$. Let $R_1(N)$ be the count for $Q<q\le2Q$. Then
$$
 R_1(N)-\mu=\sum_{Q<q\le2Q\ {\rm prime}}\ \sum_{a=1}^{q-1}
 \frac{A(a/q)}q e(aN/q),\quad
 \mu=m\sum_{Q<q\le2Q\ {\rm prime}}\frac1q
 \sim\frac{10\log2}{3}\frac{\sqrt X}{\log^2 X}.
$$
The asymptotic follows by partial summation of the prime number theorem on this dyadic interval. Since $q>\sqrt X$, the indices are distinct modulo $q$ and $\sum_{a=0}^{q-1}|A(a/q)|^2=qm$. The nonzero frequencies appearing above are distinct and spaced by at least $(2Q)^{-2}$ modulo one. The dual large sieve gives
$$
 \sum_{X\le N\le2X}|R_1(N)-\mu|^2
 \ll (X+4Q^2)\sum_{q,a\ne0}|A(a/q)/q|^2
 \le (X+4Q^2)\mu
$$
up to an absolute factor. Since $10\log2/3>2$, the number below the first threshold is $O(Q^2/\mu)=O(X^{7/10}\log^2 X)$.

### Proof of the second estimate

Use (3) in [the pair note](chatgpt-2026-12-19-pair-mean.md) with scale $P_0=Z=\sqrt X$, $\eta=1/50$, and now take $a_s=1$ for **primes** $Q<s\le X^{99/100}$, zero otherwise. Here are the details justifying that change of support.

- The support is in $(P_0,X/P_0^\eta]$, each $s$ is coprime to every positive $d\le P_0^\delta$, and $\sum_s|a_s|/s=O(1)$.
- On $m\le 3X$ there is at most one supported divisor for all sufficiently large $X$. This gives the same boundedness of $f$ used on the minor arcs.
- The proof on the major arcs only groups $s$ by scale and residue class. The same Mellin integral, estimate on the free cofactor, and second moment of the polynomial in $s$ apply verbatim. In particular $S\ge P_0$ still holds. No use of a factorization $s=qr$ remains.

Consequently (3) applies. Removing $\ell=2$ changes the count by at most one. By Mertens and the prime number theorem the central value is
$$
 \left(\log\frac{99/100}{3/5}+o(1)\right)\frac{\sqrt X}{\log\sqrt X}
 =\left(\log(33/20)+o(1)\right)\frac{2\sqrt X}{\log X}.
$$
We have $\log(33/20)>1/2$ since $e<2.72<(33/20)^2$. The fixed positive margin and Chebyshev's inequality in (3) give $O(XP_0^{-\delta+o(1)})$ exceptions, so $c=\delta/3$ works. The exponent is very small and there is no explicit threshold for this asymptotic estimate.

## What can be excluded without averaging

- [Finite band](chatgpt-2026-12-19-finite-band.md) and [checker](../../scripts/finite_residual_20261219.cpp). For $P\ge7$, the finite part $N\le4\cdot10^{18}$ is covered by the published minimum-summand computation and a separate small-height check.
- [Cofactor cutoff and pair mean square](chatgpt-2026-12-19-pair-mean.md). The pointwise cost of $qr>N/P^{1/16384}$ is at most $(1/1024+o(1))P/\log P$. The original target for $T$ holds simultaneously at every admissible threshold outside a power-saving exceptional set.
- [Rank jump](chatgpt-2026-12-19-rank-jump.md). At first failure, if $N=bp+j$ with $p$ the previous prime and $j>3$ its prime row, then $(b+2)(p-\operatorname{prev}(j))\ge p+3$. The note also gives a unit group restriction without first failure.
- [Hybrid pair estimates](chatgpt-2026-12-19-hybrid-pairs.md) and [continuous obstruction](chatgpt-2026-12-19-smooth-model.md). Direct bounds on fixed rectangles are available with larger constants. At $K=5/3$ the first region gives multiplier $12$. All the stated small-factor moments and a pair upper multiplier as small as $5$ still allow a smooth partition model. That model omits the actual arithmetic window.

## Remaining case

A sufficient pointwise goal is to show that every sufficiently large even height has at least one common witness. Alternatively, one can allow different witnesses at different thresholds. For the latter route the [original certificate](chatgpt-2026-12-19-original-kernel.md) only needs the interior inequality (4) of the pair note on restricted-support families, with the stated single-factor inputs. No averaging argument above forces this at an individual exceptional height. The [earlier research index](chatgpt-2026-12-19-index.md) concerns other ranges and the separate weight optimizations.
