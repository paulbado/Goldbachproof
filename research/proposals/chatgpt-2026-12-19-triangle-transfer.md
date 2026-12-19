# One roughness cutoff on the critical interval

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 4f4cecac1c777b1546984be3714b102cb1546784 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed arithmetic implications for review. A prescribed exceptional height is still possible.
- **Checks** [Directed square integrals](../../scripts/triangle_transfer_20261219.py) with [the original kernel](../../scripts/original_kernel_20261219.py) and [composite references](../../scripts/composite_pair_cuts_20261219.py).
- **Inputs** [Composite pair cuts](chatgpt-2026-12-19-composite-pair-cuts.md) §§1–4 and the distribution estimates of [pair values](chatgpt-2026-12-19-pair-values.md), [grouped dual](chatgpt-2026-12-19-grouped-dual.md) and [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md). These are proposals in this repository. Neither the estimate of hybrid values nor an upper estimate with multiplier $2.27$ is used.

## 1. Comparison of four tests

Use $P^{5/3}\le N=P^K\le P^{1.68}$, $N$ even, $M=P/\log P$. Let $W$ be the number of odd primes $\ell\le P$ such that $N-\ell$ has a prime divisor above $P$, divided by $M$. Use the original weighted unordered prime pairs $\sqrt P<q<r<P$, $qr\le N$ and $u=\log_P q$, $v=\log_P r$. Write $L$ for $v\le K-1$ and $U$ for the rest, and $J_L,J_U$ for their reciprocal predictions, summing $c_K(u,v)/(qr)$. Write $J=J_L+J_U$.

For the parameters in a row of the table, define $B$ by summing
$$
  \frac{c_K(u,v)}M\#\{1<i\le P:qr\mid N-i,\quad P^-(i)>P^{1/x_s},
                                  \quad 2\le\Omega(i)\le k\}
$$
over all pairs, with $s=L,U$ their region. Here $P^-$ is the least prime factor, and $\Omega$ counts factors with multiplicity. Set $R=r_L J_L+r_U J_U$. All reference coefficients are rounded down.

**Proposition.** For all sufficiently large $P$, each row gives both
$$
       \boxed{\,W+R-B>e,\qquad W+pR-B>.00015.\,}                    \tag{1}
$$

| $x_L$ | $x_U$ | $k$ | $r_L$ | $r_U$ | $e$ | $p$ |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 28 | 6 | 26.968 | 14.472 | .0926 | .956 |
| 28 | 28 | 6 | 14.472 | 14.472 | .0984 | .947 |
| 25 | 25 | 5 | 12.329 | 12.329 | .0104 | .994 |
| 28 | 28 | all | 14.720 | 14.720 | .1302 | .931 |

The first row uses exactly the earlier $B_V,R_V$ and lowers the sufficient threshold from $.9613$ to $.956$. The other three use the same index set on every pair, with different quantities $B,R$. In the final row all composite indices with least factor above $P^{1/28}$ are eligible. The five-factor version now holds throughout this critical interval. A lower bound $B\ge p R-o(1)$ for **one** row at a candidate counterexample would exclude that height. The [pointwise lower estimates](chatgpt-2026-12-19-composite-lower.md) and the [local exceptional-set argument](chatgpt-2026-12-19-local-composite-heights.md) address different parts of this requirement.

## 2. Switch the estimate according to conductor

On the lower triangle one can take every fixed level strictly below
$$
 d(u,v)=\max\{.076,\ .16-u/8,\ \min(.16,\,2-2u-v)\}.                \tag{2}
$$
The first two entries come from §§1–4 of pair values since $1-11K/20\ge.076$ and $1-K/2\ge.16$. To use the last entry one must check the primitive conductor separately from the full sieve modulus. In the character reduction write the modulus as $he$, with primitive conductor $h$ of exponent $s$ and complementary factor $e$. For $s\le.06$ apply the proof of pair values on this block. Its estimates depend on the conductor scale, with $(n,eN)=1$ in the coefficients. The divisor bound for $eN$ is uniform, the prime labels exceed the full modulus, and the $1/e$ sum costs a logarithm. Thus the small-conductor argument remains valid when the full level exceeds $.076$.

For $s\ge.06$ use §2 of grouped dual. The four exponents in the squared bound are
$$
        2s+K-2,\quad s+2u+v-2,\quad v-1,\quad 2u+2v-1-K-s .
$$
The last is at most $3K-5-s\le.04-.06$. The first two are strictly negative with the chosen slack below $\min(.16,2-2u-v)$, and $v\le.68$. The free cofactor length has exponent at least $2-K\ge.32$. This proves the last entry whenever needed. On $U$ use the same marked estimate as in composite pair cuts with level $.16$. In particular the full level $.16$ works also on the portion $2u+v\le1.84$ of $L$.

## 3. Upper comparison

For the upper calculation keep only $d_*=\max(.076,\min(.16,2-2u-v))$ from (2). Write $C(y)=2\sum_{j\ {\rm odd}}R_j(y)$ as in composite pair cuts. Set
$$
 U_x(d)=C(xd)/d,\quad \beta=U_{x_U}(.16)-p r_U,\quad
 E(u,v)=(U_{x_L}(d_*)-p r_L-\beta)_+ .
$$
Here $p$ denotes either the last column or one. Let $T$ count the original weighted pairs over odd prime indices. The same upper linear sieve as in (4) of composite pair cuts gives
$$
 T/M+B-pR\le \beta J_c(K)+
        \int_{1/2<u<v<K-1} E(u,v)c_K(u,v)\,\frac{du\,dv}{uv}+o(1).
                                                                    \tag{3}
$$
Indeed on $L$ use the infimum of the level on each fixed box approached from below, then refine the mesh. The function $C(s)/s$ is nonincreasing. The passage to an integral uses Mertens and bounded, piecewise continuous integrands. The transition strips and the extra prime on $U$ are treated as in that proof. For the all-multiplicity row the full rough mass is $(C(28)+E_{\rm sieve}(28))/2$ by the delay equations, which gives the stated reference after subtracting the prime mass one.

The integral in (3) is largest at $K=1.68$. Put $z=K-1.5$ and write $u=.5+zh$, $v=.5+zk$, $0<h<k<1$ here using $k$ as an integration coordinate. The density $z^2/(uv)$ increases with $z$. The level $d_*$ can only decrease, and both single weights vanish. If $h+k\le1$ the pair weight stays at the floor. Otherwise it is nondecreasing since $K-u-v=.5+z(1-h-k)$. This proves the assertion.

By [the original kernel estimate](chatgpt-2026-12-19-original-kernel.md) we have $W+T/M\ge1-S(K)-o(1)$. For every row and either value of $p$, $0<\beta\le2.31$, so $S(K)+\beta J_c(K)\le.70779636+\beta\cdot.1281034$. Consequently
$$
              W+pR-B\ge1-.70779636-\beta\cdot.1281034
                           -\text{integral at }1.68-o(1).
$$
For $p=1$ the four lower enclosures before $o(1)$ exceed $.09269,.09849,.01043,.13026$. For the last column they exceed $.00157,.00024,.00095,.000156$, respectively. This proves (1) with fixed slack.

## 4. Directed calculation

Use the rough-count trapezoids of [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md) §4. For the constant $\beta$ use the exact rational upper enclosure of the multiplier on $U$ throughout, including the subtraction in $E$. This increases the total cost, since pointwise the combined coefficient on $L$ is a maximum with $\beta$. Take the full square of width $.18$ and divide by two, replacing $2u+v$ by twice the smaller coordinate plus the larger. The checker uses $1200$ cells on each axis, evaluates the weight and the excess at the upper corner, and $1/(uv)$ at the lower corner. It rounds the argument of $C$ up to the next grid point, using the exact denominator of the multiplier. All integer products are bounded before summation. The checker certifies the numerical implications, leaving the analytic inputs for independent review.
