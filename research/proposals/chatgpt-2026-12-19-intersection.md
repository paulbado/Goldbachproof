# A dichotomy for common prime divisors of deficient rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Alternative necessary condition for review. No upper bound on the pairs is assumed.
- **Assumptions** Prime number theorem, Mertens, Bombieri–Vinogradov and the estimates of [the collision note](chatgpt-2026-12-19-collisions.md) §3.
- **Dependencies** [Many deficits](chatgpt-2026-12-19-many-deficits.md) and [rational checks](../../scripts/intersection_20261219.py).

## Relation to the other tests

[The paired-row condition](chatgpt-2026-12-19-paired-rows.md) forces relative excess above $1.001$ **inside** a family with repeated cofactors. Here we ask about the higher factor $2.32$ for primes above $P^{3/4}$, counting **all** deficient rows, and give an alternative in terms of a pair count. This is a different kernel from the original $c_K$. Neither the multiplier $2.90$ here nor the factor $1.001$ is a replacement for $2.27$ in the original question.

## Statement

Assume the hypotheses and notation of the note on many deficient rows,
including its top estimate (2) and its conclusion that nondeficient
rows and prime powers beyond the first contribute only $o(P)$ log mass.
No hypothesis on pairs and no formula for primes in short intervals is
needed. Put
$$
 L=\log P,\qquad K=\log N/L\in[5/3,2],\quad
 u_q=\log q/L,\quad a=3/4,\quad c=2.32.
$$
Let $D$ be the deficient indices and write $m(q)$ for the number of
indices in $D$ with $q\mid N-\ell$. All letters $q,r$ in sums over
divisors below denote primes. Define
$$
 E_\omega=\left\{P^a<q\le P^{1-\omega}:
 m(q)\ge\max\left(\frac{cP}{qL},\,P^\omega\right)\right\},
 \qquad H_\omega=\frac1L\sum_{q\in E_\omega}\frac{\log q}{q}.
$$
For $1/2<u,v<1$ set
$$
 b(u,v)=\min(u,a)+\min(v,a)-a,\qquad
 J_K=\int_{\substack{1/2<u<v<1\\u+v<K}}b(u,v)\frac{du\,dv}{uv}.
$$
Let
$$
 B=\frac LP\sum_{\ell\in D}
 \sum_{\substack{\sqrt P<q<r\le P\\qr\mid N-\ell}}
 b(u_q,u_r).
$$
Use the same expression for $b$ at endpoints. For each row of the table,
at all sufficiently large $P$, one of the two alternatives holds:
$$
 H_\omega\ge H_0\qquad\text{or}\qquad B>\kappa J_K+\gamma.
$$

| $\omega$ | $H_0$ | $\kappa$ | $\gamma$ |
|---:|---:|---:|---:|
| 0.001 | 0.0007 | 2.85 | 0.0001 |
| 0.00001 | 0.00012 | 2.90 | 0.00004 |

The first alternative provides simultaneous high prime size, large
multiplicity and a relative incidence excess for the same primes.
In fact $\#E_\omega\ge H_0 P^{3/4}$ since
$\log q/q\le L/P^{3/4}$ on this set. In the first line, when this branch occurs, it improves
the absolute threshold $0.002P^{0.001}$ to $P^{0.001}$.
The second line uses a smaller absolute exponent. In neither line is
the second alternative ruled out. In particular $J_K$ is just a
normalising integral here, without an assumption that it is the
actual average for an arithmetic sequence.

## 1. Upper bounds on selected primes

For any fixed $\omega>0$ as in the table and any subset
$E\subset(P^a,P^{1-\omega}]$ of the primes, including one
selected using $m(q)$, one has
$$
 \frac1P\sum_{q\in E}(\log q)m(q)
 \le\frac{16}{L}\sum_{q\in E}\frac{\log q}{q}+o(1). \tag{1}
$$
Indeed $m(q)\le n_N(q)$. For $t_q=\log_P q\le0.875$ use Brun–Titchmarsh, with $2/(1-t_q)\le16$ and $\varphi(q)=q-1$. Moduli dividing $N$ cost $O(L)$ before normalization. For larger primes use the selected-prime estimate with $\lambda=1/8$ in §3 of [the collision note](chatgpt-2026-12-19-collisions.md), taking $\tau=\omega$. Since the error is additive, the selected set may depend on the height. Also (6a) gives an upper bound of $16(1-u)+o(1)$ for normalized log mass on $P^u<q\le P$ for each fixed $u\ge0.999$.

## 2. Cost of the large sizes above $3/4$

Define $f(t)=1-a/t$ for $t\ge a$, and
$V=\int_a^1 f(t)\,dt=1-a-a\log(1/a)$.
We claim
$$
 U=\frac LP\sum_{q>P^a,\ q\le P}(u_q-a)m(q)
 \le cV+3.42(H_\omega+\omega)+o(1). \tag{2}
$$
In the middle interval $P^a<q\le P^{1-\omega}$ first allocate
$cP/(qL)$ to every prime. The normalised cost of that allocation
is $c\int_a^{1-\omega} f(t)\,dt+o(1)$ by Mertens. On $E_\omega$
the excesses are nonnegative and $f\le1/4$; (1) therefore bounds
their extra cost by $(16-c)H_\omega/4+o(1)$. Outside $E_\omega$,
a positive excess requires $m(q)<P^\omega$, hence
$q>cP^{1-\omega}/L$. This last interval up to $P^{1-\omega}$
costs $O_\omega(\log L/L)=o(1)$ in total by Brun–Titchmarsh
and Mertens, even without subtracting the allocation.

On $1-\omega<u_q\le1$, the tail estimate from §1 gives
$$
 \frac1P\sum_{u_q>1-\omega,\ q\le P} f(u_q)(\log q)m(q)
 \le 16\int_{1-\omega}^1 f(t)\,dt+o(1).
$$
Indeed use $f(u)=f(1-\omega)+\int_{1-\omega}^u f'(t)\,dt$
and the tail bound at every fixed $t$, with $f'\ge0$. The total
normalised log mass is bounded by $2+o(1)$, so dominated convergence
for the limsup suffices. Subtracting the baseline cost here leaves
at most $(16-c)\omega/4+o(1)$. This proves (2).

## 3. Lower bound from the rows

Write
$$
 T_\ell=\sum_{\sqrt P<q\le P,\ q\mid N-\ell}\min(u_q,a).
$$
The total log mass is $(K+o(1))P$, and small primes cost at most
$(1/2+o(1))P$ by Bombieri–Vinogradov and Brun–Titchmarsh.
After removing nondeficient rows and powers beyond the first,
(2) gives
$$
 \frac LP\sum_{\ell\in D}T_\ell
 \ge K-\frac12-cV-3.42(H_\omega+\omega)-o(1).
$$
There are at most three distinct large primes in a row. With zero
or one such prime, $T_\ell\le a$; with two, the pair score equals
$T_\ell-a$. With three, the score equals $2T_\ell-3a$,
at least $T_\ell-a$ since $T_\ell\ge3/2=2a$.
Using $\#D\le(1+o(1))P/L$, we conclude
$$
 \boxed{B\ge K-1.25-cV-3.42(H_\omega+\omega)-o(1).} \tag{3}
$$

At the lower edge $K_0=5/3$, one has
$K_0-1.25-cV>0.3372334$ and
$0.11611755<J_{K_0}<0.11611760$.
Moreover $\partial_K J_K\le a\log(1/(K-1))/K<0.183$ for
$5/3\le K<2$, by integrating $1/(u(K-u))$ over the ordered
half of the section and using $b\le a$. Thus the right side
of (3) minus $\kappa J_K$ is smallest at $K_0$ after substituting
$H_0$ for $H_\omega$. Direct substitution gives the two rows
of the table. If the intersection is empty, the corresponding
lower bounds on $B/J_K$ are, respectively, greater than
$2.8747-o(1)$ and $2.9039-o(1)$.

There is also an unweighted consequence if $H_\omega<H_0$.
The proportion relative to $P/L$ of deficient rows having at least
two distinct large prime divisors is at least
$$
 \frac{K-1.25-cV-3.42(H_0+\omega)}{K-a}-o(1)
$$
because $T_\ell\le K$. This is greater than $0.361$ and
$0.367$, respectively, for large $P$. The numbers of distinct
unordered prime pairs occurring in these rows exceed $0.441P/L$
and $0.449P/L$, respectively, by (3) and $b\le a$.
A pair cannot occur twice, since its product exceeds $P$.

## 4. Rational verification

To check the numbers using one-dimensional integrals, set
$A(s)=\log(2s-1)$ for $1\le s\le3/2$ and
$A(s)=-\log(s-1)$ for $3/2<s\le5/3$. Then
$$
 J_{K_0}=\int_1^{K_0}(1-a/s)A(s)\,ds
       -\int_a^1(1-a/u)\log(2(K_0-u))\,du .
$$
The first term integrates $u+v-a$ over the ordered triangle by
sections. The second removes $(u-a)_++(v-a)_+$ by symmetry.
No additional constant floor is imposed on $b$.

The attached rational calculation in [intersection_20261219.py](../../scripts/intersection_20261219.py) uses
2048 midpoint intervals for each of the three smooth pieces.
The second derivative bound 10 suffices. For the first integral
the logarithm has absolute bounds $1,2,4$ on itself and its first
two derivatives; the coefficient has bounds $1,3/4,3/2$.
For the second the respective bounds are $1,3/2,9/4$ and
$1,4/3,32/9$. The error for a piece of length $l$ and step $h$
is at most $10lh^2/24$. Each logarithm argument $x$ lies in
$[1,2]$; for $z=(x-1)/(x+1)$ the ten terms through $2z^{19}/19$
have remainder at most $2z^{21}/(21(1-z^2))<2\cdot10^{-11}$.
Rounding each integrand down at scale $10^{12}$ leaves a pointwise
error below $10^{-10}$.

## Remaining gap

The first alternative and the second may both occur. With this choice of weights, an exclusion would need estimates ruling out both at the same candidate height. Averaging the two alternatives over different heights would leave the pointwise question unresolved.

