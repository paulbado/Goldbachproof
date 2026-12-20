# Actual incidences on indices with exactly three or four prime factors

- **Date** 2026-12-20
- **Status** Proposal using the distribution estimates in the earlier notes. The bound applies to the union of two exact multiplicities. It leaves the required deficit estimate open.
- **Check** [Directed rational computations](../../scripts/q4_any_20261220.py)

## 1. Results

Let $N=P^K$ be even, $5/3\le K\le k\le2$, $M=P/\log P$ and $t_q=\log_P q$. For a fixed $z$ take $1<i\le P$ with $P^-(i)>P^z$. Write $X_{34}$ for the sum over these indices with $\Omega(i)\in\{3,4\}$, counted with multiplicity in $\Omega$, of
$$
             M^{-1}\sum_{\sqrt P<q\le P,\ q\mid N-i}t_q,
$$
where $q$ ranges over primes. Each index enters once. Let $X_{34;p}$ further require $p\mid i$, with no restriction that $p$ be the least factor. In $D_{34}$ replace the divisibility indicator by $1/q-\mathbf1_{q\mid N-i}$.

The following lower bounds hold for $P$ sufficiently large. The fourth column means $X_{34;p}\ge c/p$ for $P^z<p\le P^m$ apart from a set of primes with reciprocal sum $o(1)$. The final column is for the entire class with the chosen $z$.

| $k$ | $z$ | $m$ | $c$ | $X_{34}$ exceeds |
|---|---|---|---|---|
| $5/3$ | .074 | .096 | .0525 | .02709 |
| $5/3$ | .074 | .090 | .153 | .02521 |
| 1.68 | .074 | .092 | .0356 | .01799 |
| 1.70 | .074 | .086 | .010 | .00742 |
| 1.72 | .074 | .079 | .00028 | .00122 |
| $5/3$ | .080 | .088 | .0058 | .00320 |
| $5/3$ | .080 | .085 | .053 | .00278 |
| 1.68 | .080 | .084 | — | .00055 |

At $K=5/3$ we get $D_{34}<1.804851$ for $z=.074$ and $D_{34}<1.636894$ for $z=.080$. These are weak savings against the entire reference. No separate lower bound for each multiplicity follows.

## 2. One arbitrary marked factor

Use the input and normalizations of [deficit upper](chatgpt-2026-12-19-deficit-upper.md) §§2–4 and [full range](chatgpt-2026-12-20-full-range-transfer.md) §2, with the basic signed level
$$
 d(k,t)=\max\{1-t,(6-k-3t)/6+\max(0,(2t-k)/18)\}.
$$
For the normalized lower sieve function $f_0=e^{-\gamma}f$ set
$$
 G(x)=\frac1z\int_{1/2}^{1}f_0((d(k,t)-x)/z)\,dt .
$$
We have $f_0(s)=0$ for $s\le2$. Define $H_1(y)=1$ for $y>1$, $H_j(y)=0$ for $y\le j$ and $H_j(y)=\int_{j-1}^{y-1}H_{j-1}(v)\,dv/v$ for $y>j\ge2$. Put $T_4(y)=\sum_{j\ge4}H_j(y)$. For $x=\log_P p$ let
$$
 B(x)=G(x)-(k-1/2)\frac{1+T_4((1-x)/z)}{1-x}.
$$
For every subset $A$ of the marking primes,
$$
                    \sum_{p\in A} X_{34;p}
             \ge \sum_{p\in A}\frac{B(\log_P p)}p-o(1).                  \tag{1}
$$

Indeed first allow every multiplicity in $i=pn$, with $P^-(n)>P^z$. Partition $x$ into fixed cells $(a,b]$. When $d-b>2z$ sieve $n$ from below at exponent $d-b$ approached from below. The expected unsifted term for a modulus block is $(P/p)\sum_q t_q/q$. The basic lengths have exponents $1-t,d-(1-t)$ in the non-elementary case. Subtract $b$ on the larger side, which has exponent at least $d/2>b$ in the table. Then reinsert $p$ when summing the common remainder coefficients over $A$ in this cell. The marked prime is recovered uniquely on that side because all the original primes are at most $P^z$. The squarefree mask and separated coefficients are retained. All primes are below $P^{.1}$ as required for the [dual shifts](chatgpt-2026-12-19-dual-shifts.md) input. In the elementary region use one residue class per enlarged divisor. Below $t=2/3$ the basic level is the one in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3 and the full range note. One may work at $K$ first and then use monotonicity to replace $K$ by $k$ in $G$.

Discard blocks where $d-b\le2z$, trim all transitions and the terminal strip, then shrink these losses and the cell mesh after taking limits. As in deficit upper §4, Mertens gives a lower bound $\sum_{p\in A}G(\log_P p)/p-o(1)$ uniformly over $A$. The sifting cutoff here is constant over every cell. The term $n=1$ costs $o(1)$ in total.

The excluded cases are $n$ prime or $\Omega(n)\ge4$. The number of these pairs divided by $M$ is
$$
 \sum_{p\in A}\frac{1+T_4((1-x)/z)}{p(1-x)}+o(1).
$$
This uses the ordinary rough count at size $P/p$ and cutoff $P^z$, uniformly for $x\in[z,m]$ by monotonicity in the cutoff exponent relative to $P/p$ and continuity of the count functions. For this marked multiset the actual log mass through $\sqrt P$ is half the normalized count up to $o(1)$. Indeed the bilinear large sieve proof of deficit upper §3 works directly with variables $p,n$ and the subset weight on $p$. Both variables exceed $P^z$, the comparison $pn\le P$ separates as there, and the multiplicity of any index is bounded. Thus the log mass above $\sqrt P$ costs at most $k-1/2$ times the normalized count up to $o(1)$. This proves (1). Taking $A$ to be the primes with $X_{34;p}<c/p$ gives the individual assertion whenever $\inf B>c$.

## 3. Counting each index once

Repeated prime factors and $i\le P^{.99}$ cost $o(1)$ in normalized mass. Since $4m<.99$, the only products with more than two marks left are $p_1p_2p_3r$ with three distinct marks and $r$ prime. Their normalized count is at most
$$
              \frac{\log^3(m/z)}{6(1-3m)}+o(1)
$$
by the prime number theorem for $r$ followed by Mertens. The same log estimate through $\sqrt P$ applies by grouping $p_1p_2p_3$ against $r$ and counting each triple once. Applying (1) with all marks and subtracting the cost of the extra mark therefore gives
$$
 X_{34}\ge\frac12\left(\int_z^m B(x)\frac{dx}{x}
              -(k-1/2)\frac{\log^3(m/z)}{6(1-3m)}\right)-o(1).          \tag{2}
$$
The deficit follows from $D_{34}=(H_3(1/z)+H_4(1/z))/2-X_{34}+o(1)$.

## 4. Including the semiprimes

Write $D_4^J$ for the deficit on the fixed rough class with $2\le\Omega(i)\le4$ and $t_q\in J$. Write $W_1$ for the normalized actual log on prime indices from $q>P$. For $J=(1/2,1]$ or $J'=(5/8,1-10^{-5}]$, the argument of full range §2 yields
$$
 D_4^J+W_1\le |J|\sum_{j=2}^4 H_j(1/z)
   +(k-1/2)\left(1+\sum_{j\ge5}H_j(1/z)\right)
   -\frac1z\int_J f_0(d_L(k,t)/z)\,dt+o(1).
$$
Here the prime contribution on $J$ is bounded above by its mass on the full range, $K-1/2-W_1+o(1)$. Use the stronger level $d_L=d_U$ of that note for $k=5/3$ and for $k=1.68,z=.074$, where the checker verifies $d_U>3z$. Otherwise take $d_L=d$. The upper bounds below include $W_1$.

| $k$ | $z$ | Full range | $J'$ |
|---|---|---|---|
| $5/3$ | .074 | .999223 | 1.173661 |
| $5/3$ | .080 | .976660 | 1.138191 |
| 1.68 | .074 | 1.023469 | 1.197897 |
| 1.68 | .080 | 1.008275 | 1.169778 |
| 1.80 | .074 | 1.273065 | 1.447376 |
| 1.80 | .080 | 1.269026 | 1.430243 |
| 2 | .074 | 1.797909 | 1.972147 |
| 2 | .080 | 1.836970 | 1.998053 |

The checker uses the earlier rational enclosures for the sieve integrals and a mesh of $1/18000$ for $H_j$. It partitions $[z,m]$ into 200 equal cells. On $(l,r]$ it takes $G(r)$, the upper tail at $(1-l)/z$ and the upper multiplier $1/(1-r)$. For a negative lower bound on $B$ it uses $1/l$ to bound the integral from below, and $1/r$ otherwise. The strict slack absorbs all limiting errors. The bound (2) concerns the full range and cannot be subtracted a second time from the deficit including semiprimes.
