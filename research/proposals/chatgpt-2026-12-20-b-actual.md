# A bound on the full signed pair statistic

**Wall II · 20 December 2026 · proposed proof for independent review**

[Exact finite calculation](../../scripts/crt_b_4001.py) · [Bound in a prescribed interval](chatgpt-2026-12-20-b-local.md) · [Two-sided comparison after dilation](chatgpt-2026-12-20-b-dilated.md)

Write $L=\log P$, $V=P^{.996}$ and take exactly $x_q,t(N),E(u),R_N$ and $\mathcal B(P)$ of the [first-crossing](chatgpt-2026-12-20-prescribed-crt.md) and [frequency](chatgpt-2026-12-20-crt-frequencies.md) notes, including all even heights $P^{5/3}\le N\le P^2$. Classical estimates give the following bounds.
$$
 |E(u)|\ll u^2L/P\quad(P^{.994}\le u\le V),
 \qquad -o(1)\le\mathcal B(P)\ll P^{.995}L.
$$
The first estimate saves one logarithm over the generic first-crossing count. The second is still far above the desired constant.

## 1. A reciprocal phase with an arbitrary linear twist

Let $P^{.993}\le Q\le P$, $\mathcal I\subset (Q,2Q]$ any interval and $\xi$ real. Uniformly for $F=|Z|/Q$ with $P^{.65}\le F\le P^{1.02}$,
$$
 \sum_{q\in\mathcal I,\ q\ {\rm prime}}\log q\, e(Z/q+\xi q)
                   \ll QP^{-.03+o(1)}.                         \tag{1}
$$
Here $e(x)=\exp(2\pi\mathrm i x)$. The same bound holds with $q$ restricted to one residue class modulo any integer, by averaging the linear twists, and with $\log q$ replaced by $(\log q)/q$ and the bound divided by $Q$, by partial summation.

Prime powers of exponent at least two cost $O(Q^{1/2}L^2)$. For the von Mangoldt sum use [Vaughan’s identity](https://encyclopediaofmath.org/wiki/Vaughan_identity)
$$
 \Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
     -\mu_{\le U}*\Lambda_{\le U}*1+(\mu_{>U}*1)*\Lambda_{>U},
 \qquad U=P^{.14}.
$$
The first term vanishes on the interval. In the next two terms group the short factors as $m\le U^2$, leaving $n\asymp Q/m$. The second derivative of $Z/(mn)+\xi mn$ in $n$ has absolute value $\asymp F/(Q/m)^2$. The second derivative estimate on any partial interval, followed by partial summation for a logarithmic weight, costs relative to $Q/m$ at most
$$
 \ll L\left(\frac{\sqrt F}{Q/m}+\frac{1}{\sqrt F}\right)\ll LP^{-.2}.
$$
Divisor bounds absorb the coefficients and summation into a factor $P^{o(1)}$.

In the last term take dyadic factors $m\asymp M,n\asymp B$, interchanging them so $M\ge B\gg U$, $MB\asymp Q$. The coefficients $a_m,b_n$ are $P^{o(1)}$. For the corresponding sum $S$ use Cauchy in $m$ and the van der Corput inequality in $n$ with shifts $1\le h<D=\lfloor P^{.06}\rfloor$. Sum over $m$ before taking absolute values of the correlations. Equivalently apply van der Corput to the vectors with $m$-coordinates $b_n\mathbf1_{\mathcal I}(mn)e(Z/(mn)+\xi mn)$. Then
$$
 \frac{|S|^2}{(MB)^2}\ll P^{o(1)}
 \left(\frac1D+
 \frac1{DB}\sum_{1\le h<D}\sum_{n,n+h\asymp B}
 \frac1M\left|\sum_{\substack{m\asymp M\\mn,m(n+h)\in\mathcal I}}
 e\left(\frac{-Zh}{mn(n+h)}+\xi mh\right)\right|\right).
$$
The inner interval has second derivative of size $\asymp G/M^2$ for $G=Fh/B$. Its normalized sum is
$$
 \ll\sqrt G/M+1/\sqrt G
 \ll \sqrt{FD}/Q^{3/4}+Q^{1/4}/\sqrt F\ll P^{-.075}.
$$
Thus $1/D$ dominates. This proves (1).

## 2. Removing a sparse set of frequencies from every prefix

On a block $Q<q\le 2Q$ with $Q\ge P^{.993}$, remove every reduced fraction $h/q$ with $1\le h<q$ of the form
$$
 \frac hq=\frac ad+\frac{s}{dq},\qquad
 1\le d\le PL^4/Q,\quad 0\le a\le d,\quad(a,d)=1,\quad
 0<|s|\le 2L^4.                                                \tag{2}
$$
There is at most one such representation for each fraction. Indeed if there are two, then $(a_1d_2-a_2d_1)q=s_2d_1-s_1d_2$, whose right side has magnitude $o(Q)$. The rationals coincide and are reduced. For each fixed $a,d,s$ the condition $h=(aq+s)/d$ integral selects one residue class modulo $d$ (unrestricted if $d=1$). The bounds $0<h<q$ hold automatically for $0<a<d$ and for endpoints amount to the corresponding sign of $s$.

Write $I$ for the odd primes up to $P$, $m=|I|$. With $c_{h/q}=(\log q)/(Pq)\sum_{\ell\in I}e(-\ell h/q)$, the contribution of (2) to $\sum_{q\in\mathcal I} x_q(N)$, for any clipped interval and original height, is bounded by
$$
 \frac1P\sum_{\ell\in I}\sum_{a,d,s}
 \left|\sum_{\substack{q\in\mathcal I,\ q\ {\rm prime}\\aq+s\equiv0\bmod d}}
       \frac{\log q}{q}\,e\left(\frac{(N-\ell)s}{dq}\right)\right|
 \ll P^{-.016+o(1)}.                                          \tag{3}
$$
Indeed $|(N-\ell)s|/(dQ)$ is between $P^{.65}$ and $P^{1.02}$, using $dQ\le PL^4$, and there are $O((P/Q)^2L^{12})$ triples. This cancellation uses the actual height. The argument requires a common height for the residue choices.

## 3. Local density and first crossings

The remaining fractions have multiplicity $O(Q^2/(PL))$ in any arc of length $1/P$. Here are details for this scale of the [local density argument](chatgpt-2026-12-20-quartic-boundary.md). Choose a remaining fraction $\alpha=h_0/q_0$ in the arc and coprime $a,d$ with $1\le d\le\sqrt P$ and $\delta=|d\alpha-a|\le 2/\sqrt P$. Put $R=Q(d/P+\delta)$. Then $R\ge L^4$ by (2), since $q_0>d$ and $0\le a\le d$. For any fraction in the arc use the lift $h/q$ closest to $\alpha$. The nonzero integer $s=dh-aq$ is coprime to $d$, has $|s|\le4R$, and satisfies $|s-q(d\alpha-a)|\le 2dQ/P$. For each $s$, $q$ lies in one reduced class modulo $d$ on an interval of length $O(Qd/(d+P\delta))$. After enlargement the ratio of the length to $d$ is $\gg Q/\sqrt P\gg P^{.493}$. [Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) therefore gives $O(Qd/((d+P\delta)\varphi(d)L))$ choices for each $s$.

For $T=4R$, the number of positive $s\le T$ coprime to $d$ is $\ll T\varphi(d)/d$. Indeed
$$
 \sum_{s\le T,\ (s,d)=1}\log s
 \le\sum_{k\le T,\ (k,d)=1}\sum_{p^j\le T/k}\log p
 \ll T\prod_{p\le T,\ p\nmid d}(1-1/p)^{-1}
 \ll T\log T\,\varphi(d)/d.
$$
The last estimate uses Mertens and $\sum_{p\mid d,\ p>T}1/p\ll L/T$. Split off $s\le\sqrt T$, using $d/\varphi(d)\ll\log L$. This proves the claimed multiplicity after summing over both signs.

Let $y_q(n)=\sum_{h\ {\rm retained}}c_{h/q}e(nh/q)$ for the frequency deletion (2) only. The additive large sieve with the preceding local multiplicity gives
$$
 \sum_q\sum_{h\ {\rm retained}}\left|\sum_{\ell\in I}e(-\ell h/q)\right|^2
       \ll (Q^2/L)m,\qquad
 \sum_q\sum_{a\bmod q}|y_q(a)|^2\ll Q/P.                       \tag{4}
$$
One can partition the fractions into $O(Q^2/(PL))$ sets separated by $1/P$ by greedy coloring of the proximity graph. The second inequality uses Parseval and $m\ll P/L$.

For $M$ distinct heights in the band put $c_q(a)=\#\{N:N\equiv a\bmod q\}$ in the following occupancy estimate. Then $\sum_q\sum_a c_q(a)^2\ll MQ/L+M^2$ by prime counting and the bounded number of prime divisors above $\sqrt P$ of each nonzero difference. Thus (4) and Cauchy give
$$
 \sum_N\sum_{q\sim Q}|y_q(N)|
 \ll Q\sqrt{M/(PL)}+M\sqrt{Q/P}.
$$
For $Q<P^{.993}$ use the original $x_q$ and the first-crossing note's estimate $O(Q\sqrt{M/P}+M\sqrt{QL/P})$, clipping blocks at the dividing endpoint. Sum over doubling blocks through $u$ and use (3) on each prefix at $t(N)$ for $N\in E(u)$. With $M=|E(u)|$, the result for $P^{.994}\le u\le V$ is
$$
 M/L\ll u\sqrt{M/(PL)}+o(M/L).
$$
Indeed $P^{.993}\sqrt{M/P}\ll u\sqrt{M/(PL)}$ and $\sqrt{u/P}\le P^{-.002}$. This gives the first claim.

## 4. Consequence for the signed statistic

Sections 2–3 of the frequency note give, before comparison with the sharp value,
$$
 \mathcal B(P)=\sum_{N\in E}\sum_{a\in\mathbb Z}w_{H_N}(a)
      \left|\sum_{q\in R_N,\ q\nmid N} x_q(N+a)\right|^2+o(1),
 \qquad H_N=P^{.999}/t(N).
$$
Here $w_H(a)=(\sin(\pi a/H)/(\pi a/H))^2$ with $w_H(0)=1$. For $|a|\le P^2$ the inner sum is $O(1)$ by factoring each nonzero $|N+a-\ell|$ and Mertens for the reference. If $N+a=\ell$ for one row, that row costs at most $P^{-1}\sum_{q\le P}\log q=O(1)$. Beyond this range integer counting in each residue class gives $O(L)$, so the weighted squared tail costs $O(L^2H_N^2/P^2)=o(H_N)$ per height. Thus the full upper bound is $O(\sum_{N\in E}H_N)+o(1)$. Summing dyadically in $t$ with the original bound through $P^{.994}$ and the improved one above it gives
$$
 \mathcal B(P)\ll P^{-.001}\big(P^{.994}L^2+P^{.996}L\big)+o(1)
                \ll P^{.995}L.
$$
The positivity up to $o(1)$ follows from the same identity. No conclusion about an isolated exceptional height follows from this upper bound.

## 5. Direct finite enclosure of the original statistic

For the three ranks checked in [the first-crossing computation](../../scripts/check_crt_prefix.cpp), the definition of the signed sum itself gives

| $P$ | Even heights scanned | Crossings | $\mathcal B(P)$ |
|---:|---:|---:|---:|
| 4001 | 7,499,822 | 1 | $[905852,905854]\cdot10^{-10}$ |
| 5003 | 11,783,269 | 0 | 0 |
| 10007 | 47,746,522 | 0 | 0 |

For the first row, $N=2084940$ and $t=3251$. The 93 primes above $t$ through $P$ all avoid $N$ and no collision occurs. In particular $H=P^{999/1000}/t\approx1.22053$ is **less than 2**. The triangular transform in the asymptotic argument would have overlapping translates here. The finite check evaluates the kernel in the actual definition, without using that transform.

Replace the second frequency by its negative, permissible since both signs of every exclusion occur. Put $z_\alpha=c_\alpha e(N\alpha)$. For two distinct moduli the contribution is
$$
        H(1-H\|\alpha-\beta\|)\Re(z_\alpha\overline{z_\beta}).
$$
Indeed $0<\|\alpha-\beta\|\le1/2<1/H$. Since $1<A=P/t<2$, with $\alpha=h/q,\ \beta=j/r$, the union of both further exclusions consists precisely of
$$
           M(hr\pm jq)\equiv\pm1\bmod qr,\qquad M=1,N.
$$
Each equation gives a unique pair by inversion. The union has eight pairs per unordered pair of moduli in this computation. The script deduplicates them before subtraction.

Order the 336,158 frequencies. At $\alpha$ the terms from earlier entries $\beta$ use one of two affine functions of $\beta$ according as $\alpha-\beta$ is below or above $1/2$. Maintaining prefix sums of $z_\beta$ and $\beta z_\beta$ on each part gives the total by a single scan after sorting. Double for both orientations. Remove the analogous totals within each column, then the forbidden pairs above. The algorithm never needs to materialize the full matrix.

### Rounding certificate

In [the checker](../../scripts/crt_b_4001.py), $S=10^{21}$, $T=10^{16}$ and $U=10^{24}$. The floor of $SH$ is found by an integer thousandth root. Each phase is rounded down to a multiple of $1/S$. The order and the side of $1/2$ are unambiguous by spacing of reduced fractions with odd denominators at most $4001$. The circular distance is Lipschitz even at the break. Each kernel differs from its approximation by at most $12/S$, using $1\le H\le2$.

After binary reduction the logarithm is a linear combination of twice the series for $\operatorname{arctanh} x$ at $0\le x\le1/3$, with sum of multiplicities at most 13. Truncating at degree 61 costs less than $1/S$ before flooring, so the final error is at most $2/S$. For the roots of unity, Machin's formula with alternating series through degree 47 gives an error below $1/U$ in $\pi$ before flooring. The angle error after the next floor is at most $4/U$. Compute the Taylor terms for sine and cosine through degree 48 by a floor recurrence at scale $U$. The error in each successive term from all preceding floors is at most $\sum_{j\ge0}4^j/j!<55$ units by iteration. The analytic remainders cost less than one unit since $U4^{49}<49!$. After rounding down at scale $T$, each real component has error less than $2/T$. The integer arrays use signed 64-bit arithmetic only for root summation and small modular indices. Each component sum is bounded by $550T<2^{63}$. Kernel and prefix operations use unbounded Python integers.

Consequently $|z_\alpha-\widetilde z_\alpha|\le10^{-18}$ by the explicit error check in the script. If $M$ is the sum of the absolute real and imaginary parts of the rounded coefficients, and $\delta=336158\cdot10^{-18}$, the error on any selected ordered subset is at most
$$
          2\delta(2M+\delta)+(12/S)(M+\delta)^2.
$$
The same bound applies after the exact subtractions since they use identical rounded entries. The code checks the enclosure with rational arithmetic. Decimal output after the assertion is informational.

### Reproduction

~~~sh
g++ -std=c++17 -O3 -fopenmp -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=undefined scripts/check_crt_prefix.cpp -o /tmp/check_crt_prefix
OMP_NUM_THREADS=7 /tmp/check_crt_prefix 4001 5003 10007
python3 scripts/crt_b_4001.py
python3 scripts/check_b_dilated.py
~~~

These finite results do not imply the asymptotic threshold. The analytic arguments are proposals for review outside Lean.
