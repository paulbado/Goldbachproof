# Composite deficit above 1/12 and a prime or semiprime count above one third

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Proposed analytic bounds for independent review. The prime-only conclusion remains open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md), [composite log](chatgpt-2026-12-19-composite-log.md), [two original frequencies](chatgpt-2026-12-19-dual-shifts.md), [completed frequency](chatgpt-2026-12-19-dual-modulus.md), [third derivative](chatgpt-2026-12-19-third-derivative.md), and [Iwaniec, Theorem 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf#page=3).
- **Checks** [Integer budget verification](../../scripts/combined_levels_20261219.py)

## 1. Results

Fix $P^{5/3}\le N=P^K\le P^2$ even. Set $L=\log P$, $M=P/L$, and $t_q=\log_P q$ for prime $q$. We count the prime-index witnesses with normalized logarithmic weight
$$
 W=\frac{1}{P}\sum_{\ell\le P,\ \ell\text{ odd prime}}
             \sum_{q>P,\ q\mid N-\ell}\log q .
$$
For any cutoff $z=z(K,t)$ put
$$
 D_j(z)=\frac1M\sum_{\sqrt P<q\le P}t_q
   \sum_{\substack{i\le P,\ \Omega(i)=j\\ P^-(i)>P^{z(K,t_q)}}}
                    \left(\frac1q-\mathbf1_{q\mid N-i}\right).
$$
Write $z_0$ for the exact moving cutoff of the composite log note, including its original mesh. A revised cutoff $z_1$ is given in §3. For all sufficiently large $P$, uniformly in $N$, the proposed bounds are
$$
 \boxed{\quad W+D_2(z_0)+D_3(z_0)>.076,\qquad
               W+D_2(z_1)+D_3(z_1)>1/12 .\quad}                  \tag{1}
$$
In particular the second estimate would exclude restricted support if the sum of the two revised deficits could be bounded from above by $1/12+o(1)$ at potential counterexamples. The strict limiting margin is quantified below.

Let $A_v$ count squarefree indices $1<i\le P$ coprime to $N$ with $\Omega(i)\le2$, $P^-(i)>P^v$ and $P^+(N-i)>P$. Then
$$
 \boxed{\quad A_{.10}>.339M,\qquad A_{.175}>.045M,\qquad
                            A_{.18}>.021M .\quad}                  \tag{2}
$$
These sets are nested. Every large prime used in their definition occurs only once, since two indices differ by less than $P$, and $N-i<P^2$. If $W=0$ all those indices must be semiprimes. In particular more than $.021M$ must then have the form $i=pr$ with $P^{.18}<p<r<P^{.82}$, both factors prime.

## 2. A continuous distribution level

Put $f=(6-K-3t)/6$ for $1/2\le t\le1$ and set
$$
 \begin{aligned}
 g_-&=\min\left((K-2t)/18,(2K-3t)/66,(K-1)/24\right),\\
 g_3^-&=(8K-15t)/246,\qquad g_3^+=(15t-7K)/246,\qquad
 g_+=(2t-K)/18,\\
 D&=\max\left(1-t,\ f+\max(0,g_-,g_3^-,g_3^+,g_+)\right).
 \end{aligned}                                                    \tag{3}
$$
This is nonincreasing in both $K$ and $t$ since each affine entry after adding $f$ has that property. In particular $1/6\le D\le1/2$, by evaluating the two extreme corners.

Here is why each improvement used in (3) is available. Levels are approached from below. If $1-t$ dominates, the elementary remainder is enough. Otherwise the bilinear split has outer size $P^{1-t-\eta}$ and inner size $P^{D+t-1}$ with fixed small $\eta>0$.

- For $t\le17K/37$, $g_-$ dominates the other gains. To see this compare $g_3^-$ with each of the three affine entries in $g_-$. For the last two use $7t\ge K$ and $54K+360t\ge246$. For $t\le3K/10$ the second entry gives $f+g_-\le1-t$. Else use (3) of the completed-frequency note. Its splitting allowance (6) at $s=1-t$ exceeds or equals $4D/11$, since the difference is $3(3K-5)/11+(180/11)((K-2t)/18-g_-)$. Thus primes up to $P^{D/3}$ are allowed.
- For $17K/37\le t\le K/2$ the largest gain is $g_3^-$, by comparison with the first entry in $g_-$ and the increasing gains. Use §4 of the third derivative note.
- For $K/2\le t\le20K/37$ the largest gain is $g_3^+$. Use §§1–3 of the third derivative note, since $t\ge5/6>33/40$.
- For $t\ge20K/37$ use $g_+$ by the two-frequency note. Its available splitting allowance $2h-6x-s$ is at least $1/9$. Here $D\le1/3$ since already $f+g_+\le1/3$ for $K\ge5/3$, $t\ge K/2$.

All these statements concern $t<1$ for the power savings. They imply the rough-index upper bound (5) of the semiprime note with any lower level $d\le D$ used below. Specifically, for an index cutoff exponent $v$ sift to $\min(v,(d-\eta)/3)$. This respects both the prime-factor split and Iwaniec's constraint on the square root of the sieve level. If $D>d$, using the split for $D$ with a larger loss is justified directly by the power saving argument for a sufficiently small loss and restricting both lengths to smaller ranges. In detail, if $d>1-t$, use the same outer length and shorten the inner length to $P^{d+t-1}$. Otherwise use the trivial estimate. The coefficients remain admissible on the original lengths by zero extension.

The estimates are used on compact subintervals first. Fixed small neighborhoods of the transition lines can be discarded at a cost tending to zero with their widths, by the older upper profile of §3 of semiprime indices. The same applies to $t=1$ by its terminal bound. For uniformity one can take any sequence of heights, pass to a subsequence with $K$ converging and remove neighborhoods of the finitely many limiting transition points before taking the limit. The constants for the retained pieces are uniform. The original upper sieve also works at cutoff $.18$ by the same proof with the sifting exponent just specified. The cost per unit of $t$ is
$$
 \frac{C(d/v)}d,\qquad
 C(s)=2+2\int_3^{\max(3,s)}\frac{\log(w-2)}{w-1}\,dw,\quad 0<s\le5.
$$

## 3. The two meshes

For $z_0$ round $K$ and $t$ up to the right endpoints $K_0,t_0$ of cells of widths $1/300,1/2000$. At $K=5/3$ use the first cell to its right. Then
$$
 z_0=.01276+.242\max(1-t_0,(6-K_0-3t_0)/6).
$$
For the improved costs use $A=3000$, $B=8000$, $T=120000$ and the right endpoints $k/A,j/B$ of the finer cells. Take $k=5001$ at $K=5/3$. Write $w=1-j/B$ and evaluate $f,g_-,g_3^\pm,g_+$ at the upper corner. With $[a]=\lfloor Ta\rfloor/T$ define
$$
 d_{k,j}=\max(w,[f]+\max(0,[g_-],[g_3^-],[g_3^+],[g_+])),\qquad
 z_1=.01276+.242d_{k,j}.
$$
This is a lower level on the whole fine cell. The old cutoff remains unchanged within it. Use $d=d_{k,j}$ and either $v=z_0$ or $v=z_1$. The rough set contains the primes above $P^{.14}$ and all members of both tested composite classes. The prime contribution is $K-1/2-W+o(1)$ in the units of (1) by §2 of semiprime indices. As in the proof of the composite log note,
$$
 W+D_2(v)+D_3(v)\ \ge\ \frac{k-1}A-\frac12
 -\frac1B\sum_{j=B/2+1}^{B}
 \left(\frac{C(d/v)}d-R_2(1/v)-R_3(1/v)\right)-o(1).
$$
Here $R_2(x)=\log(x-1)$ and $R_3(x)=\int_2^{x-1}\log(w-1)\,dw/w$ on the arguments needed.

For (2) take the fixed $v$ from that statement. The count of the admissible indices before imposing the condition on $N-i$ is $(m_v+o(1))M$ with $m_v=1+\log((1-v)/v)$. The small-divisor mass on them is $(m_v/2+o(1))M$ by precisely the two-factor argument of §2 of semiprime indices with lower prime cutoff $P^v$. All factor lengths remain bounded below by a fixed power, and higher powers on the complement are negligible there. Each witness carries weight at most $K$. Thus
$$
 \frac{A_v}M\ \ge\
 \left[\left(\frac{k-1}A-\frac12\right)m_v
          -\frac1B\sum_{j=B/2+1}^B\frac{C(d/v)}d\right]\frac A k-o(1).
$$

## 4. Integer checks

The checker uses $10^{13}$ as the unit and a $1/60000$ integration mesh. For a logarithm it integrates the reciprocal with lower and upper rectangles. The upper integral for $C$ takes the logarithm at the right endpoint and the reciprocal factor at the left. The lower integral for $R_3$ takes the reverse choices. Increasing arguments are rounded up for upper bounds and down for lower bounds. All comparisons are by integers. The five minimum lower enclosures over the height cells, rounded down, are

| Quantity | Bound before vanishing errors |
|---|---:|
| $W+D_2(z_0)+D_3(z_0)$ | $.076373$ |
| $W+D_2(z_1)+D_3(z_1)$ | $.083740$ |
| $A_{.10}/M$ | $.339297$ |
| $A_{.175}/M$ | $.045605$ |
| $A_{.18}/M$ | $.021634$ |

All minima occur on the first height cell. Neither the divisor estimates nor these computations control the discrepancy on individual prime indices. In particular they do not establish the original pair multiplier $2.27$.
