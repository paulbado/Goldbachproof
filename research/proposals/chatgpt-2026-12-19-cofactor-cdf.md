# A distribution bound for small parts and repeated cofactors at a fixed height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed pointwise result for independent review. No complete exclusion.
- **Assumptions** Bombieri–Vinogradov with maximum over reduced residue classes, Mertens and the prime number theorem. The Selberg square is proved in §1.
- **Dependencies** [Paired rows](chatgpt-2026-12-19-paired-rows.md), for §3 only. [Rational checks](../../scripts/cofactor_bounds_20261219.py).

Write $L=\log P$, let $I$ consist of odd primes $\ell\le P$ and take $P<N\le P^A$ even for fixed $A$. Define
$$
 D_\ell=\prod_{p\le\sqrt P}p^{v_p(N-\ell)},\qquad
 Y_\ell=\frac{\log D_\ell}{L}.
$$
For any fixed $0\le u<1/2$, without a support hypothesis,
$$
 \frac L P\#\{\ell\in I:Y_\ell\le u\}
 \le -2\log(1-2u)+o(1). \tag{1}
$$
The error is uniform for $u$ in any fixed compact subinterval of $[0,1/2)$, and for the stated heights. The same estimates below apply when one restricts the small parts to any chosen subset.

## 1. A weighted upper bound

For odd $d$ with $(d,N)=1$ let $B_d$ count all $\ell\in I$ with $D_\ell=d$. In particular all rows $N-\ell=dqr$ with $q,r>\sqrt P$ are counted here when $d\le P^u$. Define for even $M$
$$
 \mathfrak S(M)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
             \prod_{p\mid M,\ p>2}\frac{p-1}{p-2}.
$$
For any $0\le w_d\le1$, uniformly in the weights, we have
$$
 \frac L P\sum_{d\le P^u,\ (d,N)=1} w_d B_d
 \le \frac2L\sum_{d\le P^u,\ (d,N)=1}
 \frac{w_d\mathfrak S(Nd)}{d(1/2-\log d/L)}+o(1). \tag{2}
$$
Indices with $(D_\ell,N)>1$ satisfy $\ell\mid N$ and cost $O_A(L)$ in number.

To prove (2), fix $\eta>0$ with $u<1/2-\eta$. Put $Z=P^{1/2-\eta}$ and $z_d=(Z/d)^{1/2}$. For $D_\ell=d$, $\ell\equiv N\bmod d$ and $(N-\ell)/d$ has no prime divisor $p<z_d$. Sift that quotient using only primes $p\nmid N$. On squarefree $e$ with $(e,N)=1$ the divisibility count before sifting equals
$$
 \pi(P;de,N) = \frac{\operatorname{li}(P)}{\varphi(d)} g_d(e)
              +O(E(de)),\qquad
 g_d(e)=\frac{\varphi(d)}{\varphi(de)}.
$$
Here $E(k)=\max_{(a,k)=1}|\pi(P;k,a)-\operatorname{li}(P)/\varphi(k)|$. One may include the prime 2 among the indices for this upper bound. The formula permits $(d,e)>1$. In particular $g_d(p)=1/p$ if $p\mid d$ and $1/(p-1)$ otherwise. The local factor $h_d(p)=g_d(p)/(1-g_d(p))$ is respectively $1/(p-1)$ and $1/(p-2)$.

Use Selberg's upper square on squarefree divisors below $z_d$ coprime to $N$. With $h_d$ extended multiplicatively on squarefree integers,
$$
 B_d\le \frac{\operatorname{li}(P)}{\varphi(d) G_d(z_d)}
        +O\left(\sum_{e<z_d^2}\tau_3(e)E(de)\right),\qquad
 G_d(z)=\sum_{j<z,\ (j,N)=1}\mu^2(j) h_d(j).
$$
Indeed choose $y_j=\mu(j)h_d(j)/G_d(z)$ on the support and $\lambda_i g_d(i)=\sum_{i\mid j}\mu(j/i)y_j$. Then $\lambda_1=1$, $|\lambda_i|\le1$ by retaining all $bs$ with $b\mid i$, $s<z/i$ and $(s,iN)=1$ in $G_d(z)$, since $\sum_{b\mid i}h_d(b)=h_d(i)/g_d(i)$. The main form equals $\sum_j y_j^2/h_d(j)=1/G_d(z)$ by expanding $g_d([i,i'])=g_d(i)g_d(i')\sum_{j\mid(i,i')}1/h_d(j)$. Grouping by the lcm costs at most $\tau_3(e)$.

Summing the remainders costs at most $\sum_{k\le Z}\tau_4(k)E(k)$. This is $O_{A',\eta}(P/L^{A'})$ for any fixed $A'>0$. Indeed Cauchy–Schwarz gives the product of the square roots of $\sum E(k)$ and $\sum \tau_4(k)^2 E(k)$. The former admits arbitrary logarithmic savings by Bombieri–Vinogradov, and the latter is $O(P(1+L)^{16})$ since $E(k)\ll P/k$ for $k\le\sqrt P$ and $\tau_4^2\le\tau_{16}$. The elementary bound for $E(k)$ follows by counting integers in a class and using $k/\varphi(k)\ll1+\log k$.

## 2. Uniform local factors

Uniformly for the above $d$, we claim
$$
 G_d(z_d)\ge (1-o(1))\frac{d}{\varphi(d)\mathfrak S(Nd)}\log z_d. \tag{3}
$$
For a fixed large $W$ put $\mathcal W=\prod_{p\le W}p$. Retain the full choice of all squarefree factors dividing $\mathcal W$ coprime to $N$, times factors below $z_d/\mathcal W$ coprime to $N\mathcal W$. For the latter, $h_d(p)\ge1/(p-1)=\sum_{j\ge1}p^{-j}$, so grouping by radical gives
$$
 G_d(z_d)\ge
 \prod_{p\le W,\ p\nmid N}(1+h_d(p))
 \sum_{v<z_d/\mathcal W,\ (v,N\mathcal W)=1}\frac1v
 \ge (\log z_d-\log\mathcal W)\frac{\varphi(N)}{N}
 \prod_{p\le W,\ p\nmid Nd}\frac{(p-1)^2}{p(p-2)} .
$$
For the second inequality, factoring the part supported on prime divisors of $N\mathcal W$ in every integer bounds the unrestricted harmonic sum by $N\mathcal W/\varphi(N\mathcal W)$ times the restricted one. The omitted product for $p>W$ is $1+O(1/W)$ uniformly. Since $(d,N)=1$,
$$
 \frac{\varphi(N)}{N}\prod_{p\nmid Nd}\frac{(p-1)^2}{p(p-2)}
 =\frac{d}{\varphi(d)\mathfrak S(Nd)}.
$$
Take $P\to\infty$ and then $W\to\infty$. This proves (3) because $z_d$ is at least a fixed positive power of $P$.

The singular factors have the following exact mean up to a uniform lower-order term, for $1\le x\le P$:
$$
 \sum_{d\le x,\ (d,N)=1}\frac{\mathfrak S(Nd)}d
 =\log x+O_A((1+\log L)^3). \tag{4}
$$
For $y\ge1$ inclusion–exclusion gives
$$
 \sum_{v\le y,\ (v,N)=1}\frac1v
 =\frac{\varphi(N)}N\log y+
 O\left(\sum_{k\mid N}\frac{|\mu(k)|(1+\log k)}k\right)
 =\frac{\varphi(N)}N\log y+O_A((1+\log L)^2).
$$
For $k>y$ use $\log y\le\log k$ in the omitted terms. The error is bounded by $\prod_{p\mid N}(1+1/p)(1+\sum_{p\mid N}(\log p)/p)$, with the second parenthesis outside the product. Split at $p=L$ and use Mertens below the cutoff and $\log N\le AL$ above it.

Write $c(a)=\mu^2(a)\prod_{p\mid a}1/(p-2)$ for odd $a$. For $(d,N)=1$ one has $\mathfrak S(Nd)=\mathfrak S(N)\sum_{a\mid d}c(a)$. Apply the preceding harmonic estimate with $y=x/a$ after expanding. The extension of the main sum to infinity costs $O(1)$ before multiplying by $\mathfrak S(N)$, since $\sum_{a\text{ odd}}c(a)(1+\log a)/a$ converges. The coefficient of $\log x$ is exactly
$$
 \mathfrak S(N)\frac{\varphi(N)}N\prod_{p\nmid N}
           \left(1+\frac1{p(p-2)}\right)=1.
$$
Also $\mathfrak S(N)\le N/\varphi(N)\ll_A 1+\log L$. This proves (4).

Insert (3) into the Selberg estimate, sum with weights, and use $\log z_d=(1/2-\eta-\log d/L)L/2$. Taking $\eta\downarrow0$ costs $O_u(\eta)$ in the normalized main term by (4). This proves (2). With $w_d=1$, partial summation in (4) gives $2\int_0^u dt/(1/2-t)=-2\log(1-2u)$, proving (1). Uniformity over compact ranges follows either from the same estimates or by a fixed fine grid and monotonicity.

## 3. Consequences for the paired rows

Use the notation and the final set $C$ of the paired-rows note. Assume restricted support and $5/3\le K\le2$. Write $c=|C|L/P$. In the summation of the row inequality one may also use the exact expression $\sum_{q\in A}t_q\le K-Y_\ell$ on every row. For rows outside $C_0$ use $a+\sum_{q\in A}(t_q-a)_+$ as before. Thus
$$
 \frac L P\sum_{\ell\in C_0}(K-a-Y_\ell)\ge T(K)-o(1).
$$
Indeed the tail correction is nonnegative and only needed on singleton rows. Each deleted row costs at most $(K-a)L/P\le1.06L/P$, below the $1.5L/P$ charged by the paired-rows note. Hence
$$
                    (K-a)c-\frac L P\sum_{\ell\in C}Y_\ell
                    \ge T(K)-0.000085-o(1). \tag{5}
$$
For any $0<h<1/2$, integrating (1) gives
$$
 \frac L P\sum_{\ell\in C}Y_\ell
 \ge \int_0^h \big(c+2\log(1-2t)\big)\,dt-o(1).
$$
Taking $h=(1-\exp(-c/2))/2$ gives $c/2-1+\exp(-c/2)-o(1)$ as a lower bound. A fixed rational $h=0.069$ suffices for a numerical conclusion. In fact the integral is
$$
 hc-(1-2h)\log(1-2h)-2h.
$$
By (5),
$$
 (K-a-h)c\ge T(K)-0.000085-(1-2h)\log(1-2h)-2h-o(1).
$$
For $c=0.2966$ the right-hand side minus the left-hand side increases in $K$, since $T'(K)=1-16(1-a-a\log(1/a))>0.96$. At $5/3$ the difference exceeds $0.000055$. Consequently
$$
                        |C|>0.2966P/L.
$$
By (1) again, more than $0.0088P/L$ rows of $C$ have $Y_\ell>0.067$. For every choice of a large pair $q,r$ on any of these rows the cofactor $d=(N-\ell)/(qr)$ is divisible by $D_\ell$ and hence exceeds $P^{0.067}$. As each such $d$ is at most $P^b$ with $b<1$ fixed, it divides at most $1+P/d\le 2P^{0.933}$ rows. Thus at least $0.0044P^{0.067}/L$ distinct cofactors occur, and each retains the repeated-pair property in $C$.

