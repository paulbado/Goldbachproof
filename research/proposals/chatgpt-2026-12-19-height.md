# A height bound for restricted-support families in fixed polynomial ranges

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** `1189a8bfe1d13819d3fd810ac5a9c125089bd5db`
- **Task ID** Issue #1, Wall II, high polynomial heights
- **Status** Proposal for independent review
- **Assumptions** The external results listed below are unconditional. Only the final deduction for unrestricted heights uses the project's written polynomial height bound.
- **Dependencies** The setup follows `docs/hypothesis-T.md`, sections 3 and 7–9. The argument for a fixed polynomial range is given here independently of Theorem W.

## Statement

Fix a real constant $A\ge16$. For all sufficiently large integers $P$ depending on $A$, there is no even integer $N$ with
$$
P^{31/2}\le N\le P^A
$$
such that every prime divisor of every $N-\ell$, for odd primes $\ell\le P$, is at most $P$.
In particular, neither branch of the Williamson obstruction occurs in this range, even without the previous-rank conditions.

The argument uses the following classical inputs.

- D. R. Heath-Brown, [A new $k$-th derivative estimate for exponential sums via Vinogradov's mean value](https://arxiv.org/pdf/1601.04493), Theorem 3 and equations (5)–(6).
- The prime number theorem, Mertens' theorem, Vaughan's identity and Bombieri–Vinogradov with the maximum over reduced residue classes. The exact convolution used below is displayed in section 1. The prime counting form of Bombieri–Vinogradov needed here is stated in section 4.
- The Brun–Titchmarsh inequality in H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134.
- The sawtooth approximation in J. D. Vaaler, *Some extremal functions in Fourier analysis*, Bull. Amer. Math. Soc. 12 (1985), 183–216. We use the precise error inequality in `docs/hypothesis-T.md`, §7.4.
- Selberg's upper bound sieve for nonnegative weights, e.g. H. Halberstam and H.-E. Richert, *Sieve Methods*, Theorem 3.2. The required specialization is derived below.

## Proof

We first treat $16\le K\le A$, then handle the interval $31/2\le K\le16$ in section 5. Section 6 concerns the full polynomial range.

Write $L=\log P$, $K=\log N/L\in[16,A]$, and $e(u)=\exp(2\pi i u)$. All estimates are uniform on this compact range of $K$. Constants may depend on $A$.

### 1. A reciprocal sum with a periodic weight

Let $P^{0.995}\le X\le P$, $d\le P^{0.006}$ be a positive integer and $G$ a complex-valued periodic function modulo $d$ with $|G|\le1$. For $c\in\{3,P\}$ and $1\le |h|\le P^{0.007}$ put $Y=h(N-c)/(2d)$. We claim
$$
\left|\sum_{X/2<q\le X\atop q\ \mathrm{prime}} (\log q)G(q)e(Y/q)\right|
\ll_A X P^{-0.05905/K^2}. \tag{1}
$$

First, for $Z\gg P^{0.491}$, $0\le s<1$, $Z\le T=|B|/Z\le P^{K-0.985}$ and $J\subseteq(Z,2Z]$, Heath-Brown's Theorem 3 gives
$$
\sum_{x\in J\cap\mathbb Z} e(B/(x+s))
\ll_{k,\varepsilon} Z^{1-r+\varepsilon}(T/Z)^p,
\quad
p=\frac{2}{(k-1)^2(k+2)},\qquad
r=\frac{3k-2}{k(k-1)(k+2)}.
$$
Indeed $|g^{(j)}(x)|=j!|B|/(x+s)^{j+1}$ for $g(x)=B/(x+s)$, so $a_j=j!/3^{j+1}$ and $b_j=j!$ work for every $j\ge3$. Moving a bounded number of end points costs $O(1)$.

Replace the prime weight in (1) by $\Lambda$, at a cost $O(\sqrt X\log^2 X)$. Set $U=V=\lfloor X^{1/6}\rfloor$ and use the convolution identity
$$
\Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
-\mu_{\le U}*\Lambda_{\le V}*1
+\Lambda_{>V}*(\mu_{>U}*1).
$$
The first term vanishes in this interval. The next two are Type I sums with $a\le X^{1/3}$ and $X/2<ab\le X$. Split $b=dx+\rho$ by residue class modulo $d$, $0\le\rho<d$. Then $G(ab)$ is constant on a class, $Z=X/(2ad)\gg P^{0.65}$, $s=\rho/d$, $B=Y/(ad)$ and $T=2|Y|/X$. There is at most one integer to remove at the lower end of each class. A logarithmic weight is removed by partial summation. The outer coefficients are bounded by $1+\log a$.

For the Type II sum take dyadic boxes for the two factors, writing the longer variable first. With the cutoffs absorbed into the coefficients, each box has the form
$$
\sum_{m\asymp M}\alpha_m
\sum_{v\asymp R\atop X/2<mv\le X}\beta_v G(mv)e(Y/(mv)),
$$
where $M\ge R$, $MR\asymp X$, $R\gg X^{1/6}$, $R\ll\sqrt X$ and $M\gg\sqrt X$. The variables range over subintervals of $[M,2M]$ and $[R,2R]$. The coefficient sequences have second moments $O(ML^3)$ and $O(RL^3)$, from $|\Lambda(n)|\le\log n$, $|(\mu_{>U}*1)(n)|\le\tau(n)$ and $\tau(n)^2\le\tau_4(n)$.

Apply Cauchy–Schwarz in $m$ and extend the sum of absolute squares to all $m$ in its dyadic interval. After expansion, the diagonal contributes $O(X^2L^6/R)$. For $v_1\ne v_2$, the weight
$G(mv_1)\overline{G(mv_2)}$ is periodic modulo $d$. Split $m=dx+\rho$ **at this stage**. The remaining interval is the intersection of the dyadic interval with the two product constraints. Up to a bounded number of end points per class we have
$$
Z=M/d\gg P^{0.4915},\qquad
B=\frac{Y}{d}(1/v_1-1/v_2),\qquad
T=\frac{|Y|}{M}|1/v_1-1/v_2|.
$$
In particular $|Y|/(XR)\ll T\ll |Y|/X$. Thus in both types, $T\gg P^{K-0.006-1.5}$ and $T\ll P^{K-0.995+0.007}$. These imply $Z\le T\le P^{K-0.985}$ for sufficiently large $P$. The period splitting costs no extra factor in the final sum over $m$, since $dZ=M$.

Take $k=\lfloor2K\rfloor$, in a fixed finite set. The relative saving from the derivative estimate before the square root is at least $2g-\varepsilon$, with
$$
g=\tfrac12\big(0.491(p+r)-p(K-0.985)\big).
$$
Here $Z\le P$ in the application. To see its size write $u=2K-k\in[0,1)$. Since $(k-1)^2(k+2)\le k^3$,
$$
8K^2g\ \ge\ (1+u/k)^2
\left(0.473+\frac{0.497-u}{k}+\frac{0.982}{k^2}\right)
\ \ge\ 0.473.
$$
For the last step replace the square by $1+2u/k$. The coefficient of $1/k$ is then at least $0.443$ and that of $1/k^2$ at least $-0.024$. Hence $g\ge0.059125/K^2$.

Summing the Type I class lengths costs $O(XL)$ before logarithmic weights. In Type II, the off-diagonal after Cauchy–Schwarz is bounded by
$$
\ll M L^3\bigg(\sum_{v\asymp R}|\beta_v|\bigg)^2 M P^{-2g+\varepsilon}
\ll X^2 L^6 P^{-2g+\varepsilon}.
$$
The $O(d)$ end-point cost in each inner sum is absorbed since $Z\gg P^{0.491}$. Taking square roots, summing the $O(L^2)$ boxes and choosing $\varepsilon<10^{-5}/A^2$ proves (1). This argument handles arbitrary bounded periodic factors directly.

### 2. Sieve on the top dyadic blocks

Let $n(m)$ count the odd primes $\ell\le P$ with $m\mid N-\ell$. For $X$ as in (1), set
$$
t=\log X/L,\quad \delta=0.059/K^2,\quad
D^2=P^{1-t+\delta},\quad H=\lfloor P^{0.007}\rfloor.
$$
In particular $D^2\le P^{0.006}<X/2$. Consider the multiset $N-bq\in[3,P]$, with $q$ prime in $(X/2,X]$ and $b$ odd, giving each occurrence weight $\log q$. For odd squarefree $d<D^2$, divisibility by $d$ imposes one odd class $b\equiv\beta_q\pmod{2d}$ since $(q,d)=1$, also when $(N,d)>1$. This class depends only on $q\bmod d$. The mass of multiples of $d$ is
$$
\mathcal A_d=\mathcal X/d+r_d,
\qquad \mathcal X=\frac{P-3}{2}\sum_{X/2<q\le X\atop q\ \mathrm{prime}}\frac{\log q}{q}
=\frac P2(\log2+o(1)).
$$
Indeed the two sawtooth terms from counting this class on $[(N-P)/q,(N-3)/q]$ have arguments
$$
\frac{(N-3)/q-\beta_q}{2d},\qquad
\frac{\beta_q-(N-P)/q}{2d}.
$$
Each Fourier mode is of form (1), with the periodic factor extended by zero off the units. At integer arguments $q\mid N-3$ or $q\mid N-P$, and the total cost is $O_A(L)$. Vaaler's inequality, with error $O(X/H)$ plus $O(1+\log H)$ times the largest nonzero Fourier sum up to $H$, gives
$$
|r_d|\ll_A X/H+LX P^{-0.05905/K^2}+L.
$$
As $\sum_{d<y}\tau_3(d)\ll y(1+\log y)^2$, the total weighted error $\sum_{d<D^2}\tau_3(d)|r_d|$ is $o_A(P/L^2)$. In the Fourier term the power saving left after summation is at least $0.00005/A^2$.

For clarity, let $\mathcal D$ denote the odd squarefree $a<D$ and $F=\sum_{a\in\mathcal D}1/\varphi(a)$. Set $y_r=\mu(r)/(F\varphi(r))$ on $\mathcal D$ and define $\lambda_a/a=\sum_{r\in\mathcal D,\ a\mid r}\mu(r/a)y_r$. Then $\lambda_1=1$ and $|\lambda_a|\le1$. For the latter inequality, for each $s<D/a$ odd squarefree with $(s,a)=1$, retain in $F$ the terms $bs$ for all $b\mid a$ and use $\sum_{b\mid a}1/\varphi(b)=a/\varphi(a)$. Also
$$
\sum_{a,b\in\mathcal D}\frac{\lambda_a\lambda_b}{[a,b]}
=\sum_{r\in\mathcal D}\varphi(r)y_r^2=1/F,
\qquad
F\ge\sum_{n<D\atop n\ \mathrm{odd}}1/n\ge\tfrac12\log D.
$$
The first inequality in the bound for $F$ follows by grouping odd integers by their radical. Squaring $\sum_{a\mid N-bq,\ a\in\mathcal D}\lambda_a$ majorizes the indicator of prime values at least $D$. Each small prime $\ell<D$ contributes at most $\log(N-\ell)$. Thus
$$
S_X:=\sum_{X/2<q\le X\atop q\ \mathrm{prime}}(\log q)n(q)
\le \frac{\mathcal X}F+\sum_{d<D^2}\tau_3(d)|r_d|+O_A(DL)
\le \frac{(2\log2+o_A(1))P}{(1-t+\delta)L}. \tag{2}
$$

### 3. Almost all rows are deficient under restricted support

For $X=P/2^j\ge P^{0.995}$, $j\ge0$, use (2). The first $O(\log L)$ blocks cover $(P/L,P]$ and each costs $O_A(P/L)$. Consequently only $O_A(P\log L/L^2)$ primes $q>P/L$ up to $P$ occur. Here $P/L>P^{0.995}$ eventually. There are $O(P/L^2)$ smaller primes. Under restricted support every nondeficient row has a private prime power, and two rows cannot own powers of the same prime. It follows that all but $O_A(P\log L/L^2)$ rows are deficient. Moreover, with $M_\ell=N-\ell$,
$$
\log\operatorname{lcm}_{\ell}M_\ell
\le \#\{q:n(q)>0\}\log N=o_A(P).
$$
By the prime number theorem the repetition factor $B=(\prod_\ell M_\ell)/\operatorname{lcm}_\ell M_\ell$ therefore satisfies
$$
\log B=(K+o_A(1))P. \tag{3}
$$

### 4. Upper bound and contradiction

We have $\log B=\sum_{q,a\ge1}(n(q^a)-1)_+\log q$, where $q$ runs over primes. A nonzero term requires $q\nmid N$ and $q^a\le(P-3)/2$, since distinct odd indices differ by a nonzero multiple of $2q^a$ for odd $q$, while $n(2)=0$. The terms $a\ge2$ total $o(P)$ by Brun–Titchmarsh and dominated convergence. Indeed after division by $P$ each term is at most $2\log q/(\varphi(q^a)\log2)$, summable over these powers, and the bound with $\log(P/q^a)$ in place of $\log2$ tends to zero for each fixed power.

For $a=1$, take $Q_0=\sqrt P/L^C$ with $C$ sufficiently large. Bombieri–Vinogradov in the prime counting form gives total error $O(P/L^3)$ up to $Q_0$ before multiplication by $\log q$. This applies since we omit $q\mid N$ and maximize over reduced residue classes. The main term is at most
$\operatorname{li}(P)\sum_{q\le Q_0}\log q/(q-1)=(1/2+o(1))P$.
For $Q_0<q\le P^{0.995}$, Brun–Titchmarsh and partial summation with Mertens' theorem give the upper bound
$$
\sum_{Q_0<q\le P^{0.995}}\frac{2P\log q}{(q-1)\log(P/q)}
=\left(2\int_{1/2}^{0.995}\frac{dt}{1-t}+o(1)\right)P
=(2\log100+o(1))P.
$$
Finally sum (2) over all full dyadic blocks $X=P/2^j\ge P^{0.995}$. The last block may extend slightly below the cutoff, harmless for an upper bound. The mesh in $t$ is $(\log2)/L$ and $\delta\ge0.059/A^2$. The Riemann sum is bounded by
$$
\left(2\int_{0.995}^1\frac{dt}{1-t+\delta}+o_A(1)\right)P
=\left(2\log(1+0.005K^2/0.059)+o_A(1)\right)P.
$$
Comparing with (3) gives
$$
K\le f(K)+o_A(1),\qquad f(K)=\tfrac12+2\log100+2\log(1+5K^2/59).
$$
For an exact numerical bound, direct rational arithmetic gives
$$
\frac{133900}{59}<\frac{45391}{20}<
\sum_{j=0}^{19}\frac{(3091/400)^j}{j!}<\exp(3091/400).
$$
Thus $f(16)=1/2+2\log(133900/59)<15.955$. Since $f'(K)=20K/(59+5K^2)<4/K\le1/4$ for $K\ge16$, the uniform positive gap proves the assertion.

### 5. Short blocks in the second variable, down to $K=31/2$

Here $31/2\le K\le16$. In addition to the classical inputs above, use Iwaniec, *On the Brun–Titchmarsh theorem*, J. Math. Soc. Japan 34 (1982), Theorem 6, as recorded in [Xi and Zheng, Table 1](https://arxiv.org/pdf/2404.01003). On $1/2<t<2/3$ the bound for the maximum over reduced classes has coefficient $8/(6-7t)$ in units of $P/(\varphi(q)L)$, where $t=\log q/L$. One may trim both endpoints, using ordinary Brun–Titchmarsh there and then sending the trimming width to zero. The estimate for $K\ge16$ above is independent of this input.

Use dyadic blocks $P^{0.99}\le X\le P$. Let $t=\log X/L$. For $t<0.999$ use $\delta=x$, otherwise $\delta=y$, from this table.

| Range of $K$ | $x$ | $y$ |
|---|---:|---:|
| $[15.5,15.6]$ | $0.000256$ | $0.000280$ |
| $(15.6,16]$ | $0.000242$ | $0.000265$ |

Take $d<D^2=P^{1-t+\delta}$, $H=\lfloor P^{0.012}\rfloor$ and $1\le |h|\le H$. In the Type II sum of section 1, partition the shorter variable $v$ into intervals $I$ of length $B_0=\lfloor P^{0.002}\rfloor$ before Cauchy–Schwarz. Write $S_I$ for one partial sum. Thus
$$
 \left|\sum_I S_I\right|^2\ll (R/B_0)\sum_I |S_I|^2.
$$
After applying Cauchy in $m$ in each block, the total diagonal is $\ll X^2 L^6/B_0$. For the off-diagonal, use
$$
 \sum_I\left(\sum_{v\in I}|\beta_v|\right)^2
 \le B_0\sum_v|\beta_v|^2\ll B_0 R L^3.
$$
This cancels the loss from subdivision. In the reciprocal phase we have $1\le |v_1-v_2|\le B_0$, so that, writing $m_0=\log M/L$,
$$
 Z=M/d\ge P^{m_0+t-1-\delta},\qquad
 P^{K-1.52}\ll T\ll \frac{|Y| B_0}{X R}
 \ll P^{K-2t+m_0+0.014}.
$$
The lower bound uses $R\ll\sqrt X$ and $d\le P^{0.01028}$. For Heath-Brown's estimate with $k=30$ put $p=2/(29^2\cdot32)$ and $r=88/(30\cdot29\cdot32)$. The exponent saving after the square root, before the arbitrarily small loss, is at least
$$
 \tfrac12\big[(m_0+t-1-\delta)(p+r)-p(K-2t+m_0+0.014)\big].
$$
It increases with $m_0$, which is at least $t/2-O(1/L)$. Consequently it is at least
$$
 g_0(t,K)=\tfrac12\big[(1.5t-1.0004)(p+r)-p(K-1.5t+0.016)\big]
$$
for large $P$. This lower bound works for Type I as well, since there $\log_P Z\ge 2t/3-(1-t+\delta)-O(1/L)>0.649$, $\log_P T\le K-t+0.012+O(1/L)$ and no square root is necessary. The diagonal saves $0.001$ before logarithmic losses. At the lower endpoint in $t$ and upper endpoint in $K$ of each rectangle we have $g_0>\delta+10^{-6}$. These are the worst corners by monotonicity. Choosing the derivative-test loss and then absorbing logarithms gives the analogue of (1) with saving $\delta+10^{-7}$. Since $H$ exceeds $D^2$ by a power of $P$, (2) follows with the displayed choices of $\delta$.

The same lcm argument and comparison as above now give
$$
 K\le \frac12+\frac87\log(15/8)+2\log(100/3)
 +2\log\frac{0.01+x}{0.001+x}+2\log\frac{0.001+y}{y}+o(1).
$$
The four terms after $1/2$ integrate the respective bounds on $(1/2,2/3)$, $(2/3,0.99)$, $(0.99,0.999)$ and $(0.999,1)$. The constant is less than $15.48$ in the first row and less than $15.58$ in the second. Both contradict the lower endpoint of the corresponding range. The accompanying script `scripts/height_bounds_20261219.py` checks these inequalities by rational upper bounds for the logarithms.

### 6. A uniform count of prime bases, including the low heights

Fix $A\ge16$. For integers $P$ and even integers $N$ with $P<N\le P^A$, let
$$
 \mathcal Q=\{q\le P:q \text{ prime and }q\mid N-\ell
                  \text{ for some odd prime }\ell\le P\}.
$$
Uniformly in this whole range, without a smoothness assumption,
$$
 |\mathcal Q|\ll_A P(1+\log L)^3/L^2. \tag{4}
$$

For $P^{7/4}\le N\le P^A$ repeat sections 1 and 2 just on the blocks $X=P/2^j$ with $X\ge P/L$. First take $d,H\le P^{0.001}$. In both types $Z\gg P^{0.49}$, $Z\le P$, and $P^{0.24}\le T\le P^{A}$ for large $P$, by the unsplit bounds of section 1. When $T<Z$, the second derivative test on any subinterval gives
$\ll\sqrt T+Z/\sqrt T$ since the magnitude of the second derivative is comparable to $T/Z^2$. For $T\ge Z$, take $k=\lceil 4A+10\rceil$ in Heath-Brown's theorem. The inequality $0.49(p+r)>Ap$ follows from $(p+r)/p=(3k-3+2/k)/2$. Thus in either case there is a fixed power saving after Cauchy and all logarithmic losses, say $P^{-\sigma_A}$ with $0<\sigma_A<0.001$. Use $H=\lfloor P^{0.001}\rfloor$ and $D^2=P^{\sigma_A/2}$ in section 2. Each of the $O(1+\log L)$ blocks contributes $O_A(P/L)$ to the weighted sum. Dividing by $\log(P/L)$ and adding $\pi(P/L)$ gives (4), with just one power of $1+\log L$.

For $P<N<P^{7/4}$ it suffices again to consider $P/L<q\le P$. Put $Y_0=N/P$. In $N-\ell=bq$ one has
$$
 \max(1,Y_0-1)\le b\le Y_0L,\qquad b\text{ odd}.
$$
Primes $\ell<P^{1/40}$ account for $O(P^{1/40})$ such $q$ in total because each $N-\ell$ has at most two prime divisors exceeding $P/L$. For the others, in the interval of length at most $P/b$ for the variable $q$, sieve $q(N-bq)$ by primes $p<z=P^{1/40}$ not dividing $2bN$. There are two distinct roots modulo each such $p$. For squarefree $d$ supported on these primes the residue count has density $2^{\omega(d)}/d$ and error $O(2^{\omega(d)})$. The elementary Selberg upper bound gives, for each $b$,
$$
 \ll \frac{P}{bG_b(z)} + z^2(1+\log z)^5,\qquad
 G_b(z)=\sum_{\substack{d<z\\(d,2bN)=1}}\mu^2(d)\prod_{p\mid d}\frac2{p-2}.
$$
Indeed use section 2's quadratic form with $g(p)=2/p$ and $h(p)=g(p)/(1-g(p))$. In the inversion replace $\lambda_a/a$ by $\lambda_a g(a)$ and $1/\varphi(r)$ by $h(r)$. Then $\sum_{b'\mid a}h(b')=h(a)/g(a)$ gives $|\lambda_a|\le1$, and $g([a,b'])=g(a)g(b')\sum_{r\mid(a,b')}1/h(r)$ diagonalizes the form. The remainder is bounded by $\sum_{d<z^2}6^{\omega(d)}\ll z^2(1+\log z)^5$.

Writing $M_0=2bN$, grouping by radicals gives
$$
 G_b(z)\ge\sum_{\substack{n<z\\(n,M_0)=1}}\frac{\tau(n)}n
 \ge\left(\sum_{\substack{j<\sqrt z\\(j,M_0)=1}}\frac1j\right)^2
 \gg\frac{L^2}{(1+\log L)^2}.
$$
Here $\sum_{a\ge1}(a+1)/p^a=(2p-1)/(p-1)^2\le2/(p-2)$. Factoring the part of each integer supported on primes dividing $M_0$ shows that the restricted harmonic sum is at least $\varphi(M_0)/M_0$ times the unrestricted one. Mertens' product bound up to $\log M_0$, and the bound $\omega(M_0)\ll\log M_0$ above that point, give $M_0/\varphi(M_0)\ll 1+\log L$. Finally $\sum_b1/b\ll 1+\log L$ on the stated interval, and summing the remainders costs $O(P^{0.80}(1+L)^6)$. This proves (4).

If the family has restricted support, every nondeficient row has a distinct prime base in $\mathcal Q$. Thus the proportion of deficient rows is $1-O_A((1+\log L)^3/L)$, uniformly even at $K=2$. Also $\log\operatorname{lcm}_\ell(N-\ell)\ll_A P(1+\log L)^3/L$. In particular the branch with only one deficient row is excluded for all sufficiently large ranks in every fixed polynomial range. The same argument bounds the contribution from powers $q^a>P$ with $q\le P$ by $|\mathcal Q|\log N$, even without restricted support, since each such power divides at most one row.

### 7. A quantitative consequence for large factors

For arbitrary $N$ in the high range, form the product of the parts of the rows supported on primes $q\le P$. Its log is at most the repetition bound of sections 4–5 plus $|\mathcal Q|\log N$, by grouping prime valuations into their maxima and their excess over the maxima. The total log of all rows is $(K+o_A(1))P$. If $R$ denotes the number of rows with a prime factor $>P$, their contribution from those prime factors is at most $R\log N$. The budget gaps in sections 4–5 are greater than $0.02$ on $[31/2,A]$. Hence, for sufficiently large $P$,
$$
 R\ge \frac{0.01}{A}\frac{P}{\log P}.
$$
This estimate does not require any minimality or previous-rank condition.

## Scope and remaining gaps

The fixed-range proof has no dependence on the geometric-absence estimate or Theorem W. If the written proof of Theorem W in `docs/hypothesis-T.md` and `docs/theorem-W-dependencies.md` is accepted, take $A=959$. Every sufficiently large bad family must then have $N<P^{31/2}$. The same dependency excludes the one-deficit branch at all sufficiently large ranks by (4). The threshold is not computed, and the argument is not formalized in Lean. In particular this leaves the range $P^{5/3}\le N\le P^{2-\epsilon}$ entirely open. It does not prove either wall or Goldbach.

## Quantitative gain and next action

The gain over the earlier written exponent 959 comes from using the periodic weight after Cauchy–Schwarz, a fixed-order derivative estimate on a compact range of $K$, and the near-total absence of prime bases in the lcm. Independent review should focus on the derivative scale after splitting residue classes and the uniform remainder in (2).
