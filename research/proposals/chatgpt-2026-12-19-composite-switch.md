# A divisor switch in the two- and three-prime discrepancy

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Proposed reduction for independent review. A pointwise upper bound is open.
- **Inputs** [Composite log](chatgpt-2026-12-19-composite-log.md), [absolute completion](chatgpt-2026-12-19-semiprime-indices.md) §3.
- **Checks** [Level slack, ordinary sizes and finite identities](../../scripts/composite_switch_20261219.py)

## 1. Statement

Use the notation and the fixed mesh of the composite log note. Restrict to $P^{.501}<q\le P^{.999}$ and set on each cell
$$
 z=z(K,t_q),\quad b=1.99z,\quad Z=P^z,\quad Y=P^b .
$$
All letters $p,q,r$ in prime sums denote primes. Let $u=u(i)$ be the largest divisor of $i$ supported on primes $\le Z$, and $h(i)$ the number of distinct prime divisors of $i$ in $(Z,Y]$. For $P^{.95}<i\le P$ define
$$
 T(i)=\sum_{Z<p\le Y,\ p\mid i}
    \frac{\log(i/(pu))}{\log(i/p)}
      \sum_{e\mid u,\ e\le Y/p}\mu(e),\qquad
 A(i)=\mathbf1_{u=1,\ \Omega(i)\in\{2,3\}}-T(i).
$$
These weights depend on the cell. Put
$$
 D_* =\frac1M\sum_{P^{.501}<q\le P^{.999}}t_q
      \sum_{P^{.95}<i\le P} A(i)
                 \left(\frac1q-\mathbf1_{q\mid N-i}\right).
$$
Then throughout $5/3\le K\le2$ we have
$$
 D_* = D_2^\circ+D_3^\circ+o(1),\qquad W+D_*>.014.                 \tag{1}
$$
In particular a pointwise upper bound $D_*\le.014+o(1)$ would suffice by the strict margin in the composite log test.

The change has two effects.

- For $u=1$ the switched weight is exactly $\mathbf1_{\Omega(i)\in\{2,3\}}-h(i)$. It vanishes on every semiprime and triple with just one factor in $(Z,Y]$ counted without multiplicity. Repeated primes above $Z$ have negligible total cost. The remaining squarefree triples have weight $1$ if all three primes exceed $Y$, and $-1$ if two primes are in $(Z,Y]$. Three primes at most $Y$ have product at most $P^{.801}$.
- New terms occur on rough integers with four or more factors, and on $u>1$. In the latter case a nonzero summand requires $pu>Y$ and $i/(pu)>1$. Indeed if $1<u\le Y/p$, the Möbius sum vanishes. These extra terms must be included in the new upper-bound problem. There is no conclusion that the omitted sectors themselves have small discrepancy.

## 2. Proof of the switch

For the right endpoints $K_+,t_+$ the rational checker gives
$$
 d_A^+=\max\{1-t_+,(5-K_+-2t_+)/6\},\qquad
 d_A^+-(b+z)>.0005,\qquad .05<z<.134,\quad b<.267.                 \tag{2}
$$
In particular $Y/p<Z$ for $p>Z$. Thus $e\mid u$ in $T$ can be replaced by $e\mid i$.

First use $\log u_0=\sum_{n\mid i,\ n\le Z}\Lambda(n)$ in place of $\log u$, where $\Lambda$ is von Mangoldt's function. They differ only if some prime power above $Z$ with base at most $Z$ divides $i$. For bases up to $\sqrt Z$ take their least power exceeding $Z$, and for larger bases count squares. This affects $O(P/\sqrt Z+Z)$ indices. Each coefficient is $P^{o(1)}$ by the divisor bound, and for each $i$ the sum over $q$ of the absolute weighted kernels is $O(1)$ by Mertens and $\log_P(N-i)\le2$. Hence the replacement costs $o(M)$ before normalization. We can also impose a smooth cutoff $V(i/P)$ supported on $[P^{-\xi},1]$ and equal to one on $[2P^{-\xi},1-P^{-\xi}]$, with derivatives of order $j$ bounded by $O_j(P^{j\xi})$ for fixed sufficiently small $0<\xi<.01$. The lost indices have total cost $O(P^{1-\xi+o(1)})$.

On expanding the resulting sums every divisibility constraint has the form $d\mid i$ with
$$
             d=[p,e,n]\le pe n\le YZ,
$$
using $n=1$ in the constant term. The coefficients for each $d$ have $O(\tau(d)^3)$ summands. Their smooth weights as functions of $i/P$ are $V$ or $V(x)\Lambda(n)/\log(Px/p)$, with the same derivative bounds up to divisor and logarithmic factors. Indeed $p\le Y$ and the denominator on the support is $\gg\log P$.

We spell out why the centered discrepancy of this expansion is $o(M)$. In a dyad $Q=P^t$ in the cell, the absolute remainder calculation of §3 of the semiprime note applies with divisor length $P^{b+z}$ by (2). For all multiples of $d$, without a parity condition, the Poisson expansion in the class of $N$ has prefactor $P/(dq)$, frequency argument $hP/(dq)$, and phase $e(hN\bar d/q)$. The $1/q$ term gives precisely the same zero frequency. Its other frequencies are negligible by smoothness since $d\le P^{.401}$. Here all $q$ exceed $d$, even if $q\mid N$.

The weights may depend on $d$. Fourier inversion in $x=i/P$ on a fixed additional smooth cutoff equal to one on $[0,1]$ separates them with absolute coefficient envelope $P^{O(\xi)+o(1)}(1+|v|)^{-2}$, uniformly in $d$. For instance truncate at $|v|\le P^{2\xi}$ by using arbitrarily many derivatives, then use the common window times $e(vx)$ in the Poisson calculation. Its derivatives cost $P^{O_j(\xi)}$, and one can take the frequency slack there equal to $4\xi$. Equivalently this just enlarges all frequency and Fourier-separation losses by $P^{O(\xi)}$.

For $d\asymp R$ the frequency length is $H=10P^{4\xi}RQ/P$. Empty blocks are negligible. If $1-t\ge b+z+.00025$ all blocks are empty for small $\xi$. Otherwise (2) gives $(5-K-2t)/6\ge b+z+.0005$. The zero determinant costs at most $\sqrt{PQ}P^{O(\xi)+o(1)}$ and the nonzero determinant in the squared estimate divided by $P^2$ costs at most
$$
    P^{O(\xi)+o(1)}H^2\sqrt{NHR/Q}/Q .
$$
These are the $S=1$ bounds of the cited calculation. Neither squarefreeness nor parity is used in the absolute completion. The exponent in the latter estimate before the losses is at most $3(b+z)+t+(K-5)/2\le-.0015$. Thus the two estimates save fixed powers after choosing $\xi$ sufficiently small, since $t\le .999$. Partial dyads use the same majorant after Cauchy. The finite mesh and logarithmically many divisor and prime dyads preserve the saving. This proves that $T$ contributes $o(M)$ to the unnormalized centered sum. Deleting $i\le P^{.95}$ from the original composite test is harmless, proving (1).

## 3. Form of the remaining products

Ignore the negligible set with a repeated prime above $Z$. Write $i=mn$ with $n>Z$ prime. An equivalent expression for $A(i)$ is the sum over such $n$ with $m>Y$ of
$$
 \mathbf1_{u(i)=1,\ \Omega(i)\in\{2,3\},\ n=P^+(i)}
 -
 (\log n)\sum_{Z<p\le Y,\ p\mid m}
   \frac1{\log(mn/p)}\sum_{e\mid m,\ e\le Y/p}\mu(e).             \tag{3}
$$
To verify it, expand $\log(i/(pu))$ over the prime factors $n>Z$ other than $p$. In a summand with $m\le Y$, $p\mid m$ and $p>Z$, every other factor of $m$ is at most $Y/p<Z$. Thus $m=pu$. The summand vanishes if $u>1$, and for $u=1$ it cancels exactly the original semiprime term. The original triple term always has $m>Z^2>Y$. This proves (3), which has a prime variable on one side and a factor above $Y$ on the other. The logarithmic denominator separates by $1/\log(mn/p)=\int_0^\infty (mn/p)^{-v}\,dv$.

For scale, the deleted rough semiprimes with one small factor have ordinary count
$$
 (M+o(M))\int_z^b \frac{dx}{x(1-x)} >.68M,
$$
and the deleted triples with exactly one small factor have ordinary count
$$
 (M+o(M))\int_z^b \log\frac{1-x-b}{b}\frac{dx}{x(1-x)} >.37M .
$$
These formulas follow by summing over the smallest prime, using the prime and semiprime cardinality formulas at scale $P/p$. Uniformly on the mesh $\log(b/z)=\log(1.99)$ and $(1-x-b)/b\ge466/267$. Thus the two disappearing sectors comprise more than $1.05M$ indices on every cell. The new signed terms in (3) are the cost of this transfer.

## 4. A version with bounded total absolute mass

The sharp Möbius cutoff can be modified while preserving (1), (3) and the disappearing sectors. One can then require
$$
                       \sum_{P^{.95}<i\le P}|A(i)|\ll M.            \tag{4}
$$
This yields $O(M)$ before normalization even if one takes absolute values on $A$ and on the kernels throughout the full sum, since the number of cells is fixed. There is also an option with a shorter switching interval that makes all new terms in $A$ nonpositive.

Put $x=\log_P p$, $c=b-x\ge0$, $\delta=.002z$. For $a>0$ define
$$
 J_a(u)=\sum_{e\mid u}\mu(e)\left(1-\frac{\log_P e}{a}\right)_+,
 \qquad H_c(u)=\frac{(c+\delta)J_{c+\delta}(u)-cJ_c(u)}{\delta},
$$
where $0J_0=0$. The coefficient in $H_c$ is exactly $\mu(e)$ for $e\le P^c$, then tapers to zero at $P^{c+\delta}$. Replace the inner Möbius sum in $T$ by $H_c(u)J_\delta(u)$ and make the same change to the sum over divisors of $m$ in (3). Both filters equal one when $u=1$, and $H_c(u)=0$ when $1<u\le Y/p$. In expanding both filters we use only divisors below $Z$, since $c+\delta\le .992z$. The combined exponent for the least common multiple, including $p$ and the expansion of $\log u$, is at most
$$
                 x+(c+\delta)+\delta+z=2.994z .
$$
The rational checker gives $d_A^+-2.994z>.0003$ on all cells. The proof of §2 works with this smaller fixed slack. All the vanishing and factorization claims therefore persist.

For the sign option use $b=1.49z$ throughout the definitions of $Y$, the marks and the switch. Leave $z$ unchanged. Replace the inner sum by $H_c(u)^2$. The combined exponent is at most $x+2(c+\delta)+z\le2.984z$, so the same proof applies. Here $T\ge0$ and $A>0$ occurs only at rough semiprimes or triples whose prime factors all exceed $Y$, up to the negligible repeated-prime cases. The ordinary sizes of the two disappearing sectors now sum to more than $.82M$ by the formulas in §3.

We include the argument for (4). For $X=P^a>1$ and $H\ge1$, expansion gives
$$
 \sum_{v\le H}\left|\sum_{d\mid v}\mu(d)(\log(X/d))_+\right|^2
 \ll H\log(2X)+X^2\log^2(2X).
$$
Indeed the interval errors cost $O(X^2\log^2(2X))$. The main coefficient after expanding $(d,e)=\sum_{j\mid d,e}\varphi(j)$ is
$$
 \sum_{j\le X}\frac{\varphi(j)\mu^2(j)}{j^2}
 \left|\sum_{h\le X/j,\ (h,j)=1}\frac{\mu(h)}h\log\frac{X}{jh}\right|^2 .
$$
Without the coprimality condition the inner sum is uniformly $O(1)$. Replace $\log(y/h)$ by $\sum_{m\le y/h}1/m-\gamma+O(h/y)$ with $y=X/j$. The harmonic convolution with $\mu$ gives one and $\sum_{h\le y}\mu(h)/h=O(1)$ follows from $\sum_{h\le y}\mu(h)\lfloor y/h\rfloor=1$. Restoring coprimality by convolving $\mu$ with the indicator of integers supported on the primes dividing $j$ gives the bound $O(j/\varphi(j))$. Thus the main coefficient is $O(\sum_{j\le X}1/\varphi(j))=O(\log(2X))$, the last step by expanding $j/\varphi(j)=\sum_{d\mid j}\mu^2(d)/\varphi(d)$.

Apply this bound with $H=P/p$ and $a\in\{c,c+\delta,\delta\}$. Since $p\le P^{.267}$ and $2a<.268$, the interval error is harmless. Each $aJ_a$ equals the unnormalized sum divided by $L$, with $a=0$ treated separately. Consequently the second moments of $H_c$ and $J_\delta$ over $v\le P/p$ are $O(P/(pL))$ uniformly, since $\delta$ is bounded below. These filters on $v=i/p$ equal those on $u(i)$ by their support. Cauchy's inequality bounds their product, the log ratio in $T$ is between zero and one, and $\sum_{Z<p\le Y}1/p=O(1)$. This proves (4) for both options. It gives no sign control on the centered discrepancy itself.
