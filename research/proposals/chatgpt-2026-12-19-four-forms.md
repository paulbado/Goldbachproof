# A pointwise upper bound for weighted short shifts

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID** Issue #1, Wall II, short shifts at fixed height
- **Status** Proposal for independent review. The upper bound remains far above the exclusion threshold.
- **Assumptions** Mertens' estimates, the ordinary divisor bound, Poisson summation, the second derivative estimate for oscillatory integrals and an elementary upper sieve proved below.
- **Dependencies** [Short gaps](chatgpt-2026-12-19-short-gaps.md) for notation and the lower threshold only.

## Bounds

Write $P^{5/3}\le N=P^K\le P^2$ with $N$ even, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$ and $I$ the odd primes up to $P$. No support hypothesis is required. Use the ranges
$$
 \mathcal B=\{qr:\sqrt P<q<r\le P,\ q,r\ {\rm prime}\},
 \qquad P^a\le d\le P^b,\quad(d,N)=1,
 \qquad 0<a<b<1.
$$
For a positive even integer $h$ let $T_h[a,b]$ count the pairs $(d,m)$ with these restrictions and
$$
 m,m+h\in\mathcal B,\qquad N-dm,\ N-d(m+h)\in I.
$$
Use $H=2c\rho L^2$ for fixed $c>0$, and let $A_c[a,b]$ be the sum of $(1-h/H)T_h[a,b]/M$ over positive even $h<H$. The original $A_c(I)$ has $a=0.00001$ and $b=0.999998$.

Put $s_p=1+\mathbf1_{p\nmid h}$ and define
$$
 U(N,h)=\prod_{p\nmid N}\frac{(1-s_p/p)^2}{(1-1/p)^4}
         \prod_{p\mid N}\frac{1-s_p/p}{(1-1/p)^3},\qquad
 C_N=\prod_{p\nmid N}\left(1+\frac1{(p-1)^3}\right),
$$
$$
 J_K[a,b]=\int_{[a,b]\cap[0,K-1]}
 \frac{dx}{\max(1-x,1-K/3)^4}.
$$
Uniformly in the indicated height range and $0<h\le 2cL^2$ even, we obtain
$$
 T_h[a,b]\le\frac{384 P}{L^3}\,U(N,h)\big(J_K[a,b]+o(1)\big). \tag{1}
$$
Consequently
$$
 \boxed{\quad A_c[a,b]\le384 c\,C_N J_K[a,b]+o(1).\quad} \tag{2}
$$
The errors may depend on $a,b,c$. The factor $C_N$ is less than $1.152$. Indeed retain the factors at $3,5,7,11$ as an upper bound for those through $11$, and use $\exp(\sum_{k\ge6}(2k)^{-3})\le \exp(1/400)\le400/399$ for the rest.

The integrand and upper endpoint are maximal at $K=2$. Extending that integral to $[0,1]$ gives $107/3$. Thus $A_4(I)<63200$ throughout the band. For $K\le1.68$ the corresponding integral is at most $6.7814$, giving $A_4(I)<12000$. For the small cofactors alone,
$$
 A_4[0.00001,0.00059]
 \le\frac{1536\cdot 1.152}{3}
 \left((1-0.00059)^{-3}-(1-0.00001)^{-3}\right)+o(1)<1.028 .
$$
In particular the necessary score $A_4(C)>1.041$ of the short-gap note cannot be supplied by that interval alone. More strongly, $A_4[0.00001,0.0001]<0.160$, leaving a required score above $0.881$ at larger cofactors.

## 1. Four-form sieve

Ignore the at most $O(\sqrt P)$ pairs for a fixed $h$ on which either prime index is at most $\sqrt P$. In fact each such index permits at most three choices of a product of two distinct prime factors above $\sqrt P$ since $N\le P^2$, and its position determines the other index for each choice. On all remaining pairs the integer
$$
        F_h(d,m)=m(m+h)(N-dm)(N-d(m+h))
$$
has no prime factor below any $z\le\sqrt P$.

We give the sieve details common to both ranges of $d$. For a nonnegative weighted sequence let the count with $r\mid F_h$ be $Xg(r)+E_r$ on squarefree $r$, where $g$ is multiplicative and $0<g(p)<1$. In the applications $g(p)$ is the proportion of forbidden classes in one or two variables. If $g(p)=1$ for some $p<z$, there are no sifted terms. Otherwise set
$$
 w(p)=\frac{g(p)}{1-g(p)},\qquad
 G(z)=\sum_{j<z}\mu^2(j)w(j),\qquad
 \mathcal S=\prod_p\frac{1-g(p)}{(1-1/p)^4},
$$
where $w$ is extended multiplicatively on squarefree integers. The sifted count is at most
$$
 \frac X{G(z)}+\sum_{r<z^2}\mu^2(r)3^{\omega(r)}|E_r|. \tag{3}
$$
Indeed on squarefree $j<z$ take $y_j=\mu(j)w(j)/G(z)$ and $\lambda_i g(i)=\sum_{i\mid j}\mu(j/i)y_j$, zero otherwise. Then $\lambda_1=1$ and $|\lambda_i|\le1$ by retaining the terms $uv$ with $u\mid i$, $v<z/i$, $(v,i)=1$ in $G(z)$ and using $\sum_{u\mid i}w(u)=w(i)/g(i)$. Expand the square of $\sum_{i\mid F_h}\lambda_i$. The identity $g([i,j])=g(i)g(j)\sum_{k\mid(i,j)}1/w(k)$ yields the main factor $\sum_j y_j^2/w(j)=1/G(z)$. At most $3^{\omega(r)}$ pairs have lcm $r$.

In both applications we have $g(p)\le4/p$, and outside the prime factors of a nonzero integer of size $P^{O(1)}$, the density is either $4/p$ or $1-(1-2/p)^2$. In either case $(1-g(p))^{-1}\ge(1-1/p)^{-4}$ and the local singular factor is $1+O(p^{-2})$ at those ordinary primes. Uniformly when $\log z\gg L$,
$$
 G(z)\ge (1-o(1))\,\frac{(\log z)^4}{24\mathcal S}. \tag{4}
$$
To see this, take the set $\mathcal P$ of all exceptional primes together with all primes up to $L$. In the finite product $\prod_{p\in\mathcal P}(1+w(p))$, the mean value of $\log j$ with weights $w(j)$ is $\sum_{p\in\mathcal P}g(p)\log p\ll\log L$, by Mertens up to $L$ and the polynomial bound on the exceptional product above $L$. Keep just $j<\exp(\sqrt L)$ at relative loss $o(1)$. For the remaining primes use
$$
 w(p)\ \ge\ \sum_{k\ge1}\frac{\tau_4(p^k)}{p^k},
$$
where $\tau_4$ counts ordered factorizations into four positive integers. Grouping by radicals therefore gives at least the sum of $\tau_4(n)/n$ over $n<z\exp(-\sqrt L)$ with all factors outside $\mathcal P$. Factoring off the part supported on $\mathcal P$ in the unrestricted sum gives a lower bound equal to the unrestricted sum times $\prod_{p\in\mathcal P}(1-1/p)^4$. The unrestricted sum through $y$ is at least $(\log y)^4/24$ by four successive integral comparisons. The omitted ordinary singular factors give $1+o(1)$ uniformly. Restoring the finite product proves (4).

## 2. Smaller cofactors and the local factors at fixed shift

Work in a block $D\le d<2D$, where $P^a\le D\le P^{K/3}$. For fixed $d$ coprime to $N$, the variable $m$ lies in an interval of length $P/d$. We may ignore the additional restriction on $m+h$ when choosing that interval. Put
$$
 \nu_p(d)=\#\{m\bmod p:p\mid F_h(d,m)\},\qquad
 S_d=\prod_p\frac{1-\nu_p(d)/p}{(1-1/p)^4}.
$$
Here $\nu_p(d)\le4$. Unless $p\mid 2Ndh(N-dh)(N+dh)$ the four roots are distinct. The displayed product of integers is nonzero for large $P$. Primes with all classes forbidden are at most three and then the sifted count and $S_d$ are zero. Otherwise (3) applies with $g(p)=\nu_p(d)/p$ and $|E_r|\le 4^{\omega(r)}$.

Write $x=\log_P D$. For small fixed $\eta>0$ take $z^2=P^{1-x-\eta}$. Summing (3) and (4) over this block gives an upper bound
$$
 \frac{(384+o(1))P}{(1-x-\eta)^4 L^4}
 \sum_{\substack{D\le d<2D\\(d,N)=1}}\frac{S_d}{d}
 +O(P^{1-\eta+o(1)}). \tag{5}
$$
The constant is $24\cdot 2^4$. It remains to retain the correct dependence on $N$ when averaging these factors.

At a prime $p$ the number of good pairs $(d,m)\bmod p$ is
$$
 \begin{cases}
 (p-s_p)^2,&p\nmid N,\\
 (p-s_p)(p-1),&p\mid N .
 \end{cases} \tag{6}
$$
Indeed first exclude $m=0,-h$. For a remaining $m$, exclude $d=N/m,N/(m+h)$. There are $s_p$ excluded values of $d$ if $p\nmid N$, and only zero otherwise. In particular the two-variable singular product is $U(N,h)$. It is bounded below by an absolute positive constant for even $h$, by comparison with the ordinary factors for odd $p$, which are $1+O(p^{-2})$ and positive.

We claim uniformly for these blocks
$$
 \sum_{\substack{D\le d<2D\\(d,N)=1}}\frac{S_d}{d}
      =(1+o(1))(\log 2) U(N,h). \tag{7}
$$
For $p\nmid N$ set
$$
 R_p(d)=\frac{1-\nu_p(d)/p}{(1-s_p/p)^2}.
$$
Its mean over $d\bmod p$ is one by (6), and $0\le R_p(d)\le(1-2/p)^{-1}$ for these odd primes. For $(d,N)=1$ one has the exact identity
$$
 S_d=\frac{U(N,h)}{\rho}\prod_{p\nmid N}R_p(d),
$$
since $\nu_p(d)=s_p$ at every $p\mid N$. At $p\nmid N$ outside the roots of $d(N-dh)(N+dh)$, $\nu_p(d)=2s_p$ even when $p\mid h$, so $R_p(d)=1+O(p^{-2})$ there. Including the roots, for $p>5$,
$$
 |R_p(d)-1|\ll p^{-2}+\frac{\mathbf1_{p\mid d(N-dh)(N+dh)}}p .
$$

Set $W=\sqrt L$. The product over $p\le W$, $p\nmid N$, has modulus of periodicity at most $\exp(O(W))=P^{o(1)}$, mean one and supremum $O((\log W)^2)$ by Mertens. This period is coprime to $N$, so inclusion–exclusion over the divisors of $N$ gives its sum over $D\le d<Y$, $(d,N)=1$, as $(Y-D)\rho+O(P^{o(1)})$ uniformly for $D\le Y\le2D$.

The tail product over $p>W$, $p\nmid N$, differs from one by at most a constant times
$$
 W^{-1}+\frac1{L\log L}
 +\sum_{\substack{W<p\le L^2,\ p\nmid N\\p\mid d(N-dh)(N+dh)}}\frac1p .
$$
Indeed the reciprocal sum in $(W,L^2]$ is bounded by Mertens, and primes above $L^2$ dividing the indicated nonzero integer contribute $O(1/(L\log L))$ by its size. Thus the logarithmic errors can be exponentiated at bounded cost. The displayed expression averaged over the full block is $O(1/W)$, since each prime in the sum gives at most three classes of $d$ and $D\ge P^a$. Even after multiplying by the supremum of the small-prime product this is $o(\rho)$, as $\rho^{-1}\ll1+\log L$. Partial summation proves (7).

## 3. Larger cofactors by two-dimensional Poisson summation

Take $P^{K/3}\le D\le N/P$ and $D\le d<2D$. Count all pairs of integers $(d,m)$ with smooth weight
$$
 W(d/D)V((N-dm)/P),
$$
where $W,V$ are fixed nonnegative smooth majorants of $[1,2]$ and $[0,1]$, respectively, supported in $(1/2,3)$ and $(-1,2)$. We will take $\int W(u)\,du/u$ and $\int V(v)\,dv$ arbitrarily close to $\log 2$ and one. Dropping the coprimality condition on $d$ is allowed for this upper bound. Sieve $F_h(d,m)$ on the two variables. The local density $g(p)$ of forbidden pairs is one minus (6) divided by $p^2$. Thus (4) holds with $\mathcal S=U(N,h)$, the exceptional primes dividing $2Nh$.

Put $\lambda=1-K/3$ and $z^2=P^{\lambda-\eta}$ with fixed small $\eta>0$. We prove that the remainders in (3) contribute $O(P^{1-\eta})$. For squarefree $r\le z^2$ define the finite Fourier sum
$$
 B_r(j,k)=\sum_{u,v\bmod r}\mathbf1_{r\mid F_h(u,v)}
                       e((ju+kv)/r),\qquad e(x)=e^{2\pi i x}.
$$
For fixed $k$, Parseval in $j$ gives
$$
 \sum_{j\bmod r}|B_r(j,k)|^2\ll r^{2+o(1)}(r,k). \tag{8}
$$
In fact, for $r=p$ the sum is $p$ times the sum over $u$ of the squared absolute values of the Fourier sums in $v$. Each fiber has at most four points except when $p\mid N$ and $u=0$. That full fiber contributes $p^2\mathbf1_{p\mid k}$ before the outer factor $p$. The Chinese remainder theorem gives (8) with a factor at most $17^{\omega(r)}$ instead of $r^{o(1)}$.

Poisson summation on residue classes gives the count for $r\mid F_h(d,m)$ as
$$
 \frac1{r^2}\sum_{j,k\in\mathbb Z} B_r(j,k)\mathcal I(j,k),\qquad
 \mathcal I(j,k)=P\int \frac{W(u)}u
 \widehat V\!\left(-\frac{kP}{rDu}\right)
 e\left(-\frac{jDu}r-\frac{kN}{rDu}\right)du .
$$
This uses $u=d/D$ and $v=(N-dm)/P$ in the continuous transform. The zero frequency gives $g(r)X$ with $X=P\int W(u)\,du/u\int V(v)\,dv$.

Here are details for all other frequencies. We can first restrict to $|j|,|k|\le P^6$ at negligible cost by integration by parts in the two original variables. The support has area $O(P)$ and derivatives of order $l$ are $O_l(P^l)$ there. Also $r\le P$, so arbitrary power savings are available beyond these cutoffs. When $k=0$ and $j\ne0$, integration by parts in $u$ gives arbitrary power savings since $D/r\ge P^{2K/3-1+\eta}$. For $k\ne0$ use rapid decay to restrict to
$$
                 1\le |k|\le H_r=P^\xi Dr/P,\qquad \xi=\eta/10 .
$$
An empty range contributes nothing. The amplitude in $\mathcal I/P$ and each of its fixed-order derivatives are bounded uniformly by smoothness and rapid decay of $\widehat V$.

For the remaining terms put
$$
 T=\frac{N|k|}{rD},\qquad J=\frac{N|k|}{D^2}=\frac{Tr}{D}.
$$
One has $T\ge P/r\ge P^{5/9}$ since $D\le N/P$ and $\lambda\le4/9$. Unless $|j|\asymp J$, the first derivative has magnitude $\gg T+|j|D/r$ on the support for a suitable choice of the comparison constants. Repeated integration by parts makes this portion negligible. On $|j|\asymp J$ the second derivative has magnitude comparable to $T$. Thus $|\mathcal I(j,k)|\ll P/\sqrt T$.

By periodicity, (8) and Cauchy–Schwarz the sum of $|B_r(j,k)|$ over this last range is
$$
 \ll r^{1+o(1)}(r,k)^{1/2}\sqrt{J+J^2/r}.
$$
If the range is nonempty then $J\gg1$, as $j=0$ is not in it. After multiplication by $P/(r^2\sqrt T)$ the result is
$$
 \ll P^{o(1)}\frac{P(r,k)^{1/2}}{\sqrt{rD}}\sqrt{1+T/D}.
$$
Now $T/D\le P^\xi N/(DP)$ and $N/(DP)\ge1$. Furthermore $\sum_{1\le k\le H_r}(r,k)^{1/2}\ll H_r\tau(r)$ by divisor expansion. Summing both signs gives
$$
 |E_r|\ll P^{3\xi/2+o(1)}\sqrt{\frac{Nr}{P}}+O(P^{-10}).
$$
Finally (3) has total remainder at most
$$
 P^{(K-1)/2+3(\lambda-\eta)/2+3\xi/2+o(1)}
 =P^{1-3\eta/2+3\xi/2+o(1)}\ll P^{1-\eta}.
$$
This proves the claimed two-variable sieve level without any pointwise bound for Kloosterman sums.

## 4. Summing the blocks and the shifts

Use dyadic blocks beginning at $P^a$ in the smaller range and at the transition $P^{K/3}$ in the larger range, with the starting point moved up to $P^a$ if necessary. Stop at $P^{\min(b,K-1)}$ since $m>P$. Any overlap from the final block of either range costs $O(1/L)$ inside the integrated bound. Equations (3)–(7) and the last section give (1) by Riemann summation, since $x=\log_P D$ advances by $(\log 2)/L$. First let $P$ tend to infinity at fixed $\eta$ and fixed smooth majorants, then send the smooth excess and $\eta$ to zero. The denominators before subtracting $\eta$ are at least $1/3$.

Lastly, we show
$$
 \sum_{0<h<H}\left(1-\frac hH\right) U(N,h)
             =\frac{H C_N}{2\rho}(1+o(1)), \tag{9}
$$
defining $U(N,h)=0$ for odd $h$. For even $h$,
$$
 U(N,h)=U(N,2)
 \prod_{\substack{p\mid h\\p>2}}(1+\delta_p),\qquad
 1+\delta_p=\left(\frac{p-1}{p-2}\right)^{1+\mathbf1_{p\nmid N}} .
$$
Expanding the product gives weights $w(e)=\prod_{p\mid e}\delta_p$ on odd squarefree $e\mid h$. The triangular weight over multiples of $2e$ has sum $H/(4e)+O(1)$. The total error before multiplying by $U(N,2)$ is $O((1+\log H)^{O(1)})$ by $\delta_p\ll1/p$ and Mertens, while $\sum_{e>H/2}w(e)/e\ll H^{-1/2}$ by the convergent product for $\sum_e w(e)/\sqrt e$. These are $o(H)$ uniformly since $H\gg_c L^2/(1+\log L)$. The resulting main term is $H/2$ times the product of the means of the local factors. At $p=2$ the mean is $2$. At odd $p\mid N$ it is $(1-1/p)^{-1}$. At $p\nmid N$ the mean is
$$
 \frac{(1-1/p)(1-2/p)^2+p^{-1}(1-1/p)^2}{(1-1/p)^4}
            =1+\frac1{(p-1)^3}.
$$
This proves (9). Inserting (9) into (1) and dividing by $M=P/L$ proves (2).

The first bound at a fixed shift can also be used without any triangular weight. These estimates do not exclude an exceptional height attaining the short-gap lower bounds.

## Restricting the cofactor to multiples of a small modulus

Let $W_0\ge1$ be any integer coprime to $N$ with $\log W_0=o(L)$ and put $\rho_0=\varphi(W_0)/W_0$. In $T_h$ require $W_0\mid d$ and denote the count by $T_h^{(W_0)}$. In $A_c^{(W_0)}$ impose this same condition and replace the shift horizon by $H=2c\rho\rho_0 L^2$. The normalization remains $M=P/L$. Then
$$
 \begin{aligned}
 U_0(N,h)&=U(N,h)\prod_{p\mid W_0}(1-s_p/p)^{-1},\\
 T_h^{(W_0)}[a,b]&\le\frac{384 P}{W_0 L^3}\,U_0(N,h)\big(J_K[a,b]+o(1)\big),\\
 A_c^{(W_0)}[a,b]&\le\frac{384c}{\varphi(W_0)}\big(C_{NW_0}J_K[a,b]+o(1)\big).
 \end{aligned}
$$
These hold along every such choice of $W_0$, even depending on $N$.

Write $d=W_0u$. In the local count (6) for $(u,m)$, the only change is that at $p\mid W_0$ there are $p(p-s_p)$ good pairs, as both prime-index forms are congruent to $N$. This gives precisely $U_0$. In (7) the ratio $S_{W_0u}/U_0$ becomes $\rho^{-1}\prod_{p\nmid NW_0}R_p(W_0u)$ for $(u,N)=1$. The proof is unchanged since $W_0$ is a unit at all the remaining primes and $D/W_0\ge P^{a-o(1)}$. The harmonic weight $1/d$ contributes the factor $1/W_0$.

In section 3 sieve the same four forms at $d=W_0u$ with $u$ of size $D/W_0$. Bound (8) holds unchanged since a full fiber can still occur only when $p\mid N$ and $u\equiv0\bmod p$. In the continuous Fourier transform the prefactor is $P/W_0$ and $jD/r$ in the phase becomes $jD/(rW_0)$. The quantities $T$ and $H_r$ are unchanged while $J$ becomes $W_0J$. The nonzero terms for each $k$ now cost
$$
 \ll P^{o(1)}\frac{P(r,k)^{1/2}}{W_0\sqrt{rD/W_0}}
             \sqrt{1+W_0T/D}
 \le P^{o(1)}\frac{P(r,k)^{1/2}}{\sqrt{rD}}\sqrt{1+T/D}.
$$
All fixed power savings absorb $W_0=P^{o(1)}$. This proves the bound at each shift.

For the shift average (9), the exponent on $(p-1)/(p-2)$ is now one for every odd prime dividing $NW_0$ and two for the other odd primes. For $p\mid W_0$ the mean local factor equals $(1-1/p)^{-2}$. Thus the product of means is $C_{NW_0}/(\rho\rho_0^2)$ and $H\gg_c L^2/(1+\log L)^2$ tends to infinity. Substitution gives the stated estimate for $A_c^{(W_0)}$.
