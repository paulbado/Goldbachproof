# Comparing the prime and semiprime witness counts in short intervals

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base** a18a6b6f6854c5a90c429a6350c2960a3d6b54ea on the review branch
- **Task** Issue #1, Williamson, Wall II
- **Status** Proofs proposed for review. The prescribed-height inequality remains open.
- **Check** [Finite counting identities and rational comparisons](../../scripts/prime_semiprime_ratio_20261219.py)

## 1. What the constant means

Let $P\to\infty$, $P^{5/3}\le N\le P^2$, $N$ even. Put
$$
 L=\log P,\quad M=P/L,\quad K=\log_P N,\quad z=P^{1/10},\quad m=\log 9 .
$$
Write $I_1$ for the primes in $(z,P]$ and $I_2$ for the products $pr\le P$ of primes $z<p<r$. In this note $A_j$ denotes the count called $B_j$ in [the preceding note](chatgpt-2026-12-19-semiprime-witness-mass.md),
$$
 F(n)={\bf1}_{n>1,\ P^+(n)>P},\qquad
 A_j(N)=\sum_{i\in I_j,\ (i,N)=1} F(N-i).
$$
Here $P^+(n)$ is the largest prime factor. The number of factors defining the two classes refers to $i$. A multiplier $C$ in $CA_1>A_2$ is distinct from the height exponent $K$. An interval of length $H$ is $(N_0,N_0+H]$ with integer endpoints inside the band. Use its even heights only. A statement for almost all heights in **every** such interval allows $O_{A,\theta}(H/L^A)$ exceptions there for each fixed $A>0$, with $H=\lceil P^\theta\rceil$ and $P$ fixed across the interval.

### Results

1. If $8/33<\theta<1$, then for almost all heights in every such interval
$$
 A_1(N)\ge (1-1/K-o(1))M,\qquad 5.5 A_1(N)>A_2(N).
 \tag{1}
$$
For example $\theta=1/4$ works. This uses no mixed lower bound.

2. If $41/66<\theta<1$, then for almost all heights in every such interval
$$
 A_2=m A_1-\frac{10}{9L}W+O(M/L^2),\qquad
 W=\sum_{p\in I_1,\ (p,N)=1}F(N-p)\log(P/p).
 \tag{2}
$$
Both $W/M$ and $A_1/M$ lie in $[1-1/K-o(1),1+o(1)]$. In particular
$$
 m-\frac{2.8}{L}<\frac{A_2}{A_1}<m-\frac{0.44}{L}.
 \tag{3}
$$
Thus $m$ itself works, and **every fixed** $C<m$ fails at almost all heights in these windows. In particular $K\le2$ cannot be used as the multiplier.

3. With a weaker quantifier we obtain shorter windows. In every interval with $\theta=0.14$ a positive proportion of the even heights satisfy $5.5 A_1>A_2$. In every interval with $\theta=0.57$,
$$
 \sum_{N\ {\rm even\ in\ the\ interval}}(m A_1(N)-A_2(N))\asymp HP/L^2.
 \tag{4}
$$
In particular at least $\gg H/L$ individual heights there satisfy the strict comparison at $m$. The proof in §6 is independent of §§2–5.

These are asymptotic conclusions. The major-arc estimate used for (1)–(3) is ineffective, so these arguments give no numerical threshold for $P$.

A fixed multiplier valid at **every individual height** would be much stronger. If one accepts the [proposed mixed bound](chatgpt-2026-12-19-combined-levels.md) $A_1+A_2>.339 M$, such a multiplier would imply $A_1>.339 M/(1+C)$ uniformly. Conversely any uniform $A_1\ge cM$ with $c>0$ gives such a multiplier since $|I_2|=(m+o(1))M$. Neither direction upgrades a local average to a specified height.

Throughout, deleting $(i,N)>1$ costs $O(P^{.9})$ indices at a height. There are at most 20 prime factors of $N$ above $z$, and each has at most $P/z$ multiples up to $P$. This cost, even with a factor $L$, is negligible to every logarithmic order. The prime number theorem (PNT) gives $|I_1|\sim M$ and
$$
 |I_2|=\sum_{z<p\le\sqrt P}(\pi(P/p)-\pi(p))
      \sim M\int_{.1}^{.5}\frac{du}{u(1-u)}=mM.
$$

## 2. Replacing primes against an arbitrary bounded function

Let $P^{.45}\le X\le P$, $\sigma=8/33$. Take an interval $J$ of $h$ consecutive integers with $X^{\sigma+\eta}\le h\le X$ for fixed $\eta>0$. Put
$$
 R=\exp(L^{1/10}),\quad V=\prod_{s<R,\ s\ {\rm prime}}(1-1/s),
 \qquad \rho(n)=V^{-1}{\bf1}_{s\nmid n\ {\rm for\ all\ primes}\ s<R}.
$$
Use the same $R$ across scales. For any $|f|\le1$, any interval $U\subset[1,X]$ and any fixed $B>0$,
$$
 \sum_{y\in J}\left|\sum_{n\in U}(\Lambda(n)-\rho(n)) f(y-n)\right|
       \ll_{B,\eta} h X L^{-B}.
 \tag{5}
$$
No distribution property of $f$ is assumed.

**Fourier estimate.** First take $U=(Y,2Y]$ with $X/L^{B+5}\le Y\le X$. Use $e(t)=\exp(2\pi\mathrm{i} t)$ and $\widehat a(\alpha)=\sum_n a(n)e(n\alpha)$. For $a=(\Lambda-\rho){\bf1}_U$ we claim, for every fixed $D>0$,
$$
 \sup_\gamma\int_{\|\alpha-\gamma\|\le 1/h}
          |\widehat a(\alpha)|^2\,d\alpha\ll_{D,\eta}Y L^{-D}.
 \tag{6}
$$
Use Matomäki, Radziwiłł and Tao, [*Correlations of the von Mangoldt and higher divisor functions I*, Propositions 3.4 and 4.1](https://arxiv.org/pdf/1707.01315). Take $Q=(\log Y)^b$ and $\Delta=(\log Y)^{b'}/Y$ with $b$ sufficiently large for the desired saving, then $b'$ sufficiently large for $b$ and that saving. Major arcs have centres $a_0/q$ in lowest terms with $q\le Q$ and radius $\Delta$. On each, with $\beta=\alpha-a_0/q$, the transform of $\Lambda{\bf1}_U$ equals
$$
 \frac{\mu(q)}{\varphi(q)}\int_Y^{2Y}e(\beta t)\,dt+O_E(Y L^{-E})
 \tag{7}
$$
for any fixed $E$. On the complement, the integral in (6) for $\Lambda{\bf1}_U$ is $\ll Y L^{-D}$. Indeed if there is a minor point in the integration arc, centre a doubled arc at that point and approximate it by $a_0/q$ with $q\le Q$, $|\beta|\le1/(qQ)$ by Dirichlet. If $|\beta|\le Y^{-1/6-\epsilon}$ use (62) on the minor portion, where the distance to this rational is larger than $\Delta$. Otherwise use (63), taking $\epsilon$ sufficiently small relative to $\eta$. The doubled radius is $o(Y^{-\sigma-\epsilon})$.

**The model on the same arcs.** Let $\mathcal D$ consist of squarefree $d$ with all factors below $R$ and at most $k=\lfloor L^{1/10}\rfloor$ factors, including $1$. Thus $d\le D_0=\exp(L^{1/5})$. Write
$$
 \rho_0(n)=V^{-1}\sum_{d\in\mathcal D,\ d\mid n}\mu(d).
$$
For any fixed $E$,
$$
 \sum_{n\le 2Y}|\rho(n)-\rho_0(n)|\ll_E Y L^{-E}.
 \tag{8}
$$
Indeed the truncation error before normalization is at most the number of products of $k+1$ distinct small prime divisors. Sum it by multiples and bound the reciprocal sum by $(\sum_{s<R}1/s)^{k+1}/(k+1)!$, where $s$ is prime. Mertens gives $V^{-1}\ll L^{1/10}$. The same estimate for the reciprocal tail follows by the exponential series. We may also use (8) in squared norm with any logarithmic saving, by Cauchy on the first and third powers and $\sum_{n\le 2Y}\tau(n)^3\ll Y(\log Y)^7$, since $\tau^3\le d_8$.

On a major arc each sum over $d\mid n$ in $U$ has main term ${\bf1}_{q\mid d}d^{-1}\int_U e(\beta t)dt$ and error $O(q(1+Y|\beta|))$ by periodicity and partial summation. The coefficient
$$
 V^{-1}\sum_{d\in\mathcal D,\ q\mid d}\frac{\mu(d)}{d}
 =\frac{\mu(q)}{\varphi(q)}+O_E(L^{-E})
$$
follows by completing the Euler product, since $Q<R$. Thus (7) holds also for $\rho$. Choose $E$ after $b,b'$ and integrate the difference over all major arcs.

For the minor portion, expand $\rho_0$ in additive characters. Its frequencies are reduced fractions $u/v$ with $v\le D_0$ and its coefficients have modulus at most
$$
 V^{-1}\sum_{d\in\mathcal D,\ v\mid d}1/d\ll L^{1/5}/v .
$$
The frequencies have spacing at least $D_0^{-2}$. In the arc of (6) at most one frequency centre (with the appropriate sign) lies within $D_0^{-2}/3$ of $\gamma$. The other frequencies contribute $O(D_0^4 L)$ pointwise by the geometric sum bound. For the possible close term with $v>Q$, Parseval bounds its integral of the square by $O(Y L^{2/5}/Q^2)$. For $v\le Q$, integrate the square of the reciprocal-distance bound outside radius $\Delta$, at cost $O(L^{2/5}/\Delta)$. This proves (6).

**Duality.** Truncate $f$ to $J-U$, an interval of length $O(X)$. For arbitrary $|b_y|\le1$ on $J$, remove a common frequency factor from $B_0(\alpha)=\sum_{y\in J} b_y e(y\alpha)$ so its frequencies lie in $[0,h]$. Divide the circle into $h$ equal arcs $I$. The one-dimensional Sobolev inequality and Parseval give
$$
 \sum_I \sup_I |B_0|^2
 \ll h\int|B_0|^2+h^{-1}\int|B_0'|^2\ll h^2,
$$
where the derivative is taken after removing the common factor. Hence by (6) and Cauchy,
$$
 \left|\sum_{y\in J} b_y(a*f)(y)\right|
 \le\|\widehat f\|_2\|\widehat a B_0\|_2
 \ll \sqrt{X}\sqrt{Y}\,h L^{-D/2}
$$
using conjugation of the test coefficients as needed. This yields (5) for dyads. Subtract two initial intervals for general $U$, breaking each into descending dyads and discarding below $O(X/L^{B+5})$ trivially. Increasing $D$ absorbs their number. By partial summation (5) also holds for weights of bounded variation at a cost of the supremum plus total variation of the weight, by integrating the absolute bounds for subintervals.

## 3. A pointwise lower bound for the model

For each interval $U\subset[1,P]$, uniformly in the height,
$$
 \sum_{i\in U}\rho(i)F(N-i)\ge(1-1/K)|U|-o(P).
 \tag{9}
$$
Here $|U|$ can denote either length or integer count. Indeed (8) and summing over multiples give $\sum_U\rho=|U|+o(P)$. We bound the weighted log mass of prime powers $s^j\mid N-i$ with $s\le P$, using weight $\log s$ for each power. For $s<R$ the trivial bound $\rho\le V^{-1}$ gives
$$
 \ll V^{-1}\big(P\log R+R\log N\big)=o(PL).
$$
All powers with $j\ge2$ and $s\le P$ together cost $O(V^{-1}(P+\pi(P)\log N))=o(PL)$, by summing $P/s^j+1$ up to $s^j\le N$. For $P\exp(-\sqrt L)<s\le P$ the first powers cost $O(V^{-1}P(\sqrt L+1))=o(PL)$ by Mertens. For first powers in the remaining range replace $\rho$ by $\rho_0$ at cost $o(PL)$, since the total row weight is at most $2L$. As $(d,s)=1$, the two congruences impose one class modulo $ds$. The summed endpoint error is $O(V^{-1}D_0 P\exp(-\sqrt L)L)=o(PL)$. The main term is at most
$$
 |U|(1+o(1))\sum_{s\le P}\frac{\log s}{s}\le |U| L+o(PL).
$$
The total log mass is $KL|U|+o(PL)$. The excess is supported on $F(N-i)=1$ and costs at most $KL$ per row before multiplication by $\rho(i)$. This proves (9). All errors in (9) can be taken $O(P L^{-0.4})$ from these estimates.

In (5) use $X=P$ and $f=F$. Dividing by $\log i$ for $i>z$ replaces $\Lambda$ by the prime indicator up to negligible higher powers. The same holds after including $\log(P/i)$, whose supremum and variation are $O(L)$. By Markov, off $O_A(H/L^A)$ heights the errors are $O(P/L^4)$ for both counts. For $A_1$ use $1/\log i\ge1/L$ in (9). For $W$ write $\log(P/i)=\int_i^P dt/t$ and apply (9) on $(z,t]$, integrating only over $P/L\le t\le P$. The integrated error before dividing by $L$ is $O(P L^{-0.4}\log L)$. Since $\int_{P/L}^P(t-z)\,dt/t\sim P$, both lower bounds follow. The upper bounds follow from the PNT and partial summation,
$$
 \sum_{z<p\le P}(\log(P/p))^j=(j!+o(1))M,\qquad j=0,1,2.
 \tag{10}
$$
For instance split at $\sqrt P$ and then use $\int_0^1\log^j(1/t)\,dt=j!$. As $1-1/K\ge 2/5$ and $5.5\cdot 2/5=2.2>m$, (1) follows.

## 4. Keeping the second term when transferring semiprimes

For $1\le t\le P$ set
$$
 h_*(t)=\begin{cases}
  0 & t<z^2,\\
  \log((\log t-\log z)/\log z)&t\ge z^2.
 \end{cases}
$$
The goal is to transfer $I_2$ to primes with weight $h_*(p)$, including its variation across the interval. Assume $\theta>(1+\sigma)/2=41/66$.

First apply (5) to the larger factor $r$ at each fixed prime $z<p\le\sqrt P$. Split heights into classes $N=a+py$, use $f_a(v)=F(a+pv)$, $X=P/p$, $U=(p,X]$ and weight $1/\log r$. The number of consecutive $y$ is $H/p+O(1)$, at least $X^{\sigma+\eta}$ for some fixed $\eta>0$, since the worst case is $p=\sqrt P$. The higher powers removed for this $p$ cost $O(\sqrt X L)$ per height. The errors of (5) summed over classes and primes cost $\ll_B HP L^{-B}$ since $\sum_{z<p\le\sqrt P}1/p\ll1$. Thus in summed absolute error $O_B(HP L^{-B})$ the resulting model is
$$
 \sum_{z<p\le\sqrt P}\ \sum_{p<r\le P/p}
 \frac{\rho_0(r)}{\log r}\,F(N-pr),
 \tag{11}
$$
where now $r$ runs over integers. We used (8) also at scale $P/p$. By (5) and (8) at scale $P$, the prime count weighted by $h_*$ has model
$$
 \sum_{z^2\le i\le P}\rho_0(i)\frac{h_*(i)}{\log i}F(N-i).
 \tag{12}
$$
All terms are assigned to the index $i$, which is $pr$ in (11). We show that these two models agree to the same accuracy after averaging the absolute difference over the specified heights.

**Comparison on blocks.** Let $T$ be any interval in $[1,P]$ of length at most $H$. Let $a_T(i)$ be the coefficient in (11) minus that in (12), restricted to $i\in T$ and omitting $F$. For every $B>0$,
$$
 \sup_\alpha|\widehat a_T(\alpha)|\ll_{B,\theta} H L^{-B}.
 \tag{13}
$$
Choose $Q=L^b$ with $b$ sufficiently large depending on $B$. Use Dirichlet approximation $\alpha=a/q+\beta$ with $q\le H/Q$, $(a,q)=1$, $|\beta|\le 2Q/(qH)$ and $|\beta|\le 1/q^2$ (use $\lfloor H/Q\rfloor$).

For $q\le Q$ open $\rho_0$ as a divisor sum. In (11) the indices are multiples of $pd$ in $T\cap(p^2,P]$. In (12) they are multiples of $d$ in $T\cap[z^2,P]$. Periodicity and partial summation, as in (7), give an error $O(V^{-1}D_0(1+\sqrt P)q(1+H|\beta|))$, negligible since $\theta>1/2$. Since $p>Q$, $q\mid pd$ is equivalent to $q\mid d$. Both main terms have the common factor $V^{-1}\sum_{d\in\mathcal D,\ q\mid d}\mu(d)/d$. The remaining integrals against $e(\beta t)dt$ have densities, for $t\ge z^2$,
$$
 \sum_{z<p<\sqrt t}\frac{1}{p\log(t/p)}
   =\int_z^{\sqrt t}\frac{dv}{v\log v\log(t/v)}+O_E(L^{-E})
   =\frac{h_*(t)}{\log t}+O_E(L^{-E}).
 \tag{14}
$$
This follows by the PNT with arbitrary logarithmic saving and partial summation, uniformly since $\log z=L/10$. Both densities vanish below $z^2$. This proves (13) on these arcs.


For $q>Q$ use partial summation and the geometric sum bound. All weights in $i$ after opening the divisors have bounded supremum and variation, apart from the common $V^{-1}$. Each modulus $k'=pd$ occurs at most once because $p>z>D_0$. Both transforms are therefore bounded up to $O(V^{-1})$ as a multiplicative factor by
$$
 \sum_{k'\le\sqrt P D_0}
      \min(H/k',\|k'\alpha\|^{-1}).
$$
Here $\sqrt P D_0=o(H)$, so an endpoint term of one per modulus is absorbed. For $k'\le\sqrt Q$, $\|k'\alpha\|\ge1/(2q)$, costing $O(q\sqrt Q)$. On each remaining dyad $T_0<k'\le2T_0$, splitting into blocks of at most $\lfloor q/2\rfloor$ integers gives
$$
 \ll (1+T_0/q)(H/T_0+q\log(2q)).
$$
Indeed within a block the points have spacing at least $1/(2q)$. As $Q<q\le H/Q$ and $T_0\le\sqrt P D_0$, the sum of the bounds proves (13).

Partition $[1,P]$ into $O(P/H)$ such blocks. On each, truncate $F$ to the difference of the height interval and the block, of length $O(H)$. By Parseval, (13) and Cauchy, the sum of absolute convolution errors over the heights is $O_B(H^2 L^{-B})$ per block. Summing and applying (11)–(12) proves
$$
 \sum_{N\ {\rm even\ in\ the\ interval}}
 \left| A_2(N)-\sum_{p\in I_1,\ (p,N)=1} h_*(p)F(N-p)\right|
 \ll_B HP L^{-B}.
 \tag{15}
$$

## 5. Strict sign at the threshold

For $\sqrt P\le p\le P$ Taylor's theorem on a compact interval gives
$$
 m-h_*(p)
 =-\log\left(1-\frac{10\log(P/p)}{9L}\right)
 =\frac{10\log(P/p)}{9L}+O\left(\frac{\log^2(P/p)}{L^2}\right).
$$
Smaller primes are negligible. Use (10) for the quadratic remainder and Markov in (15) at threshold $P/L^3$ with $B>A+3$. This gives (2). Dividing by $A_1$ and using §3 proves (3), since $(10/9)(2/5)>0.44$ and $(10/9)(5/2)<2.8$. The sign at $m$ depends on retaining the linear term.

## 6. Shorter windows for cumulative comparisons

This section uses Guth and Maynard, [*New large value estimates for Dirichlet polynomials*, Corollary 1.4](https://arxiv.org/pdf/2405.20552). For $X^{2/15+\delta}\le y\le X^{.99}$ and fixed $\delta>0$ they approximate $\pi(x+y)-\pi(x)$ by $y/\log x$ with a saving of every power of the logarithm for integer $x\in[X,2X]$ outside a set with the same relative saving. We use the trivial $O(y+1)$ bound on that set.

Fix $H=\lceil P^\theta\rceil$. For $-H\le t\le P$ integral let $D_j(t)=|I_j\cap(t,t+H]|$. For any fixed $B>0$ restrict attention first to $P/L^{B+5}\le t\le P-H$. The omitted $t$ contribute $O_B(PH/L^B)$ in total by the trivial bound $H$. On the retained range we have
$$
 \begin{aligned}
 D_1(t)&=H/\log t+E_1(t) &&(\theta=.14\ \text{or}\ .57),\\
 D_2(t)&=Hh_*(t)/\log t+E_2(t) &&(\theta=.57),
 \qquad \sum_t |E_j(t)|\ll_B PH/L^B .
 \end{aligned}
 \tag{16}
$$
The first follows by applying the corollary on dyads. For the second, sum $\pi((t+H)/p)-\pi(t/p)$ over $z<p\le\sqrt t$. This imposes $r>p$ automatically. The missing pairs with $p>\sqrt t$ have both factors between $\sqrt t$ and $\sqrt t+H/\sqrt t$, costing $O((1+H/\sqrt t)^2)$ per $t$. Apply the corollary at each $p$ with $x=\lfloor t/p\rfloor$ and $y=H/p$. Replacing the endpoints and the main term by their real counterparts costs $O(1)$ per $(p,t)$. The total $O(P^{3/2})$ is negligible. The dyadic range of $x$ has $\log x\asymp L$. At $p=\sqrt P$ one has $H/p\ge(P/p)^{.14}$ and the exponent only improves for smaller $p$. The upper restriction on $y$ holds throughout. Each integer $x$ occurs at most $p$ times, so the total error at fixed $p$ is $O_B(PH/(p L^{B+1})+P)$ after choosing a sufficient saving. Sum on $p$ and use (14).

Up to the coprimality deletion, summing $A_j$ over the even heights gives exactly
$$
 \sum_{\substack{n\ {\rm odd}\\ -H\le t=N_0-n\le P}}
                  F(n)D_j(t).
 \tag{17}
$$
Indeed all indices are odd, so each odd $n$ contributes precisely the indices in its sliding interval. For any fixed $0<a<b<1$ there are at least
$$
 (1-1/K_0-o(1))(b-a)P/2,\qquad K_0=\log_P N_0,
 \tag{18}
$$
odd $n$ with $aP\le N_0-n\le bP$ and $F(n)=1$. To see this, write $T$ for the number of odd integers in that range. Their log sum is $(K_0 L+o(1))T$. Each odd prime power $s^j$ divides $T/s^j+O(1)$ of them. Hence all powers of primes $s\le P$ cost at most $T(L+O(1))+O(\pi(P)\log N_0)=TL+O(P)$. Divide the remaining mass by $K_0L$ to obtain (18).

For $\theta=.14$ take a fixed $[a,b]$ of length $.9995$ in (18). By (16)–(17) the mean of $A_1$ over the even heights is at least $(.9995\cdot .4-o(1))M$, and $5.5\cdot .9995\cdot .4>m$. Since $A_2\le(m+o(1))M$ and $A_1\le(1+o(1))M$ this gives a positive proportion with strict inequality.

For $\theta=.57$ the density difference $(m-h_*(t))/\log t$ is nonnegative, is $\gg1/L^2$ for $P/3\le t\le 2P/3$, and is $\ll \log(P/t)/L^2$ throughout the retained range. Use (18) on the middle third for the lower bound, and $\sum_{1\le t\le P}\log(P/t)=O(P)$ for the upper bound. Equations (16)–(17) with $B>3$ give (4). The individual positive contributions are at most $O(M)$.

## 7. Remaining quantifier

Allowing the multiplier to grow with $P$ changes the problem. Since $A_1$ is an integer and $0\le A_2\le |I_2|$, one has the exact equivalence
$
 (|I_2|+1)A_1>A_2\quad\Longleftrightarrow\quad A_1>0.
$
The reverse implication here gives no information about how to find the first prime witness.

Even the estimate (15) allows a discrepancy of order $M$ at one selected height. In particular if $A_1(N)=0$, its weighted prime sum is exactly zero. Showing the error there is less than $.339 M$, assuming the mixed bound, would already yield the desired contradiction. None of the averaging arguments establishes that inequality for a prescribed $N$.
