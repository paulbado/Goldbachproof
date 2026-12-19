# A signed excess on products crossing the absolute level

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Proposed reduction for review. Exclusion at a prescribed height remains open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §§2–3, [rough-index recurrence](chatgpt-2026-12-19-large-factor-indices.md) §3 and the classical linear sieve.
- **Checks** [Integer bounds and finite divisor identities](../../scripts/rough_crossing_20261219.py)

## 1. A signed test with no prime or semiprime term

Write $N=P^K$ even, $5/3\le K\le2$, $L=\log P$, $M=P/L$, and $t_q=\log_P q$ with $q$ always prime. For $1/2<t\le1$ round $K$ and $t$ up to right endpoints of cells of widths $1/3000$ and $1/10000$, using the first cell at $K=5/3$. Put
$$
 d=\max(1-t_+,(5-K_+-2t_+)/6),\quad
 y=.9999d,\quad z=d/200000,\quad Y=P^y,\quad Z=P^z .
$$
These are fixed within each cell. With $P^-(1)=\infty$, define
$$
 A(i)=\mathbf1_{P^-(i)>Z}\sum_{e\mid i,\ e\le Y}\mu(e),\qquad
 F(i)=\mathbf1_{P^-(i)>Y}-A(i).
$$
The following quantities are normalized log masses. In $H$ the weights use the cell of $t_q$.
$$
 W=\frac1M\sum_{\ell\le P,\ \ell\text{ odd prime}}\sum_{q>P,\ q\mid N-\ell}t_q,
 \quad
 H=\frac1M\sum_{\sqrt P<q\le P} t_q
     \sum_{P^{.99999}<i\le P}F(i)
                  \left(\mathbf1_{q\mid N-i}-\frac1q\right).
$$
**Proposition.** At every height in the band for all sufficiently large $P$,
$$
                        W+H>.260 .                                  \tag{1}
$$
There is a strict limiting margin. Thus $H\le.260+o(1)$ would exclude restricted support. The weight $F$ has both signs. It vanishes on all prime and semiprime indices in this sum. The input for the distribution of small divisors uses absolute completion only.

Indeed for $P^-(i)>Z$, $F(i)$ is the sum of $\mu(e)$ over divisors $e>Y$ of $i$ supported on primes at most $Y$. Such divisors require at least two distinct primes. Since $Y^2\le P^{.9999}<i$, no semiprime occurs. For exactly three prime factors the weight is nonnegative. With two distinct factors up to $Y$ the only possible contribution is the product of the two. With three distinct factors all up to $Y$, each pair product exceeds $Y$, and the weight is $3-1=2$.

A bounded factorization of the sum is
$$
 F(i)=\sum_{i=eb}\mu(e)
     \mathbf1_{Y<e\le Y^2,\ P^+(e)\le Y,\ P^-(e)>Z,
               \ e/P^-(e)\le Y,\ P^-(b)\ge P^-(e)}.                 \tag{2}
$$
To see this, list the distinct primes of each squarefree contributing divisor in decreasing order. Let $e$ be the first partial product exceeding $Y$. Subsequent choices are arbitrary among smaller primes dividing $i$, so their signed sum vanishes unless there is no such smaller prime. This gives (2), including repeated primes of $i$. In particular $e>P^{.166}$ and $b>P^{.00009}$. The bound $|F|\le1+2^{1200000}$ on its support is sufficient for the asymptotic argument.

### Balanced form of (2)

Put $X=P^{.166}$, so $X<Y$. With $P^+(1)=1$ we have
$$
 F(i)=\sum_{ac=i,\ X<a\le\sqrt P}\mu(a)
             \big(\mathbf1_{\mathcal U}(a,c)-\mathbf1_{\mathcal V}(a,c)\big)
$$
where
$$
 \begin{aligned}
 \mathcal U:&\quad a>Y,\quad P^+(a)\le Y,\quad P^-(a)>Z,\quad
           a/P^-(a)\le X,\quad P^-(c)\ge P^-(a),\\
 \mathcal V:&\quad a\le Y,\quad
           \max(Z,Y/a)<P^-(c)<P^-(a).
 \end{aligned}
$$
Indeed in a nonzero term of (2) set $r=P^-(e)$ and $g=e/r$. If $g\le X$ use $a=e,c=b$. Since $e$ is squarefree with at least two factors, $r\le g$, giving $a\le X^2$. If $g>X$ use $a=g,c=rb$. Then $r=P^-(c)<P^-(a)$ and $\mu(e)=-\mu(a)$. Conversely in $\mathcal V$, $r=P^-(c)$ determines $e=ar$ and $b=c/r$ uniquely, including the case where $r$ divides $b$. Thus $P^{.166}<a\le P^{.5}$ and $P^{.49999}<c<P^{.834}$, with only a condition on the least prime of $c$ beyond the product constraint.

## 2. The centering step

On each dyad $Q<q\le2Q$ within the cell, first keep $Q\le P^{1-\tau}$ for fixed $\tau>0$. For each squarefree $e\le Y$ with $P^-(e)>Z$ consider the integers $m$ with $em\le P$ and $P^-(m)>Z$. The two counts, one requiring $em\equiv N\bmod q$ and the other weighted by $1/q$ without the congruence, have the same unsifted density $P/(eq)$ and local sieve densities $1/a$ on squarefree $a$ supported on primes at most $Z$. Sum each with weight $\log q$ over the prime dyad.

Use the upper and lower linear sieve at level $P^{d-\eta}/e$ with fixed $0<\eta<.0001/6$. The expected main terms have spread, at the limiting level and after Mertens,
$$
 \frac{P}{eL}\sum_{q\text{ in dyad}}\frac{\log q}{q}
       \frac{2\rho(s-1)}{d-\log_P e},\qquad
 s=\frac{d-\log_P e}{z}\ge20 ,
$$
where $\rho$ is Dickman's function, equal to one through argument one and satisfying $x\rho'(x)=-\rho(x-1)$ for $x>1$. Indeed $s(F_{\rm lin}(s)-f_{\rm lin}(s))=2e^\gamma\rho(s-1)$ by the delay equations and the initial range $1\le s\le2$. Take $P\to\infty$ before $\eta\downarrow0$. The range of $s$ is fixed and compact. The relevant bound is the spread of the two envelopes since both counts have the same main term and both lie between the same two bounds up to their remainders.

Here are details for the total remainders. One can work with a common smooth cutoff in $i/P$ supported in $(0,1)$ and equal to one on $[2P^{-\xi},1-2P^{-\xi}]$, with derivatives $O_j(P^{j\xi})$ for fixed small $\xi>0$. Removing the ends costs $o(M)$ after normalization of the logs by $L$ and summing the dyads, since $\sum_{e\mid i,e\le Y}|\mu(e)|\le P^{o(1)}$ and $\sum_{q\le P}t_q(\mathbf1_{q\mid N-i}+1/q)=O(1)$ per index $1\le i\le P$. For the reference term only the zero frequency is relevant, with negligible error for $ea\le P^{d-\eta}$. For the congruence counts we take absolute values of the individual errors in $e,a$ after summing over $q$. Their combined divisor $ea$ has a unique split at $Z$. Therefore the sum of these absolute errors is bounded by the absolute remainder of §3 of the semiprime note, using coefficients of modulus at most one on divisors through $P^{d-\eta}$. In that calculation use all multiples in place of odd multiples by replacing $N/2$ by $N$ in the phase, deleting the parity sign and using $P/(eaq)$ for the Poisson prefactor. The smooth cutoff costs $P^{O(\xi)}$ by increasing the frequency slack to $4\xi$. All these changes preserve the power saving for $\xi$ small compared with $\eta,\tau$. Partial dyads use the same Cauchy majorant. In particular this step is uniform in the height although $e$ varies.

We have
$$
 \sum_{e\le Y,\ P^-(e)>Z}\frac{\mu^2(e)}e
 \le \prod_{Z<p\le Y}(1+1/p)=(1+o(1))\frac{y}{z}=199980+o(1).
$$
Since $\rho(v)=v^{-1}\int_{v-1}^v\rho(w)\,dw$ for $v\ge1$, $\rho(19)\le1/19!$. Thus after summing the dyads, the normalized absolute discrepancy of $A$ is at most
$$
         \frac{2\cdot199980\cdot10000\cdot6}{19!}+o(1)<10^{-6}.
$$
This uses $1/(d-y)\le60000$ and $\sum_{\sqrt P<q\le P}t_q/q=1/2+o(1)<1$. For the missing terminal strip first bound $|A|$ by a fixed constant times the indicator of $P^-(i)>P^{1/1200000}$. The terminal calculation in §3 of the semiprime note applies with Selberg cutoff $P^{1/2000000}$ in place of $P^{.025}$. Only a smaller divisor range is needed, the denominator is still $\gg L^2$ and the resulting cost is $O(\tau)+o(1)$ in normalized units. The same estimate for the reference follows by the ordinary rough count. Send $\tau$ to zero at the end.

## 3. Ordinary count and constants

All odd prime indices exceeding $\sqrt P$ pass the $Y$ cutoff. Those below it cost $o(M)$ in total logarithmic weight. The prime contribution through $\sqrt P$ in the divisor variable, including all higher-power corrections, is $(1/2+o(1))M$ by §2 of the semiprime note. Hence the normalized log mass on the prime indices with divisors $\sqrt P<q\le P$ equals $K-1/2-W+o(1)$. The unrestricted $Y$-rough count on a cell is $(R(1/y)+o(1))M$ with
$$
 R(x)=1\quad(1\le x\le2),\qquad
 R(x)=1+\int_1^{x-1}R(v)\frac{dv}v\quad(x\ge2).
$$
This follows by summing the fixed-factor recurrences of the rough-index note. Compare the prime contribution with all $Y$-rough indices, then subtract the reference for the latter. Since $F=\mathbf1_{P^->Y}-A$, we obtain
$$
 W+H\ge K_- -\tfrac12-
         \frac1{10000}\sum_{j=5001}^{10000} R(1/y_j)
          -10^{-6}-o(1),
$$
with $K_-$ the lower endpoint of the $K$ cell and $y_j$ defined using $t_+=j/10000$. The restriction $i>P^{.99999}$ has negligible cost by the bounded weights. The checker rounds $1/y$ upwards on a mesh of width $1/40000$ and uses $R$ at right endpoints and $1/v$ at left endpoints in the recurrence. The minimum certified lower bound before the $10^{-6}$ loss exceeds $.26005$. This proves (1) but does not give an upper estimate for the signed excess at an individual height.
