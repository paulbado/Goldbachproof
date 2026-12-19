# Many distinct short shifts with simultaneous disjoint witnesses

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.
- **Inputs** [Short gaps](chatgpt-2026-12-19-short-gaps.md) and [four-form sieve](chatgpt-2026-12-19-four-forms.md), with a second proof in the initial range.
- **Checks** [Rational inequalities](../../scripts/shift_anticoncentration_20261219.py)

Use the notation of the short-gaps note, including $M=P/L$, $\rho=\varphi(N)/N$, and the set $C$ of deficient rows. Write
$$
 Z=\rho L^2,\qquad G(h)=\prod_{p\mid h,\ p>2}\left(1-\frac1p\right)^{-2}.
$$
For $U\subseteq I$ let $T_h(U)$ count the pairs in the definition of $A_4(U)$ at one fixed positive even shift $h\le8Z$, before multiplication by the triangular weight. The following conclusions hold at every sufficiently large even height with restricted support in the band $5/3\le K\le2$. For $K\le1.68$ an independent elementary proof of the fixed-shift input is given below. For the full band one uses the short-shift sieve's fixed-$h$ bound.

1. There exists **one matching** of more than $0.010 M$ disjoint pairs of indices of $C$, using more than $2.7\cdot10^{-8} Z$ distinct positive even shifts $h\le1.5Z$. Each of those shifts occurs in at least $0.004 M/Z$ matched pairs. The disjointness holds even between different shifts.
2. In the full triangle $0<h<8Z$ there are more than $2.15\cdot10^{-6}Z$ distinct positive even shifts, each admitting a matching of at least $0.02 M/Z$ pairs in $C$. These matchings may depend on $h$. The combined contribution from those shifts to $A_4(C)$ exceeds $0.800$.
3. All shifts in the two conclusions can be required to satisfy $G(h)\le12$. Independently of restricted support, **any** subset of $o(Z)$ shifts contributes $o(1)$ to $A_4(I)$, even when chosen using $P,N$.

The scale $Z$ tends to infinity because $1/\rho\ll 1+\log L$. The first two conclusions preserve the prime conditions, exact gcd, and four distinct quotient primes from the short-gaps note.

## 1. The pointwise input

It suffices throughout to have, for all the even shifts in question,
$$
                     T_h(I)\le31000\,G(h)\,M/Z. \tag{1}
$$
This follows for $5/3\le K\le2$ from the fixed-shift inequality of the short-shift sieve note. To check the conversion, let $s_p=1+\mathbf1_{p\nmid h}$. The product $U(N,h)$ in that inequality consists of the local factors
$$
 (1-1/p)^{-4}
 \begin{cases}
 (1-s_p/p)^2,&p\nmid N,\\
 (1-s_p/p)(1-1/p),&p\mid N.
 \end{cases}
$$
On multiplying by $\rho$, the factors for $p\nmid h$ are at most one. At $p\mid h$ they are at most $(1-1/p)^{-2}$, with the sharper value 2 at $p=2$. Thus $\rho U(N,h)\le2G(h)$. The integral there is at most
$$
 \int_0^{2/3}(1-t)^{-4}\,dt+\frac13\cdot3^4
 =26/3+27
$$
by increasing $K$ to 2. The constant $2\cdot384(26/3+27)=27392$ leaves room for the uniform error in (1).

## 2. An independent proof of (1) through $K=1.68$

This section needs only the elementary Selberg upper square used in the cofactor notes. For fixed $d\in\mathcal D$ with $d\le P^{K-1}$, the variable $m$ lies in an interval of length at most $Y=P/d$. Put $z=Y^{1/2-\eta}$ for fixed small $\eta>0$. Sift the four forms
$$
                 m,\quad m+h,\quad N-dm,\quad N-d(m+h).
$$
The factors of the first two products are all larger than $\sqrt P$. Rows where a prime index is below $z$ cost $O(1+z)$ per divisor. Write $r_p$ for the number of distinct roots modulo $p$ of the product. If $r_p=p$ for some $p$, this prime is at most 4 and the sifted count vanishes. Otherwise put
$$
           S(d,h)=\prod_p(1-r_p/p)(1-1/p)^{-4}.
$$
The Selberg estimate is at most
$$
 (384+o(1)) S(d,h)\frac{Y}{\log^4 Y}
$$
in the limit $\eta\downarrow0$, apart from a total power-saving error after summation over $d$. Here are details to make uniformity explicit. The density on squarefree $e$ is $e^{-1}\prod_{p\mid e}r_p$. The error is at most $O(4^{\omega(e)})$. The square costs $O(\sum_{e<z^2}12^{\omega(e)})\ll z^2(1+L)^{11}$ in the remainder. This and $O(1+z)$ save a power since $Y\ge P^{0.32}$.

For the main form, put $b_p=r_p/(p-r_p)$. The reciprocal sifting denominator is the inverse of $\sum_{e<z}\mu^2(e)\prod_{p\mid e}b_p$. To bound this sum below, retain all squarefree products supported on $p\le W$ with fixed $W\ge8$, multiplied by factors below $z/\prod_{p\le W}p$ coprime to the small primes. For $p>W$, introduce four harmonic variables, allowing $p$ to divide the first $r_p$ of them. Their local sum for positive total exponent is $(1-1/p)^{-r_p}-1\le b_p$ by Bernoulli's inequality. Group by radicals as in the cofactor notes. The harmonic sum over four variables with product $<x$ is at least $\log^4(x)/24$ by repeated integration. Removing forbidden prime factors in each variable multiplies this lower bound by the product of their $1-1/p$ factors, by extracting the forbidden part of each integer in the unrestricted sum. Only finitely many exclusions occur since $r_p=4$ unless $p\mid dNh(N-dh)(N+dh)$. Restoring the full small-prime choices gives a coefficient of $\log^4(z/\prod_{p\le W}p)/24$ equal to
$$
 \prod_{p\le W}(1-1/p)^4(1-r_p/p)^{-1}
 \prod_{p>W}(1-1/p)^{4-r_p}
 =\frac{1+O(1/W)}{S(d,h)}.
$$
The omitted local ratios are $1+O(1/p^2)$ uniformly for $p>W$. First let $P\to\infty$, then $W\to\infty$, then $\eta\downarrow0$, or fix the latter parameters to fit the strict margin in (1). This gives $24\cdot2^4=384$.

Here is an elementary bound on the average of $S(d,h)$ for fixed $h$. Define
$$
 B(a)=\prod_{p\mid a,\ p\nmid Nh}(1-1/p)^{-1}.
$$
At each prime the local factor of $S$ is at most $(1-1/p)^{r_p-4}$. If $p\mid Nh$ but divides only one of $N,h$, then $r_p\ge2$ unless $p\mid d$ and $p\mid h$. In that latter case $r_p=1$, requiring a further factor $(1-1/p)^{-1}$ beyond the two charged to $h$. To include this case, use instead
$$
 B_0(a)=\prod_{p\mid a,\ p\nmid N}(1-1/p)^{-1}.
$$
For $p\nmid Nh$ the loss in root count is two for $p\mid d$ and one for $p\mid N-dh$ or $p\mid N+dh$. These conditions are disjoint at such primes. At 2 the exact factor is 8. The resulting bound valid in every case is
$$
 S(d,h)\le\frac{2G(h)}{\rho^2}\, B_0(d)^2 B(N-dh)B(N+dh). \tag{2}
$$
In particular $p\mid h$ and $p\mid d$ costs at most four powers of $(1-1/p)^{-1}$ on the right, sufficient for the loss of three.

Each of $B_0(d)^4,B(N-dh)^4,B(N+dh)^4$ has sum at most $(C_4+o(1))\rho D$ on $D<d\le2D$, $(d,N)=1$, with $D\gg P^{0.00001}$ and
$$
           C_4=\prod_{p>2}\left(1+\frac{(1-1/p)^{-4}-1}{p}\right)<4 .
$$
For a subinterval of length $D'$ use $C_4\rho D'+P^{o(1)}$. Indeed expand the fourth power on squarefree divisors $v$ with coefficients $a(v)=\prod_{p\mid v}((1-1/p)^{-4}-1)$. Each allowed $v$ gives one class of $d$ modulo $v$ with $(v,N)=1$. Inclusion–exclusion counts $\rho D'/v+O(\tau(N))$ integers coprime to $N$. The arguments of $B_0,B$ are nonzero and at most $3P^2$ in magnitude. Thus the errors sum to $P^{o(1)}$ since $\sum_{v\le3P^2}a(v)\ll(1+L)^{O(1)}$ by the Euler product. Hölder with exponents $2,4,4$ gives the same bound for the product in (2) after removing the prefactor.

Partial summation in $d$ with weight $1/(d(1-\log_P d)^4)$ therefore gives
$$
 T_h(I)\le(768 C_4+o(1))\frac{G(h)P}{\rho L^3}
                         \int_0^{K-1}(1-t)^{-4}\,dt.
$$
For $K\le1.68$ this integral is at most $(0.32^{-3}-1)/3<10$, proving (1).

## 3. Controlling every sparse set of shifts

For $r\ge1$ an integer and $Y>0$, expansion on odd squarefree divisors gives
$$
 \sum_{0<h\le Y,\ 2\mid h}G(h)^r
 \le\frac Y2\prod_{p>2}\left(1+\frac{(1-1/p)^{-2r}-1}{p}\right).
$$
Indeed each odd divisor $v$ selects at most $Y/(2v)$ multiples among positive even shifts. The product at $r=32$ is less than $3\cdot10^{24}$, as certified by the rational script. For both product bounds in the proof multiply out the primes through 256. For exponent $j\in\{4,64\}$ use $(1-1/p)^j\ge1-j/p$ beyond 256. The tail of the logarithm is at most $u=j/(256-j)$ by $\sum_{n>256}1/n^2\le1/256$, and $e^u\le1/(1-u)$.

By (1), the sum $\sum_{h\in\mathcal H}T_h(I)/M$ for any set of even shifts in $(0,8Z]$ is bounded by
$$
 \frac{31000}{Z}|\mathcal H|^{31/32}
                     (4Z\cdot3\cdot10^{24})^{1/32}.
$$
This proves the third assertion, and the same reasoning works with any fixed moment in place of 32. In particular no positive fraction of a necessary matching can be accounted for by a bounded list of fixed shifts.

For the explicit statements, the shifts satisfying $G(h)>12$ contribute at most
$$
             31000\frac{Y}{2Z}\frac{3\cdot10^{24}}{12^{31}}
$$
to the unweighted normalized count through $Y$. This is less than $0.000025$ for $Y=1.5Z$ and less than $0.000131$ for $Y=8Z$. On the remaining shifts, (1) gives $T_h(I)\le372000M/Z$.

Take the disjoint matching with more than $0.0131M$ edges from the short-gaps note. Delete its edges with $G(h)>12$ and then those whose shift appears fewer than $0.004M/Z$ times in the matching. The latter step removes at most $0.75Z\cdot0.004M/Z$ edges. In total more than $0.010075M$ remain. Dividing by $372000M/Z$ yields more than $2.7\cdot10^{-8}Z$ distinct shifts. This proves the first assertion.

In the full triangle, shifts with $T_h(C)<0.12M/Z$ contribute at most $0.24$ since
$\sum_{0<h<8Z,\ 2\mid h}(1-h/(8Z))\le2Z$
by monotone integration. Removing those shifts and those with $G(h)>12$ from $A_4(C)>1.041$ leaves more than $0.8008$. This requires more than $2.15\cdot10^{-6} Z$ shifts. At each fixed shift direct the edges by increasing index. Each vertex has at most three incoming and three outgoing edges, one of each per cofactor. Splitting the two copies and applying the bipartite matching argument of the short-gaps note gives a matching of size at least $T_h(C)/6$ after identification. This proves the second assertion.

## Remaining gap

These are anti-concentration bounds. The constants in the pointwise sieve do not approach $1.04$ for the full triangle. The conclusions rule out a family supported on few shifts. They leave distributed excess at a single height open.
