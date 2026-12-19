# Repeated cofactors in the actual window at ordinary heights

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Ordinary-height comparison for independent review.
- **Assumptions** The large sieve and analytic inputs of the mean-square proof cited below. The last paragraph additionally uses the smaller-rank construction.
- **Dependencies** [Paired rows](chatgpt-2026-12-19-paired-rows.md), [pair mean](chatgpt-2026-12-19-pair-mean.md), [ordinary heights](chatgpt-2026-12-19-ordinary-core.md).

Use the statement and constants of [paired rows](chatgpt-2026-12-19-paired-rows.md), including
$s=.500001$, $b=.999998$, $\gamma=.00002$ and $\alpha=10^{-6}$.
Write $L=\log P$, $M=P/L$ and $K=\log_P N$.
The analytic inputs are the interior mean square and edge sieve of
[the pair-mean note](chatgpt-2026-12-19-pair-mean.md), §§1–3, with the extension below,
and the large sieve of [the collision note](chatgpt-2026-12-19-collisions.md), §1.

Fix sufficiently large $P$ and $P^{5/3}\le X\le P^2$. Outside
$O(XP^{-c})$ exceptions for some absolute $c>0$, every even
$N\in [X,2X]\cap[P^{5/3},P^2]$ admits a single family $C$ of more than
$0.202M$ distinct rows satisfying all of conditions 1, 3 and 4 of the paired-row statement
and the first inequality of condition 2. This includes the matching conclusion §4.
One can also obtain a family of more than $0.140M$ rows in which every pair cofactor
is at least $P^{1/6}/2$. The latter family can be included in the former.

In either family, at least $\gg P^{K-1.01}$ **different integers** $d$ above
$P^{K-1.01}/2$ each have at least $\alpha P/(dL^2)$ representations
$$
 N-P\le dqr<N,\qquad N-dqr\text{ an odd prime in } C,\qquad
 P^s<q<r\le P^b,\quad q,r\text{ prime}.
$$
For fixed such $d$, the pairs have no prime in common with one another.
Simultaneously, every prime $q$ appearing in any such pair participates on at least
$\gamma P/(qL)$ rows of $C$, with different partners.

The excess in the second inequality of condition 2 **fails** at these heights,
even if one counts all odd prime indices in place of $C$ on $(P^s,P^b]$.

## 1. Count distinct rows by subtracting triples

Use $\eta=10^{-5}$, $\nu=10^{-6}$ and $k=\log_P X$.
Set
$$
 J(t)=\int_{1/2<u<v<1,\ u+v\le t}\frac{du\,dv}{uv},\qquad
 H(t)=\int_{1/2<u<v<w<1,\ u+v+w\le t}\frac{du\,dv\,dw}{uvw}.
$$
For $\theta=\eta$ or $1/6$ count pairs $P^s<q<r\le P^b$, $qr\le X/P^\theta$
dividing $N-\ell$, with $\ell\le P$ an odd prime. Call their number $A_\theta$.
Let $T$ count all triples of distinct primes in $(\sqrt P,P]$ dividing these rows,
including triples on rows without a selected pair, counted once per triple over all odd prime indices.
Each row has at most three primes above $\sqrt P$. Therefore the number of distinct rows
having at least one selected pair is at least
$$
 A_\theta-2T.
$$
A row with three such prime factors contributes at most three pairs.

The interior mean square (3) of the pair-mean note applies unchanged to coefficients
supported on products of **three** distinct primes above $\sqrt P$, of size at most
$X/P^\eta$. In its proof the support requirements on the modulus $m$ are
$m>P$, $\sum_m |a_m|/m=O(1)$, $\sum_{m\mid y}|a_m|=O(1)$ on the support
$0<y\le3X$, and coprimality of $m$ to the small arc denominators.
These follow from Mertens and the bounded number of prime factors above $\sqrt P$
of any $y\le3P^2$. The dyadic block calculation and mean value theorem use only the
coefficients bounded by one with these properties.

For a triple with product $>X/P^\eta$ its complementary factor is $<2P^\eta$.
The row is free of primes in $(3P^\eta,P^{1/8-\xi}]$ for any sufficiently small
fixed $\xi>0$. The row bound at the end of §1 of the pair-mean note is
$(16\eta+o(1))M$, and at most one triple occurs per row.
Thus the two interior pair counts and the interior triple upper bound, by Chebyshev
applied to (3) with fixed $P,X$, give simultaneously
$$
 \frac{A_\theta}{M}\ge J(k-\theta)-0.000003-\nu-o(1),\qquad
 \frac{T}{M}\le H(k)+16\eta+\nu+o(1)
$$
outside $O(XP^{-c})$ heights. Removing the index 2 costs $O(1)$.
The harmonic main terms follow from Mertens by partition into fixed boxes and then
letting the mesh tend to zero. Moving hyperplanes cut boxes of uniformly vanishing volume.
The truncation of the pair square costs at most
$((\log2)^2-\log^2(b/s))/2\le(\log2)\log(2s/b)<0.000003$.
For the triple upper bound enlarging to the full region of $H(k)$ only increases the integral.

## 2. Uniform constants

For $1<t<3/2$ one has $J'(t)=\log(2t-1)/t$, increasing from 0,
and for $3/2<t<2$ one has $J'(t)=-\log(t-1)/t$, decreasing to 0.
Thus $0\le J'\le 1/2$. Also
$$
 H(k)=\frac13\int_{1/2}^1 J(k-v)\frac{dv}{v}
$$
is convex up to $k=2$ since $J$ extended by zero to the left of 1 is convex
up to $3/2$. Both $J(k)-2H(k)$ and $J(k-1/6)-2H(k)$ are concave on $[5/3,2]$.

Here are elementary endpoint bounds. With $h=k-3/2$, translate each of the three
variables down by $1/2$. At sum $t$ of the translated variables the original product
is at least $(1+2t)/8$. Integrating over the symmetric simplex gives
$$
 H(k)\le\frac23\int_0^h\frac{t^2}{1+2t}\,dt
 =\frac{h^2-h}{6}+\frac{\log(1+2h)}{12}.
$$
Hence $H(5/3)<.000827$ and $H(2)<.0161$. Further,
$J(2)=(\log2)^2/2>.2401$.
Use $1/(2-u)\le1/2+3u/10$ for $0\le u\le1/3$ to get
$$
 J(5/3)\ge J(2)-\frac12\left(\frac13-\frac23\log(3/2)\right)
 -\frac3{10}\left(\frac7{36}-\frac49\log(3/2)\right)>.20438.
$$
Here the subtracted terms bound $\int_0^{1/3}(-\log(1-u))/(2-u)\,du$.
For the last numerical lower bound use $J(2)>.6931^2/2$. The comparisons use $.6931<\log2<.6932$, $\log(3/2)>.4054$,
$\log(4/3)<.2877$, obtained, for example, by the first five terms of
$2\sum_{j\ge0}y^{2j+1}/(2j+1)$ with $y=(x-1)/(x+1)$ and tail bounded by
$2y^{11}/(11(1-y^2))$ for $\log x$.
Finally $y=(x-1)/(x+1)$ gives
$$
 J(3/2)=\int_1^2\frac{\log x}{1+x}\,dx
 \ge 2\int_0^{1/3} y(1+y+y^2+y^3)\,dy>.1436.
$$
Using also $J(11/6)\ge J(5/3)$, concavity yields throughout the band
$$
 J(k)-2H(k)>.2027,\qquad J(k-1/6)-2H(k)>.1419 .
$$
In the first case $J(k-\eta)\ge J(k)-\eta/2$.

## 3. Preserve the cofactor and prime multiplicities together

For either value of $\theta$ take the rows having at least one selected pair $q,r$.
Their complementary factor $d=(N-\ell)/(qr)$ is at most
$P^{K-2s}\le P^b$. Remove rows with $p^2\mid N-\ell$ for some
$P^s<p\le P^b$, at cost $O(P^b+P^{1-s})=o(M)$ by counting residue classes.
This makes every full prime power on any remaining row at most $P^b$,
because all powers apart from the two selected primes divide $d$.
Remove rows having a prime in $(\sqrt P,P^s]$, at cost
$(8.1(s-1/2)+o(1))M$ by Brun–Titchmarsh as in the paired-row proof.
No terminal estimate about primes near $P$ is needed here.

Apply all three pruning rules of §3 of the paired-row note to the current rows.
They apply to **all** large pairs on a row, whether selected or not.
Each current prime or integer pays at most once per rule, so the total removed in this
section is at most
$$
 (8.1(s-1/2)+\gamma\log 2+2\alpha+o(1))M<0.000025M.
$$
The lower bounds in §§1–2 still exceed $.202M$ and $.140M$ respectively since
$.000003+3\nu+32\eta+\eta/2+.000025<.00036$.
Every full prime power recurs on $\ge\alpha P^{1-b}/L^2$ rows.
Thus each surviving row is deficient already inside the surviving set.
The same argument gives this multiplicity for each pair cofactor in its own representations.
For $\theta=1/6$ the selected pair has $d\ge(X-P)P^{1/6}/X\ge P^{1/6}/2$.
Each other pair belongs to a triple and has cofactor above $\sqrt P$.
The union of two surviving sets preserves all lower degree conditions, so we may enlarge
the first family to include the second.

## 4. Many distinct large cofactors

Apply the same interior mean square once more, with tolerance $\nu$, to the triangle
$s<u<v$, $u+v\le1.01$ of pair exponents. All these pairs qualify in both constructions.
The harmonic integral is at least
$$
 \frac{(1.01-2s)^2}{4(1.01-s)^2}>.000096.
$$
Even dividing by three for distinct rows and deducting all the removals of §3 leaves
more than $.000006M$ rows in each family. Choose one such pair per row.
Its cofactor $d$ lies in $[D,P^b]$ with $D=P^{K-1.01}/2>\sqrt P$.
The prime indices are all distinct. For a fixed such $d$, two distinct representations
sharing a prime $q$ would have indices differing by a nonzero multiple of
$dq>P$, which is impossible. For a fixed prime $q$ and any two rows containing it,
a common partner $r>\sqrt P$ is impossible for the same reason applied to $qr$.

For completeness the trivial bound $1+P/d$ already gives $\gg D/L$ different cofactors.
Write $\mathcal D$ for their set. Each occurs on at least two rows so $(N,d)=1$
since a common divisor would divide two distinct prime indices.
Brun–Titchmarsh gives
$$
 .000006M < \sum_{d\in\mathcal D}\#\{\ell\le P\text{ prime}:d\mid N-\ell\}
 \le\frac{2M}{1-b}\sum_{d\in\mathcal D}\frac1{\varphi(d)} .
$$
One has $\sum_{d\ge D}1/\varphi(d)^2\ll1/D$. Indeed
$(d/\varphi(d))^2=\sum_{h\mid d}a(h)$ for a multiplicative function supported
on squarefree integers with $a(p)=(1-1/p)^{-2}-1=O(1/p)$.
Thus $\sum_{d\le Y}(d/\varphi(d))^2\le Y\prod_p(1+a(p)/p)\ll Y$.
Sum dyadically and use Cauchy–Schwarz in the last display to obtain
$|\mathcal D|\gg D$.

## 5. The distinction from excess

By (1) of the collision note with $B=P^b$, the normalized discrepancy
$P^{-1}\sum_{\sqrt P<q\le B}(\log q)|n_N(q)-m/q|$ exceeds $1/L$
at most $O(L^2P^{2b-1})$ times in this interval. Here $m$ counts all odd prime indices.
Since $m/M=1+o(1)$, Mertens gives
$$
 \frac1M\sum_{\sqrt P<q\le B}|n_N(q)-M/q|=o(1)
$$
elsewhere. For every family $C$ of these indices the primes
$E=\{P^s<q\le P^b:m_C(q)\ge1.001M/q\}$ therefore satisfy
$$
 \frac1L\sum_{q\in E}\frac{\log q}{q}
 \le\sum_{q\in E}\frac1q\le\frac{1000}{M}
 \sum_{\sqrt P<q\le B}|n_N(q)-M/q|=o(1).
$$
The positive-part excess (5) of the paired-row note is also $o(1)$
on either constructed family since $f_K\le1/2$.

For prime $P$ and $2X\le P^{2-\epsilon}$, the exceptional sets above have
size $o(X/L)$. Thus both constructions hold at $\gg_\epsilon X/L$ even heights
with the simultaneous witnesses of [the ordinary-core note](chatgpt-2026-12-19-ordinary-core.md).
One may also impose the many nonsmooth rows established there. The actual-window
cofactor repetition, the partner conditions, and the same-height rank witnesses
are therefore compatible with the absence of the excess. This leaves the
pointwise exclusion of the excess open.

