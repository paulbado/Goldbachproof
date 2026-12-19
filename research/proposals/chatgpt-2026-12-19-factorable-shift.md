# A large prime factor above the three-quarter scale at every height $N\ge P^{5/3}$

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following d7df21376215d072e78fa9d95576378764c96e74 on the review branch
- **Task ID** Issue #1, Wall II
- **Status** Pointwise estimate for independent review, with an exact numerical check.
- **Assumptions** The prime number theorem, Mertens, Bombieri–Vinogradov, the Montgomery–Vaughan Brun–Titchmarsh bound, Poisson summation, van der Corput differencing, the Weil bound for complete additive sums of rational functions with simple poles, and the sieve inputs listed at the end.
- **Dependencies** [Rational checker](../../scripts/factorable_shift_20261219.py). No conjectural distribution estimate.

## Statement

Write $L=\log P,\ K=\log N/L$, and take even $N$ with
$K\ge5/3$.
For all sufficiently large $P$, at least $0.002 P/L$ odd primes
$\ell\le P$ satisfy
$$
                      P^+(N-\ell)>P^{0.755}.
$$
Using also the prime-modulus bound of Xi and Zheng, at least
$0.0002 P/L$ such primes satisfy $P^+(N-\ell)>P^{0.756}$.
The argument does not reach $P^+(N-\ell)\ge P$.

We treat $5/3\le K\le2$ first. The analytic step is a single van der Corput shift after extracting
a factor of the linear sieve weights. Both the zero Fourier mode and
the diagonal require separate estimates.

## 1. The dyadic prime-modulus estimate

Set $n=N/2,\ n_N(q)=\#\{\ell\le P:\ell\text{ odd prime},\
\ell\equiv N\bmod q\}$, and $Q=P^t$, $0.60\le t\le0.756$.
We prove, uniformly,
$$
 \sum_{Q<q\le 2Q,\ q\ {\rm prime}}\log q\, n_N(q)
 \le\left(\frac{28}{14-K-10t}+o(1)\right)\frac{P\log 2}{L}. \tag{1}
$$
Take an arbitrarily small fixed $\eta>0$, say below $10^{-3}$.
Define
$$
 h_*=(4t-K)/14,\quad
 \rho=h_*,\quad \sigma=1-t-\eta,\quad
 \lambda=\rho+\sigma,\quad \alpha=4h_*.
$$
Then $\rho>0,\ \lambda<t,\ 0<\alpha<t$ throughout this rectangle.
Put $D=P^\lambda,\ z=D^{1/2},\ A=\lfloor P^\alpha\rfloor$.

### Linear sieve and separation

Discard primes $q\mid N$, costing at most $\log N$, and
$\ell\le z$, costing at most $z\log N$ after summing over all
$q\mid N-\ell$. Let $W$ be a smooth nonnegative unimodal majorant
of the indicator of $[0,1]$, compactly supported, with integral
at most $1+\delta$ for arbitrary fixed $\delta>0$. For odd
squarefree $d\mid\prod_{2<p<z}p$ set
$$
 \mathcal A_d(q)=\sum_{\ell\ {\rm odd},\ d\mid\ell,\
                           \ell\equiv N(q)} W(\ell/P).
$$
As $q>z$ is prime, these congruences define a single class modulo
$2dq$. Poisson summation and the Chinese remainder theorem give
$$
 \mathcal A_d(q)=\frac{P}{2dq}\sum_{h\in\mathbb Z}
 (-1)^h\widehat W\left(\frac{hP}{2dq}\right)
 e(hn\overline d/q),\qquad e(x)=e^{2\pi i x}.
$$
Sift by the odd primes below $z$. The local divisor density
is $1/p$. The dimension-one product bound follows from Mertens. The usual second condition on powers follows from $\sum_{p\ge w}\sum_{j\ge2}1/p^j\ll 1/w$.
Use Iwaniec (1980), Theorem 1, equations (7)–(9), upper-bound
case with $D=P^\rho P^\sigma$, and the squarefree product option
following (9). Apply the theorem to each superlevel set of $W$
with main size equal to its interval length divided by $2q$.
The coefficients are independent of the sequence, so integrating
gives the weighted estimate with remainder equal to the sum of the
nonzero frequencies above. The main term per prime modulus is at most
$$
 \frac{P\widehat W(0)}{2q}
 \prod_{2<p<z}(1-1/p)\,(F(2)+O(\epsilon_s)+o(1))
 =\frac{(2+O(\epsilon_s)+o(1))P\widehat W(0)}{q\log D},
$$
where $\epsilon_s>0$ is the fixed sieve tolerance and $F(2)=e^\gamma$.
The remainder is a bounded number (for fixed $\epsilon_s$) of sums
with coefficients $\gamma_r\delta_s$, both of modulus at most one,
$r\le P^\rho,\ s\le P^\sigma,\ rs\mid\prod_{2<p<z}p$.

On a dyadic block $r\asymp R,\ s\asymp S$ write $E=RS$ and
$H=C EQ P^{\xi-1}$ with a sufficiently large constant $C$ and
a fixed $\xi>0$ sufficiently small in terms of $\eta$.
The terms $|h|>H$ are negligible by rapid decay. Blocks with $H<1$
may be omitted. Separation costs at most a factor $P^{o(1)}$.
Indeed on each sign of $h$ multiply
$\widehat W(\pm e^y)$ by a smooth cutoff equal to one on the needed
range of $y=\log(|h|P/(2rsq))$, supported on an interval of length
$O(L)$, with bounded first two derivatives. Its Fourier transform
has $L^1$ norm $O(L)$, by two integrations by parts. The resulting
unitary twists separate. Factor out $P/(EQ)$, absorbing
$R/r,S/s,Q/q$ and the parity sign into bounded coefficients.
It suffices to bound the block
$$
 \mathcal R=\frac P{EQ}\sum_{q,s}\beta_q\delta_s
   \sum_{\substack{r\asymp R\$r,s)=1}}\gamma_r
   \sum_{0<|h|\le H}\nu_h e(hn\overline{rs}/q),
$$
where $q$ is prime, all coefficients are $P^{o(1)}$, and the
conditions that $r,s$ separately divide the odd primorial are
absorbed into the coefficients.

### Cauchy–Schwarz and the complete sums

Apply Cauchy–Schwarz on $(q,s)$. Retain the allowed $s$, extend
the second moment over $q$ to all integers with a smooth nonnegative
majorant $w(q/Q)$ supported in $[1/2,3]$, inserting $(q,rs)=1$
inside the sums. This is valid by positivity. After squaring, put
$$
 r_1=gu,\quad r_2=gv,\quad (u,v)=1,\quad
 m=guv,\quad M=ms,\quad k=h_1v-h_2u.
$$
The factors $g,u,v,s$ are pairwise coprime and squarefree.
By additive reciprocity the inner sum is
$$
 Z=\sum_{(q,M)=1}w(q/Q)e(-nk\overline q/M + nk/(Mq)).
$$
With sums over the allowed $s,r_1,r_2,h_1,h_2$, we have
$$
 |\mathcal R|^2\ll P^{o(1)}(P/(EQ))^2 QS\sum |Z|.
$$
On $k=0$ write $h_1=uj,\ h_2=vj$. There are
$\ll RH\log(2R)$ tuples before summing over $s$. The contribution
to $|\mathcal R|$ is $\ll P^{O(\xi)+o(1)}(PQS)^{1/2}$.

For $k\ne0$, van der Corput's inequality gives
$$
 |Z|^2\ll Q^2/A+(Q/A)\sum_{a=1}^A |Z_a|.
$$
Here the smooth weight in $Z_a$ is
$w(q/Q)\overline{w((q+a)/Q)}$ and the phases are the differences
of those in $Z$. Define
$$
 V_a=\frac{n|k|a}{M Q^2},\qquad
 V=1+\frac{N A P^\xi}{P Q}.
$$
Since $|k|\ll HR/g$, $M\asymp R^2S/g$, we have $1+V_a\ll V$.
Complete modulo $M$. For every fixed $B>0$,
$$
 |Z_a|\ll P^{o(1)}
 \sqrt{(nk,M)(a,M)}
 \left(\frac{Q}{\sqrt M}(1+V_a)^{-B}
              +P^\xi\sqrt{M(1+V_a)}\right). \tag{2}
$$
For the modular part at frequency $j$, a prime $p\mid M$
not dividing $nka$ gives a rational phase proportional to
$1/X-1/(X+a)$ plus a linear term. The two distinct simple poles
exclude Artin–Schreier degeneracy. The Weil bound for a rational
additive sum gives $O(\sqrt p)$, uniformly in the linear term.
Use $p$ for bad primes, then the Chinese remainder theorem.
For the smooth part the rescaled phase is proportional to
$1/y-1/(y+a/Q)$. Its first and second derivatives in absolute
value are comparable to $V_a$ after including the coefficient,
on the support. All fixed higher derivatives are $O_j(V_a)$.
Thus the zero frequency costs $O_B(Q(1+V_a)^{-B})$ by
nonstationary phase. At nonzero frequencies the second derivative
test gives $O(Q(1+V_a)^{-1/2})$. Frequencies with
$|j|\gg MP^\xi(1+V_a)/Q$ contribute negligibly by integration
by parts. The number of remaining nonzero frequencies is
$O(MP^\xi(1+V_a)/Q)$, also when this bound is less than one.
This proves (2).

### Averaging the zero frequency

In what follows normalise sums over tuples by $SR^2H^2$, with
the restriction $k\ne0$, and write this operation as
$\mathbb E_*$. The shift average of
$\sqrt{(a,M)}(1+V_a)^{-B}$ is
$$
 \ll P^{o(1)}\min\left(1,\frac{MQ^2}{N|k|A}\right)
$$
for $B\ge2$, by divisor expansion and dyadic summation.
For the nonzero modes the shift average of $\sqrt{(a,M)}$
is $P^{o(1)}$. We need the two estimates
$$
 \mathbb E_*\sqrt{(nk,M)M}\ll P^{o(1)}R\sqrt S,\tag{3}
$$
$$
 \mathbb E_*\sqrt{(nk,M)/M}
  \min\left(1,\frac{MQ^2}{N|k|A}\right)
 \ll \frac{P^{o(1)}}{R\sqrt S}\frac{PQ}{NA}.\tag{4}
$$
For (3), use $\sqrt M\ll R\sqrt S$ and sum the gcd over $s$
at cost $S\tau(nk)$. The remaining inequality
$$
 (nk,m)\le (n,g)g\,(n,u)(n,v)(h_1,u)(h_2,v)
$$
follows from the determinant formula for $k$. Summing first
over $h_i$, then over $u,v$, gives the normalised bound
$P^{o(1)}\sum_{g\ll R}\sqrt{(n,g)}/g^{3/2}\ll P^{o(1)}$
by divisor expansion.

For (4), fix $g,k\ne0$, and put $U=R/g$. We have
$$
 \sum_{h_1v-h_2u=k}\sqrt{(nk,m)/m}\ll HP^{o(1)}. \tag{5}
$$
To see this, set $x=h_1v,\ y=h_2u=x-k$. Each nonzero $x,y$
has $P^{o(1)}$ factorizations, $|x|,|y|\ll HU$.
The factor for $g$ in (5) is at most one. Removing from $n$
all prime factors of $k$ gives $n_0$. Then
$(k,uv)\mid(k,x)$, and
$(n_0,uv)\le(n_0,x)(n_0,y)$.
Apply the arithmetic-geometric mean inequality, use
$(k,x)=(k,y)$, and sum
$\sqrt{(k,x)}(n_0,x)$ for $0<|x|\ll HU$.
This sum is $\ll HU\tau(n_0)\sum_{d\mid k}d^{-1/2}$
by expanding both gcds and using $(n_0,k)=1$.
Division by $\sqrt{uv}\asymp U$ proves (5).

Sum the $s$-factor at cost $P^{o(1)}\sqrt S$.
Using $M\ll R^2S/g$ in the minimum, (5) and the harmonic sums
over $g$ and $k$ bound the unnormalised left side of (4) by
$$
 P^{o(1)}H\sqrt S\,\frac{R^2S Q^2}{N A}.
$$
Divide by $SR^2H^2$ and use $H\gg RSQ/P$ to obtain (4).

### The exponents

By Cauchy–Schwarz in the tuple average, the preceding estimates give
$$
 \mathbb E_*|Z|/Q\ll P^{O(\xi)+o(1)}
 \left(A^{-1}+\frac{PQ}{NA R\sqrt S}
                   +\frac{R\sqrt{SV}}Q\right)^{1/2}.
$$
Consequently the full block satisfies
$$
 |\mathcal R|\ll P^{O(\xi)+o(1)}
 \left((PQS)^{1/2}+EQ
 \left(A^{-1}+\frac{PQ}{NA R\sqrt S}
                    +\frac{R\sqrt{SV}}Q\right)^{1/4}\right).
$$
Every term on the right increases with the dyadic sizes $R,S$,
so we may substitute $P^\rho,P^\sigma$. Write
$h=\lambda+t-1=h_*-\eta$.
Ignoring $O(\xi)+o(1)$, the diagonal exponent minus one equals
$-\eta/2$. The first off-diagonal exponent minus one is
$h-\alpha/4=-\eta$. Eight times the zero-mode exponent minus
eight is
$$
 8h-2\rho-\sigma+2(1+t-K-\alpha)
 =1+3t-2K-2h_*-7\eta<0 .
$$
For nonzero modes $K-1+\alpha-t=(5K+t-7)/7>0$. Eight times
the corresponding exponent minus eight is
$$
 8h+2\rho+\sigma-2t+(K-1+\alpha-t)
 =14h_*+K-4t-9\eta=-9\eta .
$$
Choose $\xi$ sufficiently small. The dyadic remainders save a
fixed power. Summing the sieve main terms uses
$\sum_{Q<q\le2Q,\ q\ {\rm prime}}\log q/q=\log2+o(1)$.
First let $P$ tend to infinity, then take $\epsilon_s,\delta,\eta$
arbitrarily small. This proves (1).

## 2. Consequence for rows

The total logarithmic mass is
$\sum_{\ell\le P,\ \ell\ {\rm odd\ prime}}\log(N-\ell)=(K+o(1))P$.
Only factors with base $q\le P^\theta$ are needed in the upper bound below, where $\theta=0.755$ or $0.756$. Terms with exponent one and $q\le\sqrt P$ contribute at most $(1/2+o(1))P$ by Bombieri–Vinogradov with maximum over reduced classes up to $\sqrt P/L^B$, then Brun–Titchmarsh on the remaining window. If $q\mid N$, only $\ell=q$ can contribute and the aggregate at exponent one is at most $\log N$.

For powers $q^j\le P$, $j\ge2$, the count divided by $P$ is at most $2/q^j$ and tends uniformly to zero for each fixed prime power since the count is at most $\pi(P)$. Dominated convergence with weight $\log q$ gives $o(P)$. For $q^j>P$ at most one row occurs per base since all powers are nested, and the entire contribution of these powers with base $q\le P^\theta$ is at most $\pi(P^\theta)\log N=o(KP)$. This argument also works for unbounded $K$.

For $1/2<t<0.60$ use Iwaniec (1982), Theorem 6,
$C(t)=8/(6-7t)$ uniformly in reduced residue classes. On
$[0.60,\theta]$ sum (1) over dyadic intervals to get
$C(t)=28/(14-K-10t)$. A boundary interval costs $O(P/L)$
by Brun–Titchmarsh. Hence the total log mass from prime factors
above $P^\theta$ is at least
$$
 P\left(K-\tfrac12-\int_{1/2}^{\theta} C(t)\,dt-o(1)\right).
$$
The expression in parentheses before the error is increasing in
$K$, since the $K$-derivative of the integral is at most
$0.156\cdot28/(14-2-7.56)^2<1$. For $\theta=0.755$, at
$K=5/3$, the integral is
$$
 \frac87\log\frac{5/2}{9/5}
 +\frac{14}5\log\frac{14-5/3-6}{14-5/3-7.55}
 <1.16137 .
$$
Each contributing row has log mass at most $2L$, yielding
the stated count.

For the refinement, on $0.546\le t\le0.571$ replace Iwaniec's
constant by $32/(28-35t)$ from Xi–Zheng I, Theorem 1.2, last
branch for prime moduli. This interval lies strictly inside
$(6/11,4/7)$. At $\theta=0.756$, $K=5/3$, the integral
becomes
$$
 \frac87\log\frac{6-7/2}{6-7(0.546)}
 +\frac{32}{35}\log\frac{28-35(0.546)}{28-35(0.571)}
 +\frac87\log\frac{6-7(0.571)}{6-7(0.60)}
 +\frac{14}5\log\frac{14-5/3-6}{14-5/3-7.56}
 <1.16623 .
$$
Again dividing by $2L$ proves the count. All logarithms may
be bounded by summing through $2z^{19}/19$ with
$z=(x-1)/(x+1)$ and bounding the tail by
$2z^{21}/(21(1-z^2))$, since $1<x<2$.

## 3. Higher values of $K$

For every $K\ge2$ use Iwaniec up to $2/3$ and Montgomery–Vaughan beyond $2/3$. One may trim the endpoints and then shrink the trimming intervals using ordinary Brun–Titchmarsh. The prime number theorem and partial summation bound the contribution with prime base $q\le P^{0.756}$, after division by $P$, by
$$
 \frac12+\frac87\log(15/8)+2\log\frac{1}{3(1-0.756)}+o(K)<1.85+o(K).
$$
The errors depending on $N$ in section 2 are uniform after division by $K$. The total mass is $(1+o(1))KP$ uniformly since $N\ge P^2$. Dividing by $KL$ thus gives at least $(1-1.85/K-o(1))P/L$ rows with a prime factor above $P^{0.756}$, which suffices for both conclusions.

## Quantitative scope and gap

The improvement is pointwise, with no exceptional set of heights. Even a prime divisor between $P^{0.756}$ and $P$ can belong to a bad family. Closing the gap to $P$ or excluding the possibility that every such factor stays below $P$ is still necessary in the residual band. No numerical rank threshold is asserted.

### Sources for the sieve and the two pointwise constants

* H. Iwaniec, [A new form of the error term in the linear sieve](https://doi.org/10.4064/aa-37-1-307-320), Acta Arith. 37 (1980), 307–320, Theorem 1, especially (9) and the squarefree product option.
* H. Iwaniec, [On the Brun-Titchmarsh theorem](https://doi.org/10.2969/jmsj/03410095), J. Math. Soc. Japan 34 (1982), 95–123, Theorem 6. See also [Xi–Zheng II](https://arxiv.org/pdf/2504.12692), equations (1.1)–(1.2), for the maximum over all reduced residues.
* P. Xi and J. Zheng, [On the Brun–Titchmarsh theorem. I](https://arxiv.org/pdf/2404.01003), Theorem 1.2, last branch.