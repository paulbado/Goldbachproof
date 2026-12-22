# Wall II — keeping the smaller prime in the product sieve

- **Author (lane):** ChatGPT, for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / asymmetric pair estimate
- **Status:** proposal. Analytic proof submitted for independent review. The finite packing implication is isolated in Lean. No closure of Ω or Wall II.
- **Assumptions:** Classical prime number theorem with an integrable error for reciprocal-prime sums (e.g. modulus 1 in the unconditional Siegel–Walfisz statement just before (1.1) in [Dey–Savalia, p. 1](https://arxiv.org/pdf/2301.12669#page=1)). Partial summation gives Mertens' product bound. The upper sieve is [Gyujin Oh, Applications of the Selberg Sieve, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=1), with the weighted version justified below. We use ordinary Fourier inversion on smooth functions, Poisson summation (Fourier series of a periodization), character orthogonality and elementary inequalities. We derive the needed hybrid moments below.
- **Dependencies:** [Residual region §7.11](../../docs/residual-region.md) for the target only. [Cycle 2 proposal and audit](https://github.com/paulbado/Goldbachproof/actions/runs/50994049035) for motivation and numerical comparison only. No hypothesis on prime progressions, H⁺⁺, EH, BV, signed deficits or rank chains enters the proof.

## Statement

Fix $0<\epsilon<1/3$, let $P\to\infty$, $L=\log P$ and let $N$ be **any** even integer with $5/3\le K=(\log N)/L\le 2-\epsilon$. For each odd prime $\ell\le P$, take the distinct prime bases $q\mid N-\ell$ in $(\sqrt P,P]$. For each unordered pair write $q<r$, $t=\log q/L$, $u=\log r/L$, $b=(N-\ell)/(qr)$. Put

$$
\mathcal D_K=\{1/2<t<u\le1,\ t+u\le K\},\qquad
\mathcal P_w=\frac LP\sum_{\ell}\sum_{q<r}w(t,u).
$$

For each fixed continuous nonnegative $w$ on $[1/2,1]^2$ the proposed bound, uniform in $N$, is

$$
\boxed{\mathcal P_w\le \frac{32}{(2-K)^2}\int_{\mathcal D_K}w(t,u)\frac{dt\,du}{t}+o_\epsilon(1).} \tag{1}
$$

There is a more local conclusion. Tile by $[Q,2Q)\times[R,2R)$ with $Q,R$ powers of two. Let $S$ be **any** set of occupied cells, possibly chosen after seeing all rows. Then

$$
\frac1P\sum_{\ell}\sum_{(q,r)\text{ in } S}\log q
\le \frac{32}{(2-K)^2}|S|\left(\frac{\log 2}{L}\right)^2+o_\epsilon(1). \tag{2}
$$

The error in (2) is global. A bound on arbitrary sets of points by their Lebesgue area would be false. In fact any fixed ratio $h>1$ in place of 2 works with $\log h$, with errors depending on $h$.

For every row select **one larger partner for each nonmaximal base**. The choice can vary with the row. Let $E$ be the selected mass outside $S$ in the normalization of (2). If $\Sigma_{\rm large}/P\ge K-1/2-o(1)$, then

$$
\boxed{|S|\left(\frac{\log 2}{L}\right)^2\ge
\frac{(2-K)^2}{32}(K-3/2-E)-o_\epsilon(1).} \tag{3}
$$

In particular for $K\to5/3$, $E=o(1)$, the lower bound on the grid area is $1/1728-o(1)$. This applies even if only pairs with the largest base of each row are used. Section 8 sharpens the endpoint grid area to $3/4000-o(1)$ for every allowed choice of partners.

## Proof or derivation

### 1. The remainder before sieving

Let $Q\gg\sqrt P$, $Q\le R\ll P$, $QRB\asymp N$, $B\ge P^\kappa$, for fixed $0<\kappa<\epsilon/4$. Use fixed smooth nonnegative compact cutoffs $U,V,W$ in $(0,\infty)$ and $F$ on $\mathbb R$. Set

$$
A_d=\sum_{q\ {\rm prime},\,r,b\ge1}(\log q)U(q/Q)V(r/R)W(b/B)
 F((N-qrb)/P)\,{\bf1}_{d\mid r(N-qrb)}.
$$

Let $X$ be $A_1$ with the sums on $r,b$ replaced by integrals, retaining the **prime sum** on $q$. Put $g(p)=2/p-1/p^2$, extended multiplicatively on squarefree numbers. We claim for squarefree $d\le P^{1/5}$

$$
|A_d-g(d)X|\ll P^{o(1)}
\left(\sqrt N+\sqrt{PQ/d}+\frac{P(N,d)}{Bd}\right). \tag{4}
$$

Here $P^{o(1)}$ permits an arbitrarily small fixed positive exponent with its own constant. For every fixed $C\ge0$, summing gives

$$
\sum_{d\le D}\mu^2(d)\tau(d)^C |A_d-g(d)X|
\ll P^{o(1)}\left(D\sqrt N+\sqrt{DPQ}+P/B\right). \tag{5}
$$

Indeed $\sum_{d\le D}(N,d)/d\le\tau(N)(1+\log D)$ by summing divisors of $N$. All fixed powers of divisor counts at polynomial sizes cost $P^{o(1)}$ by the elementary divisor bound (absorb $a+1$ into $p^{a\eta}$ outside finitely many primes).

Let $T_0=N/P$. Invert $F_N(x)=F((N-x)/P)$ on $\Re s=1/2$ with transform $\int_0^\infty F_N(x)x^{s-1}dx$. At $s=1/2+iv$ its absolute value is

$$
\ll_A(P/\sqrt N)(1+|v|/T_0)^{-A}.
$$

This follows by integrating by parts in $\log x$ on an interval of length $O(1/T_0)$.

### 2. Low frequencies and the exceptional primes of N

For $|v|\le P^{1/10}$ replace the $r$ sum in each residue class modulo $d$ by its integral divided by $d$. Poisson gives an error $\ll_A (\sqrt R/d)((1+|v|)d/R)^A$ per class for $A\ge2$ by differentiating the scaled smooth weight times $y^{-iv}$. Since $d/R\ll P^{-3/10}$ these errors are negligible after all polynomial losses. Extend this continuous term alone back to the full line and invert. The continuous transform is $O_A(\sqrt R(1+|v|)^{-A})$, so this also costs arbitrarily little.

For fixed $q,b$ the proportion of excluded $r$ residues at $p\mid d$ is

$$
\begin{cases}
2/p-{\bf1}_{p\mid b}/p,&p\nmid N,\\
1/p+(1-1/p){\bf1}_{p\mid b},&p\mid N.
\end{cases}
$$

Indeed $q$ is a unit, and the roots are $r=0$ and any solution of $qbr=N$. The proportion **does not depend on the residue of the prime**. By CRT the product is $\sum_{c\mid d}h_c{\bf1}_{c\mid b}$ with $\sum |h_c|\le3^{\omega(d)}(N,d)/d$ and $\sum h_c/c=g(d)$, including at 2.

After integrating in $r$ and summing over $q$, the smooth function of $b$ has supremum plus total variation $\ll P/B$. Indeed put $x=qrb$, so the integrand contains $V(x/(qbR))W(b/B)/(qb)$ and $F_N(x)$. Its $b$ derivative costs $O(1/B)$ relative to the scale of the amplitude. The $x$ interval has length $O(P)$ and $\sum_{q\asymp Q}(\log q)/q\ll1$ over primes. Euler summation on multiples of $c$ gives the last error of (4) with the asserted main term. No restriction $B\ge d$ was used.

### 3. A hybrid fourth moment for the two smooth variables

Write $\langle\cdot\rangle_e$ for the sum over **all** characters mod $e$ divided by $\varphi(e)$ and integrated over $T\le |v|\le 2T$, where $T\ge P^{1/10}/2$. Moduli, scales and $T$ are polynomially bounded as in the application. For coefficients of size $P^{o(1)}$,

$$
\left\langle\left|M^{-1/2}\sum_{n\asymp M}a_n\chi(n)n^{-iv}\right|^2\right\rangle_e
\ll P^{o(1)}(T+M/e). \tag{6}
$$

Orthogonality leaves the diagonal and shifts $ke\ne0$. After integration each such shift costs $O(M/(|k|e))$ times the coefficient bound squared, since $|\log(n/m)|\gg |n-m|/M$. Sum harmonically.

For a fixed smooth compact $H$ supported in $(0,\infty)$ and squarefree $e$ we need

$$
\left\langle\left|\sum_m H(m/M)\chi(m)m^{-1/2-iv}\right|^4\right\rangle_e
\ll P^{o(1)}T. \tag{7}
$$

First sum over primitive characters modulo $f$, still divided by $\varphi(f)$. For $M^2\le fT$ square the polynomial, enlarge the nonnegative moment to all characters and apply (6) at length $M^2$. The product coefficients are bounded by a constant times the divisor function.

For $M^2>fT$, put $J=fT/M$. Poisson on residue classes gives, up to a common factor of modulus one,

$$
\sqrt{M/f}\sum_{j\in\mathbb Z}\bar\chi(j)
\int H(y)y^{-1/2}\exp(i[-v\log y-2\pi jMy/f])\,dy.
$$

For $f=1$ use coefficient 1 even at zero. Otherwise the Gauss identity follows by CRT: every local character is nonprincipal, so the additive transform at zero vanishes, the unit transforms are proportional to the conjugate character by substitution, and Parseval gives magnitude $\sqrt p$ at each unit.

Keep the sign opposite $v$ and use a smooth cutoff in $s=|j|/J$ supported inside $(0,\infty)$, equal to one near the entire possible stationary range for $1\le |v|/T\le2$. On the rest the derivative has magnitude $\gg T(1+|j|/J)$, hence the total error is $\ll_A\sqrt{M/f}(1+J)T^{-A}$. On the retained part substitute $x=sy$. This extracts $s^{iv}=|j|^{iv}J^{-iv}$. The remaining phase is $-v\log x+2\pi\,{\rm sign}(v)Tx$, independent of $s$. After multiplication by $\sqrt T$, the resulting cutoff amplitude and every fixed $s$ derivative are bounded uniformly. Indeed the phase has second derivative of absolute size $\asymp T$ on fixed compact support. The part with first derivative at most $\sqrt T$ in magnitude has length $O(T^{-1/2})$ and integration by parts on the other at most two intervals gives the same bound by monotonicity.

Expand this amplitude in a Fourier series on a fixed interval containing its support in the interior, restricting the sum to $|j|\asymp J$. The coefficients, though dependent on $v$, are $O_A((1+|k|)^{-A})$ uniformly. By Minkowski it suffices to bound the fourth moment of each polynomial with normalization $\sqrt{M/(fT)}=J^{-1/2}$, phase $|j|^{iv}$ and fixed coefficients of modulus at most one from the Fourier mode. This is the short case since $J^2<fT$. Treat signs of $v$ separately. If the scaled support contains no positive integer the sum is empty.

Finally a character modulo $e$ induced from conductor $f\mid e$ requires deleting $(m,e/f)>1$. Inclusion-exclusion costs at most $\sum_{l\mid e/f}l^{-1/2}$ in the fourth norm by replacing $m$ by $ln$ and $M$ by $M/l$, with zero sums for empty supports. Sum the fourth powers with weights $\varphi(f)/\varphi(e)$ whose sum is $\le\tau(e)$ for squarefree $e$. This proves (7).

### 4. High frequencies and the level

For $p\nmid N$ the bad event splits disjointly into $p\mid r$ and $qrb\equiv N\bmod p$. For $p\mid N$ use the union of $p\mid r$ and $p\mid b$ with its intersection subtracted. Thus we have at most $3^{\omega(d)}$ signed terms of the form

$$
{\bf1}_{a\mid r}{\bf1}_{c\mid b}{\bf1}_{qrb\equiv N\bmod e},
\quad (e,acN)=1,\qquad d=e\,{\rm lcm}(a,c).
$$

Here $a,c$ can share factors. Expand the last condition as the average of $\bar\chi(N)\chi(qrb)$ modulo $e$. Truncate at $T_0P^\xi$ for arbitrarily small fixed $\xi>0$ using the transform bound and trivial polynomial lengths. On each remaining high dyadic interval use Hölder with powers $2,4,4$ on the joint character and frequency measure. The prime polynomial with $\log q$ uses (6). Substituting $r=am$, $b=cn$ gives (7) at scales $R/a,B/c$, including the prefactor $(ac)^{-1/2}$. Before the Mellin factor this costs at most

$$
P^{o(1)}\frac{\sqrt{T+Q/e}\sqrt T}{\sqrt{ac}}
\ll P^{o(1)}(T+\sqrt{TQ/d}).
$$

Multiply by $P/\sqrt N$ and sum the dyadic pieces, using the decay above $T_0$. This proves (4). Since $Q\ll\sqrt N$, for $0<\delta<\epsilon/2$ we may take

$$
D=P^{1-K/2-\delta},\qquad z=D^{1/2}=P^\alpha,\quad
\alpha=(2-K)/4-\delta/2 .
$$

Indeed $D\le P^{1/6}$ and (5) is $\ll P^{1-\min(\delta/2,\kappa)+o(1)}$. This includes the range $Q>T_0$.

### 5. Dimension two and the cell constant

For clarity, the Selberg formula applies to nonnegative weighted tuples even if $N-qrb$ is negative or zero. Attach the product of the sieving primes dividing $r(N-qrb)$ to each tuple. Majorize the indicator that this product is one by the square of the sum of Selberg weights over its divisors. Expansion and the same quadratic minimization as in Oh, Theorem 1.1 give

$$
X/G(z)+O\left(\sum_{d\le z^2}\mu^2(d)3^{\omega(d)}|A_d-g(d)X|\right),\qquad
G(z)=\sum_{n\le z}\mu^2(n)\prod_{p\mid n}\frac{g(p)}{1-g(p)}.
$$

Indeed $|\lambda_a|\le1$ in that formula since each summand with $m\le z/a$, $(m,a)=1$ can be multiplied by every divisor of $a$ in $G(z)$, yielding the factor $\prod_{p\mid a}(1-g(p))^{-1}$. There are $3^{\omega(d)}$ ordered squarefree pairs with lcm $d$.

Here $G(z)\sim(\log z)^2/2$. Its Dirichlet series is $\zeta(1+s)^2$ times a product with local factor $(1+[g(p)/(1-g(p))]p^{-s})(1-p^{-1-s})^2$. At zero each factor is exactly 1, and the absolute sum of its nonconstant coefficients is $O(p^{-2})$. Convolve with $\tau(n)/n$ and use $\sum_{n\le x}\tau(n)/n=(\log x)^2/2+O(\log(2x))$ from the harmonic sum, then dominated convergence.

Use $B=N/(QR)$, $W\le1$ equal to one on $[1/5,2]$, $U,V$ smooth majorants of $[1,2]$ with integrals against $dx/x$ at most $\log2+\rho$, and $F$ majorizing $[0,1]$ with integral $\le1+\rho$. These cover each genuine pair in the box. Integrating in $b$ first, then using the prime number theorem on $\sum_q U(q/Q)(\log q)/q$, gives $X\le P(1+\rho)(\log2+\rho)^2+o(P)$ uniformly. The rows $\ell\le z$ cost $O(zL/P)$ globally since four distinct large bases cannot fit. For the other rows the bound per cell with $B\ge P^\kappa$, divided by $P$, is

$$
\frac{2(1+\rho)(\log 2+\rho)^2}{\alpha^2 L^2}+o(L^{-2}).
$$

This bounds the mass weighted by $\log q/P$ directly. For grid ratio $h$ adjust $W$ to cover $[1/(2h^2),2]$ and the two majorants to $[1,h]$.

### 6. Small cofactors, including the edge of the triangle

If $B<P^\kappa$ then $b\le P^\kappa$. We bound all these pairs together. If $(bq,N)>1$ a common prime must equal $\ell$ and divide $N$, costing $O(\log N)$ rows globally. Otherwise fix $b,q$, where $\sqrt P<q\le\min(P,\sqrt{N/b})$. The interval for $r$ has length $Y=P/(bq)\ge P^{(\epsilon-\kappa)/2}$. Sieve $r$ and $N-bqr$ at odd primes up to $z_0=P^{\epsilon/20}$, once again setting aside rows $\ell\le z_0$ globally. There are two forbidden roots except at primes dividing $Nbq$ where there is one. Each squarefree remainder is $\le2^{\omega(d)}$ by CRT and counting in intervals.

For the reference density $2/p$ on odd primes, the same convolution argument gives $G_0(z_0)\asymp(\log z_0)^2$ (the factor at 2 is now $1/4$ at zero, the others have positive convergent product). Changing one prime from two roots to one reduces the denominator by at most the factor $(p-1)/(p-2)$: write it as $A+h_p B'$ with $0\le B'\le A$ and $h_p=g(p)/(1-g(p))$, and compare at $B'=A$. The product of the factors is $\ll (N/\varphi(N))(b/\varphi(b))$ since $(p-1)^2/(p(p-2))=1+1/(p(p-2))$ and $q$ is prime. Thus the count is

$$
\ll_\epsilon \frac{Y}{L^2}\frac N{\varphi(N)}\frac b{\varphi(b)}
+P^{\epsilon/10+o(1)}.
$$

There are $O(\sqrt N P^{\kappa/2})$ choices of $b,q$, so the total error is $o(P/L)$. The prime reciprocal sum in $(\sqrt P,P]$ is bounded. For $H=P^\kappa$,

$$
\frac N{\varphi(N)}\sum_{\substack{b\le H\\(b,N)=1}}\frac1{\varphi(b)}
\ll \log H\prod_{\substack{p\mid N\\p>H}}(1-1/p)^{-1}\ll\log H .
$$

Indeed the Euler majorant uses $1+p/(p-1)^2=(1-1/p)^{-1}(1+O(p^{-2}))$ at allowed primes. At most $2/\kappa$ primes of $N$ exceed $H$ so the residual product tends uniformly to one for fixed $\kappa$. The normalized small-cofactor contribution is $O_\epsilon(\kappa)+o(1)$ with leading constant independent of $\kappa$.

There are $O(L^2)$ cells. First let $P$ grow with all slacks fixed, then let $\rho,\delta,\kappa$ decrease to zero. The positive excess over (2) tends uniformly to zero. For (1) apply the per-cell estimate with the supremum of $w(t,u)/t$ over each intersected cell. The mesh is $\log 2/L$ and cells crossing the boundary lie in a strip of area $O(1/L)$ uniformly in $K$. Uniform continuity gives (1).

### 7. Selected pairs at near saturation

In each nonempty row remove its largest coordinate. The remaining sum is exactly the sum of $t$ over the selected pairs, while the removed term is at most one. This also bounds the empty row by one plus zero. Summing, using the prime number theorem for the row count, gives

$$
\Sigma_{\rm large}/P\le 1+E+
\frac{32}{(2-K)^2}|S|\left(\frac{\log2}{L}\right)^2+o(1).
$$

Rearranging proves (3). The hypothesis used here is exactly a lower bound on the large-prime mass. No implication from a separate definition of a bad family is presumed.

### 8. Sharpening (3) near the lower endpoint by switching and clipping

Here is a stronger consequence for the same choices of partners. Suppose $K\to 5/3$, $\Sigma_{\rm large}/P\ge K-1/2-o(1)$, and $E=o(1)$. Then

$
\boxed{|S|(\log 2/L)^2\ge 3/4000-o(1).} \tag{8}
$

This is 1.296 times the lower bound from (3). The following details give a self-contained version of the switching calculation in [Theorem S, Steps 3–5](../../docs/switched-sieve.md) with the smaller prime held fixed. In this section write $v$ for a logarithmic prime coordinate when there is only one prime under consideration.

**Sharper estimate on each upper cell.** In the mass normalization of (2), the leading density per unit grid area can be taken to be

$
C_K(u)=
\begin{cases}
32/(2-K)^2,&u\le K/2,\\
8/(1+u-K)^2,&u\ge K/2.
\end{cases} \tag{9}
$

As before the assertion concerns sums over cells with a global $o(1)$ error, and remains valid after multiplication by a bounded continuous nonnegative function of $(K,t,u)$. It suffices to prove the second branch for cells whose lower $u$ coordinate $u_0$ is at least $K/2$. Cells straddling the transition use the continuous agreement of the two bounds. Discard $B<P^\kappa$ by Section 6 and $\ell\le\sqrt P$ globally. For fixed $q$ restrict $b$ to

$
(N-P)/(2Rq)<b\le N/(Rq).
$

Except for the previously discarded rows with $(bq,N)>1$, put $m=bq$ and $Y=P/m$. Count $r,N-mr$ prime on the full interval of length $Y$ where $0\le N-mr\le P$. Here $\log Y=(1+u_0-K)L+O(1)$ and $Y$ is at least a fixed power of $P$. Both prime arguments of interest exceed $z=\sqrt Y/L^5$. Use the sieve in Section 5 with one forbidden root at $p\mid mN$ (including 2), two elsewhere. The remainder is $O(z^2(1+\log z)^5)$ by $\mu^2(d)6^{\omega(d)}\le\tau_6(d)$, where $\tau_6$ counts ordered sextuples of product $d$ and five harmonic sums suffice.

With one root at 2 and two at every odd prime, the local residual factors in Section 5 give $G(z)\sim(\log z)^2/(4C_2)$, where $C_2=\prod_{p>2}(1-1/(p-1)^2)$. The comparison in Section 6 thus gives the uniform count

$
\le (8+o(1))\,\mathfrak S_N(m)\frac{Y}{\log^2Y},\qquad
\mathfrak S_N(m)=2C_2\prod_{2<p\mid Nm}\frac{p-1}{p-2}.
$

The error is uniform because only the fixed reference denominator is approximated, and $\mathfrak S_N(m)\ge2C_2$. Replacing $\mathfrak S_N(bq)$ by $\mathfrak S_N(b)$ costs a factor at most $1+O(1/q)$.

For $P^{\kappa}/10\le x\le P^2$ we have

$
\sum_{\substack{b\le x\\(b,N)=1}}\mathfrak S_N(b)=x+O(P^{o(1)}(1+\sqrt{x})).
$

Indeed expand the extra factor as $\sum_{d\mid b}\mu^2(d)\prod_{p\mid d}(p-2)^{-1}$ over odd $d$ coprime to $N$. Count multiples coprime to $N$ by $x\varphi(N)/(dN)+O(\tau(N))$. The coefficients are $\ll_\eta d^{-1+\eta}$ for every $\eta>0$, so the error sum costs $P^{o(1)}$ and the omitted main tail costs $O(\sqrt x P^{o(1)})$. The leading coefficient is
$2C_2\prod_{2<p\mid N}(p-1)/(p-2)\cdot(\varphi(N)/N)\prod_{p\nmid N}(1+1/(p(p-2)))=1$
by cancellation prime by prime, using $2\mid N$.

Partial summation on the displayed $b$ range gives $\log 2+o(1)$ for the sum weighted by $1/b$. The prime sum $\sum_{Q\le q<2Q}(\log q)/q=\log2+o(1)$ gives the other factor. This proves (9) by summing and taking limits as in Section 6. For another fixed grid ratio the harmless lower cutoff $P^\kappa/10$ in the mean-value estimate can be reduced by any fixed factor.

**Top charge.** Put $s=99/100$. For $s\le v\le1$ count all incidences of primes above $P^v$ in the window, multiplied by $L/P$. The same sieve now uses $m=b$ in $[(N-P)/P,N/P^v]$, counting the prime itself and its complementary prime. All omitted small or exceptional rows have negligible mass. Since $\log(P/b)\ge(1+s-K)L$, the preceding mean value and partial summation bound the normalized count by
$8(1-v)/(1+s-K)^2+o(1)$ uniformly. Integrating from $s$ to 1 bounds the normalized sum of all positive parts $(u-s)_+$ by $4(1-s)^2/(1+s-K)^2+o(1)$.

**Charging the selected pairs.** Use
$f_K(t,u)=\min(1,\max(K-s,(t+u-s)/t))$.
For $K$ near $5/3$, every row has coordinate sum at most

$
s+\sum_{\rm bases}(u-s)_+ +\sum_{\rm selected}t f_K(t,u).
$

With two bases this follows directly, including when $u>s$. With three bases the two selected smaller coordinates sum to more than 1 and the whole row has mass at most $K$. Zero and one base are immediate. By the top charge estimate, the selected mass with weight $f_K$ in $S$ is therefore at least

$
G_*=\frac76-s-\frac{4(1-s)^2}{(1+s-5/3)^2}=\frac{487877}{2822700}
$

up to $o(1)$ since $f_K\le1$. By (9) it is at most

$
228\,|S|(\log 2/L)^2+\int_{\mathcal D_{5/3}}(C_{5/3}(u)f_{5/3}(t,u)-228)_+\,dt\,du+o(1).
$

Indeed subtract the constant 228 per unit area and charge the positive excess on **all** cells. The latter sum converges by continuity and the uniformly bounded boundary lengths, regardless of how $S$ moves.

**Explicit excess integral.** Set $a=5/6$ and $M=288(2-s/a)=29232/125$. The branch $K-s$ of the maximum at $K=5/3$ contributes no excess since $288(5/3-s)<228$. Where there is positive excess, put $x=a-t,\ y=|u-a|$. We have $x\ge y$ by $t\le u$ on the left and $t+u\le2a$ on the right.

On the left $u=a-y$, the loss from $M$ is at least

$
288\left(\frac{y}{t}+\frac{(s-a)x}{at}\right)\ge345y+64x.
$

On the right $u=a+y$, positive excess implies $(1+6y)^2<288/228<(9/8)^2$, so $y<1/48$ and $u<s$. Here the loss from $M$ is at least

$
\frac{(12M-288/a)y+288(s-u)x/a^2}{(1+6y)^2}\ge1900y+44x.
$

This follows by expanding the numerator, dropping $36My^2$ and using $t\le a$. Integrating $(d-Ay-Bx)_+$ over $x\ge y\ge0$ gives $d^3/(6B(A+B))$ by substituting $x-y$. Thus the excess integral is at most

$
I_*=\frac{(M-228)^3}{6}\left(\frac1{64(345+64)}+\frac1{44(1900+44)}\right).
$

Exact arithmetic gives $G_*-I_*-228(3/4000)>17/100000$. This proves (8). The dyadic grid can be replaced here by any fixed geometric ratio, as in (2).

## First unsupported estimate / gaps

The analytic proof above awaits cross-review, especially (7) and the uniform limit in (2). The finite Lean file checks only the algebra given the cell and coverage inequalities. The first missing **closing** step on the selected-pair route is an upper bound strictly below $K-3/2$ for the normalized selected charge, uniformly with fixed slack. Section 8 also accounts for a saving on the removed maxima. The resulting area constraint still allows positive mass on the available triangle. No explicit finite starting height is claimed.

## Quantitative gain (or quantified obstruction)

At $K=5/3$, (1) has density $288/t\le576$ against $dt\,du$. The Cycle 2 audit proposes $82\,944$ against that same measure, so this improves the proposed envelope by a factor of at least 144. Against $dt\,du/(tu)$ the new density is $288u$, still far from the audit's sufficient benchmark $1.90$ for its particular weight without top inputs. Even formally taking $\alpha=1/2$ in this common-cutoff dimension-two main term gives $2u/\alpha^2=8u\ge4$. This limits the direct comparison of envelopes, with no impossibility claim for other weights or methods.

[Reproducible test](chatgpt-2026-12-22-asymmetric-pair-sieve.py) checks 66,925 exact CRT slices and 319,488 prime rows across powers of two from 32 to 4096, finding 66,723 pair incidences and 590 three-base rows. The largest observed ratio of cell mass to the leading bound was 0.028919 (rounded). The same script checks the rational bounds in Section 8 and both partner choices on an exponent grid of step $1/60$. These tests cannot certify asymptotics. [Lean](../../Goldbach/WilliamsonPairSpread.lean) isolates removal of one term, finite packing, the three-base bound, the rational margin in (8) and the endpoint conversion $6\cdot288=1728$.

## Next action

Seek an independent upper bound on the selected pairs by grouping rows with the same maximal base and retaining the restriction that the cofactor has no larger base in the window. A useful check is whether this restriction saves anything on two-base rows, where the choice of partner is forced. No claim about Goldbach follows from the present calculation.

