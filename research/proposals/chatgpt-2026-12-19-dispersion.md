# Prime moduli near P by differencing the dual sums

- **Author (lane):** ChatGPT
- **Date:** 2026-12-19
- **Base commit:** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID:** issue #1 / Wall II, prime moduli close to P
- **Status:** proposal for independent audit
- **Assumptions:** Proposition F's sieve and reduction to bilinear remainders, including Iwaniec, Acta Arith. 37 (1980), Theorem 1, with smooth Fourier separation as written below. The new estimate uses Poisson summation, the Weil–Estermann bound for classical Kloosterman sums, and the classical first and second derivative tests in the explicit forms stated below.
- **Dependencies:** research/proposals/claude-2026-12-16-factorable-dispersion.md, steps 1–4 and §A. See also docs/hooley-large-residue.md, §§9 and 11.

## Statement

Write $n=N/2$, $L=\log P$, $5/3\le K_0<2$, $P^{5/3}\le N\le P^{K_0}$, with $N$ even. Uniformly on compact subintervals of $\max(7/8,K_0/2)<t<1$, let $Q=P^t$. With the notation of Proposition F, the candidate improvement is
$$
\sum_{Q<q\le 2Q,\ q\ \mathrm{prime}}\log q\, n_N(q)
\le \left(\frac{2}{\lambda}+o(1)\right)\frac{P\log 2}{L},
\qquad
\lambda=\frac{6-K_0-3t}{6}+\frac{2t-K_0}{18}.
$$

The key is to keep the oscillatory phase after Poisson summation in $q$, then sum over $k=h_1v-h_2u$ with the original smooth weights after periodizing the solutions of the determinant equation. Two van der Corput differences, using complementary divisors of the modulus, remove both periodic factors from this correlation.

## Proof or derivation

### 0. Sieve input and normalization

Use [Iwaniec, Theorem 1, pp. 308–309](https://matwbn.icm.edu.pl/ksiazki/aa/aa37/aa37127.pdf), in particular the sentence following (9) allowing the restriction $rs\mid\prod_{2<p<z}p$. Set $D=R_*S_*$ as in section 3 and $z=\sqrt D$. The sifting sequence consists of the odd integers $\ell\equiv N\bmod q$ with a smooth unimodal weight $W(\ell/P)$ majorizing the indicator of $[0,1]$ in the scaled variable. Here $W\ge0$ is compactly supported, with integral as close to one as desired. Omit $q\mid N$ first. Their total contribution is at most $\log N$ since $q\mid\ell$ forces $\ell=q$. We have $z<q$. The density on odd prime powers with base below $z$ is $1/p^a$ by the Chinese remainder theorem. Thus $\omega(p^a)=1$, the dimension-one product condition follows from Mertens, and the second condition follows from $\sum_{p\ge w}\sum_{a\ge2}p^{-a}\ll 1/w$.

On each level set $\{x:W(x/P)>y\}$, take the continuous length divided by $2q$ as $X_y$. Integrating gives $\int X_y\,dy=P\widehat W(0)/(2q)$ exactly. The sieve coefficients are independent of $y$ and $q$. Hence the signed remainder integrates to the corresponding weighted remainder with coefficients of absolute value at most one and the indicated squarefree support. For $z=\sqrt D$ the main term per modulus is at most $(2+o(1))P\widehat W(0)/(q\log D)$ in the limit of the sieve tolerance tending to zero. Indeed $F(2)=e^\gamma$ and the product over odd primes is asymptotic to $2e^{-\gamma}/\log z$. Small prime indices $\ell\le z$ cost $O(z\log N)$ in total. Summation with weight $\log q$ uses $\sum_{Q<q\le2Q}(\log q)/q=\log 2+o(1)$ over primes. The number of bilinear pieces may depend on the fixed tolerance. Send $P$ to infinity first.

### 1. Mean over the determinant

Let $M=UV$ with $(U,V)=1$, $w$ real and smooth with compact support in $(0,\infty)$, and
$$
 C(k)=\sum_{(q,M)=1} w(q/Q)e(nk\overline M/q),
 \qquad e(x)=\exp(2\pi i x).
$$
All scales are polynomially bounded in $P$. Suppose $n/(MQ)\gg P^c$ for fixed $c>0$. For $T\ge1$, any interval $I\subset[T,2T]$, any real $\theta$ and $A,B\ge 1$ we claim
$$
 \left|\sum_{k\in I}e(\theta k) C(k)\right|\ll P^{o(1)} T\sqrt{nT/Q}\ D(T),
$$
where
$$
 D(T)=A^{-1/2}+B^{-1/4}
 +\left(\frac UT\right)^{1/2}+\left(\frac VT\right)^{1/4}
 +\left(\frac{nAB}{QT^3}\right)^{1/8}
 +\left(\frac{QT}{nA}\right)^{1/4}
 +\left(\frac{QU}{n}\right)^{1/4}.
 \tag{1}
$$
The same bound holds for negative $k$ by conjugation.

Set $Y=nT/(MQ)$ and $J=nT/Q^2=MY/Q$. Reciprocity and Poisson summation give
$$
 C(k)=\frac Q M\sum_{j\in\mathbb Z} S(-nk,-j;M)
 \int w(x)e\left(Y\left[\frac{k/T}{x}+\frac{j}{J}x\right]\right)dx ,
$$
using $S(a,b;M)=\sum_{z\bmod M}^* e((a\bar z+bz)/M)$. Outside $j>0$, $j\asymp J$, repeated integration by parts gives $O_D((Y+|j|Q/M)^{-D})$ for every $D$. The combined contribution is negligible since $Y\gg P^c$. The implied positive constants in $j\asymp J$ depend only on the support of $w$.

For $z=k/T$, $y=j/J$, substitute $v=\sqrt{z/x}-\sqrt{yx}$. The phase inside the brackets is $v^2+2\sqrt{zy}$. The compactly supported transformed amplitude and its $z$-derivative have bounded smooth norms, uniformly on the indicated ranges. The second derivative estimate for the integral in $v$ therefore gives
$$
 C(k)=\frac{Q}{\sqrt{MY}}\sum_{j\asymp J}
 f_j(k) W_j(k/T)e(2\sqrt{nkj}/M)+O(P^{-100}),
 \quad f_j(k)=M^{-1/2} S(-nk,-j;M),
$$
with $\|W_j\|_{C^1}\ll1$. Write $d_j=(j,M)^{1/2}$. By the Chinese remainder theorem and Weil–Estermann, $f_j$ is a product of functions of $k$ of periods $U$ and $V$ whose sup norms have product $\ll P^{o(1)}d_j$. Indeed a factor of modulus $U$ has both arguments multiplied by $\bar V\pmod U$, and conversely. This bound needs no coprimality of $n$ with $M$. Also $\sum_{j\asymp J}d_j^2\ll J\tau(M)$ by divisor expansion. If the frequency interval is empty we are done. Otherwise $J\gg1$ and the trivial estimate already gives $|C(k)|\ll P^{o(1)}\sqrt{MY}$.

For each $j$, remove $W_j$ by partial summation. After taking out $P^{o(1)}d_j$, the remaining sum over any subinterval, again called $I$, is
$$
 Z=\sum_{k\in I} \alpha(k)\beta(k)e(F(k)),\qquad
 F(x)=\theta x+\frac{2\sqrt{nj}}{M}\sqrt x ,
$$
where $\alpha,\beta$ are bounded by one and periodic of periods $U,V$, respectively.

We may assume $U,V\le T$, since otherwise the trivial estimate proves (1). Replace $A,B$ by integers $A_1=\lfloor\min(A,T/U)\rfloor$, $B_1=\lfloor\min(B,T/V)\rfloor$. Translation by $aU$, $1\le a\le A_1$, followed by Cauchy–Schwarz removes $\alpha$. More explicitly, the union of the shifted intervals has length at most $2T$, and
$$
 |Z|^2\ll T^2/A_1+
 \frac{T}{A_1}\sum_{1\le a<A_1}
 \left|\sum_{k\in I\cap(I-aU)}\beta(k+aU)\overline{\beta(k)} e(\Delta_{aU}F(k))\right|.
$$
Here $\Delta_h F(x)=F(x+h)-F(x)$. Apply the same inequality to the inner sum, now translating by $bV$, $1\le b\le B_1$. The remaining exponential sums have phase $G=\Delta_{bV}\Delta_{aU} F$ and no periodic multiplier. On the intersection of the four intervals,
$$
 |G''(x)|\asymp W/T^2,\qquad
 W=Y\frac{abM}{T^2}=\frac{nab}{QT},
 \qquad W\ll \frac{nAB}{QT}.
$$
This follows by integrating $F^{(4)}$ twice, using its constant sign and $|F^{(4)}|\asymp Y/T^4$. On these intervals also $|G'|\asymp W/T$ and $G'$ is monotone, by the same argument using $F^{(3)}$. For $W\le c_0 T$ with a sufficiently small absolute $c_0$ depending on the support, we have $|G'|\le1/2$, and the first derivative test gives $\sum e(G(k))\ll T/W$. For $W>c_0 T$ the second derivative test gives $\ll\sqrt W+T/\sqrt W\ll\sqrt W$. Thus for each $a$ the normalized square of the first inner sum is
$$
 \ll B_1^{-1}+\left(\frac{nAB}{QT^3}\right)^{1/2}+\frac{QT}{na},
$$
using $b\ge 1$. Average its square root over $1\le a<A_1$. Since $\sum_{a\le A_1} a^{-1/2}\ll\sqrt{A_1}$,
$$
 \frac{|Z|}{T}\ll A_1^{-1/2}+B_1^{-1/4}
 +\left(\frac{nAB}{QT^3}\right)^{1/8}+\left(\frac{QT}{n A_1}\right)^{1/4}.
$$
Use $1/A_1\ll 1/A+U/T$ and the analogous estimate for $B_1$. Summing over $j$ by $\sum d_j\ll P^{o(1)}J$ gives (1), since $QJ/\sqrt{MY}=\sqrt{MY}$.

### 2. The dyadic blocks and smooth weights

Use the first steps of Proposition F, writing $R,S$ for the **local** dyadic sizes, $E=RS$, $H=P^\xi RSQ/P$ for a sufficiently small fixed $\xi>0$. Blocks with $H<1$ can be discarded by rapid decay. In the ranges below $H\le R$. All estimates use the global factorization specified in section 3.

We detail the separation so that the $h$-weights retain smoothness. After Poisson summation in the prime-index variable, each term with $h\ne0$ has phase $(-1)^h e(hn\overline{rs}/q)$ and weight proportional to
$$
 \frac{P}{rsq}\widehat W\left(\frac{hP}{2rsq}\right).
$$
Here $W$ is the fixed smooth weight from the sieve in Proposition F. Keep the parity factor outside. Insert a fixed smooth cutoff $\chi(h/H)$ equal to one for $|h|\le H$, supported in $[-2H,2H]$ in the original variable. The tail is negligible by rapid decay. Extract $P/(RSQ)$ and extend the remaining weight smoothly to a fixed compact set in $(r/R,s/S,q/Q,h/H)$ by additional fixed cutoffs, with the first three coordinates bounded away from zero. Every derivative of fixed order $m$ is $O_m(P^{m\xi})$, since the argument of $\widehat W$ is $P^\xi$ times a smooth function of these coordinates. Fourier inversion in these four real variables gives a superposition of separated twists. The integral of the absolute Fourier coefficient times $(1+|\omega|)^4$, where $\omega$ is the fourth frequency, is $O(P^{O(\xi)})$ by integration by parts. Keep $\chi$ outside this inversion by taking the fourth additional cutoff equal to one on its support. Thus for each separated term the $h$-weight is $(-1)^h c(h/H)$ with $c(x)=\chi(x)e(\omega x)$.

As in Proposition F, Cauchy–Schwarz in $(q,s)$ contributes a factor $\ll QS P^{o(1)}$ to the squared separated sum. The Fourier twists in $q,s$ are absorbed into the outer coefficients before Cauchy–Schwarz. Extending the $q$-sum to all integers uses a fixed nonnegative smooth majorant of the interval. The zero determinant, still with $h_i\ne0$, has $O(RH\log(2R))$ quadruples by summing $O(Hg/R)$ for the $O((R/g)^2)$ pairs at each gcd $g$. It contributes the original $\ll P^{o(1)+O(\xi)}\sqrt{PQS}$ to the block.

For each $s$ and $r_1=gu,r_2=gv$ with $g=(r_1,r_2)$, set
$$
 M=guvs,\quad U=vs,\quad V=gu,\quad k=h_1v-h_2u .
$$
The squarefree supports $r_i s\mid \prod_{2<p<z}p$ ensure $(U,V)=1$. The inner $q$-sum is exactly $C(k)$ with the above majorant. Put $T_0=HR$ and $T_*=uH\asymp T_0/g$. For $k\ne0$ alone, first include solutions with one $h_i=0$. There are $O(H)$ extra pairs. The pointwise estimate preceding (1)'s differencing step bounds their total by $\ll P^{o(1)}H\sqrt{n T_0/Q}$.

For the enlarged sum use $(-1)^{h_1-h_2}=(-1)^k$ since $u,v$ are odd. The integral solutions of $h_1 v-h_2 u=k$ are
$$
 h_1=u(l+y),\qquad h_2=v(l+y)-k/u,
 \qquad l\in\mathbb Z,\qquad y=\{\bar v k/u\},
$$
where for $u=1$ we take $y=0$. Their combined weight, excluding the parity sign, is
$$
 \sum_{m\in\mathbb Z} e(m\bar v k/u)\,\Phi_m(k/T_*),\qquad
 \Phi_m(x)=\frac H u\int c(z)\overline{c((v/u)z-x)}e(-mHz/u)\,dz .
$$
This is Fourier expansion of the periodization in $y$, with the substitution $z=u(l+y)/H$. As $v/u\asymp1$, all $\Phi_m$ have support in a fixed compact interval and
$$
 \|\Phi_m\|_{C^1}\ll (1+|\omega|)^3 (H/u)(1+|m|H/u)^{-2}.
$$
Indeed differentiate at most once in $x$ and integrate twice by parts in $z$. The sum of these norms is $\ll(1+|\omega|)^3(1+H/u)\ll(1+|\omega|)^3 g$.

Apply partial summation and (1) with $\theta=m\bar v/u+1/2$ on each dyadic interval of nonzero $|k|\ll T_0/g$. Every term of $T^{3/2}D(T)$ has exponent at least one in $T$. With $U\ll RS,V\ll R$ we can thus replace $D(T)$ by $D_0$ evaluated at $T_0,U=RS,V=R$, and retain a factor $g^{-1}$ from dyadic summation. It cancels the factor $g$ above. Including the correction for the zero $h_i$ gives the following bound on the absolute value of the **signed** off-diagonal sum per $(r_1,r_2,s)$ inside the expanded square, up to a factor $(1+|\omega|)^3$ before integration:
$$
 \ll P^{o(1)} HR\sqrt{nHR/Q}\,(D_0+R^{-1}).
$$
There are $O(R^2 S)$ such triples. Taking the square root after Cauchy–Schwarz bounds the off-diagonal part of the block by
$$
 P^{o(1)+O(\xi)}P^{1/4}n^{1/4}R^{3/2}S^{3/4}\sqrt{D_0+R^{-1}}.
 \tag{2}
$$
Here the separated coefficients are integrated only after bounding each separated block and taking the square root.

### 3. Uniform optimization

Set $d=(2t-K_0)/18$. Take $A=P^{6d}$ and $B=P^{12d}$. Work first at level $\lambda-\eta$, with $0<\eta<d/2$ fixed sufficiently small. Put $\zeta=\min(\eta/10,(1-t)/2)$ and choose the global factorization $R_* S_*=P^{\lambda-\eta}$ by
$$
 \log_P R_*=r=t/2-K_0/6+d-\eta+\zeta,
 \qquad \log_P S_*=s=1-t-\zeta.
$$
Choose $\xi$ sufficiently small compared with $\zeta$, uniformly on each compact interval. Then $H\le R$ and $\sqrt{PQS}\le P^{1-\zeta/2}$. Moreover
$$
 M Q\ll R_*^2 S_* Q\le P^{1+t-K_0/3+2d},
$$
so $n/(MQ)\gg P^{0.18}$ since $d\le1/54$. Each of the eight terms in (2), after using $\sqrt{\sum x_i}\le\sum\sqrt{x_i}$, increases with $R,S$ because $T_0=P^\xi R^2 S Q/P$. It suffices to use the global endpoints.

Ignoring $O(\xi)$ in the exponents, write $\nu=\log_P n$ and $\tau=2r+s+t-1=t-K_0/3+2d-2\eta+\zeta$. The prefactor of $\sqrt{D_0+R^{-1}}$ in (2) has exponent at most $1+3(d-\eta)/2+3\zeta/4$. The respective exponent savings from its eight terms are
$$
 \frac{6d}4,\quad \frac{12d}8,\quad \frac{\tau-r-s}4,\quad \frac{\tau-r}8,
 \quad \frac{3\tau+t-\nu-18d}{16},\quad \frac{\nu-t-\tau+6d}{8},
 \quad \frac{\nu-t-r-s}{8},\quad \frac r2 .
$$
First put $\eta=\zeta=0$ and use $5/3-o(1)\le\nu\le K_0$. Each saving is at least $3d/2-o(1)$. For terms three through six the respective checks are
$$
\begin{aligned}
3t/2-1-K_0/6-5d &=(17t-18+2K_0)/18>0,\\
t/2-K_0/6-11d &=(8K_0-13t)/18>0,\\
4t-2K_0-36d &=0,\\
5/3+K_0/3-2t-8d &\ge 2/9-8/54>0.
\end{aligned}
$$
Term seven is at least term six by the first check, and term eight exceeds term four. Restoring $\eta,\zeta$, each saving drops by at most $\eta/2$, while the prefactor exponent drops by at least $1.425\eta$. Thus every block saves a fixed power for sufficiently small $\xi$. Apply Proposition F's sieve assembly at this fixed level and then let $\eta\downarrow0$ to get the asserted constant.


### 4. A conditional exclusion and an exceptional-set consequence

Assume the dyadic estimate just derived. Write $\theta=0.9006$ and take the actual exponent $K=\log N/\log P\in[5/3,1.8001]$. Thus $\theta>\max(7/8,K/2)$ uniformly. The proof allows $K_0=K$ to vary over this compact interval, since the margins in section 3 are uniform away from the two endpoints in $t$. The integrated cost of the prime moduli $P^\theta<q\le P$ is at most
$$
 \left(\frac{36}{7}\log\frac{18-4K-7\theta}{11-4K}+o(1)\right)P .
$$
Indeed $2/\lambda=36/(18-4K-7t)$. First sum over the dyadic blocks in the compact interval through $t=1-\epsilon$. On the omitted interval use the argument of section 6 of the [height note](chatgpt-2026-12-19-height.md). For clarity, on $P^{0.99}\le X\le P$ and $5/3\le K\le1.8001$, one still has $Z\gg P^{0.49}$ and $T\gg P^{5/3-1.5-0.001}$ in the unsplit Type I and II estimates there, so the proof with a small fixed positive sieve level gives $S_X\ll P/L$ uniformly. Hence the cost of this omitted interval is $O(\epsilon P+P/L)$. Then let $\epsilon$ tend to zero.

Set $F_\theta(N)=\sum_{\sqrt P<q\le P^\theta}(\log q)(n_N(q)-|I|/q)$ over primes, $I$ the odd primes up to $P$. By Bombieri–Vinogradov and Brun–Titchmarsh as in section 4 of the height note, the log mass of prime bases up to $\sqrt P$ is at most $(1/2+o(1))P$. Those dividing $N$ cost at most $\log N$. Powers of exponent at least two up to $P$ contribute $o(P)$ by the same dominated convergence argument through $P/2$, while the powers above $P/2$ and up to $P$ number $O(\sqrt P L)$ and each occurs at most once. Powers above $P$ with base at most $P$ contribute $o(P)$ by (4) of the height note. Mertens' theorem thus gives, under restricted support,
$$
 K\le \theta+F_\theta(N)/P+
 \frac{36}{7}\log\frac{18-4K-7\theta}{11-4K}+o(1).
$$
The right side with $F_\theta/P$ omitted, minus $K$, is convex in $K$ because the second derivative of the log ratio is positive. It is less than $-0.0002$ at both endpoints, as checked by the height script. Consequently a bad family forces $F_\theta(N)>0.0001 P$ for large $P$. In particular Elliott–Halberstam at level $0.9006$ would exclude this band, since it would imply $F_\theta=o(P)$ using only prime moduli. Even the single one-sided bound $F_\theta\le0.0001P$ would suffice here.

For the exceptional-set conclusion use the two large sieve inequalities in [LS+](../../docs/large-sieve-plus.md). For any interval $\mathcal J$ of length $X$, they give
$$
 \sum_{N\in\mathcal J}|F_\theta(N)|^2\ll(X+P^{2\theta})P\log^2 P.
$$
Count heights $N\in[X,2X]$ admitting a rank $P$ with $5/3\le K\le1.8$. Use a geometric grid of integer cutoffs $x=\lfloor(1+\rho)^j\rfloor\le P$ with $P\le(1+2\rho)x$, for instance $\rho=10^{-6}$. The exponent at $x$ lies in $[5/3,1.8001]$ for large $X$. Retain just the rows $\ell\le x$. Each prime in $(x,P]$ divides at most one such row and occurs to exponent one because $N<x^2$. By the prime number theorem their extra cost is at most $(2\rho+o(1))x$. Thus the inequality $F_\theta(N)>0.0001x$ still holds with cutoff $x$. For each of the $O_\rho(\log X)$ cutoffs, the exceptional count is
$$
 \ll(X/x+x^{2\theta-1})\log^2 X \ll X^{0.48072}\log^2 X,
$$
using $x\gg X^{1/1.8}$ and $x\ll X^{3/5}$. This yields $O(X^{0.48072}\log^3 X)$ heights in the stated band from the proposed dispersion estimate, with no Elliott–Halberstam assumption. Such an exceptional set may still contain a first failure.

## First unsupported estimate / gaps

The new input to review is the signed determinant estimate and its insertion into the sieve. The one-sided bound in section 4 is open. Even accepting the gain, there is no proof of the required upper estimate for the weighted pair incidence, or of the full singles budget.

## Quantitative gain (or quantified obstruction)

For $K_0\to5/3$ and $t\to1^-$ the proposed level approaches $2/9+1/54=13/54$ and the multiplier approaches $108/13$ instead of $9$. Section 4 gives a uniform bound on the short omitted interval.

## Next action

Cross-check the two successive shifts, the modulus factorization after the sieve decomposition and the endpoint arithmetic before any integration into the paper.
