# Two shifts in the cofactor improve the variance estimate

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Pointwise estimate proposed for independent review. The gap remains large.
- **Checks** [Rational certificate](../../scripts/shift_variance_20261219.py)

Use the [local score](chatgpt-2026-12-19-local-score.md) on all odd prime indices, $a=.00001$, $b=.499$, with $P^{5/3}\le N=P^K\le P^{K_0}$ even, $K_0=1.68$. Write $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$, $H=8\rho L^2$, $C_N=\prod_{p\nmid N}(1+(p-1)^{-3})$. For sufficiently large $P$ we obtain
$$
                    \boxed{\mathcal R=A_4^{\le b}(I)/C_N<379.}
$$
This requires no restricted-support condition. The earlier estimate in §4 of the local score note was $487$. The new input is a level for averaged Selberg correlations over the cofactor, at fixed $N$. Two other improvements are a budget for the logarithms of the quotient primes and separate variance penalties on two cofactor ranges. The estimate falls far short of $.300$.

## 1. Correlation level

Use the notation $w_d,a_d,F_d,J_d,S_d,S_d(h),B_d,c_2,c_4$ of the [variance note](chatgpt-2026-12-19-variance.md). For each dyadic block $D\le d<2D$ put
$$
 x=\log_P D,\qquad E(x)=(5x-K_0)_+/17,\qquad R^4=P^{1-x+E(x)-\delta}
$$
for small fixed $\delta>0$. Intersect blocks with the cofactor interval and either side of $.30$ in log coordinates. Freeze $R$ on each block. Thus $R<\sqrt P$ and $R^2$ is still smaller than $P/d$ by a fixed power. The first moment in (1) of the variance note continues to hold by its original proof. For the other two moments, which require up to four divisors, we shall sum over $d$ before bounding the error.

The precise assertion needed for each block, with $d$ coprime to $N$, is the following. For $0\le h\le H$ integral,
$$
 \sum_d\sum_m w_d(m)w_d(m+h)
 \ \le\ (1+\epsilon)\sum_d\frac Pd
    \begin{cases}
      (c_4 S_d+O_f(L^{-1/3}))/(\log R)^2,&h=0,\\
      (c_2^2 S_d(h)+O_f(L^{-1/3}))/(\log R)^4,&h>0
    \end{cases}
    +O_{f,\epsilon,\delta}(P^{1-\kappa}) .                   \tag{1}
$$
Here $\epsilon>0$ is arbitrary and fixed, and $\kappa>0$ may depend on $\delta$. Use a fixed smooth compactly supported nonnegative majorant $W$ of $\mathbf1_{[0,1]}$ of integral $1+\epsilon$. Extend the two divisor squares to all integers before inserting $W((N-dm)/P)$. Positivity allows this enlargement. If $E(x)\le\delta/2$, direct counting of residue classes, with error $O_W(1)$ per class, gives (1) as in the variance note. Otherwise set
$$
 \eta=E(x)-\delta/4>0,\qquad Y=P/D .
$$
The lcm $Q$ of the four squarefree divisors satisfies $Q\le R^4\le YP^\eta$. Below we work with the weaker upper bound $YP^\eta$. The following inequalities hold with fixed positive margins, by linearity and checking $K_0/5\le x\le .499$ at the endpoints, using $\eta<E(x)$ in the first one.
$$
 17\eta<5x-K_0,\quad 9\eta<3x-1,\quad
 16\eta<3x-(K_0-1),\quad 5\eta<x,\quad 3\eta+x<2/3.        \tag{2}
$$

## 2. Residues and Poisson summation

Expand the four divisor sums. All coefficients for a given tuple are independent of $d$ and bounded in terms of the smooth test $f$. At $p\mid Q$ the required product congruences for shifts $j=0$ or $h$ are unions of conditions $m=-j$ or $N=d(m+j)$ modulo $p$. Expand unions by inclusion-exclusion, intersecting all selected conditions. If $p\mid N$, the second condition reduces to the first since $(d,N)=1$. For $p\nmid N$ a selected second condition forces $d$ invertible and gives $m=N\bar d-j$. Conditions of a single kind are either compatible or empty, independently of $d$ on their domain. Mixed conditions at $p\nmid N$ either are empty or fix $d$ at one nonzero residue modulo $p$ and $m$ at a constant residue. This includes all coincidences of roots.

Write $Q=ABC$ with pairwise coprime factors for constant, variable, and mixed conditions respectively. Then $(BC,N)=1$, $d$ is in a fixed class modulo $C$, and $(d,B)=1$. There is a fixed $m_0$ such that
$$
       m\equiv m_0+AC\,\overline{AC}\,N\bar d\pmod Q ,
$$
where both inverses on the right are modulo $B$. The variable term is absent for $B=1$. There are $P^{o(1)}$ choices of the expanded local conditions for each tuple. Poisson summation in $m$ gives the zero mode $P\int W/(dQ)$ for each compatible term. After restoring signs, this is the exact density used in §4 of the variance note. Its evaluation there only uses $\log R\asymp L$.

Up to constants of modulus one, the nonzero modes are
$$
 \frac P{dQ}\widehat W\left(\frac{\pm kP}{dQ}\right)
 e\left(\frac{kN}{dQ}-\frac{k\overline{AC}N\bar d}{B}\right),
 \qquad e(t)=\exp(2\pi i t).
$$
Keep $0<|k|\le U=QP^\xi/Y$ for sufficiently small fixed $\xi>0$, losing a negligible error by rapid decay. Blocks with $U<1$ have no retained terms. After extracting $Y/Q$ the smooth amplitude in $d$ has bounded supremum and total variation uniformly in $k$. Partial summation therefore permits any subinterval in the $d$ sum. It suffices to save more than $P^\eta$ relative to $D$ on average over $k$ for each tuple. Indeed $(Y/Q)U=P^\xi$, the number of tuples is at most $R^4$, and $DY=P$.

Expand $(d,N)=1$ by divisors $g\mid N$ after the local reduction, retaining the reduced formulas as the extension to all $d$. The resulting progression has step $J=Cg$ coprime to $B$. If $J>P^{\eta+\omega}$, trivial counting gives the required saving $O(DP^{-\eta-\omega}+1)$ for small fixed $\omega>0$. Otherwise let $J=P^z$, $X=D/J$, and put $d=d_0+Jn$ in the remaining sum $S_k$, retaining $(d,B)=1$. There are $P^{o(1)}$ choices of $g$.

## 3. One or two differences in $n$

Set $A_*=\lfloor P^r\rfloor$, $r=4\eta+\omega$, $\beta=8\eta+\omega$. Choose $\omega$ sufficiently small in terms of (2), followed by $\xi$ sufficiently small in terms of $\omega$. We have $A_*\ll X$ by (2). Write $Z_l$ for the $l$-fold differenced sum with shifts $1\le a_i\le A_*$, $l=1,2$, including the intersection of the shifted intervals and all coprimality conditions. Ordinary van der Corput differencing gives
$$
 |S_k|^{2^l}\ll X^{2^l}/A_* +
           X^{2^l-1}\mathbb E_{a_1,\ldots,a_l}|Z_l| .        \tag{3}
$$
For the second step square the first estimate, apply Cauchy to the shift average, and repeat the first estimate on each correlation.

Put
$$
 T_l=\frac{|k| N}{QD}\prod_{i=1}^l\frac{a_i}X.
$$
The completion bound we use is
$$
 |Z_l|\ll P^{o(1)}\sqrt{(k,B)\prod_i(a_i,B)}
  \left(\frac X{\sqrt B(1+T_l)}+\sqrt{B(1+T_l)}\right).     \tag{4}
$$
To see this, complete the periodic part modulo $B$. For $p\mid B$ with $p\nmid k\prod_i a_i$, the rational function is a nonzero multiple of the first or second difference of $1/t$, plus a linear term at each completion frequency. The coefficient is a unit since $(B,NACJ)=1$. For two differences the four shifts in $t$ are $0,Ja_1,Ja_2,J(a_1+a_2)$. If the sum of the two steps is nonzero modulo $p$, the pole at zero is simple and isolated. If the sum vanishes, that pole has coefficient twice a unit, still nonzero as $B$ is odd. For one difference the two poles are distinct. A simple pole rules out an Artin–Schreier exception. The [Bombieri–Weil estimate](https://encyclopediaofmath.org/wiki/Bombieri-Weil_bound) thus gives $O(\sqrt p)$, allowing deletion of all excluded residues. Use $p$ at the other primes and apply the Chinese remainder theorem. This proves the factor $P^{o(1)}\sqrt{B(k,B)\prod_i(a_i,B)}$ for the complete sums.

For the integral in completion rescale $n$ by $X$. The first and second derivatives of the smooth differenced phase have absolute value comparable to $T_l$. This follows by writing each difference as an integral of a derivative of $1/t$ on a fixed compact subinterval of $(0,\infty)$ after scaling $d$ by $D$. The first derivative is monotone. The zero frequency costs $O(X/(1+T_l))$ by the first derivative test. Each nonzero frequency $j$ with $|j|X/B\ll 1+T_l$ costs $O(X/\sqrt{1+T_l})$ by the second derivative test, and there are $O(B(1+T_l)/X)$ such frequencies. Beyond a sufficiently large multiple of that range the first derivative test gives $O(B/|j|)$, with total $O(B\log P)$ through any fixed polynomial cutoff. To justify this for sharp intervals, take half-integer endpoints in $n$ and smooth them over width $1/4$ without changing any summand. The cutoff has bounded variation and polynomially bounded derivatives in the scaled coordinate. Two integrations by parts against the linear frequency then give a negligible tail beyond a sufficiently large polynomial cutoff, since all phase derivatives of fixed order have polynomial bounds. Dividing by $B$ in completion proves (4), also for $B=1$.

In averaging (4) over $1\le |k|\le U$ and over shifts, the square-root gcd factors cost $P^{o(1)}$, by $\sum_{m\le V}\sqrt{(m,B)}\le V\sum_{d\mid B}d^{-1/2}$. The subintervals from partial summation may depend on $k$ because (4) is uniform. We have
$$
 T_l\ll P^{K_0-1+\xi+l(r+z-x)},\qquad
 T_1\ge P^{2/3-\eta-x}.
$$

If $B\le P^\beta$, use (3) with $l=1$. After division by $D^2$, the shift diagonal, zero frequency and other frequencies are bounded on average over $k$, up to $P^{O(\xi)+o(1)}$, by
$$
 P^{-r},\qquad P^{-(2/3-\eta-x)},\qquad
 P^{(\beta+K_0-1+r-3x)/2}.
$$
For the third term use $X/D^2=P^{-x-z}$ and discard the net saving in $z$. Each exponent is strictly below $-2\eta$ by (2) and our choice of parameters.

If $B>P^\beta$, use $l=2$. Divide by $D^4$ and use $B\le Q\le P^{1-x+\eta}$. The corresponding bounds are
$$
 P^{-r},\qquad P^{-\beta/2},\qquad
 P^{\max(1-3x+\eta,\ K_0-5x+\eta+2r)/2}.
$$
Here $X^3/D^4=P^{-x-3z}$ absorbs all $z$ losses. These exponents are strictly below $-4\eta$ by (2). Thus in both cases the average of $|S_k|$ is $O(DP^{-\eta-\kappa'})$ for some $\kappa'>\xi$, by Hölder and sufficiently small $\xi$. This proves (1).

## 4. Variance and the logarithmic budget

Set
$$
 g(x)=(1-x+E(x))^{-2},\qquad c=.30,\quad s=.35 .
$$
For either interval $I_0=[a,c]$ or $I_1=(c,b]$, write $X_i=\sum_d\int F_d^2/(HM)$ on that interval in $x_d=\log_P d$, and $V_i$ for the corresponding variance of $J_d$ around $Hc_2 S_d/(\log R)^2$. In the limiting inequalities below take $P\to\infty$, then $\epsilon,\delta\downarrow0$ and the smoothing limit of the variance note. Equation (1) and the cancellation in (3)–(4) of that note give
$$
 V_i\le 16c_4\int_{I_i}g(x)\,dx+o(1),\qquad
 c_4=1490595879/1394168776 .
$$
Indeed $\log_P D=x_d+O(1/L)$, and the limiting weights are continuous on each interval and piecewise smooth. The upper majorant factor $1+\epsilon$ in (1) costs $O(\epsilon)$ since the singular series means bound the total positive terms. The first moment used in the mixed term has no such factor.

Apply $F_d^2\le F_dJ_d$ and then $uv\le t_i u^2+v^2/(4t_i)$ to the centered term, with $t_0=.20$, $t_1=.05$. For $c_2=15/7$ this gives
$$
 \sum_i X_i\le
 \frac{128c_2}M\sum_i\sum_{x_d\in I_i}
     \frac{g(x_d)}{1-t_i}\rho S_d B_d
       +\sum_i\frac{V_i}{4t_i(1-t_i)}+o(1).                 \tag{5}
$$
To bound the mean use
$$
 \frac1M\sum_{d}\rho S_d B_d (K_0-x_d)\le C_N(K_0-1/2)+o(1).
                                                                    \tag{6}
$$
For any fixed odd squarefree $w$ coprime to $N$, first restrict to $w\mid d$. The prime indices of these records lie in the class $N\bmod w$ and are distinct, since $d<\sqrt P$ is the entire part supported on primes at most $\sqrt P$. Among all prime indices in that class the mean log mass in primes at most $\sqrt P$ dividing $N-i$ is at least $1/2-o(1)$ in base $P$. Indeed sum over distinct primes $p\le P^{1/2-\tau}$ coprime to $Nw$, applying Bombieri–Vinogradov to $wp$ and Mertens, then send $\tau\downarrow0$. Primes dividing $Nw$ cost $o(1)$ in the normalized harmonic log sum. The complementary log mass is thus at most $K-1/2+o(1)$. Each record contributes $K-x_d+o(1)$ to that mass. Adding $K_0-K$ times the count bound for the class gives the desired fixed-$w$ bound with coefficient $1/\varphi(w)$. Now sum the nonnegative divisor expansion of $\rho S_d$ as in §2 of the variance note, bounding the tail by Brun–Titchmarsh. This yields (6).

## 5. Remaining integral

Since $g$ is increasing and
$$
 \frac{g(c)}{1-t_0}\le
  \frac{g(s)}{1-t_1}\frac{K_0-c}{K_0-s},
$$
(6) covers the coefficient in (5) up to $s$. For $x>s$ put $u<v$ for the exponents of the quotient primes. Use the pair density $2/(uv\lambda)$ with $x=K-u-v$ and
$$
 \lambda=\begin{cases}
 1-K/2,&u<1-x,\\
 \min(1-K/2,2-K+x-u),&u>1-x.
\end{cases}
$$
The first case is $v>K-1$ of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md). For the second apply §2 of the [mixed second moment](chatgpt-2026-12-19-grouped-dual.md). Its two strict inequalities hold throughout this domain, since $2(u+v)\le 2K-2s <1+K$ and $2u+v\le 3(K_0-s)/2=1.995<2$. The fixed divisibility class $w\mid d$ gives a factor $1/\varphi(w)$ by §3 of the variance note and §2 of the mixed second moment note, so the same expansion as in (6) supplies $C_N$. The lines $u=1/2$ and $v=K-1$ can be trimmed by Brun–Titchmarsh and bounded multiplicity. The diagonal and cuts in $x$ are covered by arbitrarily thin overlapping boxes with bounded majorant, as in the hybrid notes. Uniformity follows by passing to converging subsequences of $K$.

At fixed $x,u$ the reciprocal $1/(v\lambda)$ is nondecreasing in $K$. The switch $u=1-x$ is fixed, $v=K-x-u\ge1/2$, and each affine candidate for $\lambda$ has slope at most $-1/2$ and value at most $1/6$ when active. The upper limit of $u$ increases as well. Thus use $K=K_0$ in the integral below. Put
$$
 G=\frac{g(s)(K_0-1/2)}{K_0-s}
 +\int_s^b\left(g(x)-\frac{g(s)(K_0-x)}{K_0-s}\right)
  \int_{1/2}^{(K_0-x)/2}\frac{2\,du\,dx}{u(K_0-x-u)\lambda}.
$$
By (5)–(6), using $C_N\ge1$ and $2A_4^{\le b}(I)\le X_0+X_1+o(1)$, we obtain
$$
 \mathcal R\le\frac12\left(\frac{128c_2 G}{1-t_1}
 +\sum_{i=0,1}\frac{16c_4\int_{I_i}g(x)\,dx}{4t_i(1-t_i)}\right)+o(1).
$$
The rational checker enlarges the first variance integral down to zero. It uses a mesh $1/8000$ for both $x,u$, retaining whole boundary cells. It bounds the outer weight at the right endpoint, the two denominator variables separately from below, and each level from below using the upper endpoint in $u$ and lower endpoint in $x$. On cells crossing the switch take the smaller bound. Each inner cell contribution including both mesh factors is rounded up in units of $10^{-16}$. The computed upper bound is below $378.91$, leaving room for the strict inequality in the statement.
