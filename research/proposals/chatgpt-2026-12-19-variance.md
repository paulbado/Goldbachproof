# A variance upper bound for the short-shift score at small cofactors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Pointwise upper estimates for independent review. The numerical gap remains large.
- **Inputs** PNT in fixed progressions, Brun–Titchmarsh, Mertens, Fourier inversion, [four forms](chatgpt-2026-12-19-four-forms.md) for the singular series means, [cofactor CDF](chatgpt-2026-12-19-cofactor-cdf.md) for the coprime harmonic sum and, only for the refinement, [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md).
- **Checks** [Exact fourth moment and rational bounds](../../scripts/variance_20261219.py).

## Result

Let $N$ be even, $P^{5/3}\le N=P^K\le P^2$, $L=\log P$, $\rho=\varphi(N)/N$, $M=P/L$, $H=8\rho L^2$. Use the [truncated statistic](chatgpt-2026-12-19-truncated-a4.md) with $a=.00001$, $b=.499$, all $P^a\le d\le P^b$ coprime to $N$ and all odd prime indices through $P$. Uniformly for sufficiently large $P$ we obtain
$$
 \boxed{\quad A_4^{\le b}(I)<708,\qquad
 A_4^{\le b}(I)<555\quad\text{if }K\le1.68.\quad}
$$
These bounds require no restricted-support hypothesis. The direct four-form calculation on the same interval gives $1536 C_N\int_a^b(1-x)^{-4}\,dx+o(1)$, with $C_N=\prod_{p\nmid N}(1+(p-1)^{-3})<1.152$. The new argument keeps the actual one-row count in one factor of a local second moment. The upper estimates are still well above the lower thresholds in the truncated-statistic note.

## 1. A local square with a calculable variance

Let $Y=P/d$, $x_d=\log_P d$, $R=Y^\alpha$ with fixed $\alpha<1/4$ close to $1/4$. For $m$ in the integer interval $\mathcal I_d=[(N-P)/d,(N-3)/d]$ set
$$
 w_d(m)=\left(\sum_{r\mid m(N-dm)}\mu(r)
              f\left(\frac{\log r}{\log R}\right)\right)^2.
$$
Here $f(0)=1$ and $f$ is a smooth approximation supported on $t\le1$ of
$$
 f_0(t)=5(1-t)_+^3-10(1-t)_+^4+9(1-t)_+^5-3(1-t)_+^6 .
$$
Write $a_d(m)$ for the indicator that $m$ is a product of two distinct primes in $(\sqrt P,P]$ and $N-dm$ is a prime above $\sqrt P$. Extend both functions by zero outside $\mathcal I_d$. Thus $a_d(m)\le w_d(m)$ and equality holds on its support. Requiring the prime index to exceed $\sqrt P$ changes the normalized score by $o(1)$ since each of the at most $\sqrt P$ smaller indices has at most three records, each with $O(H)$ partners.

Put
$$
 S_d=\mathfrak S(Nd)=\prod_{p\mid Nd}(1-1/p)^{-1}
             \prod_{p\nmid Nd}(1-(p-1)^{-2}),
$$
and write $S_d(h)$ for the singular product of $m(m+h)(N-dm)(N-d(m+h))$, with local factors $(1-\nu_p/p)/(1-1/p)^4$ where $\nu_p$ is the number of roots in $m$. In particular $S_d(h)=0$ for $h$ odd. We prove in §§4–5 that there are constants $c_2,c_4$ for $f$ such that
$$
 \begin{aligned}
 \sum_{m}w_d(m)&=\frac{Y}{(\log R)^2}(c_2 S_d+o(1)),\\
 \sum_{m}w_d(m)^2&=\frac{Y}{(\log R)^2}(c_4 S_d+o(1)),\\
 \sum_{m}w_d(m)w_d(m+h)&=\frac{Y}{(\log R)^4}(c_2^2 S_d(h)+o(1)),\qquad 0<h\le H .
 \end{aligned} \tag{1}
$$
The errors inside the parentheses are $O_f(L^{-1/3})$ uniformly. In the smoothing limit
$$
             c_2\longrightarrow 15/7,\qquad
             c_4\longrightarrow 1490595879/1394168776. \tag{2}
$$

For $t\in\mathbb R$ put $F_d(t)=\sum_{t<m\le t+H}a_d(m)$ and $J_d(t)=\sum_{t<m\le t+H} w_d(m)$. Integrate these functions on the interval of possible $t$, of length $Y+H+O(1)$. Set $\mu_d=H c_2 S_d/(\log R)^2$. Then
$$
 V=\frac1{HM}\sum_d\int (J_d(t)-\mu_d)^2\,dt
      =\frac{c_4}{\alpha^2}\int_a^b\frac{dx}{(1-x)^2}+o(1). \tag{3}
$$
Here are details of the cancellation. For any fixed nonnegative smooth weight $v$ on $[a,b]$,
$$
 \begin{aligned}
 \frac1L\sum_d \frac{S_d}{d}v(x_d)&=\int_a^b v(x)\,dx+o(1),\\
 \frac{\rho}L\sum_d \frac{S_d^2}{d}v(x_d)&=C_N\int_a^b v(x)\,dx+o(1),\\
 \frac{2\rho}{HL}\sum_{0<h<H}\left(1-\frac hH\right)
                 \sum_d\frac{S_d(h)}{d}v(x_d)&=C_N\int_a^b v(x)\,dx+o(1).
 \end{aligned} \tag{4}
$$
The first follows from (4) of the cofactor CDF note. For the second expand
$S_d^2=\mathfrak S(N)^2\sum_{e\mid d} b(e)$
where $b$ is supported on odd squarefree integers and multiplicative with $b(p)=((p-1)/(p-2))^2-1$. The coprime harmonic estimate there gives the coefficient
$\rho^2\mathfrak S(N)^2\prod_{p\nmid N}(1+b(p)/p)=C_N$.
The errors are uniform since $\sum b(e)(1+\log e)/e$ converges and $1/\rho\ll1+\log L$. The third follows by (7) and (9) of the four-form note and partial summation. For precision, use the fixed-$h$ average (7) on dyadic blocks, bounding $v$ between its extrema and allowing one extra block at each end. The sum of the main terms uses (9).

The diagonal in $\int J_d^2$ gives the right side of (3) by (1) and the first identity of (4). The other terms give $2\sum_{0<h<H}(H-h)\sum_m w_d(m)w_d(m+h)$. By the third identity of (4) with $v=(1-x)^{-4}$, their normalized total is
$$
 \frac{8c_2^2}{\alpha^4} C_N\int_a^b\frac{dx}{(1-x)^4}+o(1).
$$
The second identity of (4) gives the same expression for $\sum_dY\mu_d^2/(HM)$, while $\int J_d=H\sum_m w_d(m)$ gives twice its negative for the mixed term. The $O(H+1)$ endpoint lengths have negligible total effect since $d\le P^b$ and $S_d\ll1+\log L$. This proves (3).

## 2. Using the exact count in one factor

Set $B_d=\sum_m a_d(m)$ and
$$
 X=\frac1{HM}\sum_d\int F_d(t)^2\,dt
   = 2A_4^{\le b}(I)+\frac1M\sum_d B_d+o(1).
$$
Because $0\le F_d\le J_d$, Cauchy–Schwarz gives
$$
 X\le \frac1M\sum_d\mu_d B_d+\sqrt{XV}
     =\frac{8c_2}{\alpha^2}D+\sqrt{XV},\qquad
 D=\frac1M\sum_d\frac{\rho S_d B_d}{(1-x_d)^2}. \tag{5}
$$
The key here is $d<\sqrt P$. In each counted row $i=N-dm$, $d$ is the entire part of $N-i$ supported on primes at most $\sqrt P$. In particular there is only one such $d$ per index.

For odd squarefree $e$ let $c(e)=\prod_{p\mid e}1/(p-2)$, zero off this support. Expand
$$
    \rho S_d=\rho\mathfrak S(N)\sum_{e\mid d} c(e).
$$
For each fixed $e$ coprime to $N$ the number of indices with $e\mid d$ is at most $(1/\varphi(e)+o(1))M$ by PNT in fixed reduced progressions. For all $e\le P^b$ coprime to $N$ it is $O(M/\varphi(e))$ by Brun–Titchmarsh. Since $\sum_e c(e)/\varphi(e)<\infty$ and $\rho\mathfrak S(N)\le1$, summing first over a fixed finite range then letting it grow gives
$$
 \frac1M\sum_d \rho S_d B_d\le
 \rho\mathfrak S(N)\prod_{p\nmid N}\left(1+\frac1{(p-1)(p-2)}\right)+o(1)
 =C_N+o(1).
$$
Consequently $D\le C_N/(1-b)^2+o(1)$.

For the first numerical bound, send $P\to\infty$, $\alpha\uparrow1/4$ and then the smoothing parameter to zero. For a bound $D\le G C_N+o(1)$ put
$$
 m_*=128(15/7)G\cdot1.152,\qquad
 V_*=16\frac{1490595879}{1394168776}\big((1-b)^{-1}-1\big).
$$
The increasing root of $X=m_*+\sqrt{XV_*}$ divided by two is
$(\sqrt{V_*+4m_*}+\sqrt{V_*})^2/8$. It is below $708$ at $G=(1-b)^{-2}$. The checker uses rational comparisons.

## 3. Refining the mean through $K=1.68$

The following refinement uses the hybrid-pairs note. Fix $e$ as in §2 and count only $e\mid d$. In its two regions, the same hybrid upper bound for pair incidences holds with a factor $1/\varphi(e)$ when imposing this restriction on the cofactor. We describe the changes because using $1/e$ in place of $1/\varphi(e)$ would give a wrong local factor.

Write the product there as $e b q r$ or $e b f q r$. The new free variable has size $B/e$ instead of $B$. All length inequalities with fixed power slack in both regions are unchanged, and $q,r,f$ are coprime to the fixed $e$ for sufficiently large $P$. Restrict the sieve moduli in (1) of that note to be coprime to $eN$. The extra factor in the character sum has modulus one, and the principal density integral acquires $1/e$ by changing the free variable. The new sieve denominator is bounded below by $\varphi(eN)\log z/(eN)$ instead of $\varphi(N)\log z/N$, by the same radical argument. The two changes give the factor $1/\varphi(e)$. In the first region the exceptional fraction for removing the auxiliary weight is bounded already on the whole set of rows, hence is still negligible after the iterated limit at each fixed $e$. These arguments are uniform over the finitely many admissible residue classes of $N$ modulo $e$.

Set $s=.375$, $g(x)=(1-x)^{-2}$, $c=(3-K)/2$. Charge $g(s)$ to each record in the estimate of §2. On $s<x_d\le b$ write $u<v$ for the exponents of the two quotient primes, so $u+v=K-x_d+o(1)$ uniformly. Here $u\le(1.68-s)/2=.6525<c$ and $v\le1.68-s-.5=.805$. For $v<K-1$ the hybrid density is $2/((c-u)uv)$. For $v>K-1$ the same majorant applies since $1-K/2\ge c-u$. As in the truncated-statistic note, trim arbitrarily small strips at $u=1/2$ and $v=K-1$ by Brun–Titchmarsh and bounded multiplicity. For the diagonal use overlapping ordered boxes as in the hybrid proof. The cuts $x=s,b$ are interior boundaries with bounded majorant away from the trimmed strips, so approximation by continuous majorants is valid. For uniformity one can first pass to a sequence on which $K$ converges, enlarge each region slightly and finally shrink the enlargement.

The factor $1/\varphi(e)$ just proved permits the same summation over $e$ as in §2. For its tail one may use the unweighted Brun–Titchmarsh estimate there since $g(x)\le g(b)$. Thus
$$
 D\le C_N\left(g(s)+\int_s^b (g(x)-g(s))
              \int_{1/2}^{(K-x)/2}
                 \frac{2\,du\,dx}{u(c-u)(K-x-u)}\right)+o(1).
$$
The inner integrand increases with $K$ on this domain, as $K-x-u>2(c-u)$ there. Its upper endpoint also increases. The rational upper sum in the script at $K=1.68$ gives $G=3.076$. It uses mesh $1/4000$ in both variables, including whole cells that meet the sloping boundary. Use the lower endpoint for $u$ in the factor $1/u$ and upper endpoints for the other increasing factors. The bound in §2 at this $G$ is strictly below $555$.

## 4. Uniform correlations of the weight

Let $\eta>0$ be small and let $\nu$ be a smooth probability density supported in $(1-\eta,1)$. Put $b_3=5,b_4=-10,b_5=9,b_6=-3$ and
$$
 f(t)=\frac1A\int\nu(s)\sum_{j=3}^6 b_j(s-t)_+^j\,ds,\qquad
 A=\int\nu(s)\sum_{j=3}^6 b_j s^j\,ds\ \longrightarrow\ 1.
$$
Fourier inversion on $\Re z=1$ gives
$$
 f(t)=\int_{(1)}F(z)e^{-zt}\frac{dz}{2\pi i},\qquad
 F(z)=\frac1A\int\nu(s)e^{sz}\,ds\ \sum_{j=3}^6 b_j j!\, z^{-j-1}.
$$
In particular $F$ decreases faster than any fixed power on this line.

For $l=2,4$ define $z_T=\sum_{i\in T}z_i$ and
$$
 Q_l(\mathbf z)=\prod_{\varnothing\ne T\subseteq\{1,\ldots,l\}}
                    z_T^{2(-1)^{|T|+1}},\qquad
 c_l=\int_{(1)^l} Q_l(\mathbf z)\prod_i F(z_i)\frac{dz_i}{2\pi i}.
$$
In the first two correlations of (1) use a single group of $l=2$ or $4$ divisor variables acting on $m(N-dm)$. In the shifted product use two groups of two variables, one acting on $m(N-dm)$ and one on $(m+h)(N-d(m+h))$. Denote the number of groups by $r_0=1$ or $2$.

Expanding before inversion, all divisors are at most $R$ and squarefree. The count in their joint classes is $Y$ times the local density product plus $O((H+1)4^{\omega(D)})$, with $D$ their lcm. This follows by the Chinese remainder theorem and allows deleting $O(H)$ endpoints. The summed errors are $O(R^4 P^{o(1)})$, saving a fixed power of $Y$ since $\alpha<1/4$ and $Y\ge P^{.501}$.

In the density term one may sum over all positive divisors after inversion, since the resulting series is absolutely convergent on the stated lines and inversion gives zero beyond $R$. Write $\ell=\log R$. The local Euler factor at a prime $p$ is the average over $m\bmod p$ of
$$
 \prod_{\text{groups }G}\prod_{i\in G}
    \left(1-p^{-z_i/\ell}\mathbf1_{p\mid L_G(m)}\right),
$$
where $L_G$ is the corresponding two-form product. For ordinary primes, each group has two roots disjoint from the other group's roots. The local factor is then
$1+\frac2p\sum_G\sum_{\varnothing\ne T\subseteq G}(-1)^{|T|}p^{-z_T/\ell}$.
Consequently the full Euler product factors as
$$
 \mathcal G(\mathbf z/\ell)
 \prod_G\prod_{\varnothing\ne T\subseteq G}
           \zeta(1+z_T/\ell)^{2(-1)^{|T|}} . \tag{6}
$$
At zero the residual product $\mathcal G(0)$ is precisely $S_d$ or $S_d(h)$, since the local average is then the proportion of classes avoiding every root and the zeta factors contribute $(1-1/p)^{2r_0}$ locally.

For details of uniformity, the exceptional primes divide $2Nd$ in the single-group case and $2Ndh(N-dh)(N+dh)$ otherwise. Both products are nonzero of polynomial size. At ordinary primes the local factors of $\mathcal G$ are $1+O(p^{-2})$ with first derivatives $O((\log p)/p^2)$ in the variables $\mathbf z/\ell$ on their closed right half-planes. At exceptional primes the bounds are $1+O(1/p)$ and $O((\log p)/p)$ respectively, by the finite local formulas. Thus the product and its first derivatives are $O((1+\log L)^{O(1)})$, using Mertens up to $L$ and the size of the exceptional product above $L$. Differentiate products without dividing by a possibly vanishing local factor. These estimates also cover inadmissible shifts.

Restrict to $|\Im z_i|\le L^{1/3}$, losing arbitrary powers of $L$ by rapid decay and the trivial bounds $\zeta(1+1/\ell)=O(L)$ for both zeta and its reciprocal in absolute value on the contours. Replace $\mathcal G$ by its value at zero and use $\zeta(1+z_T/\ell)=(\ell/z_T)(1+O(L^{-2/3}))$. The resulting kernel is $\ell^{-2r_0}\prod_G Q_{|G|}$, with the variables of each group understood. Since each $Q_l$ has at most polynomial growth on these lines, integration gives the errors in (1). This establishes the three formulas before taking the smoothing limit.

## 5. Computing the fourth moment without numerical quadrature

For $l=2$, the kernel is $z_1^2z_2^2/(z_1+z_2)^2$. Inverting the denominator gives $c_2=\int_0^\infty y f''(y)^2\,dy$. Thus the limiting coefficient on $b_i b_j$ is $i(i-1)j(j-1)/((i+j-2)(i+j-3))$.

For $l=4$ number the coordinates $0,1,2,3$ cyclically. Insert the four choices of degree $a_i$ in $F(z_i)$, each from $\{3,4,5,6\}$. The rational function multiplying the exponential after removal of the factors $b_{a_i}a_i!/A$ is
$$
 \frac{\prod_{i=0}^3(z_{i+1}+z_{i+2}+z_{i+3})^2}
 {(\sum_i z_i)^2\prod_{i<j}(z_i+z_j)^2\prod_i z_i^{a_i-1}} .
$$
Expand each numerator using $z_{i+1}$ and the sum $z_{i+2}+z_{i+3}$, choosing exponent $j_i\in\{0,1,2\}$ on the former. The coefficient is $\prod_i\binom2{j_i}$. After cancellation all powers remaining in the denominator are nonnegative. In addition to two copies of the all-ones vector, their linear forms correspond to the following columns, with repetitions.
$$
 \begin{array}{c|c}
 \text{column}&\text{multiplicity}\\ \hline
 e_i & a_i-1-j_{i-1}\\
 e_i+e_{i+1} & j_{i-2}\\
 e_0+e_2,\ e_1+e_3 & 2\text{ each}
 \end{array}
$$
Here $e_i$ are the four coordinate vectors. Call the matrix in the table $B$, containing $\sum_i a_i$ columns. Let $D_B(x)$ be the density at $x$ of Lebesgue measure on the nonnegative orthant pushed forward by $y\mapsto By$. Its Laplace transform is exactly the product of the reciprocal linear forms in the table, with multiplicities. The two all-ones columns additionally convolve with $t\,dt$ along the ray $t\mathbf1$, $t\ge0$.

We justify continuity to take the limit of the smoothed tests. Removing any one column still leaves rank four. Indeed a nonzero row vector nonorthogonal to either opposite pair is nonorthogonal to at least two columns. Otherwise it has form $(u,v,-u,-v)$. For at least two cyclic indices $i$, both its coordinate at $i+1$ and its sum at $i+2,i+3$ are nonzero. This follows by checking $u=0$, $v=0$, $u=\pm v$, and the remaining case. For each such $i$ there are at least two columns from the corresponding singleton and pair. Now choose four basis columns and integrate first in their four coordinates. The density is an integral in the other variables of the indicator that the solved coordinates are nonnegative, divided by the absolute determinant. Each solved coordinate depends nontrivially on the other variables by the rank property. Thus the boundary has measure zero, and on a compact set of $x$ all variables are bounded by a fixed constant since columns are nonnegative and nonzero. Dominated convergence gives continuity. The same argument applies after adjoining the two all-ones columns.

The inversion against the four smooth densities $\nu$ therefore tends to this convolved density at $\mathbf1$. Indeed Fourier inversion of the exponentially damped pushforward against the smooth tests gives exactly the displayed contour integral, by Fubini. By homogeneity $D_B(s\mathbf1)=s^{\sum a_i-4}D_B(\mathbf1)$ for $s>0$. Integration in $t$ introduces the factor
$$
 \int_0^1 t(1-t)^{\sum a_i-4}dt
      =\frac1{(\sum a_i-2)(\sum a_i-3)} .
$$
For each ordered degree tuple the contribution is thus
$$
 \frac{\prod_i b_{a_i}a_i!}{(\sum a_i-2)(\sum a_i-3)}
       \sum_{\mathbf j\in\{0,1,2\}^4}
                D_B(\mathbf1)\prod_i\binom2{j_i}. \tag{7}
$$
The inner expression including the coefficient is symmetric in the degrees by the original unsplit kernel. Only the sum over the choices $\mathbf j$ is needed for this symmetry.

For reproducibility, the script computes each $D_B$ by partial fractions. With more than four distinct columns choose a basis and another column $v=\sum_i c_i v_i$ in this basis. Multiply the rational function by
$\sum_i c_i(v_i\cdot z)/(v\cdot z)=1$.
In each nonzero summand move one copy of $v_i$ to $v$. Rank is preserved, and repeatedly choosing the last nonbasis column with the lexicographically first basis terminates. Indeed all basis columns with nonzero coefficients precede that column, so the sum of the column indices increases strictly at fixed total multiplicity. With only four distinct columns form their matrix $U$. For multiplicities $p_i$ the inverse transform is
$$
     \frac{\mathbf1_{y_i\ge0\ \forall i}}{|\det U|}
          \prod_i\frac{y_i^{p_i-1}}{(p_i-1)!},
           \qquad y=U^{-1}x .
$$
The individual decomposed terms can be discontinuous. Evaluate the identity at $x=\mathbf1+(t,t^2,t^3,t^4)$ and let $t\downarrow0$, using the first nonzero coefficient in each coordinate for its sign. The curve avoids every boundary for sufficiently small positive $t$ and the original density is continuous. The script checks (7) and (2) exactly over the rationals.

The variance approach controls the average excess of the sieve majorant on a window. Its main loss still comes from the mean of that majorant. The [mean obstruction](chatgpt-2026-12-19-truncated-obstruction.md) rules out a uniform bound of $.300$ on the original truncated score through $K=1.68$. Here the window score retains the normalization by $M$ and has no additional division by $C_N$.

## 6. The smallest cofactors

For a fixed endpoint $a<b\le .499$ use the same statistic with $P^a\le d\le P^b$. All steps through (5) apply with this endpoint. Using also Bombieri–Vinogradov, we can bound the mean term for small $b$ by
$$
 D\le 2C_N\int_a^b\frac{dx}{(1-x)^2(1/2-x)}+o(1).
$$
Indeed apply (2) of the [cofactor CDF note](chatgpt-2026-12-19-cofactor-cdf.md) with weights $\rho S_d/(1-x_d)^2$ on this interval and zero elsewhere. Every occurrence counted in $B_d$ has entire small part $d$. The weights can grow as $O(1+\log L)$. In the proof of (2) keep the fixed level slack $\eta>0$ and use the arbitrary logarithmic savings on the summed remainders to absorb this growth. Retain the relative $1+o(1)$ on the nonnegative main sum. We obtain
$$
 D\le (2+o(1))\frac{\rho}L\sum_d
       \frac{S_d^2}{d(1-x_d)^2(1/2-\eta-x_d)}+o(1).
$$
The second estimate of (4) here evaluates the sum at fixed $\eta$, which may then decrease to zero.

Thus in the last inequality of §2 use
$$
 G=\frac{2(b-a)}{(1-b)^2(1/2-b)},\qquad
 V_*=16\frac{1490595879}{1394168776}\frac{b-a}{(1-b)^2}.
$$
The [rational checks](../../scripts/variance_20261219.py) give
$$
 A_4[.00001,.00043]<.299,\qquad A_4[.00001,.00145]<1.029.
$$
In particular, for comparisons against thresholds $.432$ and $.443$, respectively, we also have
$$
 A_4[.00001,.000617]<.43193,\qquad A_4[.00001,.000632]<.44263 .
$$
The interval through $.00043$ alone cannot provide the necessary truncated score above $.300$ through $K=1.68$. The interval through $.00145$ alone cannot provide the necessary full score above $1.0448$ throughout the band. These statements concern the contribution from a range of cofactors, without excluding any range of heights.
