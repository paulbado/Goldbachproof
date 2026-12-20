# How much three-factor reference is needed with one rough upper bound?

**Wall II · 20 December 2026 · proposed reduction and bound on a method**

[Directed checker](../../scripts/semiprime_floor_20261220.py) · [Combined levels](chatgpt-2026-12-19-combined-levels.md) · [Residual band](chatgpt-2026-12-20-residual-band.md) · [Full modulus range](chatgpt-2026-12-20-full-range-transfer.md)

## 1. A smaller set of triples

Write $P^{5/3}\le N=P^K\le P^2$ even, $M=P/\log P$, $t_q=\log_P q$, and use primes $q$. Keep $W_1$ as in the full-range note. In this calculation subscripts on $E$ denote **exact** multiplicities, with repeated factors counted. For $1/2<c\le1$ put
$$
 E_m(b,c)=\frac1M\sum_{\sqrt P<q\le P^c}t_q
  \sum_{\substack{1<i\le P,\ \Omega(i)=m\\P^-(i)>P^{b(K,t_q)}}}
       \left(1/q-\mathbf1_{q\mid N-i}\right).
$$
For the piecewise constant $b$ and $c=c(K)$ below, the analytic hypotheses from the linked notes give, for all sufficiently large $P$,
$$
 \boxed{W_1+E_2(b,1)+E_3(b,c)>.00019,\qquad
        W_1+E_2(b,1)+E_3(b,1)>.026 .}
$$
The first inequality omits all triples with $t_q>c$ and every index with four or more factors. At the critical height the limiting reference mass of the retained triples is below $.70991$. It is below $.805$ across the band and $c\le.989$. The second inequality keeps more triples for greater slack. Each comparison is a reduction. Neither supplies the missing upper bound on the signed deficits.

The following lower bounds concern the calculation in §2, not actual incidence counts. They separate the cost of discarding triples from the arithmetic problem of estimating them.

| $K$ | Necessary additional reference beyond semiprimes in §2 | Triple cutoff $c$ used | Upper bound on retained triple reference |
|---|---|---|---|
| $5/3$ | $>.70945$ | .98872 | .70991 |
| 1.68 | $>.71259$ | .98731 | .71307 |
| 1.70 | $>.71753$ | .98535 | .71802 |
| 1.80 | $>.74561$ | .97810 | .74611 |
| 1.90 | $>.77657$ | .97392 | .77710 |
| 2 | $>.80431$ | .97024 | .80485 |

## 2. The precise limitation

Take the signed level $d=d(K,t)$ from the residual-band table on $[2/3,1]$. Extend its first line to $3K/10\le t<2/3$ when $t\le5K/13$. If $5K/13<t<2/3$, use the second line there. For $1/2\le t<3K/10$ use $1-t$. These levels are available by §2 of combined levels and §2 of [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md). In the first line the gain $(2K-3t)/66$ is at most $(K-2t)/18$ by $13t\le5K$, and at most $(K-1)/24$ by $9K+36t\ge33$. The level matches $1-t$ at $t=3K/10$. Each level is nonincreasing in both arguments, with continuous transitions and $1/6\le d\le1/2$.

The method here uses the single upper linear sieve bound $yF_0(dy)$ per unit of $t$ for all rough indices, $y=1/b$ and $F_0=e^{-\gamma}F$. As in the linked notes we may sift only up to exponent $\min(b,(d-\eta)/3)$ for the upper bound. For the chosen profile $dy>3$ at the downward rounded level. The required support of the bilinear coefficients follows from this inequality. Although the cutoff may exceed $.14$, the extension is legitimate here. The elementary level $1-t$ uses no restriction on prime support, and on the other pieces the cited split permits support up to $P^{d/3}$. The terminal dyad estimate of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3 sifts to exponent $.025$, below our smallest cutoff. Approach transition points and $t=1$ by limits as in that argument.

This comparison retains the prime indices and uses positivity to retain any selection of composite pairs $(i,q)$ above the chosen cutoff, with weights between zero and one. It discards the other incidences without a lower bound. Assume that the retained additional reference mass on indices with $\Omega\ge3$ has limiting value $R$. The rough log mass on prime indices is $K-1/2-W_1+o(1)$ by §2 of semiprime indices. Omitting small prime indices at the chosen cutoffs costs $o(1)$. The semiprime reference per unit of $t$ is at most
$$
 H_2(y)=\log(y-1)\quad(y>2),\qquad H_2(y)=0\quad(y\le2).
$$
Consequently even retaining every eligible semiprime, the best lower comparison delivered by subtracting the single upper sieve cost has limiting margin at most
$$
 R-\mathcal L(K),\qquad
 \mathcal L(K)=\int_{1/2}^1 \min_{y>0}
       \{ yF_0(d(K,t)y)-H_2(y)\}\,dt-K+\tfrac12.                   \tag{1}
$$
This also covers convex averaging of these comparisons. For all $K$ in the band the checker gives $\mathcal L(K)>.70936$. Setting $R=0$ cannot prove a positive lower margin by this particular procedure. The assertion does not apply to estimates that charge omitted actual incidences, exploit common divisibility, or use other sieve weights.

## 3. Minimum and explicit profile

For $d$ fixed write $g_d(y)=yF_0(dy)-H_2(y)$. On $y>2$ the derivative is $f_0(dy-1)-1/(y-1)$, with $f_0$ set to zero through argument two. It is strictly increasing by monotonicity of the lower linear sieve function. It is negative at $3/d$ and positive at $4/d$ since $f_0(3)=2\log(2)/3>1/7$. On $y\le2$ the value is $2/d$, above the minimum. Thus the minimum occurs strictly within $[3/d,4/d]$. Throughout this interval
$$
 g_d(y)=\frac{2+2H_3(dy)}{d}-\log(y-1),\qquad
 H_3(v)=\int_2^{v-1}\frac{\log(s-1)}s\,ds\quad(v\ge3).
$$
This follows from the delay equations of the linear sieve. The derivative has slope at least $(4/d-1)^{-2}$. For any $Y$ in this interval, integrating the derivative bound and minimizing the quadratic minorant gives
$$
 g_d(Y)-\tfrac12(4/d-1)^2g_d'(Y)^2\le \min_y g_d(y)\le g_d(Y).        \tag{2}
$$

Take $G=60000$, $A=12000$, $k=\lceil AK\rceil/A$ and
$$
 D=\lfloor Gd(k,t)\rfloor/G,\qquad
 Y(D)=3/D+1/3+D/5+D^2/12,\qquad b(K,t)=1/Y(D).
$$
We use the single point $k=5/3$ at that endpoint. For all $D$ used, $3<DY(D)<4$. The intervals of $t$ with a given rounded $D$ are finite in number. The cutoffs lie strictly between $.05$ and $.16$. At a grid boundary use the floor as defined above.

## 4. Selecting exactly how far the triples extend

For each level grid point $D$, the checker forms a directed upper enclosure of $g_D(Y(D))$. Replace these enclosures by their least nonincreasing majorant on the grid. Let $U(k)$ be its integral on $1/2<t\le1$ evaluated at the rounded $D$, minus $k-1/2$, plus $1/A$. This is an upper bound on the loss in the chosen comparison because $F_0$ is nonincreasing, $d(K,t)\ge D$ and $K\ge k-1/A$.

For $1/2\le T\le1$ write
$$
 R_3(k,T)=\int_{1/2}^T H_3(Y(D))\,dt.
$$
Use $c(K)$ equal to the first multiple of $.00001$ for which the checker's lower enclosure of $R_3(k,c)$ reaches $U(k)+.0002$. This definition depends only on the height cell. The checker verifies existence before or at $.989$ in every cell. Then the actual lower comparison gives
$$
 W_1+E_2(b,1)+E_3(b,c)\ge R_3(k,c)-U(k)-o(1)\ge.0002-o(1).
$$
At $c=1$ the minimum computed difference exceeds $.02608$. The overshoot from the mesh for $c$ and the width of the triple enclosures together cost less than $.000057$. Thus the upper bound on the retained reference over the whole band is below $.80487$.

## 5. Verification

The checker uses integer rectangles for $\log x$ and $H_3$, rounding outwards at scale $10^{16}$ and mesh $1/G$. For $H_3$ the numerator and reciprocal are taken at opposite endpoints. The derivative in (2) uses $2\log(DY-2)/(DY-1)-1/(Y-1)$. For a lower bound in (1) use (2) at the right end of each level cell since $\min_y g_d(y)$ is nonincreasing in $d$. For a height cell use the smaller $K$ in the integral and the larger $K$ in the subtraction. All integrals of step functions in the level variable use prefix sums and a linear change of variable on each affine piece. Reported decimal bounds round outwards, and the finite computations are conditional on the analytic inputs above.

## 6. Marking the two smallest factors

One can test a further possible saving when trying to remove **every** triple and higher multiplicity. Suppose we could credit a lower linear sieve for the omitted incidences with the two smallest prime factors marked, using the full level $d$ before marking. For $u\le v$ the logarithms to base $P$ of these two factors, this would leave level $d-u-v$ for the cofactor sifted up to exponent $v$. Even granting this calculation for free, the optimal cost in (1) is unchanged. This statement is a comparison of sieve functions. It does not assert the required distribution estimate with two marked factors.

Indeed the proposed credit per unit of $t$ would be
$$
 B_d(y)=\int_{1/y\le u\le v}\!
      f_0\left(\frac{d-u-v}{v}\right)\frac{du\,dv}{uv^2}.
$$
Here $du/u$ and $dv/v$ are prime reciprocal measures and $1/v$ is the sieve normalization. Extend $f_0$ by zero on all arguments at most two. Thus the integrand vanishes unless $u+3v<d$. In the contributing region the product of the two marked primes is at most $P^d$, so the cofactor one has negligible total log mass. In particular $B_d(y)=0$ for $dy\le4$. For $u<d/4$, substitution $w=(d-u)/v$ and the upper sieve delay equation give
$$
 \int_u^\infty f_0((d-u-v)/v)\frac{dv}{v^2}
  =\frac{1}{d-u}\int_3^{(d-u)/u} f_0(w-1)\,dw
  =\frac{F_0(d/u-1)}{u}-\frac{2}{d-u}.
$$
Set $s=dy$ and $J(x)=x(F_0(x)-f_0(x))$. For $s>4$ it follows that
$$
 (g_d-B_d)'(y)
  =\frac{2-J(s-1)}{s-1}-\frac{1}{y-1}.
$$
For $x\ge3$ the delay equations give $J'(x)=f_0(x-1)-F_0(x-1)\le0$, so $J(x)\le J(3)=2-2\log2$. Consequently this derivative is positive, since $2\log 2>1$ and $s\le y$. The minimizer from §3, with $3<dy<4$, remains optimal after granting the credit. A saving below (1) would therefore require an input beyond this direct use of the lower linear sieve.
