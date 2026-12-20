# From the fourth moment to a smaller local pair multiplier

Analytic proposal for review, 20 December 2026. This calculation uses the [product window estimate](chatgpt-2026-12-20-pair-trace.md) and the common setup and first region of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md). The global pair estimate at 2.27 remains open.

[Exact numerical comparisons](../../scripts/pair_fourth_20261220.py)

## Claimed local consequence and scope

Keep the hybrid-pairs notation. Write $u=\log_P r<v=\log_P q$ and take $\log_P N\to 5/3$. For a nonnegative continuous test function supported on a compact subset of $1/2<u<v<1,\ u+v<5/3$, the multiplier $12$ in the first region of that note can be replaced locally by

* $11.526$ on $|v-5/6|\le .008$,
* $11.262$ on $.852\le v\le .908$.

In particular one can exploit these bounds on parts of the sector $u,v>2/3$. The proof works for either prime playing the role of $q$, since the grouped variable is the product of the other prime with the remaining factors. The same bounds apply after reflecting the displayed intervals by $v\mapsto 5/3-v$ by interchanging the two grouped variables in the fourth moment only. Use the original choice of a prime with exponent $>2/3$ in the hybrid input. All uses of endpoint inequalities below have fixed slack and tolerate $P^{o(1)}$ changes in the scales. The gain is local and still very far from a multiplier $2.27$.

## 1. The support of the upper square

Use the fixed exponents
$$
 Z=.0888,\quad z=.08332,\quad t=.16665,\quad
 \rho=.001,\quad \epsilon=.000001,\quad x=.022,\quad y=.068.
$$
Let $s(h)$ be the part of $h$ supported on primes $\le P^\epsilon$. Retain squarefree $h\le P^Z$ prime to $N$ with $s(h)\le P^\rho$. In the central interval $|v-5/6|\le .008$ impose the further rule that $h>P^z$ requires at least one prime factor in $(P^x,P^y]$, called eligible below. On the other interval there is no further rule. Denote the resulting set by $\mathcal H$. Write
$$
 G=\sum_{h\in\mathcal H}1/\varphi(h),\qquad
 U_h(i)=\prod_{p\mid h}(1-p\,\mathbf1_{p\mid i}).
$$
The square $(G^{-1}\sum_{h\in\mathcal H}U_h(i)/\varphi(h))^2$ equals one at primes $i>P^Z$. Its model mean at local probabilities $1/p$ is $1/G$ by orthogonality. This argument needs no closure of the support under divisibility.

Put $D_N=(\varphi(N)/N)\log P$. Uniformly for $0\le w\le 1$ and $N=P^{5/3+o(1)}$,
$$
 F_N(P^w)=\sum_{h\le P^w,(h,N)=1}\frac{\mu^2(h)}{\varphi(h)}
             =(w+o(1))D_N .
$$
Indeed the lower bound follows by grouping the harmonic series by radicals as in hybrid-pairs. For the upper bound, given fixed $\eta>0$,
$$
 F_N(P^w)\sum_{d\mid\operatorname{rad}(N),\,d\le P^\eta}1/\varphi(d)
 \le F_1(P^{w+\eta}).
$$
The truncated divisor factor is $(1-o(1))N/\varphi(N)$, since under the normalized weights the expected logarithm of $d$ is $\sum_{p\mid N}\log(p)/p=O(\log\log P)$ by splitting at $\log P$. Also $F_1(B)=\log B+O(1)$ by convolution of $1/n$ with the coefficients of $\prod_p(1+p^{-s}/(p(p-1))-p^{-2s}/(p(p-1)))$, which has value $1$ at $s=0$ and converges absolutely with a margin. Send $\eta$ to zero. For any exponent interval of width $w$ inside $[0,1]$, the mass of multiples of a fixed squarefree $d$ is at most $(w+o(1))D_N/\varphi(d)$ by factoring $d$, dropping the coprimality of the quotient with $d$, and intersecting the shifted interval with nonnegative exponents. This holds uniformly in $d$, including intervals meeting exponent zero, since $D_N\to\infty$.

For $S_b(h)=\sum_{p\mid h,\,p\le P^b}\log_P p$ the second moment with these harmonic weights over an exponent interval of width $w$ is at most
$$
       (w+o(1))D_N(3b^2/2+o(1)).
$$
To see this, expand the square, bound the diagonal by $\sum_{p\le P^b}(\log_P p)^2/(p-1)=b^2/2+o(1)$ and the distinct-prime sum by $(\sum_{p\le P^b}(\log_P p)/(p-1))^2=b^2+o(1)$. This uses the multiples estimate just proved and Mertens' theorem. Excluding $s(h)>P^\rho$ thus costs at most $(3Z/2)(\epsilon/\rho)^2+o(1)$ in units $D_N$. In the extra slice $(z,Z]$, an $h$ with no eligible prime either has a prime $>P^y$, costing at most $(Z-z)\log(Z/y)+o(1)$, or has $S_x(h)>z$, costing at most $(Z-z)(3/2)(x/z)^2+o(1)$. Consequently in the two cases, respectively,
$$
 \begin{aligned}
 \liminf G/D_N &\ge Z-\tfrac32 Z(\epsilon/\rho)^2
 -(Z-z)(\log(Z/y)+\tfrac32(x/z)^2)
 > .08676428>1/11.526,\\
 \liminf G/D_N &\ge Z-\tfrac32 Z(\epsilon/\rho)^2
 =.0887998668>1/11.262 .
 \end{aligned}
$$

## 2. Which remainders are needed

Fix a dyadic block of the first hybrid region, with the same auxiliary small prime, smooth window and coprimality restriction as in that note. Write $i=N-qm$ with $m$ the product of the second prime, the auxiliary prime and the unrestricted positive integer. Use $\mathcal A_d$, $\mathcal X$ for the block count at $d\mid i$ and its model numerator, respectively, so $R_d=\mathcal A_d-\mathcal X/d$. In particular the first-region input, at $t<1/6$, is
$$
 \sum_{d\le P^t,(d,N)=1}|R_d|\ll_J P(\log P)^{-J}
 \qquad\text{for every fixed }J.
$$
Alternatively, under [Dirichlet GRH, §§2–3](chatgpt-2026-12-20-grh-full-pairs.md), omit the auxiliary mark and take the continuous numerator in that proof. The support stays a fixed exponent away from $u+v=5/3$, so $b'$ is above a fixed positive power of $P$ and there is no discrete small-cofactor term. The elementary bound $|R_d|\ll P/d$ holds for $d\le P^{2Z}$ by bounded multiplicities. The grouped coefficients are divisor bounded and separable between $q$ and $m$. The smooth cutoff on the free factor is one throughout the original counting window, so can be omitted. The scales for $m$ consist of boundedly many dyads comparable to $N/Q$ where $Q$ is the scale of $q$.

Expand the upper square in terms of $h,h'\in\mathcal H,\ \delta\mid h,\ \delta'\mid h'$, writing
$$
 d=[\delta,\delta'],\quad g=(\delta,\delta'),\quad
 j=h/\delta,\quad j'=h'/\delta',\qquad hh'=dgjj'.
$$
The coefficient of this occurrence before division by $G^2$ is
$$
       \mu(\delta)\mu(\delta')\frac{\delta\delta'}{\varphi(h)\varphi(h')}
       \ll (\log P)^{O(1)}/(jj').
$$
At fixed $d$, the number of ways to choose $\delta,\delta'$ is at most $3^{\omega(d)}$, and the sums over omissions $j,j'$ cost only squared logarithms. Thus the terms at $d\le P^t$ are absorbed by the input via Cauchy–Schwarz as in hybrid-pairs. At $d>P^t$ insert
$$
  R_d=\left(\mathcal A_{abc}-\mathcal A_{ab}/c\right)+R_{ab}/c
  \quad\text{for a decomposition }d=abc
$$
specified below. In both cases $ab\le P^{Z+\rho}<P^t$. Summing the absolute weights of the $R_{ab}/c$ contribution at fixed $e=ab$ costs at most
$$
 (\log P)^{O(1)}3^{\omega(e)}
 \sum_{c\le P^{2Z}}3^{\omega(c)}/c
 \ll (\log P)^{O(1)}3^{\omega(e)}.
$$
This too is absorbed by the input. Only the signed difference in parentheses requires the fourth moment.

For $d>P^t$ one has $gjj'\le P^{2Z-t}=P^{.01095}$. Also at least one of $h,h'$ exceeds $P^z$, since $2z<t$. By symmetry take $h>P^z$, with multiplicity two when $h'\le P^z$ and one otherwise. Centrally let $a$ be the largest eligible prime of $h$. It must divide $\delta/g$ since $g,j<P^x$. On the second interval take $a=1$. Put
$$
      b=(\delta/a)s(\delta'/g),\qquad c=(\delta'/g)/s(\delta'/g).
$$
Then $abc=d$, $P^-(c)>P^\epsilon$, $ab\le P^{Z+\rho}$ and $c\le P^Z$. Furthermore $c\ge P^{t-Z-\rho}$ and $ab\ge P^{t-Z}$.

### Justification of separation

Here are details since the fourth moment only applies to product coefficients. Fix $j,j'$. For every prime of $d$ choose one of four roles independently with probability $1/4$. The roles are the prime of $a$ when present, the remaining primes belonging only to $\delta$, the primes of $g$, and those belonging only to $\delta'$. Require matching roles and compensate by $4^{\omega(d)}$, a product over $a,b,c$. This has exactly the original mean. For each coloring on squarefree $abc$ the roles within $b$ now uniquely give $b_0,b_1,b_2$ with
$$
 b=b_0 b_1 b_2,\quad b_1=g,\quad b_2=s(\delta'/g),\quad
 \delta=a b_0 b_1,\quad \delta'=b_1 b_2 c.
$$
In particular $b_2$ is smooth, and $c$ is rough and uses the fourth color. The fourth-moment estimate itself enforces squarefreeness of $abc$. Coprimality to $N$, squarefreeness of $h,h'$ and coprimalities with the fixed omissions are all single-variable restrictions. Allow the omissions to intersect the other divisor when appropriate. The coefficient with its sign is a product in $a,b,c$, using $\varphi(h)=\varphi(j)\varphi(\delta)$ and analogously for $h'$, and including the compensating factor. It costs $P^{o(1)}/(jj')$. Neither the common factor $b_1$ nor the color choices incur an extra sum. The bound $g\le P^{.01095}$ can be imposed directly on $b_1$. The smooth-part rules are tests on $b$ and the fixed omissions. Eligibility for $h'$ is a test on $c$ because $b_1,b_2,j'$ are too small to contain any eligible prime. Centrally the choice of $a$ requires a comparison with the largest eligible prime of $b_0$ (one if absent).

The remaining comparisons are on products of positive integers, including the size tests on $h,h',d$, and on that largest eligible prime versus $a$. Separate them by truncated Perron inversion with contours of real part $1/\log P$ and height $P^C$ for a sufficiently large fixed $C$. Each threshold against an integer can be moved to a half-integer, including the comparison of two integers by shifting one of them by $1/2$. The ratios are polynomially bounded in both directions, and their logarithms are bounded away from zero by an inverse power of $P$. Thus the truncation error can be made smaller than any prescribed inverse power, even after summing all the original integer variables, while the absolute integral cost is at most a fixed power of $\log P$. Split the multiplicity according to the size of $h'$ before inversion. Split $a,b,c$ into dyads, retaining only boxes that intersect the original size conditions. The resulting weights satisfy the product form in the product window estimate, and summing the omissions costs $O((\log P)^2)$ after the $1/(jj')$ factor is extracted. Thus a uniform power saving in those dyads suffices.

## 3. Fourth-moment parameters

Write $\sigma=\log_P(ab),\gamma=\log_P c,\lambda=\log_P d,\alpha=\log_P a,\beta=\log_P b$ up to $O(1/\log P)$ for dyad endpoints. Throughout, modulo these vanishing errors,
$$
 \begin{gathered}
 .07785\le\sigma\le .0898,\qquad .07685\le\gamma\le .0888,\qquad
 .16665\le\lambda\le .1776,\\
 3\lambda-\sigma=2\lambda+\gamma\le .444<4/9,\qquad
 6\lambda-\sigma=5\lambda+\gamma\le .9768<1.
 \end{gathered}
$$
Centrally $\alpha\in[.022,.068]$ and $.00985\le\beta\le .0678$. For $\ell=v-2/3,\ n=1-v$ we have
$$
 \sigma+\max(\alpha,\beta)\le .1578<1/6-.008\le\min(\ell,n).
$$
The two remaining comparisons of (1) in the product window estimate hold since
$$
 \max(\ell,n)\le 1/6+.008
 <.16665+.07685/2-.068/4
 \le\lambda+\gamma/2-\max(\alpha,\beta)/4 .
$$

For $.852\le v\le .908$ take $a=1$ and use the following variant of that argument. A singleton modulus $1$ needs no summation, all coprimality and dyadic counting estimates still hold with $A=1,g=1$. In the frequency estimate split the gcd by
$$
 (k,l,H)^{1/2}\le (k,H)^{\theta_1}(l,H)^{\theta_2},
 \quad \theta_1+\theta_2=1/2,\quad 0\le\theta_j\le1/2 .
$$
In place of (5) of the product window estimate require $Y_j\ll R_j^{1-\theta_j}$ and $R_jY_j^{\theta_j/(1-\theta_j)}\ll K_j$. Formula (6) then has right side $P^{o(1)}[Z'+R_j^{1-\theta_j}(Z'Y_j)^{\theta_j}]$ for frequency length $Z'$. Indeed the full-period term uses $(R_j,d)d^{\theta_j-1}\le R_j^{\theta_j}$, while the incomplete term interpolates the same two bounds with powers $1-\theta_j,\theta_j$. This gives $P^{O(\xi)+o(1)}r^{\theta_j}K_j$ even at $\theta_j=0$. The product still offsets $r^{-1/2}$. In the notation of that proof, substituting the lengths with $1\le h\ll B,\,g=1$, the two sufficient conditions are
$$
    \ell<\lambda+(1-2\theta_1)\gamma,\qquad
    n<(1-\theta_2)(\lambda+\gamma).
$$
For example the first comparison for direction two uses $M/h\ll (BC^2/h)^{1-\theta_2}$, strongest at $h=1$. The second uses $(BC^2/h)(M/h)^{\theta_2/(1-\theta_2)}\ll B^2 C^4/(hM)$, also strongest there. Both comparisons in direction one are strongest at $h\asymp B$.

The diagonal restrictions hold by $2\beta\le .1796<.852-2/3$ and $\beta\le .0898<1-.908$. For $v\le .889$ take $(\theta_1,\theta_2)=(1/8,3/8)$. Then $\ell\le .889-2/3<.16665+.75\cdot .07685$ and $n\le .148<.625\cdot .2435$. For $v\ge .889$ take $(0,1/2)$. Then $\ell\le .908-2/3<.2435$ and $n\le .111<.2435/2$. This checks all the required inequalities with positive margins. If $\log_P N=5/3+o(1)$ instead of $N\asymp P^{5/3}$, use the exact scales $T=N/P,\ X=Q,\ Y=N/Q,\ L=X/T,\ M=Y/T$ in the trace. All exponent comparisons change by $o(1)$ only.

## 4. Conclusion for the block

The previous steps yield upper bound $\mathcal X/G+O_J(P(\log P)^{-J})+O(P^Z)$ for the weighted prime count on each original block. The last term handles primes at or below the sieve support bound, using bounded multiplicity. Sum over the logarithmically many blocks and remove the auxiliary prime weight by the same variance argument as in the first region of hybrid-pairs. Since $\mathcal X$ contains $\varphi(N)/N$, the two harmonic estimates of §1 give the announced multipliers. This application only invokes the old full absolute level $t=.16665$ and a new signed remainder for the indicated products. It asserts no absolute distribution theorem at level $2Z$.
