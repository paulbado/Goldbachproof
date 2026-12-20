# The divisor model on integer indices and arbitrary residue classes

**20 December 2026 · Wall II · limitation of the stated tests.** This construction uses the model and the level $d(t)$ of [conditional marginals](chatgpt-2026-12-19-conditional-marginals.md), with no GRH assumption. It constructs real weights. It does not construct a height $N$ realizing the incidences.

Let $K=5/3$, $L=\log P$, $M=P/L$, $t_q=(\log q)/L$, $\tau=10^{-5}$. For prime $\sqrt P<q\le P^K$ there are nonnegative coefficients $a_{iq}$ on the actual integer indices $1\le i\le P$ satisfying the following properties.

1. For every prime index $\ell$ and $q>P$, $a_{\ell q}=0$. Every index satisfies $\sum_{q>P}a_{iq}<1$ and $\sum_{q>\sqrt P}t_q a_{iq}=K-1/2+o(1)$ uniformly.
2. For fixed $A,\eta>0$, uniformly in $q$,
$$
 \sum_{d\le P^{d(t_q)-\eta}}
 \max_{a\bmod d}\max_{I\subseteq[1,P]}
 \left|\sum_{\substack{i\in I\\i\equiv a\bmod d}}
       (q a_{iq}-1)\right|\ll_{A,\eta}P L^{-A}.
 \tag{1}
$$
Here $I$ ranges over intervals. In particular the assertion also controls arbitrary weighted sums over the $q$ with coefficients $\ll1/q$ applied to the centered terms of (1).
3. The deficit in [deficit upper](chatgpt-2026-12-19-deficit-upper.md) §6 formed by replacing each incidence with $a_{iq}$ satisfies
$$
 \frac1M\sum_{\substack{i\le P,\ 2\le\Omega(i)\le6\\P^-(i)>P^{.074}}}
 \sum_{2/3<t_q\le1-\tau} t_q(1/q-a_{iq})>.5066
$$
for sufficiently large $P$.

The arbitrary-class estimates in (1) are statements on aggregated errors. In particular they do not give the one-unit counting error for an actual progression $q\mid N-i$ on each subinterval. The model does not impose joint factorization of the complement, either.

## 1. The coefficients

Use $w_X=1+g_X$ from the conditional marginals note. On $P e^{-\sqrt L}<i\le P$ for squarefree $i$ with $1\le\Omega(i)\le3$, use the pattern
$$
 X_i=(\log p/\log i)_{p\mid i},\qquad q a_{iq}=w_{X_i}(t_q).
$$
For $i=1$ use the unchanged weight. On small prime indices use the prime pattern as well. Elsewhere put $q a_{iq}=1$. The finitely many $t$-cell boundaries may use the neighboring rule covering the required level, with the last cell at $t=1$. At $t=K$ take the rule from above one. The functions of $t$ are finite linear combinations of fixed piecewise continuous functions with uniformly bounded coefficients. Mertens thus gives the first assertion using $\int_{1/2}^K w_X(t)dt=K-1/2$ and $w_X(t)\le7/4$ above one.

For fixed $t$, each of the symmetric changes $g_j(x_1,\ldots,x_j)$ for $j=1,2,3$ is bounded, piecewise polynomial on a fixed finite polyhedral partition of the simplex. The constant and Lipschitz bounds on each piece are uniform. This follows by dividing the uniform triangle densities and the piecewise linear semiprime projections by the respective densities in the earlier note. On its support every coordinate is at least $1/90$ and every pair sum is above $d(t)$. Boundary values may be fixed arbitrarily where different simplex pieces meet, preserving these inequalities. The two vanishing projections used below are
$$
 \sum_j\frac1{j!}\int_{\sum x_i=1}g_j(x)\prod_{i=1}^j x_i^{-1}\,dx=0,
\quad
 \sum_{j\ge2}\frac1{(j-1)!}
 \int_{\sum y_i=1-x} g_j(x,y)\prod_{i=1}^{j-1} y_i^{-1}\,dy=0
 \quad\text{for a.e. }0<x<d(t).
 \tag{2}
$$
Simplex integrals use all but the last coordinate. In the second identity the common factor $1/x$ in the projection has been removed.

## 2. Distribution of the product sums

For $I$ and $a$ in (1) the contribution from the small indices costs at most $Pe^{-\sqrt L}/d+1$. On any changed large index, $(a,d)=(i,d)$ must be 1 or a prime $p$. Indeed a pair of dividing primes has product above $i^{d(t)}>P^{d(t)-\eta}$ for large $P$. Write $p=1$ in the coprime case. For any fixed such $p$ put $Y=P/p$, $h=d/p$ and $H=P^{d(t)-\eta}/p\le\sqrt Y P^{-\eta}$. The remaining primes forming $i/p$ are at least $P^{.01}$, and the required residue $a/p\bmod h$ is reduced.

We detail a useful comparison. On the remaining one to three labelled variables, counting the products in a reduced residue class modulo $h$ can be replaced by integration with
$$
 \frac1{\varphi(h)}\prod_r\frac{dy_r}{\log y_r},
$$
with summed error $O_{A,\eta}(Y L^{-A})$ over $h\le H$, uniformly over intervals and classes chosen separately for each $h$. The domains are the product constraints on $i$, the support restrictions above, and the simplex pieces evaluated at $\log y_r/\log i$ with the fixed factor $p$ included when $p>1$.

To see this, use prime boxes with step $\Delta=L^{-B}$ in the natural logarithms of the remaining variables, retaining boxes meeting the support. Their product scale is at most $2Y$. For one prime use Bombieri–Vinogradov with the maximum over reduced classes and endpoints, at scale $O(Y)$. For two or three, split into two coefficient sequences on scales $U,V\ge P^{.01}$, $UV\ll Y$, grouping at most two primes. They have bounded coefficients. For clarity, write a nonprincipal character modulo $h$ as induced from a primitive character of conductor $r$, with $h=er$. Impose coprimality to $e$ separately in both sequences. At fixed $e$ and $r\asymp R$, the multiplicative large sieve, Cauchy and $\varphi(er)\ge\varphi(e)\varphi(r)$ bound the errors by
$$
 \ll \frac{\sqrt{(U+R^2)(V+R^2)UV}}{R\varphi(e)}
 \ll \frac{Y/R+YP^{-.005}+R\sqrt Y}{\varphi(e)}.
$$
Sum using $\sum_{e\le H}1/\varphi(e)\ll L$. This gives arbitrary logarithmic savings for $R\ge L^C$ with $C$ sufficiently large. For smaller nonprincipal conductors use Siegel–Walfisz on a single prime factor with arbitrarily high logarithmic savings. Removing factors dividing $e$ costs at most $O(L)$ primes in each variable. The principal term is given by the prime number theorem with the same removal for $h$. The desired logarithmic saving can be chosen after $B$ since the number of boxes is polynomial in $L$.

Every boundary in these variables is affine in their logarithms. At a fixed $p$ each either is constant or restricts one coordinate to width $O(\Delta)$ for boxes meeting the boundary, so their total volume in the original variables is $O(\Delta Y L^2)$. The same box comparison bounds their count, and inside complete boxes the oscillation of the weight is $O(\Delta)$. With $B>A+6$ these errors are admissible. We may exclude the finitely many boundaries themselves. Repeated remaining primes cost at most
$$
 \sum_{P^{.01}\le s\le\sqrt Y,\ (s,h)=1}\big(Y/(hs^2)+1\big)
 \ll YP^{-.01}/h+\sqrt Y
$$
per reduced class, by counting multiples of squares. If $p>1$ a repetition of $p$ in the remaining variables costs at most $Y/(ph)+1$ when $(p,h)=1$ and zero otherwise. These errors also have a power saving after summation.

## 3. Cancellation of the main terms

Use the comparison on labelled products with factors $1/j!$ for $p=1$ and $1/(j-1)!$ for $p>1$. Change variables to the product $s=i$ and the normalized logarithmic coordinates of the remaining factors, omitting the last. In the coprime case the continuous main term has outer measure $ds/(\varphi(h)\log s)$ and inner integral equal to the first sum in (2). When $p>1$ the outer measure becomes $ds/(p\varphi(h)\log s)$ and the inner sum is the second one in (2) at $x=\log p/\log s<d(t)$. The Jacobian follows by first using the natural logarithms of all free factors, whose sum is $\log(s/p)$. Both main terms vanish, also when the interval is chosen separately at each modulus. The sum of the errors over $p$ remains acceptable since the nontrivial $p$ lie above $P^{.01}$ and have bounded reciprocal sum. This proves (1).

Finally, on the changed large indices with $2/3<t_q\le1-\tau$ there is at most one prime divisor up to $P^{.074}$ since $2(.074)<13/54$. Thus the roughness indicator there equals
$$
 1-\sum_{p\le P^{.074},\ p\mid i}1 .
$$
Apply (1) to the whole interval and to these prime divisors with residue zero. The total change on rough indices is negligible, so only the prime indices have to be subtracted. By Mertens and the prime number theorem the deficit tends to $\int_{2/3}^{1-\tau}(m(t)-1)\,dt$. With the arrays `hist` and `S` of the [original checker](../../scripts/conditional_marginals_20261219.py), a lower bound is
$$
 \sum_{j=5}^{14}\frac{\mathrm{hist}[j][0]/S-1}{30}
 -10^{-5}(\mathrm{hist}[14][0]/S-1)>.50666.
$$
The rational expression on the left is exactly $506660850593125437/10^{18}$. Only the levels specified by the conditional marginals note are used here. A stronger distribution theorem involving several divisors of the complement or a direct estimate on the actual residues $N\bmod q$ may distinguish the arithmetic problem from these coefficients.
