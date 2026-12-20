# What propagates from a prescribed failure

**20 December 2026 · Wall II · analytic proposal for independent review**

[Four factors](chatgpt-2026-12-20-four-factor-deficit.md) · [Local Fourier estimate](chatgpt-2026-12-20-square-root-windows.md) · [A single exception in a model](chatgpt-2026-12-20-translated-marginals.md) · [Finite arithmetic checks](../../scripts/propagation_20261220.py)

## 1. Statement at a single height

We use Dirichlet GRH as a hypothesis. The applications to a bad family use the stated prior analytic inputs in addition. No estimate below excludes a single bad family. The transfer theorem itself holds for bounded signed coefficients and needs no failure hypothesis.

Fix $0<\theta<1$, let $L=\log P$, $M=P/L$ and put
$$
 H=\lfloor P^\theta\rfloor,\qquad w=\tfrac18\log H,\qquad
 W=\prod_{p\le w}p,\qquad B=W/\varphi(W),\qquad J=\lfloor H/W\rfloor .
$$
Here and below $p$ in prime products denotes a prime. By the prime number theorem and Mertens, $W=H^{1/8+o(1)}$, $B\sim e^\gamma\log w$ and $J=H^{7/8+o(1)}$. Consider either choice of sign, with $h=\pm Wj$ and $1\le j\le J$. All these shifts are even.

Let $a_i$ be arbitrary real or complex coefficients bounded by a fixed constant, supported on $1<i\le P$ with least prime factor above $P^b$ for some fixed $0<b<1$. Then, for all except
$$
                   O_{b,\theta}\left(\frac{J}{L\sqrt{\log L}}\right)         \tag{1}
$$
values of $j$, we have
$$
 \boxed{\quad
 \frac L{BM}\sum_{\substack{1<i\le P\\3\le i+h\le P,\ i+h\ {\rm prime}}} a_i
       = \frac1M\sum_i a_i + O_{b,\theta}((\log L)^{-1/4}) .
 \quad}                                                                    \tag{2}
$$
Constants also allow the fixed coefficient bound. The coefficients may be chosen using the prescribed height, before the shift is selected. The exceptional set can depend on the coefficients. Any fixed finite number of applications hold simultaneously by union. A statement uniform over every possible choice of coefficients **after** seeing $h$ would be false.

The logarithmic saving in (1) permits a further prime condition. With $\theta=4/5$, for any **one specified** $i_0$ with $H+3\le i_0\le P-H$ and $(i_0,W)=1$ one may require $i_0+h$ prime and still have at least $P^{.69}$ shifts satisfying (2), of either given sign. Indeed GRH gives a prime count at least
$$
                   \frac{H}{\varphi(W)L}-O(\sqrt P\,L^2)
                         \gg \frac{BJ}{L}
$$
in the progression. This follows by the GRH prime number theorem in arithmetic progressions at the two endpoints, or by its log-weighted form followed by division by $L$. The error and (1) are negligible. Here $J=P^{.70+o(1)}$ and $\sqrt H=P^{.40+o(1)}$.

## 2. Application to the deficit and to witnesses

For even $P^{5/3}\le N=P^K\le P^2$ put $\mathcal Q=(P^{5/8},P^{1-10^{-5}}]$ and
$$
 e_X(i)=\sum_{q\in\mathcal Q,\ q\ {\rm prime}} (\log_P q)
                      (1/q-\mathbf1_{q\mid X-i}),\qquad
 \mathcal C=\{1<i\le P:P^-(i)>P^{.074},\ 2\le\Omega(i)\le4\}.
$$
Use the fixed-height deficit $D=M^{-1}\sum_{i\in\mathcal C}e_N(i)$ and, at $X=N+h$, form
$$
 D_{\rm tr}(h)=\frac L{BM}\sum_{\substack{3\le\ell\le P,\ \ell\ {\rm prime}\\
                                         \ell-h\in\mathcal C}}
                                         e_{N+h}(\ell).
$$
The equality $(N+h)-(i+h)=N-i$ is exact. Each row weight is bounded by Mertens and the total log mass of the complement. Applying (2) gives
$$
                          D_{\rm tr}(h)=D+o(1) .                           \tag{3}
$$
If all odd prime rows at $N$ are $P$-smooth, $W_1=o(1)$ since the possible row at 2 is negligible. Under the analytic assumptions of [four factors](chatgpt-2026-12-20-four-factor-deficit.md), (1) there gives $D>.09077-o(1)$. Thus $D_{\rm tr}(h)>.0907$ for all but (1) of the shifts. The original six-factor deficit over $q>P^{2/3}$ has the same transfer formula with its own index and modulus ranges.

For the witness calculation let $S_2$ consist of the squarefree indices $i=pr\le P$ with $P^{.1}<p<r$ prime, $(i,N)=1$ and $P^+(N-i)>P$. At failure the [two least factors estimate](chatgpt-2026-12-20-least-two.md) gives $|S_2|>.3448M$ under its analytic inputs. Apply (2) to $\mathbf1_{S_2}$. For the same shifts as in (3) we obtain
$$
 \#\{i\in S_2:3\le i+h\le P,\ i+h\ {\rm prime}\}
                   > .3447\, B P/L^2 .                                    \tag{4}
$$
Every such translated prime index has a complementary prime factor above $P$. For each fixed shift the factors so obtained are distinct, since otherwise the difference of two indices would be a nonzero multiple of a larger prime. There are interior choices $i_0\in S_2$ since $2H=o(M)$. The additional prime condition in §1 therefore permits any one chosen interior witness and its particular complementary prime to persist across at least $P^{.69}$ shifts. The other witnesses may vary.

For negative shifts (4) is consistent with [firstHeight_shift](../../Goldbach/WilliamsonFirstHeight.lean). At a least bad height successes are required at earlier heights of the same rank. At the original height the translated indices in (4) are composites. For applications keeping both heights inside the band choose the sign pointing into it.

### What would suffice for a contradiction

For example take $\theta=4/5$. A bound $D_{\rm tr}(h)\le .0907$ on at least $cJ/L$ shifts of one sign, for any fixed $c>0$ under the failure hypothesis, would contradict (1) and (3). This is a sufficient test on a family of shifts. The transfer also shows why estimating this test may be difficult.

In the usual normalization by $M$ the selected rows contribute $(B/L)D_{\rm tr}(h)$, tending to zero. More importantly the restriction $\ell-h\in\mathcal C$ **changes with the height**. The previous square-root theorem for the ordinary prime excess has no such restriction. For shifts into the band that theorem makes the full prime deficit on $\mathcal Q$ of size $O(L^{-2})$ apart from $O(\sqrt H L^C)$ exceptions. In fact its proof treats the prime index cutoff below $P^{1/2}$ at negligible cost. Consequently under failure on all but (1) shifts, the complementary prime sample $\ell-h\notin\mathcal C$ must have signed deficit below $-.0906 B/L$ after division by $M$. This follows by subtraction and $\sqrt H L^C=o(J/L^2)$. Cancellation between the two samples is permitted. Thus (3) does not propagate ordinary exceptions.

## 3. Proof of the transfer theorem

We give the details to distinguish the uniformity in the fixed coefficients from the dependence on the shift. In estimates $\ll_*$ allows powers of $L$. We use the additive large sieve and the elementary upper sieve.

### The prime approximation

Set $R=\lfloor H^{1/4}\rfloor$, $c_v(n)=\sum_{a\bmod v}^*e(an/v)$ and
$$
 U(n)=\mathbf1_{1\le n\le P}
          \sum_{v\le R}\frac{\mu(v)}{\varphi(v)}c_v(n),\qquad
 T(n)=\mathbf1_{n\le P,\ n\ {\rm prime}}\log n .
$$
Here $\mu$ is the Möbius function and $e(x)=\exp(2\pi\mathrm i x)$. With the positive Fourier sign, the one-prime specialization of [the local Fourier proof](chatgpt-2026-12-20-square-root-windows.md) §3 gives
$$
 \sup_\gamma\int_{\|\alpha-\gamma\|\le1/H}
      |\widehat T(\alpha)-\widehat U(\alpha)|^2d\alpha
                   \ll_*P/\sqrt H .                                      \tag{5}
$$
To see the log-weighted version directly, approximate the centre by a reduced $a/v$ with $v\le\sqrt H$ and enlarge to radius $\Delta=3/(v\sqrt H)$. On dyads $(Y/2,Y]$ omit primes dividing $v$ at cost $O(L)$. Expand the rational additive phase in characters with coefficient norm $\ell^1\le\sqrt{\varphi(v)}$. The principal continuous measure in the cited proof is now $dx$. Its coefficient is $\mu(v)/\varphi(v)$. The same Mellin estimate follows by omitting division by the logarithm in (4) there. Formula (5) there, with radius at least $1/Y$, bounds the squared integral of the remainder by $\ll_* v(1+\Delta Y)$. The sum over dyads costs only logarithms since $v\le \sqrt H\le P/\sqrt H$. One may stop at bounded $Y$. Replacing the matching integral by the exponential sum costs $O(1)$ for a frequency within half a unit of its centre by the geometric series. If $v>R$, simply use squared integral $\ll_* P/v^2$ for that main term. For each other denominator $u\le R$ the distances to the other reduced centres are at least $1/(2uv)$ on the original arc, and sum of reciprocal distances is $O(uv+u\log(2u))$ by spacing. Their combined pointwise contribution is $\ll_*Rv$, of squared integral $\ll_* H^{1/2}$ on the arc. This proves (5).


### The error after testing

The support of the coefficients has size $O_b(M)$ by the elementary upper sieve. Discard $i\le 2P/L^6$ or $i>P-H$, at a cost $O((P/L^6+H)L)$ in either the prime log sum or the desired main term. This is negligible even compared to $M/L$. Keep the notation $a_i$ for the trimmed sequence. The argument $i+h$ now lies in the support interval of $U$ and is at least $P/L^6$.

For any test coefficients $\xi_h$ on $|h|\le H$, the polynomial $Z(\alpha)=\sum_h\xi_h e(h\alpha)$ satisfies $\sum_I\sup_I |Z|^2\ll H\sum_h|\xi_h|^2$ on a partition into arcs of length $1/H$ by Sobolev and Parseval. Integrating against the error and the transform of $a$, Cauchy and (5) give by duality
$$
 \sum_{|h|\le H}\left|\sum_i a_i(T(i+h)-U(i+h))\right|^2
                  \ll_* M P\sqrt H .                                    \tag{6}
$$
This uses $\sum_i|a_i|^2\ll M$. The same bound applies upon restriction to the progression. With $\delta=(\log L)^{-1/4}$ the number of errors larger than $\delta BM$ is $\ll_*\sqrt H=o(J/L^2)$.

### The main term and the variance on the progression

For a squarefree $v\le R$ write $v=ed$ with $e\mid W$ and $(d,W)=1$. Since $w<P^b$ and $W\mid h$, every retained $i+h$ is coprime to $W$, and $c_e(i+h)=\mu(e)$. Define
$$
 B_d=\sum_{e\mid W,\ e\le R/d}\frac{1}{\varphi(e)}\le B.
$$
All divisors of $W$ occur at $d=1$ because $W<R$, hence $B_1=B$. The contribution from $d=1$ is exactly $B\sum_i a_i$. Writing $A(\alpha)=\sum_i a_i e(i\alpha)$, the remainder is
$$
 \sum_{\substack{1<d\le R\\(d,W)=1}}
  \frac{\mu(d)B_d}{\varphi(d)}
       \sum_{s\bmod d}^{*} A(s/d)e(\pm Wjs/d).                         \tag{7}
$$
Multiplication by $W$ permutes the reduced numerators for each denominator. The resulting frequencies are $R^{-2}$-separated. The large sieve in $j$ bounds the sum of squares of (7) by
$$
 (J+R^2)B^2
    \sum_{\substack{1<d\le R\\(d,W)=1}}
      \frac{\mu(d)^2}{\varphi(d)^2}
      \sum_{s\bmod d}^{*}|A(s/d)|^2 .
$$

For $d\le R\le P^{1/4}$ and any residue $r$, the number of possible indices in that class is $\ll_b M/\varphi(d)$. Indeed sieve $i=r+kd$ by primes up to $P^{\min(b/2,1/20)}$ not dividing $d$, at level $P^{1/3}$. Each local exclusion removes one class, the product is $\ll_b d/(\varphi(d)L)$ and the rounding errors at this level are negligible against $P/(dL)$. Hence by orthogonality
$$
 \sum_{s\bmod d} |A(s/d)|^2=d\sum_{r\bmod d}
          \left|\sum_{i\equiv r\bmod d}a_i\right|^2
                   \ll_b dM^2/\varphi(d).
$$
Since $R^2=o(J)$ the total variance is at most a constant times
$$
 JB^2 M^2\left(\prod_{p>w}\left(1+\frac p{(p-1)^3}\right)-1\right)
                  \ll \frac{JB^2 M^2}{w\log w}.
$$
The last estimate uses $\sum_{p>w}p^{-2}\ll 1/(w\log w)$ by the prime count upper bound. Chebyshev at threshold $\delta BM$ gives (1), since $w\asymp_\theta L$.

We have proved the log-weighted version of (2). Apply it also to $|a_i|$. On the trimmed interval $\log(i+h)=L+O(\log L)$. The absolute-weight estimate bounds the cost of replacing this logarithm by $L$ by $O(BM\log L/L)$ on the common good shifts. Restore the trimmed indices by the original trivial bound. This proves (2).

## 4. Checks and scope

The checker verifies the finite identities underlying (7), including both signs, the role of the primorial, the translation of the actual divisibility weights, and the exponent comparisons. The analytic arguments use GRH, the sieve estimates and the cited prior results. They are not certified by these finite tests or by Lean.

