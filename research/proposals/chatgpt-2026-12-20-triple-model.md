# A limitation on bounding the exact triple deficit by divisor projections

**Wall II · 20 December 2026 · real model for review**

[Exact checker](../../scripts/triple_model_20261220.py) · [Triple test](chatgpt-2026-12-20-marked-pairs.md) · [Underlying real model](chatgpt-2026-12-19-conditional-marginals.md)

## 1. Statement

At $K=5/3$ take the original profile $b=b_4$ of the triple test. Use the index pattern measure $\mu$ of the underlying real model. It has mass one at $(1)$ and, for $r\ge2$, is the pushforward from the labelled simplex $\sum x_i=1$ of
$$
 d\mu_r=\frac{dx_1\cdots dx_{r-1}}{r!x_1\cdots x_r}
$$
to unordered positive patterns. Write $w_X(t)=1+g_X(t)$ for the complementary log density at pattern $X$, with ordinary density one. The exact triple deficit in this model is
$$
 E_3=-\int_{1/2}^1\int_{\min X>b(t)} g_X(t)\,d\mu_3(X)\,dt .
$$

**Proposition.** There exist nonnegative densities with
$$
                 W_1=\int_1^K w_{(1)}(t)\,dt=0,
                 \qquad E_3>.17588.
$$
They are ordinary for $t<1/2$. Every pattern satisfies $\int_0^K w_X(t)\,dt=K$ and $\int_1^K w_X(t)\,dt/t\le1$. For every bounded measurable test $f$ of a subpattern,
$$
 \int g_X(t)\sum_{S\subseteq\{1,\ldots,r\},\ \sum_{i\in S}x_i\le d(t)}
           f((x_i)_{i\in S})\,d\mu(X)=0 .                              \tag{1}
$$
Here $r=|X|$, the empty subpattern is included, and we use the full signed level in [semiprime floor](chatgpt-2026-12-20-semiprime-floor.md) §2 on $1/2<t<1$, and $23/90$ above one. Statements about densities hold up to null sets. The prime pattern retains the smooth partition law of [conditional marginals](chatgpt-2026-12-19-conditional-marginals.md) §2.

In particular these real constraints alone cannot imply $E_3\le.07023$, even at zero prime witness. Only exact triples are counted in $E_3$. Auxiliary patterns used to preserve (1) do not contribute to this statistic. There is no assertion of arithmetic divisibility or of joint complement partitions at composite indices.

## 2. Preserving the projections

On the fifteen successive intervals of width $1/30$ starting at $1/2$, use $d_0=D/90$ with
$$
 D=(45,44,42,41,39,37,35,34,32,30,28,27,26,25,23).
$$
The checker verifies $d_0\ge d(t)$ at the left endpoints, sufficient by monotonicity. At fixed $t$ the following changes to the measure start from $\mu$. They preserve its total mass and every projection onto a single coordinate below $d_0$. Every modified pattern has all pair sums strictly above $d_0$ almost everywhere, so this implies (1).

First make the following **unscaled** change. For each triple with $b(t)<x<d_0$ and $d_0<y\le z$, remove its entire ordinary mass and put it on $(x,1-x)$. Thus one small coordinate is preserved. The removed triple mass is
$$
 A=\int_{b(t)}^{\min(d_0,1-2d_0)}
        \frac{\log((1-x-d_0)/d_0)}{x(1-x)}\,dx
$$
with zero for an empty interval. This follows by integrating $dy/(xy(1-x-y))$ from $d_0$ to $(1-x)/2$. The added density relative to the ordinary two-part measure is at most $\log(67/23)<4/3$.

For the **scaled** changes use the following rules.

* Remove the two-part patterns with both coordinates above $d_0$, transferring their mass $\log((1-d_0)/d_0)$ to $(1)$.
* Remove the lower slice masses from §3 on triples with all coordinate bins at least $D$, transferring this mass $B$ to $(1)$.
* Add a mass $m$ on a slice of three or four coordinates from the checker. It has $k\ge2$ coordinates below $d_0$. For each such coordinate $x$, subtract its projection from the two-part patterns $(x,1-x)$. Transfer $(k-1)m$ to $(1)$.

The prime capacity before scaling is $C=\log((1-d_0)/d_0)+B+\sum(k-1)m$. At every $t$ multiply these three rules by $\lambda(t)=(m_*(t)-1)/C$, where $m_*$ denotes the prime intensity from the underlying real model. Its verified cell extrema are imported by the checker. They give $0<\lambda<1$. This yields precisely $m_*$ at the prime pattern. The unscaled removal, scaled removal and additions on triples are on disjoint regions with respectively one, zero and at least two small coordinates.

## 3. Verifying the positive measures

Put $n=90$ and sort coordinate bin numbers $i_1\le\cdots\le i_r$ for bins of width $1/n$. Set $l=n-\sum i_j$. The fractional parts $v_j=nx_j-i_j$ sum to $l$. Use the uniform probability law on this slice, forgetting labels. Its volume in the first $r-1$ bin coordinates is $V$. With $a_u$ the multiplicity of bin $u$, the ordinary measure dominates this probability law times
$$
        M_i=\frac{nV}{\prod_u a_u!\,\prod_j(i_j+1)}.
$$
This follows by bounding the simplex density from below and summing over the distinct permutations of the bin numbers. These are the lower slice masses used for $B$ above. For the positive records, $i_1+i_2+\max(0,l-r+2)\ge D$ guarantees the pair restriction.

The normalized density of any one fractional coordinate on its bin is a quadratic polynomial. The table lists its coefficients in the Bernstein basis $((1-v)^2,2v(1-v),v^2)$.

| $r$ | $l$ | $V$ | Coefficients |
|---|---|---|---|
| 3 | 1 | $1/2$ | $(2,1,0)$ |
| 3 | 2 | $1/2$ | $(0,1,2)$ |
| 4 | 1 | $1/6$ | $(3,0,0)$ |
| 4 | 2 | $2/3$ | $(3/4,3/2,3/4)$ |
| 4 | 3 | $1/6$ | $(0,0,3)$ |

Indeed the slice volume on $r$ coordinates at sum $s$ is $\sum_{a=0}^r(-1)^a\binom ra(s-a)_+^{r-1}/(r-1)!$ by inclusion-exclusion. Divide the volume on $r-1$ coordinates at sum $l-v$ by that on $r$ coordinates at $l$.

In each bin $u<D$ sum these coefficients times $nm$ over each occurrence of the coordinate. The checker bounds them by the corresponding coefficients of the tangent at $v=1/2$ to the convex ordinary density $n/(u+v)+n/(n-u-v)$. The tangent coefficients are its values at $0,1/2,1$. Positivity of the Bernstein basis bounds all the subtracted projections by the ordinary mass. Thus all resulting measures are nonnegative.

## 4. Completion and the triple statistic

For each fixed positive record geometry the checker bounds $\sum m/M_i\le20$ over all fifteen cells. The integrated change for any such pattern is therefore at most $20/30=2/3$. This bound holds for the two-part patterns by the estimate on the unscaled change. At $(1)$ it is an equality since the prime intensity integrates to $7/6$ over $(1/2,1)$. The lower bound is $-1/2$ by nonnegativity. Complete the densities on $1<t<5/3$ by setting
$$
 g_X(t)=-\tfrac32\int_{1/2}^1 g_X(v)\,dv .
$$
This preserves (1) through $23/90$, ensures nonnegativity and restores total log mass. The count above one is at most $(7/4)\log(5/3)<1$.

On each cell let $\lambda_-$ be the verified lower bound on the scaling factor. The triple deficit per unit of $t$ is at least
$$
 A+\lambda_-B-\sum_{r=3,\ (i_1+1)/90>b(t)}m .
$$
In the last term the entire slice is charged even when only a fraction meets the cutoff. The checker uses 500 right rectangles in $A$, whose integrand decreases, and the first 16 positive terms of the inverse hyperbolic tangent series for the logarithms. For the capacity upper bound it adds $2v^{33}/(33(1-v^2))$ with $v=1-2d_0$. Rounding the positive part on each cell down to nine decimals and integrating yields a lower bound above $.1758870$. The records were found by numerical linear programming. All comparisons in the checker use rational arithmetic.

## 5. Exact triples on integer indices with real incidence weights

One can also apply the construction of [finite marginals](chatgpt-2026-12-20-finite-marginals.md) §§1–3 to these densities. In that construction replace the bound of three on the number of index factors carrying modified weights by four, and use the levels in §1 above. All supported coordinates are at least $1/90$, and all pair sums exceed the level. The weights are bounded and Lipschitz on each piece of a finite polyhedral partition. This includes the extra logarithm from the one-small-part transfer, since both numerator and denominator in its argument stay bounded away from zero. The finite note's two cancellation identities are exactly (1) here for the empty and singleton subpatterns.

For clarity, with four free prime factors the box argument there groups one prime against the remaining three, with bounded coefficient multiplicities. The scales on both sides still exceed $P^{.01}$, and the same estimate for the nonprincipal character terms applies. With a small marked prime fixed, at most three factors remain free. In the four-variable case a boundary strip of logarithmic width $\Delta$ has volume $O(\Delta Y L^3)$ by integrating three free logarithmic variables, using the notation there. This additional log power is absorbed by choosing the box mesh $\Delta=L^{-B}$ with $B>A+10$ and increasing the saving in the prime box comparisons. The treatment of repetitions and the cancellation after the change to product and normalized logarithms are unchanged.

Thus those integer-index weights satisfy the arbitrary-class bound (1) of the finite note, with zero prime witness. Their triple deficit tends to the integral in §1. Indeed for each modulus cell, in the prime product comparison with modulus one, the index cutoff $\log p/\log P>b$ becomes $\log p/\log i>b+O(L^{-1/2})$ on $Pe^{-\sqrt L}<i\le P$. The limiting measure gives zero mass to the boundary and the weights are bounded. Sum over $q$ by Mertens using the finite linear combinations of piecewise continuous functions of $t_q$. Hence even the integer-index version with real weights permits an exact triple deficit exceeding $.17588$. The deterministic incidence condition $q\mid N-i$ remains outside this model.
