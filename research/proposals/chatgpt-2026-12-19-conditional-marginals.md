# Conditional divisor identities allow the marked excess entirely on triples

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Limitation of specified real-variable constraints, proposed for review. No arithmetic counterexample.
- **Checks** [Triangle weights and integral bounds](../../scripts/conditional_marginals_20261219.py)
- **Inputs** [Smooth partition calculation](chatgpt-2026-12-19-smooth-model.md), [composite deficit](chatgpt-2026-12-19-composite-log.md), [marked indices](chatgpt-2026-12-19-marked-indices.md) and [rough crossing](chatgpt-2026-12-19-rough-crossing.md).

## 1. The model and the result

Set $K=5/3$. Index patterns are finite unordered partitions $X=(x_1,\ldots,x_j)$ of one into positive real parts, corresponding to the logarithmic sizes of the prime factors of an index. Use mass one at $X=(1)$. For $j\ge2$ use the symmetric measure
$$
             d\mu_j=\frac{dx_1\cdots dx_{j-1}}{j! x_1\cdots x_j},
             \qquad x_j=1-\sum_{i<j}x_i>0 ,
$$
on the labelled simplex, pushed to unordered patterns. Write $\mu=\sum_j\mu_j$. On requiring all parts above $z>0$ this measure is finite, with mass $R_j(1/z)$ for each $j$. Indeed multiply the density by $\sum x_i=1$ and use symmetry to get the distinguished-prime simplex integral of the [rough-number recurrence](chatgpt-2026-12-19-large-factor-indices.md) §3.

A complement intensity $w_X(t)$ at size $t\in(0,K)$ means log mass $w_X(t)\,dt$ and count $w_X(t)\,dt/t$, with reference intensity one. Put $g_X(t)=w_X(t)-1$. For each $t$ consider all the following divisor constraints, indexed by bounded measurable functions $f$ of subpatterns:
$$
    \int g_X(t)\sum_{S\subseteq\{1,\ldots,j\}\atop
                   \sum_{i\in S}x_i\le d(t)} f((x_i)_{i\in S})\,d\mu(X)=0 .
                                                                      \tag{1}
$$
The empty subset is included. For $t<1/2$ take $d(t)=1$. For $1/2<t<1$ put $f_0=(6-K-3t)/6$ and
$$
\begin{aligned}
 a_1&=\min((K-2t)/18,(t-K/3)/4),\\
 a_2&=\min((K-2t)/18,(2K/3-t)/22,(K-1)/24),\\
 d(t)&=\max(1-t, f_0, f_0+(2t-K)/18, f_0+(15t-7K)/246, f_0+(8K-15t)/246,
                    f_0+a_1,f_0+a_2).
\end{aligned}
$$
All seven entries are nonincreasing at $K=5/3$ and their maximum lies in $[13/54,1/2]$.
For $1<t<K$ take $d(t)=13/54$. This idealizes exact cancellation for each factorization of the selected divisor, even through the larger signed level. The constraints concern the logarithmic factors of the index. They do not encode the actual integer residue classes.

**Proposition.** There are nonnegative intensities satisfying (1) and the following conditions, up to measure-zero boundaries.

1. Every index pattern has $w_X(t)=1$ for $t<1/2$, $\int_0^K w_X(t)\,dt=K$ and $\int_1^K w_X(t)\,dt/t\le1$.
2. At the prime pattern there is a probability law on partitions of $K$ realizing that intensity, with all parts below one. Its small-part ordered factorial densities are the ordinary products $\prod du_i/u_i$ on total size at most $1/2$. Its unordered pair density on two parts $1/2<u<v<1$ is at most $5\,du\,dv/(uv)$.
3. Every index pattern with at least four parts has **exactly ordinary** intensity. All changes are supported on patterns of one, two or three parts with minimum at least $1/90$.
4. With the indicated tests evaluated as integrals, $W=0$, $D_2+D_3=2/3$, $\mathcal X(B)>.241$, $\mathcal X(B_{11})>.036$ and $H>.260$. All three positive excesses come from three-factor indices alone.

In particular these tests and the conditional log-size constraints (1) permit the same exceptional model. The model only gives marginal intensities at composite indices. Neither joint partitions there nor simultaneous congruences $q\mid N-i$ are asserted. A proof that changes the conclusion can use information beyond the listed constraints.

## 2. The smooth prime-index law

Use the Poisson construction in the smooth partition note with $a=1/2$. Write $\rho$ for Dickman's function, equal to one on $[0,1]$ with $v\rho'(v)=-\rho(v-1)$ thereafter. The sum of the Poisson points in $(0,a]$ has density $c_0\rho(2h)$ by the same integral equation as there. Use the following variant of its tilt.

On $h\in[K-1,K-1/2]$ let $e(h)$ be the step height in the checker, in increasing order of $K-h$, on the fifteen cells of width $1/30$. Put
$$
 C_0=\int e(h)\rho(2h-1)\,dh,\qquad \eta(h)=e(h)/C_0 ,
$$
taking $e=0$ outside its support. On $0<z<1/2$ let
$$
 V(z)=\int_{h>z+1/2}\eta(h)\frac{\rho(2(h-z)-1)}{h-z}\,dh .
$$
Take $V=\eta$ on $[1/2,\infty)$. Weight the Poisson law by $V(h)/c_0$ at total $h$. For any selected small points of total $r\le1/2$ the relative factorial density is
$$
             \int_r^\infty V(h)\rho(2(h-r))\,dh=1 .
$$
Indeed it equals one at $r=1/2$ by the normalization. Its derivative on $(0,1/2)$ is $-V(r)+V(r)=0$ by the delay equation. At zero this also proves normalization. Only this range of factorial identities is needed.

For $h\ge1/2$, append $t=K-h\in(1/2,1)$. For $h<1/2$ append two parts with sum $s=K-h$, choosing the smaller $u$ with density $1/(J(s)u(s-u))$ for $\max(1/2,s-1)<u<s/2$, where
$$
   J(s)=s^{-1}\log\frac{\min(1,s-1/2)}{\max(1/2,s-1)} .
$$
The unordered pair density relative to $du\,dv/(uv)$ is $A(s)=V(K-s)/J(s)$, since $\rho(2h)=1$ on this branch. The desired prime intensity on $1/2<t<1$ is
$$
 m(t)=t\eta(K-t)\rho(2(K-t))
        +\int_{\max(K-1/2,t+1/2)}^{\min(K,t+1)}
                           \frac{A(s)}{s-t}\,ds .                  \tag{2}
$$
It integrates to $7/6$. The checker proves $A<5$, $m>1$ and the upper bounds used below.

## 3. Trades preserving every tested index divisor

Fix a $t$ cell and let $D=\lceil 90 d(t_{\rm left})\rceil$, $d_0=D/90$. Thus $d(t)\le d_0\le1/2$. We construct a signed change to the index measure at this size. All the following changes transfer positive mass to the prime pattern $(1)$.

- Remove the ordinary mass of semiprimes $(u,1-u)$ for $d_0<u<1/2$. This gives capacity $\log((1-d_0)/d_0)$.
- Remove a specified part of the ordinary mass of triples with all factors above $d_0$. Transfer the same mass to $(1)$.
- Add mass to certain triples $(u,v,w)$ with exactly $k=2$ or $3$ factors below $d_0$, and with **all pair sums above** $d_0$. For each unit added, subtract one unit at the semiprime $(x,1-x)$ for every factor $x<d_0$ of the triple. Add $k-1$ units at $(1)$.

The last operation is integrated over triples. Each operation preserves total mass. In the last one, the entire projection of the signed change onto factors $x\le d_0$ is zero, even with an arbitrary weight depending on $x$. No changed pattern has a two-element subset with sum $\le d_0$. Thus (1) holds through $d_0$.

### Bounds for the transfers

Use $n=90$. The triples are divided into cells according to the sorted bin numbers $1\le i\le j\le k$ of their factors, each bin having width $1/n$. The integer $l=n-i-j-k$ is one or two. In bin coordinates the fractional parts sum to $l$, forming a triangle of area $1/(2n^2)$ in the first two original coordinates. Use the uniform law on this triangle, forgetting labels. The ordinary measure dominates this law times
$$
       b(i,j,k)=\frac{n}{2r(i+1)(j+1)(k+1)},
$$
where $r$ is $6$ if all bins coincide, $2$ if just two coincide and $1$ otherwise. This follows from the lower bound on $1/(uvw)$ and the $6/r$ permutations of the bins. In the second operation above remove exactly this amount, uniformly on each triangle with $i\ge D$.

The third operation uses the nonnegative masses in the checker. Its records have $j<D$ and $i+j+l-1\ge D$, which gives the required pair restriction even if bins coincide. For coordinate bin $b$ a uniform law on one triangle has projection density $2n(1-v)$ for $l=1$ and $2nv$ for $l=2$, where $v=nx-b$. The sum of projected densities is therefore linear on each bin. On $b<D$ it must be at most the ordinary semiprime density
$$
                 \frac1{x(1-x)}=\frac n{b+v}+\frac n{n-b-v}.
$$
The checker compares both endpoints to the tangent at $v=1/2$ of this convex function. There is no overlap with the first removal. Consequently the total altered measure is nonnegative.

The total capacity $C$ in a $t$ cell exceeds $m(t)-1$ throughout that cell. Scale every operation on that cell at size $t$ by $(m(t)-1)/C$. This gives exactly the required peak at the prime pattern. Use the density of this signed change relative to $\mu$ for $g_X(t)$. The checker also verifies that the sum of all positive masses on any given triangle over all fifteen cells is at most $20b(i,j,k)$. Therefore
$$
        -1/2\le \int_{1/2}^1 g_X(t)\,dt\le20/30=2/3
$$
for every affected pattern, with equality at the upper end for the prime pattern by (2).

## 4. Completion above one

Put $g_X=0$ on $(0,1/2)$ and set
$$
             g_X(t)=-\tfrac32\int_{1/2}^1 g_X(v)\,dv
                   \qquad(1<t<K).
$$
This gives nonnegative $w_X=1+g_X$ with the correct total logarithm. Its intensity above one is at most $7/4$, with expected count bounded by $(7/4)\log(5/3)<1$. At the prime pattern the intensity there vanishes. Equation (1) above one follows by integration since $13/54$ is the minimum earlier level. All signed changes have finite mass and there are at most three index factors on their support.

## 5. Simultaneous tests

For the centered composite test, the moving cutoff $z$ satisfies $2z<d(t)$. On all changed patterns the indicator of minimum above $z$ equals one minus the number of factors at most $z$. Thus (1) makes the total change on rough patterns zero. Only the two composite types $2,3$ can compensate for the prime contribution. With the deficit sign of that test,
$$
               D_2+D_3=\int_{1/2}^1(m(t)-1)\,dt=2/3 .
$$

Write $d'$ for the rounded absolute level in the marked test, so $d'\le d(t)$. The change on $S_{d'/7}$ vanishes by the same argument. For a selected index factor of size $u\le y$, every other factor on the changed support is larger than $d'-u$. This is at least $z(u)$ for either weight since $d'-u\ge.045$ when the floor $.011$ is used. Therefore the conditional term of the marking identity is just a singleton sum on the changed support. Its change is also zero. The centered mark thus equals the change on $S_y$, with no loss from truncating at eleven factors. The total intensity on $S_y$ is at least $m(t)$, and the reference is $R(1/y)$, giving
$$
          \mathcal X\ge 7/6-\int_{1/2}^1R(1/y)\,dt
$$
for each of the two weights with its own $y$. These are stronger than the comparisons in the [marked calculation](chatgpt-2026-12-19-marked-indices.md) (5)–(7) since the error and tail costs are absent. For the [rough crossing](chatgpt-2026-12-19-rough-crossing.md), the tiny cutoff is below $1/90$ and every changed pattern has at most singleton subsets through the crossing level $y$. Hence the centered truncated Möbius sum is zero by (1). The same lower comparison for that value of $y$ proves the stated bound for $H$. All three weights vanish on primes and semiprimes, and all changes on four or more factors vanish. The excesses here are entirely on triples.

## 6. Verification details

The integer arrays in the script are witnesses, so the search used to find them need not be trusted. For (2) the script uses mesh $1/7200$ and scale $10^{14}$. The two formulas
$$
 \rho(x)=1-\log^+x+\int_2^{\max(2,x)}\frac{\log(v-1)}v\,dv
                   \quad(0<x\le3),\qquad
 I(y)=\int_{1/2}^{\max(y,1/2)}\frac{\rho(2u-1)}u\,du
$$
give outward rectangle enclosures, taking opposite endpoints for an increasing numerator and a decreasing reciprocal. In $V(z)$ the unnormalized contribution from a height step $[p,q]$ is $e(p+)(I(q-z)-I(p-z))$. Each term is bounded separately with monotone endpoints. For $J(s)$ split at $3/2$ and enclose the numerator logarithm and $s$ separately. To integrate (2), each cell for $t$ is further partitioned into intervals of width $4/7200$. Enlarge or contract the limits of integration in $s$ and use the bounds on $A(s)$ and $1/(s-t)$ on each rectangle. The pair density stays below five and every capacity margin is above $.01$. The logarithm in the first removal is minorized by the positive partial series of $2\operatorname{atanh}(1-2d_0)$. All triangle, projection and capacity comparisons are rational.

The model does not impose all possible mixed conditions involving several divisors of the complement and a factorization of the index. In particular one could distinguish it from arithmetic rows by obtaining a sufficiently strong estimate at indices with three factors, or by controlling interactions among those rows.
