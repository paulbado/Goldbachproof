# Excess on every cut of one set of deficient prime moduli

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Necessary condition for independent review. Exclusion of this configuration remains open.
- **Checks** [Directed bounds and finite identities](../../scripts/internal_cuts_20261219.py)

## 1. The cut condition

Let $N=P^K$ be even, $5/3\le K\le1.68$, $M=P/\log P$. Assume all $N-\ell$ with $\ell\le P$ an odd prime have no prime factor above $P$. Use $t_q=\log_P q$ and the original weight $c_K(u,v)$ with $a=2671/2000$. The vertices are all primes in $(\sqrt P,P)$. For distinct vertices put
$$
 C_{qr}=c_K(t_q,t_r)\mathbf1_{qr\le N},\qquad
 W_{qr}=C_{qr}\sum_{\ell\le P,\ \ell\text{ odd prime}}\mathbf1_{qr\mid N-\ell}.
$$
Set both diagonals to zero. Define $h(H)=\sum_{q\in H}1/q$,
$$
 T_H=\sum_{q<r\in H}W_{qr},\qquad
 J_H=\sum_{q<r\in H} C_{qr}/(qr).
$$
For disjoint $A,B$ write $T(A,B)$ and $J(A,B)$ for their cross sums, with one endpoint in each set. Use the fixed selector of [deficit core](chatgpt-2026-12-19-deficit-core.md)
$$
 G=\{q:Y_q^*>.42,\ Z_q^*>.08775\}.
$$
Both tests use $F_i=1-a\sum_{p\le\sqrt P}v_p(N-i)\log_P p$. The first is the signed sum at prime indices in the class of $N$, normalized by $M/q$. The second is the signed deficit in that class at composite indices having at most ten prime factors and least prime factor above $P^{1/41}$.

**Proposition.** For each $s\in[0,1]$ put $l=.42(1-s)+.0008s$. There is a set $H\subseteq G$ with $h(H)>l/7.535$ and a number $\tau>2.27s$ such that
$$
 \begin{aligned}
 T_H/M&>l h(H)+\tau J_H,\\
 T(A,B)/M&\ge\tau J(A,B) &&(A\sqcup B=H),\\
 \frac qM\sum_{r\in H}W_{qr}
   &\ge l+\tau\sum_{r\in H}\frac{C_{qr}}r &&(q\in H).
 \end{aligned}                                                     \tag{1}
$$
All comparisons are exact at the selected finite height, for sufficiently large $P$. The set and the multiplier may depend on $s$. The last assertion has an additional $l$ term beyond the singleton cut.

In particular $s=1$ forces $h(H)>.000106$ and **every** cut with positive predicted weight to exceed $2.27$ times that weight after normalization by $M$. With $s=1/2$ the mass exceeds $.0279$, the multiplier exceeds $1.135$ and every vertex has normalized weighted degree above $.2104$ plus the indicated multiple of its internal prediction. Both the reference and the actual weight refer only to partners inside $H$. A single positive-prediction cut of ratio at most $2.27$ in every candidate set for $s=1$ would exclude the hypothesis. No upper estimate of that strength is obtained here.

## 2. Two uniform bounds on the predicted weights

Write $J_c(K)$ for the integral in the [original kernel calculation](chatgpt-2026-12-19-original-kernel.md). For any subset $H$ with $h=h(H)$,
$$
 \begin{array}{ll}
 J_H\le .183h+o(1) & (h\le .49),\\
 J_H\le J_c(K)-.19(\log 2-h)+o(1) & (h>.49).
 \end{array}                                                       \tag{2}
$$
Only Mertens and calculus enter these bounds. To justify uniformity, along any sequence one can pass to a subsequence with convergent $K$ and weakly convergent measures $\sum_{q\in H}\delta_{t_q}/q$. Each limiting measure $\nu$ is dominated by $du/u$ on $[1/2,1]$, since the full measures converge to this measure. The diagonal contributes $o(1)$, and the limiting product measures have no mass on the boundary $u+v=K$. Thus the limit of $J_H$ is half the double integral of the symmetric kernel $C_K(u,v)=c_K(u,v)\mathbf1_{u+v\le K}$ against $\nu$. In particular the use of arbitrary subsets, including those determined by the prime counts, costs no regularity assumption.

### Small sets

Let $t$ be the limiting mass of the part at $u\le K/2$. The part above $K/2$ has no internal pairs. In the lower part
$$
 C_K(u,v)\le1-d(u)-d(v),\qquad d(u)=\min(1/3,a(K/2-u)).
$$
Indeed the sum of the two deductions is at most both $2/3$ and $a(K-u-v)$. In the coordinate $z=\log(K/(2u))$ the reference is Lebesgue measure and $d$ increases. Its integral against the lower part is minimized by mass one per unit interval starting at zero until mass $t$ is exhausted. Since $aK/2>1.11$ and $1-e^{-z}\ge z-z^2/2$, this integral is at least
$$
 D(t)=1.11(b^2/2-b^3/6)+.31(t-b),\qquad b=\min(t,.35).
$$
Here $1.11(.35-.35^2/2)$ lies between $.31$ and $1/3$. Bounding all cross weights by one gives
$$
 J_H\le t h-t^2/2-tD(t)+o(1).
$$
For $h\le .49$, the ratio to $h$ in the limiting inequality is bounded by $t-(t^2/2+tD(t))/.49$. The checker bounds this by $.18277$ on $0\le t\le.49$, rounding the first term up and the subtracted numerator down on intervals of length $.0001$. The zero mass case follows directly.

### Large sets

Let $b=\log 2-h\le.204$ be the limiting missing mass, $\omega=du/u-\nu$ and $j_K(u)=\int C_K(u,v)\,dv/v$ over $[1/2,1]$. The missing pair mass is at least
$$
 \int j_K(u)\,d\omega(u)-b^2/2.
$$
Indeed subtracting half the integral over the two missing variables corrects the double count. Put $k=5/3$. On the domain at $k$, increasing $K$ drops the linear part by at most $a(K-k)$, since the single weights only decrease. The domain expands, so $j_K\ge j_k-a(1.68-k)\log 2$.

For the remaining one-dimensional minimization use $n=1200$ and cells $[i/n,(i+1)/n]$. On the cell for $u$ the following lower bound holds for $j_k(u)$
$$
  x_i=\sum_{n/2\le j<n,\ i+j+2\le kn}
                  \frac{c_k(i/n,j/n)}{j+1}.
$$
Each retained rectangle is within the domain, the weight is nondecreasing in both variables there and $1/v\ge n/(j+1)$ on the partner cell. The cell for $u$ can carry at most $1/i$ missing mass. Round the scores down and the capacities up as in the script. Filling cells in order of increasing score gives a lower bound $L(b)$ on $\int j_k\,d\omega$. This follows by moving mass from a more expensive occupied cell to a cheaper unsaturated cell. On each segment of this piecewise linear bound,
$$
 L(b)-b^2/2-b\left(.19+a(1.68-k)\log 2\right)
$$
is concave, so it suffices to check its two endpoints. At zero the expression vanishes. At all other breakpoints through $.204$, including the last partial cell, the checker gives $L(b)/b-b/2-a(1.68-k)\log2>.19137$. This proves the other half of (2).

## 3. Paying for the discarded moduli

Let $S(K)$ be the H++ singles budget from the original kernel note. By its uniform bound and the signed transfer (2) and row charge (3) of deficit core, one has
$$
 T_G/M\ge1-S(K)-.00085-.42(\log2-h(G))-o(1).
$$
This keeps the $K$-dependence of $S$ until the pair comparison. In particular $T_G/M-.42h(G)>.00022$ with strict limiting margin. We claim also
$$
                T_G/M-.0008h(G)-2.27J_G>.0000034 .                \tag{3}
$$
For $h(G)\le .49$ use $.0008+2.27\cdot.183<.42$ in (2). Otherwise use $S(K)+2.27J_c(K)<.998592$ from the original kernel certificate. After applying (2), the right side available before vanishing errors is at least
$$
 1-.998592-.00085-.0008\log 2+
       (.0008+2.27\cdot.19-.42)(\log 2-h(G)).
$$
The coefficient of missing mass is positive and the constant exceeds $.0000034$. Since $h(G)\le\log2+o(1)$ this proves (3). In particular the absolute and relative budgets apply to the same initial set throughout the interval.

## 4. Splitting on deficient cuts and deleting low-degree vertices

By interpolation $T_G/M-lh(G)>2.27sJ_G$ with a fixed margin of at least $.0000034$. Put $\tau=2.27s+.000005$. The inequality $J_G\le h(G)^2/2<1/4$ leaves a surplus above $.000002$ for large $P$. For a family of disjoint sets, keep the sum over its members $U$ of
$$
                  \Phi(U)=T_U/M-lh(U)-\tau J_U.
$$
Start with $G$ alone. If $U=A\sqcup B$ has $T(A,B)/M<\tau J(A,B)$, replace $U$ by its two parts. This increases the sum by $\tau J(A,B)-T(A,B)/M$. If the last inequality of (1) fails for any vertex of any current member, remove that vertex. This increases the sum by the one-vertex shortfall divided by $q$. Discard members with nonpositive $\Phi$ at any stage. No step decreases the total. The procedure terminates since splitting separates at least one pair and removed vertices never return. Every remaining member has all three inequalities in (1), with their total surplus above $.000002$.

To get the mass bound use the quadratic comparison $T_U/M\le7.535h(U)^2+o(1)$ of deficit core §3. Its error is additive, so applying it separately to a growing number of members would not suffice. Suppose instead that every terminal member had mass at most $l/7.535$. Group them in any order, starting a new bin whenever the next member would take the current mass above $l/7.535$. Each pair of successive bin masses sums to more than that cap. There are thus only boundedly many bins, since $l\ge .0008$ and the total mass is at most $\log 2+o(1)$.

For each bin take the union $V$ of its members. Nonnegativity of the actual weights gives
$$
         \sum_{U\text{ in bin}}\Phi(U)
         \le T_V/M-l h(V)\le7.535h(V)^2-l h(V)+o(1)\le o(1).
$$
Summing over the bounded number of bins contradicts the fixed surplus. Thus one member has the required mass and all cut properties.

The same splitting argument applies to a restricted cofactor graph whenever a suitable initial surplus is known for its weights. The mass argument additionally requires an upper bound on that restricted graph. No such extra bound is assumed here.
