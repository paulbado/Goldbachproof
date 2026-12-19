# Joint partitions passing the nested rough sieve tests on both sides

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 4f4cecac1c777b1546984be3714b102cb1546784 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** A limitation of the stated size constraints. No example at an integer height is claimed.
- **Checks** [Outward enclosures](../../scripts/affine_pool_20261219.py)

## 1. Statement

Fix $5/3\le K\le1.68$. Use the index labels, measures and ordinary predictions of [conditional marginals](chatgpt-2026-12-19-conditional-marginals.md) §1. A label is an unordered partition of one into finitely many positive sizes. The prime label has mass one. For every $x\ge1$, the labels with $j$ parts, each at least $1/x$, have mass $R_j(x)$, with $R_j$ as in [composite pair cuts](chatgpt-2026-12-19-composite-pair-cuts.md) §2. Write $R(x)=\sum_j R_j(x)$. We specify a joint probability law of all the complement sizes at each label.

In this model all prime rows have every complement size below one. Every label has ordinary factorial intensities through selected total $K-1$. The combined intensities of **every nested rough pool**, including its prime label, obey the upper and lower sieve inequalities in §3 below. Nevertheless, for the six-factor test in composite pair cuts we have
$$
                         B_V<.94 R_V,
$$
and the model also satisfies the required deficits on all cuts of one set. Here $B_V$ and $R_V$ are the model analogues of (1) there, with the same kernel and the same rounded reference.

The construction is sensitive to which index tests are imposed. It does not preserve the divisor-conditioned identities of conditional marginals, or the marked tests relying on them. This failure is explicit in §6.

## 2. The two laws and the exceptional pool

Write $b=K-1$, $d=2-K$, $I=(b,1)$. On partitions of $K$ let $P_0$ be the ordinary law in [planted part](chatgpt-2026-12-19-planted-part.md) §2. Reweight by
$$
                         L=\frac1d\sum_{u\in I}u.
$$
This uses the endpoint $b=K-1$. The argument there applies unchanged since the parts are strictly above $b$ when counted. We have $\mathbb E_0 L=1$, $0\le L\le K/d\le5.25$, and the prime law $P_*=LP_0$ has a part in $I$ almost surely. All remaining parts together have size less than one. Its ordered factorial intensity, relative to products of $du/u$ on tuples $(u_i)$ of total $s<K$, is
$$
        f_*=\frac{(\min(1,K-s)-b)_++\sum_{u_i\in I}u_i}{d}.          \tag{1}
$$
It equals one for $s\le b$, and all laws have zero intensity above total $K$. We ignore null boundaries. The single intensity is one below $b$, $1/d$ on $I$ and zero above one.

Put $x_0=47/5$ and $A(x)=\sum_{j=2}^5 R_j(x)$. The checker gives
$$
                4.27<C_0=A(x_0)<4.28 .
$$
At every composite label with two through five parts, all exceeding $1/x_0$, give the complement the law
$$
              P_c=\frac{1+C_0-L}{C_0}P_0 .
$$
It is nonnegative since $1+C_0>5.25$, and has total mass one. Assign $P_0$ to every other composite label. In particular, at any cutoff $x\ge x_0$, the sum of the laws on all rough labels is exactly $R(x)P_0$. This identity still holds with the corresponding adjusted mass on restricting multiplicity to at most any $k\ge5$.

## 3. All roughness cutoffs and all factorial statistics

At selected total $s<K$ the combined factorial intensity at cutoff $x\ge1$ is
$$
       M_x=R(x)+\delta(x)(f_*-1),\qquad
       \delta(x)=1-\frac{A(\min(x,x_0))}{C_0}.
$$
Use $C(v)=2\sum_{j\ {\rm odd}} R_j(v)$, $E(v)=2\sum_{j\ {\rm even}} R_j(v)$, extended by $2,0$ respectively for $v<1$. Then
$$
               E(\lambda x)/\lambda\le M_x\le C(\lambda x)/\lambda  \tag{2}
$$
for every positive level $\lambda$ up to the limits in the table.

| Selected tuple | Level through which (2) holds |
|---|---:|
| $s\le K-1$ | 1 |
| $s>K-1$, at most one selected part in $I$ | .41 |
| Two selected parts in $I$ | .25 |

In particular these comparisons cover the upper single profiles from [combined levels](chatgpt-2026-12-19-combined-levels.md) §2 for $1/2<t<1$ and the pair levels of composite pair cuts. Indeed for $t\ge b$ the level of combined levels is bounded by its value at $K=5/3,t=2/3$, below $.41$. The checker also allows replacing the minimum in $g_-$ by its first entry for this upper comparison. The table concerns the numerical inequalities in (2). It does not assert distribution estimates at those levels for arbitrary index coefficients.

To check (2), use the monotonicities of $C(v)/v,E(v)/v$ from [composite marginals](chatgpt-2026-12-19-composite-marginals.md) §3. They also imply the ordinary bounds on $R(x)$, so only $1\le x\le x_0$ requires checking. With at most one selected part in $I$ we have $0\le f_*\le1/d\le3.125$, because a selected part $u\in I$ leaves at most $1-u$ for the first term in the numerator of (1). With two such parts we have $1<f_*\le5.25$.

The checker encloses the recurrence for $R_j$ by directed trapezoids at mesh $1/7200$ as in §4 of [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md). On $x$ cells $[l,r]$ of length $1/1200$ it verifies
$$
 \begin{aligned}
 C(.41l)/.41-R(r)-2.125\delta(l)&>.06,\\
 R(l)-\delta(l)-E(.41r)/.41&>.15 &&(.41r>2),\\
 8-R(r)-4.25\delta(l)&>2.6 .
 \end{aligned}
$$
For $.41r\le2$ the lower bound follows by nonnegativity. In the last line $C(.25x)/.25=8$ on the active range, and for two selected parts in $I$ the lower bound follows from $M_x\ge R(x)$. Monotonicity of $R,A,C,E$ then gives all the assertions.

For example, let $B$ be the prime mean of any nonnegative statistic normalized to ordinary mean one. Then $0\le B\le5.25$. At $x=13.5$ the mean over all rough composites is $1-(B-1)/(R(13.5)-1)>.35$. Hence the two deviations for any two such statistics are proportional across these pools. In the specific determinant of §7 of composite pair cuts the first prime mean is at most $3.125$, below the trigger $5.16$.

## 4. The original kernel and the rounded composite references

Use $a=2671/2000$ and the original weights $w_K,c_K$. Write $J=J_c(K)$, and $T$ for the model mean of the weighted pair sum on prime rows. The small-part sum $X$ on parts at most $1/2$ has mean $1/2$ by (1). The prime law has at most two parts above $1/2$ since one of them belongs to $I$ and the residual total is below one. The original covering inequality therefore gives
$$
 T\ge1-a/2-\int_{1/2}^1 w_K(u) f_*(u)\,\frac{du}{u}
       \ge .33225-3.125\cdot .083\cdot .11/.917>.30 .
$$
Here $w_K$ vanishes up to $.917$ and never exceeds $.11$. An upper box sum gives $J<.14$ by dropping the single deductions, using the linear term at $K=5/3$, and retaining every box meeting $u+v\le1.68$.

For the six-factor test the lower and upper cutoffs $53,28$ capture **all** exceptional labels. Thus
$$
    B_V=R_{\rm exact}+J-T,\qquad
    0\le R_{\rm exact}-R_V\le.002J .
$$
Indeed the exact composite reference uses $\sum_{j=2}^6R_j(x)$ on each region. The rounded coefficients $26.968,14.472$ are within $.002$ of these masses. The lower triangle has both coordinates below $K-1$, hence weight at most $.573$ and reciprocal length below $.36$ per coordinate. It follows that
$$
 R_V\le14.472J+12.496\cdot .573\cdot.36^2/2<2.50,\qquad
 R_V-B_V\ge T-1.002J>.159>.06 R_V .
$$
The same argument gives $R_V^{(5)}-B_V^{(5)}>.159$ at cutoffs $40,25$ for the five-factor test. Its coefficients $18.926,12.329$ round down by less than $.002$. Every displayed reference here uses the corresponding multiplicity restriction, without estimating actual congruences.

## 5. Simultaneous cuts and signed scores

The signed tests $Y_z,Z_z$ of planted part §3 have the same formulas (2) there when the composite pool contains every exceptional label, with its own full composite mass in place of $C$. This includes the cutoff $41$ with at most ten factors and the moving cutoffs from [full-band cuts](chatgpt-2026-12-19-full-band-cuts.md). Indeed the ordinary mixture holds at every tuple and $u+z+1/2<K$ for $1/2<u<1$ and prescribed small parts with total $z\le.001$. Put $m=.33225$. On $I$ we have $f_*(u,\mathbf z)\ge (1-z)/d$, and appending one small part cannot increase the intensity. Thus $Y_z(u)\ge(m-az)(1-z)/d>.53$. For $1/2<u\le b$ we have $Y_0(u)=1-a(K/2-u)$ by integrating the linear decline from $t=b-u$ to $1-u$. Hence $Y_z(u)\ge Y_0(u)-z/d-az>.53$. We get $Z_z(u)\ge Y_z(u)-m>.19$ throughout. At $z\le10^{-11}$ both scores change from their values at zero by less than $10^{-5}$ for those pools, by the same Lipschitz estimate as in planted part with $1/d\le3.125$ and full mass at most $75$.

Take $H=(.68,.90)$ with reciprocal measure $h$. For $x,y\in H$ there is no single charge, $c_K(x,y)>.55$ on feasible pairs, and the prime kernel with additional prescribed parts of total $z\le.001$ is
$$
      \mathbf1_{x+y+z<K}\,c_K(x,y)\,(x+y)/d .
$$
The multiplier on retained pairs is above four. For every partition $H=A\sqcup B$, write $h_*=\min(h(A),h(B))$. Every pair having one endpoint in $(.68,.76)$ is feasible, so $J(A,B)\ge.55\cdot.10 h_*/2=.0275h_*$. Here the interval has reciprocal measure exceeding $.10$ and double counting loses at most two. The loss of feasible prediction at the boundary is at most $.001h_*/.68$. Thus the prime cross mass is at least $3.78J(A,B)$ uniformly in $z$.

The checker gives prime degree above $.51$ on $H$ and internal weight divided by $h(H)$ above $.435$. It uses lower boxes of width $1/200$, the largest $K$ for the linear weight, the largest $d$ for the denominator, and requires the upper corner sum plus $.001$ to be at most $5/3$. In particular $T_H>.42h(H)+.00022$. At $z=0$, the same identity as in §4 gives $D(A,B)\ge(3.78-1.002)J(A,B)$. This exceeds $.25J(A,B)+.02h(A)h(B)$ for positive sides since $h(H)<.282$. The internal and degree comparisons of (3) in composite pair cuts follow by the same identity using $J_H\le h(H)^2/2$ and degree prediction at most $h(H)$.

## 6. A missing arithmetic condition

For an index subpart in $(.12,.13)$ consider the statistic counting selected subparts in this interval, and take a complement size $t\in(.75,.76)$. The prime index label contributes zero to that statistic. All exceptional composite labels have a negative complement intensity deviation at $t$, and every other composite label has zero deviation. A positive mass of exceptional semiprime labels has a subpart in this interval. Consequently the signed integral in (1) of conditional marginals for this test is strictly negative, violating the required zero. The same sign obstruction holds for nonnegative marks vanishing at the prime label and positive on exceptional composites at this complement size. Section 3 of [a capped law and a marked test](chatgpt-2026-12-19-capped-law.md) proves a quantitative obstruction for this very extension using one fixed mark and elementary congruences. This model therefore isolates the need for additional information such as divisor conditioning. It does not show that the estimate at actual integer heights is false.
