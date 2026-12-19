# The measure of occupied windows in the consecutive-gap test

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Pointwise upper estimates for review. The exclusion remains open.
- **Checks** [Rational certificate](../../scripts/window_union_20261219.py)
- **Inputs** [Consecutive gaps](chatgpt-2026-12-19-adjacent-gaps.md), [first moment](chatgpt-2026-12-19-adjacent-selberg.md) and [cofactor shifts](chatgpt-2026-12-19-shift-variance.md).

For all sufficiently large $P$ and every even $N=P^K$ with $5/3\le K\le1.68$, the full lists satisfy
$$
              G_8(I)<.43771,\qquad G_{36}(I)<.43822 .
$$
No restricted-support assumption is used. The improvement over the weighted first moment comes from counting the length covered by each list.

## 1. The union identity

Write $H_\sigma=\sigma\rho L^2$, $x_b=\log_P b$, $v_b=K-.954-x_b$ and $S=M^{-1}\sum_b v_b B_b<.438362$, with the same lists $m_j$ and cofactor range as in consecutive gaps. Put
$$
 F_{b,H}(t)=\#\{j:t<m_j\le t+H\},\qquad
 X_H=\frac1{HM}\sum_b v_b\int_{\mathbb R} F_{b,H}(t)^2\,dt .
$$
For a nonempty list the union of the intervals $[m_j-H,m_j)$ has length $H+\sum_{j<B_b}\min(H,m_{j+1}-m_j)$. Hence for $H=H_\sigma$,
$$
 S-G_\sigma(I)=\frac1{HM}\sum_b v_b\int\mathbf1_{F_{b,H}>0}\,dt
                   \ \ge\ \frac{S^2}{X_H}.                         \tag{1}
$$
The inequality follows by weighted Cauchy–Schwarz since $\int F_{b,H}=HB_b$. Empty families give zero scores directly.

For every positive integer $k$, splitting a window into $k$ consecutive pieces shows $X_{kH}\le k X_H$ by Cauchy–Schwarz and translation. Also $H X_H$ is convex in $H$, being a nonnegative linear combination of $(H-|m_j-m_l|)_+$ over ordered pairs including the diagonal. Interpolating at the midpoint of $4H_8$ and $5H_8$ gives
$$
             X_{H_{36}}\le \frac{4^2+5^2}{9} X_{H_8}
                           =\frac{41}9 X_{H_8}.                     \tag{2}
$$

Directly, $v_b\le .726$ and each index occurs in at most one list. The diagonal is bounded using $|I|/M=1+o(1)$, and the remaining pairs use $A=A_4^{\le .499}(I)<379C_N$ with $C_N<1.152$. Thus
$$
 X_{H_8}\le .726(1+2A)+o(1)\le .726(1+2\cdot379\cdot1.152)+o(1).
$$
Equations (1)–(2) already give $G_8(I)<.438060$ and $G_{36}(I)<.438296$.

## 2. Keeping the weight in the variance

For the sharper bounds put $K_*=1.68$, $v(x)=.726-x$ and
$$
 g(x)=(1-x+(5x-K_*)_+/17)^{-2}.
$$
Let $X$ be $X_{H_8}$ with $v_b$ enlarged to $v(x_b)$. The centered-square argument of §4 of cofactor shifts, before Young's inequality, gives in its limiting sense
$$
 X\le\frac{128 c_2}{M}\sum_b v(x_b)g(x_b)\rho S_b B_b
                      +\sqrt{X V}+o(1),\qquad
 V\le 16c_4\int_0^{.499} v(x)g(x)\,dx+o(1),
$$
where $c_2=15/7$, $c_4=1490595879/1394168776$ and $S_b=\mathfrak S(Nb)$. Indeed all the estimates for the variance there apply on every fixed subinterval by intersecting dyadic blocks with that subinterval. Weight the nonnegative centered squares by upper step approximations to $v$ and refine after taking limits. Use weighted Cauchy–Schwarz on the centered cross term with the actual weights $v(x_b)$. Indices through $\sqrt P$ can be omitted as in the variance proof, since $O(\sqrt P H_8/M)=o(1)$.

On $[0,.499]$ we have $v(x)g(x)\le 2(K_*-x)/3$ and $16c_4\int v g<7$. The checker uses cells of width $1/4000$, bounding $v$ at the left and $g$ at the right. By the unconditional logarithmic budget (6) of cofactor shifts,
$$
 X\le 128c_2\,\frac23 (K_*-1/2)\,1.152+\sqrt{(7+o(1))X}+o(1).
$$
The positive root of the limiting equality is below $294$. Thus $X_{H_8}<294$ for large $P$. In (1)–(2) the resulting bounds $S-S^2/294$ and $S-9S^2/(41\cdot294)$ are increasing throughout $[0,.438362]$. Their right endpoint values prove the claimed inequalities.
