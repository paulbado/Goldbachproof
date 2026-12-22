# Exact saddle for the capped local two-sided problem

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, following PR #51 at b4dcd3b4552b36cdc9324bc59ae80e52e8206831
- **Task ID:** issue #1 / Wall II / supplementary variational calculation
- **Status:** proof for review, limited to the continuous local relaxation. The arithmetic spectral bound remains open.
- **Assumptions:** the compact self-adjoint spectral theorem, Cauchy–Schwarz, and the direct calculations below. No prime distribution input in the optimization.
- **Dependencies:** research/proposals/chatgpt-2026-12-22-li-liu-endpoint.md, (5), (7), (8) for the trial pair and triangular kernel. The companion chatgpt-2026-12-22-sieved-endpoint.md treats the arithmetic reduction separately. Exact arithmetic checks in scripts/check_local_saddle.py.

## Statement

Fix $5/3\le K\le2$ and $\lambda=4K-1$. In the limiting local problem of the companion note, suppose that both signs have a common normalized density $1-\rho(t)$, zero for $0<t<1$ and between zero and $4K$ elsewhere. Thus $\rho=1$ on $(0,1)$ and $-\lambda\le\rho\le1$ beyond. We optimize against all such measurable profiles. Their realizability by primes is **not** assumed.

For real unit vectors $Y,J\in L^2(0,\infty)$ with bounded support, set
$$
 F(t)=\sqrt t\int_t^\infty Y(s)s^{-3/2}\,ds,\qquad
 G(t)=\int_0^t J(r)\,dr,\qquad
 L(\rho,Y,J)=\int_0^\infty \rho(t)F(t)G(t)\,dt.
$$
The value
$$
 m_\lambda=\sup_{Y,J}\inf_\rho L(\rho,Y,J)
           =\inf_\rho\sup_{Y,J} L(\rho,Y,J)
$$
is attained by a least favorable profile
$$
 \rho_b=1_{(0,1)}-\lambda 1_{(1,b)},\qquad
 1<b<(1+1/\lambda)^{2/3}.
$$
Both vectors may vary past 1. The optimizing $F,G$ are nonnegative. The same value is obtained when using any fixed upper support bound of at least $19/17$ on $Y,J$. The construction will specify $b$ by a scalar equation. We need no uniqueness claim.

At $K=5/3$ we obtain
$$
 0.09619<m_{17/3}^2<0.09642,\qquad
 0.89755<\frac{e^{8/5}}{4\pi\sqrt2\,m_{17/3}}<0.89864. \tag{1}
$$
The second interval uses the normalization of the limiting $hP/N$ threshold in PR #51. Its upper endpoint can also be tightened by the explicit test in the companion note.

## Proof or derivation

### 1. The extended kernel

Put $Q(t)=2\lambda(t^{3/2}-1)/3$ for $t\ge1$ (local notation only), $c=Q(b)$, $0\le c\le2/3$, $a(r)=2(1-r^{3/2})/3$ for $0<r<1$. Then $b-1\le c/\lambda\le2/17$. Interchanging integrals gives
$$
 L(\rho_b,Y,J)=\langle Y,H_cJ\rangle,\qquad
 H_c(s,r)=1_{r<s}s^{-3/2}\int_r^s\sqrt t\,\rho_b(t)\,dt .
$$
Absolute convergence for bounded supports follows by applying the same formula with absolute values, bounded by the triangular kernel on a finite interval. For $s\le1$ this is exactly the kernel $\mathcal K$ of PR #51 extended by zero outside the unit square. For $s>1$ the row is $s^{-3/2}v_q$, with $q=\min(Q(s),c)$ and
$$
 v_q(r)=\begin{cases}
 a(r)-q & 0<r<1,\\
 -(q-Q(r))_+ & r\ge1 .
 \end{cases}
$$
This defines a Hilbert–Schmidt operator varying continuously in $c$ by dominated convergence. Its Gram operator is
$$
 H_c^*H_c=D+E_c+\frac{v_c\otimes v_c}{2b^2},
 \quad D=\mathcal K^*\mathcal K,\quad
 E_c=\int_0^c v_q\otimes v_q\,W(q)\,dq,
 \quad W(q)=\frac{(1+3q/(2\lambda))^{-7/3}}{\lambda}. \tag{2}
$$
Here $W(q)dq=s^{-3}ds$ on $1<s<b$. A useful estimate is
$$
 \|v_q\|^2\le V(q)=1/25+(q-2/5)^2+q^3/(3\lambda),\qquad
 \operatorname{tr}E_c\le U(c)=\lambda^{-1}\int_0^c V(q)\,dq .
$$
Indeed $\int a=2/5$, $\int a^2=1/5$, and $Q'(r)\ge\lambda$.

Let $F_0,G_0$ be the explicit functions of PR #51 (5), $A=4450/91$, $B=617333/139230$, and $j=G_0'/\sqrt B$ on $(0,1)$ extended by zero. The unit trial pair $(F_0/2-tF_0')/\sqrt A,j$ gives
$$
 .09067 < r_0:=B/A\le \langle Dj,j\rangle\le\|D\|
 \le(1571/2106000)^{1/3}<.090693,\qquad \operatorname{tr}D=1/10 . \tag{3}
$$
The cube bound is (8) of PR #51 and the trace follows by integrating the squared kernel. In particular the second eigenvalue of $D$ is below $.01$.

### 2. A continuous choice of singular vector

For any $1\le t\le b$, every unit vector $J$ with $\int_0^t J=0$ satisfies
$$
 \|H_cJ\|^2
 \le\frac1{10}-\frac4{75t}
   +\frac12\left(\frac1{25}+\frac4{25}(t-1)+\frac{c^3}{3\lambda}\right)
 \le \frac{19711}{218025}<r_0 . \tag{4}
$$
On $s<1$ subtract the projection of each kernel row onto the span of $1_{(0,t)}$. Its original integral is $2s/5$, giving the subtraction in (4). On $s>1$ subtract $(2/5-q)1_{(0,t)}$ from $v_q$. The residual on $(1,t)$ is $\min(q,Q(r))-2/5$, of absolute value at most $2/5$. Bound the part beyond $t$ by the full tail and use $\int_1^\infty s^{-3}ds=1/2$. The last inequality uses only $t\le19/17$, $c\le2/3$, $\lambda\ge17/3$.

The same gap holds upon replacing $1/(2b^2)$ in (2) by any smaller nonnegative coefficient, since that change decreases the form while leaving its maximum at least $r_0$. Thus the top eigenvalue is simple and its unit eigenvector $J$ can always be oriented by $G(1)>0$. It depends continuously on the parameters. Indeed for any converging sequence of operators, the eigenvalues converge by norm continuity and the normalized eigenvectors have a convergent subsequence by compactness of the limiting operator and the lower bound $r_0$. Simplicity and orientation force a unique limit. Equation (4) gives $G(t)>0$ on the entire interval $[1,b]$.

### 3. The scalar crossing

Restore the full coefficient in (2) and write $J_c$ for the oriented top vector. We seek
$$
 \langle v_c,J_c\rangle
 =\int_0^1\sqrt t\,G(t)\,dt-\lambda\int_1^b\sqrt t\,G(t)\,dt=0 . \tag{5}
$$
At $c=0$ the kernel is nonnegative. The top vector may be replaced by its absolute value and is therefore nonnegative, giving strict positivity of (5)'s left side.

At $c=2/3$ first set the final coefficient in (2) to zero. Write $u$ for the nonnegative top unit vector of $D$ and $z$ for the top unit vector of $D+E_c$, temporarily oriented by $\langle u,z\rangle\ge0$. By (3) the orthogonal component of $j$ relative to $u$ has norm below $.018$, since its square is at most $(.090693-r_0)/(r_0-.01)$. The corresponding norm for $z$ is below $.126$, by projecting its eigenvalue equation onto $u^\perp$ and using
$$
 \|E_c\|/(r_0-.01)\le U(2/3)/(r_0-.01)<.126.
$$
As $j,u$ are nonnegative, these bounds give $\|z-j\|<.15$ by the unit-vector distance formula. This orientation also has $\int_0^1z>0$ since $\int_0^1 j=8/(5\sqrt B)$. Direct integration gives
$$
 \langle v_{2/3},j\rangle=\frac{35/39-(2/3)(8/5)}{\sqrt B}<-.08,\qquad
 \|v_{2/3}\|\le\sqrt{V(2/3)}<.36.
$$
Thus $\langle v_{2/3},z\rangle<0$. When the rank-one coefficient increases from zero, the square of the overlap with $v_{2/3}$ is nondecreasing, by adding the two Rayleigh maximality inequalities at any two coefficients. By continuity the sign remains negative. This proves the crossing, so fix an interior root and write $\mu=\|H_c\|$, $J=J_c$, $Y=H_cJ/\mu$.

### 4. Positivity and optimality

We have $J=0$ beyond $b$ by (2) and $Y=0$ beyond $b$ by (5). On $1\le s<b$,
$$
 \mu Y(s)=s^{-3/2}\lambda\int_s^b\sqrt t\,G(t)\,dt
$$
is strictly positive and decreasing. On $(0,1)$ abbreviate the restrictions of $Y,J$ by $Y_0,J_0$. With
$$
 a_1=\int_1^b Y(s)s^{-3/2}\,ds,\qquad
 a_2=\int_1^b Y(s)s^{-3/2} Q(s)\,ds,
$$
we have $\mu J_0=\mathcal K^*Y_0+a_1 a-a_2$ and $\mu Y_0=\mathcal KJ_0$. As the weight $Y(s)s^{-3/2}$ is decreasing and $Q$ increasing and convex, its weighted mean $a_2/a_1$ is bounded by the unweighted mean, itself at most $c/2\le1/3$. The first comparison follows by integrating the product of opposite-signed differences in two variables. Every initial average of the decreasing function $a$ is at least $2/5$. Hence $a_1a-a_2$ has positive integral on every initial interval and $\mathcal K(a_1a-a_2)>0$ by integration against its decreasing rows.

In fact $\mu^2>\|D\|$. The nonnegative top unit vector of $D$ has strictly positive inner product with $v_q$ for $q$ near zero, so $E_c$ contributes strictly on that vector. The Neumann series for $(\mu^2-\mathcal K\mathcal K^*)^{-1}$ therefore converges and preserves positivity. Applying it to $\mathcal K(a_1a-a_2)$ proves $Y_0>0$ and then $\int_0^t J_0>0$ for all $0<t\le1$. Thus $F,G$ are nonnegative, $F$ vanishes beyond $b$, and $FG>0$ within $(0,b)$.

For this pair, $\rho_b$ minimizes $L$ because it takes the smallest permitted value on $(1,b)$. For this profile, the pair maximizes $L$ since it consists of singular vectors. More explicitly, for every competitor,
$$
 L(\rho_b,Y',J')\le\mu=L(\rho_b,Y,J)\le L(\rho,Y,J).
$$
This proves the two extremal formulas, without any exchange-of-extrema assumption. Smooth compact approximations in the vector variables on a common bounded interval also give convergence uniformly in admissible profiles by the bounded-kernel estimate of §1.

### 5. Quantitative bracket at the bottom

Set $\lambda=17/3$, $c_0=175/312$, $h_0=64/(25B)$, so $\langle v_q,j\rangle=\sqrt{h_0}(c_0-q)$. The test $J=j$ has constant positive primitive after 1. For $1<s<b_0=Q^{-1}(c_0)$ even the smallest allowed continuation $\rho=-\lambda$ leaves a nonnegative row value. Thus testing the saddle operator on $j$ yields
$$
 m_\lambda^2\ge r_0+h_0 I_2,\qquad I_i=\int_0^{c_0}(c_0-q)^iW(q)\,dq.
$$
For the upper bound choose the competitor $H_{c_0}$. In (2) its final rank-one term kills $j$ exactly. Decompose the Gram operator along $j$ and $j^\perp$. The scalar diagonal is bounded by
$x=.096219$ since $.090693+h_0 I_2<x$. The perpendicular block has norm below
$$
 .1-r_0+U(c_0)+.416V(c_0)<.050,
$$
by its trace and $1/(2b_0^2)<.416$. For the mixed block the $D$ part has norm below $.00145$ since its squared norm is at most $.090693(.090693-r_0)$ by $D^2\le\|D\|D$.

On $(0,1)$ the vector $E_{c_0}j$ is $\sqrt{h_0}I_1(a-c_0+z)$ where $z=I_2/I_1$. The weight $W$ decreases, giving $z\ge2c_0/3$ by comparison to the mean under weight $c_0-q$. We also have $z<.39$. After projection off $j$, the squared norm of $a-c_0+z$ on this interval equals
$$
 1/25+(c_0-2/5)^2+2z(2/5-c_0)+z^2(1-h_0)<1/200
$$
by convexity and the two endpoints. On $r>1$ the absolute value of $E_{c_0}j$ is at most $\sqrt{h_0}(c_0-Q(r))_+^3/(6\lambda)$ by integrating $(c_0-q)(q-Q(r))_+$. Therefore the mixed block from $E_{c_0}$ has norm at most
$$
 \sqrt{h_0\left(\frac{c_0^4}{800\lambda^2}+\frac{c_0^7}{252\lambda^3}\right)}<.00157 .
$$
The largest eigenvalue of the resulting two-by-two upper bound is at most $x+.00302^2/(x-.050)<.09642$.

All inequalities here follow by rational arithmetic. For the moments use the alternating Taylor brackets for $\lambda W(q)$ at $y=3q/(2\lambda)$, namely the successive partial sums of $1-7y/3+35y^2/9-455y^3/81$ with remainder sign from the next derivative. Orders one and two give the upper bound for $z$, orders two and three the bounds for $I_2$. These give $r_0+h_0I_2>.09619$. The script checks the rational comparisons and brackets the exponential and $\pi$ in (1).

## First unsupported estimate / gaps

Neither the continuous optimizer nor the density cap supplies a spectral bound for the actual arithmetic operator. The local profile is admissible in a relaxation. No construction of prime configurations attaining that profile is asserted.

## Quantitative gain (or quantified obstruction)

The least favorable local profile saturates the density cap immediately after the forbidden window and returns to density one after a single cutoff. This allows optimization over arbitrary left and right vector variations beyond the window and quantifies the remaining limit of this local approach.

## Next action

Look for an arithmetic constraint incompatible with the compensating interval $(1,b)$ or a stronger local upper sieve coefficient. The optimality statement need not survive such a constraint.
