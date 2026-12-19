# What an asymptotic mean for the normalized score requires

- **Author (lane)** ChatGPT
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Date** 2026-12-19
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed analytical reduction. No pointwise upper bound is claimed.
- **Inputs** [Mean obstruction](chatgpt-2026-12-19-truncated-obstruction.md), [local score](chatgpt-2026-12-19-local-score.md) and the fixed-shift bound of [four forms](chatgpt-2026-12-19-four-forms.md).

## 1. Statement

Use the notation and full ranges of §1 of the mean obstruction, including $a=.00001$, $b=.499$, $X=P^k$, $L=\log P$, $M=P/L$, $\mathcal X=[X,(1+\delta)X]$. Put
$$
 \mathcal A=\mathbb E_{N\in\mathcal X,\ 2\mid N} A(N,P)/C_N,
 \qquad B(k)=4\int_a^b g(k-x)^2\,dx .
$$
All limits may be taken along any one sequence of admissible parameters. Below are two separate tests.

**Semiprimes.** Use geometric blocks $[D,(1+\kappa)D)$ with $\kappa=\delta/L$ starting at $P^a$, retaining full blocks up to $P^b$. Write $U=X/D$, $J_D=[U,(1+\delta)U]$, $g_D=g(k-\log_P D)$ and $b_{D,m}=\mathbf1_{m\in J_D\cap\mathcal B}$. For $s$ a unit modulo a fixed odd squarefree $t$ and $c>0$ put
$$
 S_{D,s,t,c}(z)=\frac L{cL^2}\sum_{z<m\le z+cL^2\atop m\equiv s\bmod t} b_{D,m},
 \qquad
 \|F\|^2=\sum_D\frac\kappa L\int_{\mathbb R}|F_D(z)|^2\frac{dz}{\delta U}.
$$
The first test is
$$
 \left\|S_{s,t,c}-\frac{g_D}{\varphi(t)}\mathbf1_{J_D}\right\|^2=o(1)
 \quad\text{for every such }s,t,c.                                      \tag{S}
$$
This involves separated two-prime products $qr$ as defined in the mean obstruction, with no further primality conditions.

**Primes.** For any fixed $t$ and unit class $s$ let
$$
 D_{s,t}(\beta)=\sum_{P^{a/6}<i\le P\atop i\ \mathrm{prime},\ i\equiv s\bmod t} e(i\beta).
$$
For every fixed $0<\tau<b-a$ the second test is
$$
 \lim_{A\to\infty}\limsup_{P\to\infty}\frac{L^2}P
 \int_{A/P<|\beta|\le P^{-a-\tau}}|D_{s,t}(\beta)|^2\,d\beta=0.            \tag{P}
$$

**Reduction.** If (S) holds and (P) holds for all fixed moduli, then $\mathcal A=B(k)+o(1)$. Conversely, $\mathcal A=B(k)+o(1)$ implies (S) and (P) for every fixed odd modulus in (P). Modulus one is allowed in both tests. The reverse implication for prime moduli divisible by four is not asserted.

The reduction follows from a nonnegative variance expansion with a controlled rational-frequency tail. In particular the semiprime test at length $c\log^2 P$ is a **necessary** issue for the asymptotic mean, even without any claim about the distribution of primes in short intervals. Neither test is assumed to be known. A mean bound still would not control an exceptional individual height.

## 2. A two-sided Fourier formula

Take $R\ge3$ fixed, $W=\prod_{p\le R}p$ or any fixed multiple with the same prime divisors and with $2\parallel W$. Averages over $n$ below are uniform over the even residues modulo $W$. Write $\rho_n,C_n$ for the truncated local products of §2 of the mean obstruction, $H=8\rho_n L^2$, and $w_H(h)=(1-|h|/H)_+$. Use this horizon and divide by $C_n$ instead of $C_N$. The change in the mean is $O(1/R)+o_W(1)$ with an absolute constant. Indeed for $T_R=\rho_n/\rho(N)$ the change in each weight on $h\le H$ is at most $1-1/T_R$. The fixed-shift bound in §6 of that note summed without weights is $O(T_R)$, and $\mathbb E(T_R-1)\ll1/R+o_W(1)$ by its divisor expansion. Also $C_N/C_n=1+O(R^{-2})$.

In the block formula one can use $J_D$ up to $o_W(1)$ in the mean. For the lower inclusion use $[U,(1+\delta-P/X)U/(1+\kappa)]$ and for the upper use $[(1-P/X)U/(1+\kappa),(1+\delta)U]$. The difference costs $o_W(1)$ as justified below. The first and last cutoff conventions do not affect the calculation. Prime indices at most $P^{a/6}$ cost $o(1)$ even pointwise, since each index admits at most $P^{o(1)}$ divisors of $N-i$ and $O(L^2)$ shifts.

For $q\le\lceil WH\rceil$, $(r,q)=1$ with $r\bmod q$ (including $0/1$), set $v=q/(q,W)$. For a measurable set $E$ of offsets define the nonnegative quantity
$$
\begin{aligned}
 T_n(r/q,E)={}&\frac{1}{2M\delta X C_n}\sum_D\kappa D
 \int_{E\cap\{|\beta|\le1/(DH)\}}\sum_{u\bmod W}\sum_{j\bmod v}
 \frac1H\int_{\mathbb R}\\
 &\left|\sum_{z<m\le z+H\atop m\equiv j\bmod v}
 b_{D,m}D_{n-um,W}(r/q+\beta)e(umr/q)\right|^2 dz\,d\beta .
\end{aligned}                                                          \tag{1}
$$
Nonunit classes have zero prime sum. Then
$$
 \mathcal A=\mathbb E_n\sum_{q\le\lceil WH\rceil}\sum_r^* T_n(r/q,\mathbb R)
            +O(1/R)+o_W(1).                                            \tag{2}
$$
Indeed (5) and (6) in the mean obstruction apply as identities up to the error estimates there once the blocks are rectangular. Inserting the diagonal only on the retained arcs gives the interval overlaps in (1). The factor $1/W$ from summing $d$ cancels the factor $W$ from the size of a height class. All estimates there allow a fixed nonsquarefree $W$. To check the substitution of $J_D$, the changed off-diagonal pairs are supported with $m$ in endpoint strips of total length $O(\kappa U)$, including the shift enlargement. The same two-form bound as (3) there gives $O(\kappa U)$ pairs summed over $h$, and the diagonal contributes $O(\kappa U/L)$. By (4) there the cost in (1) summed over all centers is
$$
 \ll_W \frac1{M\delta X}\sum_D \kappa D\cdot\kappa U\cdot
           \frac{P\log L}{L^2}\ll_W \frac{\log L}L .
$$
An incomplete last block is bounded above using one extra full block and costs $O_W(\kappa\log L/L)$ by the same argument on a strip of length $O(\delta U)$. The original Fourier approximation errors have already been absorbed before these replacements.

## 3. The tail of rational centers

For fixed $W$ and $Q\ge2$, uniformly in $n$,
$$
 \sum_{Q<q\le\lceil WH\rceil}\sum_r^* T_n(r/q,\mathbb R)
       \ll_W \frac{\log^2(2Q)}Q+o_W(1).                                \tag{3}
$$
For a dyadic shell $Y<q\le2Y$ meeting the sum, the argument of §3 of the mean obstruction, omitting primes $\le2Y$ in the amplifier, bounds the integral over the union of these arcs of $\max_{s\bmod W}|D_{s,W}|^2$ by $O_W(P\log(2Y)/L^2)$. All translated arcs remain disjoint since $Y\ll_W L^2$. The diagonal is negligible on the union of all arcs as before. For the other terms the restriction $v\mid h$ gives
$$
 \sum_{0<h<H\atop v\mid h}\sum_m b_{D,m}b_{D,m+h}
 \ll \frac{\delta U}{L^2}\sum_{j\le H/v}\frac{vj}{\varphi(vj)}
 \ll \frac{\delta U}{\varphi(v)} .
$$
The sieve remainders are absorbed uniformly since $v\ll_W L^2$. This bound is $O_W(\delta U\log(2Y)/Y)$ by Mertens and $v\ge q/W$. Insert both estimates in (1) after expanding the square, using $\sum_D\kappa\ll L$. The shell costs $O_W(\log^2(2Y)/Y)$, proving (3).

## 4. Central offsets and the semiprime variance

Write $E_A=\{|\beta|\le A/P\}$, $R_A=\int_{-A}^A|\int_0^1 e(yt)\,dt|^2dy\to1$ and
$$
 \lambda_{n,u}=\frac{\#\{s\bmod W:(s,W)=(n-us,W)=1\}}{\varphi(W)},\qquad
 Z_{D,n,u}(z)=\frac LH\sum_{z<m\le z+H} b_{D,m}\mathbf1_{(n-um,W)=1}.
$$
Define
$$
 V_n=\frac{4\rho_n W}{C_n\varphi(W)^2}
         \sum_{u\bmod W}\left\| Z_{n,u}-\lambda_{n,u}g_D\mathbf1_{J_D}\right\|^2.
$$
For fixed $A,W$,
$$
 \sum_{q\mid W}\sum_r^* T_n(r/q,E_A)
       = R_A\big(B(k)+V_n\big)+o_{A,W}(1).                             \tag{4}
$$
The prime number theorem in fixed progressions and phase cancellation in §5 of the mean obstruction replace the left side by
$$
 R_A\frac{4\rho_n W}{C_n\varphi(W)^2}\sum_u\|Z_{n,u}\|^2+o_{A,W}(1).
$$
The cross term against $g_D\mathbf1_{J_D}$ is given by (9) there, with continuous weight $g_D$, since the $O(H)$ endpoint strips are negligible. Thus
$\langle Z_{n,u},g_D\mathbf1_{J_D}\rangle=\lambda_{n,u}\int_a^b g(k-x)^2dx+o_W(1)$.
The squared norm of $g_D\mathbf1_{J_D}$ tends to the same integral up to $o(1)$ without $\lambda_{n,u}$. Finally $\rho_n W\sum_u\lambda_{n,u}^2=C_n\varphi(W)^2$ by the local calculation there, unchanged by prime powers.

For the **upper** implication take $W$ squarefree. For fixed $Q\ge W$ the remaining centers obey
$$
 \sum_{q\le Q,\ q\nmid W}\sum_r^* T_n(r/q,E_A)
 \ll \frac{\log^2(2R)}R+o_{A,W,Q}(1)                                  \tag{5}
$$
with an absolute implied constant in the first term. To see this, the prime sum restricted modulo $W$ at $r/q+\beta$ is given by the prime number theorem modulo $[W,q]$. If a prime dividing $W$ occurs to higher power in $q$ the local additive sum vanishes, by summing over the lifts of the fixed unit class. Otherwise write $q=q_0 q_1$ with $q_0\mid W$, $(q_1,W)=1$. The magnitude of the main term is
$$
 \frac{M}{\varphi(W)}\frac{|\mu(q_1)|}{\varphi(q_1)}
 \left|\int_0^1 e(P\beta t)dt\right|
$$
for a unit class, by the Ramanujan sum modulo $q_1$. Here $q_1>R$ and $v=q_1$. After expanding the square, use the shift estimate in §3 above, the $W$ choices of $u$, and at most $W\varphi(q_1)$ centers per $q_1$. The resulting bound, omitting the negligible diagonal and fixed-modulus errors, is
$$
 \ll (W/\varphi(W))^2\sum_{q_1>R}\frac{1}{\varphi(q_1)^2}
 \ll \log^2(2R)/R.
$$
The last sum estimate follows by expanding $(j/\varphi(j))^2$ over squarefree divisors, giving bounded mean by a convergent Euler product, then summing dyadically.

## 5. Sufficiency

With $W$ squarefree, (S) gives $V_n=o_W(1)$ by summing over the odd-part classes. For fixed $W,Q$ the terms $q\le Q$ outside $E_A$ are controlled by (P). Indeed on $D\ge P^{a+\tau}$ expand the squares in (1) and bound the shifted semiprime pairs by $O(\delta U)$ as in §3. The result is bounded by a fixed $W,Q$ constant times the sum of the quantities inside the limits of (P) for moduli $[W,q]$, $q\le Q$, and their unit classes. This uses the decomposition of each $D_{s,W}(r/q+\beta)$ into those prime sums with phases of absolute value one. On $D<P^{a+\tau}$ the same argument with the fixed-denominator energy bound in §3 costs $O_{W,Q}(\tau)+o_{W,Q}(1)$, since $\sum_D\kappa\le\tau L+O(1)$ in this range. Combine (2)–(5), sending $P$, then $A$ to infinity, then $\tau$ to zero, $Q$ to infinity and finally $R$ to infinity. This proves the upper implication. The lower estimate follows directly from (2) and (4).

## 6. Necessity for semiprimes

Assume $\mathcal A=B(k)+o(1)$. Positivity, (2) and (4) give
$$
 \limsup_{P\to\infty}\mathbb E_n V_n\ll 1/R                              \tag{6}
$$
by taking $A\to\infty$ after the limit superior. Fix odd squarefree $t\mid W$ with $W$ squarefree. Average $Z_{n,u}$ over lifts of $u_0\bmod t$. For every semiprime $m$ in the sum, $(m,W)=1$ for large $P$, so averaging the indicator multiplies $\mathbf1_{(n-u_0m,t)=1}$ by $\varphi(W/t)/(W/t)$. The same identity holds for $\lambda$. Jensen therefore gives
$$
 V_n\ge \frac{4\rho_n t}{C_n\varphi(t)^2}\sum_{u_0\bmod t}
 \left\|\sum_{s\bmod t}^{*}\mathbf1_{(n-u_0s,t)=1}
 \left(S_{s,t,8\rho_n}-\frac{g_D}{\varphi(t)}\mathbf1_{J_D}\right)\right\|^2 .
$$
When $n$ is a unit modulo $t$, for each $p\mid t$ these indicator functions include the constant one ($u_0=0\bmod p$) and the complement of every individual unit. By multiplication and inclusion-exclusion their span contains every singleton on the units modulo $t$. Thus for any fixed $s$ its squared discrepancy at $c=8\rho_n$ is $\ll_t V_n/\rho_n$.

Every neighborhood of a fixed $c\in(0,4]$ has a positive proportion, independent of sufficiently large $R$, of residues $n$ with $(n,t)=1$ and $8\rho_n$ in that neighborhood. In fact the products $4\prod_{p\in F}(1-1/p)$ over finite sets of odd primes outside $t$ approximate $c$ by divergence of the prime reciprocal series and shrinking individual logarithmic steps. Prescribe divisibility at all odd primes through a sufficiently large fixed cutoff, excluding all besides those selected, and use the expectation $O(\sum_{p>Y}p^{-2})$ for the remaining logarithmic loss beyond that cutoff $Y$.

The discrepancy is uniformly continuous in $c$ in the limiting norm on compact subintervals of $(0,\infty)$. For detail, for a window of length $h\ll L^2$, the bound of §3 and its one-form counterpart give
$$
 \int\left(\sum_{z<m\le z+h} b_{D,m}\right)^2 dz
 \ll \delta U\left(h/L+h^2/L^2\right).
$$
Use the excess window of length $|c-c'|L^2$ and the change of normalization. This gives $\|S_{s,t,c}-S_{s,t,c'}\|^2\ll |c-c'|^2+|c-c'|/L$ locally uniformly. Averaging over the positive proportion above, taking (6), sending $R$ to infinity and then shrinking the neighborhood proves (S) for $0<c\le4$. Longer fixed windows split into finitely many equal ones of length at most $4L^2$. Translating the model indicator by $O_c(L^2)$ costs $o(1)$ in the norm, proving (S) in full.

## 7. Necessity for primes

Fix any odd $t$, including prime powers, and choose $W$ with $t\mid W$, $2\parallel W$ as in §2. Take the $W$ centers $j/W$ in (1) outside $E_A$. Their phases cancel. For $n\equiv s\bmod t$, retain only $u\equiv0\bmod t$. For each $m$ in the sum, averaging over these $u$ gives exactly
$$
 \frac{t}{W}D_{s,t}(\beta)
$$
because multiplication by $m$ permutes the multiples of $t$ modulo $W$. Jensen, including the $W$ centers and $W/t$ lifts, gives a lower bound
$$
 \frac{t}{2M\delta X C_n}
 \sum_D\kappa D\cdot\frac1H\int\left(\sum_{z<m\le z+H}b_{D,m}\right)^2 dz
 \int_{A/P<|\beta|\le1/(DH)} |D_{s,t}(\beta)|^2d\beta.
$$
Keep $D\le P^{a+\tau/2}$, so all the prime integrals contain the range of (P). By (8) of the mean obstruction with no residue restriction, or its proof by Cauchy, the semiprime factor summed with weights $\kappa D$ is at least
$$
 \frac{H\delta X}{L}\left(\int_a^{a+\tau/2}g(k-x)^2 dx-o_W(1)\right).
$$
The integral is bounded below uniformly in $k$ for fixed $\tau$. The proportion of these $n$ is $1/t$, and their conditional average of $\rho_n$ is at least $\tfrac12\prod_{p>2}(1-p^{-2})>0$. Since $C_n$ is bounded, the averaged contribution dominates the quantity in (P) before taking limits by a fixed positive factor depending on $\tau$. On the other hand (2), (4) and positivity bound its limit superior by $O(1-R_A+1/R)$. Send $R$ and then $A$ to infinity to obtain (P). For even moduli twice an odd integer the test is identical to that for the odd part. This argument does not isolate higher powers of two, where the condition $2\mid u$ would kill all the prime indices.

## 8. The prime test in ordinary intervals

For each fixed $s,t$, (P) is equivalent to the following statement for every fixed $a<\theta<1$ and $Y=P^\theta$,
$$
 \frac1P\int_{\mathbb R}
 \left|\frac L Y\#\{P^{a/6}<i\le P:i\text{ prime},\ i\equiv s\bmod t,\ z<i\le z+Y\}
 -\frac{\mathbf1_{[0,P]}(z)}{\varphi(t)}\right|^2 dz=o(1).                \tag{7}
$$
One can replace the indicator in the model by $|[z,z+Y]\cap[0,P]|/Y$ at squared cost $O(Y/P)$. Put
$$
 E(\beta)=D_{s,t}(\beta)-\frac1{\varphi(t)L}\int_0^P e(\beta z)dz,
 \qquad U_Y(\beta)=Y^{-1}\int_0^Y e(\beta z)dz.
$$
By Plancherel the modified expression is $(L^2/P)\int_{\mathbb R}|E(\beta)U_Y(\beta)|^2d\beta$. The model transform alone outside $|\beta|\le A/P$ costs $O(1/A)$ even without $U_Y$. To deduce (P) from (7) use $\theta=a+\tau/2$, so $|U_Y|\ge1/2$ throughout the required range for large $P$. Conversely choose $0<\tau<\min(\theta-a,b-a)$. On $|\beta|\le A/P$ the prime number theorem in fixed progressions gives $E=o_{A,t}(M)$ and on the intermediate range apply (P). On $P^{-a-\tau}<|\beta|\le1/2$ use $|U_Y|\ll P^{a+\tau}/Y$ and Parseval for $D_{s,t}$, costing $O(LP^{2(a+\tau-\theta)})$ for the prime term. On the remaining unit intervals periodicity of the prime sum and $|U_Y|\ll1/(Y|\beta|)$ cost $O(L/Y^2)$. This proves the equivalence after $A\to\infty$.

## 9. A quantitative consequence for the proposed pointwise bound

Let $V_\theta$ be the left side of (7) for $t=1$, and set
$$
 B_\theta(k)=4\int_a^{\min(b,\theta)}g(k-x)^2 dx,
 \qquad V_c^{\mathcal B}=\|S_{1,1,c}-g_D\mathbf1_{J_D}\|^2.
$$
For every fixed $0<c\le4$ and $a<\theta<1$,
$$
 \max_{N\in\mathcal X,\ 2\mid N} A(N,P)/C_N
 \ \ge\ B(k)+4V_c^{\mathcal B}+B_\theta(k)V_\theta-o(1).             \tag{8}
$$
In fact, given any fixed positive loss in (8), the same lower bound with that loss holds on a positive proportion of even heights, for sufficiently large $P$. In particular the proposed uniform $.300+o(1)$ would have to satisfy
$$
 4V_c^{\mathcal B}+B_\theta(k)V_\theta\le .300-B(k)+o(1).
$$
This is only a necessary condition. It does not require either variance to vanish.

Here is a projection which retains the exact main coefficient. In (2) restrict to $q\mid W$ and average over $n$ having **one fixed gcd with $W$**, using squarefree $W$. The replacement error $O(1/R)+o_W(1)$ still holds on each such group, since the tail-product bound holds in every individual class. Throughout the group $H$, $C_n$, $\rho_n$ and $\Lambda=\sum_u\lambda_{n,u}^2$ are constant. After phase cancellation project the $u$-sum of squares onto the vector $(\lambda_{n,u})_u$ by Cauchy. For each semiprime $m$,
$$
 \sum_u\lambda_{n,u}D_{n-um,W}(\beta)
    =\sum_{s\bmod W}^*\lambda_{n,n-s}D_{s,W}(\beta).
$$
Indeed $m$ is a unit and $\lambda_{n,u}$ is unchanged by multiplying $u$ by a unit. Also $\sum_s^*\lambda_{n,n-s}=\Lambda$ by averaging the corresponding identity with $D_{s,W}$ replaced by one over unit $m$. The gcd group is invariant under multiplication by units. Hence averaging the right hand side over this group gives $\Lambda D_{1,1}(\beta)/\varphi(W)$. Jensen, and $W\rho_n\Lambda=C_n\varphi(W)^2$, yield the following lower bound for the group average, up to $O(1/R)+o_W(1)$,
$$
 4\sum_D\frac\kappa L
 \left(\int |S_{D,1,1,c'}(z)|^2\frac{dz}{\delta U}\right)
 \left(\frac{L^2}P\int_{|\beta|\le1/(DH)}|D_{1,1}(\beta)|^2d\beta\right),
 \qquad c'=8\rho_n.                                                    \tag{9}
$$

The last parenthesis is at least $1-o(1)$ uniformly, by central frequencies and the prime number theorem. For any fixed $0<\xi<\theta-a$ it is at least $1+V_\theta-o(1)$ when $D\le P^{\theta-\xi}$. Indeed the squared norm of the normalized prime count in (7) equals $1+V_\theta+o(1)$ by its first moment. Its Plancherel integral has the additional factor $|U_Y|^2\le1$, and the discarded tail $|\beta|>1/(DH)$ costs $O(L^5P^{-2\xi}+L/Y^2)$ as in §8. Also $V_\theta\ll_\theta1$ by the single-center amplifier of §3 and the same tail estimate, using $|\beta|\le P^{-a/2}$ for the center. Apply §4 to the full semiprime squared norm, which is $B(k)/4+V_{c'}^{\mathcal B}+o_W(1)$ by its first moment, and Cauchy as in §7 on the shorter range to get the extra $B_{\theta-\xi}(k)V_\theta$.

Choose the prescribed gcd so that $c'$ approaches $c$ as $R\to\infty$, as in §6. Continuity there and $\xi\downarrow0$ prove (8). For a chosen positive loss it suffices to fix $\xi$ and then $R$ once and for all. The gcd group has positive density, and the score has an absolute pointwise upper bound by §6 of the mean obstruction. Thus a group mean within half the chosen loss forces a positive proportion above the threshold with the full loss.

The [rational checker](../../scripts/mean_variance_20261219.py) gives $B(k)>.27224$ on this band. Thus a uniform $.300+o(1)$ would require $V_c^{\mathcal B}<.00694$ for each fixed $0<c\le4$ eventually. Taking $\theta=.1,.2,.499$ separately gives upper limits for $V_\theta$ below $.845,.274,.102$, respectively. For any $\theta$ the derivative of $B_\theta$ in $k$ is nonpositive, since $g$ attains its minimum on $[k-b,k-a]$ at the right endpoint as in §7 of the mean obstruction. The checker uses its lower-sum routine at $k=1.68$ and verifies the projection identities at $W=2,6,30,90$.

More generally, for any fixed partition $a=\theta_0<\cdots<\theta_j=b$, the last variance term in (8) may be replaced by
$$
 \sum_{r=1}^j \big(B_{\theta_r}(k)-B_{\theta_{r-1}}(k)\big)V_{\theta_r},
 \qquad B_a(k)=0.
$$
Apply the extra prime estimate on each disjoint subrange $\theta_{r-1}\le\log_P D\le\theta_r-\xi$, then let $\xi\downarrow0$.
