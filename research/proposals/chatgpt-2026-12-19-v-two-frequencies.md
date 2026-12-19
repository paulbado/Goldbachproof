# Two oscillating frequencies in the estimate for V

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Parent** 75780c267667ed7a195c349e8e5c0890d1cf0f66 on the review branch
- **Task** Issue #1, Williamson, Wall II
- **Status** Analytic proposal for independent audit. The upper bound on the full tail of V is open.
- **Checks** [Rational calculations and finite identities](../../scripts/v_two_frequencies_20261219.py)

## 1. What the estimate gives

Use §1 of [the preceding calculation](chatgpt-2026-12-19-v-bilinear.md). In particular $P^{5/3}\le N=P^K\le P^2$ is even, $M=P/\log P$, $t_q=\log_P q$, $\tau=10^{-5}$. For a prime interval $\mathcal J\subseteq(P^{2/3},P^{1-\tau}]$ put
$$
 E_{\mathcal J}(i)=\sum_{q\in\mathcal J}t_q
    (\mathbf1_{q\mid N-i}-1/q),\qquad
 C_0(i)=\sum_{d\mid i,\ d\le P^\beta}\mu(d),\qquad
 V_{\mathcal J}=-\frac1M\sum_{i\le P,\ P^+(i)\le P^{1-\beta}}
                   C_0(i)E_{\mathcal J}(i).
$$
The same definition applies down to $\sqrt P$. Take $\beta=\max((11-4K)/18,(46-16K)/82)$ or use the alternative $\beta=.166$. Write $V_{>b}$ for the tail starting just above $P^b$ and $\Delta=K-5/3$.

The following estimates concern a single height. In the first, $V_{(2/3,.7]}$ means $V_{>2/3}-V_{>.7}$. The weight $W_1$ is $1/M$ times the sum of $\log_P P^+(N-\ell)$ over primes $\ell\le P$ for which $P^+(N-\ell)>P$. With the inputs specified in §7, for all sufficiently large $P$,
$$
 \begin{aligned}
 V_{(2/3,.7]}&<.13434+.08\Delta,\\
 V_{>2/3}+W_1&>.14963+.922\Delta,\\
 V_{>.7}+W_1&>.01530+.861\Delta .
 \end{aligned}                                                    \tag{1}
$$
There are also more than $.0004M$ primes $\ell\le P$ with $P^+(N-\ell)>P^{.7582+.112\Delta}$.

Section 9 gives a further comparison on the entire tail. A failure with $A_1=0$ would force a deficit above $.1235+.65\Delta$ on composite indices with two through six factors, all above $P^{.05}$.

The second application is to **all** prime intervals $\mathcal J\subseteq(P^{2/3},P^{1-\tau}]$. For some $c>0$,
$$
 \sum_{2\le e\le P^B}
 \left|\sum_{\substack{i\le P,\ e\mid i\\P^+(i)\le P^{1-\beta}}}
          C_0(i) E_{\mathcal J}(i)\right|\ll P^{1-c}.                \tag{2}
$$
And, with $P^-(1)=\infty$,
$$
 \frac1M\left|\sum_{\substack{i\le P,\ P^+(i)\le P^{1-\beta}\\
                        P^-(i)\le P^{z_0}}}C_0(i) E_{\mathcal J}(i)\right|
        <5.1\cdot 10^{-11}.                                        \tag{3}
$$

For both choices of $\beta$ on $5/3\le K\le 2$ take $B=.00017$ and $z_0=.000008$.

The absolute value in (3) is outside the signed sum. The bound on the part with $P^-(i)>P^{z_0}$ that would close the argument is missing. In particular (1) includes **lower** bounds that any proposed upper bound on the tails has to beat when $W_1=0$.

## 2. A pair of distribution levels

Take $Q=P^t$ and
$$
 \frac12<t<1,\qquad a=\min(t,K-t),\qquad
 \frac{5K}{13}\le a\le\frac{25K}{52}.
$$
Put
$$
 s=1-t,\quad \delta=\frac{20K-39a}{390},\quad x=3\delta,\qquad
 d=\frac{6-K-3t}{6}+\delta,\quad r=d-s,\quad d_A=d-s/2.
$$
For each positive integer $l$ put
$$
 R_l=\sum_{Q<q\le 2Q,\ q\ {\rm prime}}\lambda_q
      \left(\#\{1\le i\le P:l\mid i,\ q\mid N-i\}-\frac P{lq}\right).
$$
The coefficient sequences below are arbitrary divisor-bounded sequences, including $\lambda_q$. Use compact subsets with $t<1$. For any sufficiently small fixed $0<\eta<s$ there is a $c>0$ such that
$$
 \begin{aligned}
 \left|\sum_{\substack{h_0\le P^r,\ b\le P^{s-\eta}\\
                   P^+(b)\le P^{d/3}}}
  \alpha_{h_0}\gamma_b\mu^2(h_0 b) R_{h_0 b}\right| &\ll P^{1-c},\\
 \sum_{l\le P^{d_A-\eta}}|\alpha_l R_l|&\ll P^{1-c}.                 \tag{4}
 \end{aligned}
$$
One may instead use only odd $i,l$ and main term $P/(2lq)$. The absolute version uses arbitrary divisors, possibly with repeated factors. It follows by inserting phases in $\alpha_l$ and setting $h_0=l,b=1$ without the squarefree mask.

For the signed level the improvement over the second derivative gain $(K-2a)/18$ is $(a-5K/13)/90$. Also $\delta\ge(8K-15a)/246$ in this region. The step used here is to retain the two frequencies together through both applications of Cauchy, then transform the longer sum once more.


There is one additional range in the absolute estimate. If $1.85\le K\le 2$ and $.999\le t<1$, retain the same formulas for $x,d,r,d_A$ but replace $\delta$ by
$$
                   \delta=(5K-9a)/174.                            \tag{5}
$$
Here the last step will be a third difference and two-dimensional Poisson summation. This is only used in the upper corner for (2) and (3). The two choices are independent on their overlap.

## 3. Two frequencies after completion

We spell out the normalization, following [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3 and [dispersion](chatgpt-2026-12-19-dispersion.md) §1. Introduce
$$
 D_*=2r,\quad J_*=K-2t+2r,\qquad
 l_*=\max(D_*,J_*),\quad b_*=\min(D_*,J_*),\quad
 w=a+6x-l_* .
$$
In both regimes
$$
 K-1-2r>.18,\qquad t>d>s,\quad 0<x\le r,\qquad
 2r+(J_*-t)/2=x .                                                \tag{6}
$$
All affine checks here and below can be made at the vertices separately on the two sides of $t=K/2$. The script includes $t=1$ for the limiting algebra only.

Smooth the interval $[1,P]$ from inside with boundary widths $P^{1-\xi}$ where $\xi>0$ is sufficiently small in terms of $\eta$. The boundary cost is $O(P^{1-\xi+o(1)})$ by the divisor bound on the positive indices and the bounded number of prime divisors of $N-i$ above $\sqrt P$. The change in the main term satisfies the same estimate. Use dyads $h_0\asymp R,b\asymp S$. With $e(v)=\exp(2\pi\mathrm i v)$, $n=N$, the nonzero frequencies for each modulus are
$$
 \frac P{h_0 b q}\sum_{h\ne0}\widehat W\left(\frac{hP}{h_0 b q}\right)
               e(hn\overline{h_0 b}/q).
$$
Here $W$ is the cutoff in $i/P$ and the Fourier transform uses the minus sign. For odd indices and odd $h_0 b$, use $n=N/2$, divide the prefactor and Fourier argument by two and insert $(-1)^h$, by the odd residue modulo $2q$.

Truncate smoothly at $|h|\ll H=C P^{2\xi} RSQ/P$ by integration by parts with arbitrary power saving, discarding empty blocks. On scaled coordinates $h_0/R,b/S,q/Q,h/H$ the normalized multiplier, with smooth cutoffs, has each fixed-order derivative bounded by $P^{O(\xi)}$. Fourier expansion on a fixed larger box separates the variables with total coefficient norm $P^{O(\xi)}$ by finitely many integrations by parts. Retain smooth cutoffs in $h/H$, including at zero, subtracting the zero terms separately. Thus the $h$ factors are fixed smooth functions times linear twists. Primality, weights and any subinterval restriction are still in the coefficient of $q$.

Apply Cauchy in $b,q$ and majorize the squared sum by taking all integers $q$ with a smooth dyadic weight $w_0(q/Q)$, retaining $(q,h_0 b)=1$ inside the square. At prime $q$ this restriction was automatic. In the expansion write
$$
 h_{0,1}=gu,\quad h_{0,2}=gv,\quad (u,v)=1,\qquad
 m=guvb,\qquad k=h_1 v-h_2 u .
$$
The square divided by $P^2$ now has prefactor $P^{O(\xi)+o(1)}/(R^2SQ)$ times a sum over triples $(h_{0,1},h_{0,2},b)$ of the weighted frequency sums with kernel
$$
 C(k)=\sum_{(q,m)=1}w_0(q/Q)e(nk\bar m/q).
$$
For $k=0$ with both frequencies nonzero there are $O(RH\log(2R))$ choices before counting $b$, since for given $g$ there are $O((R/g)^2)$ pairs and $O(Hg/R)$ common multipliers. The resulting normalized square is $\ll P^{O(\xi)+o(1)}SQ/P$, saving a power by the bound on $S$.

By conjugation take $k>0$ in the other terms and use smooth pieces $k\asymp D\ll HR/g$. Set
$$
 J=nD/Q^2,\qquad Y_0=nD/(mQ),\qquad mY_0=QJ .
$$
In both versions $HR\ll P^{2r-\eta+O(\xi)}$, $H\ll P^{r-\eta+O(\xi)}$ and $H/R\ll P^{O(\xi)}$. Indeed the absolute version uses $S=1,R\le P^{r+s/2-\eta}$. Since $m\ll R^2S$, we have $Y_0\gg P^{K-1-2r}$. Reciprocity and Poisson in $q$ give
$$
 C(k)=\frac Q{\sqrt{mY_0}}\sum_{j\asymp J}
   \frac{S(-nk,-j;m)}{\sqrt m}\,
   W_0(k/D,j/J)e(2\sqrt{nkj}/m)+O(P^{-100}),                       \tag{7}
$$
where $S(A,B;m)=\sum_{v\bmod m}^* e((A\bar v+Bv)/m)$. Indeed before normalizing the integrals their phase is $Y_0((k/D)/y+(j/J)y)$. Frequencies outside the indicated positive range save arbitrary powers by integration by parts. On the retained range the substitution $v=\sqrt{(k/D)/y}-\sqrt{(j/J)y}$ extracts the displayed phase. The residual integral multiplied by $\sqrt{Y_0}$ has bounded derivatives of every fixed order in **both** scaled frequencies, since all parameter derivatives act on a smooth amplitude with fixed compact support against $e(Y_0v^2)$. Insert smooth cutoffs equal to one on the stationary range. A nonempty sum requires $J\gg1$.

By Weil–Estermann and $\sum_{j\asymp J}(j,m)^{1/2}\ll J\tau_0(m)$, where $\tau_0$ is the divisor function, the crude bound on (7) is $P^{o(1)}\sqrt{QJ}$ up to the negligible error. Restoring and then subtracting the pairs with exactly one zero $h_i$ costs at most $P^{O(\xi)+o(1)}H\sqrt{P^{J_*}/Q}$ in the normalized square. Its limiting exponent is at most $r-\eta+(J_*-t)/2=x-r-\eta\le-\eta$. This is where the shortening by $\eta$ also covers the possible equality $x=r$.

## 4. Periodization and simultaneous Cauchy

For fixed $k$ write $h_1=u(d'+y), h_2=v(d'+y)-k/u$ with $d'\in\mathbb Z$ and $y=\{\bar v k/u\}$, interpreted as zero for $u=1$. For the weight $c_1(h_1/H)c_2(h_2/H)e(\theta_1 h_1+\theta_2 h_2)$, summing over these solutions gives
$$
 \sum_{f\in\mathbb Z}e((f\bar v-\theta_2)k/u)\Phi_f(k/(Hu)),\qquad
 \Phi_f(z)=\frac Hu\int c_1(v')c_2(vv'/u-z)
  e(-(f-\theta_1u-\theta_2v)Hv'/u)\,dv'.
$$
This is Fourier expansion in $y$ as in [dual shifts](chatgpt-2026-12-19-dual-shifts.md) §3. For any fixed number of derivatives the norms summed over $f$ are $O(1+H/u)$ by two integrations by parts, since $v/u\asymp1$. This remains true in $k/D$ as $D\ll Hu$. We now sum over all $k$ in the smooth dyad, retaining the linear twist. The price satisfies
$$
                  (1+H/u)D\ll P^{O(\xi)}HR.                        \tag{8}
$$

Use $X=J,Z=D$ when $t<K/2$ and $X=D,Z=J$ otherwise. Denote the variables of these lengths by $z,y$ respectively. We can write
$$
 X=P^{l_*-\nu},\qquad Z\asymp P^{b_*-\nu},\qquad
 \nu\ge -O(\xi)-O(1/\log P).
$$
Constant factors in $X,Z$ are harmless. Split $m=U_0 V_0$ into coprime periods as follows.

* For the squarefree version write $b=b_1 b_2$, with the larger factor at most $P^{\max(2s/3,d/3)}$ and the smaller at most $P^{s/2}$. Isolate a prime of exponent at least $2s/3$ if present. Otherwise isolate a prime of exponent at least $s/3$, or multiply smaller primes until crossing $s/3$, using the whole product if there is no crossing. Sort the factors and take $U_0=gu b_1,V_0=v b_2$ in that order.
* For arbitrary divisors let $g_2$ be the full part of $g$ supported on primes dividing $v$. Use $U_0=(g/g_2)u,V_0=g_2 v$. Both are $O(R)$.

In the first case $l_*-r-2x\ge\max(2s/3,d/3)$. In all cases $l_*-r-4x\ge s/2$. Hence
$$
                U_0\ll P^{l_*-2x},\qquad V_0\ll P^{l_*-4x}.
$$
By CRT the normalized Kloosterman sum is a product of two functions periodic in $z$ with those periods. For fixed $y$ they can be normalized to modulus at most one at cost $P^{o(1)} d_y$ by Weil–Estermann, where $d_y=(ny,m)^{1/2}$ if $y=k$ and $d_y=(y,m)^{1/2}$ if $y=j$. In particular $\sum_{y\asymp Z}d_y^2\ll Z\tau_0(m)(n,m)$ by divisor expansion.

Let $\mathcal B$ denote a bound for the absolute double sum divided by $XZ$ after extracting $P^{o(1)}\sqrt{(n,m)}$ and normalizing the smooth factors. Use shift counts
$$
 A=\lfloor\min(P^{2x},X/U_0)\rfloor,\quad B'=\lfloor\min(P^{4x},X/V_0)\rfloor,
 \qquad E_1=P^{-2x}+U_0/X,\quad E_2=P^{-4x}+V_0/X .
$$
When either count is zero the trivial bound is covered by the corresponding diagonal. Otherwise an admissible bound is a constant times
$$
 E_1^{1/2}+E_2^{1/4}+
 \left(\frac1{AB'}\sum_{p\le A,\ h\le B'}
             \frac{|T_{p,h}|}{XZ}\right)^{1/4}.                    \tag{9}
$$
Here and below the shifts $p,h$ run through positive integers. To see this, average translates in $z$ by multiples of $U_0$. The first periodic factor and the scalar depending on $y$ stay outside that average. Cauchy over the **joint** support in $(z,y)$ removes them with the mean square cost above. Expansion gives the diagonal $O(1/A)$ in the square and an average of absolute correlations, each still summed with signs over both variables. For each shift the second periodic product is invariant under multiples of $V_0$. Repeat with $B'$ translates, then use Cauchy on the first shift average. The union of translates has size $O(XZ)$ at each step. Both periodic factors and all linear twists have disappeared.

Thus $T_{p,h}$ has smooth weights in $z/X,y/Z$ and phase
$$
 \sqrt y\, f(z),\qquad
 f(z)=\frac{2\sqrt n}m\,\Delta_{p U_0}\Delta_{h V_0}\sqrt z,\qquad
 \Delta_u F(z)=F(z+u)-F(z).
$$
Partition the original long variable smoothly into pieces supported in $[X,2X]$ up to fixed rescalings before the shifts. All four translated arguments lie in this interval on the common support. By integration of the derivatives of the square root, the height, including the size of each fixed scaled derivative in $z$, is comparable to
$$
       W=\frac{\sqrt{nXZ}\,p h}{X^2}\asymp\frac{P^a p h}{X}.
                                                                    \tag{10}
$$
Here $U_0V_0=m$ and $J=nD/Q^2$. The same comparison holds on a small fixed enlargement of the support.


## 5. A fourth derivative in the short variable

For the original choice of $\delta$ in §2 we use
$$
 \frac{|T_{p,h}|}{XZ}\ll W^{-1/2}
 +\frac{\sqrt W}X
       \left(W^{1/14}Z^{-2/7}+Z^{1/28}W^{-1/14}\right).              \tag{11}
$$
Use the trivial estimate if $W\le1$. Otherwise apply Poisson in $z$. Only positive frequencies $j'\asymp W/X$ can have a saddle, since $\sqrt y f'(z)\asymp W/X$. Outside a sufficiently wide such range the sum of the normalized errors is $O_D((1+W/X)W^{-D})$ by integration by parts. Within it there are $O(W/X)$ frequencies. For one such frequency the stationary phase equation and the dual phase are
$$
 \sqrt y\,f'(z_*)=j',\qquad F(y)=\sqrt y\,f(z_*)-j' z_* .
$$
On the support $f<0,f'>0,f''<0$. The leading integral has form $(X/\sqrt W)c(y/Z)e(F(y))$ with bounded supremum and variation for $c$. Its error is $O(X W^{-3/2})$ uniformly.

Here are details on uniformity. In coordinates $z/X,y/Z$ divide the phase by $W$. Its second derivative in the first coordinate is negative and bounded away from zero, and all fixed positive order derivatives are bounded. The saddle, when present on a fixed enlargement, depends smoothly on the second coordinate by implicit differentiation. In particular $z_*'=-f'/(2yf'')$. It moves monotonically, so the relevant parameter range is an interval. Away from a small neighborhood of that saddle, or if there is no saddle on the enlargement, integrate by parts. Near it change coordinates by the signed square root of the drop in the scaled phase, smooth with derivative bounded away from zero by Taylor's integral formula. This leaves a quadratic integral against an amplitude with uniformly bounded derivatives. The Fresnel transform gives the leading term evaluated at zero and error $O(W^{-3/2})$ in scaled coordinates, by bounding the difference between the dual quadratic exponential and one by $O(|\xi'|^2/W)$ at frequency $\xi'$ and using rapid Fourier decay. The leading coefficient vanishes when the saddle is outside the amplitude support. One may use the convex intersection of the four translated dyads to define the interval on which to sum this leading term.

The derivatives below are evaluated at $z_*$ for $f$. Put
$$
 A_f=\frac{(f')^2}{f''},\qquad R_f=\frac{f'f'''}{(f'')^2},
 \qquad T_f=\frac{(f')^2 f^{(4)}}{(f'')^3}.
$$
Starting at $F'=f/(2\sqrt y)$ and using the formula for $z_*'$ gives
$$
 F'''=\frac{3f+(6-R_f)A_f}{8y^{5/2}},\qquad
 F^{(4)}=-\frac{15f+A_f(45-14R_f+3R_f^2-T_f)}{16y^{7/2}}.
$$
There is no cancellation in the numerator. Indeed $-f$ is a positive constant times a double integral of $(z+v_1+v_2)^{-3/2}$ over the two shift intervals. On the common support all arguments are between $X$ and $2X$. Hence $|f'/f''|\le 4X/5$ and $|f^{(4)}/f''|\le63/(4X^2)$, giving $T_f\le 4\cdot 63/25$. The minimum of $45-14R+3R^2$ is $45-196/12$, strictly larger. Since $A_f<0$, we conclude
$$
                         |F^{(4)}|\asymp W/Z^4 .
$$
A sufficiently small fixed enlargement also preserves the strict inequality.

For an interval of length $O(Z)$ with $|F^{(4)}|\asymp\lambda$, the fourth derivative estimate is $O(Z\lambda^{1/14}+Z^{3/4}\lambda^{-1/14})$. For clarity, one differencing with length $\lambda^{-1/7}$ and the third derivative estimate at scale $h'\lambda$ on each shifted intersection gives this bound after summing over $h'$. The third derivative estimate in turn is $O(Z\lambda_3^{1/6}+Z^{1/2}\lambda_3^{-1/6})$ by differencing with length $\lambda_3^{-1/3}$ and applying the second derivative test. In both steps the trivial bound suffices when the chosen length is outside $[1,Z]$. Fixed signs give the derivative comparisons on the intersections. Partial summation with $c$, multiplication by $X/\sqrt W$ and summation over the $O(W/X)$ frequencies prove (11), including the stationary phase errors.

Set $W_0=P^{a+6x}/X$. From (9)–(11), averaging inverse square roots over the two shifts, an admissible bound is
$$
 \mathcal B\ll E_1^{1/2}+E_2^{1/4}
 +\left(\frac{X E_1 E_2}{P^a}\right)^{1/8}
 +\left(\frac{W_0^{4/7}}{X Z^{2/7}}\right)^{1/4}
 +\left(\frac{W_0^{3/7}Z^{1/28}}X\right)^{1/4}.                    \tag{12}
$$
At $\nu=0$ every term is $O(P^{-x})$ because
$$
 \begin{aligned}
  w-8x&=14(a-5K/13)/5\ge0,\\
  l_*+2b_*/7-4w/7-4x&=0,\\
  l_*-b_*/28-3w/7-4x&=5K/52-a/5\ge0.
 \end{aligned}
$$
For $\nu\ge0$ the extra loss is at most $P^{\nu/2}$. In fact $E_1,E_2,W_0$ increase at most by $P^\nu$ relative to the global bounds, and the fourth term costs an extra exponent $13\nu/28$. This proves $\mathcal B\ll P^{-x+\nu/2+O(\xi)}$, also allowing the small negative $\nu$ in §4.


## 6. The upper corner and completion of (4)

For (5) replace §5 by the following argument. The vertex checks in this corner give
$$
                 w\ge l_*,\qquad b_*\ge8x,\qquad
                 2l_*+b_*-w=16x.                                 \tag{13}
$$
Use one more ordinary difference in $z$ in (9), averaging translates of step one up to $C=\lfloor\min(P^{8x},X)\rfloor$. If $X<1$ use the trivial bound. Write $E_3=P^{-8x}+1/X$. After Cauchy on the previous shifts this adds the diagonal $E_3^{1/8}$ and replaces the last term of (9) by the eighth root of an average over $p,h,c'$ of normalized absolute double sums. The new phase is $\sqrt y\,g(z)$ with $g=\Delta_{c'} f$ and height
$$
                    T\asymp P^a p h c'/X^2 .
$$
Here $g>0,g''>0$ by integrating the third and fifth derivatives of the square root. In coordinates $z/X,y/Z$ all fixed derivatives of the phase divided by $T$ are bounded on a fixed enlargement of the support. Its Hessian has determinant bounded away from zero in absolute value. Indeed the determinant before scaling is
$$
                   -\frac{g g''+(g')^2}{4y},
$$
and $|g''|\asymp g/X^2$.

Two-dimensional Poisson summation now bounds each normalized double sum by
$$
               \ll T^{-1}+X^{-1}+Z^{-1}+T/(XZ).                    \tag{14}
$$
For $T\le1$ this follows trivially. For larger $T$ the frequencies in a box of side lengths $O(T/X),O(T/Z)$ each cost $O(1/T)$ after normalization. To justify this uniformly, partition the scaled support into finitely many small convex patches on which the scaled Hessian varies by less than half its lower singular value bound. On each patch the gradient of the scaled phase with an arbitrary linear term is bounded below in differences by a constant times the distance between points, by integrating the Hessian along their segment. The set where its norm is $\le u$ therefore has area $O(u^2)$. Use this for $u=T^{-1/2}$. On dyadic gradient shells of radius $u\ge T^{-1/2}$, integrate twice against the gradient divided by its squared norm, with smooth shell cutoffs. This costs $O(u^2(Tu^2)^{-2})$ per shell for bounded $u$, summing to $O(1/T)$. Outside the frequency box one component of the gradient is large. Repeated integrations in the larger scaled frequency give arbitrary decay in $T+|j_1|X+|j_2|Z$. Counting the box, including both axes, proves (14).

Averaging (14) gives, up to $P^{o(1)}$ from harmonic sums,
$$
 \mathcal B\ll E_1^{1/2}+E_2^{1/4}+E_3^{1/8}
 +\left(\frac{X^2E_1E_2E_3}{P^a}+\frac1X+\frac1Z+
               \frac{P^{a+14x}}{X^3 Z}\right)^{1/8}.               \tag{15}
$$
At $\nu=0$ all terms are $O(P^{-x})$ by (13). In particular $2l_*-a-14x\le-8x$ follows from $w\ge l_*$. For $\nu>0$ the last term costs at most $P^{4\nu/8}$ extra, and the other terms cost no more. If a shift count vanishes the respective diagonal covers the trivial estimate. The two methods thus give the same form of bound for $\mathcal B$.

**Final normalization.** In either case, for the triples of §3 one has
$$
 \sum_{h_{0,1},h_{0,2},b} (n,m)^{1/2}\ll P^{o(1)}R^2 S .
$$
Indeed $m\mid h_{0,1}h_{0,2} b$, so the summand is at most the product of the three individual square roots of gcds with $n$. For each variable the divisor expansion gives $\sum_{z\asymp R}(z,n)^{1/2}\ll R\tau_0(n)$, and likewise for $S$. In (7) the prefactor times $XZ$ equals $D\sqrt{QJ}$. By (8) the contribution per dyad to the normalized square is at most
$$
 P^{O(\xi)+o(1)} HR\sqrt{J/Q}\,P^{-x+\nu/2}
 \ll P^{2r-\eta+(J_*-t)/2-x+O(\xi)+o(1)}
 =P^{-\eta+O(\xi)+o(1)} .
$$
The $\nu/2$ is absorbed by $\sqrt J$, since both frequencies shorten in the same proportion. This estimate can be taken uniformly before the average over triples. Choose $\xi$ sufficiently small after fixing $\eta$. Together with the diagonal, the removed frequencies and the boundary estimate this proves (4) and its variant (5).


## 7. Application to the two cuts

Use the analytic inputs of [the preceding calculation](chatgpt-2026-12-19-v-bilinear.md) §6, including the bounds there from Iwaniec and [Xi–Zheng, Theorem 1.2 and Table 1](https://arxiv.org/pdf/2404.01003#page=3), unchanged up through $t_0=25/39$. Recall from [the fixed-height calculation](chatgpt-2026-12-19-fixed-t2-bounds.md) §3 that
$$
 V_{\mathcal J}=\frac1M\sum_{\ell\le P,\ \ell\ {\rm prime}} E_{\mathcal J}(\ell)+o(1),
 \qquad V+W_1\ge K-1-11\tau-o(1)
$$
with $V$ taken from $\sqrt P$ to $P^{1-\tau}$. Requiring prime witnesses to be above $P^{.1}$ and coprime to $N$ changes $W_1$ by $o(1)$. The prime identity itself for the two short cuts up to $P^{.7}$ follows just by counting residue classes since $.7+\beta<1$.

For $t_0\le t\le b\le25K/52$ replace the previous upper density of uncentered log mass by
$$
 C_K(t)=\max\left(\frac{44}{22-3K-12t},
                         \frac{260}{130-15K-78t}\right).             \tag{16}
$$
Up to $5K/13$ the first fraction dominates and is available by [combined levels](chatgpt-2026-12-19-combined-levels.md) §2, since $9K+36t>33$. Above the switch the second fraction is $2/d$ by (4).

Indeed for the latter use the odd version of (4) and sift to $P^{(d-\eta)/3}$ with level $P^{d-\eta}$. The upper bound of [Iwaniec, Theorem 1, equations (7)–(9)](https://doi.org/10.4064/aa-37-1-307-320) with the squarefree restriction after (9) gives bilinear remainders of the required form, by the same argument as [factorable shift](chatgpt-2026-12-19-factorable-shift.md) §1. The local densities for odd sieve primes are $1/p$, independent of $q$. The linear sieve upper function satisfies $3F(3)=2e^\gamma$, and the product over odd primes below the sifting limit is asymptotic to $6e^{-\gamma}/((d-\eta)\log P)$. Thus the main term per prime modulus, starting from $P/(2q)$, is at most $(2+o(1))P/((d-\eta)q\log P)$ in the limit of vanishing sieve tolerance. The primes below the sifting limit contribute negligibly by the bounded number of large factors per row. Sum with the weights $t_q$ and apply Mertens. Send $P$ to infinity before the sieve tolerances and $\eta$ go to zero. Fixed transition neighborhoods can be trimmed using Brun–Titchmarsh and then shrunk, uniformly since all these cuts stay away from one.

Write $S_K(b)$ for the integral from $1/2$ to $b$ with the unchanged initial profile and (16) thereafter. Thus
$$
 \begin{aligned}
 V_{>b}+W_1&\ge K-1-11\tau-S_K(b)+b-1/2-o(1),\\
 V_{(2/3,.7]}&\le\int_{2/3}^{.7} C_K(t)\,dt-1/30+o(1).
 \end{aligned}
$$
Each cost is convex in $K$ as an integral of maxima of positive reciprocal affine functions. For a moving upper limit $b=b_0+.112\Delta$ use $t=t_0+u(b-t_0)$ in the final integral. Both the reciprocal maximum at fixed $u$ and the factor $b-t_0$ are nonnegative, nondecreasing and convex, hence so is the product. Testing the affine comparisons at the height endpoints suffices. The rational checker uses the series for $2\operatorname{arctanh}((x-1)/(x+1))$ to bound each logarithm with positive geometric tail.

| Limiting expression | $K=5/3$ | $K=2$ | Rounding |
|---|---:|---:|---|
| $K-1-11\tau-S_K(2/3)+1/6$ | .149638686993 | .457266529228 | down |
| $K-1-11\tau-S_K(.7)+.2$ | .015302892077 | .302524449807 | down |
| $\int_{2/3}^{.7}C_K(t)\,dt-1/30$ | .134335794916 | .154742079422 | up |
| $K-1/2-S_K(.7582+.112\Delta)$ | .000782307118 | .002671179134 | down |
| $K-1/2-S_K(.7583+.112\Delta)$ | .000215320975 | .001985967836 | down |

This proves (1). For the last two rows, the total normalized complement log mass over prime indices is $K+o(1)$. The small primes through $\sqrt P$ cost $1/2+o(1)$ and higher powers contribute $o(1)$ by [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §2. Divide each remaining mass by **the corresponding $K$**, an upper bound on one row's log mass. The affine comparisons before division give more than $.0004M$ and $.0001M$ prime indices respectively.

For $j=1,2$ count by $A_j$ the squarefree indices $1<i\le P$ coprime to $N$ with exactly $j$ prime factors, all above $P^{.1}$, and $P^+(N-i)>P$. Since $W_1\le K A_1/M+o(1)$ and $A_2\le(\log9+o(1))M$, (1) gives
$$
 V_{>2/3}\le .12\ \Longrightarrow\ 124 A_1>A_2,\qquad
 V_{>.7}\le .01\ \Longrightarrow\ 700 A_1>A_2.
$$
These are conditional implications. Either antecedent remains to be shown.

## 8. Application to indices with a small factor

We first check that the absolute distribution estimate holds with fixed positive slack beyond $\beta+B$ throughout the interval of §1. For $\beta=.166$ the basic level $(5-K-2t)/6\ge1/6$ suffices. For the original choice use the following levels, as in §3 of the fixed-height calculation with a change at the top.

* For $K\le1.85$ use the basic level through $t=.94$. From $.94$ to $.999$ use [dual shifts](chatgpt-2026-12-19-dual-shifts.md) §6, with level $\beta+2(1-t)/9$. Above $.999$, $27K/52<t<8K/13$, so (4) gives
$$
 d_A-\beta=\frac{3-K}{6}+\frac{39t-19K}{390}-\beta
           =\frac{8K-13}{1170}-\frac{1-t}{10}>.00017 .
$$
* For $K\ge1.85$ use the basic level through $t=.97$, then [third derivative](chatgpt-2026-12-19-third-derivative.md) §1 to $t=.999$, with level $\beta+19(1-t)/82$. Above $.999$ use (5), with $d_A-\beta>.00017$ by the vertex checks. At $K=2,t=1$ the limiting absolute level is $5/29$.

Use $t\le1-\tau$ throughout. One may restrict prime dyads before Cauchy, so the same bounds apply to the two end pieces of any interval. Dyads crossing transitions can be split, taking scales within a factor two of the endpoints and allowing a correspondingly enlarged smooth majorant. The fixed gaps absorb the exponent losses. Taking signs after summing over $q$ therefore gives, with divisor weights of any fixed order $k$,
$$
 \sum_{l\le P^{\beta+B}}\tau_0(l)^k
 \left|\sum_{i\le P,\ l\mid i}E_{\mathcal J}(i)\right|
            \ll P^{1-c}.                                           \tag{17}
$$
The centering in (17) differs from that in (4) by at most $O(1)$ per divisor, by Mertens.

For $e\ge2$ in (2), remove the upper bound on $P^+(i)$. Any added index is $i=pl$ with $p>P^{1-\beta}$ prime and $l<P^\beta$. Then $C_0(i)=\mathbf1_{l=1}$, and $e\mid p$ is impossible. Expand $C_0$, group by $[d,e]$, the least common multiple, and apply (17) with $k=2$ since each pair divides its least common multiple coordinatewise. This proves (2). The unrestricted sum over all $i\le P$ of $C_0(i)E_{\mathcal J}(i)$ also saves a power by (17).

It remains to handle the union of the small divisibility conditions with its correct multiplicities. For $Z_0=P^{z_0}$ subtract the sum with $P^-(i)>Z_0$ from the unrestricted sum. On the rough part expand $i=dm$ with $d\le P^\beta$, $P^-(d)>Z_0$, and sieve $m$ against all primes through $Z_0$. Use two nonnegative sequences, the actual count with weight $\sum_{q\in\mathcal J} t_q\mathbf1_{q\mid N-dm}$ and the reference count with constant weight $\sum_{q\in\mathcal J} t_q/q$. Their common expected mass and local densities are
$$
             X_d=\frac{P}{d}\sum_{q\in\mathcal J}\frac{t_q}{q},
             \qquad g(p)=1/p .
$$
Indeed $q$ exceeds every product $de$ with $e\le P^B$ considered in this sieve. Use the absolute remainder form of the linear sieve at level $P^B$. The total errors summed over $d,e$ save a power by (17) grouped by **product** $de$, plus $O(P^{\beta+B})$ for the reference rounding. The common main term envelopes bound the absolute difference by their spread once, also after multiplication by $\mu(d)$ in absolute value.

For $u=B/z_0=21.25$ use the delay equations as in [rough crossing](chatgpt-2026-12-19-rough-crossing.md) §2. The upper and lower sieve functions satisfy
$$
             u(F_{\rm lin}(u)-f_{\rm lin}(u))=2e^\gamma\rho(u-1),
$$
where $\rho$ is Dickman's function. The identity follows from the initial values through $u=2$ and differentiation on successive unit intervals. Since $v\rho(v)=\int_{v-1}^v\rho(w)\,dw$ for $v\ge1$, monotonicity gives $\rho(u-1)\le1/20!$. Also
$$
 \sum_{d\le P^\beta,\ P^-(d)>Z_0}\frac1d
 \le\prod_{Z_0<p\le P^\beta}(1-1/p)^{-1}
 =\frac{\beta}{z_0}+o(1).
$$
By Mertens the prime weight in $X_d$ is at most $1/3+o(1)$. The sieve product through $Z_0$ is $(e^{-\gamma}+o(1))/(z_0\log P)$. Hence after division by $M$ the spread summed over $d$ is at most
$$
           \frac{2\cdot .25}{3 z_0 B\,20!}+o(1)<5.1\cdot10^{-11}.
$$
As above, $C_0(i)$ vanishes for any index with $P^+(i)>P^{1-\beta}$ and $P^-(i)\le Z_0$. This proves (3).

**Restriction on the remaining indices.** Taking $\mathcal J=(P^{.7},P^{1-\tau}]$, a counterexample with $A_1=0$ would have to produce a signed contribution to $V_{\mathcal J}$ exceeding $.01530+.861\Delta-5.1\cdot10^{-11}-o(1)$ on the indices with all prime factors above $P^{.000008}$. The estimates here do not exclude that possibility. The checker addresses the finite calculations only. The analytic arguments, including the earlier inputs, still require independent review.


## 9. Direct upper bound for V in terms of unweighted composite counts

Here is a different way to treat the indices on the **whole** tail. Take $\mathcal J=(P^{2/3},P^{1-\tau}]$. For integers $m\ge16$ and $2\le j_0<m$ put
$$
 D(m,j_0)=\frac1M
   \sum_{\substack{i\le P,\ 2\le\Omega(i)\le j_0\\P^-(i)>P^{1/m}}}
      \sum_{q\in\mathcal J} t_q
       \left(\frac1q-\mathbf1_{q\mid N-i}\right).
$$
Here $\Omega$ counts multiplicity. The index has weight one and the modulus retains its log weight. The following bounds use the full endpoint margins of §7.
$$
 \begin{aligned}
 W_1+D(16,15)&>.0757,\\
 W_1+D(17,5)&>.0568+.20\Delta,\\
 W_1+D(20,6)&>.1235+.65\Delta .                                  \tag{18}
 \end{aligned}
$$
In particular $D(20,6)\le.12$ would imply $1100 A_1>A_2$. This condition concerns just a deficit on composite indices. It does not follow from the bound (3).

**Integrated sieve error.** Write $z=1/m$. The total centered actual mass over $i\le P$ with $P^-(i)>P^z$, divided by $M$, equals $V_{>2/3}-D(m,m-1)+o(1)$. Indeed every such composite has fewer than $m$ prime factors, while the small prime indices omitted and the index 1 are negligible. Use the prime identity of §7.

For each modulus dyad at exponent $t$ apply the upper linear sieve to the actual sequence of odd indices and the lower sieve to the reference sequence. Both have expected size $P/(2q)$ and local densities $1/p$ at odd primes. Use
$$
                       d(t)=(6-K-3t)/6 .
$$
For $t\ge2/3$, $d(t)\ge1-t$ and $2z<d(t)$. We use the **remainder estimate** in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3 at its factorable level, approached from below, with the upper sieve of Iwaniec cited in §7. Its proof for the bilinear remainder takes absolute values after completion and places no restriction on the sizes of prime factors in the two weights. In particular we can sift at the actual fixed $P^z$ for all these dyads. The earlier closed formula for the upper function through argument five is unnecessary. Use the full upper and lower functions at argument $u=d(t)/z$. The reference remainder on divisors is elementary by counting odd multiples, with total rounding error $O(P^{d(t)+o(1)})$ after weighting by reciprocals on a dyad. Shrinking level losses, endpoint trimming and summation over dyads work as in §7.

The spread of the two envelopes contributes at most $2\rho(u-1)/d(t)$ per unit of $t$, by the identity of §8. The factor two in the odd Mertens product cancels the restriction to odd indices. Since $d'(t)=-1/2$, this bound is the derivative of $4\rho(d(t)/z)$. Consequently
$$
 \begin{aligned}
 V_{>2/3}-D(m,m-1)
 &\le 4\left[\rho\left(\frac{d(1-\tau)}z\right)
             -\rho\left(\frac{d(2/3)}z\right)\right]+o(1)\\
 &\le 4\rho\left(\frac{m(3-K)}6\right)+o(1).                       \tag{19}
 \end{aligned}
$$
For instance the last error term before $o(1)$ is below $.000011$ for $m=40$, uniformly. Only the upper direction of this comparison is used.

**Deleting indices with many factors.** Define $H_1(v)=1$ for $v\ge1$ and zero otherwise. For $j\ge2$ put $H_j(v)=0$ for $v\le j$ and
$$
 H_j(v)=\int_{j-1}^{v-1}\frac{H_{j-1}(w)}{w}\,dw
                \qquad (v>j).
$$
The number of indices with $P^-(i)>P^{1/m}$ and $\Omega(i)=j$ is $(H_j(m)+o(1))M$. For completeness, the prime number theorem gives the base case for $m>1$. In the count weighted by $\log i/\log P$, mark one prime factor $p$ and sum with weight $t_p$. Repeated prime factors above $P^{1/m}$ occur on $O(P^{1-1/m})$ rows. The induction for $i/p\le P/p$ uses cutoff parameter $w=m(1-t_p)$ and normalization $P/(p(1-t_p)\log P)$. Mertens with weight $t_p/p$ and substitution of $w$ yield the integral. The induction is uniform on compact parameter intervals above the lower endpoint. A strip of width $\epsilon$ near $w=j-1$ contributes $O_m(\epsilon)+o(1)$ by the elementary upper sieve for rough numbers, or by counting the final prime factor with the prime number theorem and summing reciprocal weights of the others. In the latter argument the final prime has upper limit at least $P^{1/m}$ whenever choices are possible, and each reciprocal sum is bounded for fixed $m$. The same bound on the total count allows replacing $\log i/\log P$ by one, by dropping $i\le P/(\log P)^2$. This proves the recurrence, also with the zero value at an endpoint for $j\ge2$ by the strict lower cutoff.

The actual counts are nonnegative and the reciprocal log mass is below $1/3+o(1)$. Hence
$$
 \boxed{\displaystyle
 V_{>2/3}\le D(m,j_0)+4\rho\left(\frac{m(3-K)}6\right)
       +\frac13\sum_{j_0<j<m} H_j(m)+o(1).}                         \tag{20}
$$
The error involving $\rho$ is convex in $K$, since $\rho'(u)=-\rho(u-1)/u$ is nondecreasing for $u>1$. Subtract the two errors of (20) from the lower margin $K-1-11\tau-S_K(2/3)+1/6$. The result is concave, so endpoint comparisons with the affine lower bounds in (18) suffice.

| $(m,j_0)$ | Upper bound for $\sum_{j>j_0} H_j(m)$ | Margin at $K=5/3$ rounded down | Margin at $K=2$ rounded down |
|---|---:|---:|---:|
| $(16,15)$ | 0 | .092516626 | .075743784 |
| $(17,5)$ | .176939307 | .056864457 | .123770629 |
| $(20,6)$ | .059145167 | .123581555 | .342937280 |

The script uses mesh $1/G$ with $G=18000$ and rounds each positive increment up on a scale of $10^{22}$. For Dickman, $i\rho(i/G)\le\sum_{j=i-G}^{i-1}\rho(j/G)$ by monotonicity and the integral equation. For $H_j$ each cell uses the right endpoint of $H_{j-1}$ and the left endpoint for the reciprocal. Both comparisons are one-sided. This proves the stated numerical inequalities. The implication for the witness counts follows from $1100(.0035+.65\Delta)>2.2K$ and the bounds in §7.

The obstacle in (20) is now the actual number of rough composites in the classes of $N$. A one-sided bound on their shortage is needed. None of the calculations above proves that bound, the target estimate for the original pair sum, or exclusion in Wall II.

