# A two-sided test for a small Goldbach summand and its optimal norm cost

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Wall II / short summand, deterministic at one height
- **Status:** proposal with a conditional exclusion and a proved variational obstruction submitted for independent review. The spectral estimate is open.
- **Assumptions:** [J. Li and J. Liu, A conditional proof of the Goldbach conjecture, Hexagon 2612.01076v1](https://hexagonmath.org/pdf/2612.01076v1), abbreviated LL. We use their operator construction in Proposition 5.3 under GRH(N), the reproducing-kernel and Mellin calculations in §§5 and 7 (Lemmas 7.1–7.2, Proposition 7.4 and Theorem 7.1), and Theorem 6.1 for the optional zero-free formulation. The support change is justified below. Only the conditional implications involving that operator require GRH(N).
- **Dependencies:** Goldbach/WilliamsonMurII.lean (Index, BadFamily), Goldbach/WilliamsonTwoSided.lean (finite conditional implication), docs/residual-region.md §7.11 (scope of Ω), scripts/check_li_liu_wall.py. Independent of FA, LS and any averages over heights.

## Statement

Let $P\to\infty$, $N$ even, $P^{5/3}\le N\le P^2$, $K=\log N/\log P$, $d=P/N$. Write $S=\mathfrak S(N)$ for the usual Goldbach singular series, bounded below by $2\prod_{p>2}(1-1/(p-1)^2)>0$. Use LL's normalization with arc length on **both** boundaries of the Hardy strip. Their GRH(N) concerns the primitive Dirichlet functions of conductor dividing $N$, including the zeta function.

**Conditional sufficient estimate.** Assuming GRH(N), for all sufficiently large such heights,
$$
  \|T_N\|\le 0.540\,d S \quad\Longrightarrow\quad
  \#\{\ell<P:\ell,\ N-\ell\text{ prime}\}\gg SP/(\log N)^2 . \tag{1}
$$
This excludes BadFamily directly at that height. The conclusion alone gives too few rows to prove the positive proportion in Lemma Ω.

**Zero-free version.** Fix $0<\epsilon<1/3$ first. In the sub-band $N\le P^{2-\epsilon}$, (1) follows eventually from GRH(N) and LL's Hypothesis S with the following **specified rate** for the zero-free width:
$$
 h(N)=0.926\,N^{1-1/(2-\epsilon)},\qquad
 \eta_N=\frac{h(N)^2(\log N)^3}{NS}.
 \tag{2}
$$
Here the zero-free region is $\Re q>1-\eta_N$ for LL's spectral product. Indeed $\eta_N=o(1)$, $h(N)\ge 0.926/d$, and LL Theorem 6.1 gives
$$
 \|T_N\|\le S/(2h(N)\sqrt{1-\eta_N}).
$$
Since $1/(2\cdot0.926)<0.540$, this suffices. A rate-free assertion that some $h\to\infty$ works would not yield (2). At $K=2$ this choice of scale need not be admissible. The norm criterion (1) itself does not have that restriction.

**Cost of the method.** Use a left test supported in $(0,d)$ and a right test supported in $(3/4,5/4)$. Keep only the sign of the extra prime-difference sum and estimate the one mixed entry by the operator norm. At $K\to 5/3$ the best possible coefficient of $N/P$ in the sufficient $h$ threshold obtained this way lies between $0.9254650$ and $0.9255765$ asymptotically. This is a bound on this certificate, not a necessary condition for Goldbach, or a lower bound for the actual norm at every height.

## Proof or derivation

### 1. The mixed entry, including the sign of the extra term

LL Theorem 1.1 has a fixed weight supported on $[1/3,2/3]$. That interval misses the small summand. We instead use the underlying identity. A closely related comparison of $N-m$ and $N+m$ with a flat right test appears in [Y. Liu, Lemma 2.1](https://hexagonmath.org/pdf/2611.00788v1#page=2). For shifted weights see also [W. Meng, proof of Theorem 1.2](https://hexagonmath.org/pdf/2611.00966v1#page=8). Our right test has a nonzero antisymmetric part. This retains a positive main term and permits an optimization over the two sides.

For real smooth compactly supported $f,g$ in the intervals above put
$$
 F(t)=f(dt),\qquad G(t)=g(1-dt)-g(1+dt),\qquad I=\int_0^1 F(t)G(t)\,dt.
$$
For $d<1/4$ define
$$
 W_\pm=\frac1N\sum_{\substack{1\le n<P\\(n,N)=1}}
 \Lambda(n)\Lambda(N\pm n) F(n/P)g(1\pm n/N).
$$
Under GRH(N) the identity and norm formula in this normalization are
$$
 R:=\Re\langle T_N v_g,v_f\rangle
      =W_+-W_-+SdI,\qquad
 |R|\le\|T_N\|\sqrt{Q(f)Q(g)}, \tag{3}
$$
$$
 Q(b)=\|v_b\|^2=\frac1{2\pi}\int_0^\infty
 w(u)|b(u)/2-ub'(u)|^2\,du,\qquad
 w(u)=\frac{(Nu)^{2/\log N}}{1+(Nu)^{-2(1/8-1/\log N)}} . \tag{4}
$$

Here are the support and contour checks for (3)–(4).

* For units $n,m$, summing $\chi(n)\overline{\chi(m)}$ over **all** odd characters modulo $N$ and multiplying by $2/\varphi(N)$ gives $1_{m\equiv n}-1_{m\equiv -n}$ modulo $N$. Only $m=N+n$ and $m=N-n$ occur. The exact diagonal is empty. Thus the character term is $W_+-W_-$.
* For the model use the mixed form of LL (7.8). The two difference terms and the negative sum give
$$
 H(y)=\int_0^\infty [f(u)g(u+y)+g(u)f(u+y)]\,du
           -\int_0^y f(u)g(y-u)\,du.
$$
  Its integral over $y>0$ vanishes because the first two integrals partition the full product integral, which is also the third integral. Thus the pole of the density series at 1 cancels. For positive integers $k\ge2$ all terms vanish. At 1 the value is $-dI$. The Mellin evaluation as in LL (7.12) gives $-SdI$, which is **subtracted** in the residual.
* More explicitly, use $\Phi_b(u)=\sqrt u\,b(u)$ and the contour $\Re s=\Re z$ strictly between $1/\log N$ and $1/9$. The two-logarithmic-derivative formula follows by Mellin inversion and the pole-free shift of LL Lemma 7.1 at this fixed $N$. For the model, polarize the two Beta integrals in LL (7.7)–(7.8), or insert the two respective transforms. The Mellin transform of $H$ decreases as $O_{N,f,g}((1+|\Im s|)^{-6})$ on the closed strip from the sum line to $3/2$, by six integrations by parts. At zero the functions are bounded, at infinity compactly supported. LL (4.6) then allows shifting to $3/2$ and sampling at the integers. These exact equalities require no uniform contour constant for varying tests.
* LL (7.15) applies with $\Phi_b-u\Phi_b'=\sqrt u(b/2-ub')$. Its proof by Fourier–Laplace duality needs only smooth compact support inside the positive axis. In particular the denominator in (4) is retained. Apply the two functionals of §7.2 to the kernel as in LL Theorem 7.1. The two factors $1+s$ and $1+\bar z$ cancel. Equivalently use real polarization with $f+g,f-g$ before evaluating their integer shifts. The pure $g,g$ term can sample shift 2 and cancels in the polarization. This proves (3) without using the fixed-weight asymptotic (7.16).

For nonnegative $f,g$ we may drop $W_+\ge0$ from $W_-=W_++SdI-R$. The sign is essential.

### 2. Dividing the change of the right test equally between both sides

On $[0,1]$ take
$$
 F(t)=31\sqrt t-36t+9t^{5/2}-4t^3,\qquad
 G(t)=\int_0^1\min(t,s)F(s)\,ds .
$$
With $z=\sqrt t$, the first expression is
$z(1-z)(31-5z-5z^2-5z^3+4z^4)\ge0$. We have $G(0)=G'(1)=0$, $-G''=F$ and $G(1)=8/5$. Direct integration gives
$$
 A=\int_0^1(F/2-tF')^2dt=\frac{4450}{91},\qquad
 B=\int_0^1(G')^2dt=\int_0^1 FG\,dt=\frac{617333}{139230}. \tag{5}
$$
Extend $F$ by zero outside this interval. Extend $G$ constantly for $t\ge1$, then oddly to negative arguments. Choose a fixed smooth cutoff $0\le\rho\le1$ supported inside $(3/4,5/4)$, equal to 1 on $[4/5,6/5]$. Use
$$
 f(u)=F(u/d),\qquad
 g(u)=\rho(u)\left(\frac45+\frac12 G((1-u)/d)\right).
$$
For $d<1/5$ this realizes the indicated $G$ in (3) and $g\ge0$ on both sides. Prescribing the whole change on just the left would cost twice as much derivative energy.

These piecewise tests can be used by continuity. Cut off $F$ within distance $\delta$ of 0 and 1 with slope $O(1/\delta)$, then mollify inside the interval using nonnegative mollifiers. The squared energy loss near 0 tends to zero since $F=O(\sqrt t)$ and the derivative is multiplied by $t$. At 1 use $F=O(1-t)$. The right profile is continuous and piecewise continuously differentiable with bounded derivative at each fixed $d$, and is approximable in the usual first Sobolev norm and uniformly. Both sides of (3) pass to the limit at fixed $N$ by (4), uniform convergence of the finite sums and boundedness of $T_N$.

For $t>0$ fixed, $w(dt)=e^{2/K}+o(1)$ and $w(1\pm dt)=e^2+o(1)$. Dominated convergence on the left uses $w(dt)\le e^{2/K}$, uniformly with varying $K$ after factoring out $e^{2/K}$. The fixed cutoff costs $O(1)$ on the right. Each varying side contributes $B/(4d)$ to the leading unweighted derivative energy. Thus
$$
 Q(f)=\frac{d}{2\pi}(e^{2/K}A+o(1)),\qquad
 Q(g)=\frac{1}{2\pi d}(e^2B/2+o(1)).
$$
In particular
$$
 \frac{\sqrt{Q(f)Q(g)}}{I}
 =\frac{e^{1+1/K}}{2\pi}\sqrt{\frac A{2B}}+o(1)
 \le 1.851153+o(1). \tag{6}
$$
Since $0.540\cdot1.851153<1$, (3) implies $W_-\gg dS$ under (1).

Proper powers among $n<P$ number $O(\sqrt P+P^{1/3}\log P)$. For $N-n$ the $k$th powers in $[N-P,N]$ number at most $1+P(N-P)^{1/k-1}$ per $2\le k\le\log_2 N$, by the mean value theorem. Together their weighted contribution is
$O((\sqrt P+P^{1/3}\log P+(1+P/\sqrt N)\log N)(\log N)^2/N)=o(d)$.
The weights are bounded independently of $N$. Each prime pair contributes at most $O((\log N)^2/N)$ and both primes are odd by the unit condition. This proves (1), including the proper-power removal at the top of the band.

**Finite Lean interface.** In Goldbach/WilliamsonTwoSided.lean, take $M=SdB$, $a_i$ the summand of $W_-$ including the unit indicator and the factor $1/N$, and $a_P=0$ at an integral endpoint. The rows at 1 and 2 vanish. The theorem twoSidedPrimeMass_lower takes the identity (3), nonnegative $W_+$, positive $M$, the one-sided estimate $R\le0.540\cdot1.851153M$ and a bound $M/3000$ on all non-prime-pair mass as inputs. It retains strictly more than $M/25000$ of prime-pair mass. The theorem not_badFamily_of_twoSided then rules out BadFamily. This checks the finite implication only. The Mellin argument, asymptotics and spectral assumptions are outside that formalization.

### 3. How much more can optimization of these weights buy?

We give a converse for just the numerical certificate in (3). Define
$$
 C_*(P,N)=\inf_{f,g}\frac{\sqrt{Q(f)Q(g)}}{2I},
$$
where the tests have the above supports, are smooth and nonnegative and $I>0$. With $\eta_N=o(1)$ the LL norm bound certifies a positive main term if $hd$ exceeds the test ratio by a fixed margin. We show
$$
 C_*(P,N)=\frac{e^{1+1/K}}{4\pi\sqrt2\,\|\mathcal K\|}+o(1),
 \qquad
 \mathcal K(s,r)=\frac23\big(1-(r/s)^{3/2}\big)1_{0<r<s<1} \tag{7}
$$
for the integral operator on $L^2(0,1)$, uniformly on the band. This is independent of GRH.

Write $Y(t)=F(t)/2-tF'(t)$ and $J=G'$. Since $F(1)=G(0)=0$,
$$
 F(t)=\sqrt t\int_t^1 Y(s)s^{-3/2}\,ds,\quad G(t)=\int_0^t J(r)\,dr,\quad
 I=\langle Y,\mathcal K J\rangle.
$$
Integration by parts on the entire right support gives
$$
 2\pi Q(g)=\int wu^2|g'|^2+\int(3w/4+uw'/2)|g|^2 .
$$
The weight is increasing. Since $J(t)=-d[g'(1-dt)+g'(1+dt)]$, this yields
$2\pi Q(g)\ge(e^2-o(1))\|J\|_2^2/(2d)$.
Also $2\pi Q(f)=d\int_0^1w(d\cdot s)|Y(s)|^2\,ds$.
The kernel $\mathcal K(s,r)/\sqrt{w(d\cdot s)}$ differs from
$e^{-1/K}\mathcal K(s,r)$ by $o(1)$ in Hilbert–Schmidt norm, since
$$
 \frac1{w(d\cdot s)}=(Ps)^{-2/\log N}+(Ps)^{-1/4}
$$
and $2s^{-1/4}$ is an integrable majorant for large $N$. Cauchy–Schwarz now gives the lower bound in (7) even for varying tests.

Conversely approximate the norm by a pair of nonnegative smooth unit vectors $Y,J$ compactly supported in $(0,1)$. This is possible by positivity of the kernel and density. Reconstruct $F,G$ as above and use the construction of §2 with constant $G(1)/2$ in place of $4/5$. The same approximation near 0 and the same two norm asymptotics apply, with $\|Y\|_2^2=\|J\|_2^2=1$ and $I=\langle Y,\mathcal K J\rangle$. Fix the vectors first, then pass to the limit, and finally approximate the norm arbitrarily closely. This proves (7). If the right support is restricted to $(3/4,1)$ only, the factor 2 in the derivative estimate disappears and the matching construction uses the full change on the left. The optimal cost is then multiplied by $\sqrt2$.

To bound (7) explicitly put $M=\mathcal K\mathcal K^*$. Integration gives
$M(s,t)=s[4-(s/t)^{3/2}]/15$ for $s\le t$, extended symmetrically. By positivity of the eigenvalues of $M$,
$$
 \|\mathcal K\|^6\le\operatorname{tr}M^3
 =\frac1{15^3}\int_0^1\!\int_0^1
 x^2 y^4(4-x^{3/2})(4-y^{3/2})(4-(xy)^{3/2})\,dx\,dy
 =\frac{1571}{2106000}. \tag{8}
$$
Indeed the trace is the integral of $M(s,t)M(t,u)M(u,s)$ on the cube by the Hilbert–Schmidt inner product. Order the three variables, multiply by six and take $s=xyu,\ t=yu$. The Jacobian is $yu^2$ and $6\int_0^1 u^5du=1$. For the reverse bound use (5), giving $\|\mathcal K\|^2\ge B/A$.

Thus at $K\to5/3$ the limiting value of $C_*$ lies in
$$
 \left[
 \frac{e^{8/5}}{4\pi\sqrt2}(2106000/1571)^{1/6},
 \quad
 \frac{e^{8/5}}{4\pi\sqrt2}\sqrt{A/B}
 \right]\subset(0.9254650,0.9255765).
$$
The ratio of the endpoints is less than $1.00013$. All decimal comparisons used for this bracket are checked by rational bounds in the script.

## First unsupported estimate / gaps

The first missing estimate is a uniform one-sided upper bound on $R$ in (3), for example $R\le(1-\sigma)SdB$ with a fixed $\sigma>0$ for the specific weights in §2. The norm bound in (1) is a sufficient, stronger input. Neither the central-weight result nor GRH(N) supplies this estimate here. No verification of spectral zeros or effective starting point is claimed.

[Y. Liu, Theorem 1.1](https://hexagonmath.org/pdf/2611.00788v1#page=1) gives an obstruction under Dirichlet GRH to the older critical-line hypothesis R of the November announcement. It gives norms above arbitrary fixed log powers times $N^{-1/2}$ on some heights. This alone does not contradict (2) on a band separated by a fixed power from $P=\sqrt N$. We do not assume that critical-line hypothesis.

## Quantitative gain (or quantified obstruction)

The extra positive prime-difference sum reduces the optimal cost by $\sqrt2$ in this class of mixed tests. The remaining factor $N/P$ is unavoidable for the single-entry norm certificate. At $K=5/3$ it is $N^{2/5}$. The bracket concerns the loss in a bound, not the truth of Hypothesis S at a given rate.

The diagnostic program uses rational integration, bounds for the exponential and Machin's formula for $\pi$. It also enumerates 75,222 rank-height pairs with nine selected ranks, checks 27 projected sums independently, and finds 38 cases without a prime pair with small summand strictly below $P$. For example, $P=17,N=128$ even lacks a prime complement at $\ell=17$, yet $128+3$ and $128+11$ are prime. This illustrates why an unsigned count of both sides does not suffice. It is not a BadFamily example, since $128-5=3\cdot41$. No finite trial is used as an asymptotic proof.

## Next action

Study the signed matrix entry instead of optimizing the global norm bound further. One diagnostic is to pair the same $f$ with a fixed right cutoff flat at 1, as in Y. Liu's Lemma 2.1. In this case the model is zero and the norm product is $O(\sqrt d)$. Consequently, if $\|T_N\|=o(S\sqrt d)$ and BadFamily holds along a sequence, both flat-weight sums must be $o(Sd)$ there, by (3) and proper-power removal. The missing step on that weaker scale is an independent lower bound for the sum of the two prime correlations at the same height.
