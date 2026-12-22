# Extending the endpoint test and charging the extra rows by a sieve

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, stacked on PR #51 at b4dcd3b4552b36cdc9324bc59ae80e52e8206831
- **Task ID:** issue #1 / Wall II / one signed matrix entry at a fixed height
- **Status:** proposal for review. The outer-interval estimate is unconditional. The spectral implication is conditional. The required bound on the signed entry and Wall II are open.
- **Assumptions:** [Gyujin Oh, Applications of the Selberg Sieve, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=1) for the sieve inequality, and [S. Dey and A. Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1) for classical Bombieri–Vinogradov on the left primes. [J. Li and J. Liu, Hexagon 2612.01076v1](https://hexagonmath.org/pdf/2612.01076v1), Proposition 5.3, Lemmas 7.1–7.2, Proposition 7.4 and Theorem 7.1 under GRH(N), as adapted to two weights in PR #51. The zero-free version also uses their Theorem 6.1. No hypothesis about spectral zeros is used in the sieve.
- **Dependencies:** research/proposals/chatgpt-2026-12-22-li-liu-endpoint.md (3)–(4), Goldbach/WilliamsonTwoSided.lean, Goldbach/WilliamsonSievedEndpoint.lean, scripts/check_sieved_endpoint.py. The local optimization in chatgpt-2026-12-22-local-saddle.md is supplementary.

## Statement

Let $P$ be an integer tending to infinity, $N$ even, $P^{5/3}\le N\le P^2$, $K=\log N/\log P$, $d=P/N$, $S=\mathfrak S(N)$ the Goldbach singular series. Use the normalization of PR #51 and write $T_N$ for the Li–Liu operator under GRH(N), concerning all primitive Dirichlet functions of conductors dividing $N$.

For all sufficiently large admissible pairs, assuming GRH(N),
$$
 \boxed{\ \|T_N\|\le 0.5562\,Sd\
 \Longrightarrow\ \#\{3\le\ell\le P:\ell,\ N-\ell\ \text{prime}\}
          \gg SP/(\log N)^2.\ } \tag{1}
$$
This excludes BadFamily at that height. For any fixed $0<\epsilon<1/3$ on $N\le P^{2-\epsilon}$ a sufficient form of Li–Liu Hypothesis S is to prescribe in advance
$$
 h(N)=0.899\, N^{1-1/(2-\epsilon)},\qquad
 \eta_N=\frac{h(N)^2(\log N)^3}{NS}
 \quad\text{and require no spectral zeros in }\Re q>1-\eta_N. \tag{2}
$$
Indeed $\eta_N=o(1)$, $h(N)d\ge0.899$ and the norm bound $S/(2h(N)\sqrt{1-\eta_N})$ from their Theorem 6.1 satisfies (1) since $2(0.899)(0.5562)>1$. The prescribed $h$ is independent of the rank at a fixed height. At $K=2$ only the norm formulation (1) is asserted.

The improvement over PR #51 comes from changing the information used. We allow a left weight that is positive at $P$ and extends to $bP$, $b=(67/64)^2$. A sieve charges all extra prime pairs to the main term. The resulting threshold crosses the lower bound in PR #51 for weights confined to $[0,P]$.

## Proof or derivation

### 1. A uniform bound for real prime-pair mass on the extra interval

For each fixed $0<\alpha<\beta<\infty$ and either sign define
$$
 \nu_\pm=\frac1{SP}\sum_{(n,N)=1}\Lambda(n)\Lambda(N\pm n)\,\delta_{n/P}
$$
on bounded intervals in $t>0$ (terms with nonpositive arguments are omitted). Uniformly in the band,
$$
 \nu_\pm((\alpha,\beta])\le4K(\beta-\alpha)+o(1). \tag{3}
$$
We give details since the factors of $N$ vary. **First restrict the left variable to primes** in the interval. Then sieve $N\pm\ell$ by primes not dividing $N$, so only one class per sieving prime is excluded. Put $L=\log P$ and $z=P^{1/4}/L^{B_0}$ with a sufficiently large fixed $B_0$. For every squarefree $a\le z^2$ coprime to $N$ the local main term is $X/\varphi(a)$, with $X$ the number of left primes in the interval. Write $E_a$ for the error. The class $\mp N\bmod a$ is reduced. Classical Bombieri–Vinogradov with saving $L^{-40}$ at the two endpoints gives
$$
 \sum_{a\le z^2}^{*}|E_a|\ll P/L^{40},
 \qquad |E_a|\ll P\,\tau(a)/a.
$$
The star imposes the two restrictions just stated. Replacing the difference of logarithmic integrals by $X$ uses the modulus-one term with extra log savings and $\sum_{a\le z^2}1/\varphi(a)\ll L^2$ by $a/\varphi(a)\le\tau(a)$. The second bound follows by counting all integers in the class.

Use the cited Selberg inequality with multiplicative function $\varphi(a)$ on these odd squarefree divisors. Set
$$
 D_N(z)=\sum_{\substack{a\le z\\(a,N)=1}}\mu^2(a)
                      \prod_{p\mid a}\frac{1}{p-2}.
$$
The absolute sieve coefficients are at most one. In Theorem 1.1 the sum over divisors coprime to $a$ up to $z/a$, multiplied by $\prod_{p\mid a}(1+1/(p-2))$, is bounded by $D_N(z)$ by inserting all divisors of $a$. A given least common multiple $a$ occurs at most $3^{\omega(a)}$ times, where $\omega$ counts distinct prime divisors. Cauchy–Schwarz therefore bounds the total error by
$$
 \sum_{a\le z^2}^{*}3^{\omega(a)}|E_a|
 \ll (P/L^{40})^{1/2}\left(P\sum_{a\le z^2}^{*}18^{\omega(a)}/a\right)^{1/2}
 \ll P/L^{11}.
$$
For the last step bound $18^{\omega(a)}$ on squarefree integers by the number of ordered factorizations into 18 factors and use harmonic sums. All right primes exceed $z$. Consequently the number of pairs is at most $X/D_N(z)+O(P/L^{11})$.

For $N=2$ in the local factors only, $D_2(z)\sim(\log z)/\mathfrak S(2)$. Factor its Dirichlet series at $w$ as $\zeta(1+w)$ times the product of $1-2^{-1-w}$ and
$(1+p^{-w}/(p-2))(1-p^{-1-w})$ over odd primes. The latter product including the factor at 2 has absolutely summable coefficients at $w=0$ since the nonconstant terms per odd prime cost $O(p^{-2})$. Its value there is $1/\mathfrak S(2)$. Convolve with $1/n$, use the harmonic sum and dominated convergence. For varying $N$, removing the odd primes dividing $N$ gives
$$
 D_2(z)\le D_N(z)\prod_{p\mid N,\ p>2}\left(1+\frac1{p-2}\right)
         =D_N(z)\frac{S}{\mathfrak S(2)}.
$$
Indeed split each squarefree divisor into its part supported on $N$ and the remainder and discard the product restriction on their sizes. Thus the pair count is at most $(4+o(1))S(\beta-\alpha)P/L^2$ by the prime number theorem, also given by the modulus-one term. Multiplication by the two logs costs at most $(K+o(1))L^2$.

Higher powers on the left number $O(\sqrt P+P^{1/3}\log P)$ and those on the right $O((1+P/\sqrt N)\log N)$ by spacing for each exponent. After division by $SP$ their total contribution is $o(1)$ even with two log weights. This proves (3). Upper step approximations give the same inequality integrated against any fixed nonnegative continuous test on $[\alpha,\beta]$, endpoints costing $o(1)$. The constants need no factorization restriction on the height.

### 2. A signed entry with an extended left weight

Use the primitive $G$ from PR #51 for $0\le t\le1$,
$$
 G(t)=89t/21-124t^{5/2}/15+6t^3-4t^{9/2}/7+t^5/5 .
$$
It increases from zero to $v=8/5$, since $G'(1)=0$ and $-G''$ is the nonnegative left profile of PR #51. Extend $G$ constantly to the right and oddly to negative arguments. Define
$$
 r=67/64,\quad b=r^2,\quad a=35/39,\quad D=a/(r^3-1),\quad C=a+D,
$$
$$
 Y(s)=\begin{cases}
 s^{-3/2}\int_0^s\sqrt t\,G(t)\,dt&0<s\le1,\\
 Cs^{-3/2}-D&1<s<b,\\
 0&s\ge b,
 \end{cases}\qquad
 F(t)=\sqrt t\int_t^\infty Y(s)s^{-3/2}ds .
$$
Both profiles are nonnegative, $Y$ is continuous with $Y(1)=a$ and $Y(b)=0$, and $F/2-tF'=Y$. The choice for $Y$ on the extra interval approximates the positive part of $s^{-3/2}\int_0^s\sqrt t\,G(t)\rho(t)dt$ with $\rho=1$ below 1 and $\rho=1-4K$ above it at the lowest $K$. The proof fixes the rational $r$ throughout.

Take a smooth nonnegative cutoff $\chi$ supported in $(3/4,5/4)$ and one on $[4/5,6/5]$. Set
$$
 f(u)=F(u/d),\qquad g(u)=\chi(u)(v+G((1-u)/d))/2 .
$$
When $bd<1/5$ the right weights at $N\mp n$ for $n\le bP$ are $H_\mp(n/P)=(v\pm G(n/P))/2$. In particular **the plus weight is zero on the entire extra interval**. Write
$$
 W_\pm=\frac1N\sum_{\substack{1\le n\le P\\(n,N)=1}}
 \Lambda(n)\Lambda(N\pm n)F(n/P)H_\pm(n/P),
 \quad W_{\rm out}=Sd\int_{(1,b]}vF\,d\nu_- .
$$
Put $I=\int_0^1 FG$, $V=\int_1^b vF$, $m_K=I-(4K-1)V$, $M=Sd\,m_K$. The mixed identity of PR #51 (3) now reads
$$
 R=\Re\langle T_Nv_g,v_f\rangle
   = W_+-(W_-+W_{\rm out})+Sd(I+V). \tag{4}
$$
The enlarged support has the same two integer matches because $bd<1/5$. The mixed Mellin convolution still has zero integral and its only integer sample is $-d(I+V)$ at 1. Approximation at zero is as in PR #51 since $F=O(\sqrt t)$, $Y=O(t)$, and the other joins are piecewise smooth. These changes preserve (4) at fixed $N$.

The signed entry for the original rows with the adjusted main term satisfies
$$
 W_+-W_-+M=R+W_{\rm out}-4KSdV\le R+o(Sd) \tag{5}
$$
by (3). This is where the arithmetic sieve estimate enters. Without it one cannot remove the outer rows at this cost.

### 3. Constants and implication

Let $A_0=\int_0^1Y^2$, $A=\int_0^bY^2$, $B=\int_0^1(G')^2$. With $T=\int_1^b Ys^{-3/2}ds$ and $U=\int_1^b Yds$ the following identities result from swapping the two integrations:
$$
 \begin{aligned}
 A_0&=1260793442/3135807675,\quad B=617333/139230,\\
 T&=C(1-r^{-4})/2-2D(1-r^{-1}),\\
 U&=2C(1-r^{-1})-D(b-1),\\
 A&=A_0+CT-DU,\quad I=A_0+aT,\quad V=2v(U-T)/3 .
 \end{aligned}
$$
In particular $A=0.42636544\ldots$, $I=0.43757520\ldots$, $V=0.00196282\ldots$ and $m_K\ge I-7V>16V>0$.

Use the exact strip norms $Q$ of PR #51 (4). Rescaling once on the left and once on each side of 1 on the right gives
$$
 Q(f)=\frac d{2\pi}(e^{2/K}A+o(1)),\qquad
 Q(g)=\frac1{2\pi d}(e^2 B/2+o(1)).
$$
The cutoff has bounded cost. On $(0,b)$ dominated convergence applies uniformly after removing $e^{2/K}$ from the varying left weight. Thus the coefficient of $N/P$ in the sufficient spectral rate is
$$
 c(K)=\frac{e^{1+1/K}}{4\pi\,m_K}\sqrt{AB/2},
 \qquad (\log c)'=-1/K^2+4V/m_K<0 .
$$
The rational checks in scripts/check_sieved_endpoint.py give $0.8985866<c(5/3)<0.8985867$, including bounds for the exponential and $\pi$. Hence $\sqrt{Q(f)Q(g)}/m_K<1.797174$ eventually. The norm in (1) implies the **one-sided** bound
$$
 R\le0.5562\cdot1.797174\,M . \tag{6}
$$
The same implication below works directly from (6) without assuming the norm bound.

For sufficiently large $P$, (3) gives $W_{\rm out}\le4KSdV+M/40000$, and the non-prime-pair mass in $W_-$ is at most $M/3000$. Since
$$
 0.5562\cdot1.797174+1/40000
 <0.540\cdot1.851153<1-1/3000-1/25000,
$$
(4)–(6) and $W_+\ge0$ leave prime-pair mass strictly above $M/25000$. Each pair contributes $O((\log N)^2/N)$. This proves (1). In Goldbach/WilliamsonSievedEndpoint.lean use $T=W_{\rm out}$ and $C=4KSdV$ in the finite theorem, distinct from the integration constants above. The theorem checks this final absorption with the analytic inputs explicit. It uses the finite lemmas of PR #51.

### 4. A necessary profile for a failure with bounded rescaled norm

Suppose BadFamily holds along a sequence with GRH(N), $K\to K_0$, and $\|T_N\|=O(Sd)$. By (3) and extraction on compact subintervals of $(0,\infty)$, the two measures have subsequential weak limits there with densities in $[0,4K_0]$. The minus density is zero below 1 by BadFamily and the proper-power estimate. For every smooth left test compactly supported in $(0,\infty)$ at scale $d$, taking the right cutoff flat around 1 makes the model zero. The resulting norm product is $O(\sqrt d)$, hence
$$
 \left|\int F\,d(\nu_+-\nu_-)\right|\ll_F\sqrt d.
$$
The two limiting densities are therefore equal, say $1-\rho(t)$. This also rules out an atomic compensation immediately beyond $P$.

More generally, take smooth real unit vectors $Y,J$ compactly supported in $(0,\infty)$, reconstruct $F$ as above and $G(t)=\int_0^t J$. The same two-sided construction works with a sufficiently large constant instead of $v$ and any fixed support length for $Y,J$. The mixed entry divided by $Sd$ tends to $\int \rho FG$. There is no loss at zero in passing to the limit. For instance apply the sieve proof to $[P^{3/4},\gamma P]$ for each fixed $\gamma>0$, using the maximum over lower endpoints in Bombieri–Vinogradov. The smaller integers contribute $O(P^{-1/4}L^2)$ after normalization. Thus the limsup mass on $(0,\gamma]$ is $O(\gamma)$. Since the norm product tends to $e^{1+1/K_0}/(2\pi\sqrt2)$, along such a subsequence
$$
 \liminf\frac{\|T_N\|}{Sd}
 \ \ge\ 2\pi\sqrt2\,e^{-1-1/K_0}\sup_{Y,J}\int\rho FG .
$$
One may first extract the liminf. The companion local-saddle note proves the exact optimization over the resulting bounded-density relaxation. This step does not assert that arbitrary limiting densities can be realized by primes.

## First unsupported estimate / gaps

Equation (6) for every height is open. The outer bound and the common-density constraint do not give the signed estimate on the original rows. The argument does not prove Lemma Ω or produce an effective starting point. Even a rate-free version of Li–Liu Hypothesis S would leave a gap.

## Quantitative gain (or quantified obstruction)

The sufficient norm constant rises from 0.540 to 0.5562. The explicit trial lowers the coefficient from about 0.925576 to about 0.898587 at $K=5/3$. This changes a constant, leaving the power $N/P$. The gain comes from a provable arithmetic restriction on the rows immediately outside the target.

The diagnostic checks 75,222 rank-height pairs on nine ranks including the endpoint $n=P$. It finds 25 cases without a small prime pair. No observed outer mass exceeded its finite test budget using the common singular-series product truncated from above. The largest ratio to the modeled cap was about 0.82847 at $P=101,N=9722$. The diagnostics use floating point for these sums and exact fractions for the integral constants. They do not measure $T_N$ or justify the asymptotic threshold.

## Next action

The remaining target is a signed estimate for this particular extended profile. Investigate arithmetic constraints on adjacent intervals that would rule out a density close to saturation of (3) immediately past $P$, or control the signed Fourier tail directly.
