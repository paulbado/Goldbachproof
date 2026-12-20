# First crossings and the actual signed pair statistic in a prescribed interval

**Wall II · 20 December 2026 · proposed proof for independent review**

[Global estimate and numerical values](chatgpt-2026-12-20-b-actual.md) · [Exponent checks](../../scripts/check_b_dilated.py)

Use the notation of [the first crossing](chatgpt-2026-12-20-prescribed-crt.md) and the [signed pair statistic](chatgpt-2026-12-20-crt-frequencies.md). Put
$$
 F(y)=\max_{\sqrt P\le t\le P}\left|\sum_{\sqrt P<q\le t}x_q(y)\right|,
 \qquad x_q(y)=\frac{\log q}P\left(n_q(y)-m/q\right),
$$
where $n_q(y)$ counts the odd primes $\ell\le P$ with $q\mid y-\ell$ and $m$ counts all such odd primes without the congruence. All moduli $q$ are prime. Let $L=\log P$ and fix $0\le\eta\le .025$. Let $J$ be an interval of length at most $P^{1+\eta}$ in the band and write $\mathcal B_J$ for the restriction of the **original** statistic to crossing heights $N\in E\cap J$. The sets of retained moduli at those heights are unchanged, including comparisons with earlier crossings outside $J$.

We obtain
$$
 \sum_{y\in J\cap\mathbb Z} F(y)^2\ll P^{.967+\eta+o(1)},
 \qquad |E\cap J|\ll P^{.967+\eta+o(1)},                       \tag{1}
$$
$$
 -o(1)\le\mathcal B_J\ll P^{.9825+\eta/2+o(1)}.                \tag{2}
$$
There is also a refinement for sparse sets. With
$$
 M_J=\sup_{y\in\mathbb Z}\sum_{N\in E\cap J} w_{H_N}(y-N),
 \quad H_N=P^{.999}/t(N),\quad
 w_H(v)=\left(\frac{\sin(\pi v/H)}{\pi v/H}\right)^2,\quad w_H(0)=1,
$$
one has
$$
 \mathcal B_J\ll P^{.967+\eta+o(1)}M_J+o(1).                     \tag{3}
$$
In particular this applies with $M_J\ll1$ when the centers are separated by at least the largest $H_N$ among them. None of these estimates gives a constant bound at a single height.

## 1. Linear twists and the prime minor arcs

It suffices to prove the first estimate in (1) with $F(y)$ replaced by
$$
 T_\xi(y)=\sum_{\sqrt P<q\le P} e(\xi q)x_q(y)
$$
uniformly for real $\xi$, where $e(x)=\exp(2\pi\mathrm i x)$. Indeed Fourier inversion for an interval of integers gives
$$
 F(y)\le \int_0^1\min(P,1/\|\xi\|)\,|T_\xi(y)|\,d\xi .
$$
Minkowski costs $O(L)$, absorbed by $P^{o(1)}$. Here $\|\xi\|$ denotes distance to the nearest integer. We prove the bound for an interval of length $H=P^{1+\eta}$ around any point of the band, also allowing a bounded enlargement. Hence it will apply to shifts by up to $P$ in (3).

Set $\kappa=.033$ and $R=P^\kappa$. Take $W$ smooth, equal to 1 on $[-1,1]$, supported in $[-2,2]$, with $0\le W\le1$. For $\alpha\in\mathbb R/\mathbb Z$ put
$$
 \Omega(\alpha)=\sum_{d\le R}\sum_{a\bmod d}^{*}
 \sum_{v\in\mathbb Z} W\left(\frac{dP}{R}(\alpha-a/d-v)\right).
$$
The star denotes reduced residues. The arcs are disjoint by rational spacing, and $\Omega(0)=1$. Write $S(\alpha)=\sum_{\ell\in I}e(-\ell\alpha)$ for the odd primes $I$ through $P$. The [classical Vaughan estimate](https://encyclopediaofmath.org/wiki/Vaughan_identity) gives
$$
 \|(1-\Omega)S\|_\infty\ll P^{1-\kappa/2+o(1)}.                  \tag{4}
$$
In fact Dirichlet approximation with denominator at most $\lfloor P/R\rfloor$ yields $|r\alpha-b|\le1/(\lfloor P/R\rfloor+1)\le R/P$ for a reduced fraction. Where $\Omega\ne1$ one has $R<r\le P/R$ and $|\alpha-b/r|\le1/r^2$. The classical bound is $(P/\sqrt r+\sqrt{Pr}+P^{4/5})L^{O(1)}$.

Define the periodic-in-each-summand sequence
$$
 g_\xi(j)=\frac1P\sum_{\sqrt P<q\le P} e(\xi q)(\log q)
                           (\mathbf 1_{q\mid j}-1/q).
$$
Then $T_\xi=g_\xi*\mathbf1_I$ by discrete convolution. Split $\mathbf1_I$ as the Fourier coefficients, in the inversion convention $\int f(\alpha)e(n\alpha)\,d\alpha$, of $(1-\Omega)S$ and $\Omega S$. The two sequences decay rapidly for fixed $P$. For each fixed $\epsilon>0$ the sum of the absolute values of either sequence over $|n|>P^{1+\epsilon}$ is $O_{A,\epsilon}(P^{-A})$ for every $A$. Indeed a bump of width $R/(dP)\ge1/P$ has coefficient at $j$ bounded by
$$
 C_B\frac{R}{dP}(1+|j|R/(dP))^{-B}
$$
for each $B$, and the number of bumps and prime shifts is polynomial in $P$.

For the first sequence truncate $g_\xi$ to the interval $J+[-P^{1+\epsilon},P^{1+\epsilon}]$, enlarging $J$ by a fixed factor if needed. The discarded error is negligible since $|g_\xi|\ll1$ everywhere. On the truncated interval $|g_\xi|\ll L/P$ by factoring $j$, which is nonzero and $O(P^2)$ for small $\epsilon$. Its squared norm is $O((H+P^{1+\epsilon})L^2/P^2)$. By Parseval and (4) the minor part contributes at most $P^{1+\eta-\kappa+\epsilon+o(1)}$ to the squared norm over $J$. The arbitrariness of $\epsilon$ gives the required exponent.

## 2. Reciprocal cancellation for the major arcs

We record the stronger version of the reciprocal estimate in [the global bound](chatgpt-2026-12-20-b-actual.md). For any interval in $(Q,2Q]$, $P^{1-\kappa}/4\le Q\le P$, and
$$
  P^{2/3-\kappa}/4\le F_0=|Z|/Q\le 10P^{1+\kappa},
$$
uniformly in the real linear coefficient $\xi$ and in any single residue class modulo any positive integer,
$$
 \left|\sum_{q\ {\rm prime\ in\ the\ interval\ and\ class}}
       \frac{\log q}q\,e(Z/q+\xi q)\right|
                  \ll P^{-.067+o(1)} .                          \tag{5}
$$
Use precisely the argument for the global bound, with Vaughan parameter $U=P^{.15}$ and differencing length $D=\lfloor P^{.149}\rfloor$. The relative type I bound is
$$
 \sqrt{F_0}U^2/Q+1/\sqrt{F_0}\ll P^{-.1505}.
$$
In the squared type II bound keep the $h^{-1/2}$ factor in $1/\sqrt G$ until averaging over the shifts $1\le h<D$, using $\sum_{h<D} h^{-1/2}\le2\sqrt D$. This yields
$$
 D^{-1}+\sqrt{F_0D}/Q^{3/4}+Q^{1/4}/\sqrt{F_0 D}
 \ll P^{-.149}+P^{-.13425}+P^{-.1413}.
$$
These exponents prove (5) after taking the square root, allowing $P^{o(1)}$ losses, expanding the class by additive orthogonality and using partial summation.

For the major part, use the finite Fourier expansion of $g_\xi$. On a doubling block $Q<q\le2Q$ its contribution is
$$
 \frac1P\sum_{q\sim Q}e(\xi q)\frac{\log q}q
 \sum_{h=1}^{q-1}\Omega(h/q) S(h/q)e(yh/q).
$$
For every term the rational center $a/d$ has a unique lift with $0\le a\le d$ and
$$
 h/q=a/d+s/(dq),\qquad 0<|s|\le 4QR/P,\qquad d\le R,\quad (a,d)=1 .
$$
The zero value of $s$ is impossible by $q>d$. Thus $Q\ge P^{1-\kappa}/4$. Endpoint centers 0 and 1 require respectively $s>0$ and $s<0$. They are treated separately. Otherwise integrality of $h$ is equivalent to $aq+s\equiv0\bmod d$, and $0<h<q$ is automatic.

Fix $s$ and one dyad $D_0\le d<2D_0$ inside $[1,R]$. Denote by $Z_{a,d}(y)$ the sum belonging to this center, including $1/P$ and omitting the factor $e(ya/d)$. Explicitly,
$$
 Z_{a,d}(y)=\frac1P\sum_{\substack{q\sim Q\\aq+s\equiv0\bmod d}}
 \frac{\log q}q e(\xi q+ys/(dq))
 W\left(\frac{Ps}{Rq}\right) S\left(\frac ad+\frac{s}{dq}\right).
$$
We prove, for $P^{5/3}/2\le y\le 2P^2$,
$$
 \left(\sum_{a,d}|Z_{a,d}(y)|^2\right)^{1/2}
  \ll P^{-.067+o(1)}\min(D_0,1+R/D_0)
  \ll P^{-.067+\kappa/2+o(1)} .                                 \tag{6}
$$
First open the sum over $\ell$ in $S$. Estimate (5) applies with $Z=(y-\ell)s/d$ since $P^{5/3}/2-P\ge P^{5/3}/4$ eventually and $|s|\le4QR/P$. The smooth factor has bounded total variation. This gives $P^{-.067+o(1)}$ per center and hence the factor $D_0$.

For the second bound use (5) with $Z=ys/d$ and apply partial summation to the amplitude involving $S$. At every real $v\in[Q,2Q]$ the points $\alpha_{a,d}(v)=a/d+s/(dv)$ are separated modulo one by $\gg R^{-2}$ since the perturbations are $O(R/P)$. The two endpoints never occur for the same $s$. The ordinary additive large sieve thus gives
$$
 \|(S(\alpha_{a,d}(v)))_{a,d}\|_2\ll P,\qquad
 \|(S'(\alpha_{a,d}(v)))_{a,d}\|_2\ll P^2.
$$
Use Minkowski in partial summation, the bounded variation of the common smooth weight and $|\alpha'_{a,d}(v)|\ll |s|/(D_0Q^2)$. After dividing by $P$ the cost in addition to (5) is $O(1+P|s|/(D_0Q))\ll1+R/D_0$. This proves (6).

To sum over centers use a nonnegative smooth weight on the integers, at least one on $J$, of scale $H$ and compactly supported within the displayed range of $y$. Terms with different centers are orthogonal up to $O_A(P^{-A})$ for every $A$. Indeed their individual frequencies $h/q$ differ modulo one by $\gg R^{-2}$, so Poisson summation for a smooth dilate bounds each cross sum by $O_B(H(1+H/R^2)^{-B})$. The total absolute coefficient mass is polynomial. Thus (6) bounds the norm on $J$ for the fixed $Q,D_0,s$ by $H^{1/2}P^{-.067+\kappa/2+o(1)}$. Sum by triangle over $O(R)$ choices of $s$ and logarithmically many pairs of blocks. The squared norm is
$$
 \ll H P^{-.134+3\kappa+o(1)}=H P^{-.035+o(1)} .
$$
This proves the first estimate of (1). The second follows from $F(N)\ge1/L$ on $E$.

## 3. The smoothed statistic

The comparison with the sum of squares in the global bound applies verbatim to the restricted centers, as the estimates for the discarded terms are absolute after grouping the equal-modulus squares. For $|a|>P$ the contribution is $o(1)$ globally using integer counting and
$$
 L^2\sum_{N\in E} H_N^2/P
 \ll P^{-.002}L^5
$$
by the original $|E(u)|\ll u^2L^2/P$ and dyadic summation. For $|a|\le P$ the inner sum over retained moduli at $N$ is at most
$$
 2F(N+a)+O(t(N)L^3/P)
$$
in absolute value. Indeed each modulus omitted by a collision divides the same nonzero difference of centers as in the original deletion proof, and $|x_q(N+a)|\ll(\log q)/q$ uniformly. The extra removals $q\mid N$ cost $O(L/t(N))$, absorbed since $t(N)>\sqrt P$. The squared errors summed against the weights at all centers in $E\cap J$ cost
$$
 \ll \sum_{N\in E\cap J} H_N(t(N)L^3/P)^2
 \ll |E\cap J|\,P^{-.005}L^6 .
$$
Summing the main term with (1) on the enlarged interval $J+[-P,P]$ proves (3), since $M_J\ge1$ when $E\cap J$ is nonempty.

For (2) the bound by $\sum_{N\in E\cap J} H_N$ from the global note suffices. Split the crossings at $u=P^{.9835+\eta/2}$. The cost below $u$ is $O(P^{-.001}uL^2)$ by the original count and the cost above is at most $P^{.999}|E\cap J|/u$. This proves (2). Both estimates keep the original smoothing and the original global collision rule.
