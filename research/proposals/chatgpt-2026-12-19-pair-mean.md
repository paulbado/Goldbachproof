# The original pair sum outside an exceptional set, and a uniform cofactor cutoff

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, weighted pair incidence in the residual band
- **Status** Proposed unconditional estimates for review. The pointwise bound on the interior is open.
- **Assumptions** Prime number theorem, Mertens, Bombieri–Vinogradov in the maximal reduced-class form stated below, the second derivative test, Poisson and Plancherel. The two exponential sum inputs are [Kumchev and Tolev, Lemma 3.1](https://tigerweb.towson.edu/akumchev/a17.pdf) and [Heath-Brown, Theorem 3, (5) and (6)](https://arxiv.org/pdf/1601.04493).
- **Dependencies** The notation and the final conditional margin come from [the original kernel note](chatgpt-2026-12-19-original-kernel.md). The estimates in sections 1–4 below do not use any conjectural prime-distribution hypothesis or manuscript dispersion result.

## Statement

Use $a=2671/2000$, $K=\log N/\log P$, $w_K(u)=(1-a(K-u))_+$ and
$$
 c_K(u,v)=\max\{1/3,1-a(K-u-v)-w_K(u)-w_K(v)\}.
$$
With $u=\log_P q$, $v=\log_P r$ write
$$
 T=\sum_{\ell\le P\ {\rm prime}}
 \sum_{\sqrt P<q<r<P\ {\rm primes},\ qr\mid N-\ell}c_K(u,v),
 \qquad
 J_c(K)=\iint_{1/2<u<v<1,\ u+v\le K}c_K(u,v)\frac{du\,dv}{uv}.
$$
Put $M(P)=P/\log P$. For every fixed $0<\eta<1/32$, the terms with $b=(N-\ell)/(qr)\le 3P^\eta$ satisfy
$$
 T_{\rm small\ b}\le (16\eta+o(1))M(P) . \tag{1}
$$
This is **pointwise**, uniformly for $P^{5/3}\le N\le P^2$.

For each fixed $\tau>0$ there exists $c(\tau)>0$ such that outside at most $O_\tau(X^{1-c(\tau)})$ integers $N\in[X,2X]$ we have
$$
 \left|\frac{T(N,P)}{M(P)}-J_c(K)\right|\le\tau
 \quad\text{for all real } P\text{ with }P^{5/3}\le N\le P^2 . \tag{2}
$$
In particular $T\le 2.27 J_c(K)M(P)$ on this common good set. Indeed the ordered half-square with $u,v\in(1/2,5/6)$ gives $J_c(K)\ge \log^2(5/3)/6>1/24$, so one may take $\tau=1/20$. The small positive exponent obtained here is not optimized.

## 1. A pointwise estimate on the edge

For such a pair $bqr=N-\ell$, no prime in $(Y,z]$, $Y=3P^\eta$, $z=P^{1/8-\xi}$, can divide $N-\ell$ for any sufficiently small fixed $\xi>0$. Also $b<\sqrt P$, so the pair is unique in its row and its weight is at most one. Omit the primes dividing $N$ from $(Y,z]$ and denote the remaining set by $\mathcal P$. The omitted primes have total reciprocal mass $o(1)$.

Here are the details of a short upper bound sieve. Set $H=z^2$ and let $h$ run over squarefree products of members of $\mathcal P$, including 1. Put
$$
 g(h)=\prod_{p\mid h}(p-2)^{-1},\quad G=\sum_{h\le H}g(h),\quad
 U_h(m)=\prod_{p\mid h}(1-(p-1)\mathbf1_{p\mid m}).
$$
On a sifted row $G^{-1}\sum_{h\le H}g(h)U_h(N-\ell)=1$. Average the square over prime $\ell\le P$. In the independent model with divisibility probabilities $1/(p-1)$ the $U_h$ are orthogonal with squared norms $1/g(h)$. Thus the model average is $1/G$.

The actual average differs by $o(1)$. Indeed the expansion before squaring has coefficient of $\mathbf1_{d\mid m}$ bounded in absolute value by
$\prod_{p\mid d}(p-1)/(p-2)$, by writing $h=dh'$. Every resulting modulus after squaring is at most $H^2=P^{1/2-4\xi}$ with $O_\eta(1)$ prime factors. At most $3^{\omega(d)}$ ordered pairs of squarefree divisors have least common multiple $d$. All coefficients are therefore $O_\eta(1)$. The needed form of Bombieri–Vinogradov is
$$
 \sum_{d\le P^{1/2-4\xi}}\max_{(a,d)=1}
 \left|\pi(P;d,a)-\pi(P)/\varphi(d)\right|=o(\pi(P)).
$$
The class $N$ is reduced by construction.

Over all products, the sum of the $g(h)$ is $\prod_{p\in\mathcal P}(1+1/(p-2))\sim\log z/\log Y$. Under its normalized weights the mean of $\log h$ is $\sum_{p\in\mathcal P}\log p/(p-1)\le(1+o(1))\log z$. Markov's inequality leaves at least $1/2-o(1)$ of the mass below $H$. Thus $1/G\le(2+o(1))\log Y/\log z$. Letting $\xi\downarrow0$ proves (1). The same reasoning bounds the number of prime rows free of factors in $(Y,z]$, regardless of how the pairs are selected.

## 2. A mean square for arbitrary interior coefficients

Suppose $P^{5/3}/3\le X\le 2P^2$ and let $a_s$ be any **fixed** coefficients of modulus at most one supported on
$$
 s=qr,\quad q<r\text{ primes},\quad \sqrt P<q<r<2P,
 \qquad P<s\le X/P^\eta.
$$
The coefficients may depend on $X,P$, independently of the running height. Put $A=\sum_s a_s/s$ and let $P\le Z\le 2P$. Then for some $\delta=\delta(\eta)>0$,
$$
 \sum_{X\le n\le 2X}
 \left|\sum_{\ell\le Z\ {\rm prime}}\left(\sum_{s\mid n-\ell} a_s-A\right)\right|^2
 \ll_\eta X P^{2-\delta+o(1)}. \tag{3}
$$
We prove this directly, without transferring a distribution theorem for primes to the multiset of pairs.

Let $W$ be smooth, compactly supported in $(1/4,3)$ and identically one on $[1/2,2]$. Define
$$
 f(m)=W(m/X)\left(\sum_{s\mid m}a_s-A\right),\quad
 F(\alpha)=\sum_m f(m)e(m\alpha),\quad
 D(\alpha)=\sum_{\ell\le Z\ {\rm prime}}e(\ell\alpha)
$$
with $e(y)=\exp(2\pi i y)$. We have $A=O(1)$ by Mertens and $f(m)=O(1)$ by the bounded number of prime factors exceeding $\sqrt P$ for $m\le 3X$. The left side of (3) is at most $\int_0^1|FD|^2$ by Parseval since $W((n-\ell)/X)=1$ in the required range.

Use the arcs $\alpha=a/d+\beta$ with $(a,d)=1$, $1\le d\le P^\delta$, $|\beta|\le 2P^{-1+\delta}$, taken modulo one. Off these arcs Dirichlet approximation with denominator bound $P^{1-\delta}$ and the cited Vinogradov–Vaughan estimate give
$$
 |D(\alpha)|\ll (P/\sqrt d+P^{4/5}+\sqrt{Pd})\log^3 P
 \ll P^{1-\delta/2+o(1)}
$$
using an approximant with $P^\delta<d\le P^{1-\delta}$ and $|\alpha-a/d|\le d^{-2}$. Here and below $\delta$ is sufficiently small. This proves (3) off the arcs because $\int |F|^2\ll X$.

## 3. The arcs about small denominators

For clarity set
$$
 k=\lceil 8/\eta\rceil,\qquad \sigma=\eta/(2k^2),\qquad \delta=\sigma/12.
$$
On a fixed arc test $F(a/d+\beta)$ against an arbitrary function $h(\beta)$ of $L^2$ norm one supported on $|\beta|\le 2P^{-1+\delta}$. Write
$$
 G_0(y)=W(y/X)\int h(\beta)e(\beta y)\,d\beta,\qquad
 \widetilde G_0(t)=\int_0^\infty G_0(y)y^{-it}\frac{dy}{y}.
$$
Plancherel, first in $\log y$ and then in $y$, gives $\|\widetilde G_0\|_2\ll X^{-1/2}$. In Mellin inversion we can truncate at $|t|\le T_0=XP^{-1+2\delta}$ with arbitrarily small power errors. Indeed repeated integration by parts in $\log y$ gives $\widetilde G_0(t)\ll_j(1+XP^{-1+\delta})^j |t|^{-j}$ using $\|h\|_1\ll 1$. Taking $j$ large in terms of $\delta$ absorbs all polynomial losses.

By Poisson summation the contribution of the term $A W(m/X)$ in the test is
$\mathbf1_{d=1} A\int G_0(y)\,dy+O_D(P^{-D})$ for every $D$. To see this before integration against $h$, the Fourier transform of $W$ is rapidly decreasing, and the distance to any nonmatching integer frequency is $\gg 1/d$.

Split $s$ into dyadic intervals $S<s\le2S$ starting at $S=P$, put $B=X/S\ge P^\eta$ on occupied blocks, and separate the classes $s\equiv r\pmod d$. Each occupied class is a unit since both prime factors of $s$ exceed $\sqrt P$ and $d\le P^\delta$. Choose a smooth function $V$ equal to one on $[1/8,3]$ with compact support in $(1/16,4)$. We may insert $V(b/B)$ at $y=bs$ wherever $G_0(y)$ occurs. For the continuous main term use $\int G_0(y)dy/s=\int G_0(bs)V(b/B)db$. Hence the block of the tested centered sum is, up to negligible error,
$$
 \frac1{2\pi}\sum_{r\bmod d}\int_{-T_0}^{T_0}\widetilde G_0(t)
 \left(\sum_{s\sim S,\ s\equiv r\bmod d}a_s s^{it}\right) E_r(t)\,dt,
$$
where
$$
 E_r(t)=\sum_{b\ge1} V(b/B)e(arb/d)b^{it}
    -\mathbf1_{d=1}\int_0^\infty V(y/B)y^{it}dy.
$$

We claim $|E_r(t)|\ll_\eta B P^{-\sigma}$ on this range. For $|t|\le P^{\eta/4}$, Euler summation for $d=1$ and the bounded partial sums of the nontrivial additive twist otherwise give $O(d(1+|t|))$. For larger $|t|$ the continuous integral decays as $O_j(B|t|^{-j})$. On each dyadic subinterval of the support with scale $Z_0\asymp B$, apply partial summation to remove $V$. When $|t|<Z_0$, the second derivative test for
$g(x)=t\log x/(2\pi)+arx/d$ gives $O(\sqrt{|t|}+B/\sqrt{|t|})$. When $|t|\ge Z_0$, Heath-Brown's Theorem 3 applies since $|g^{(j)}(x)|\asymp_j |t|Z_0^{-j}$ for every $j\ge3$. The bound is
$$
 \ll_\eta B^{1-r_k+1/(4k^2)}(|t|/B)^{p_k},
 \quad p_k=\frac{2}{(k-1)^2(k+2)},\quad r_k=\frac{3k-2}{k(k-1)(k+2)}.
$$
Here $r_k\ge2/k^2$, $p_k\le3/k^3$, $|t|\le P^2$, and $6/k^3\le 3\eta/(4k^2)$. These bounds give the claim.

For each residue class, expansion of the square and $|\log(s/s')|\gg |s-s'|/S$ give
$$
 \int_{-T_0}^{T_0}\left|\sum_{s\sim S,\ s\equiv r\bmod d}a_s s^{it}\right|^2dt
 \ll (T_0+S\log(2S))S.
$$
Since $T_0/S\ll P^{2\delta}$, Cauchy–Schwarz bounds the tested block by
$$
 \ll d X^{-1/2} B P^{-\sigma} S P^{\delta+o(1)}
 \ll X^{1/2}P^{-\sigma+2\delta+o(1)} .
$$
Sum the logarithmically many blocks and use duality. Squaring and summing over $O(P^{2\delta})$ arcs bounds the integral of $|F|^2$ there by $X P^{-2\sigma+6\delta+o(1)}$. Even $|D|\le 2P$ now suffices for (3).

## 4. Uniformity in the threshold

Cover $[X^{1/2},(2X)^{3/5}]$ by $O_\rho(\log X)$ intervals $[P,P']$ of ratio $1+\rho$, where $0<\rho<1/2$ is fixed. Use only intervals that contain an admissible threshold for at least one height. For $P\le P_*\le P'$, $X\le N\le 2X$ and $P_*^{5/3}\le N\le P_*^2$, freeze the exponent at $K_0=\log_P X$ and use the weights $c_{K_0}(\log_P q,\log_P r)$ on $s=qr\le X/P^\eta$. They are between zero and one because $\log_P s\le K_0$. On common pairs the error from freezing is $O(1/\log P)$ by the Lipschitz formula for the weights. Per row there are only $O(1)$ pairs.

For the upper comparison use $\sqrt P<q<r<P'$ and $\ell\le P'$. For the lower one use $\sqrt{P'}<q<r<P$ and $\ell\le P$. Each comparison has fixed coefficients in (3). The excluded pairs with $s>X/P^\eta$ have $b<2P^\eta\le 3P_*^\eta$, so their contribution at the actual threshold is at most $(16\eta+o(1))M(P_*)$ by (1).

In each comparison Mertens' formula gives
$$
 A=\iint_{1/2<u<v<1,\ u+v\le K_0-\eta}c_{K_0}(u,v)\frac{du\,dv}{uv}+o(1)
   =J_c(\log_{P_*} N)+O(\eta)+o(1).
$$
For the first equality one can partition the square into fixed boxes, then shrink the mesh. The moving boundary lines meet boxes of total area $O(\text{mesh})$ uniformly. Moving the prime cutoffs by factors at most two changes the harmonic mass by $o(1)$. The second equality uses the bounded density on the square and $|K_0-\log_{P_*}N|=O(1/\log P)$.

For fixed $\nu>0$, (3) and Chebyshev give at most $O_{\eta,\nu}(X P^{-\delta+o(1)})$ exceptional heights per comparison for an error exceeding $\nu M(P)$. The prime number theorem gives $\pi(Z)/M(P_*)=1+O(\rho)+o(1)$ for either comparison. Together the bounds give absolute error $O(\eta+\rho+\nu)+o(1)$ in (2). Choose these three fixed parameters sufficiently small in terms of $\tau$, then let $X$ grow. A union bound over the mesh permits $c(\tau)=\delta/3$ with the resulting choice of $\eta$.

## 5. What is still needed pointwise

Take $\eta=1/16384$. By (1), the entire strip $qr>N/P^\eta$ costs at most $(1/1024+o(1))M(P)$ at **every** height. It suffices, on the project's restricted-support families alone, to prove
$$
 T_{qr\le N/P^\eta}(N,P)\le (2.27+o(1))J_c(K)M(P). \tag{4}
$$
Indeed the full-domain integral on the right is deliberate. The margin in the original kernel note with H++ alone then leaves at least
$$
 0.001408-1/1024=0.0004314375
$$
before the vanishing errors. The other hypotheses of that conditional deduction are unchanged.

The exceptional-set estimate (2) also controls (4) away from its exceptional set by positivity. It cannot exclude a particular exceptional height. In particular, (3) gives no justification for applying its typical bound to a putative counterexample. No estimate here identifies the exceptional set with the empty set.
