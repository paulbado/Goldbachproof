# Local estimates for the prime excess and the two composite deficits

**Status.** Proposed for review. The pointwise question at a prescribed height remains open. The results for prime indices use the replacement argument in [prime and semiprime counts, §2](chatgpt-2026-12-19-prime-semiprime-ratio.md). The composite bounds additionally use the proposed signed distribution and sieve estimates in [deficit upper bound, §§2–3](chatgpt-2026-12-19-deficit-upper.md). A separate proof of the prime replacement for somewhat longer windows is given below.

## 1. Statements

Let $L=\log P$, $M=P/L$, $\tau=10^{-5}$, $\mu=1/3-\tau$, $K=\log_P N$, and $t_q=\log_P q$. Take $P\to\infty$ and $P^{5/3}\le N\le P^2$, with $N$ even. Letters $q$ and $\ell$ in prime sums always denote primes. Define
$$
 \mathcal J=(P^{2/3},P^{1-\tau}],\qquad
 e_N(i)=\sum_{q\in\mathcal J}t_q(1/q-\mathbf1_{q\mid N-i}),
$$
$$
 V(N)=-\frac1M\sum_{\ell\le P}e_N(\ell),\qquad
 W_1(N)=\frac1M\sum_{\ell\le P}\sum_{q>P,\ q\mid N-\ell}t_q .
$$
Here $V$ denotes only the prime excess on $\mathcal J$, corresponding to $V_{>2/3}$ up to $o(1)$ in the earlier notation. For $y=20$ or $y=500/37=1/.074$ write
$$
 D(y,6;N)=\frac1M\sum_{\substack{1<i\le P,\ P^-(i)>P^{1/y}\\2\le\Omega(i)\le6}}e_N(i),
$$
where $P^-$ is the least prime factor and $\Omega$ counts prime factors with multiplicity.

Fix $8/33<\theta<1$, set $H=\lceil P^\theta\rceil$, and fix any $A>0$. In **every** interval of $H$ consecutive integers inside the height band, all but $O_{A,\theta}(H/L^A)$ of its even heights satisfy simultaneously
$$
 V(N)=o(1),\qquad W_1(N)=K-1+o(1).                                      \tag{1}
$$
With the additional signed sieve inputs, outside the same exceptional set,
$$
 \begin{aligned}
 D(20,6;N)&<.11681 &&(5/3\le K\le2),\\
 D(500/37,6;N)&<.07821 &&(5/3\le K\le1.673).
 \end{aligned}                                                        \tag{2}
$$
At $K=5/3+o(1)$ the second bound improves to $.07529$. The uniform little-oh in (1) may be read as an error tending to zero for each fixed $A,\theta$.

For example, the window may have length $\lceil P^{1/4}\rceil$. A single height can belong to the exceptional set in every window containing it. Neither (1) nor (2) settles the first failure at that height.

## 2. The replacement used for prime indices

Write $e(x)=\exp(2\pi\mathrm i x)$. Use the model
$$
 R=\exp(L^{1/10}),\quad B=\prod_{p<R}p,\quad
 \rho(n)=\frac{B}{\varphi(B)}\mathbf 1_{(n,B)=1}
$$
with a product over primes. For any function $|g|\le 2$ on the integers and any interval $I$ of $H$ heights,
$$
 \sum_{N\in I}\left|\sum_{i\le P}(\Lambda(i)-\rho(i))g(N-i)\right|
       \ll_{C,\theta} PH L^{-C}                                        \tag{3}
$$
for every fixed $C>0$. This is (5) of [prime and semiprime counts](chatgpt-2026-12-19-prime-semiprime-ratio.md) with $X=P$. In particular $g$ must be the same function at all heights of the window. We recall the proof to distinguish this averaging step from a bound at one $N$.

Use dyads $Y<i\le 2Y$ with $Y\ge P/L^{C+5}$, discarding the bottom trivially. Write $a=(\Lambda-\rho)\mathbf1_{(Y,2Y]}$ and $\widehat a(\alpha)=\sum_i a(i)e(i\alpha)$. For any $D>0$,
$$
 \sup_\gamma \int_{\|\alpha-\gamma\|\le1/H}|\widehat a(\alpha)|^2\,d\alpha
             \ll_{D,\theta} Y L^{-D}.                                \tag{4}
$$
Indeed, use [Matomäki, Radziwiłł and Tao, *Correlations of the von Mangoldt and higher divisor functions I*, Propositions 3.4 and 4.1](https://arxiv.org/pdf/1707.01315#page=35). Take $Q=(\log Y)^b$, $\Delta=(\log Y)^{b'}/Y$ with $b$ sufficiently large in terms of $D$, then $b'$ sufficiently large. Major arcs are of radius $\Delta$ about reduced fractions $u/v$ with $v\le Q$. For the von Mangoldt sum on the minor part of the arc in (4), choose a minor point and include the integration arc in the doubled arc about that point. Approximate the point by $u/v+\beta$ with $v\le Q$, $|\beta|\le 1/(vQ)$. If $|\beta|\le Y^{-1/6-\epsilon}$ use (62) on the minor part, which excludes distance $\le\Delta$ from $u/v$. Otherwise use (63). Choose $\epsilon>0$ sufficiently small with $8/33+\epsilon<\theta$. Then $2/H=o(Y^{-8/33-\epsilon})$. On major arcs the transform of $\Lambda$ has main term
$$
 \frac{\mu_{\rm Mob}(v)}{\varphi(v)}\int_Y^{2Y}e(\beta t)\,dt
$$
at $u/v+\beta$, with error $O_E(YL^{-E})$ for arbitrary fixed $E$. Here $\mu_{\rm Mob}$ is the Möbius function.

For the model, truncate inclusion-exclusion to $d\mid B$ with $\Omega(d)\le k=\lfloor L^{1/10}\rfloor$, so $d\le D_0=\exp(L^{1/5})$. Denote the resulting model by $\rho_0$. Its error in $\ell^1([1,2Y])$ is $O_E(YL^{-E})$ for any $E$, since it is bounded by
$$
 2Y\frac{B}{\varphi(B)}\frac{(\sum_{p<R}1/p)^{k+1}}{(k+1)!}.
$$
The analogous bound for the sum of squared errors follows by Cauchy applied to the first and third powers and $\sum_{n\le2Y}d(n)^3\ll Y(\log Y)^7$, with $d(n)$ the divisor function. Thus Parseval permits using $\rho_0$. On the major arcs its main term matches the displayed integral since completing
$$
 \frac B{\varphi(B)}\sum_{d\mid B,\ v\mid d,\ \Omega(d)\le k}\frac{\mu_{\rm Mob}(d)}d
$$
to the Euler product gives $\mu_{\rm Mob}(v)/\varphi(v)$ with an arbitrarily small logarithmic error. Summing geometric progressions and partial summation cost $O((B/\varphi(B))D_0v(1+Y|\beta|))$ in rounding. Increase $E$ after $b,b'$ to integrate the major arc errors.

On the minor arcs expand $\rho_0$ into additive characters. Their reduced frequencies have denominators $v\le D_0$, spacing at least $D_0^{-2}$ and coefficients $O(L^{1/5}/v)$ by summing $1/d$ over multiples of $v$. At most one centre of the resulting geometric sums can be within $D_0^{-2}/3$ of $\gamma$. All other terms together cost $O(D_0^4L)$ pointwise. For the close term use Parseval if $v>Q$, costing $O(YL^{2/5}/Q^2)$ for the square integral. For $v\le Q$ use the reciprocal-distance bound outside radius $\Delta$, costing $O(L^{2/5}/\Delta)$. This proves (4).

Truncate $g$ to $I-(Y,2Y]$ and let $T$ be the Fourier polynomial of arbitrary test coefficients of modulus at most one on $I$, translated to frequencies in $[0,H]$. On partitioning the circle into $H$ equal arcs $J$, the one-dimensional Sobolev inequality and Parseval give
$$
 \sum_J\sup_J|T|^2\ll H\int|T|^2+H^{-1}\int|T'|^2\ll H^2.
$$
By Cauchy and (4) the sum on this dyad tested against the coefficients is at most $\|\widehat g\|_2\|\widehat a T\|_2\ll \sqrt P\sqrt Y H L^{-D/2}$. Taking signs and summing the dyads gives (3).

## 3. The model evaluated against the actual log mass

Let $\mathcal S$ be either $\mathcal J$ or $(1,P]$. Take
$$
 g_{\mathcal S}(m)=\mathbf1_{1<m\le P^2}\sum_{q\in\mathcal S,\ q\mid m}t_q .
$$
This is bounded by $2$ on its support. Uniformly in $N$,
$$
 \sum_{i\le P}\rho(i)g_{\mathcal S}(N-i)
    =P\sum_{q\in\mathcal S}\frac{t_q}{q}+o(P).                       \tag{5}
$$
To see this, discard $q<R$ and $P\exp(-\sqrt L)<q\le P$ at total cost
$O(L^{1/10}(P\log R/L+P/\sqrt L+P/L))=o(P)$ by Mertens, $\rho\ll L^{1/10}$ and the elementary count $P/q+1$. Their reference contributions are negligible as well. In the middle range replace $\rho$ by $\rho_0$ using the $\ell^1$ error and boundedness of $g_{\mathcal S}$. Since $q\nmid B$, the conditions $d\mid i$ and $q\mid N-i$ define a single class modulo $dq$. Summed rounding costs $O(L^{1/10}D_0P\exp(-\sqrt L))=o(P)$. Completing the main coefficient as in §2 for $v=1$ proves (5).

Apply (3) for these two functions and use Markov's inequality with $C>A+2$. At all but $O_{A,\theta}(H/L^A)$ heights both transfers cost $O(P/L)$ each. In the resulting von Mangoldt sums, replacing $\Lambda$ by $L\mathbf1_{\mathbb P}$ costs $o(P)$ by the prime number theorem, partial summation and the elementary count of prime powers. Thus the normalized prime mass is $\mu+o(1)$ on $\mathcal J$ and $1+o(1)$ on $(1,P]$ by Mertens. This proves the assertion on $V$.

For clarity, the extra logarithmic contribution from powers $q^j$ with $j\ge2$ dividing $N-\ell$ is $o(M)$ in units of $\log P$. For $q^j\le P$, the count divided by $P$ is bounded by $2/q^j$ and tends to zero at each fixed $q,j$ by $\pi(P)=o(P)$. Apply dominated convergence with weights $\log q$. For $q^j>P$ each power reaches at most one index. Powers with $j\ge3$ cost $O(P^{2/3}\log P)=o(M)$ in total. Squares with $\sqrt P<q\le P^{1-\delta}$ cost $o(M)$ for each fixed $\delta>0$. For $q>P^{1-\delta}$ write $N-\ell=bq^2$, where $b\le P^{2\delta}$. At fixed $b$ the interval of possible $q$ has length at most $P/(bP^{1-\delta})\le P^\delta$, giving $O(P^{3\delta})$ pairs. Choose $0<\delta<1/3$. Finally $\log_P(N-\ell)=K+o(1)$ uniformly and $\pi(P)/M\to1$. Subtracting the contribution through $P$ gives (1), including the endpoint $K=2$.

## 4. A pointwise transfer to both deficits

Let $E_y$ be the sum of $e_N(i)/M$ over all $1<i\le P$ with $P^-(i)>P^{1/y}$. Denote its contribution from $\Omega(i)\ge7$ by $D_{\ge7,y}$. For every individual height,
$$
 D(y,6;N)=E_y+V(N)-D_{\ge7,y}+o(1).                                \tag{6}
$$
The omitted small prime indices cost $O(P^{1/y}/M)$. Write $H(y)$ for the limiting count of the tail normalized by $M$. As in [deficit upper bound, §3](chatgpt-2026-12-19-deficit-upper.md),
$$
 H(y)=\sum_{j=7}^{19}H_j(y),\qquad H_1(x)=1,\qquad
 H_j(x)=\int_{j-1}^{x-1}H_{j-1}(w)\frac{dw}w\quad(x>j),
$$
with $H_j(x)=0$ if $x\le j$ and $j\ge2$. The log mass from primes $q\le\sqrt P$ on this tail is at least $(H(y)/2-o(1))M$. Indeed this is the subset of the tail at $y=20$ selected by its least prime exceeding $P^{1/y}$, exactly the restriction allowed in that section. Only a lower estimate is needed, so one can keep just $P^\epsilon\le q\le P^{1/2-\epsilon}$ in its multiplicative large sieve argument and let $\epsilon\downarrow0$. Subtracting this mass from the total $K$ per index gives
$$
 -D_{\ge7,y}\le (K-1/2-\mu)H(y)+o(1).
$$
Without this small-prime estimate the weaker coefficient $K-\mu$ is immediate.

Use the upper estimate on $E_y$ from the lower linear sieve for the actual sequence and the upper sieve for the reference sequence. With $F_0,f_0$ normalized as in [deficit upper bound, §2](chatgpt-2026-12-19-deficit-upper.md), the resulting inequality is
$$
 D(y,6;N)\le V(N)+E^-(K,y)+(K-1/2-\mu)H(y)+o(1),                  \tag{7}
$$
$$
 E^-(K,y)=y\int_{2/3}^{1}\left(F_0(10)-f_0(y d(K,t))\right)dt,
 \qquad d(K,t)=\frac{6-K-3t}6+\max\left(0,\frac{2t-K}{18}\right).
$$
For both cutoffs $10/y<1$ and $d(K,t)\ge1/6>2/y$. The larger cutoff $.074$ remains below $.1$ as required in the cited sieve argument. In using (7) we assume its signed distribution estimates. Monotonicity of $f_0$ shows that the right-hand cost apart from $V$ and $o(1)$ is nondecreasing in $K$.

The following are outward upper bounds from the directed arithmetic of the existing checker.

| $K$ | $y$ | $E^-(K,y)$ | $H(y)$ | Cost in (7) |
|---|---|---|---|---|
| $5/3$ | $500/37$ | .070906201 | .005250494 | .075281665 |
| $1.673$ | $500/37$ | .073792620 | .005250494 | .078201337 |
| $2$ | $20$ | .047799913 | .059145167 | .116803199 |

For the first line even the weaker coefficient $K-\mu$ gives cost below $.077907$. Combining (7) and (1) proves (2). The table can be reproduced from the root directory with the following commands. The last column uses unrounded upper endpoints.

```sh
python3 - <<'PY'
from runpy import run_path
s = run_path('scripts/deficit_upper_20261219.py')
Q, mu = s['Q'], s['mu']
for k, y, e, tail, cap in [
    (Q(5,3), Q(500,37), '.070906201', '.005250494', '.075281665'),
    (Q('1.673'), Q(500,37), '.073792620', '.005250494', '.078201337'),
    (Q(2), Q(20), '.047799913', '.059145167', '.116803199'),
]:
    err = s['errors'](k, y)[1]
    h = s['H'][y, True][1]
    cost = err + (k-Q(1,2)-mu)*h
    assert err < Q(e) and h < Q(tail) and cost < Q(cap)
    if k == Q(5,3):
        assert err + (k-mu)*h < Q('.077907')
    print(k, y, s['fmt'](err), s['fmt'](h), s['fmt'](cost))
PY
```

## 5. Alternative proof for $1/3<\theta<1$

The following independent argument for the prime replacement uses [Matomäki, Radziwiłł, Shao, Tao and Teräväinen, *Higher uniformity of arithmetic functions in short intervals II. Almost all intervals*, Theorem 1.1(ii) and (1.1)](https://link.springer.com/article/10.1007/s00222-026-01408-6). Their approximant is $\rho_Y$ defined as $\rho$ with $R_Y=\exp((\log Y)^{1/10})$ at dyadic scale $Y$. Use this approximant on each dyad. Formula (5) holds after summing these dyads, by the same argument with $R_Y$ in place of $R$. For detailed error control, on each dyad the two tail bounds are $O(L^{1/10}(Y\log R_Y/L+R_Y+Y/\sqrt L+P/L))$. There are $O_C(\log L)$ retained dyads, so their summed cost remains $o(P)$, and so do the summed rounding errors.

Take a retained dyad $Y<i\le2Y$. The theorem applies with $Y^{1/3+\epsilon}\le H\le Y^{1-\epsilon}$ for fixed sufficiently small $\epsilon>0$ because $P/L^{C+5}\le Y\le P$. Its nilsequence test includes the additive phase $e(\alpha i)$ by taking the circle, a fixed Lipschitz character and a linear polynomial sequence. The supremum includes all real $\alpha$ at once. In particular it is not necessary to fit an additive phase by a function $i^{\mathrm i t}$. The theorem gives
$$
 \sup_\alpha \left|\sum_{x<i\le x+H}(\Lambda(i)-\rho_Y(i))e(\alpha i)\right|
       \ll_D H L^{-D}
$$
outside a set of $x\in[Y,2Y]$ of measure $O_D(YL^{-D})$, for arbitrary $D>0$.

Partition the dyad into blocks of length $H$ with an initial offset chosen uniformly in $[0,H)$. The expected number of exceptional complete blocks is at most $O_D(YL^{-D}/H)$ by integration over the offset, so fix a partition meeting this bound. The two incomplete end blocks have at most $2H+2$ integers in total. On each complete block $U$ test the convolution by any coefficients of modulus at most one on $I$. By Fourier inversion and Cauchy the result in absolute value is bounded by
$$
 \sup_\alpha\left|\sum_{i\in U}(\Lambda(i)-\rho_Y(i))e(\alpha i)\right|
 \ \|g\mathbf1_{I-U}\|_2\sqrt H .
$$
Here $|I-U|\le2H+1$, so the last two factors are $O(H)$. Each good block costs $O_D(H^2L^{-D})$, and any other block costs $O(H^2L)$. Thus the dyad contributes $O_D(YHL^{1-D}+H^2L)$ including the ends. Sum over dyads and choose $D>C+3$. As $H/P$ decays by a power, this gives (3) with the dyadic model. The proofs of (1) and (2) now apply.

In both methods the sum over the window is essential. At a prescribed exceptional height the term $V(N)$ in (7) is still uncontrolled.
