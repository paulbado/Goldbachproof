# The original weighted pair sum on a prescribed progression

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Lean** [Branch build and axiom reports](https://github.com/paulbado/Goldbachproof/actions/runs/50501569112) for the finite lemmas specified below.
- **Task ID** Issue #1, Wall II, original weighted pair incidence
- **Status** Proposed analytical estimates for independent review. The bound at an individual exceptional height remains open.
- **Inputs** [All moduli](chatgpt-2026-12-19-all-moduli.md) §§1 and 5, [original kernel](chatgpt-2026-12-19-original-kernel.md) for the integration formula, [equal products](chatgpt-2026-12-19-balanced-rows.md) for §5 below.
- **Checks** [Exact rational interval certificate](../../scripts/original_progression_20261219.py)

**Main result (§6).** The original inequality with constant $2.27$ holds outside $Bp^{-.020\epsilon+o(1)}$ quotients per dyad and fixed predecessor and residue. In the critical band through $P^{1.68}$ this improves to $Bp^{-.052+o(1)}$. With multiplier $1.99$ the critical bound is $Bp^{-.024+o(1)}$. The proof does not assume that all rows are smooth. Section 1 first gives simpler preliminary rates. The deterministic obstruction in §5 and §6.3 also applies inside the exceptional set.

The [finite row inequalities](../../Goldbach/WilliamsonPairCharge.lean) use the two slopes of §2, including the residual charge in §6.1. The analytic and numerical estimates in this note are separate from Lean.

See [common pair errors](chatgpt-2026-12-19-common-pair-errors.md) for the simultaneous implication at a single height with large pair sum.

## 1. A bound on the requested statistic

Let $p$ be a large prime, $P$ its successor, $1\le u_0\le p$ any prescribed integer including $u_0=3$, and $N=pb+u_0$ even. Write $K=\log_P N$, $M=P/\log P$, and retain exactly $a=2671/2000$,
$$
 w(t)=(1-a(K-t))_+,\qquad
 c(t,v)=\max(1/3,1-a(K-t-v)-w(t)-w(v)).
$$
Write $T$ for the sum of $c(\log_P q,\log_P r)$ over primes $\ell\le P$ and distinct primes $\sqrt P<q<r<P$ with $qr\mid N-\ell$. Let $J_c$ be the integral of $c(t,v)/(tv)$ on $1/2<t<v<1$, $t+v\le K$.

For each line of the table and each dyad $B\le b<2B$, outside at most $Bp^{-\delta+o(1)}$ values of $b$, we obtain
$$
                         T < \kappa J_c(K) M .
$$
Here $0<\epsilon<1/3$ is fixed in the first two lines. The exceptional counts are uniform in $p,u_0,B$.

| Range | $\delta$ | $\kappa$ |
|---|---:|---:|
| $5/3\le K\le2-\epsilon$ | $.014\epsilon$ | $2.27$ |
| $5/3\le K\le2-\epsilon$ | $.010\epsilon$ | $2.23$ |
| $5/3\le K\le1.68$ | $.016$ | $2.27$ |
| $5/3\le K\le1.68$ | $.005$ | $1.99$ |

The preliminary last two bounds permit in total $p^{.664+o(1)}$ and $p^{.675+o(1)}$ exceptional quotients respectively at each fixed $p,u_0$. The earlier [mean over heights](chatgpt-2026-12-19-pair-mean.md) allows all the members of one such progression to be exceptional. The independent single-prime sieve in the all-moduli note gives a smaller exceptional set for **existence of a large prime factor**. Here the conclusion is about the original pair statistic itself. None of these estimates excludes an isolated quotient.

**Real cutoffs.** These estimates also hold for a real $P$ with $p$ the largest prime strictly below $P$. Indeed $p<P\le p_+$ with $p_+$ the next prime. Then $P/p=1+o(1)$ by the prime number theorem and the tests on congruences through $D$ below depend only on $p,N$ for a fixed choice of $\delta$. The only possible extra prime index beyond $p$ is $P$ itself when prime. The changes of cutoffs, weights and normalizations in the proof are uniform throughout this interval. For each line a single exceptional set suffices throughout it, restricting the conclusions to heights satisfying that line's hypotheses.

## 2. A pointwise upper bound with a mixed negative term

Set $L=\log p$, $\theta=1-\delta$, $D=p^\theta$ and $I=\{i\le p:i\text{ odd prime}\}$. In the upper bound use $t_q=\log_p q$ for primes $q$ in $(\sqrt p,p]$. Replacing $\log_P$ by $\log_p$ inside the weights costs $o(M)$ since each row contains at most three distinct primes above $\sqrt p$ and the weights are uniformly Lipschitz. The two omitted indices $2,P$ cost $O(1)$. Extending the lower prime cutoff to $\sqrt p$ increases the sum. Retain $K=\log_P N$ throughout, so $\log_p(N-i)\le K+O(1/L)$ by Bertrand's postulate.

Put
$$
 x=K/2-1/(3a),\qquad g(t)=\max\{1/6,\ 1/2+a(t-K/2)-w(t)\}.
$$
Use the following two choices of $d(t)$ below.
$$
 d(t)=\begin{cases}
 (1/3-g(t))_+/t &\text{in the first two lines},\\
 1/(6\min(t,x)) &\text{in the last two lines}.
 \end{cases}
$$
Both are nonincreasing, $0\le d\le1/3$, and on $[1/2,1]$ they satisfy
$$
              g(t)-td(t)\ge0,\qquad g(t)+td(t)\ge1/3.           \tag{1}
$$
Indeed $g=1/6$ up to $x$, then has slope $a$, then is constant if $w>0$. In the second choice, $g(t)\ge t/(6x)$ on $t\ge x$ by the slope comparison and $g(1)>1/2$ on the relevant band. The first choice follows directly from $g\ge1/6$.

For $q\mid N-i$ in this range define
$$
 Z_q(i)=\sum_{s\le D/q,\ s\ {\rm prime},\ (s,N)=1,\ s\mid N-i}\log_p s,
 \qquad
 H_q(i)=g(t_q)+d(t_q)(K-2t_q-Z_q(i)).
$$
Each $s$ in this sum is below $\sqrt p$. If the large primes on the row have sizes $t_1,\ldots,t_m$, then $Z_q(i)\le K-\sum_j t_j+O(1/L)$. This only uses distinct divisors. Repeated factors cause no loss. Each $H_q(i)$ is nonnegative up to $O(1/L)$ by (1).

**Claim.** The sum of the pair weights on a row is at most $\sum_q H_q(i)+O(1/L)$.

For two sizes $t,v$, summing gives a lower bound, up to $O(1/L)$, of
$$
   g(t)+g(v)+(d(t)-d(v))(v-t)\ge g(t)+g(v)\ge c(t,v).
$$
For three sizes each pair has $K-t-v\ge 1/2-O(1/L)$. Since $1-a/2<1/3$, all three weights are $1/3$ for large $p$. The lower bound for the sum of the three scores is
$$
   \sum_j(g(t_j)+t_jd(t_j))+
         \sum_{j<k}(d(t_j)-d(t_k))(t_k-t_j)-O(1/L)\ge1-O(1/L).
$$
This proves the claim, including zero or one factor by nonnegativity.

## 3. Applying the all-moduli estimate

Use estimate (1) of the all-moduli note with $A=20$ and the indicated $\delta$. All dyads meeting our band satisfy $p^{2/3}/4\le B\le4p$. For $q\le D$ the score uses only moduli $q$ and $qs\le D$, with $q>\sqrt p$ and $s<\sqrt p$. Thus each modulus occurs at most once. Omit the $O(L)$ indices $i\mid N$, where primality might force a non-reduced class, at cost $o(M)$. For $(q,N)=1$ we can extend sums back to all $I$ at the same cost since the sum of all absolute contributions on a row is bounded. The mean score through $D$, normalized by $M$, is
$$
       \int_{1/2}^{\theta}\big(g(t)+d(t)(K-\theta-t)\big)\frac{dt}t+o(1).
                                                                    \tag{2}
$$
Indeed replacing the counts by $|I|/\varphi(q)$ and $|I|/\varphi(qs)$ costs $o(M)$ by the summed discrepancy. The expected inner log mass is
$$
       \frac1L\sum_{s\le D/q,\ s\ {\rm prime},\ (s,N)=1}
                   \frac{\log s}{s-1}=\theta-t_q+o(1)
$$
uniformly by Mertens. Omitting primes of $N$ costs $O(\log L/L)$ by splitting at $L^2$ and using $\log N=O(L)$. The outer sum follows by prime reciprocal summation and bounded variation. All statements are uniform in the varying $K$.

On $q>D$ we have $Z_q=0$. In the first two lines $d=0$ there since $K/2-1/(6a)<.88$ and $\theta\ge.984$. In the last two lines $d=1/(6x)$. Hence the score is at most
$$
 C(K)=\begin{cases}
        g(1)&\text{in the first two lines},\\
        g(1)-(2\theta-K)/(6x)&\text{in the last two lines}.
       \end{cases}
$$
Write $\delta=\alpha\epsilon$, using $\epsilon=.32$ in the last two lines. The unweighted incidence count on $q>D$ divided by $M$ is at most
$$
  2\int_{K'-1}^{K'-\theta}\frac{dt}{\theta-t}+o(1)
  \le 2\log\frac{1-\alpha}{1-2\alpha}+o(1),\qquad K'=\log_p N.
$$
This is (6)–(7) in §5 of the all-moduli note summed over $k=(N-i)/q$ with weight one. There $\theta-\log_p k\ge(1-2\alpha)\epsilon-o(1)$, and the same reciprocal singular-factor mean and weighted discrepancy bound apply.

Set
$$
 F(K)=\int_{1/2}^1\big(g(t)+d(t)(K-1-t)\big)\frac{dt}t .
$$
The integrand before division by $t$ is at least $.49$ on $[\theta,1]$. In the first two lines use $g(1)\ge1/2$ and $a\delta\le a(.014/3)$. In the last two use $g_{5/3}(1)-a(.016)-(2-5/3)/(6x_{5/3})>.49$, where the subscripts specify $K$. Since $\int_{1/2}^1d(t)\,dt/t\le(\log2)/3<.232$, (2) gives
$$
       \frac{T}{M}\le F(K)-.258\delta+
                    2 C(K)\log\frac{1-\alpha}{1-2\alpha}+o(1).       \tag{3}
$$

## 4. Rational verification

The script gives the following lower margins for $\kappa J_c(K)$ minus the explicit part of (3). In the full band it drops the favorable term $-.258\delta$.

| $\alpha$ | $\kappa$ | Margin above |
|---:|---:|---:|
| $.014$ | $2.27$ | $.00099$ |
| $.010$ | $2.23$ | $.00120$ |
| $.050$ through $1.68$ | $2.27$ | $.00041$ |
| $1/64$ through $1.68$ | $1.99$ | $.00219$ |

Here are details of the enclosures. For $1\le v\le2$, the series for $\log v$ in $z=(v-1)/(v+1)$ ending at $2z^{25}/25$ has error below $10^{-13}$. Lower rounding to units of $10^{-13}$ and adding two such units gives an upper enclosure. For $F$ integrate in the form $a_0+a_1/t+a_2/t^2$ on each piece split at $x$, $K/2-1/(6a)$ when needed, and $\min(1,K-1/a)$. The logarithm is rounded according to the sign of $a_1$.

For the integral $J_c$ use the original-kernel density
$$
 G(s)=\begin{cases}\log(2s-1)/s&1\le s\le3/2,\\
             -\log(s-1)/s&3/2\le s\le2.\end{cases}
$$
Integrate $G(s)\max(1/3,1-a(K-s))$ from 1 to $K$. The grid size $h=1/6000$ aligns with $3/2$ and the test endpoints $K$. On each cell choose the larger branch at the midpoint. It is a lower bound for the maximum everywhere on that cell. Each product has second derivative bounded by 20 as in the original-kernel calculation. The global midpoint error is at most $20h^2/24+4\cdot10^{-13}$ including rounding. The correction to subtract vanishes if $B_*=K-1/a\ge1$. Otherwise $Y=1-B_*$ and concavity of the logarithm give the upper bound
$$
 \int_{B_*}^1 \frac{a(t-B_*)}{t}\log(2(K-t))\,dt
 \le \frac a{B_*}\left(\frac{Y^2}2\log(2/a)-\frac{aY^3}3\right).
$$

To cover each $K$ interval from its left endpoint, $g$ is $a/2$-Lipschitz in $K$ and $d$ is $a$-Lipschitz for either choice. Hence $F$ has Lipschitz constant at most $(a+1/3)\log2<1.16$ since $|K-1-t|\le1/2$. The growing pair domain and the lower slope $-a$ of $c$ give $J_c(K+h)\ge J_c(K)-.33 h$, also with any shorter step. Use $g(1)+ah/2$ as the upper bound on the first cap, and the right endpoint for the second cap which increases on the critical interval. The rational check uses all such intervals.

## 5. A pointwise obstruction on two disjoint halves

The pointwise upper bound can be used without assuming the distribution estimate at $N$. Fix one of the lines of §1. Define coefficients $a_m$ by the following additions, starting from zero. Only use moduli coprime to $N$.

1. For $\sqrt p<q\le D$ prime, add $g(t_q)+d(t_q)(K-2t_q)$ to $a_q$. For each prime $s\le D/q$, add $-d(t_q)\log_p s$ to $a_{qs}$.
2. For $(N-p)/p\le k\le N/D$ with $(k,N)=1$, use the Selberg coefficients $\lambda_{k,j}$ from (6) of the all-moduli note, supported on squarefree $j\le\sqrt{D/k}$ coprime to $N$. For each two supported divisors $j,l$ add $C(K)\lambda_{k,j}\lambda_{k,l}$ to $a_{k[j,l]}$, with brackets denoting least common multiple.

All supported moduli are **strictly above $\sqrt p$** and at most $D$. For any $U\subseteq I$ write $m_s(U)=\#\{i\in U:s\mid N-i\}$ and $T_U$ for the original weighted pair sum restricted to indices in $U$. The pointwise comparison of §2, together with the upper square at the top, gives
$$
 T_U\le\sum_m a_m m_m(U)+o(M),\qquad
 \sum_m\frac{a_m}{\varphi(m)}\le\kappa J_c(K)-.0004+o(1).
$$
For the first bound discard $i\mid N$ at cost $o(M)$ and then extend the nonnegative squares and the low scores to all of $U$, using the $O(1/L)$ tolerance for the latter. For the second use only the reference calculations of §§3–4. Neither bound uses an exceptional-set assertion.

Take disjoint $S_1,S_2\subseteq I$ with identical counts for all integer labels through $D$ maximizing their union. By the finite capacity argument in the equal-products note they have equal sizes and omit $O(D\log p)=o(M)$ rows. If the restricted-support hypothesis holds one may also include every actual prime power as a label and still omit only $o(M)$ rows by §3 of that note. In that case both products are equal and all retained rows are deficient.

If $T\ge\kappa J_c(K)M$ then $T_{S_1\cup S_2}\ge\kappa J_c(K)M-o(M)$ by bounded multiplicity. Consequently, for both $j=1,2$ the **same** signed sum satisfies
$$
        \sum_m a_m\left(m_m(S_j)-\frac{|S_j|}{\varphi(m)}\right)
                  >.0003\,|S_j|
$$
for sufficiently large $p$. The sign refers to the total, since the mixed moduli have negative contributions in step 1. By the same four choices per prime power as in the all-moduli calculation, $|a_m|\ll\tau(m)^2$. Weighted Cauchy as in §4 of the equal-products note gives total absolute discrepancy $\gg p/L^{19}$ in each half. The moduli with relative discrepancy at most $L^{-22}$ contribute $O(p/L^{21})$ in total, and each modulus contributes $O(\sqrt p L)$ or less since $m>\sqrt p$. Thus at least $\sqrt p/L^{21}$ common moduli have relative discrepancy above $L^{-22}$. Excluding this signed excess at a single exceptional height remains open.

## 6. A smaller exceptional set by requiring a second prime in the cofactor

The following refinement replaces the four rates of §1 in the same order. It also makes the moduli in step 2 of §5 more specific. Every one of them now has a prime divisor above $\sqrt p$.

| Range | $\delta$ | $\kappa$ | Checked margin above |
|---|---:|---:|---:|
| $5/3\le K\le2-\epsilon$ | $.020\epsilon$ | $2.27$ | $.00100$ |
| $5/3\le K\le2-\epsilon$ | $.015\epsilon$ | $2.23$ | $.00071$ |
| $5/3\le K\le1.68$ | $.052$ | $2.27$ | $.00175$ |
| $5/3\le K\le1.68$ | $.024$ | $1.99$ | $.00113$ |

In particular, through $P^{1.68}$ the total number of exceptional quotients at fixed $p,u_0$ is at most $p^{.628+o(1)}$ for the original multiplier $2.27$ and at most $p^{.656+o(1)}$ for $1.99$. We use exactly the same all-moduli theorem, now at the lower cutoff $D=p^{1-\delta}$ with these new values of $\delta$.

### 6.1. A necessary factor of the cofactor

If $q>D$ and $q\mid N-i$, the integer $k=(N-i)/q$ satisfies
$$
 (N-p)/p\le k\le N/D\le p^{1-\epsilon+\delta+o(1)}<p.
$$
Here $\epsilon=.32$ in the critical band. A row contributing a pair must have a prime $r>\sqrt p$ dividing $k$. It is unique and $r\le k<D$ since $2\delta<\epsilon$. Thus a high prime can occur in just one pair on that row. If no such $r$ exists, the low scores already suffice. In the upper square of §3 keep only $k$ with a prime divisor $r>\sqrt p$. In the full band retain the constant weight $g(1)$ on these $k$.

In the critical band one can also reduce the charge for each such $k$. Write $v=\log_p r$, $t=K-\log_p k$, so $\log_p q=t+O(1/L)$ and $\theta-O(1/L)\le t\le1+O(1/L)$. Since $\theta\ge .948>1.68-1/a$, the large factor is in the region $w>0$, while $v\le K-\theta+O(1/L)<5/3-1/a$. Consequently $c(\log_p q,v)=av$. The low score at $r$ is at least $g(v)+d(v)(t-v)-O(1/L)$. In place of the constant cap use
$$
 F_K(t,v)=av-g(v)-d(v)(t-v)
  =\begin{cases}
    av-t/(6v),&1/2\le v\le x,\\
    (aK-1)/2-(t-v)/(6x),&x\le v\le K-t .
   \end{cases}                                                  \tag{4}
$$
Both branches are positive on the required ranges, including small perturbations of the endpoints. For example the first is at least $a/2-1/3-o(1)>0$ and the second agrees at $x$ and is increasing in $v$. The positive charge applies to the Selberg square with this particular $k$. For the full band write $F_K(t,v)=g(1)$ in the next calculation.

### 6.2. The reference sum after restricting the cofactor

For $y\le p$ and $y\ge1$ the singular factors in the all-moduli calculation satisfy
$$
 \sum_{m\le y,\ (m,N)=1}\frac{\mathfrak S(Nm)}m
                  =\log y+O((\log L)^C) .                       \tag{5}
$$
Indeed inclusion-exclusion gives
$$
 \sum_{j\le y,\ (j,N)=1}\frac1j=\frac{\varphi(N)}N\log y
           +O\left(\sum_{e\mid N}\frac{1+\log e}{e}\right).
$$
For divisors $e>y$ the missing contribution is bounded using $\log e\ge\log y$. The error is $O((\log L)^C)$ by multiplying the local factors, using Mertens up to $L^2$ and $\log N=O(L)$ above it. Now use the expansion $\mathfrak S(Nm)=\mathfrak S(N)\sum_{d\mid m}v_*(d)$ from [the fixed-owner note](chatgpt-2026-12-19-owner-progression.md) §6, where $v_*(d)=\prod_{s\mid d}1/(s-2)$ over primes on odd squarefree $d$ and is zero elsewhere. We have $\sum_d v_*(d)(1+\log d)/d<\infty$ and $\mathfrak S(N)\ll(\log L)^C$. The coefficient of $\log y$ is exactly one by the local identity there. This proves (5), also for a lower endpoint near 1.

From (6)–(7) of the all-moduli note the normalized reference for the upper square is
$$
 \frac{2}L\sum_{\substack{(N-p)/p\le k\le N/D,\ (k,N)=1\\
                               r\mid k,\ r>\sqrt p\ {\rm prime}}}
    \frac{\mathfrak S(Nk)}{k}\frac{F_K(K-\log_p k,\log_p r)}
                                   {\theta-\log_p k}+o(1).
$$
Write $k=mr$. Since $m<\sqrt p<r$ and $r\nmid N$,
$\mathfrak S(Nk)=\mathfrak S(Nm)(1+O(p^{-1/2}))$. The coprimality condition on $r$ can then be dropped at negligible cost by the reciprocal sum of the large primes of $N$. By (5), the measure having mass $\mathfrak S(Nm)/(mL)$ at $\log_p m$ for $(m,N)=1$ tends to Lebesgue measure on $[0,1]$. Mertens gives the measure $dv/v$ on $[1/2,1]$ from the weights $1/r$ at $v=\log_p r$. Apply their product to the rectangle cut by
$$
         K-1\le\log_p m+v\le K-\theta
$$
and change variable to $t=K-\log_p m-v$. Endpoints move by $O(1/L)$ in passing to this domain. The weights are uniformly bounded and piecewise Lipschitz for fixed $\epsilon$ since $\theta-\log_p k\ge\epsilon-2\delta-o(1)>0$. Approximation by a fixed rectangular mesh followed by shrinking its width is uniform in $K$, as the boundary lines meet a set of rectangles of total area tending to zero. The resulting reference is
$$
        2\int_\theta^1\frac1{\theta-K+t}
                 \int_{1/2}^{K-t} F_K(t,v)\frac{dv}v\,dt +o(1).   \tag{6}
$$
The all-moduli error bound is unchanged since the extra weights are bounded.

### 6.3. Checking the new constants

In the full band bound the inner integral by $g(1)\log2$ since $K-\theta\le1-\epsilon+\delta<1$. In (3) multiply the logarithmic term by $\log2$ and discard the favorable $-.258\delta$. The same argument for this last term applies, since $1/2-a(.020/3)>.49$.

In the critical band use (2) and (6) directly. Split (2) at $x$ and $K-1/a$. Its Lipschitz constant in $K$ remains at most $1.16$, since $|K-\theta-v|\le1/2$ for $1/2\le v\le\theta$ here. The inner integral in (6) equals
$$
 a(x-1/2)-\frac t6(2-1/x)+\frac{K-t-x}{6x}
       +\left(\frac{aK-1}2-\frac t{6x}\right)\log\frac{K-t}x.
$$
In this band $1/2<x<K-t<K-1/a$. This integral decreases as $t$ increases by (4), and increases with $K$ since the first branch of (4) is constant in $K$, the second increases and the branches agree. The denominator $\theta-K+t$ is decreasing in $K$. Use the right endpoint of each $K$ cell to bound (6). Split $[\theta,1]$ into 32 equal parts, take the inner integral at each left endpoint, and integrate $1/(\theta-K+t)$ using the logarithm. The accompanying checker verifies the table with rational upper enclosures.

The conclusion of §5 now holds with the new values of $\delta,\kappa$ and the more restricted coefficients. In step 2 discard $k$ with no prime factor above $\sqrt p$ and replace $C(K)$ by $F_K(K-\log_p k,\log_p r)$ otherwise. Every supported modulus in both steps has the form $rj\le D$ with a unique prime $r>\sqrt p$ and $j<\sqrt p$. The mixed negative terms and the sieve coefficients still have to be controlled at a prescribed exceptional quotient.
