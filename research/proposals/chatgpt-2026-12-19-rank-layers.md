# Persistent partners and internal deficiency at earlier prime ranks

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, first failure and collective deficits
- **Status** Necessary conditions proposed for independent review. No exclusion at an individual height.
- **Checks** [Directed constants](../../scripts/rank_layers_20261219.py), with the [rough-count arrays](../../scripts/signed_pair_deficits_20261219.py) and the H++ budget of the [original calculation](chatgpt-2026-12-19-original-kernel.md).

## 1. Disjoint prime index windows

Fix $0<\epsilon<1/3$, $N=P^K$ even, $5/3\le K\le2-\epsilon$, and suppose every $N-\ell$ for $\ell\le P$ an odd prime has all prime factors at most $P$. Set
$$
 \delta=\min(10^{-6},\epsilon/4),\quad A=10^6,\quad B=10^5,\quad
 n=\left\lfloor\frac{\delta\log P}{\log A}\right\rfloor .
$$
Choose an arbitrary prime $s_j$ in $[P/A^j,2P/A^j]$ for each $1\le j\le n$. Such primes exist by Bertrand. Write $s=s_j$ for a layer, $M_s=s/\log s$, $K_s=\log_s N$. Its rows are odd primes $s/B<\ell\le s$. These windows are disjoint, and $P^{1-\delta}\le s<P$.

Use the original weights $c_K$ at the **original** scale $P$ throughout, as in [deficit core](chatgpt-2026-12-19-deficit-core.md). An edge $q,r$ in layer $s$ joins distinct primes in $(\sqrt P,P^{1-2\delta})$ if $qr\mid N-\ell$ for a row of that layer. As $qr>P$, each edge has a unique label $\ell$ and cannot occur in another layer.

For the tests at $s$ put $a=2671/2000$, $m=1-a/2=.33225$, $h=K_s-1$ and define
$$
 X_{s,i}=\sum_{p\le\sqrt s}v_p(N-i)\log_s p,\qquad
 F_{s,i}=\begin{cases}
 1-aX_{s,i}, &h\le1/a,\\
 m(h-X_{s,i})/(h-1/2), &h>1/a .
 \end{cases}
$$
Here $p$ runs over primes. For $K\le1.7479$ set $x=41$, $k=10$. Otherwise use $x=k=\lceil 12/(\epsilon/4)^2\rceil$. Define
$$
 \begin{aligned}
 C_s&=\{1<i\le s:P^-(i)>s^{1/x},\ 2\le\Omega(i)\le k\},\\
 Y_{s,q}&=\frac q{M_s}\sum_{\ell\le s,\ \ell\ {\rm odd\ prime},\ q\mid N-\ell} F_{s,\ell},\\
 Z_{s,q}&=\frac q{M_s}\sum_{i\in C_s} F_{s,i}
                            (1/q-\mathbf1_{q\mid N-i}).
 \end{aligned}
$$
The least prime factor is $P^-$ and $\Omega$ counts with multiplicity. The tests use all indices through $s$. The edges use only the indicated disjoint windows.

**Proposition.** For each applicable line below and sufficiently large $P$, there is a family of more than $\kappa n$ surviving layers. Each has a nonempty vertex set $H_s$ and a set of retained edges, with weight sum $T_s$ and weighted degrees $D_s(q)$. Write $u_s=\sum_{q\in H_s}1/q$. Then
$$
 \begin{aligned}
 &Y_{s,q}>\lambda,\qquad Z_{s,q}>\lambda-m,\qquad
   D_s(q)>\lambda M_s/q &&(q\in H_s),\\
 &T_s/M_s>\lambda u_s+b,\qquad u_s>u_0 .
 \end{aligned}                                                     \tag{1}
$$
Every vertex of the union belongs to at least $\theta n$ surviving vertex sets. In particular each of its appearances has more than $\lambda P^\delta/\log P$ partners, all distinct across appearances.

| Original $K$ | $\lambda$ | $u_0$ | $b$ | $\theta$ | $\kappa$ |
|---|---:|---:|---:|---:|---:|
| $[5/3,1.68]$ | .42 | .055 | .00004 | .000005 | .000017 |
| $(1.68,1.7479]$ | .42 | .024 | .00004 | .000005 | .000017 |
| $(1.7479,2-\epsilon]$ | .42 | .005 | .030 | .001 | .001 |
| $(1.7479,2-\epsilon]$ | .47 | .0005 | .003 | .0002 | .001 |

The last two assertions allow different choices. If an edge label is called retained when it labels at least one retained edge, the following also hold within **each** surviving layer, with $\alpha=.000005$.

1. Every positive divisor $d\le P^{1-2\delta}$ present on a retained complement divides at least $\alpha M_s/(d\log P)$ retained complements. Every prime power on any retained complement is in this range. Thus each retained label is internally deficient even within its own window.
2. For every retained edge with $N-\ell=dqr$, the same cofactor $d$ occurs on at least $\alpha M_s/(d\log P)\ge\alpha P^{3\delta}/(\log P)^2$ retained edges, on different rows.

In the [Lean setup](../../Goldbach/WilliamsonMurII.lean) a bad family has the required restricted support. If $P$ is a first failing rank at this same $N$, every prime rank $P^{1-\delta}\le s<P$ has an owner $i\le s$ with a prime factor $r\in[s,P)$ of $N-i$, by the [rank chain](../../Goldbach/WilliamsonMurIIBridge.lean). This includes the stronger global first failure. There are fewer than $.000079M_s$ such owners at each $s$ by §2. None of these owners can be a retained edge label in **any** layer, since $r$ is larger than every permitted vertex and $rqr'>P^{2-\delta}>N$ for any two vertices $q,r'$. Existence of the owners uses minimality, while (1) holds under restricted support alone.

## 2. The prime factors above a smaller cutoff

Uniformly for $P^{1-\delta}\le s<P$,
$$
 \frac1{M_s}\sum_{s\le q\le P}
   \#\{\ell\le s:\ell\ {\rm odd\ prime},\ q\mid N-\ell\}
   \le\frac{2}{.16^2}\left(\frac{\log P}{\log s}-1\right)+o(1)
   <.000079,                                                       \tag{2}
$$
where $q$ runs over primes. Here is the extension of the terminal dyads in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3. On each dyad $q\asymp Q$, $s\le Q\le P$, majorize by smooth nonnegative weights $V_1(q/Q)V_2((N-bq)/s)$ on integers $q,b$, with $V_1\ge1$ on $[1,2]$, $V_2\ge1$ on $[0,1]$, compactly supported with $V_1$ supported away from zero. Use the Selberg square with cutoff $Z=s^{.16}$ on $q(N-bq)$. Indices $\ell\le Z$ cost $o(M_s)$ in total as each has at most one such prime factor of its complement. The main mass before the sieve is
$$
                     s\int V_1(x)\,\frac{dx}x\int V_2 ,
$$
whose constant approaches $\log2$. At each prime $p$ the forbidden density is $1-(1-1/p)^2$ even when $p\mid N$. The Selberg denominator is at least $\sum_{j<Z}\tau(j)/j\ge(\log Z)^2/2+O(\log Z)$ by grouping integers by their radical, where $\tau$ counts divisors.

To verify the larger cutoff, take squarefree $d\le Z^2$ and apply Poisson in both variables as in the terminal calculation. Write $j,k$ for the two dual frequencies. The zero mode gives exactly the stated density, and terms with $k=0$, $j\ne0$ are negligible. Truncate at $0<|k|\le s^{.001}dQ/s$. Then $T=N|k|/(dQ)\gg s^{.34}$ and $T/Q\ll s^{.001}$. Only $|j|\asymp Td/Q$ can be stationary. The same second derivative bound and finite transform Parseval estimate give per $k$
$$
 \ll s^{1+o(1)}\sqrt{\frac{(d,k)}{dQ}}\sqrt{1+T/Q}.
$$
The derivatives of the Fourier transform on the fixed support are bounded there by rapid decay. Sum $(d,k)^{1/2}$ up to the truncation by divisor expansion. Even including the divisor-bounded sieve coefficients, the total error is
$$
   \ll s^{.0015+o(1)}\sqrt Q\, Z^3\ll s^{.983}.
$$
Thus each dyad costs at most $(2\log2/.16^2+o(1))s/(\log s)^2$ after the smooth excess tends to zero. The final partial dyad can be covered by a full one. Summing gives (2).

## 3. Transfer and row charges at the smaller scale

We have $5/3\le K_s\le 2-\epsilon/2$. At fixed $s$ temporarily consider all moduli in $(\sqrt s,s)$. Write $F_{s,i}=A_0-A_1 X_{s,i}$. In both branches
$$
 A_0\le1,\qquad 0<A_1\le a,\qquad A_0-A_1/2=m,\qquad
 F_{s,i}\ge A_1(h-X_{s,i}).
$$
The [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md) estimates (3) and (4) hold for the fixed cutoff $1/x$ at scale $s$ by their proofs. The levels $d_1=(3-K_s)/6$, $d_2=1-K_s/2$ satisfy $d_1x\ge d_2x>2$. With the notation of those estimates, for any set $Q$ of the temporary moduli,
$$
 \begin{aligned}
 \sum_{q\in Q}\frac{Y_{s,q}-m-Z_{s,q}}q&\le E_s+o(1),\\
 E_s&=\log2\left(U-R(x)+(a/2)(R(x)-D)+mV\right)
                          +a V/(4K_s-2),                          \tag{3}\\
 U&=C(d_1x)/d_1,\qquad D=E(d_2x)/d_2,\qquad V=\sum_{j>k}R_j(x).
 \end{aligned}
$$
Indeed combine the upper rough count and lower small log mass with $A_0,A_1$. Both gaps are nonnegative. On any negative tail term there is at most one large prime divisor and $-F_{s,i}\le aX_{s,i}/(2K_s-1)$ as in §2 of deficit core. This gives the stated tail cost.

For $K>1.7479$ one has $V=0$. Write $\nu=\epsilon/4$, so $d_1,d_2\ge\nu$. For either $d$ the upper minus lower sieve gap is $2\rho(dx-1)/d$, with $\rho$ the Dickman function, as in [marked indices](chatgpt-2026-12-19-marked-indices.md) §3. Each corresponding gap to the reference in (3) is at most this large. For $j=\lfloor dx-1\rfloor\ge10/\nu$ use $\rho(j)\le1/j!$ by $j\rho(j)=\int_{j-1}^j\rho(t)\,dt$ and induction. The gap is at most $2\nu^3/(10\cdot9\cdot8\cdot7)$ by using just four factors. Thus $E_s<.000001$.

For a vertex set $G$ on the temporary moduli consider the full graph through $s$ at weights $c_{K_s}$ and let $w(t)=(1-a(K_s-t))_+$. On a row whose complement has all prime factors below $s$ and no repeated factor above $\sqrt s$, write $J$ for the large factors and $b_\ell=|J\setminus G|$. Then
$$
 F_{s,\ell}-\sum_{q\in J}w(\log_s q)
    \le b_\ell F_{s,\ell}
       +\sum_{\{q,r\}\subseteq J\cap G}c_{K_s}(\log_s q,\log_s r)+o(1).
                                                                    \tag{4}
$$
For the first branch this is the row argument of deficit core. For $h>1/a$, $w=0$, and a row with at most one factor in $J$ has $F_{s,\ell}\le o(1)$. When the single factor is missing from $G$ its term on the right equals $F_{s,\ell}$. On multi-factor rows $F_{s,\ell}>0$, so one missing endpoint suffices. With two retained factors it suffices to verify
$$
             m(h-X)/(h-1/2)\le\max(1/3,1-aX)\qquad(0\le X\le h)
$$
since the exact small log differs from $K_s-\log_s q-\log_s r$ by $o(1)$. At $h=1/a$ the left side equals $1-aX$. For $h\ge1/a$ it decreases in $h$ for $X\le1/2$, and is at most $m<1/3$ for $X\ge1/2$. Three retained factors contribute at least one. This proves (4). Rows with a factor $\ge s$ cost at most one each as an additional error, because $b_\ell F_{s,\ell}$ is nonnegative if $b_\ell=0$ or $F_{s,\ell}\ge0$, and there cannot be two other large factors when such a factor is present and $F_{s,\ell}<0$. Indeed one other large factor already forces $X_{s,\ell}<h$. Repeated large prime factors cost $o(M_s)$ by semiprime indices §2.

The single charges have mean cost bounded above by
$$
 W(K_s)=\int_{1/2}^1 w(t)\frac{12}{5-K_s-2t}\frac{dt}t
$$
up to $o(1)$ by [unweighted prime pairs](chatgpt-2026-12-19-unweighted-prime-pairs.md) §2. The integrand decreases on its positive support with $K_s$ since $a(5-3t)>1$. For $z=K_s-1/a<1$ one also has $W(K_s)\le 6a(1-z)^2/((3-K_s)z)$ by integrating the numerator and bounding both denominator factors separately. For $z\ge1$ it vanishes.

Let $G$ contain exactly the temporary primes passing $Y_{s,q}>\lambda$ and $Z_{s,q}>\lambda-m$. For the moduli outside $G$ first price those failing the $Y$ condition by $\lambda$, then use (3) once for the rest. Summing (4), using the prime reference $m+o(1)$ and charging (2) separately, gives the lower bound
$$
        m-W(K_s)-E_s-\lambda\log2-.000079-o(1)                    \tag{5}
$$
for the full edge weight divided by $M_s$ minus $\lambda\sum_{q\in G}1/q$. When $K\le1.7479$, the checker bounds $m-W(K_s)-E_s-.42\log2$ below by $.000231$. It splits at $K_s=1.680002,1.70,1.748$, using the left endpoint for $W$ and the right endpoint for the sieve gaps. The first single-charge bound uses $.70779636-a/2$ from the original kernel calculation. The sieve ratios $C(y)/y,E(y)/y$ are evaluated at the preceding mesh point by their monotonicities. For $K>1.7479$ use $W(K_s)<.000006$.

## 4. Restricting the windows and endpoints

For any subset $Q$ of the temporary moduli, the sum of the prime row counts in the classes of $N$, divided by $M_s$, is bounded above by
$$
                         12\sum_{q\in Q}1/q+o(1).                  \tag{6}
$$
Up to $s^{.8}$ this follows from Brun–Titchmarsh, treating the bounded number of $q\mid N$ individually. Above this point apply the second bound of unweighted prime pairs (1) with the bounded multiplier $1/t$, by integration over its level sets, and use $12/(5-K_s-2t)\le12$.

Remove all edges with an endpoint outside $(\sqrt P,P^{1-2\delta})$. Each row carries total pair mass at most one, since on a three-factor row each pair has weight $1/3$. By (6) the upper strip costs at most $12\log(1/(1-2\delta))+o(1)$ in normalized units. For the lower strip Brun–Titchmarsh and Mertens give at most
$$
                 \int_{1/2}^{1/(2-2\delta)}\frac{2\,dt}{t(1-t)}
                     =2\log(1/(1-2\delta)).
$$
The combined cost is below $.000029+o(1)$. Remove repeated large factors at negligible cost and restrict to $\ell>s/B$ at cost $.00001+o(1)$ by the prime number theorem. The original weights at $P$ retain at least the fraction $\log s/\log P\ge1-\delta$ of the weights at $s$. In fact if $u<v$ are exponents at $P$, $K>2/a$ prevents both single charges being positive, so
$$
    c_K(u,v)=\max(1/3,\min(1-a(K-u-v),au)).
$$
Scaling all exponents by $\log P/\log s$ decreases the first entry of the minimum and multiplies the second by this factor. Thus returning to the original scale costs at most $\delta+o(1)$ per layer. Here and below each layer is normalized by its own $M_s$.

Set $\Phi_s=T_s/M_s-\lambda u_s$ on the current graph. The resulting initial lower bounds for $\Phi_s$ are $.00011$ for the first two lines of the proposition, $.040$ for the third and $.006$ for the fourth, with strict limiting margins. All errors above are uniform in the indicated layer range. In particular an additive $o(1)$ per layer costs $o(n)$ overall.

## 5. Simultaneous deletion

Repeat the following rules until none applies, discarding isolated vertices as low-degree vertices. A retained row always means the label of a current edge. Once a layer is discarded it is taken to have potential zero.

* Drop a vertex in a layer if its degree is at most $\lambda M_s/q$ there. This cannot lower $\Phi_s$.
* If a vertex appears in fewer than $\theta n$ current layers, drop it in all those layers. This rule can trigger only once for the vertex. Group the removed vertices of this rule separately by layer and apply (6) once per layer. The sum of the losses in $\sum_s\Phi_s$ is at most $12\theta n\log2+o(n)$ since a given $1/q$ occurs fewer than $\theta n$ times. This uses total weight at most one per original row.
* In each layer remove all currently retained rows with a given divisor $d\le P^{1-2\delta}$ if their positive count is below $\alpha M_s/(d\log P)$. Separately remove all edges with a given pair cofactor $d$ if their positive count is below that threshold. Each rule for each $d$ can trigger at most once per layer, and all cofactors are at most $N/P\le P^{1-4\delta}$. Thus the combined cost is at most $2\alpha n+o(n)$ by the harmonic sum.
* Discard any layer with $\Phi_s\le b$, costing at most $bn$ in total.

All remaining prime powers on an edge row are at most $P^{1-2\delta}$. Indeed the two endpoints are in the designated range and are not repeated. All other prime powers divide the cofactor. The divisor rule therefore gives at least $\alpha P^\delta/(\log P)^2$ occurrences, eventually more than one. At each fixed cofactor, a row determines the unordered pair uniquely.

The remaining total potential exceeds $\kappa n$ by the rational checks. Since a layer has $\Phi_s\le1+o(1)$, the strict margins give the layer count. For the last two lines of the proposition use $T_s/M_s\le6u_s+o(1)$ by (6), summing degrees, to obtain the $u_0$ bounds. For the first two lines we may use the stronger comparison of §3 of deficit core, with $K_s\le K_*$, where $K_*$ is $1.680002$ or $1.748$. The pair levels from [pair values](chatgpt-2026-12-19-pair-values.md) and [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md) give
$$
 \frac{T_s}{M_s}\le
 \max\left(\frac{1-a(1-\delta)(2-K_*)}{1-11K_*/20},
                    \frac1{1-K_*/2}\right)u_s^2+o(1).
$$
Indeed when both exponents at $s$ are at most $K_s-1$, the original exponent of the cofactor is at least $(1-\delta)(2-K_*)-o(1)$, and otherwise weight one suffices. The argument with selected exponent cells and vanishing trims is exactly that of signed pair deficits §5. The coefficients are below $7.54$ and $17.2$ respectively. At $u_s=0$ and $u_s=u_0$ the upper quadratic is strictly below $\lambda u_s+b$. Convexity forces $u_s>u_0$.

All these conditions concern a single height and the same large prime endpoints across many windows. The partners and the surviving vertex sets can change with the layer. The argument does not show that a family with these properties is impossible.

## 6. Making the same cofactors recur across distinct layers

In addition to (1) and the internal repetitions, one can impose the following requirement in the same construction. Put
$$
                z=(2-K-\delta)/3,\qquad \beta=10^{-7} z^2 .
$$
Every occurring pair cofactor $d$ occurs in at least $\beta n$ surviving layers. In particular these are a positive proportion for fixed $\epsilon$, since $\delta\le z\le1/9$. The pairs at each such cofactor are distinct across all the layers. The cofactor and each endpoint separately have many appearances, with no requirement that a particular endpoint and cofactor recur together.

To prove this add one further rule to the deletion process in §5. Delete all edges with a given pair cofactor $d$ if it occurs in fewer than $\beta n$ current layers. The rule can trigger only once per cofactor. To bound its total cost across layers, group its deleted edges by layer. For a layer $s$ and an arbitrary set $\mathcal D_s$ of selected cofactors one has
$$
 \frac1{M_s}\#\{(\ell,q,r):\ell\le s\ {\rm odd\ prime},\
  \sqrt P<q<r<P\ {\rm prime},\ N-\ell=dqr,\ d\in\mathcal D_s\}
 \le\frac4{z^2}\sum_{\substack{d\in\mathcal D_s\\(d,N)=1}}
       \frac{\mathfrak S(Nd)}{d\log P}+o(1),                       \tag{7}
$$
where for even $D$
$$
 \mathfrak S(D)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
               \prod_{\substack{p\mid D\\p>2}}\frac{p-1}{p-2}.
$$
Only $d\le P^{K-1}$ can occur. Edges with $(d,N)>1$ have $\ell\mid N$ and contribute $O(\log N)$ in all, by bounded pair multiplicity. Rows $\ell\le Z=P^z$ are negligible as well. For each remaining $d$ the integer $v=qr$ ranges over an interval of length $s/d\ge P^{3z}$. Sift $v(N-dv)$ below $Z$. The forbidden density modulo a prime $p$ is $g(p)=2/p$ for $p\nmid D=Nd$ and $1/p$ for $p\mid D$. Use the [Selberg square](chatgpt-2026-12-19-cofactor-cdf.md) §1 with this density. Its denominator satisfies
$$
 \begin{aligned}
 G(Z)&=\sum_{j<Z}\mu_{\rm Mob}^2(j)\prod_{p\mid j}\frac{g(p)}{1-g(p)}
 \ge \sum_{\substack{ab<Z\\(a,D)=1}}\frac1{ab}\\
 &\ge\frac{\varphi(D)}D\sum_{ab<Z}\frac1{ab}
 \ge\frac{(1-o(1))(\log Z)^2}{4\mathfrak S(D)} .
 \end{aligned}
$$
Here $\mu_{\rm Mob}$ is the Möbius function. For the first inequality group by the radical of $ab$, using $2/(p-2)\ge(1-1/p)^{-2}-1$ away from $D$. For the second separate from $a$ its factors over primes dividing $D$ and extend that part to the full geometric sums. Finally $\mathfrak S(D)\varphi(D)/D$ equals the product of $1-1/(p-1)^2$ over odd primes outside $D$, at least $\prod_{j\ge2}(1-j^{-2})=1/2$. The divisor errors for one $d$ are bounded by $Z^2P^{o(1)}$ using at most $2^{\omega(j)}$ residues at a squarefree sieve modulus $j\le Z^2$ and the divisor-bounded sieve coefficients. Even summed over all $d$ their total is $O(P^{K-1+2z+o(1)})=o(M_s)$. The main term $(s/d)/G(Z)$ gives (7) since $\log s\le\log P$.

Apply (7) once per layer for this extra deletion rule. Each reciprocal cofactor weight occurs fewer than $\beta n$ times. The uniform mean formula (4) of [cofactor CDF](chatgpt-2026-12-19-cofactor-cdf.md) gives
$$
 \sum_{d\le P^{K-1},\ (d,N)=1}\frac{\mathfrak S(Nd)}{d\log P}
                  \le1+o(1).
$$
The added cost is thus at most $(4\cdot10^{-7}+o(1))n$. The same $\kappa$ bounds in §1 remain valid. All failure-of-closure caveats of §5 still apply.
