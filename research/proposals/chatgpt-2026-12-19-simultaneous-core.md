# One set of partners for every cofactor divisor

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary condition for independent review. Pointwise exclusion is open.
- **Checks** [Rational margins and finite deletion checks](../../scripts/simultaneous_core_20261219.py)

## 1. A simultaneous necessary condition

Assume $5/3\le K\le1.68$, $N=P^K$ even, and that every odd prime $\ell\le P$ has $P$-smooth complement $N-\ell$. Use the graph, original weights, fixed cutoff $1/41$, scores $Y^*,Z^*$ and notation of [deficit core](chatgpt-2026-12-19-deficit-core.md). Thus $M=P/\log P$, $h(H)=\sum_{q\in H}1/q$, and layer $d$ retains edges whose cofactor $(N-\ell)/(qr)$ is divisible by $d$. Write $T_{H,d}$ for its internal edge weight and $D_{H,d}(q)$ for its internal weighted degree.

**Proposition.** For each row of the table, there are positive constants $c,\eta$, a squarefree $R_0=P^{o(1)}$ with at least $c\sqrt{\log\log P}$ prime factors, and a set $\mathcal P$ of primes in $(P^\eta,P^{10^{-11}}]$ with $\sum_{p\in\mathcal P}1/p>1$. For each $p\in\mathcal P$ put $R=pR_0$. Then $R$ is squarefree, $(R,N)=1$, and there is a **single** set $H=H(p)$ of primes in $(\sqrt P,P)$ such that, simultaneously for every $d\mid R$,
$$
 \begin{aligned}
 Y^*_{qd}&>\lambda, & Z^*_{qd}&>\lambda-.33225,
       & D_{H,d}(q)&>\lambda M/(qd) &&(q\in H),\\
 h(H)&>h_0, & dT_{H,d}/M&>\lambda h(H)+b,
       & dT_{H,d}/M&>B_0 .
 \end{aligned}                                                       \tag{1}
$$

| $\lambda$ | $b$ | $h_0$ | $B_0$ |
|---:|---:|---:|---:|
| .34 | .05567 | .111 | .093 |
| .42 | .00022 | .056 | .0237 |

The choice of $H$ may depend on the row of the table and on $p$. The conclusion still holds after arbitrary initial removal of vertices of reciprocal mass at most $2.5\cdot10^{-12}$ and deletion of incident weight at most $10^{-6}M/(qd)$ per vertex in each layer. The set $H$ may then depend on the removals. For any fixed $R$ above one can delete a vertex whenever it has insufficient degree in **any** layer, in any order, and a nonempty simultaneous core must survive. The arithmetic question is whether such a core can actually occur.

## 2. First trim the graph at the original height

Set
$$
 L=\log P,\quad \sigma=10^{-10},\quad \varepsilon=10^{-6},\quad
 \rho=10^{-11},\quad \lambda_0=\lambda+10^{-5}.
$$
Start with $G=\{q:Y_q^*>\lambda_0,\ Z_q^*>\lambda_0-.33225\}$. The argument of (4) of deficit core gives
$$
 T_G/M-\lambda_0 h(G)\ge 1-.70779636-.000849495-\lambda_0\log2-o(1).
                                                                    \tag{2}
$$
Before choosing any divisors, make the following restrictions on edges. In size comparisons $u\le v$ are the two prime exponents relative to $P$.

1. Remove vertices dividing $N$, those with exponent above $1-\sigma$, and those within $\sigma$ of $K-1$. Their reciprocal sum is at most $6\sigma+o(1)$ by Mertens. By (4) of [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md) at $x=41$ the lost edge weight in units of $M$ is at most $82\cdot6\sigma+o(1)$, since $U\le 2x$, the omitted small prime indices cost $o(M)$, and the sum of edge weights on any row is at most one. Omit also $\ell\mid N$, at negligible cost.
2. Discard edges with $u+v\ge K-\sigma$, at cost at most $16\sigma+o(1)$ by the cutoff (1) of [pair mean](chatgpt-2026-12-19-pair-mean.md).
3. Fix a smooth weight $0\le g\le1$ supported in $(\alpha,\sigma/10)$ with fixed $\alpha>0$ sufficiently small that $A=\int g(t)\,dt/t>10^8$. Retain only rows with $\sum_{f\mid N-\ell}g(\log_P f)\ge A/2$, summing over primes $f$. The prime-index variance argument of the first region of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md) bounds the lost mass by $4/A+o(1)$.

These losses sum to less than $\varepsilon$. Use a tilde to denote this fixed trimmed graph. At layer one, repeatedly delete vertices of internal degree at most $\lambda_0 M/q$ to obtain $G_0$. The functional in (2) does not decrease at any such step. Hence
$$
 \widetilde T_{G_0,1}/M-\lambda_0 h(G_0)
   >1-.70779636-.000849495-\lambda_0\log2-\varepsilon                 \tag{3}
$$
for sufficiently large $P$, and every vertex in $G_0$ has internal degree above the threshold. All these choices precede the selection of $R$.

## 3. A rectangle bound with a prescribed divisor

Consider any $d\mid pR_0$ from the windows of [common pair cofactors](chatgpt-2026-12-19-common-pair-cofactors.md) §§3–4, with $R_0$ having $O(\sqrt{\log L})$ prime factors between $\exp(\sqrt L)$ and $\exp(L^{3/4})$. In particular $d\le P^{\sigma/5}$, $d/\varphi(d)\le2$ and $(d,N)=1$. For arbitrary $U,V\subseteq G_0$ let $E_d(U,V)$ denote the sum of trimmed layer-$d$ edge weights over ordered pairs in $U\times V$. For every fixed $B>0$,
$$
      \frac dM E_d(U,V)\le C h(U)h(V)+O_B(L^{-B}),\qquad C=10^4.      \tag{4}
$$
The logarithmic error is important because we will sum this inequality over all divisors. We give the uniformity details.

Write $\theta=\log_P d$, $P'=P/d$, $N'=N/d$, $K'=(K-\theta)/(1-\theta)$. Thus $5/3\le K'<1.69$. Work in dyadic prime blocks with the two separate indicator coefficients. Use only blocks meeting the trimmed size restrictions. Such a block can overcount at its boundary, but has the exponent margins below up to $O(1/L)$. Sort the two dyadic **scales** if necessary, cutting the prime ranges at the transition strips. In either ordering the two coefficients stay separate. A block of equal scales may count both orders. It suffices to bound the unweighted count since $c(q,r)\le1$.

Sieve the actual integer $\ell=N-dbqr$ or $N-dbfqr$, restricting the product $bqr$ or $bfqr$ to be coprime to $N$. The smoothing window is $w((N'-bqr)/P')$ or its marked version with $f$, for a fixed smooth nonnegative majorant of $[0,1]$ with integral below two. For a sieve modulus $j$ coprime to $Nd$ use the reduced residue $N\bar d\bmod j$. In the character expansion of hybrid pairs this changes only a scalar of absolute value one. The oscillation parameter remains $N'/P'=P^{K-1}$. The principal term has density $\varphi(N)/N$ on the free variable before imposing the sieve modulus, since coprimality to $d$ is unnecessary for the free variable. In detail, replacing the free sum by its continuous integral in the principal term gives
$$
         \frac{P'}{j}\int w\,\frac{\varphi(N)}N
                \sum_{(m,Nj)=1}\frac{a_m}m ,
$$
where $m=qr$ or $fqr$ and $a_m$ denotes the weighted multiplicity. The real center $N'$ need not be an integer. The integer controlling coprimality in all polynomial coefficients and divisor bounds remains $N=(P')^{O(1)}$.

Use level $(P')^{.05}$. For $v<K-1-\sigma$, both new exponents are below $K'-1=(K-1)/(1-\theta)$ with fixed slack. Equation (1) of [pair values](chatgpt-2026-12-19-pair-values.md) applies by the same proof since $.05<1-11K'/20$. Indeed the free length is now $N'/(QR')$ for prime scales $Q,R'$, and all the exponent comparisons there use $K'$ and the scales relative to $P'$. The integer $N$ enters the moment estimates only through the coprimality restrictions just described.

For $v>K-1+\sigma$, introduce the mark $f$ with coefficient $g(\log_P f)$, excluding $f\mid d$. At most one marked prime divides $d$ since all factors of $R_0$ eventually lie below $P^\alpha$. Each retained incidence has remaining mark at least $A/2-1>A/3$, and each remaining $f$ divides $(N-\ell)/(dqr)$. The marked bound (1) in the first region of hybrid pairs again holds, now with arbitrary logarithmic savings relative to $P'$. Indeed the free length has exponent at least $\sigma-\theta-\sigma/10+o(1)>0$ relative to $P$, and both the larger prime length and the free length times the smaller prime length exceed $P^{K-1}$ by fixed powers. The auxiliary coefficient is smooth with uniform bounds after replacing its argument by $(1-\theta)\log_{P'} f$. The deletion of the one possible prime from $d$ costs $O(1)$ in its small-conductor polynomial. Restoring the $f\mid j$ exclusions in the principal term costs a power saving exactly as in hybrid pairs since $f>P^\alpha$. The two prime labels always exceed the sieve level. Thus both distribution estimates are uniform in the chosen subsets and $d$.

Use the upper square of hybrid pairs with moduli coprime to $Nd$. Its denominator is at least $\varphi(Nd)\log((P')^{.025})/(Nd)$. The divisor-error argument is unchanged since the free product varies in a window of length $O(P')$ in one reduced residue modulo $j$, with bounded multiplicity. Each block therefore has multiplier at most
$$
 \frac{2}{.05}\int w\,\frac{d}{\varphi(d)}\frac{\log P}{\log P'}
$$
against the corresponding reciprocal sums in units $M/d$. The marked case costs an additional factor at most $3(A+o(1))/A<6$ after summing the mark blocks and dividing by $A/3$. The small prime indices through $(P')^{.025}$ cost a power saving. Summing the prime blocks preserves arbitrary logarithmic savings. Even allowing a factor two for both orientations gives (4).

## 4. Control all degrees before further deletion

Apply the squared-difference estimate and sampling of common pair cofactors §§3–4. Along with the two scores $Y^*,Z^*$ at each $q\in G_0$, use the statistic
$$
   X_{qd}=\frac{qd}{M}\widetilde D_{G_0,d}(q).
$$
It has fixed weight at each index $\ell$ equal to the total weight of retained edges on that row from $q$ into $G_0$. This lies in $[0,1]$. Indeed $d$ is coprime to the two prime labels, so for an edge incident to $q$ its layer restriction is exactly $qd\mid N-\ell$. The argument for squared differences permits a different bounded index weight for each fixed root. Also use the global statistic $X_d=d\widetilde T_{G_0,d}/M$ at base modulus one, with the sum of all internal edge weights on the row. This too has fixed weight at most one. The scores have bounded weights and fixed centering as in deficit core §4.

With tolerance $\varepsilon$ in all four statistics, the sampling gives one $R_0$ and a set $\mathcal P$ as in the proposition. For each $p\in\mathcal P$, the global statistic changes by at most $\varepsilon$ at every $d\mid R$. The roots failing any of their three tests at some divisor have total reciprocal mass below $\rho/4$. Indeed (4) of common pair cofactors makes the failure probability at a given root arbitrarily small by taking $c$ small, then $\eta$ small, and finally $P$ large. Markov applied to the sum of reciprocal masses of failures and the same conditioning on the small draws give the stated choices. These estimates concern the fixed partner set $G_0$. One must still control the effect of deleting roots on the degrees of the other vertices.

## 5. Deletions in different layers

Initially delete the failing roots and any additional vertices of reciprocal mass at most $\rho/4$. Denote this initial loss by $X_0$, so $h(X_0)\le\rho/2$. Allow the stated edge losses. Now delete any vertex of current trimmed internal degree at most $\lambda M/(qd)$ in **at least one** layer $d\mid R$. Label it by one such divisor at the instant it is removed. Arbitrary batches of currently eligible vertices can be processed one by one since later degrees can only decrease.

Let $X$ be any prefix of the deleted vertices including $X_0$. Write $X_d$ for its vertices outside $X_0$ labeled by $d$. For $q\in X_d$ its original trimmed degree in layer $d$, normalized by $qd/M$, was above $\lambda_0-\varepsilon$. At most $\varepsilon$ in these units was removed by the optional edge deletions. Thus the weight from $q$ to earlier deleted vertices in this layer was at least $8\varepsilon M/(qd)$. By (4),
$$
 \begin{aligned}
 8\varepsilon\big(h(X)-h(X_0)\big)
 &\le\sum_{d\mid R}\frac dM E_d(X_d,X)\\
 &\le C h(X)^2+o(1).
 \end{aligned}                                                       \tag{5}
$$
The first endpoint sets are disjoint, so there is **no divisor-count factor in the quadratic term**. The errors sum to $o(1)$ because $2^{\Omega(R)}=L^{o(1)}$. If reciprocal loss ever reached $\rho$, its first such prefix would have $\rho\le h(X)\le2\rho$ since each vertex weighs at most $P^{-1/2}$. But $4C\rho<4\varepsilon$, contradicting (5) for large $P$.

Consequently the entire deletion process loses reciprocal mass below $\rho$. At each layer the resulting loss of normalized edge mass is at most $C\rho+o(1)$ by (4) with $U=X$, $V=G_0$ and $h(G_0)<1$. The optional edge losses cost at most $\varepsilon$ per layer in units $M/d$. Combining (3), the projection tolerance and these bounds, the final set $H$ satisfies at every divisor
$$
    dT_{H,d}/M-\lambda h(H)
     \ge 1-.70779636-.000849495-\lambda_0\log2
                  -3\varepsilon-C\rho-o(1)> b .
$$
In particular $H$ is nonempty, and the required scores and degrees hold by construction. Restoring untrimmed edges can only raise the lower bounds. The quadratic cap $T_{H,1}/M\le7.535 h(H)^2+o(1)$ from deficit core §3 at layer one now gives $h(H)>h_0$ as there, and substituting this in the lower bound gives $B_0$ simultaneously. All that is required of the cap is its original undamaged form.

The proof still permits all the layers to be realized. Its gain is to force one common vertex set through every layer, even under small extra deletions. A pointwise upper estimate ruling out that simultaneous configuration is missing.

## 6. A sharper rectangle constant and robustness at positive reciprocal mass

One can use $C=15.1$ in (4) with the following choices from the start. Increase the fixed mean of the mark to $A>10^{15}$ and retain rows of mark at least $.999 A$. The variance cost becomes $10^6/A+o(1)$, smaller than the earlier allowance. After omitting the one possible marked prime of $d$, the retained mark exceeds $.998 A$. Take $\int w<1.0001$. The ratio $d/\varphi(d)$ tends uniformly to one on these products and $\log P/\log P'\le1/(1-\sigma/5)$. Use levels $.0759$ on the lower blocks and $.1599$ on the upper blocks. These have fixed slack since $K'<1.6800001$. On the lower blocks the retained edge weight is at most $.57264$, by $u,v\le K-1$. On the upper blocks use $c\le1$.

The boxes here partition the **ordered** reciprocal product $U\times V$. Cut the dyadic intervals on each axis at the two edges of the transition strip. On a pair of boxes, choosing which length to call the larger in the analytic bound merely exchanges the two separate coefficients if needed. For equal scales on the same side of the strip no ordering within the box is required, since the two polynomial estimates allow equality of scales and overlapping labels. Keep each ordered box only once. Thus the multipliers against disjoint pieces of $h(U)h(V)$ are bounded above by
$$
      (1.0001)^3\max\left(\frac{2\cdot.57264}{.0759},
                  \frac{2}{.1599\cdot.998}\right)+o(1)<15.1.
$$
Here the three factors cover the smooth majorant, the totient ratio and the logarithm ratio. The remaining $o(1)$ from the marked reciprocal total divided by $A$ multiplies the same main term and is absorbed in the strict slack. The additive error is still $O_B(L^{-B})$ for arbitrary fixed $B$.

In the final trimmed graph, with any allowed edge losses, write $D_d(q,V)$ for the remaining weight from $q\in H$ to $V\subseteq H$ in layer $d$. For every such $V$,
$$
   \sum_{q\in H}\frac1q
      \left(\max_{d\mid R}\frac{qd}{M}D_d(q,V)-15.1h(V)\right)_+
                    \ll_B L^{-B}.                                    \tag{6}
$$
Indeed choose the positive terms only, partition them by a maximizing divisor, and apply (4) with a larger logarithmic saving before summing. This bound is uniform in $V$. For any subset of roots of mass at least $L^{-B}$, assign a divisor to each root arbitrarily. Their collective neighbors in their respective assigned layers have reciprocal mass at least $\lambda/15.1-o(1)$ by (6). In particular this exceeds $.0278$ for $\lambda=.42$ and $.0225$ for $\lambda=.34$.

**Further deletion.** Starting from $H$ for $\lambda=.42$, delete *any* additional set of vertices of reciprocal mass at most $.005$. Then delete a vertex whenever its normalized remaining degree in some layer is at most $.344$. The additional loss due to these degree deletions is $O_B(L^{-B})$ for every fixed $B$. Indeed for any prefix $X$ of the new losses with $h(X)\le.00501$, each degree deletion in that prefix sees weight greater than $.076$ in normalized units into $X$ in some layer. Apply (6) with $V=X$. Since $.076-15.1\cdot.00501>0$, all such deletions together have the asserted negligible mass. The first prefix crossing $.005005$ would still be below $.00501$ and so cannot exist.

For $H'=H\setminus X$ at termination, the normalized loss in each layer is at most $15.1 h(X)h(H')+(15.1/2) h(X)^2+o(1)$ by (4), counting internal edges of $X$ twice in the ordered rectangle. Consequently $dT_{H',d}/M>.344 h(H')+.00022$ for large $P$. To see the strict margin even if $h(X)$ tends to zero, use $h(H')>.056-.00501$ and $.42-.344-15.1\cdot.00501>0$. The original high thresholds on $Y^*,Z^*$ still hold at every surviving root and divisor. This gives a quantitative consequence of the rectangle estimate without any requirement that the deleted set be fixed before observing the layers.
