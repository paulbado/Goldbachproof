# One set with every cut dense in every selected cofactor layer

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary condition. No pointwise exclusion is claimed.
- **Checks** [Rational margins and finite projection checks](../../scripts/layer_cuts_20261219.py)

## 1. An implication for the critical interval

Use the notation of [internal cuts](chatgpt-2026-12-19-internal-cuts.md) for $5/3\le K\le1.68$. Thus $M=P/\log P$, $L=\log P$, $h(U)=\sum_{q\in U}1/q$, $C_{qr}$ is the original pair weight restricted by $qr\le N$ with zero diagonal, and $J(A,B)=\sum_{q\in A,r\in B}C_{qr}/(qr)$ for disjoint sets. For the layer of a divisor $d$, retain only edges with $d\mid (N-\ell)/(qr)$. Write $T_{H,d}$ for the internal weight, $T_d(A,B)$ for the cross weight and $D_{H,d}(q)$ for the internal degree. The predictions $J_H,J(A,B)$ use the full feasible pairs, unchanged in every layer.

**Input.** Suppose a set $G$ of prime moduli at this height satisfies
$$
           T_{G,1}/M>l h(G)+\kappa J_G+.00006,
                   \qquad l=.00008,\quad \kappa=2.28.             \tag{1}
$$
Under restricted support, (1) follows from [the full-band cut argument](chatgpt-2026-12-19-full-band-cuts.md) for either of its initial sets. We allow any fixed finite list of scores at each $q$ of the form
$$
      X_{qd}=a_q+\frac{qd}{M}\sum_{i\le P,\ qd\mid N-i}F_q(i)
$$
with bounded center and weights, fixed before choosing the layers. For some fixed positive exponent $z$ the support consists of $P^z$-rough indices and possibly prime indices. In particular this covers the two signed tests $Y^*,Z^*$ with any fixed roughness exponent used in that argument. The weight and center may depend on the root, but cannot change with $d$.

**Proposition.** There are fixed $c,\eta,\beta>0$, squarefree $d_0,R_0$ and a set of primes $\mathcal P\subset (P^\eta,P^\beta]$ with $\sum_{p\in\mathcal P}1/p>1$. We have $R_0=P^{o(1)}$, $\Omega(R_0)\ge c\sqrt{\log\log P}$, and for each $p\in\mathcal P$ the product $d_0pR_0\le P^{10^{-11}}$ is squarefree and coprime to $N$. For each such $p$ there is a single set $H=H(p)\subset G$, $h(H)>.000013$, such that for **every** $d=d_0e$ with $e\mid pR_0$
$$
 \begin{aligned}
     dT_{H,d}/M &> l h(H)+\kappa J_H,\\
     dT_d(A,B)/M &\ge \kappa J(A,B) && (A\sqcup B=H),\\
     qd D_{H,d}(q)/M &\ge l+\kappa\sum_{r\in H}C_{qr}/r && (q\in H),\\
     |X_{qd}-X_q| &<10^{-5} && (q\in H,\ \text{each score}).
 \end{aligned}                                                     \tag{2}
$$
In particular the thresholds $.42001,.08776$ at the initial roots give $.42,.08775$ throughout the family. The set $H$ is common to all the cuts and all these layers. The base $d_0$ may exceed one. The proof does not give the cut conclusion in layer one unless $d_0=1$.

## 2. Fixed graph and graph estimates

Set
$$
 \sigma=10^{-10},\quad C=10^4,\quad \gamma=10^{-5},
 \quad \delta=10^{-10},\quad \rho=10^{-40},\quad \xi=10^{-28},
 \quad T=100C^2/\xi^2,\quad b=\gamma\xi^2/(1000C^2),
 \quad \beta=\sigma/(100T).
$$
The large integer $T$ bounds the number of steps. It is independent of $z$ and all subsequently chosen sieve and sampling tolerances. All limits in $P$ are for fixed constants.

Trim once as in §2 of [simultaneous core](chatgpt-2026-12-19-simultaneous-core.md). Remove root primes dividing $N$, those above exponent $1-\sigma$ and those within $\sigma$ of $K-1$. Remove the rows with $\ell\mid N$, the edges in the strip $t_q+t_r\ge K-\sigma$, and the rows where the auxiliary prime mark is below $.999$ times its mean $A$. Take $A>10^{15}(T+1)$ with a fixed smooth auxiliary weight supported in $(\alpha,\sigma/10)$ in exponent coordinates and $0\le g\le1$. The losses in the first term of (1) are at most $82\cdot6\sigma+16\sigma+10^6/A+o(1)<\gamma/10$. Denote the remaining root set by $V$ and the resulting trimmed graph by a tilde. The terms subtracted in (1) can only decrease on this vertex deletion. All later choices concern this fixed trimmed graph, including when the base changes.

A layer index used below contains at most $T+1$ primes in $(P^\eta,P^\beta]$ and $O_T(\sqrt{\log L})$ primes between $\exp(\sqrt L)$ and $\exp(L^{3/4})$. It is squarefree, coprime to $N$ and has exponent at most $\sigma/10$ for all large $P$. Let $E_d(U,W)$ denote the **ordered** sum of trimmed layer-$d$ weights on $U\times W$ multiplied by $d/M$, for $U,W\subset V$. Thus $E_d(U,U)=2d\widetilde T_{U,d}/M$. We use
$$
             E_d(U,W)\le C h(U)h(W)+O_B(L^{-B})                    \tag{3}
$$
uniformly for arbitrary $U,W$ and any fixed $B>0$. This is §3 of simultaneous core with the following modifications. The excluded primes from the auxiliary weight now number at most $T+1$, since the smaller prime window eventually lies below $P^\alpha$. Thus the remaining mark on a retained row still exceeds $.998 A$. Removing these primes costs at most $T+1$ in the small-conductor polynomial. The factor $d/\varphi(d)$ is still at most two by the number and lower size of its prime divisors. The bound for the exponent of $d$ is inside the range $\sigma/5$ there. All margins in that proof are unchanged. The fixed constants in the additive error may depend on these parameters.

For the size conclusion we also use (3) with $15.1$ in place of $C$. Apply §6 of simultaneous core with the same levels $.0759,.1599$ and the same partition of the ordered product. The surviving mark bound above suffices, $d/\varphi(d)=1+o(1)$ uniformly, and none of the fixed margins change when removing $T+1$ auxiliary primes in the small-conductor bound.

## 3. A sampling step with a nontrivial base

Suppose $d$ contains primes from at most $T$ earlier steps. Sample one new prime $p$ of the polynomial window and $m=\lfloor c_0\sqrt{H_0}\rfloor$ new primes of the smaller window, independently with reciprocal probabilities, excluding divisors of $Nd$. Here $H_0$ is the available reciprocal mass of the smaller window. Write $R_0$ for the product of the small draws and $H_1$ for the available mass in the polynomial window. We have $H_0=(\log L)/4+o(1)$ and $H_1=\log(\beta/\eta)+o(1)$, uniformly in the allowed bases. We shall fix $c_0$ and $\eta$ sufficiently small, requiring $H_1>4$.

At this step prescribe a partition $\mathcal A$ of $V$ into at most $4^T$ blocks, and a set $U\subset V$, both chosen before the draws. For at least half the joint probability the draws are distinct and do the following simultaneously for every $e\mid pR_0$.

1. The sum over the ordered pairs of blocks $B,D\in\mathcal A$ of $|E_{de}(B,D)-E_d(B,D)|$ is below $b$.
2. Except for roots of total reciprocal mass below $\rho/(4(T+1))$ (one exceptional set for the whole step), every prescribed score changes by less than $\gamma/(4(T+1))$ between $qd$ and $qde$. On roots in $U$ also impose this on the score $qd\widetilde D_{U,d}(q)/M$.

Here is the justification of this uniform step. Use §§3–4 of [common pair cofactors](chatgpt-2026-12-19-common-pair-cofactors.md), now with base $n=d$ for block tests and $n=qd$ for root tests. The ordered block weights on each prime row are at most two and the degree weights at most one. They are fixed by the chosen sets. The layer condition is precisely the extra divisibility of $N-\ell$ since all selected primes are below the root range.

For clarity, in the squared-difference argument take the rough support exponent $\alpha_0=\min(z/2,\sigma/100)$, ignoring primes up to that bound. The difference products have at most $\log L$ small primes and one polynomial prime, hence their number and lengths are at most $P^{\beta+o(1)}$. We have $n\le P^{1-9\sigma/10}$, so the scaled rounding error has exponent at most $3\alpha_0+2\beta-9\sigma/10+o(1)<0$. The lost primes at a root contribute $o(1)$ since there is at most one such index. At $n=d$ the trivial count $P^{\alpha_0}$ still gives $o(1)$. In the shared-prime correction include the $O_T(1+\sqrt{\log L})$ factors of the base. These all exceed $\exp(\sqrt L)$ for large $P$, just as the newly selected primes do. The same argument gives a bounded squared-difference sum with a bound independent of $\eta$, and permits $0<c_0\le1/2$. Uniformity here requires $P$ sufficiently large depending on all fixed parameters.

Consequently (4) of common pair cofactors bounds the expected maximum score change on distinct draws by $O(c_0+H_1^{-1/2})$ for each fixed test. Apply Markov and a union bound to the bounded number of block tests. For root tests, sum the failure probabilities against $1/q$ before Markov. The probability of repeated small draws is $o(1)$. Thus one can choose $c_0$, then $\eta$, giving joint success probability strictly greater than $1/2$. The choices work also when the partition and $U$ depend on the base, since the argument uses only the number of blocks, the support and absolute bounds for their weights.

## 4. Preparing one set at the current base

Start at $d=1$ with the one-block partition. Each change of base will be to a successful extension from §3. Therefore the variation in $E_d(V,V)$ from layer one is at most $Tb\le\gamma/10$. The surplus in (1) on the trimmed vertex set at every current base is above $5\gamma$, by the trim and the normalization of $E_d$.

Before each sampling step choose $U$ as follows. On subsets $W\subset V$ use the functional
$$
     \Phi(W)=E_d(W,W)/2-(l+\gamma)h(W)-\kappa J_W-\gamma h(W)^2 .
$$
It starts above $3\gamma$ since $h(V)<1$ for large $P$. As in §4 of internal cuts, split a set at any cut for which the sum of the two new values is larger. Delete a vertex whenever this increases the value, and discard nonpositive members. At termination the sum over the surviving disjoint members exceeds $3\gamma$. Discard members with $\Phi(W)\le\gamma h(W)$, losing at most $\gamma$. At least one remaining set $U$ has $h(U)>2\delta$. Indeed if all were smaller or equal, group them into bins of mass at most $2\delta$ as in internal cuts. The number of bins is bounded. In each bin with union $B$ the sum of values is bounded by $E_d(B,B)/2-l h(B)\le(C\delta-l)h(B)+o(1)$ by (3), a contradiction after summation.

This gives $\Phi(U)>\gamma h(U)$ and, by the stopping conditions,
$$
 \begin{aligned}
 E_d(A,B)&\ge\kappa J(A,B)+2\gamma h(A)h(B) &&(A\sqcup B=U),\\
 q E_d(\{q\},U)&\ge l+\gamma+\kappa\sum_{r\in U} C_{qr}/r &&(q\in U).
 \end{aligned}                                                     \tag{4}
$$
These choices depend only on the current layer. In particular they can be included in §3.

## 5. Choosing a stable base by increasing partition energy

We claim that one can stop at a base $d_0$ with a step of §3 in which **all successful** choices also satisfy
$$
       |E_{d_0e}(A,B)-E_{d_0}(A,B)|\le\xi
               \quad(A,B\subset V,\ e\mid pR_0).                 \tag{5}
$$
The exceptional root sets for the preceding successful extensions are retained.

Use vertex measure $1/q$ and product measure on $V^2$. For the current partition replace each block density $E_d(A,B)/(h(A)h(B))$ by its minimum with $C$, omitting empty blocks. The energy is the squared norm of this step function in the product measure. It lies in $[0,C^2]$. By (3) the mass lost in clipping on any partition with at most $4^{T+1}$ blocks is $o(1)$, uniformly, even on tiny blocks.

If (5) fails, pick a successful sample and an extension $de$ for which the difference on some $A,B$ exceeds $\xi$. The two clipped functions on the old partition differ in $L^1$ by at most $b$, by §3 and contraction of clipping. Hence in at least one of the layers $d,de$, the actual mass on $A\times B$ differs from the integral of its old clipped function there by more than $\xi/3$. Use that layer as the next base, retaining $d$ itself if it is the chosen one. Refine the partition by both $A$ and $B$, increasing its size by a factor at most four.

To verify the energy gain, in the chosen layer let $f$ be the new clipped function and $g$ the old one. The projection $f_0$ of $f$ onto the old blocks has $\|f_0-g\|_1=o(1)$ since the total clipping losses on the two partitions are $o(1)$. The integral of $f$ over $A\times B$ differs from the actual mass by $o(1)$, since that rectangle is a union of new block pairs. Thus $\|f-f_0\|_2>\xi/4$ by Cauchy and $h(V)<1$. Orthogonality gives
$$
        \|f\|_2^2=\|f_0\|_2^2+\|f-f_0\|_2^2
                    \ge \|g\|_2^2+\xi^2/16-o(1).
$$
Changing the base before refinement costs at most $2Cb$ in old energy since both functions are bounded by $C$. The net gain exceeds $\xi^2/20$ for all sufficiently large $P$. There cannot be $T$ such gains. All step counts and partition sizes were bounded in advance, so no uniformity in a growing number of steps is required.

At the terminal base fix small draws for which the conditional success probability over the polynomial prime exceeds $1/2$. This gives the prescribed $R_0$ and a prime set $\mathcal P$ of reciprocal mass above $H_1/2>1$. The base and $R_0$ are fixed for this whole set.

## 6. Restoring the small cuts in every layer

Fix one successful $p$. Write $U$ for the set chosen in §4 at the final base. Remove all roots in $U$ exceptional at any of the successive changes of base or at the terminal step, a set $X_0$ of mass at most $\rho/4$. All other roots satisfy the score comparisons in (2) by telescoping. Their internal degree into the original $U$, in every terminal layer $j=d_0e$, satisfies
$$
 q E_j(\{q\},U)
          \ge l+3\gamma/4+\kappa\sum_{r\in U}C_{qr}/r              \tag{6}
$$
by (4) and the terminal degree test.

Maintain the set left after deletions. If the required degree in (2) fails for the trimmed graph in a layer $j$, delete that vertex. If a cut in any layer fails the required comparison and its smaller side has mass below $\delta$, delete that whole side at once. Label the deleted vertices in each step by one witnessing layer. All labels are among the terminal layers. A single vertex has mass below $\delta$ for large $P$.

For either deletion let $A$ be its batch and $B$ the remaining side immediately afterwards. We have
$$
 E_j(A,B)\le l h(A)+\kappa J(A,B).
$$
Summing (6) over $A$ with weights $1/q$ shows that the directed mass from $A$ to vertices deleted up to and including that batch is at least $(3\gamma/4)h(A)$. Crucially this permits a batch to contain internal edges. For any prefix of whole batches write $X$ for the total deletion including $X_0$, and $X_j$ for the vertices labeled by $j$. Then
$$
  (3\gamma/4)(h(X)-h(X_0))\le\sum_j E_j(X_j,X)
                              \le C h(X)^2+o(1).                  \tag{7}
$$
Indeed the $X_j$ are disjoint and the number of labels is $2^{O(1+\sqrt{\log L})}=L^{o(1)}$, so the errors in (3) sum to $o(1)$. At a first crossing of $\rho$ we would have $\rho\le h(X)\le\rho+\delta$, contrary to (7) since $C(\rho+\delta)<3\gamma/8$. Thus the final set $H$ has $h(H)>\delta$. To obtain the stated mass, use $\Phi(U)>\gamma h(U)$ at the final base and the sharper rectangle bound in §2. Dropping the nonnegative prediction gives
$$
 (15.1/2)h(U)^2+o(1)\ge (l+2\gamma)h(U)+\gamma h(U)^2 .
$$
Since $h(U)>2\delta$ we can divide, obtaining
$$
 h(H)\ge 2(l+2\gamma)/(15.1-2\gamma)-\rho-o(1)>.000013 .
$$

All remaining cuts with a side below $\delta$ satisfy (2) by termination. For a cut $A\sqcup B=H$ with both masses at least $\delta$, compare it to $A\sqcup(B\cup X)=U$ in (4). Removing $X$ loses at most $C\rho+o(1)$ by (3), and changing layer costs at most $\xi$ by (5). The slack $2\gamma\delta^2$ exceeds their sum. The same bounds on the loss in internal weight, using ordered pairs and dividing by two, are below $\gamma\delta$. Hence the strict total inequality follows from $\Phi(U)>\gamma h(U)$. Finally restore the removed edges without changing the root set. All edge comparisons are lower bounds, proving (2).

An exclusion of the configurations in (2) would exclude the input at such heights. The proof provides no numerical lower bound of practical size for the exponent $\eta$, and the arithmetic exclusion remains open.
