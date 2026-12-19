# An upper bound for the deficit on indices with two through six factors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Parent** 3334d2aa3c1385a185512ebb003dbc412bb876a0 on the separate review branch
- **Task** Issue #1, Williamson, Wall II
- **Status** Analytic proposal for review. The desired bound .12 on the complete deficit is open.
- **Checks** [Directed bounds on the sieve functions and factor counts](../../scripts/deficit_upper_20261219.py)

## 1. Pointwise results

Let $P^{5/3}\le N=P^K\le P^2$ be even, $\Delta=K-5/3$, $M=P/\log P$, $\tau=10^{-5}$, $t_q=\log_P q$, $\mu=1/3-\tau$. In modulus sums $q$ is always prime. Write
$$
 \mathcal J=(P^{2/3},P^{1-\tau}],\quad
 e(i)=\sum_{q\in\mathcal J} t_q(1/q-\mathbf1_{q\mid N-i}),\qquad
 \mathcal C=\{i\le P:P^-(i)>P^{.05},\ 2\le\Omega(i)\le6\}.
$$
Here $P^-$ denotes the least prime factor and $\Omega$ counts with multiplicity. The sign gives a positive contribution to the deficit for a shortage of actual incidences. Set
$$
 D_p=\frac1M\sum_{i\in\mathcal C,\ P^-(i)=p} e(i),\qquad
 D=\sum_p D_p .
$$
Thus $D$ is precisely $D(20,6)$ in [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md) §9. These bounds are at a **single** height, for all sufficiently large $P$. With the distribution inputs of §2,
$$
                 \boxed{D\ <\ .88418+1.198\Delta .}                 \tag{1}
$$
The actual sum $M^{-1}\sum_{i\in\mathcal C}\sum_{q\in\mathcal J,\ q\mid N-i}t_q$ is greater than $2.50-1.198\Delta$. The limiting reference lies between $3.3898244$ and $3.3900068$. In §3 we prove a stronger two-sided estimate that retains a nonnegative term discarded in (1).

On part of the factor range we can sum **absolute values separately for each smallest prime**. Each row of the following table gives
$$
                     \sum_{P^{.05}<p\le P^b}|D_p|<C.               \tag{2}
$$

| Height range | $b$ | $C$ | Lower bound on share of $\mathcal C$ by count |
|---|---:|---:|---:|
| $K=5/3$ | .074 | .1145 | 35.27% |
| $5/3\le K\le1.70$ | .070 | .1017 | 31.03% |
| $5/3\le K\le1.80$ | .065 | .1073 | 25.02% |
| $5/3\le K\le1.85$ | .060 | .0828 | 18.03% |
| $5/3\le K\le2$ | .055 | .0712 | 9.80% |

The shares concern counts of indices, with no assertion that a corresponding fraction of the deficit occurs there. Using just absolute completion in §2 still gives $D<.88741+1.26\Delta$ and (2) with $b=.068,C=.1179$ at $K=5/3$.

## 2. Distribution and sieve inputs

Use the two linear sieve functions normalized by $F_0=e^{-\gamma}F$ and $f_0=e^{-\gamma}f$. We use the usual monotonicity (upper decreasing, lower increasing, allowing flat parts) and
$$
 \begin{aligned}
 v F_0(v)&=2\quad (0<v\le3),& (vF_0(v))'&=f_0(v-1)\quad(v>3),\\
 v f_0(v)&=0\quad (0<v\le2),& (vf_0(v))'&=F_0(v-1)\quad(v>2).
 \end{aligned}
$$
For the bilinear remainder use [Iwaniec, Acta Arith. 37 (1980), Theorem 1](https://bibliotekanauki.pl/articles/1393119.pdf#page=2), (7)–(9), including the squarefree product option following (9). The coefficients depend only on the two length parameters and sieve tolerance. Both directions will be used.

Take $Q=P^t$, $2/3\le t\le1-\tau$. Use the limiting signed level
$$
 d=d(K,t)=\frac{6-K-3t}6+\max\{0,(2t-K)/18\}.
$$
For $t\le K/2$ the input is the bilinear remainder calculation in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3. For $t>K/2$ it is the estimate in [dual shifts](chatgpt-2026-12-19-dual-shifts.md) §§1–4. The two length exponents are $1-t$ and $d-(1-t)$, approached from below. All prime factors in the sieve coefficients, including the inserted prime in §4, are below $P^{.1}$. On the equality line $d=1-t$ one has the elementary residue count at every smaller level. Alternatively, the basic absolute estimate used in §5 has limiting exponent
$$
                         d_0=(5-K-2t)/6 .
$$
All the levels refer to the discrepancy **after summing over the prime moduli** with weights $t_q$. At the absolute level one takes absolute values at the divisor after this summation.

Here are the conventions for the sieve applications. For the actual sequence of integers $i\le P$ with weights $\sum_{q\asymp Q,\ q\mid N-i}t_q$ the expected mass is $P\sum_{q\asymp Q}t_q/q$. The reference sequence has the constant weight $\sum_{q\asymp Q}t_q/q$. Each has local densities $1/l$ for the relevant sieve divisors $l$, since the prime moduli exceed them. The dimension and prime-power conditions follow from Mertens and $\sum_{p\ge w}\sum_{j\ge2}p^{-j}\ll1/w$. Positive real weights may be handled by scaled integer multiplicities and taking limits. Alternatively the sieve can be applied at each modulus with the same coefficients and the signed remainders summed before estimation. The even prime can be sifted with the others, using the unrestricted-index version of the distribution inputs.

One may use fixed smooth minorants and majorants of the positive interval, with integrals tending to one. For the lower estimate a minorant vanishes near zero, and for the upper estimate a small extension below zero is allowed with the same congruence calculation. Divisibility there has its usual integer meaning. Equivalently one may smooth from inside with boundary layers of width $P^{1-\xi}$ as in §3 of the two-frequency note. This costs $O(P^{1-\xi+o(1)})$ by the divisor bound on positive indices, since $N-i$ has at most two distinct prime factors above $P^{2/3}$. The same reasoning applies with marked divisors. The reference count has only elementary rounding errors.

Use positive fixed level losses first. The intervals can be trimmed around the transition lines, using the elementary sieve with a fixed small sifting exponent on those strips. In detail, for each $q$ up to $P^{1-\tau}$, a level $P^{\tau/2}$ and sifting limit $P^{\tau/6}$ bound the count of indices rough at $P^{.05}$ in its class by $O_\tau(P/(q\log P))$, including the rounding error. Each marked index has bounded multiplicity. Hence the discarded cost tends to zero with the widths. Use dyadic blocks, with partial blocks allowed by restriction on the prime weight, and Mertens in the form $\sum_{P^a<q\le P^b}t_q/q=b-a+o(1)$. This gives integration in $t$. Send $P$ to infinity before shrinking fixed losses and the sieve tolerance. For uniformity in $K$ one can work along any sequence with $K$ converging, trimming around limiting transitions.


## 3. Global upper bound by the complementary indices

Put $\mathcal R=\{1<i\le P:P^-(i)>P^{.05}\}$ and $\mathcal B=\mathcal R\setminus\mathcal C$. Thus $\mathcal B$ consists of the prime indices above the cutoff and the indices with at least seven factors. Let
$$
 \mathcal O=\frac1M \sum_{i\in\mathcal B}
 \sum_{\substack{q\mid N-i\\ \sqrt P<q\le P^{2/3}\ \text{or}\ q>P^{1-\tau}}}t_q ,
 \qquad
 E=\frac1M\sum_{i\in\mathcal R}e(i).
$$
The mass $\mathcal O$ is nonnegative. For fixed $x>1$ use the limiting count functions from [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md) §9.
$$
 H_1(x)=1,\qquad H_j(x)=\int_{j-1}^{x-1}H_{j-1}(w)\frac{dw}{w}
 \quad(x>j),\qquad H_j(x)=0\quad (x\le j,\ j\ge2).
$$
The count with $\Omega(i)=j$ and $P^-(i)>P^{1/x}$ is $(H_j(x)+o(1))M$. Set $H(x)=\sum_{7\le j<20}H_j(x)$ and $C(x)=\sum_{2\le j\le6}H_j(x)$ for $x\le20$. Then $|\mathcal B|/M=1+H(20)+o(1)$.

**Log mass through the square root.** On $\mathcal B$ the sum of $t_q$ for $q\mid N-i,\ q\le\sqrt P$ is $|\mathcal B|/2+o(M)$. Higher prime powers beyond the first contribute $o(M)$ to the logarithm. We will also use this for any subset of the rows with at least seven factors selected by membership of their least prime factor in an arbitrary set of primes.

Here are details for the uniform assertion. For primes use Bombieri–Vinogradov, as in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §2. For the products, repeated factors above $P^{.05}$ cost $O(P^{.95})$ rows. Arrange the factors in increasing order. In boxes group the smallest prime against the product of the others. Both scales $Y,Z$ are at least a constant times $P^{.05}$ and $YZ\ll P$. Both coefficient sequences are bounded by a constant depending only on the number of factors. The subset restriction is a weight of modulus at most one on the first variable. On prime moduli $q\asymp Q$ coprime to $N$ with $P^\epsilon\le Q\le P^{1/2-\epsilon}$ the sum of nonprincipal character terms costs
$$
 \ll\frac{\sqrt{(Q^2+Y)(Q^2+Z)YZ}}Q
 \ll Q\sqrt{YZ}+Y\sqrt Z+Z\sqrt Y+YZ/Q
$$
by Cauchy and the multiplicative large sieve, giving a power saving. The principal term replaces the indicator by $1/q$, with negligible cost since each row has boundedly many prime factors and $q\gg P^\epsilon$. For $q\mid N$ the congruence requires $q\mid i$. In this range there are $O_\epsilon(1)$ such primes, costing $O_\epsilon(P^{1-\epsilon})$ for actual and reference counts.

For the box restrictions one can separate the comparisons of the first prime with the least prime of the other factor and with $P$ divided by that factor exactly. Rank the values on both sides, giving ties equal rank. For $B$ possible ranks expand the indicator of rank differences in $[0,B-1]$ on the cyclic group of order $2B+1$. The sum of the absolute normalized Fourier coefficients is $O(\log P)$ by the geometric series bound. Each resulting weight is separated between the two variables. Summing over dyads and the finitely many multiplicities retains a power saving. Smaller moduli and the strip near $\sqrt P$ cost $O(\epsilon M)+o(M)$ by the elementary upper sieve on all rough indices, and the estimate on powers is the same as in §2 of the linked semiprime note. In particular no uniform prime number theorem for prime subsets is needed.

**An identity with a small error.** Put $a_K=K-1/2-\mu=K-5/6+\tau$. The total log mass of each complement is $K+o(1)$ uniformly. On $\mathcal B$ its normalized contribution inside $\mathcal J$ is therefore $(K-1/2)(1+H(20))-\mathcal O+o(1)$. Subtract the deficit of $\mathcal B$ from $E$ to obtain
$$
                   D+\mathcal O=a_K(1+H(20))+E+o(1).                 \tag{3}
$$

For any cutoff $1/y$ used below, write
$$
 \begin{aligned}
 E^+(K,y)&=y\int_{2/3}^1(F_0(yd)-f_0(10))\,dt,\\
 E^-(K,y)&=y\int_{2/3}^1(F_0(10)-f_0(yd))\,dt .
 \end{aligned}
$$
In particular
$$
                 -E^+(K,20)-o(1)\le E\le E^-(K,20)+o(1).            \tag{4}
$$
Indeed use both directions of the sieve in §2 at level $d$ on the actual sequence, and at exponent $10/y$ on the reference sequence by elementary rounding. The sifting exponent is $1/y$, so Mertens supplies the factor $y$ with the above normalization. Here $10/y<1$ and $d>2/y$. The integrands are nonnegative by the two monotone limits, so extending the **bounding integrals** from $1-\tau$ to one is harmless. No distribution estimate at $t=1$ is needed.

At the critical endpoint this yields, with the strict slack in the numerical enclosures,
$$
              .88108 < D+\mathcal O < .88418 .                      \tag{5}
$$
In particular a sufficient condition for $D\le .12$ there would be $\mathcal O\ge .76418$. Conversely $D\le .12$ requires $\mathcal O>.76108$. This locates the missing estimate in actual counts. The term $\mathcal O$ includes the prime witnesses themselves, and no such lower bound on $\mathcal O$ has been established.

**Uniform affine comparisons.** Write $L=y(11-4K)/18$, $T=y(12-5K)/12$ and $R=y(4-K)/6$. For either $G_0=F_0$ or $G_0=-f_0$, change variables on each side of $K/2$ to get
$$
 y\int_{2/3}^1 G_0(yd)\,dt
       =\frac{18}{7}\int_L^T G_0(v)\,dv+2\int_T^R G_0(v)\,dv .
$$
For $y=20$ the smallest argument is $10/3$. On this range $v^2|G_0'(v)|$ is nonincreasing by the delay equations. For example $(v^2F_0')'=v f_0'(v-1)\ge0$, with the corresponding conclusion for $-f_0$. The second derivative of the displayed expression divided by $y^2$ is
$$
 \frac8{63}|G_0'(L)|-\frac{25}{252}|G_0'(T)|-\frac1{18}|G_0'(R)|
 \ \ge\ |G_0'(L)|\left(\frac8{63}-\frac{25}{252}
                           -\frac1{18}(13/21)^2\right)\ge0 ,
$$
since $L/R\le13/21$. Thus both errors are convex in $K$. The checker gives the following outward bounds.

| $K$ | $E^+(K,20)$ upper | $E^-(K,20)$ upper | $a_K(1+H(20))+E^-(K,20)$ upper |
|---|---:|---:|---:|
| $5/3$ | .001535163 | .001547329 | .884178893 |
| $2$ | .046857515 | .047799913 | 1.283479866 |

Together with $\mathcal O\ge0$ these prove (1). The count bounds used are $10.169778305<C(20)<10.170325241$ and $.059130642<H(20)<.059145167$, with endpoints rounded outwards. The actual-count lower bound follows by subtracting the deficit from $\mu C(20)+o(1)$.


## 4. Absolute values by least prime factor

For $P^{.05}<p\le P^b$ first sum over all $i\le P$ with $P^-(i)=p$ without restricting the number of factors. Write $T_p$ for this normalized deficit. The terms $i=p$ cost $o(1)$ in total. For $y=1/t_p$ let
$$
 A_-(y)=\int_{2/3}^{1} f_0(yd-1)\,dt,\qquad
 A_+(y)=\int_{2/3}^{1} F_0(yd-1)\,dt.
$$
We claim
$$
 \sum_{P^{.05}<p\le P^b}|T_p|
 \le B_K(b)+o(1),\qquad
 B_K(b)=\int_{1/b}^{20}
  \max\{F_0(10)/3-A_-(y),\ A_+(y)-f_0(10)/3,\ 0\}\,dy .              \tag{6}
$$
The maximum is **after** integration in $t$. The choice of sign may depend on $p$ and the height, and must be fixed over all modulus dyads for that $p$.

**A common sieve cutoff in each cell.** Partition $.05<u\le b$ into fixed small cells $(\alpha,\beta]$. For a subset of primes in a cell put $i=pm$ and replace $P^-(m)\ge p$ by $P^-(m)>P^\alpha$. The latter condition may count an extra row with another prime $p'$ in the same cell below $p$. For each distinct pair the remaining factor has no prime divisor up to $P^\alpha$. The elementary upper sieve bounds its count by $O(P/(pp'\log P))$, since $pp'\le P^{.148}$. For instance use level $P^{.3}$. Both actual and reference log weights per index are bounded, so the normalized error on this cell is
$$
         O\left(\left(\sum_{P^\alpha<p\le P^\beta}1/p\right)^2\right).
$$
For a fixed mesh its limiting value is $O((\beta-\alpha)^2)$ by Mertens. Summing over cells gives a cost tending to zero with the mesh. This works for every choice of the prime subsets simultaneously and keeps the inserted prime strictly above the sifting cutoff.

**The remainder with a prescribed least prime.** On the variable $m$ and a prime dyad of moduli use exponent $d-\beta$ approached from below, sieve cutoff $P^\alpha$ and expected mass $(P/p)\sum_{q\asymp Q}t_q/q$. We have $3b<(11-4K)/18\le d$ for every entry of the table. Thus the square root condition holds with a fixed margin and the local densities are $1/l$. To see that the error can be estimated for an arbitrary subset of the $p$, use the argument of [ten factor marks](chatgpt-2026-12-19-ten-factor-marks.md) §2. Of the two total length exponents $1-t,d-(1-t)$, choose the larger and subtract $\beta$ on that side **before** applying the bilinear sieve. The larger exponent is at least $d/2>\beta$. Give both lengths small fixed losses on compact pieces away from the transitions. The two lengths for the sieve of $m$ are now common to every $p$ in the cell.

Since the coefficients of the bilinear remainder are independent of $p$, sum the signed errors over the chosen subset, incorporating $p$ into the shortened side. Its other factors lie below the common sifting cutoff, so the prime $p$ is recovered as the largest prime of the enlarged divisor. It cannot divide the other factor. This preserves both the product form of the two coefficients and the squarefree mask. The enlarged lengths fit §2, and no prime on the side with restricted prime support exceeds $P^{.1}$. This argument works separately for the two sieve signs. The errors are summable uniformly over the subsets. If the level $1-t$ is used elementarily, count one residue class for each enlarged divisor instead. At limiting transitions the trimming convention in §2 applies.

For the reference sequence sieve $m$ at exponent $10\alpha$ with the same cutoff. The sum of the rounding errors is negligible since $\beta+10\alpha\le11b<1$. By Mertens the sieve product gives a factor $1/\alpha$ with the normalized functions. Hence after letting the mesh shrink, the upper bound for the contribution of a positive sign is the integral in $t$ of $F_0(10)-f_0(d/u-1)$, against $du/u^2$. For the negative sign use $F_0(d/u-1)-f_0(10)$. In each case the omitted terminal strip can be added to the bounding integral by nonnegativity.

More precisely, take the subset on which $T_p\ge0$ and its complement in the cell. Bound each with its respective sign. They carry disjoint reciprocal sums $\sum 1/p$ adding to $\log(\beta/\alpha)+o(1)$. Bound the two coefficients by their maximum on the cell. By continuity as the mesh shrinks this yields (6) under $y=1/u$. This proof uses no equidistribution assumption about the signs of the individual $T_p$.

**Removing the terms with at least seven factors.** For each $p$ let $B_p$ be the normalized deficit on these terms and $m_p$ their count divided by $M$. For every subset $S$ of least primes, positivity, the total complement log and the uniform small-prime estimate of §3 give
$$
     -a_K\sum_{p\in S}m_p-o(1)\le\sum_{p\in S} B_p
                              \le \mu\sum_{p\in S}m_p+o(1) .
$$
Apply these inequalities on the two sign subsets. Since $a_K\ge\mu$, the combined cost is at most $a_K(H(20)-H(1/b))+o(1)$. This uses a difference of two nested **counts**. It does not assume cancellation of the two errors in (4). We have proved
$$
    \boxed{\displaystyle \sum_{P^{.05}<p\le P^b}|D_p|
       \le B_K(b)+a_K(H(20)-H(1/b))+o(1).}                         \tag{7}
$$
Both costs on the right are nondecreasing in $K$, by the monotonicity of the sieve functions and the decrease of $d$. It suffices to use the top height in each line. The fraction of indices in this slice tends to $1-C(1/b)/C(20)$.

| Maximum $K$ | $b$ | Upper bound on $B_K(b)$ | Upper bound including the removed terms |
|---|---:|---:|---:|
| $5/3$ | .074 | .069553520 | .114468071 |
| 1.70 | .070 | .057322370 | .101642434 |
| 1.80 | .065 | .063013467 | .107255598 |
| 1.85 | .060 | .045103089 | .082782055 |
| 2 | .055 | .044323096 | .071107699 |

These are enclosures of the limiting costs. The strict bounds in §1 leave room for the asymptotic errors.

## 5. A version using only absolute completion for distribution

Replace $d$ everywhere in §§2–4 by $d_0=(5-K-2t)/6$. This version does not use the bilinear sieve or the derivative improvement to the distribution level. We include the distribution argument for clarity.

On a dyad $Q=P^t$, for each $l\le P^{d_0-\eta}$ the error concerns the class $i\equiv N\bmod q$ on multiples of $l$, with main term $P/(lq)$. Sum the errors over prime $q$ with weights $t_q$ before taking the absolute value at $l$. Arbitrary divisor-bounded weights on $l$ are allowed, so this includes selecting the least prime as in §4 and grouping by the enlarged divisor $l=pe$. A power saving in this absolute sum suffices. Use $0<\eta$ small and the boundary convention in §2.

Here are the main steps, with the Fourier separation and completion of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3. Insert arbitrary signs on the divisors. On $l\asymp R$, the nonzero modes after Poisson on the index have phase $e^{2\pi\mathrm i hN\bar l/q}$, prefactor $P/(lq)$ and length $H'\ll P^{O(\xi)}RQ/P$. Separate the smooth factors in the scaled divisor, modulus and frequency by Fourier inversion at cost $P^{O(\xi)}$ from finitely many derivatives. Cauchy over prime moduli followed by extending the square to smooth integer moduli gives prefactor $P^{O(\xi)+o(1)}/(R^2 Q)$ after division by $P^2$. With $l_1=gu,l_2=gv,(u,v)=1$ the determinant is $k=h_1v-h_2u$ and the inverse modulus is $m=guv$. The zero determinant contributes $O(P^{O(\xi)+o(1)} Q/P)$ using $O(R H'\log(2R))$ frequency and divisor choices. Only nonzero frequencies are used at this step.

For $k\ne0$ the completed modulus sum has bound $P^{o(1)}\sqrt{N|k|/Q}$ up to a negligible error. Indeed reciprocity and Poisson in the modulus give Kloosterman sums of modulus $m$ with scale $Y=N|k|/(mQ)$ in the integral, and frequencies of size $J=N|k|/Q^2$. Here $K-t-2d_0=(4K-t-5)/3>0$, so $Y$ is large by a power. Outside the stationary frequencies integration by parts applies. The integral costs $O(Y^{-1/2})$ in the stationary range, and Weil–Estermann bounds the complete sums by $P^{o(1)}\sqrt{m(j,m)}$. Summing $(j,m)^{1/2}$ costs $O(J\tau_0(m))$ when the frequency range is nonempty, where $\tau_0$ is the divisor function. The prefactor $Q/m$ gives the claimed bound. The resulting normalized square is
$$
 \ll P^{O(\xi)+o(1)} \left(Q/P+(H')^2\sqrt{N H'R/Q}/Q\right).
$$
The second exponent before smoothing losses is at most $3(d_0-\eta)+t+(K-5)/2=-3\eta$. This proves the required saving on taking $\xi$ sufficiently small.

The integral of $yG_0(yd_0)$ is $3\int_{y(3-K)/6}^{y(11/3-K)/6}G_0(v)\,dv$. Convexity at $y=20$ follows from the decrease of $|G_0'|$ since the two endpoint slopes are equal. The global upper enclosures at $K=5/3,2$ are $.887403216,1.307151174$. For (7) at $K=5/3,b=.068$ one has $3b<(3-K)/6$ and the limiting cost is at most $.117874218$. This checks the weaker estimates of §1 separately.


## 6. What remains for a prime witness

Use the additional analytic inputs from §§7 and 9 of [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md) for this section. Let $W_1$ be the normalized log mass over prime indices of complement primes above $P$. Let $V_{>2/3}$ denote the **negative** of the prime-index deficit, up to $o(1)$ as in that note. For $y=20$ or $y=1/.074$ write $D(y,6)$ for the deficit over the two through six factors with cutoff $P^{1/y}$. The identity behind (4) gives
$$
      V_{>2/3}\le D(y,6)+E^+(K,y)+\mu H(y)+o(1).                   \tag{8}
$$
Indeed the full rough deficit includes the negative prime term, and the deficit of the omitted higher multiplicities is at most its reference count. At $y=1/.074$ we use (8) only at the critical height. The comparison in §7 of the linked calculation gives a concave lower bound on $V_{>2/3}+W_1$ up to $o(1)$ with endpoint margins at least $.149638686993$ and $.457266529228$. Subtract the upper errors in (8). For $y=20$ the endpoint lower bounds become $.128389060$ and $.390694550$ rounded down. By the convexity in §3,
$$
                       W_1+D>.1283+.78\Delta .                     \tag{9}
$$
In particular $D\le.12$ would imply $450 A_1>A_2$ with the witness counts of the earlier note, since $450(.0083+.78\Delta)>2.2K$, $W_1\le K A_1/M+o(1)$ and $A_2\le(\log9+o(1))M$.

For the critical height alone, applying (8) to the remaining indices directly yields
$$
        W_1+\sum_{p>P^{.074}}D_p>.0783 .                            \tag{10}
$$
The limiting lower bound rounds down to $.078351370$. The direct comparison is stronger than subtracting (2) from (9). It concerns witness existence. An upper bound of $.0783$ on the residual sum would force a witness, but this would not by itself prove $D\le.12$. For that latter target at $K=5/3$, (2) would suffice together with a residual bound of $.0055$. Neither bound on the remaining sum has been obtained.

## 7. Numerical verification

Run the linked Python file without optimization. It uses integer endpoints, rational arithmetic and directed rounding. For the delay equations it encloses each of $vF_0(v)$ and $vf_0(v)$ on the grid $G=54000$, with function values rounded outwards at scale $10^{22}$. On an integration cell the upper calculation for $F_0$ uses the right endpoint of $f_0$, while the one for $f_0$ uses the left endpoint of $F_0$. The lower calculation reverses these endpoints. Only the upper array of $F_0$ and the lower array of $f_0$ are needed for the subsequent integrations. Both can then use left rectangles, including the exact fractional length of any partial cell. The integrated maximum in (6) is nonincreasing in $y$, hence its left sum at mesh $1/500$ is an upper bound. For the counts $H_j$ the mesh is $1/18000$, taking opposite endpoints for the increasing numerator and decreasing reciprocal, including outward rounding of the evaluation points.

The script takes the two lower endpoint margins for $V_{>2/3}+W_1$ from the preceding checker only for §6. They are not used in (1)–(7). The code verifies the numerical inequalities. The analytic arguments require review and have not been formalized in Lean.

