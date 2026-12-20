# The residual deficit on the entire height band

**20 December 2026 · Wall II · analytic proposal for review**

[Directed arithmetic](../../scripts/residual_band_20261220.py) · [previous deficit](chatgpt-2026-12-19-deficit-upper.md) · [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md) · [combined levels](chatgpt-2026-12-19-combined-levels.md)

## 1. Prescribed heights

Let $N=P^K$ be even, $5/3\le K\le2$, $M=P/\log P$, $t_q=\log_P q$, $\tau=10^{-5}$, $\mu=1/3-\tau$. In this note $q,\ell,p$ denote primes. Set
$$
 e(i)=\sum_{P^{2/3}<q\le P^{1-\tau}}t_q(1/q-\mathbf1_{q\mid N-i}),\qquad
 D_j(b)=\frac1M\sum_{\substack{1<i\le P\\P^-(i)>P^b\\2\le\Omega(i)\le j}}e(i),
 \qquad W_1=\frac1M\sum_{\ell\le P}\sum_{\substack{q>P\\q\mid N-\ell}} t_q .
$$
The subscript $j$ is an **upper cutoff**, with multiplicities counted. Write $D^*=D_6(.074)$. Under the earlier analytic estimates specified in §2, for every sufficiently large $P$,
$$
 \boxed{W_1+D^*>.08146,\qquad W_1+D_5(.074)>.06335,\qquad
        W_1+D_5(.081)>.01339.}                                      \tag{1}
$$
At $K=5/3$ the first bound improves to $.08160$. Thus the previous proposed target of $D^*\le.0783$ would suffice on the **whole band**. It would imply $W_1>.00316$ and $1400 A_1>A_2$ by $W_1\le K A_1/M+o(1)$ and $A_2/M\le\log 9+o(1)<2.2$, with the squarefree coprime counts and cutoff $P^{.1}$ from §7 of the two-frequency note. A positive $W_1$ excludes the all-smooth prime family. The needed upper bound on the entire deficit at a prescribed height is still open.

The following are **upper bounds on the removed part** $D^*-D_5(b)$. They include all six-factor indices and all terms with smallest factor at most $P^b$. The last column gives a lower bound on their share by number of indices in $D^*$. A share by count need not equal a share of the deficit.

| Maximum $K$ | $b$ | Sum of absolute values by least prime through $P^b$ | Upper bound on $D^*-D_5(b)$ | Share |
|---|---|---|---|---|
| $5/3$ | .081 | .05954 | .07058 | 10.41% |
| 1.70 | .080 | .05805 | .06991 | 9.14% |
| 1.80 | .078 | .05486 | .06854 | 6.50% |
| 1.90 | .077 | .05164 | .06632 | 5.13% |
| 2 | .076 | .04537 | .06112 | 3.73% |

## 2. The signed distribution level used for (1)

Use the result of §7 of the two-frequency note including all its analytic inputs. It bounds the prime excess $V=-\sum_{\ell\le P}e(\ell)/M$ via
$$
 V+W_1\ge B(K)-o(1),\quad
 B(K)=.149638686993+3(K-5/3)(.457266529228-.149638686993)
$$
by concavity of the lower comparison. For $2/3\le t\le1$ take $d=(6-K-3t)/6+g$ with the following gains.

| $t/K$ interval | $g$ | Remainder input |
|---|---|---|
| $[1/3,5/13]$ | $(2K-3t)/66$ | combined levels §2 |
| $[5/13,25/52]$ | $(20K-39t)/390$ | two frequencies (4) |
| $[25/52,1/2]$ | $(8K-15t)/246$ | combined levels §2 |
| $[1/2,27/52]$ | $(15t-7K)/246$ | combined levels §2 |
| $[27/52,3/5]$ | $(39t-19K)/390$ | two frequencies (4) |

The first gain is the minimum in $g_-$ on its indicated interval, since $t\ge 2/3$ and $K\ge 5/3$. All intervals are within the ranges quoted, since $25/52>17/37$ and $27/52<20/37$. Adjacent levels agree, and each is nonincreasing in both variables. We approach the levels from below and discard arbitrarily small neighborhoods of the transitions as in §2 of the previous deficit note.

Write $F_0=e^{-\gamma}F$ and $f_0=e^{-\gamma}f$ for the normalized linear sieve functions. For $y=1/b$ with $.074\le b\le.081$ the total normalized excess on rough indices, actual minus reference, is at most
$$
 E^+(K,y)+o(1),\qquad E^+(K,y)=y\int_{2/3}^1 (F_0(yd)-f_0(10))\,dt .
$$
To justify the prime support of the signed bilinear remainder, in the actual upper sieve use cutoff exponent $\min(b,(d-\eta)/3)$ and level exponent $d-\eta$. This enlarges the sifted set if necessary. The cost is unchanged in the limit because $s F_0(s)=2$ for $0<s\le3$. For the reference use the actual cutoff $b$ with exponent $10b<1$. Integrating the nonnegative difference up to one only enlarges the error. This argument uses only the upper bound on the actual count. It does not use an enlarged sifted set for a lower bound.

As in §3 of the previous deficit note, put $H_1(y)=1$ for $y>1$ and $H_r(y)=\int_{r-1}^{y-1} H_{r-1}(s)\,ds/s$ for $y>r\ge2$, with $H_r(y)=0$ for $y\le r$. The count with $r$ factors and lower cutoff $P^{1/y}$ divided by $M$ tends to $H_r(y)$. The excess on the omitted multiplicities is at least minus their reference contribution, so
$$
 W_1+D_j(b)\ \ge\ B(K)-E^+(K,1/b)-\mu\sum_{r>j}H_r(1/b)-o(1).        \tag{2}
$$
In particular the lower bounds in (1) come directly from the rough counts. They do not spend the cost of a triangle inequality over the small factors.

## 3. Absolute values by least factor

Let $D_p$ be the normalized contribution to $D^*$ of indices with least factor $p$. Use the older two-sided level
$$
 d_0=(6-K-3t)/6+\max(0,(2t-K)/18)
$$
from §§2 and 4 of the previous deficit note. Its permitted prime support through $P^{.1}$ suffices. Write $Y=500/37$, $H(y)=\sum_{r\ge7}H_r(y)$ and $C(y)=\sum_{r=2}^6 H_r(y)$. Then
$$
 \begin{aligned}
 \sum_{P^{.074}<p\le P^b}|D_p|
 &\le \int_{1/b}^{Y}\max\left\{
 \frac{F_0(10)}3-\int_{2/3}^1 f_0(yd_0-1)\,dt,\ 
 \int_{2/3}^1 F_0(yd_0-1)\,dt-\frac{f_0(10)}3,\ 0\right\}dy\\
 &\quad +(K-5/6+\tau)(H(Y)-H(1/b))+o(1).
 \end{aligned}                                                     \tag{3}
$$

Here is the change to the proof of (7) in the previous note. We only require $2b<\min_t d_0=(11-4K)/18$ and $11b<1$. Partition the least exponent into fine cells $(\alpha,\beta]$ and write $i=pm$. Replace $P^-(m)\ge p$ by $P^-(m)>P^\alpha$. Two distinct primes in the cell give an error bounded by a constant times the square of the cell's prime harmonic sum, since $pp'\le P^{.162}$ and the remaining variable is rough. The terms with $m=1$ are negligible. The longer side of the bilinear split is at least $d_0/2>\beta$ in exponent, so one can subtract $\beta$ there and reinsert the marked prime on that side for the chosen sign subset, exactly as in the earlier proof. The other prime factors on either side are below the inserted prime.

Write $D=d_0-\beta-\eta$ for the sieve level exponent on $m$. If $D>2\alpha$, sift at $P^\alpha$. Otherwise use zero for the lower bound and sift at $P^{D/3}$ for the upper bound. The latter only enlarges the count and gives the same upper cost since $sF_0(s)=2$ up to three. The lower function vanishes up to two. This step removes the earlier restriction $3b<\min_t d_0$. The reference level $10\alpha$ is available by $11b<1$. The coefficients are common across primes in a cell, and the bilinear remainders sum with either sign subset of least primes. The sign is fixed for each $p$ across the modulus sum.

Let the losses and mesh tend to zero after $P$ tends to infinity. Mertens gives $du/u^2$ with $u=\log_P p$, becoming $-dy$. The two costs in (3) correspond to the two signs after integrating over the modulus exponent. Removing the terms of multiplicity at least seven costs the last term of (3) by the uniform log estimate through $\sqrt P$ in §3 of the previous note, applied to each sign subset. Both terms of the bound are nondecreasing in $K$.

All six-factor terms with least prime above $P^b$ have total deficit bounded above by $\mu H_6(1/b)+o(1)$ by positivity. This proves the table using (3), with share $1-\sum_{r=2}^5 H_r(1/b)/C(Y)$. This last step bounds a signed contribution, so the absolute values in column three do not extend to the entire fourth column.

## 4. Reproduction

Run `python3 scripts/residual_band_20261220.py` from the repository root. The independent variable $K$ is partitioned into 1000 cells of width $1/3000$. Use $B$ at each left endpoint and the increasing $E^+$ at the right endpoint. The latter is evaluated on each affine piece by the change of variables $s=yd$ and the directed prefix integrals from the preceding checker. At $Y=500/37$ the maximum-cost endpoint values of $E^+$ at $5/3,2$ are bounded above by $.066284975,.316359146$ respectively. The smallest cell bound in (2) with $j=6$ rounds down to $.081468916$. The count mesh has width $1/18000$, the sieve-function mesh $1/54000$ and the outer integral in (3) uses left rectangles of width at most $1/1000$ since the integrand decreases. The program verifies the numbers given the analytic inputs. The separate [Dirichlet GRH calculation](chatgpt-2026-12-20-grh-full-pairs.md) is not used here.

## 5. Separate absolute values in both primes

For each prime $p$ in $P^{.074}<p\le P^{.08}$ put
$$
 \mathcal C_p=\{i\le P:P^-(i)=p,\ 2\le\Omega(i)\le6\}.
$$
For prime $q$ with $2/3<t_q\le .80$, set
$$
 D_{p,q}=\frac{t_q}{M}\sum_{i\in\mathcal C_p}
             (1/q-\mathbf1_{q\mid N-i}).
$$
Then, for every integer $N$ and all sufficiently large $P$,
$$
                 \sum_{p,q}|D_{p,q}|<.07550.
$$
The absolute values here precede both prime sums. The stronger constant uses the last paragraph. Only the prime number theorem, Mertens and the classical dimension-one linear sieve enter the proof.

Write $X=P/(pq)$, $R_p=p|\mathcal C_p|/M$ and $A_{p,q}=(\log P)\#\{i\in\mathcal C_p:q\mid N-i\}/X$. Thus $D_{p,q}=t_q(R_p-A_{p,q})/(pq)$. Counting $m=i/p\le P/p$ with $P^-(m)\ge p$ gives
$$
 R_p\ge\frac{\sum_{j=1}^5 H_j(11.5)}{.926}+o(1)>6.94,
 \qquad \sum_p R_p/p=C(500/37)-C(12.5)+o(1)<.566876359 .
$$
Indeed $p\le(P/p)^{1/11.5}$, so the first bound uses a single fixed cutoff in the variable $P/p$. The lower count for the numerator is $6.43405977$.

The actual sequence is a single progression $m\equiv N\bar p\pmod q$. Divisibility by $d<q$ has count $X/d+O(1)$ uniformly in the class, even for $q\mid N$. Put $d_*=\min(.92-t_q,.222)$. Use sieve level $P^{d_*-\eta}$ with fixed small loss, sifting to $P^{(d_*-\eta)/3}<p$. As $X\ge P^{d_*}$, the rounding errors are negligible. The identity $3F_0(3)=2$ gives $A_{p,q}\le 2/d_*+o(1)$ as the losses tend to zero. Consequently
$$
 |R_p-A_{p,q}|\le R_p+[2/(.92-t_q)-13.88]_++o(1).
$$
Here $2/.222<13.88<2R_p$. Use Mertens on $t_q/q$ and $1/p$. Integrating the positive part with $x=2/13.88$ bounds the limiting total by
$$
 .566876359(.80-2/3)+\log(80/74)\left(2\log(x/.12)-13.88(x-.12)\right)<.078042 .
$$
The rectangle omits larger least factors and larger moduli.

### A lower bound on each incidence count

For $t_q\le .70$ one also has $A_{p,q}>.32$, with a stronger $A_{p,q}>1.97$ for $t_q\le .68$. Put $z=.08$, $r=.926$, and take $D_0=.24,v=.21$ for $t_q\le .68$, or $D_0=.22,v=.204$ for $.68<t_q\le.70$. We have $X\ge P^{D_0}$, $m\le P^r$. Sift out primes up to $P^z$ and subtract the weights
$$
  \frac{1}{6-r/v}\sum_{l\mid m,\ z<t_l\le v}(1-t_l/v)
$$
with $l$ prime. They reach at least one when $\Omega(m)\ge6$ by summing over prime factors with multiplicity and discarding terms with $t_l>v$. The only exceptions are multiples of $l^2$ in the marked range, whose total count is $O(XP^{-z}+P^v)=o(X/\log P)$. Remove the term $m=1$.

Use the lower sieve at level exponent $D_0-\eta$ and cutoff exponent $z$. On multiples of $l$ use the upper sieve at exponent $D_0-t_l-\eta$, sifting to $P^{(D_0-t_l-\eta)/3}$ since $D_0-z<3z$. The rounding errors summed over all sieve divisors, including marked ones, are $O(P^{D_0-\eta+o(1)})$. Send the small fixed loss $\eta$ to zero after taking the limit. Since $2<D_0/z<4$, the initial formulas of the two sieve functions and Mertens yield
$$
 A_{p,q}\ge\frac{2}{D_0}
 \left(\log(D_0/z-1)-
 \frac{\log(v/z)+(D_0/v-1)\log((D_0-v)/(D_0-z))}{6-r/v}\right)+o(1).
$$
The constants are greater than $1.9726$ and $.3205$, respectively. On $t_q\le.70$ we have $2/d_*+1.97\le 2/.22+1.97<13.88$. Thus these lower bounds can be subtracted directly from the earlier absolute error bound on their respective ranges. The improved limiting total is less than $.075495$ after subtracting $\log(80/74)(1.97(.68-2/3)+.32(.70-.68))$ from the displayed expression before rounding.

