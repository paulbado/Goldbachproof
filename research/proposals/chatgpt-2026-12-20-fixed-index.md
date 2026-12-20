# Large prime factors with the previous index prescribed

**Wall II · 20 December 2026 · proposed proof for independent review**

[Rank chain](../../Goldbach/WilliamsonMurIIBridge.lean) · [Intervals excluding first failures](chatgpt-2026-12-20-first-rank-intervals.md) · [Integer checks](../../scripts/check_first_rank_intervals.py)

## 1. Result

Let $P$ be a prime tending to infinity and $p$ its preceding prime. Fix **any** odd $1\le j\le p$, possibly depending on $P$. We prove a lower bound for actual prime indices $i$ and actual prime factors $q>P$ at
$$
                         N=bp+j.
$$
No minimality, earlier-rank success, RH or conjectural distribution estimate is used. The averaging variable is the odd cofactor $b$, with $j$ held fixed throughout the average. The case $j=3$ is of particular interest. The single row $N-3=bp$ can supply a witness at **every** smaller odd prime rank without supplying a factor above $P$ when $b<p$. We obtain witnesses from other rows.

Write $L=\log P$, $M=P/L$. For each such $N$ put
$$
 \begin{aligned}
 A_j(b)&=\#\{3\le i\le p:\ i\ne j,\ i\text{ prime},
                     \ \exists q>P\text{ prime},\ q\mid bp+j-i\},\\
 W_1(N,P)&=\frac1P\sum_{\substack{3\le i\le P\\ i\text{ prime}}}
                     \sum_{\substack{q>P,\ q\mid N-i\\ q\text{ prime}}}\log q .
 \end{aligned}
$$
Let $5/3\le\kappa\le2$ be the fixed exponent of the height scale. Take $B\asymp P^{\kappa-1}$, $D\asymp P^\gamma$, $D\le B$, $\gamma\le\kappa-1$. Write $\mathbb E_b$ for the mean on odd integers in $[B,B+D)$, of which there are $D/2+O(1)$. In each line below take $v=(\kappa+\gamma+1/2)/2$.

| Assumptions | Lower endpoint $u$ |
|---|---|
| $\gamma>(\kappa-1/2)/3$ | $\kappa-\gamma$ |
| $\gamma>(\kappa-1/4)/3$ | $1$ |

In either case,
$$
 \boxed{\quad
 \mathbb E_b\frac{A_j(b)}M\ \ge\ \log(v/u)-o(1),\qquad
 \mathbb E_b W_1(bp+j,P)\ \ge\ v-u-o(1).
 \quad}                                                        \tag{1}
$$
The bounds are uniform in $j,B,D$ with fixed scale constants and fixed exponents. The intervals may be taken inside the residual band by choosing $B,D$ accordingly. The parameter $\kappa$ specifies a scale, not an assertion that every height has exactly the same logarithm.

For $0\le c<\log(v/u)$, since $A_j(b)/M\le1+o(1)$ by the prime number theorem and $W_1\ge A_j(b)/M$, the proportion of these odd $b$ with $W_1(bp+j,P)>c$ is at least
$$
                      \frac{\log(v/u)-c}{1-c}-o(1).             \tag{2}
$$
In particular, for $\kappa=5/3$ and $c=.0004$ we obtain the following strict lower bounds for all sufficiently large $P$.

| $\gamma$ | $(u,v)$ | Mean $W_1$ lower bound up to $o(1)$ | Proportion above $.0004$ |
|---|---|---|---|
| $2/5$ | $(19/15,77/60)$ | $1/60$ | $>1.2\%$ |
| $1/2$ | $(1,4/3)$ | $1/3$ | $>28.7\%$ |
| $2/3$ | $(1,17/12)$ | $5/12$ | $>34.8\%$ |

For instance choose $B=P^{5/3}/p$ and $D=P^{1/2}$. This proves the middle line starting at the critical edge for each $j$ separately. It does not require a large interval of consecutive heights in the same residue class, since consecutive odd values of $b$ change $N$ by $2p$. It gives no guarantee for a single prescribed $b$.

## 2. Products in a short interval

Fix a small $\eta>0$ with $u+\eta<v-\eta$ and restrict to primes
$$
                   P^{u+\eta}<q\le P^{v-\eta}.
$$
Partition this range into intervals $(Q,Q+R]$ of relative length comparable to $D/(BL^2)$. More precisely, first divide its logarithm into equal subintervals of length between $(\log 2)/2$ and $\log 2$, then divide each of these into $J=\lceil(B/D)L^2\rceil$ equal pieces. Thus
$$
                R\asymp QD/(BL^2).
$$
On each interval take **all odd integers** $k$ with
$$
             \frac{(B+1)p}{Q}<k\le\frac{(B+D-1)p}{Q+R}.
$$
The length of this interval is
$$
           T=\frac{Dp}{Q}\big(1+O(L^{-2}+D^{-1})\big).
$$
Indeed the numerator after putting the endpoints over a common denominator is $p((D-2)Q-(B+1)R)$. The odd count is $T/2+O(1)$.

Let $I$ be the odd primes $i\le p$ other than $j$. If
$$
                   qk\equiv j-i\pmod p,\qquad i\in I,            \tag{3}
$$
then $b=(qk+i-j)/p$ is an integer in $[B,B+D)$, and it is odd. Indeed $|i-j|<p$, and $(B+1)p<qk\le(B+D-1)p$. Each triple contributes to $A_j(b)$. Distinct triples give distinct $(b,i)$ because $q>P^{1+\eta}$ and $bp+j-i=O(P^2)$ exclude two such prime factors. The contribution to $W_1$ is $\log q/P$. These are genuine positive contributions at the prescribed residue $j$.

## 3. Character estimate over adjacent boxes

All characters here are multiplicative modulo the prime $p$, extended by zero on nonunits. Write $F_\chi,G_\chi,H_\chi$ for the sums of $\chi(q),\chi(k),\overline{\chi(j-i)}$ over these primes $q$, odd integers $k$ and indices $i\in I$, respectively. The number of triples is
$$
                \frac{1}{p-1}\sum_{\chi\bmod p} F_\chi G_\chi H_\chi .
$$
The prime $q$ exceeds $p$, the integers $k$ satisfy $1\le k\ll P^{\kappa-u-\eta}=o(p)$, and the $j-i$ are distinct nonzero residues. The principal term is therefore exactly
$$
              \frac{\#\{q\}\cdot\#\{k\}\cdot |I|}{p-1}.             \tag{4}
$$

Group the $J$ boxes in one of the larger intervals in §2. Write $Q_*$ for the left endpoint of that larger interval, $z=\log_P Q_*$, $R_*=Q_*/J$, $T_*=Dp/Q_*$. The lengths $R,T$ in the group are comparable to $R_*,T_*$. We have
$$
   R_*=P^{z+1+\gamma-\kappa+o(1)},\quad
   T_*=P^{\gamma+1-z+o(1)},\quad
   JT_*^2=P^{\kappa+\gamma+1-2z+o(1)}.
$$
Both $R_*$ and $T_*$ grow by fixed positive powers of $P$. In particular $z\le v-\eta$ and $\gamma+1-v=(\gamma+3/2-\kappa)/2>0$ by the range of $\gamma$ and $\kappa\le2$.

Index the boxes by $a$. Apply [Xuancheng Shao, *Character sums over unions of intervals*, Theorem 1.1](https://arxiv.org/pdf/1302.0348#page=1) for the prime modulus $p$. For every nonprincipal $\chi$ (hence primitive) and fixed integer $r\ge2$ such that $\gamma+1-z\ge1/(2r)$, the result gives
$$
             \sum_{a=1}^J |G_{a,\chi}|^{2r}
          \ll_{r,\xi} P^{1/2+1/(2r)+\xi} T_*^{2r-2}             \tag{5}
$$
for arbitrarily small fixed $\xi>0$.

Here are the spacing details. First take the sum on a whole interval of integers, then subtract the sum on the even integers by dividing both endpoints by 2 and multiplying the new sum by $\chi(2)$. In either application the successive left endpoints before rounding are separated by
$$
             \asymp Bp/(Q_*J)\asymp T_*/L^2.
$$
The same lower bound up to constants holds after rounding down. All starting points are between 0 and $p-1$ since $k=o(p)$. Choose an integer length cap $\lceil C T_*\rceil$ dominating all the lengths and at least $p^{1/(2r)}$, with $C$ sufficiently large for the fixed scale constants. The cap is less than $p$ for large $P$. Separate the starts by their position modulo $\lceil C' L^2\rceil$ in increasing order, so each subsequence has spacing at least the cap. Apply Shao to each subsequence with this common cap, absorbing the logarithmic number of subsequences into $P^\xi$. The two applications give (5) by the triangle inequality.

Hölder now gives
$$
 \sum_a |G_{a,\chi}|^2\ll_{r,\xi} J T_*^2
       \left(\frac{P^{1/2+1/(2r)+\xi}}{JT_*^2}\right)^{1/r}.
$$
Write $\langle\cdot\rangle$ for the sum over nonprincipal characters divided by $p-1$. Orthogonality gives
$$
   \left\langle\sum_a|F_{a,\chi}|^2\right\rangle
        \ll J R_*(1+R_*/p),\qquad \langle |H_\chi|^2\rangle\le |I|\le p .
$$
The first estimate counts pairs of primes in one box in the same residue class, using only the length of the box. Applying Cauchy–Schwarz over $(a,\chi)$ to $F_{a,\chi}$ and $G_{a,\chi}H_\chi$ therefore bounds the total absolute error in the group by
$$
 \sum_a\left|\left\langle F_{a,\chi}G_{a,\chi}H_\chi\right\rangle\right|
 \ll_{r,\xi} J R_* T_* \sqrt{1+p/R_*}
       \left(\frac{P^{1/2+1/(2r)+\xi}}{JT_*^2}\right)^{1/(2r)}.      \tag{6}
$$
No lower estimate for primes in an individual box is needed. The saving is uniform, as follows. Omitting $\xi/(2r)+o(1)$, the exponent after $JR_*T_*$ is
$$
 E_r(z)=\frac{(\kappa-\gamma-z)_+}{2}
          +\frac{2z-\kappa-\gamma-1/2+1/(2r)}{2r}.
$$

* For $z\ge\kappa-\gamma$, take one sufficiently large $r$ with $1/(2r)<\min(\eta,\gamma+1-v)$. Then $E_r(z)\le-\eta/(2r)$ by $z\le v-\eta$.
* Only the second line of §1 needs $z<\kappa-\gamma$. If $z\le\gamma+3/4$, take $r=2$. The length condition holds and $E_2(z)=(\kappa-3\gamma-1/4)/4<0$.
* In the remaining case $\gamma+3/4<z<\kappa-\gamma$, take $r=3$. We have $\gamma+1-z>2\gamma+1-\kappa>5/6-\kappa/3\ge1/6$. Furthermore
$$
 6E_3(z)=2\kappa-4\gamma-z-1/3
       <2\kappa-5\gamma-13/12 < (\kappa-2)/3\le0 .
$$
The strict margin follows from the fixed inequality $3\gamma>\kappa-1/4$, including for $\kappa=2$.

Taking $\xi$ sufficiently small, the error in a group is $O(JR_*T_*P^{-\delta})$ for some fixed $\delta>0$. Since $JR_*T_*=Dp$ and there are $O(L)$ groups, the total error is $o(DM)$. This also holds with each box count multiplied by $\log Q/L$, by the absolute error bound (6).

## 4. Summation

For every prime $q$ in a box its odd count $\#\{k\}$ is $(1+o(1))Dp/(2q)$ uniformly. On summing (4), using $|I|\sim M$ and dividing by $(D/2+O(1))M$, we obtain
$$
 \mathbb E_b A_j(b)/M\ \ge\
          \sum_{P^{u+\eta}<q\le P^{v-\eta}}\frac1q-o(1)
           =\log\frac{v-\eta}{u+\eta}-o(1)
$$
by Mertens' theorem. For $W_1$ use the lower weight $\log Q/L$ on each box. Its difference from $\log q/L$ is $o(1)$ uniformly, so the corresponding prime sum by partial summation is $v-u-2\eta+o(1)$. Taking lower limits first and then letting $\eta$ decrease to zero proves (1). Formula (2) follows by splitting the mean of $A_j/M$ according to whether $W_1>c$.

The argument rules out failure for a positive proportion on each such progression. A particular exceptional height could remain among the other values of $b$.

## 5. Reproducible checks

The [integer script](../../scripts/check_first_rank_intervals.py) checks the table by using the first 15 positive terms of $2\sum_{n\ge0}x^{2n+1}/(2n+1)$ with $x=(v-u)/(v+u)$ as a rational lower bound for $\log(v/u)$. It separately checks the injection in §2 for $P=1013$, $p=1009$, $B=103$, $D=32$, taking boxes of width 100 over $1013<q\le10013$. For $j=3$ the 614 distinct pairs obtained all belong to the 782 pairs found by direct trial division in the full prime range. These finite choices test the map and the count. They are not used to infer (1).
