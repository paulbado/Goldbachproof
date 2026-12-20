# A two-sided signed pair test by common dilation

**Wall II · 20 December 2026 · proposed proof for review**

[Original test](chatgpt-2026-12-20-crt-frequencies.md) · [Bounds for the original statistic](chatgpt-2026-12-20-b-actual.md) · [Finite checks](../../scripts/check_b_dilated.py)

## 1. What changes

Keep the original even heights, crossing sets $E(u)$, prime moduli $R_N$, signed terms $x_q$, coefficients $c_\alpha$ and ordered sum $\mathcal C(P)$. Write $R_N'=\{q\in R_N:q\nmid N\}$, $L=\log P$, $t=t(N)$ and $A=A_N=P/t$. We use only
$$
 |E(u)|\ll u^2L^2/P,\quad \sqrt P<t\le P^{.996},\qquad
 \mathcal C(P)=\sum_{N\in E}\left|\sum_{q\in R_N'}x_q(N)\right|^2+o(1)
$$
from [the common-height argument](chatgpt-2026-12-20-prescribed-crt.md) and §2 of the original test. A single failure $W_1(N,P)=0$ would force $\mathcal C(P)\ge4/9-o(1)$.

In the original proof the cost of extra shifts is nonnegative. We can make it negligible on average over a **single step shared by all heights**, retaining an exact comparison in both directions. The new statistic has a different frequency mask. No estimate comparing the original $\mathcal B(P)$ to this new statistic by $o(1)$ is needed or claimed.

Take
$$
 \mathscr S=\{1\le s\le\lfloor P^2\rfloor:\ q\nmid s
                     \text{ for every prime }\sqrt P<q\le P\},\qquad
 H_N^*=\frac{A_N^2}{L^{12}}.
$$
The steps are chosen without reference to the heights. The union bound and Mertens give $|\mathscr S|\ge(1-\log2-o(1))P^2$. Uniformly $H_N^*\ge P^{.008}/L^{12}\to\infty$, and $H_N^*<P<qr$.

At each $N$ use $\alpha=h/q,\ \beta=j/r$ for $q,r\in R'_N$ distinct and $0<h<q,\ 0<j<r$. Keep a pair only if, with $\theta=\alpha+\beta$,

* $0<\|s\theta\|<1/H_N^*$,
* $qr\|M(\alpha\pm\beta)\|>A^2/L^{12}$ for $M=1,N$ and both signs,
* $qr\|dM(\alpha\pm\beta)\|>A/L^8$ for $M=1,N$, both signs and every integer $1\le d\le A/L^8$.

Define the real signed sum
$$
 \mathcal D_s(P)=\sum_{N\in E}
  \sum_{\alpha,\beta\ {\rm kept}} H_N^*(1-H_N^*\|s\theta\|)
             \Re\big(c_\alpha c_\beta e(N\theta)\big).
$$
The phase retains the actual height. For every fixed ordered $q,r$ at most $2qr/H_N^*$ pairs satisfy the first condition because multiplication by $s$ permutes the units modulo $qr$ and the CRT gives distinct numerators. The ratio of the new half-width to the old one in the respective frequency coordinates is $L^{12}/(AP^{.001})\le L^{12}P^{-.005}$. The retained arcs generally have different centers.

We claim
$$
 \boxed{\ \frac1{|\mathscr S|}\sum_{s\in\mathscr S}
      |\mathcal D_s(P)-\mathcal C(P)|\ll L^{-6}.\ }             \tag{1}
$$
In particular the deterministic median is $\mathcal C(P)+O(L^{-6})$. Thus an upper bound $.44+o(1)$ for at least 51 percent of the steps would exclude even a single failure. Proving such a bound remains open. In (1) the comparison with $\mathcal C$ itself uses the quantitative errors of the original notes, recorded below.

## 2. Positive smoothing with a variable step

Write $H=H_N^*$ and $w_H(a)=(\sin(\pi a/H)/(\pi a/H))^2$ with value 1 at zero. Consider
$$
 Z_s=\sum_{N\in E}\sum_{a\in\mathbb Z}w_H(a)
                 \left|\sum_{q\in R_N'}x_q(N+sa)\right|^2.
$$
The lists of moduli are frozen at $N$. At $a=0$ the sum differs from $\mathcal C(P)$ by $O(L\sum_{N\in E}1/t)=O(P^{-.004}L^3)$. Indeed $\sum_q|x_q(N)|\ll1$ by factoring the complements, so the discarded diagonal costs $O(L/t)$ per height. The at most three removed columns $q\mid N$ have the same total upper bound. We used dyadic summation of the crossing count, which also gives
$$
      \sum_{N\in E} t^{-2}\ll L^3/P,\qquad
      \sum_{N\in E} H_N^*\ll P/L^9.                              \tag{2}
$$

Fix a nonzero $a$. For the columns $q\nmid a$, the fractions $ah/q\bmod1$ are distinct, with separation at least $P^{-2}$. By positivity extend the sum of squares from $\mathscr S$ to all integers through $P^2$ and apply the dual [additive large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf). Writing $\mathbb E_s$ for the uniform average on $\mathscr S$ gives
$$
 \mathbb E_s\left|\sum_{q\in R_N',\,q\nmid a}x_q(N+sa)\right|^2
      \ll \sum_{q\in R_N'}\sum_{h=1}^{q-1}|c_{h/q}|^2\ll L^2/P.
$$
The last bound sums (8) of the original test over the doubling blocks. Applying the same argument separately to each column and adding gives the identical upper bound for the sum of individual squares. For $q\mid a$ use
$$
     \sum_{q\in R_N',\,q\mid a}|x_q(N+sa)|
                   \ll \log(2|a|)/t
$$
by counting integers in a residue class and factoring $|a|$. This handles their individual squares as well. Since $t>\sqrt P$ and
$$
   \sum_{a\ne0}w_H(a)\log^2(2|a|)\ll H\log^2(2H)\ll HL^2
$$
by quadratic decay, the mean contribution of all extra shifts is $O(L^2\sum_N H_N^*/P)=O(L^{-7})$. The full equal-modulus diagonal in $Z_s$ obeys that bound plus the central $O(P^{-.004}L^3)$. Both costs are nonnegative.

## 3. Deleting frequencies after dilation

The triangular transform of $w_H$ gives the multiplier
$$
                K_s(\theta)=H(1-H\|s\theta\|)_+.
$$
For distinct moduli $\theta$ is a unit fraction in the sense that its numerator is coprime to $qr$. In particular no zero mode occurs for $s\in\mathscr S$. Uniformly in this pair,
$$
                  \mathbb E_s K_s(\theta)\ll1.
$$
Indeed a complete period of length $qr$ contributes at most $H(1+2qr/H)\le3qr$. Enlarge to complete periods in $[1,\lfloor P^2\rfloor]$, using nonnegativity and $qr\le P^2$.

For denominator blocks $Q\le R$ take the graph of the exclusions
$$
            qr\|dM(\alpha\pm\beta)\|\le B,\qquad 1\le d\le D .
$$
By (9) of the original test its sum of $|c_\alpha c_\beta|$ is
$$
       \ll (L/P)D(B+\sqrt{BR/Q}).
$$
Indeed multiplication by $dM$ permutes the residues in each column since $d<\sqrt P$ and those columns are prime to $N$. At each $d$, spacing bounds the two degrees by $1+8BR/Q$ and $1+8BQ/R$. Apply Cauchy on the edges and (8) of that note. Since $R/Q\ll A$, for $(D,B)=(1,A^2/L^{12})$ or $(A/L^8,A/L^8)$ the last factor $D(B+\sqrt{BR/Q})$ is $O(A^2/L^{12})$ for large $P$, using $A\ge P^{.004}$.

After averaging the multiplier, summing both signs, both orders, $M=1,N$ and the block pairs, the mean absolute removal cost is at most
$$
            \ll \frac{L^3}P\sum_N \frac{A_N^2}{L^{12}}
                       \ll L^{-6}
$$
by (2). Together with §2 this proves (1). Markov's inequality also shows that a proportion $1-O(L^{-3})$ of the steps have error $O(L^{-3})$. The averaging is over an auxiliary parameter only. All heights in the prescribed test are included simultaneously.

Run `python3 scripts/check_b_dilated.py` at the repository root for finite checks of the transform, masks, ratio and exponents. The asymptotic estimate is an analytic argument, outside Lean.
