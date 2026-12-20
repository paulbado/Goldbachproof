# Moving the least-factor cutoff with the modulus

**Wall II · 20 December 2026 · proposed bounds for review**

[Fixed cutoffs](chatgpt-2026-12-20-residual-band.md) · [Directed arithmetic](../../scripts/adaptive_residual_20261220.py)

Use the notation and analytic hypotheses of §§1–3 of the fixed-cutoff note, in particular its signed level $d(K,t)$. Let $Y=500/37$, $C_j(y)=\sum_{m=2}^j H_m(y)$, $C=C_6$, and $H(y)=\sum_{m\ge7}H_m(y)$. For a function $b(t)$ on $[2/3,1]$ put
$$
 D_j[b]=\frac1M\sum_{P^{2/3}<q\le P^{1-\tau}}t_q
   \sum_{\substack{1<i\le P,\ 2\le\Omega(i)\le j\\P^-(i)>P^{b(t_q)}}}
     (1/q-\mathbf1_{q\mid N-i}).
$$
We bound the **signed removed contribution** $D^*-D_j[b]$. Its reference share is the fraction of the original $1/q$ contribution removed, namely
$$
 \frac{\int_{2/3}^{1-\tau}(C(Y)-C_j(1/b(t)))\,dt}{\mu C(Y)} .
$$
With a moving cutoff this is a fraction of the weighted reference on pairs $(i,q)$. It need not equal the fraction of distinct indices.

Partition $[2/3,1]$ into intervals of width $1/3000$. On each cell with right endpoint $t'$, take
$$
 D=d(k,t'),\qquad b(t)=\max(b_0,D/s),\qquad y(t)=1/b(t).
$$
The cells are left open and right closed. Each choice below applies to every $5/3\le K\le k$. The alternative columns give different regions and their gains do not add. In every case for sufficiently large $P$,
$$
 D^*-D_j[b]<.078,\qquad W_1+D_j[b]>.00960 .
$$

| Maximum $k$ | $s$, retain through 6 | Share | $s$, retain through 5 | Share | $b_0$ for extension | $s$ for extension | Share |
|---|---|---|---|---|---|---|---|
| $5/3$ | 3.525 | 18.54% | 3.571 | 17.91% | .081 | 4.046 | 14.73% |
| 1.70 | 3.501 | 17.74% | 3.550 | 17.12% | .080 | 4.025 | 13.76% |
| 1.80 | 3.445 | 15.79% | 3.502 | 15.21% | .078 | 3.965 | 11.52% |
| 1.90 | 3.409 | 14.06% | 3.471 | 13.49% | .077 | 3.850 | 10.48% |
| 2 | 3.372 | 12.37% | 3.437 | 11.84% | .076 | 3.668 | 10.10% |

The first two choices take $b_0=.074$. The extension takes $j=5$ with the indicated larger floor. It contains all the removed terms from the fixed-cutoff table in the corresponding height range. All shares are strict lower bounds. For example at $K=5/3$, the first choice reaches $b>.1156$ on the first modulus cell. The extension reaches $b>.1007$ there and retains the floor $.081$ on every cell.

## The removed contribution

For a cell keep the constant $D$ and $y$ specified above. All actual levels $d(K,t)$ on that cell are at least $D$. The actual incidence count on all indices with least prime $p$ in $P^{.074}<p\le P^{1/y}$, **including higher multiplicities**, has lower bound per unit of $t$
$$
 J(D,y)=\int_y^Y f_0(wD-1)\,dw .
$$
This means a bound on the weighted sum over the cell divided by its width, after the normalization by $M$.

Indeed, partition $u=\log_Pp$ into small intervals $(\alpha,\beta]$. For $u<D/3$ use the lower sieve on $m=i/p$ with cutoff exponent $\alpha$ and level exponent approaching $d(K,t)-\beta$. As in §3 of the fixed-cutoff note, subtract $\beta$ from the longer bilinear length exponent before applying the sieve, then reinsert $p$ into that side of the remainder. The prime support condition holds since $\beta<D/3\le d(K,t)/3$. Both original exponents are nonnegative and the larger is at least $d(K,t)/2$. The square root condition follows from $2\alpha<d(K,t)-\beta$. Shrink the cells and level losses as in the earlier proof, discarding small neighborhoods of transitions first. The common cutoff error tends to zero by the same elementary rough count, since all cutoffs here are below $1/7$. The change $w=1/u$ gives the displayed integral by monotonicity. Where $u\ge D/3$, simply use zero since $f_0(D/u-1)=0$ there.

Discarding actual incidences on six-factor rows outside this least-factor range for $j=5$ can only increase our upper bound. To undo the inclusion of seven or more factors inside the range, charge their actual log mass once over all moduli, at most $(K-1/2)H(Y)+o(1)$ by the log estimate through the square root in §3 of [the previous deficit note](chatgpt-2026-12-19-deficit-upper.md). Thus
$$
 D^*-D_j[b]\le (k-1/2)H(Y)
 +\int_{2/3}^{1-\tau}\big(C(Y)-C_j(y)-J(D,y)\big)\,dt+o(1).
$$
The unrestricted upper bound on the remaining deficit is still needed.

## Direct lower bound for the retained contribution

Apply the rough upper sieve of §2 of the fixed-cutoff note to each modulus cell at cutoff $1/y$. If necessary, undersift the actual upper bound to exponent $(d(K,t)-\eta)/3$ as there. Put $R(y)=1+\sum_{m\ge2}H_m(y)$.
On rough rows the actual count per unit of $t$ is at most $y F_0(yd(K,t))$ in the integrated sense. Consequently the sum of actual counts over prime rows and the retained rows minus the latter's reference is at most
$$
 \int_{2/3}^{1-\tau} [y F_0(yd(K,t))-C_j(y)]\,dt+o(1).
$$
Subtract the prime reference $\mu$ and compare with the bound for $V-D^*$ in §2 of the fixed-cutoff note. Write $d=d(K,t)$. At each $t$,
$$
 \begin{aligned}
  &y F_0(yd)-C_j(y)-1-\left[Y(F_0(Yd)-f_0(10))+H(Y)\right]\\
  &\qquad\le C(Y)-C_j(y)-J(D,y).
 \end{aligned}
$$
Indeed $Yf_0(10)\le R(Y)=1+C(Y)+H(Y)$ by the elementary lower sieve and
$YF_0(Yd)-yF_0(yd)=\int_y^Y f_0(wd-1)\,dw\ge J(D,y)$ by the delay equation. This comparison uses the exact reference and requires no large reference level at the variable cutoff. It follows that
$$
 W_1+D_j[b]\ge .08146-\int_{2/3}^{1-\tau}
               [C(Y)-C_j(y)-J(D,y)]\,dt-o(1),
$$
using the certified comparison with the affine lower bound for $W_1+V$ at the original cutoff. The direct comparison avoids the upper charge for actual incidences of higher multiplicities.

## Numerical details

The script uses right endpoint levels and directed counts on a mesh of width $1/18000$. On each cell it integrates the existing lower envelope of $f_0$ by the change of variables $x=wD-1$. In the last cell the excess reference from integrating up to $1$ is harmless for the upper bound, while any excess subtraction of $J$ is restored explicitly. For the reference share the last cell is shortened to its actual length.
