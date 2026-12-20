# A percentage test for actual incidences at the prescribed height

**20 December 2026 · Wall II · analytic proposal for independent review**

[Directed arithmetic](../../scripts/full_range_transfer_20261220.py) · [Transfer to prime samples](chatgpt-2026-12-20-propagation.md) · [Translation model](chatgpt-2026-12-20-translated-marginals.md)

## 1. Test and bounds

Let $N=P^K$ be even, $5/3\le K\le2$, $L=\log P$, $M=P/L$, $t_q=\log_P q$ and $q$ prime. This test uses **all** $\sqrt P<q\le P$. The percentages concern log mass on composite indices. They are distinct from the multiplier in the original prime-pair question and from the deficit with fixed cutoff $.074$ on the shorter modulus interval.

For $j=4,5,6$ use the following lists, read in order on the fifteen intervals $((15+k)/30,(16+k)/30]$, $0\le k<15$. Each entry is $1000b_j(t)$.

| $j$ | Entries |
|---|---|
| 4 | 125, 117, 112, 108, 105, 105, 100, 95, 91, 86, 82, 79, 75, 72, 69 |
| 5 | 124, 115, 111, 106, 102, 102, 97, 92, 87, 83, 79, 75, 72, 69, 65 |
| 6 | 124, 116, 111, 106, 102, 102, 97, 92, 87, 82, 78, 74, 71, 67, 64 |

Set $\mathcal C_j(t)=\{1<i\le P:2\le\Omega(i)\le j,\ P^-(i)>P^{b_j(t)}\}$. With $H_m$ the rough count functions of [residual band](chatgpt-2026-12-20-residual-band.md) §2, define
$$
 \begin{aligned}
 X_j(N)&=\frac1M\sum_{\sqrt P<q\le P} t_q
               \sum_{i\in\mathcal C_j(t_q)}\mathbf1_{q\mid N-i},\\
 R_j&=\int_{1/2}^1\sum_{m=2}^j H_m(1/b_j(t))\,dt,\\
 W_1&=\frac1M\sum_{\ell\le P,\ \ell\ {\rm prime}}\ \sum_{q>P,\ q\mid N-\ell}t_q .
 \end{aligned}
$$
The sum replacing $\mathbf1_{q\mid N-i}$ by $1/q$ is $R_j+o(1)$ by the rough counts and Mertens. With the analytic inputs below, the following **upper thresholds at failure** apply for all large $P$. Each row suffices separately.

| $j$ | Enclosure of $R_j$ | If all odd prime rows are smooth, $X_j/R_j$ is below | Then $R_j-X_j$ exceeds |
|---|---|---|---|
| 4 | (2.46271, 2.46285) | .820 | .4439 |
| 5 | (2.65270, 2.65286) | .791 | .5547 |
| 6 | (2.69070, 2.69087) | .787 | .5744 |

In particular $X_6\ge .787 R_6$ would exclude a failure. The slightly stronger condition $X_6\ge .80 R_6$ gives $W_1>.0362$.

We also get the following **lower bounds on the actual ratios** for each height, without assuming failure. There is a gap in every column.

| Heights | $X_4/R_4$ | $X_5/R_5$ | $X_6/R_6$ |
|---|---|---|---|
| $K=5/3$ | .4759 | .6674 | .7121 |
| $5/3\le K\le1.68$ | .4646 | .6594 | .7049 |
| $5/3\le K\le1.80$ | .3557 | .5817 | .6343 |
| $5/3\le K\le2$ | .0964 | .3863 | .4532 |

These are limiting bounds with strict numerical slack. The first line also holds eventually on sequences $K=5/3+o(1)$ by continuity.

## 2. The comparisons

Use the prime and rough log estimates of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §§2–3 and [deficit upper](chatgpt-2026-12-19-deficit-upper.md) §§2–3. For $t<2/3$ put
$$
 d_U=\max(1-t,(6-K-3t)/6).
$$
Above this use the signed level $d(K,t)$ in §2 of the residual-band note, with the distribution estimates cited there. All levels are approached from below. Write $y=1/b_j(t)$. The actual log mass on rough indices for this variable cutoff, including primes and all higher multiplicities, is at most
$$
                  I_U(K,j)+o(1)=\int_{1/2}^1 yF_0(y d_U)\,dt+o(1)
$$
by the same upper sieve. Here $F_0,f_0$ denote the linear sieve functions multiplied by $e^{-\gamma}$. If necessary use the smaller sifting exponent $(d_U-\eta)/3$ in the upper bound, since $sF_0(s)=2$ for $s\le3$. The prime contribution in this range is $K-1/2-W_1+o(1)$ by the lower-prime calculation and negligible higher powers. The prime indices omitted by the cutoffs number at most $P^{.125}$ and have bounded log mass. Positivity gives
$$
                   W_1\ge X_j-\big(I_U(K,j)-K+1/2\big)-o(1).             \tag{1}
$$
Under failure the prime 2 costs at most $2/M$ in $W_1$. The checker bounds the parenthesis from above by $2.018807028,2.097962596,2.116302127$ respectively, rounding upwards.

For the reverse direction, when $K\le1.8$ take $d_L=d_U$. The checker verifies $yd_L>3$ on every cell even at the worst height 1.8, so the actual cutoff lies strictly below a third of the available level. The signed bilinear estimates accept the prime support of the lower sieve as well. When bounding the entire band instead take
$$
 d_L=\max\{1-t,(6-K-3t)/6+\max(0,(2t-K)/18)\}.
$$
The first bilinear input here is the basic split in §3 of semiprime indices, which allows unrestricted primes on the sieve factors. When $t>K/2$ use the dual-shift estimate as in §2 of deficit upper. All the cutoffs there are below $.1$. The checker verifies $yd_L>2$ even at $K=2$, so the actual cutoff satisfies the square-root restriction. No undersifting is used for a lower bound.

First work away from transitions and the terminal endpoint. For the upper bound the last strip of width $\eta$ costs $O(\eta)+o(1)$ by the terminal dyad estimate of semiprime indices §3, which sifts at a smaller fixed exponent than every cutoff here. For the lower bound discard the final strip by positivity. Shrinking transition intervals and then the terminal strip is legitimate by those same estimates. Thus the rough mass is bounded below by
$$
                       I_L(K,j)-o(1)=\int_{1/2}^1 y f_0(y d_L)\,dt-o(1).
$$
Subtract at most $K-1/2+o(1)$ for prime indices. For the omitted multiplicities enlarge the set once, over the entire modulus range, to $\Omega(i)>j$ and $P^-(i)>P^{\min b_j}$. The normalized size tends to $T_j=\sum_{m>j}H_m(1/\min b_j)$. The log mass through the square root on this fixed class is $T_j/2+o(1)$. The argument in deficit upper §3 applies to each of these finitely many product classes by separating the smallest prime and the other factors, with all factors above $P^{.064}$. The total log on this enlarged class is $KT_j+o(1)$. Consequently
$$
                  X_j\ge I_L(K,j)-(K-1/2)(1+T_j)-o(1).                 \tag{2}
$$
All numerical comparisons (1)–(2) use the earlier analytic proposals. The Dirichlet GRH transfer is a separate step.

## 3. Numerical check

The script integrates both directed sieve envelopes on every affine piece by the change of variable $s=yd$. For (1) split $K$ into intervals of width $1/3000$, taking $I_U$ at the right endpoint and the subtracted $K$ at the left. For (2) the integral decreases in $K$ for each choice of level, so the appropriate upper endpoint suffices. The recurrence mesh for $H_m$ is $1/18000$ with integer rounding at each step through $m=15$, since $1/.064<16$. The script works with rational numbers throughout the comparisons.

## 4. What the shift argument gives

Under Dirichlet GRH apply the [transfer theorem](chatgpt-2026-12-20-propagation.md) to the bounded coefficients
$$
                 a_i=\sum_{\sqrt P<q\le P,\ q\mid N-i}
                                t_q\mathbf1_{i\in\mathcal C_j(t_q)} .
$$
Use the notation $H,W,B,J$ of that theorem and set
$$
 X_{j,\rm tr}(h)=\frac L{BM}
   \sum_{\sqrt P<q\le P}t_q\sum_{\substack{3\le\ell\le P,\ \ell\ {\rm prime}\\
            \ell-h\in\mathcal C_j(t_q)}}\mathbf1_{q\mid (N+h)-\ell}.
$$
Then $X_{j,\rm tr}(h)=X_j(N)+o(1)$ apart from $o(J/L)$ shifts $h=Wk$, $1\le k\le J$, and likewise in the opposite direction. Under failure the strict slack in (1) forces $X_{6,\rm tr}(h)<.787R_6$ on all these good shifts. Finding $cJ/L$ shifts with the reverse bound, for some fixed $c>0$, would suffice. The ordinary prime excess on nearby heights does not supply this lower bound.

The real [translation model](chatgpt-2026-12-20-translated-marginals.md) exhibits the remaining distinction. In that model the limiting six-factor deficit on this full range is $2/3$. Indeed the argument there subtracting single small divisors applies on each modulus cell since $2\max b_6=.248<23/90$. All altered composite rows have at most three factors, and the prime intensity integrates to $7/6$ over an interval of length $1/2$. Hence the model yields
$$
                  .75223 < 1-\frac{2}{3R_6} < .75225.
$$
It lies between the two critical percentages. The model has real weights and does not implement joint arithmetic divisibility. Any exclusion using further estimates must check which features of genuine complements it exploits.

