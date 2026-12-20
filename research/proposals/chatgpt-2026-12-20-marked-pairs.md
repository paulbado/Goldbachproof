# Removing the fourth layer and extracting a prime from the remaining triples

**Wall II · 20 December 2026 · proposed reduction at a prescribed height**

[Directed checker](../../scripts/marked_pairs_20261220.py) · [Original profiles](chatgpt-2026-12-20-full-range-transfer.md) · [Incidence bounds](chatgpt-2026-12-20-profile-floor.md) · [Limit of a single rough sieve](chatgpt-2026-12-20-semiprime-floor.md) · [Fixed cutoffs](chatgpt-2026-12-20-q4-any.md)

This note assumes the earlier distribution and sieve estimates identified below. The numerical certificates check the finite inequalities. The final signed correlation remains open. None of the arguments here uses a proof of GRH.

## 1. Keeping the original four-factor cutoff

Fix $N=P^K$ even, $5/3\le K\le2$. Write $L=\log P$, $M=P/L$, $t_q=\log_P q$ and
$$
 W_1=\frac1M\sum_{\ell\le P,\ \ell\ {\rm prime}}\sum_{q>P,\ q\mid N-\ell}t_q .
$$
All moduli $q$ are prime. On $((15+i)/30,(16+i)/30]$, $0\le i<15$, let $1000b$ be the corresponding entry, in order, of
$$
 (125,117,112,108,105,105,100,95,91,86,82,79,75,72,69).
$$
This is exactly $b_4$ from the original profiles. Define
$$
 E_j=\frac1M\sum_{\sqrt P<q\le P}t_q
       \sum_{\substack{n\le P,\ \Omega(n)=j\\ P^-(n)>P^{b(t_q)}}}
      \left(\frac1q-\mathbf1_{q\mid N-n}\right),\qquad
 R_{=j}=\int_{1/2}^1 H_j(1/b(t))\,dt .
$$
Thus $D_4=E_2+E_3+E_4$, counting prime factors with multiplicity. Here and below exact reciprocal sums and limiting references differ by $o(1)$. Use the extended signed level $d$ of [semiprime floor](chatgpt-2026-12-20-semiprime-floor.md) §2. With $F_0=e^{-\gamma}F$ put
$$
 U(K)=\int_{1/2}^1 \frac1{b(t)}F_0\left(\frac{d(K,t)}{b(t)}\right)\,dt-K+\tfrac12.
$$
For **any** selected subset of the composite incidences in these three layers, write $R_S$ for its reciprocal mass and $E_S$ for its signed deficit. The upper comparison in [full range](chatgpt-2026-12-20-full-range-transfer.md) §2 gives
$$
                  W_1+E_S\ \ge\ R_S-U(K)-o(1).                         \tag{1}
$$
Indeed the prime mass in this range is $K-1/2-W_1+o(1)$. Adding the actual selected mass to it stays below the rough upper bound, up to the negligible small prime indices.

The recurrence $H_1(y)=1$ for $y>1$, $H_j(y)=\int_{j-1}^{y-1} H_{j-1}(v)\,dv/v$ for $y>j$ and zero below threshold gives the following enclosures.

| Exact multiplicity | Lower reference | Upper reference |
|---|---|---|
| 2 | 1.136425440 | 1.136452455 |
| 3 | .944021407 | .944079832 |
| 4 | .382265009 | .382309899 |

The checker gives $U(K)\le2.010209863$ uniformly. In particular, for all sufficiently large $P$,
$$
 \boxed{W_1+D_4>.45250,\qquad E_4<.38231,\qquad W_1+E_2+E_3>.07023.}   \tag{2}
$$
The middle inequality uses only nonnegativity of the actual fourth layer. The last one uses (1) directly on the first two layers. It does not presume a positive contribution from quadruples. A bound $E_2+E_3\le .0702+o(1)$ at failures would suffice. This concerns the entire range above $\sqrt P$. A fixed bound for $D_4((5/8,1-10^{-5}],.074)$ would be a different test.

## 2. A further restriction and a residual distribution level

The following table gives **alternative** choices of $(h,\sigma)$. In each row the assertion is uniform from $5/3$ through the indicated upper endpoint.

| Maximum $K$ | $h$ | $\sigma$ | Lower bound for $W_1+\mathcal E$ |
|---|---|---|---|
| 1.8 | .28 | .030 | .00596 |
| 1.9 | .29 | .020 | .01379 |
| 2 | .30 | .005 | .00314 |

Use the absolute level on squarefree divisors
$$
 \begin{aligned}
 A(K,t)&=\max\left(1-t,\frac{5-K-2t}{6}
            +\max(0,(2t-K)/18,a(K,t))\right),\\
 a(K,t)&=\min\left(\frac{K+1-3t}{18},\frac{2K+2-5t}{66},
                   \frac{K-1}{24},\frac{5K-1-8t}{66}\right).
 \end{aligned}
$$
The inputs are [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3, [completed frequency](chatgpt-2026-12-19-dual-modulus.md) §1 for $a>0$ and [two shifts](chatgpt-2026-12-19-dual-shifts.md) §1 for $2t>K$. Each affine candidate after adding the base is nonincreasing in both variables.

Remove the two outer strips of width $10^{-4}$ in $t$ for both layers, leaving $.5001<t\le.9999$. Put
$$
 k=\frac{\lceil60K\rceil}{60},\quad v=\frac{\lceil1200t\rceil}{1200},
 \qquad u=\min(h,A(k,v)-\sigma).
$$
Keep every eligible semiprime and only those eligible triples whose least prime $p$ satisfies $p\le P^u$. Write $\mathcal E$ for the resulting deficit. Since $u>b$, the triple reference omitted inside each cell is given by $H_3(1/u)$ per unit of $t$. We charge this over the full cells, then charge both outer strips in full, overcounting harmlessly. The table follows by (1).

For reproducibility the mesh for $H_j$ is $1/18000$. For $U(K)$ use height steps of $1/3000$, evaluating the integral at the right endpoint and subtracting the left endpoint. On each affine piece substitute $s=d/b$ in the integral and use the earlier directed upper envelope and its prefix sums. Within a block of 50 height steps use the same $k$ and take the worst bound on $U$. The cell $K=5/3$ is covered by monotonicity using the next $k$ for the cost of the omitted triples. The three minimum lower bounds before the final slack exceed $.0059804,.0138136,.0031549$ respectively.


## 3. Exact reduction to semiprime indicators with two kinds of classes

Let $B$ range over the remaining cells in $t$ on which $b,u$ are fixed. For this cell the marking set is
$$
 \mathcal P_B=\{1\}\cup\{p\ {\rm prime}:P^b<p\le P^u\},\qquad Y_p=P/p.
$$
The symbol $1$ denotes the direct semiprime term. Define $S_p(m)$ to require $\Omega(m)=2$ and either $P^-(m)>P^b$ for $p=1$ or $P^-(m)\ge p$ for prime $p$. Then
$$
 \mathcal E=\frac1M\sum_B\sum_{t_q\in B}t_q\sum_{p\in\mathcal P_B}
 \sum_{m\le Y_p} S_p(m)
   \left(\frac1q-\mathbf1_{m\equiv N\bar p\bmod q}\right).              \tag{3}
$$
Indeed $p<q$ and the least prime is uniquely determined as a value, including for products with repeated factors. Removing one occurrence is a bijection with the indicated pairs $(p,m)$. The prime-marked term retains the dependence on $p$ in the class and the length. A theorem only about the direct term would not cover it.

Fix $\eta=.001$. Write $D_p=P^{\sigma-\eta}$ for prime $p$ and $D_1=P^{b-\eta}$. There is $c>0$ such that for each cell
$$
 \sum_{p\in\mathcal P_B}\ \sum_{\substack{l\le D_p\\ l\ {\rm squarefree}}}
 \left|\sum_{t_q\in B}t_q
 \left(\#\{m\le Y_p:l\mid m,\ m\equiv N\bar p\bmod q\}
                   -\frac{Y_p}{lq}\right)\right|\ll P^{1-c}.         \tag{4}
$$
To see this, write $n=pm$. For a prime mark, $l<p$ and $pl$ is squarefree with largest prime $p$. It satisfies $pl\le P^{A(K,t)-\eta}$ on the cell. The direct term has $A(K,t)\ge1/6>b$. Thus each divisor has at most two representations, and in fact the two ranges are disjoint in a cell. Apply the absolute estimates above with $q$ weights restricted to the intersection with each dyadic block. The compact range of $t$ permits uniformity. At a transition where a gain vanishes, a smaller fixed loss in the basic estimate suffices on an open neighborhood by continuity. A positive gain uses the corresponding estimate on a compact subset of its open range. A finite cover and absorption of dyadic logarithms give (4). The absolute values are outside the modulus sum. Equation (4) concerns the unrestricted variable $m$.

## 4. Removing the part detected by small divisors

Here is one way to use (4) without presuming that it applies to semiprimes. Set
$$
 \rho_p=Y_p^{-1}\sum_{m\le Y_p}S_p(m),\qquad
 c_d(m)=\sum_{a\mid(d,m)}a\mu(d/a),\qquad
 G_p(m)=\rho_p\sum_{d\le D_p}\frac{\mu(d)c_d(m)}{\varphi(d)} .
$$
This is a projection for the periodic inner product. Write $Z_p=S_p-G_p$. In every cell, for all squarefree $l\le D_p$,
$$
 \sum_{\substack{m\le Y_p\\ l\mid m}}Z_p(m)=O(D_p P^{o(1)}).          \tag{5}
$$
To prove it, expand $G_p=\sum_{a\le D_p}\lambda_{p,a}\mathbf1_{a\mid m}$. Only squarefree $a$ occur and
$$
 \lambda_{p,a}=\rho_p\mu(a)\frac a{\varphi(a)}
      \sum_{\substack{r\le D_p/a\\(r,a)=1}}\frac{\mu^2(r)}{\varphi(r)}
       \ll P^{o(1)} .
$$
The periodic average of $c_d c_e$ is $\mathbf1_{d=e}\varphi(d)$ by orthogonality of the reduced additive fractions. Since $\mathbf1_{l\mid m}=l^{-1}\sum_{e\mid l}c_e(m)$, the periodic average of $G_p\mathbf1_{l\mid m}$ is $\rho_p\mathbf1_{l=1}$. Replacing each count of multiples of $[a,l]$ by $Y_p/[a,l]$ costs at most one before weighting. On the other hand the corresponding sum for $S_p$ is exactly $Y_p\rho_p\mathbf1_{l=1}$ because the allowed factors all exceed $D_p$. This proves (5).

In particular the projection removes a calculable part of the squared norm. With $V(D)=\sum_{d\le D}\mu^2(d)/\varphi(d)$,
$$
 \sum_{m\le Y_p}|Z_p(m)|^2
   =Y_p\rho_p\big(1-\rho_p V(D_p)\big)+O(D_p^2 P^{o(1)}).
$$
Indeed $G_p=\rho_p V(D_p)$ on the support of $S_p$. Its periodic mean square is $\rho_p^2 V(D_p)$, with the stated finite error by expanding two divisor sums. Also $V(D)\ge\sum_{n\le D}1/n$ by grouping the integers by their radical and extending their exponents to infinity.

Most importantly, in (3) one may **replace $S_p$ by $Z_p$ with error $o(1)$**. The actual progression sums of $G_p$ have the continuous main terms from (4), with total error $O(P^{1-c+o(1)})$ before normalization. The reciprocal sums give the same main terms up to $O((D_1+P^{h+\sigma})P^{o(1)})$ by rounding. Both errors are $o(M)$. By (5) with $l=1$ the remaining reciprocal part for $Z_p$ is negligible too. Consequently
$$
 \boxed{\mathcal E=-\frac1M\sum_B\sum_{t_q\in B}t_q
 \sum_{p\in\mathcal P_B}\sum_{\substack{m\le Y_p\\q\mid N-pm}} Z_p(m)+o(1).}       \tag{6}
$$
The finite checker tests the projection equations using rational averages $1/[a,l]$ and tests the bijection including repeated factors. These checks are separate from the analytic distribution assumptions.

Denote by $C(N)$ the sum divided by $M$ in (6), so that $\mathcal E=-C(N)+o(1)$. A failure means that every odd prime row has only prime factors at most $P$ in its complement. It implies $W_1=o(1)$ since the prime 2 has bounded weight. For the last row of §2 a failure would therefore force $C(N)<-.00314$ for all sufficiently large $P$. A lower bound $-.0031-o(1)$ on this normalized sum at putative failures would exclude them. The small-divisor estimates remove the projected part only. There is no such lower bound for the remaining signed correlation in this note.

