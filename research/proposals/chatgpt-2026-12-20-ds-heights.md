# The common dilation at a single height

**Wall II · 20 December 2026 · analytic result proposed for independent review**

[Definitions](chatgpt-2026-12-20-b-dilated.md) · [Arithmetic certificate](chatgpt-2026-12-20-ds-certificate.md) · [Short steps](chatgpt-2026-12-20-ds-short.md) · [Checks](../../scripts/check_ds_heights.py)

Use exactly the signed test $\mathcal D_s(P)$ of the definition, including all its frequency cuts. Write $D_{s,N}$ for its contribution from one crossing, so $\mathcal D_s=\sum_{N\in E}D_{s,N}$. Let $L=\log P$, $K_N=\log_P N$, $T_N=\sum_{q\in R_N'} x_q(N)$, and take $W_1$ on odd prime indices. The band includes all even $N$ from $P^{5/3}$ through $P^2$. All asymptotics are for $P\to\infty$.

## 1. What the 51 percent test actually says

For uniform $s\in\mathscr S$ we have the stronger comparison
$$
 \boxed{\quad \mathbb E_s\sum_{N\in E}|D_{s,N}-T_N^2|\ll L^{-6}.\quad}       \tag{1}
$$
Indeed the proof in §§2–3 of the definition bounds the positive extra shifts, equal-modulus squares and absolute frequency deletions after summing their nonnegative costs over heights. It does not need cancellation between heights. At the central shift the square is exactly $T_N^2$. This proves (1).

Set $C'=\sum_N T_N^2=\mathcal C(P)+o(1)$ by the [prescribed-height comparison](chatgpt-2026-12-20-prescribed-crt.md). Outside a proportion $O(L^{-3})$ of the steps, by Markov,
$$
   \sum_N |D_{s,N}-T_N^2|\le L^{-3}.
$$
In particular $\mathcal D_s\le.44+o(1)$ on at least 51 percent of the steps **if and only if** $C'\le.44+o(1)$. One direction takes the intersection with the good steps. The other gives the estimate on almost every step. Thus concentration in $s$ alone cannot prove the target. The [global count](chatgpt-2026-12-20-b-actual.md) and $T_N=O(1)$ do give $|\mathcal D_s|\ll P^{.992}L$ on these good steps. This still grows.

## 2. A smaller set of heights to test

The [certificate](chatgpt-2026-12-20-ds-certificate.md) defines an explicit signed discrepancy $H_K(N)$ using moduli only through $P^{1813/2000}$. Set
$$
 \mathcal A=\{N\in E:H_{K_N}(N)\ge.00009\}.
$$
The estimate for its size already holds before intersecting with $E$. With the analytic proof of the certificate,
$$
 |\mathcal A|\ll P^{813/1000},\qquad
 N\in E\setminus\mathcal A\ \Longrightarrow\ W_1(N,P)>.0004.
$$
A failure with $W_1=0$ must belong to $E$ by the original crossing argument and hence to $\mathcal A$. The finite coefficient tests use no assumption about the distribution of the exceptional heights. On $5/3\le K\le1.667$ the **separate** initial array gives $O(P^{.776})$ candidates for $W_1\le.0004$ by replacing the discrepancy in the mask by $H_K^{\rm init}$. One can intersect the two masks there. The unscaled bound below outside $\mathcal A$ uses the original array and does not automatically extend to the complement of this intersection. Section 7 of the certificate also counts distinct heights across a whole dyad of possible ranks.

At **every** crossing the [logarithm identity and collision estimate](chatgpt-2026-12-20-prescribed-crt.md) give
$$
  -1/2-o(1)\le T_N=K_N-1-W_1(N,P)+o(1)\le K_N-1+o(1).
$$
The lower bound also follows by dropping the nonnegative incidence counts and summing the reference by Mertens. No sum of the pointwise $o(1)$ over the crossings is taken.

For all the good steps in §1 simultaneously at every crossing outside $\mathcal A$,
$$
 D_{s,N}\le (K_N-1-.0004)^2+o(1),\qquad
 \frac{4D_{s,N}}{9(K_N-1)^2}\le \frac49(1-.0004)^2+o(1)<.4441.
$$
The last strict inequality uses $K_N-1\le1$, with a fixed margin. On the initial range $5/3\le K_N\le1.6685$ the first certificate table gives the stronger $W_1>(.00562-.00009)/1.034-o(1)$, so even the **unscaled** $D_{s,N}<.44$ there for large $P$. These are individual bounds. They do not sum to a constant.

At any one failed height the normalized expression is $4/9+o(1)$ on the same good steps. Hence either of these estimates on at least 51 percent of the steps would suffice.
$$
 \max_{N\in\mathcal A}\frac{4D_{s,N}}{9(K_N-1)^2}\le .4441+o(1),
 \qquad\text{or}\qquad
 \sum_{N\in\mathcal A}D_{s,N}\le .44+o(1).
$$
Use maximum zero for an empty set. Both estimates remain **open**. For the second, (1) ensures all possible negative contributions together cost $o(1)$ on a good step. These tests suffice for the witness conclusion. They need not bound the original aggregate on the discarded heights.

In particular, there is a slightly weaker sufficient maximum criterion that directly addresses the margin $.00023$.
$
 \boxed{\quad \max_{N\in\mathcal A}
     \frac{D_{s,N}}{(K_N-1)^2}\le .9993+o(1).\quad}
$
This too is open. If it holds on at least 51 percent of admissible steps, take one of them satisfying §1. Then $W_1\ge(2/3)(1-\sqrt{.9993})-o(1)>.00023$ on $\mathcal A$. Outside $\mathcal A$ use the certificate for crossings and $2/363-o(1)$ elsewhere. The same conclusion holds if using the intersection above on the initial band, since every height with $W_1\le.0004$ is still detected.

By the [reciprocal-sum argument](chatgpt-2026-12-20-ds-arcs.md) we can also remove all slots near a rational with denominator at most $P^{.082}$ in the precise sense of that note, in this maximum criterion. Its comparison holds uniformly over the heights on a common set of good steps. The surviving squares at individual exceptional heights remain uncontrolled.

## 3. Fewer dilation steps are needed for the restricted sum

Here is another comparison for precisely the same summands. Let $P<S\le P^2/2$, and average only over prime steps $S<s\le2S$. Such steps are admissible. For any subset $\mathcal U\subset E$ fixed before choosing $s$,
$$
 \mathbb E_s\sum_{N\in\mathcal U}|D_{s,N}-T_N^2|
       \ll L^{-5}+|\mathcal U| L^3 P/S.                              \tag{2}
$$
In particular choose $S=P^{1.813}L^8$ for $\mathcal U=\mathcal A$. The error is $O(L^{-5})$. At one prescribed crossing, $S=PL^{8}$ suffices. These are different averages from the one in (1).

To prove (2), put $H=H_N^*$ and $X_N(y)=\sum_{q\in R'_N}x_q(y)$. For $1\le |a|\le P^6$ in a block $U\le |a|<2U$ group $m=sa$. Each nonzero $m$ obtained has $O(1)$ prime divisors above $P$ by size. There are $\gg S/L$ available prime steps. Dual large sieve on $|m|\le4SU$, using spacing $P^{-2}$ and squared coefficient norm $O(L^2/P)$, yields
$$
 \mathbb E_s\sum_{|a|\sim U} w_H(a)|X_N(N+sa)|^2
       \ll L^3\min(1,H^2/U^2)(U/P+P/S).
$$
For the first term sum geometrically. For the second, counting all blocks could lose an extra logarithm. Instead group **all** $1\le |a|\le H$ together in the same application of the sieve, with $U=H$ and unit majorant. Use doubling blocks only above $H$. This costs $O(L^3(H/P+P/S))$ per height. The same proof applies to the individual column squares summed over columns. The tail $|a|>P^6$ costs $O(L^2 H^2/P^6)$ by integer counting. Summing uses $\sum_N H\ll P/L^9$. The central diagonal costs $O(P^{-.004}L^3)$ in total as before.

For a deleted frequency pair use $\theta=\{\alpha+\beta\}\in(0,1)$. A nonzero multiplier implies $|s\theta-k|<1/H$. If $0<k<s$ then $k/s$ is reduced. These distinct fractions lie in an interval of length $2/(SH)$ and are separated by $1/(4S^2)$. Their total count is at most $1+8S/H$. Since $H<P<S$, the average multiplier on these hits is $O(L)$. Thus the mean removed absolute mass from these hits is $O(L^{-5})$ by §3 of the definition.

For $k=0,s$ we must have $qr\|\theta\|\le B=4QR/(SH)$ on blocks $Q\le R$. If $B<1$ there are no pairs. Otherwise bound the multiplier by $H$, ignoring the other restrictions. The same graph estimate with $D=1$ gives cost per block pair at most
$$
 \ll \frac{HL}{P}\left(B+\sqrt{BR/Q}\right)
 \ll L\left(P/S+\sqrt{H/S}\right)
 \ll L(P/S+H/P)
$$
by the arithmetic-geometric mean inequality. Sum over $O(L^2)$ block pairs and the centers to obtain (2).

The [short-step argument](chatgpt-2026-12-20-ds-short.md) also proves a one-sided comparison for every admissible step when $t\ge P^{3/4}$ and a two-sided comparison on average for steps shorter than $P$ for prescribed late crossings.

## 4. Finite check of the actual multiplier

Use the [integer prefix scan](../../scripts/check_crt_prefix.cpp) and the [rational checks](../../scripts/check_ds_heights.py). At $P=4001$ the scan over $7\,499\,822$ heights gives precisely one crossing, $N=2084940$, $t=3251$. Its 93 remaining columns are prime to $N$. Direct outward-rounded summation gives $74074<10^9\mathcal C(P)<74076$. Here $H=H_N^*\approx1.428718064\cdot10^{-11}$. Every ordered pair of distinct moduli passes the three cuts. Indeed the first distance is nonzero and at most $1/2<1/H$, the second scaled distances are positive integers above $H$, and $A/L^8<1$ leaves no $d$ for the third cut.

Use the defining multiplier directly. The infinite triangular transform used asymptotically in the definition requires sufficiently large $H$. In this finite case
$$
 |\mathcal D_s(P)-H\mathcal C(P)|
  \le \tfrac12 H^2\left(\sum_\alpha|c_\alpha|\right)^2,\qquad
 \sum_\alpha |c_\alpha|\le
        \frac1P\sum_{q>t,\ q\le P}(\log q)\sqrt{qm}.
$$
The second inequality follows by Cauchy and Parseval. The $m=550$ odd prime indices occupy distinct classes for each of these prime moduli since $2q>P$ and the difference of two odd primes is even. The resulting rigorous enclosure is
$$
  1.04\cdot10^{-15}<\mathcal D_s(4001)<1.08\cdot10^{-15}
           \quad\text{for every admissible }s.
$$
The same scan gives no crossings at $5003$ and $10007$, so the sums vanish there. These examples test the definitions and supply no asymptotic evidence for the constant.

Run at the repository root with assertions enabled.

```sh
python3 scripts/ds_certificate.py
python3 scripts/ds_initial.py
python3 scripts/check_ds_heights.py
g++ -std=c++17 -O3 -fopenmp scripts/check_crt_prefix.cpp -o /tmp/verify_b_crt_prefix
OMP_NUM_THREADS=6 /tmp/verify_b_crt_prefix 4001 5003 10007
```

The second enumeration in the Python checks visits 235,113 and 31,673 vertices respectively, counting repeats. It confirms the minima on all unit slabs. In particular the small-coordinate mass may be a positive integer when a different coordinate is fractional. The finite checks are independent of any Lean formalization and do not certify the analytic arguments.
