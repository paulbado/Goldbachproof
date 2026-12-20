# Distinct exceptional heights with prime and two-prime moduli

**Wall II · 20 December 2026 · proposed proof for independent review**

[Directed checker](../../scripts/mixed_exceptions_20261220.py) · [Initial certificate](chatgpt-2026-12-20-two-marks.md) · [Conditional extension](chatgpt-2026-12-20-two-marks-bridge.md) · [Common-height test](chatgpt-2026-12-20-prescribed-crt.md)

## 1. Result and quantifiers

Let $X$ tend to infinity. Count **distinct even integers** $N$ for which some real $P\in[X,2X)$ has $5/3\le K=\log_P N\le 2$ and satisfies
$$
      P^+(N-\ell)\le P \quad\text{for every odd prime }\ell\le P.       \tag{1}
$$
No minimality condition is imposed. We obtain the following bounds.

| Range of the witnessing $K$ | Number of heights | Inputs |
|---|---:|---|
| $5/3\le K\le 5/3+1/500000$ | $O(X^{239/300})$ | Classical estimates and the first rational certificate |
| $5/3\le K\le 2$ | $O(X^{3999/5000})$ | Additionally the terminal hypothesis (T) in the conditional extension |

The exponents are $.796666\ldots$ and $.7998$ respectively. The first assertion uses no conjecture on prime distribution. The second is **conditional**. Neither bound rules out one prescribed height. Section 5 strengthens the signed test for a single exception in the initial range.

## 2. Saving a strip from the certificate

First work at fixed size $P$. Use the definitions of $M=P/\log P$, $R$, $H$, $a_d$ and $x_p=30\log_P p$ in the [initial certificate](chatgpt-2026-12-20-two-marks.md). Write $H_b$ for the sum limited to $d\le P^b$. For
$$
                h=1/20,\qquad b=(27-h)/30=539/600
$$
we claim, with $\eta=30K-50$ in the range of that certificate,
$$
                   R+H_b\ \ge\ .000033-.45\eta-o(1).                \tag{2}
$$
Thus in the first range of §1 the right side is at least $.000006-o(1)$. In case (1) only the index 2 could contribute to $R$, which makes $R=o(1)$. Here and below all little-oh estimates are uniform.

It suffices to upper-bound the part discarded from $H$. We give formulas valid also for the second set of weights with its smaller $h$. All coefficients below are in their actual units after division by the table scale.

* A single prime removed by the cut has $27-h<x\le27$ and nonnegative weight $w_{26}(x)$. Discard its negative reference. Brun–Titchmarsh gives $\pi(P;p,N)/M\le 20/(p-1)$ on reduced classes since $p\le P^{.9}$. By Mertens, the cost up to $o(1)$ is at most
  $$
  \frac{20}{27-h}\left(w_{26}(27)h+
                  (w_{26}(26)-w_{26}(27))h^2/2\right).
  $$
* A small-small pair cannot be removed. For a mixed pair with $27-h<x+y\le27$, $y\le10$, necessarily $x>17-h$. Here $B_i\ge0$, so the actual term is nonpositive. Charge only the reference. In the limit $y$ cancels the factor $1/y$ in the prime measure. The inner interval has length at most $h$, giving the bound
  $$
  h\sum_{i=17}^{26}\frac{B_i(i)+B_i(i+1)}{2i}
          +\frac{h^2}{17-h}\max(B_{16}(16),B_{16}(17)).
  $$
* For medium pairs the actual term is again nonpositive. Cells with $i+j\le24$ miss the strip. For $i+j=25$ the area cut away is $h^2/2$, and for $i+j=26$ it is at most $h$. Charge the corresponding areas times $C_{ij}/((1+\mathbf1_{i=j})ij)$. At larger sums the coefficient vanishes.

The use of the continuous prime measures is as in the initial certificate. The three upper costs for $h=1/20$ round up to $.000646984,.001497740,.000449624$. The [rational checker](../../scripts/mixed_exceptions_20261220.py) subtracts them before rounding from the certified margin and obtains more than $.000033$. This proves (2).

For the **conditional full band**, assume (T) of the [extension](chatgpt-2026-12-20-two-marks-bridge.md) throughout. Take $h=.003$, $b=.8999$.

* Up to $K=67/40$, the same three costs with the second coefficient table leave $R+H_b>.006-o(1)$.
* From $K=67/40$ through 2, use the logarithmic prime discrepancy of the extension cut off at $P^b$. By Brun–Titchmarsh and Mertens the discarded excess is at most
  $$
   \int_b^{.9}\left(\frac2{1-t}-1\right)dt+o(1)
       =2\log(1.001)-.0001+o(1)<.0019+o(1).
  $$
  Excluding the primes dividing $N$ from the reference costs $o(1)$. The exact endpoint test and convexity in the extension leave $W_1+H_{\log,b}\ge .000050-o(1)$.

## 3. Counting with composite moduli

Put $L=\log P$, $m=\pi(P)$. Let $H_b$ denote any of the three discrepancies just used. For fixed $1/2<b<1$ and any fixed $\delta>0$,
$$
 \#\{N\in[P^{5/3},4P^2]: |H_b(N)|\ge\delta\}
                     \ll_{\delta,b} P^{2b-1}.                        \tag{3}
$$
Only the indicated fixed coefficient arrays are needed. The bound holds for each array separately. In this section the discrepancies make sense outside the range where the covering implications were proved.

The essential feature is the bound $|a_d|\ll u_d$, where
$$
                 u_p=x_p,\qquad u_{pr}=x_p x_r\quad(p<r).
$$
Indeed medium arguments are bounded below by 10 and all coefficients are bounded. The small arguments occur with their factors $x_p$. We can replace $m/\varphi(d)$ by $m/d$ in each discrepancy with error $o(1)$, since
$$
 \sum_{p\le P}x_p/(p-1)\ll1,\qquad
 \sum_{p\le P}x_p/(p(p-1))\ll1/L .
$$
For two primes expand the difference of the two products by changing one denominator at a time.

The frequencies for two-prime moduli must first be reduced. Define
$$
 f_k(a)=\frac1k\sum_{\substack{1\le h<k\\(h,k)=1}}
           \sum_{\ell\le P,\ \ell\ {\rm prime}} e(h(a-\ell)/k),
           \qquad e(z)=\exp(2\pi{\rm i} z).
$$
By grouping additive characters according to their reduced denominators,
$$
 \Delta_d(a):=\pi(P;d,a)-m/d=\sum_{\substack{k\mid d\\k>1}}\frac{k}{d} f_k(a).
$$
The combined coefficient of $f_k(N)$ in $MH_b$ after the reference change is zero unless $(k,N)=1$, and has absolute value $O(u_k)$. For a prime $k$ this uses $\sum_{p\le P}x_p/p\ll1$, and for a product there is no further multiple. The coefficients may depend on $N$. We bound them in absolute value.

For $k\le Y=\sqrt P/L^A$, with $A$ sufficiently large, the contribution is $o(M)$ uniformly. Indeed $f_p=\Delta_p$ and
$$
 f_{pr}=\Delta_{pr}-\Delta_p/r-\Delta_r/p.
$$
Sum the last two terms first over the other prime using the same reciprocal bound. For the resulting weighted absolute errors on reduced classes use [Bombieri–Vinogradov](https://personal.science.psu.edu/rcv4/Bombieri.pdf) with the reference change above. No uniform distribution assumption at level $b$ is made.

For $Q<k\le 2Q$, clipped to $Y<k\le P^b$, Parseval and the [additive large sieve](https://www.renyi.hu/~gharcos/large_sieve.pdf) give
$$
              \sum_k\sum_{a\bmod k}|f_k(a)|^2\ll (P+Q^2)m/Q .
$$
All fractions now used are distinct and separated by at least $1/(4Q^2)$. Let $J$ be the number of distinct heights under consideration and $c_k(a)$ their multiplicity in a class. With $k$ restricted to the primes and products of two distinct primes we have
$$
          \sum_k u_k^2\sum_{a\bmod k} c_k(a)^2
                        \ll JQ/L+J^2 P^{o(1)}.                       \tag{4}
$$
For the diagonal, $\sum_{k\sim Q}u_k^2\ll Q/L$. For primes this follows from Chebyshev's bound. For $k=pr$ take $p<r$ and sum first over $r\asymp Q/p$, with $p\le\sqrt{2Q}$. This costs $O(Q/(pL))$ before the weight $x_p^2$, and $\sum_{p\le P} x_p^2/p\ll1$. For the off-diagonal each distinct pair contributes at most a constant times the divisor count of its nonzero difference, uniformly $P^{o(1)}$.

Cauchy with (4), divided by $M$, bounds the absolute contribution on the block, summed over these heights, by
$$
 \ll \sqrt{J/P}(\sqrt P+Q)
       + J P^{-1/2+o(1)}\left(\sqrt{P/Q}+\sqrt Q\right).
$$
On summing dyadically, the first part is $O(P^b\sqrt{J/P})$ and the second is $o(J)$ since $b<1$. Taking all the heights with $|H_b|\ge\delta$ gives $\delta J\ll P^b\sqrt{J/P}+o(J)$. This proves (3). In particular the two-prime moduli cost no extra logarithm in this bound.

## 4. A single exception count for a whole dyad of ranks

The height count must allow the witnessing $P$ to depend on $N$. We explain the change of size carefully. Partition $[X,2X)$ into a bounded number of intervals $[Z,(1+\rho)Z)$ with $\rho=10^{-7}$, clipping the last. Work at the **fixed** lower endpoint $Z$ using only indices through $Z$.

If (1) holds for a rank in this interval, then for the retained odd indices any prime divisor above $Z$ lies in $(Z,(1+\rho)Z]$. It occurs on $o(Z/\log Z)$ indices in total. Indeed the proof of (5) in [the common-height note](chatgpt-2026-12-20-prescribed-crt.md) on this single block gives $O(Z/\log^2 Z)$ incidences plus $O(Z^{.11})$ small indices. The same exponents in its discrepancy estimate hold for $N\le4Z^2$, with changed constants. Thus $R(Z)=o(1)$ and $W_1(N,Z)=o(1)$, allowing the index 2.

Put $K_Z=\log_Z N=K+O(1/\log Z)$. In the initial range (2) at size $Z$ gives $H_b(N,Z)\ge .000006-o(1)$. Estimate (3) counts these heights without summing over ranks. This case could use the full dyad directly.

For the conditional assertion, if $K_Z\le2$ use the appropriate part of §2 with (T) at size $Z$, choosing the interval by $K_Z$. If $K_Z>2$ then $K_Z=2+O(1/\log Z)$. The only extra input to check is the upper bound for the logarithmic terminal sum. Put $Y_0=\sqrt N\in(Z,(1+\rho)Z]$. The part $Z^{.9}<q\le Y_0^{.9}$ costs $o(1)$ by Brun–Titchmarsh and Mertens, with divisors of $N$ treated separately. For the remaining nonnegative sum increase both upper cutoffs to $Y_0$ and use (T) with $K=2$ and $f(t)=t$ at that size. The normalization changes by a factor $Y_0/Z\le1+\rho$. The endpoint integral is less than 2 and the original margin there exceeds $.039$. This increase and the $.0019$ strip cost leave a positive fixed margin. The logarithm decomposition still applies up to $4Z^2$ by changing constants in the repeated-power bounds. Hence (3) applies at $Z$ for this case as well. Summing over the fixed partition proves §1.

## 5. Consequence at a prescribed height

Here return to fixed $P$ and $5/3\le K\le5/3+1/500000$. In the [signed pair test](chatgpt-2026-12-20-prescribed-crt.md) replace $V$ by $P^{539/600}$. Keep the first crossing at threshold $1/L$. At $V$ add those heights with **no earlier crossing** but $H_b\ge .000004$, assigning them $t(N)=V$. This final decision uses only moduli at most $V$. Denote the resulting set by $E$. Equations (2) and (3) show that every failure belongs to $E$, and that the enlarged set still satisfies $|E(u)|\ll u^2L^2/P$ for $\sqrt P\le u\le V$.

Remove collisions as in §4 of that note. At a height added at the endpoint we only have an upper bound on the initial sum. Accordingly the correct one-sided form of (8) is
$$
                   T_N\ \ge\ S(N)-1/L-o(1).
$$
This suffices for a failure. All the diagonal and absolute deletion estimates remain valid. In particular a single failure forces
$$
                      {\cal C}_{\rm restricted}(P)\ge 4/9-o(1)
$$
even after deleting $|q-r|\le P^{.1}$, $|i-j|\le P^{.2}$, and the cross-divisibilities $q\mid N-j$ or $r\mid N-i$. Indeed $b-1+.1=-1/600$ and $2b-2+.2=-1/300$, so the polynomial savings absorb the logarithmic factors in §6 of that note. The lower bound on the restricted signed sum is a necessary condition for a failure. Proving an upper bound strictly below $4/9$ remains open.

## Reproduction

Run the following from the repository root. The last script checks the strip charges and the primitive identities on small instances. The distribution estimates and their quantifiers are mathematical arguments, outside the finite checks.

~~~sh
python3 scripts/two_marks_20261220.py
python3 scripts/bridge_two_marks_20261220.py
python3 scripts/mixed_exceptions_20261220.py
python3 scripts/prescribed_crt_20261220.py
~~~
