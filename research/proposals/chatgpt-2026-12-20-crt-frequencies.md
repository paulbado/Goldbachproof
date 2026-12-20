# Which Fourier terms can be removed from the prescribed pair test?

**Wall II · 20 December 2026 · proposed proof for review**

[Original signed sum](chatgpt-2026-12-20-prescribed-crt.md) · [Initial subband](chatgpt-2026-12-20-mixed-exceptions.md) · [Algebra checks](../../scripts/crt_frequencies_20261220.py) · [Exact finite run](../../scripts/check_crt_prefix.cpp)

## 1. A one-sided reduction for the actual sum

Use $L=\log P$, $I$ the odd primes through $P$, $m=|I|$. All heights in the original test are even and lie in $[P^{5/3},P^2]$. For prime $\sqrt P<q\le P$ let
$$
 x_q(n)=\frac{\log q}P\left(\#\{i\in I:i\equiv n\bmod q\}-m/q\right).
$$
Recall the first crossing $t=t(N)$ of $1/L$ by the signed sum of these terms through $t\le V=P^{.996}$. Write $E$ for the heights that cross and $R_N$ for the retained primes above $t$ after deleting collisions as in the original note. We use
$$
 |\{N\in E:t(N)\le u\}|\ll u^2L^2/P,\qquad
 \mathcal C=\sum_{N\in E}\sum_{\substack{q,r\in R_N\\q\ne r}}x_q(N)x_r(N).
                                                                    \tag{1}
$$
The pairs are ordered. Sections 3–5 of the original note imply that even one all-smooth family forces $\mathcal C\ge4/9-o(1)$. The proof below also works for the modified crossing of [mixed exceptions, §5](chatgpt-2026-12-20-mixed-exceptions.md) with $V=P^{539/600}$. In either case use (1) **before** the optional index deletions in the earlier notes.

Here we obtain a one-sided bound on $\mathcal C$ by an explicit sum over two frequencies. All large sum frequencies disappear by a positive majorization. The contribution of the specified small numerators and near-rational phases then tends to zero **in absolute value**, over all heights combined. No random choice of the height is involved.

Use $e(x)=\exp(2\pi{\rm i}x)$ and $\|x\|$ for distance to the nearest integer. For $\alpha=h/q$, $1\le h<q$, set
$$
     c_\alpha=\frac{\log q}{Pq}\sum_{i\in I}e(-i\alpha).
$$
Define the following quantities separately at each crossing.
$$
 A=P/t,\qquad H=A P^{-.001},\qquad
 {\cal F}_N=\{h/q:q\in R_N,\ q\nmid N,\ 1\le h<q\}.
$$
Here $H\ge P^{.003}$ and $H<t$. Write $\beta=j/r$ for the second frequency. Put $\theta=\alpha+\beta$. Keep only pairs in ${\cal F}_N^2$ satisfying all of the following conditions.

1. $q\ne r$ and $0<\|\theta\|<1/H$.
2. For each $M\in\{1,N\}$ and either choice of sign,
   $$
                 qr\,\|M(\alpha\pm\beta)\|>A.
   $$
3. For each $M\in\{1,N\}$, both signs and every integer $1\le d\le A^{1/3}$,
   $$
                 qr\,\|dM(\alpha\pm\beta)\|>A^{1/3}.
   $$

Let $\mathcal B(P)$ be the following real sum over the remaining pairs.
$$
  \mathcal B(P)=\sum_{N\in E} H
   \sum_{\alpha,\beta\ {\rm kept}}
       (1-H\|\theta\|)\,\Re\!\left(c_\alpha c_\beta e(N\theta)\right).
                                                                    \tag{2}
$$
Then
$$
                \boxed{\mathcal C(P)\le\mathcal B(P)+o(1).}         \tag{3}
$$
For instance, if $k$ is the least absolute representative of $hr+jq\bmod qr$, only
$$
                   P/t < |k| < qr\,t/P^{.999}
$$
can remain. In the initial subband the lower cutoff is at least $P^{61/600}$. There is also a condition on the actual phase $Nk\bmod qr$. The sufficient bound $\mathcal B(P)\le .44+o(1)$ is **unproved**. The upper comparison can lose mass, as explained in §2.

## 2. Positive smoothing with the set of moduli held fixed

For each $N\in E$ let $R_N'= \{q\in R_N:q\nmid N\}$. Uniformly in the band $\sum_q|x_q(N)|\ll1$ by factoring each complement. There are at most three primes above $\sqrt P$ dividing $N$, and for them the only prime index in residue zero is $q$ itself. Thus $|x_q(N)|\le L/P+O(1/q)$ on those columns. To make the total perturbation small use $q>t(N)$ and
$$
                   \sum_{N\in E}\frac1{t(N)}
                        \ll VL^2/P=o(1),                            \tag{4}
$$
by (1) and dyadic summation. In particular
$$
 \mathcal C\le \sum_{N\in E}\left|\sum_{q\in R_N'}x_q(N)\right|^2+o(1).
$$
This step drops nonnegative diagonal squares.

For $H>1$ set $w_H(a)=(\sin(\pi a/H)/(\pi a/H))^2$ with value 1 at 0. At each selected height,
$$
 \left|\sum_{q\in R_N'}x_q(N)\right|^2
     \le \sum_{a\in\mathbb Z}w_H(a)
                 \left|\sum_{q\in R_N'}x_q(N+a)\right|^2.           \tag{5}
$$
Only nonnegativity and the term $a=0$ enter this inequality. The list $R_N'$ and $H$ are frozen at $N$. There is no assumption about primality after translation and no inference of success at $N$ from success at $N+a$. The other shifts on the right of (5) are a possible source of loss.

By additive orthogonality $x_q(n)=\sum_{h=1}^{q-1} c_{h/q}e(nh/q)$. The periodized triangular Fourier transform is
$$
           \sum_{a\in\mathbb Z}w_H(a)e(a\theta)
                   = H(1-H\|\theta\|)_+                            \tag{6}
$$
for $H>2$. Indeed integration of the right hand side over its two linear pieces gives Fourier coefficients $w_H(a)$, which are absolutely summable. Expand the square of the real sum in (5) using (6). The result has the form (2) before excluding equal moduli and imposing conditions 2–3. A zero sum frequency is possible only at equal moduli.

For a fixed $q$ the contribution from its square in (5) is $\ll H L^2/q^2$ by the elementary bound on the number of integers in a residue class, uniformly for all translates. Summed over $q>t$ and then the heights this costs at most
$$
         \ll L^2 P^{.999}\sum_{N\in E}t(N)^{-2}
                       \ll P^{-.001} L^5=o(1).                      \tag{7}
$$
Here we used $O(L)$ dyads for $t$ in (1). This estimate concerns the whole square at one modulus. We next use absolute values on selected pairs of individual frequencies from different moduli.

## 3. Cost of the removed frequencies

For each dyad $Q<q\le2Q$ meeting the list and clipped at $t,P$,
$$
          \sum_{q}\sum_{1\le h<q}|c_{h/q}|^2\ll L/P.               \tag{8}
$$
Indeed the reduced fractions are $1/(4Q^2)$-separated. Apply the [additive large sieve, Theorem 1](https://www.renyi.hu/~gharcos/large_sieve.pdf) to the indicator of $I$ and multiply by $L^2/(P^2 Q^2)$. Use $m\ll P/L$ and $Q\gg\sqrt P$.

Fix $N$, dyads $Q\le R$ for the two denominators, a sign, and $M=1$ or $N$. For parameters $D,B\ge1$ consider the bipartite graph on these two frequency lists given by
$$
      qr\,\|dM(\alpha\pm\beta)\|\le B
                 \quad\text{for some integer }1\le d\le D.
$$
Take either $(D,B)=(1,A)$ or $(A^{1/3},A^{1/3})$. Since $d<q,r$ and the moduli are prime to $M$, multiplication by $dM$ permutes the complete frequency list of each modulus. For fixed $\alpha,d$, the possible images of $\beta$ lie in one arc of length at most $2B/(QR)$. The spacing in the second list is at least $1/(4R^2)$. The two maximum degrees are therefore at most
$$
            D(1+8BR/Q),\qquad D(1+8BQ/R).
$$
By Cauchy on the edges and (8),
$$
 \sum_{\rm edges}|c_\alpha c_\beta|
     \ll \frac LP\,D\left(B+\sqrt{BR/Q}\right)
     \ll \frac LP\, A .                                            \tag{9}
$$
For the last step, $R/Q\ll P/t=A$. This is why the bound can include a factor $N$ in the phase without paying a factor $N$ in the number of arcs. It is essential that the columns dividing $N$ were first removed.

Allow both orders of the dyads. Summing the bound times $H$ over the $O(L^2)$ dyad pairs and all crossings costs
$$
     \ll L^3\sum_{N\in E}H A/P
        = L^3 P^{.999}\sum_{N\in E} t(N)^{-2}
        \ll P^{-.001} L^6 .
$$
This proves (3). Any overlap of the deleted classes is harmless in this absolute sum. The same proof permits a fixed number of additional pairs of integral multipliers, one on each frequency, provided each is a unit in all columns on its own side.

## 4. A direct check on the actual prime list

The finite computation uses (1), including all prime moduli through $P$ after each crossing. It does not substitute the smoothed upper bound (3). On the full even band it gives

| $P$ | Even heights tested | First crossings | $\mathcal C(P)$ |
|---:|---:|---:|---:|
| 4001 | 7,499,822 | 1 | $[74074,74076]\cdot10^{-9}$ |
| 5003 | 11,783,269 | 0 | 0 |
| 10007 | 47,746,522 | 0 | 0 |

At $P=4001$ the sole crossing has $N=2\,084\,940$ and $t=3251$. There is no collision deletion. The ordered sum is evaluated by adding twice the current term times the preceding partial sum. For the other two ranks, the certified upper endpoints for all prefixes through $P^{249/250}$ are respectively
$$
 \frac{550941970564205}{5003\cdot10^{12}},\qquad
 \frac{906643593439771}{10007\cdot10^{12}}.
$$
Both lie below the corresponding $1/\log P$.

The [C++ checker](../../scripts/check_crt_prefix.cpp) computes the first admissible even height by integer powers. It uses 17 terms of the odd series for twice the inverse hyperbolic tangent after binary reduction of the logarithm, with directed integer error allowances. The positive part of each prefix count is updated at incidences only. A step without an incidence decreases the prefix. A crossing detected by the upper bound must also pass the lower test, or the program aborts. It also aborts if more than one crossing is found. This simplification is specific to these runs.

~~~sh
g++ -std=c++17 -O3 -fopenmp -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=undefined scripts/check_crt_prefix.cpp -o /tmp/check_crt_prefix
OMP_NUM_THREADS=7 /tmp/check_crt_prefix 4001 5003 10007
python3 scripts/crt_frequencies_20261220.py
~~~

All three finite checks are outside Lean. Their range gives no justification for an eventual bound on (2).
