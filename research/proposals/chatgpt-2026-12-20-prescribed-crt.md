# A signed pair test at the prescribed height

**Wall II · 20 December 2026 · proposed reduction for review**

[Exact checks](../../scripts/prescribed_crt_20261220.py) · [Prime mass identity](chatgpt-2026-12-20-semiprime-maximal.md) · [Earlier maximum over classes](chatgpt-2026-12-20-deterministic-windows.md) · [Finite computation](chatgpt-2026-12-20-prescribed-rank.md)

## 1. What would exclude a single exception

Let $P$ tend to infinity, $L=\log P$, $I$ the odd primes through $P$ and $m=|I|$. Use the entire set of **even integers** $P^{5/3}\le N\le P^2$. Put $K=\log_P N$ and define
$$
 \begin{aligned}
 n_q(a)&=\#\{\ell\in I:\ell\equiv a\bmod q\},\\
 x_q(N)&=\frac{\log q}{P}\big(n_q(N)-m/q\big),\qquad
 S(N)=\sum_{\sqrt P<q\le P} x_q(N),\\
 W_1(N,P)&=\frac1P\sum_{\ell\in I}\ \sum_{\substack{q>P\\q\mid N-\ell}}\log q .
 \end{aligned}
$$
The moduli in these sums are prime. The sign of $x_q$ charges **excess**, the opposite of the prime deficit. Uniformly in the band,
$$
                   S(N)=K-1-W_1(N,P)+o(1).                         \tag{1}
$$
This is [the logarithm decomposition, §5](chatgpt-2026-12-20-semiprime-maximal.md). Removing the index 2 changes the normalized quantities by $O(L/P)$ since the logarithms of its distinct divisors sum to at most $2L$ when restricted to primes. For orientation, the total logarithm of the complements divided by $P$ is $K+o(1)$. The small prime contribution is $1/2+o(1)$ by Bombieri–Vinogradov, Brun–Titchmarsh and Mertens, and the extra copies in prime powers cost $o(1)$ as shown there. The reference for the middle range is $1/2+o(1)$.

We construct a set $E$ of heights, and for each $N\in E$ a set $R_N$ of prime moduli. These use only the initial segment of congruences up to the first crossing at that height and earlier crossings at other heights. Write
$$
 {\cal C}(P)=\sum_{N\in E}\ \sum_{\substack{q,r\in R_N\\q\ne r}} x_q(N)x_r(N).
                                                                    \tag{2}
$$
The pairs are **ordered**. Every modulus selects distinct residues across the retained heights. No two moduli choose the height independently.

The conclusions of §§2–5, using classical inputs, are
$$
  \begin{aligned}
  |E|&\ll P^{.992}L^2,\\
  N\notin E&\ \Longrightarrow\ W_1(N,P)\ge 2/363-o(1),\\
  \exists N\ \text{with }W_1(N,P)=0
    &\ \Longrightarrow\ {\cal C}(P)\ge 4/9-o(1).
  \end{aligned}                                                     \tag{3}
$$
The conclusion for ${\cal C}$ also holds after deleting all the terms described in §6. A sufficient estimate, still **open**, is
$$
                       {\cal C}(P)\le 11/25+o(1).                   \tag{4}
$$
It would give $W_1>.0033$ everywhere for large $P$, since $2/3-\sqrt{11/25}>.0033$. A large prime **divisor** of a complement suffices for this part of Wall II. The argument does not force that complement to be prime.

## 2. An elementary terminal bound

Set $V=P^{.996}$. Uniformly for the heights under consideration,
$$
      \frac1P\sum_{V<q\le P}\log q\,n_q(N)\ \le\ 80/121+o(1).
                                                                    \tag{5}
$$
The margin below $2/3$ is $2/363$. This bound is only used to detect the first crossing. All the later moduli through $P$ can enter (2).

Let $X=\lfloor P\rfloor$. Take $V\le Q<Q'\le\min(2Q,P)$. Initially count all integer pairs
$$
 Q<u\le Q',\qquad (N-X-1)/u<b\le(N-1)/u .
$$
The endpoint convention is exactly $1\le N-bu\le X$. Denote by $A_D$ their count subject to $D\mid u(N-bu)$ for squarefree $D$. For each prime $p$ there are $2p-1$ admissible pairs of residues modulo $p$. Indeed $u=0$ permits all $b$, and every nonzero $u$ determines one $b$. This holds even for $p\mid N$. Thus the density is multiplicative with $g(p)=(2p-1)/p^2$ and there are at most $D\,2^{\omega(D)}$ admissible pairs modulo $D$. Write
$$
                 A_D=X\log(Q'/Q)g(D)+r_D.
$$
We claim
$$
        \sum_{D\le P^{.22}}^{\rm sf}3^{\omega(D)} |r_D|
              \ll P^{299/300+o(1)}.                               \tag{6}
$$

For fixed residues $u\equiv a,\ b\equiv c\bmod D$ the smooth term is
$$
 \sum_{\substack{Q<u\le Q'\\ u\equiv a\bmod D}}\frac X{Du}
    =\frac X{D^2}\log(Q'/Q)+O(P/(DQ)).
$$
The remaining terms are two centered fractional-part sums. Apply the Erdős–Turán inequality to bound each by the length divided by $J=\lfloor P^{.23}\rfloor$ plus the absolute exponential sums up to $J$ weighted by $1/j$, up to an absolute factor. This follows for the centered fractional part by integration of the counting discrepancy over intervals starting at zero. Write $u=a+Dk$. The phase is $jZ/(Du)-jc/D$ for $Z=N-1$ or $N-X-1$. Its second derivative in $k$ has magnitude comparable to $F/(Q/D)^2$, where $F=jN/(DQ)$. The classical van der Corput second derivative test gives $O(\sqrt F+(Q/D)/\sqrt F)$, uniformly also on the clipped last interval.

After the $j$ sum, the error per admissible class, up to $P^{o(1)}$, is bounded by
$$
 \frac Q{DJ}+\sqrt{\frac{JN}{DQ}}+\frac QD\sqrt{\frac{DQ}{N}}+
 \frac P{DQ}.
$$
Multiply by $D\,2^{\omega(D)}$ and sum with the weights in (6). For $d=.22,\ j_0=.23,\ v=.996$ the four exponents are respectively
$$
 1+d-j_0=.99,\qquad (j_0+2-v+3d)/2=.947,\qquad
 3/2-5/6+3d/2=299/300,\qquad 1-v+d=.224 .
$$
This proves (6). In the third term the lower bound $N\ge P^{5/3}$ is essential.

For the upper square take $z=P^{.11}$ and $h(p)=g(p)/(1-g(p))$, extended multiplicatively to squarefree integers. Put $G=\sum_{d\le z}^{\rm sf} h(d)$. Use coefficients on squarefree $d\le z$ given by
$$
 \lambda_d=\frac{\mu(d)}{g(d)G}\sum_{\substack{k\le z\\d\mid k}}^{\rm sf} h(k).
$$
They satisfy $\lambda_1=1$ and $|\lambda_d|\le1$. For the latter, each squarefree $s\le z/d$ coprime to $d$ occurs in $G$ with all multiples $se$ for $e\mid d$, of total weight $h(s)h(d)/g(d)$. Möbius inversion gives $\sum_{d:\,k\mid d}\lambda_d g(d)=\mu(k)h(k)/G$ for squarefree $k\le z$. Expanding $1/g((d,e))=\sum_{k\mid(d,e)}1/h(k)$ yields
$$
                 \sum_{d,e}\lambda_d\lambda_e g([d,e])=1/G .
$$
Since $h(p)=(1-1/p)^{-2}-1=\sum_{a\ge1}(a+1)/p^a$, grouping integers by their radical gives
$$
 G\ge\sum_{n\le z}\frac{\tau(n)}n=\tfrac12\log^2 z+O(\log z).
$$
A pair with both $u,N-bu$ prime above $z$ gets weight one in $(\sum_{d\mid u(N-bu)}\lambda_d)^2$. Each squarefree lcm has at most $3^{\omega(D)}$ decompositions. Thus (6) gives the upper bound
$$
          \frac{X\log(Q'/Q)}G+O(P^{299/300+o(1)})
$$
for the number of such pairs. The excluded indices $\ell\le z$ contribute at most $2zL/P$ to (5) over all blocks, by factoring $N-\ell$. Sum the dyadic blocks including the clipped one and bound $\log q$ by $L$. The logarithmic lengths sum to $.004 L$. The resulting constant is $2(.004)/(.11)^2=80/121$.

## 3. First crossing and its size

Define $t(N)$ to be the first prime $t\in(\sqrt P,V]$ such that
$$
                  \sum_{\sqrt P<q\le t}x_q(N)\ge 1/L .
$$
Let $E$ be the set where it exists. Outside $E$ the sum through $V$ is less than $1/L$ and the remaining signed sum is bounded above by (5). Equation (1) gives the second assertion of (3). At the crossing the cumulative sum lies between $1/L$ and $1/L+O(L/\sqrt P)$ because $|x_q(N)|\ll L/q$ by integer counting. No estimate for the rest of the crossing dyad is needed.

Put $E(u)=\{N\in E:t(N)\le u\}$. For $\sqrt P\le u\le V$ we have
$$
                   |E(u)|\ll u^2L^2/P.                             \tag{7}
$$
Indeed take any $M$ distinct heights in the band. On a clipped dyad $Q<q\le2Q$ starting at or above $\sqrt P$, write $c_q(a)$ for the number of these heights in residue $a$. We have
$$
 \begin{aligned}
 \sum_q\log q\sum_{a\bmod q}|n_q(a)-m/q|^2
    &\ll (L/Q)(P+4Q^2)m\ll PQ,\\
 \sum_q\log q\sum_{a\bmod q}c_q(a)^2
    &\ll MQ+M^2 L.
 \end{aligned}
$$
For the first inequality use finite Fourier orthogonality and the [additive large sieve, Theorem 1](https://www.renyi.hu/~gharcos/large_sieve.pdf) at the distinct fractions $h/q$ with $1\le h<q$. For the second, each off-diagonal pair of heights contributes at most $\log |N-N'|\le2L$ and the diagonal uses Chebyshev's bound. By Cauchy and geometric summation up to $u$,
$$
 \sum_N\sum_{\sqrt P<q\le u}|x_q(N)|
      \ll u\sqrt{M/P}+M\sqrt{uL/P}.
$$
For $E(u)$ the left side is at least $M/L$. The second term is $o(M/L)$ since $u\le V$. This proves (7), including its bound at $V$.

## 4. Removing collisions with other heights

At $N\in E$ keep exactly the prime moduli
$$
 R_N=\{t(N)<q\le P:\ N'\not\equiv N\bmod q
           \text{ for every } N'\in E(t(N))\setminus\{N\}\}.
$$
The cutoff includes ties. If two retained heights at the same modulus gave the same residue, the later of the two crossings would have deleted it. Determining the table of retained heights for a given $q$ only uses crossing tests with moduli **strictly smaller** than $q$ and comparison of the resulting heights modulo $q$.

For each $N$, abbreviate $t=t(N)$. Every deletion above $t$ has a nonzero difference divisible by the deleted modulus. Since $|x_q(N)|\ll(\log q)/q$, the cost per height is at most
$$
 \ll \frac1t\sum_{N'\in E(t)\setminus\{N\}}\log|N-N'|
       \ll tL^3/P\le L^3P^{-.004}.
$$
Consequently, uniformly for $N\in E$,
$$
 T_N:=\sum_{q\in R_N}x_q(N)=S(N)+O(1/L).                           \tag{8}
$$
For each $q$, the map $N\mapsto N\bmod q$ is injective on its retained domain. For distinct $q,r$ the pairs $(N\bmod q,N\bmod r)$ over their common retained domain therefore form a partial matching. By the Chinese remainder theorem each pair fixes a class modulo $qr>P$. The height is known in the construction. Uniqueness of the height in the whole band does **not** follow from $qr>P$.

## 5. Why one failure would be visible

For every height, summing the absolute values of the individual indicator terms gives
$$
 \sum_q|x_q(N)|\le \frac mP\left(2L+\sum_{q\le P}\frac{\log q}q\right)\ll1.
$$
Thus $\sum_{q\in R_N}x_q(N)^2\ll L/t(N)$. By (7) and summing dyadically in $t$,
$$
   \sum_{N\in E}\frac1{t(N)}\ll VL^2/P,\qquad
   0\le\sum_{N\in E}T_N^2-{\cal C}(P)\ll VL^3/P=o(1).               \tag{9}
$$
A single height with $W_1=0$ has $T_N\ge2/3-o(1)$ by (1), (3) outside $E$, and (8). The remaining squares are nonnegative. This proves (3). Notice that (8) was used only at the specified height. Summing its error over the whole set could be too expensive. Conversely (9) and (4) bound **each** $|T_N|$ by $\sqrt{11/25}+o(1)$, which proves the claim following (4).

## 6. Eliminating further terms in absolute value

Write $y_{q,i}(N)=(\log q/P)(\mathbf1_{q\mid N-i}-1/q)$, so $x_q=\sum_{i\in I}y_{q,i}$. The expanded test uses products $y_{q,i}y_{r,j}$, allowing **different** prime indices. It is not a count of two factors of a single complement.

In this expansion one may additionally delete the union of the following sets at a total absolute cost $o(1)$, even after summing over all the crossing heights.

* $|q-r|\le P^{.003}$.
* $|i-j|\le P^{.007}$, including identical indices.
* $q\mid N-j$ or $r\mid N-i$. More generally, for each $N,q,i$ one may exclude up to $P^{.003}$ prescribed residues of $j\bmod q$, and likewise with the two roles exchanged.

Indeed for each height,
$$
 \sum_i |y_{q,i}|\ll L/q,\qquad
 \sum_q |y_{q,i}|\ll L/P,\qquad
 \sum_{q,i}|y_{q,i}|\ll 1 .
$$
The first is integer counting, the second uses the logarithm of $N-i$, and the third uses $m\ll P/L$. For fixed $q,i$ the first deletion costs $O(P^{.003}L/t(N))$ in the partner sum. The third costs the same since a single residue contains at most $1+P/q$ indices. The second costs $O(P^{.007}L/P)$. Multiply by the last displayed absolute mass and sum over heights using (7) and (9). The costs are $O(P^{-.001}L^3)$. This argument respects signs on the part left over.

The [checker](../../scripts/prescribed_crt_20261220.py) verifies the rational exponents, finite local counts and the Selberg identities. For a model on small height sets it uses integer-rounded logarithms and crossing threshold $1/50$. It compares (2) with the sum of squares minus the diagonal, the partial matching formula, and an expansion separating cross-divisibility and equal indices. Numerical values on this model do not test (4) asymptotically.

## 7. Limits

The filters rule out repeated use of a residue by different retained heights. They do not imply independence of two retained columns. The unknown estimate concerns the signed contribution from the distinct columns after those filters. Applying the absolute value to the whole expansion leaves a bound of order $|E|$. The large sieve estimate in §3 controls the number of candidates and does not bound (2) by a constant below $4/9$.
