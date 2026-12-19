# Many disjoint groups of deficient rows with a common prime excess

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Lean** [Branch build and axiom reports](https://github.com/paulbado/Goldbachproof/actions/runs/50501569112) for the finite lemmas specified below.
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Mathematical argument for review, outside Lean. The existence of an exceptional height remains open.
- **Inputs** [Equal products](chatgpt-2026-12-19-balanced-rows.md), [the top sieve](chatgpt-2026-12-19-owner-progression.md) §6, [Bucić, He and Lee, Theorem 1](https://arxiv.org/pdf/2610.26686#page=2), Bombieri–Vinogradov, Mertens and [Brun–Titchmarsh](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36).
- **Checks** [Rational margins and finite tests](../../scripts/many_balanced_20261219.py)

Let $P$ be prime, $p$ its predecessor, $L=\log p$, $I$ the odd primes through $p$ and $M=|I|$. Fix $0<\epsilon<1/3$ and $P^{5/3}\le N\le P^{2-\epsilon}$ even. Assume every $N-i$ with $i\in I$ has all prime factors below $P$, equivalently at most $p$. Write $K'=\log_p N$ and $m_t(U)=\#\{i\in U:t\mid N-i\}$.

## 1. Simultaneous groups

There are two choices of group count $r$ and cutoff $Y$.

- For **any** integer sequence $r\ge3$ with $\log r=o(L)$, take $Y=p/(rL)^4$. The groups cover $1-O_\epsilon(\log(rL)/L)$ of $I$.
- For $\beta=\epsilon^2/100000$, take $r=\lfloor p^\beta\rfloor$ and $Y=p^{1-4\beta}$. The groups cover more than $.99967$ of $I$ for large $p$.

In either choice there exist disjoint sets $U_1,\ldots,U_r\subseteq I$ of the same size satisfying the coverage bound. Write $V=\bigcup_{j=1}^r U_j$ and $a=|V|/M$. Every $N-i$ in these groups is coprime to $N$ and all its prime-power divisors are at most $Y$. The following quantities are independent of $j$.

1. The counts $m_t(U_j)$ for **all** integers $1\le t\le Y$, hence in particular the counts for every prime power, and the product $\prod_{i\in U_j}(N-i)$.
2. The power sums $\sum_{i\in U_j}i^v$ for $1\le v\le\lfloor\sqrt Y\rfloor$ and the counts of indices in every residue class modulo every $d\le\lfloor\sqrt Y\rfloor$.

Thus each prime power occurring on a retained row has a partner on at least $r-1$ other rows, one in every other group. The groups have a common signed discrepancy as in §4 below. In addition they have a **positive excess on prime moduli**. For every line of the table there is a set of more than $b p^x$ primes $p^x<q\le Y$, $q\nmid N$, with
$$
                 m_q(U_j)> \frac{c M}{r(q-1)}
                       \qquad(1\le j\le r).                    \tag{1}
$$

| $x$ | $c$ | $b$ |
|---:|---:|---:|
| $.50$ | $2.33$ | $.0004$ |
| $.51$ | $2.27$ | $.006$ |
| $.56$ | $2$ | $.011$ |
| $.63$ | $1.50$ | $.0025$ |
| $.65$ | $1.25$ | $.004$ |
| $.67$ | $1.005$ | $.0008$ |

The normalization in (1) uses the original family size $M$. Each line has its own prime set, common to all $r$ groups. These are **single-prime counts**. In particular two distinct primes exceeding $\sqrt p$ cannot divide the same complement in two different groups since their product exceeds every difference of indices.

## 2. The finite selection argument

Let each element of a finite set $J$ have an integer vector, with a constant coordinate $1$. Suppose the vector sums of subsets take at most $C$ different values. For $r\ge3$ choose $r$ disjoint subsets of identical sum maximizing the size of their union, allowing all sets to be empty. The uncovered remainder has size
$$
                            n\le32r^3\log(3C).                  \tag{2}
$$
Indeed, in the remainder consider a family of subsets of a given sum. An $r$-sunflower in the family would yield $r$ disjoint subsets of identical sum by deleting its common core. These subsets are nonempty because the original subsets are distinct and have the same cardinality. Adjoining them to the maximizers contradicts maximality. By [Bucić, He and Lee, Theorem 1](https://arxiv.org/pdf/2610.26686#page=2) each such family has size at most $3(2-1/(16r^3))^n$. Consequently $2^n\le3C(2-1/(16r^3))^n$ and (2) follows from $-\log(1-y)\ge y$. The case $n=0$ is immediate.

For the pure divisor coordinates [WilliamsonRowPacking.lean](../../Goldbach/WilliamsonRowPacking.lean) proves the finite obstruction used in (2). It gives a family on the remainder with at least $2^n/C$ members and no sunflower with nonempty petals, together with the product and distinct-witness implications. The extremal bound of Bucić, He and Lee and the inclusion of the extra integer coordinates are applied here outside Lean.

First discard indices $i\mid N$ and rows having a prime-power divisor greater than $Y$. The former cost $O(L)$ rows. Powers of exponent at least two cost
$$
                   O(\sqrt N L(1+p/Y))
$$
since each such power has at most $1+p/Y$ occurrences, a negligible cost in both choices of $Y$ as $K'\le 2-\epsilon+O(1/L)$. Write $w=\log(p/Y)$ and $\lambda=w/L$. For the primes $q>Y$ the [direct upper sieve](chatgpt-2026-12-19-owner-progression.md) §6 gives a deleted fraction at most
$$
     \frac{8\lambda}{(1-\lambda)\epsilon(\epsilon-\lambda)}+o(1)            \tag{3}
$$
when $\lambda=4\beta$. This follows from its equation (8), with $\delta=\lambda$, by charging at least $(1-\lambda)L$ per affected row and using $M\sim p/L$. Its sieve proof applies for any fixed $0<\lambda<\epsilon$, since the interval length at cofactor $k$ is $p/k\ge p^{\epsilon-\lambda-o(1)}$. At $\lambda=4\epsilon^2/100000$ the leading term in (3) is less than $.000321$.

For the first choice, where $\lambda=o(1)$, apply the same §6 equation (9) before integration. The cofactors lie in $[(N-p)/p,N/Y]$ and the interval lengths $p/k$ are at least $p^{\epsilon/2}$ for large $p$. Its harmonic mean for $\mathfrak S(Nk)$ gives
$$
 \sum_{\substack{(N-p)/p\le k\le N/Y\\ (k,N)=1}}
        \frac{\mathfrak S(Nk)}k
       =\log\frac{pN}{Y(N-p)}+o(1)=w+o(1).
$$
Thus the number of deleted prime incidences is $O_\epsilon(p(w+1)/L^2)$, giving the asserted rate for the deleted fraction.

Apply (2) to the remaining indices, using the coordinates in §1 except for the product. The count at $t=1$ supplies the constant coordinate. The count coordinates cost $O(YL)$ in $\log C$, including the residue classes since $\sum_{d\le\sqrt Y}d=O(Y)$. The moments cost $\sum_{v\le\sqrt Y}\log(1+Mp^v)=O(YL)$. The additional uncovered remainder from (2) is $O(r^3YL)$, at most $O(p/(rL^3))$ in the first choice and $O(p^{1-\beta} L)$ in the second. Summing the matching counts at successive powers of each prime gives equality of all valuations of the products. This proves the group statements.

## 3. A common excess on primes

In units of $M$ the total logarithmic mass on $V$ satisfies
$$
     M^{-1}\sum_{i\in V}\log_p(N-i)=aK'+o(1).
$$
Extra powers contribute $o(1)$ as in §6 of the fixed-owner note. The prime bases through $\sqrt p$ contribute at most $1/2+o(1)$ by comparison with $I$, using Bombieri–Vinogradov up to $Q_0=\sqrt p/L^{B_0}$ with sufficiently large fixed $B_0$ and Brun–Titchmarsh between $Q_0$ and $\sqrt p$. The latter strip has vanishing normalized log mass by Mertens. For $\sqrt p<q\le p^x$, put $t=\log_p q$. The Brun–Titchmarsh bound for $q\nmid N$ gives
$$
 m_q(V)\le m_q(I)\le\frac{2p}{(q-1)(1-t)L}.
$$
There are no incidences on $V$ for $q\mid N$. Summation with weight $t/M$ and Mertens give the upper bound $2\log((1/2)/(1-x))+o(1)$ for this interval.

For $p^x<q\le Y$ every prime failing (1) has $m_q(V)\le c M/(q-1)$ because the counts in the groups agree. These primes cost at most $c(1-x)+o(1)$ in total. Thus the primes satisfying (1) carry mass at least
$$
           .99967\cdot\frac53-\frac12
             -2\log\frac{1/2}{1-x}-c(1-x)-o(1).              \tag{4}
$$
Each contributes at most $(2x/(1-x)+o(1))p^{-x}$ by the same Brun–Titchmarsh bound. Indeed $t p^{-t}/(1-t)$ is decreasing on $[x,1-\lambda]$ for large $p$ since $1/t+1/(1-t)<L$ there, using $w\to\infty$. The checker bounds the main term in (4) strictly above $2bx/(1-x)$ for each line. This proves (1).

## 4. Exact transfer of the signed discrepancy

Use $\delta=.24\epsilon$, or $\delta=.0784$ through $P^{1.68}$ with $\epsilon=.32$. Then $D=p^{1-\delta}\le Y$ eventually. Let $c_s$ be the signed coefficients from [equal products](chatgpt-2026-12-19-balanced-rows.md) §4. For every $j$ the following sums are identical and satisfy
$$
       \sum_s c_s e_s(U_j)>.0035\,|U_j|,\qquad
                  e_s(U_j)=m_s(U_j)-|U_j|/\varphi(s).          \tag{5}
$$
Indeed $m_s(U_j)=m_s(V)/r$ for every $s\le D$. Apply the calculation of that section to $V$, and then divide the result by $r$. This order matters for growing $r$. The higher powers still cost $o(|V|)$ and no $i\mid N$ occurs. For prime bases through $Q_0$, the comparison with $I$ costs at most $(1/2+o(1))M$ instead of $(1/2+o(1))|V|$. The reference mass on that range is $(1/2+o(1))|V|$ because the primes dividing $N$ have $\sum_{q\mid N}(\log q)/(q-1)=o(L)$, by splitting at $\sqrt L$. Hence the loss per row is at most $(1-a)/(2a)+o(1)$. The smaller of the two lower margins in that calculation still gives
$$
        .0022\cdot\frac53-\frac{.00033}{2\cdot.99967}>.0035 .
$$
This proves (5). Applied to $V$, the weighted Cauchy argument in the same section gives at least $\sqrt p/L^{B_0+21}$ common moduli with $|e_s(U_j)|>L^{-22}|U_j|/\varphi(s)$, because both sides scale by $1/r$.

The transfer of discrepancies here follows from matching additive counts on a large covered set. It therefore cannot by itself establish a conflict between the groups. A further restriction must use information beyond equality of the individual counts.

## 5. A statistic on pairs of rows in different groups

For $j\ne k$ let
$$
 G_{jk}=\sum_{i\in U_j}\sum_{h\in U_k}
   \sum_{\substack{\sqrt p<q\le Y,\ q\ {\rm prime}\\q\mid\gcd(N-i,N-h)}}
                    (q-1)\log_p q .
$$
Every ordered pair of indices contributes at most once since their difference has magnitude less than $p$. All $G_{jk}$ are equal. Indeed, on the displayed prime range we have
$$
 \frac{r^2G_{jk}}{M^2}
   =\sum_q(q-1)(\log_p q)\left(\frac{m_q(V)}{M}\right)^2
   \ \ge\ \frac{(aK'-1/2-o(1))^2}{1/2-\lambda+o(1)}>2.71.
$$
For the inequality use §3 to lower-bound the first moment of the incidences, then apply Cauchy with $\sum_q(\log_p q)/(q-1)=1/2-\lambda+o(1)$ by Mertens. Here $\lambda=\log(p/Y)/L$ as in §2. This counts one prime shared by two distinct rows.

## 6. The original two-prime sum on each group

For this section return to the cutoff $P$ in the question, with $K=\log_P N$, $a_0=2671/2000$ and the given weights $w_K,c_K$ of the [original kernel](chatgpt-2026-12-19-original-kernel.md). Write $T_U(N,P)$ for its weighted sum with the prime index restricted to $U$. The two prime factors are now on the **same** row, both strictly between $\sqrt P$ and $P$. For every group one has
$$
 \frac{r T_{U_j}(N,P)}M
      \ge a\min(1,a_0(K-1))-\frac{a_0}2-o(1).                  \tag{6}
$$
Under the smooth-support assumption above, this implies
$$
 \frac{r T_{U_j}(N,P)}M > 2.27 J_c(K)+.001
                      \quad(1\le j\le r)                     \tag{7}
$$
for $1.715\le K\le 2-\epsilon$ with no proposed single-prime upper profile needed. With the **additional** H++ and terminal switching inputs as stated in the original-kernel note, (7) holds throughout $5/3\le K\le2-\epsilon$. This is a necessary lower bound at a putative failure. An upper bound of $2.27J_c(K)+o(1)$ in this normalization even on one of these groups would exclude such a failure in the corresponding range.

To prove the claims, use the single-row charge of the original-kernel note. The small-prime charge is $a_0$ times the sum of $\log_P q$ over prime factors $q\le\sqrt P$, with multiplicity. The large single charge sums $w_K(\log_P q)$ over the other prime factors. Every prime power on a retained row is at most $Y<p<P$, so no large prime can repeat. With zero, one or two large primes the definition of the charges including the pair term gives total at least $1-a_0(K-\log_P(N-i))$. With three the pair floors alone give at least one. Four are impossible since $K<2$. The error per row is uniformly $o(1)$.

By equality of the prime-power counts both single charges on $U_j$ are exactly $1/r$ times the corresponding totals on $V$. The small-prime total on $V$ costs at most $(a_0/2+o(1))M$ by the small-prime argument of the original-kernel note, using $M\sim P/\log P$. At most one large single weight can be positive on each row since $2(K-1/a_0)>K$. Its value is at most $(1-a_0(K-1))_+$. This proves (6). The distinction between $p$ and $P$ causes no error here since the charges, the cutoff and the logarithms in this calculation all use $P$.

The function $V(K)$ in the original-kernel note, denoted $V_0(K)$ here to distinguish it from the union of rows, is an upper bound for $J_c(K)$. Its derivative bounds there imply that $V_0$ decreases for $K\ge1.7$. The checker evaluates $V_0(1.72)<.128304$ by the same rigorous quadrature. Thus the leading lower bound in (6) for $K\ge1.72$ is at least $.99967\,a_0\cdot.72-a_0/2>2.27\cdot.128304+.001$.

For $1.715\le K\le1.72$ we can reduce the large-single upper bound further. Set $d=.009$. On each row let $t_i$ be the largest $\log_P q$ for prime $q>\sqrt P$ dividing $N-i$, with $t_i=0$ if none exists. The saving relative to $w_K(1)$ is at least $a_0\min(d,1-t_i)$, since $1+1/a_0-K>d$. For fixed $0<s\le d$ the fraction of the original $M$ rows represented by $i\in V$ with $t_i>1-s$ is at most
$$
        \frac{8s}{(1-s)\cdot.28\cdot(.28-s)}+o(1)
        \le C s+o(1),\qquad C=\frac{8}{.991\cdot.28\cdot.271}.
$$
This is the direct sieve (8) of the fixed-owner note §6, with cutoff **$P$** in place of the variable called $p$ there. That part of the argument applies to every even height by summing over $(N-P)/P\le k\le N/P^{1-s}$ with interval length $P/k\ge P^{.28-s}$. It uses only $K=\log_P N\le1.72$ for this bound, with no need for a lower bound involving the next prime. Enlarging to all odd prime indices through $P$ and to primes $P^{1-s}<q\le P$ includes $q=p$ whenever it occurs in this strip. Divide its logarithmic mass bound by $(1-s)\log P$ and use $M\sim P/\log P$.

The mean saving on $V$ in units of $M$ is at least
$$
  a_0\int_0^d M^{-1}\#\{i\in V:t_i\le 1-s\}\,ds
         \ \ge\ a_0\left(.99967d-\tfrac12 C d^2(1+1/256)\right)-o(1)>.0062.
$$
The lower sum uses the 256 right endpoints $s=jd/256$, $1\le j\le256$, so all applications of (8) have fixed positive strip width. The large-single charge is shared equally, hence this saving improves (6) in the same normalization on each group. Since $V_0(1.715)<.128532$ by the checker, we have
$$
       .99967\,a_0\cdot.715-a_0/2+.0062>2.27\cdot.128532+.001.
$$
This proves (7) also in this interval.

For the full-band conditional statement the original-kernel input gives total single charges at most $(S_H(K)+o(1))M$ on the full list of prime indices through $P$, hence on $V$ by nonnegativity. The rational certificate there states $S_H(K)+2.27J_c(K)<.998592$. It follows that $r T_{U_j}/M\ge a-S_H(K)-o(1)$, and $.99967-.998592>.001$ proves (7). The division by $r$ occurs after bounding the single charges on the union. No uniformity for arbitrary prime subsets in the single-prime input is required. The sets of unordered prime pairs counted by these $r$ sums are disjoint since each such product exceeds $P$.
