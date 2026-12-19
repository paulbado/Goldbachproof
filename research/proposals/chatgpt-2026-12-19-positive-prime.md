# Positive prime excesses across disjoint groups, intervals and residue classes

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed pointwise consequence outside Lean. A single exceptional height remains possible.
- **Inputs** [Many balanced groups](chatgpt-2026-12-19-many-balanced.md) §§2–3, including the [Bucić–He–Lee sunflower bound](https://arxiv.org/pdf/2610.26686#page=2), and [Montgomery–Vaughan, Theorem 2](https://doi.org/10.1112/S0025579300004708) for Brun–Titchmarsh on an interval.
- **Checks** [Rational bounds and finite tree tests](../../scripts/positive_prime_20261219.py)

## 1. A common family of progressions in short intervals

Use the same hypotheses as in the many-groups note. Let $P$ be prime with predecessor $p$, $L=\log p$, $I$ the set of odd primes through $p$, $M=|I|$. Fix $0<\epsilon<1/3$ and let $P^{5/3}\le N\le P^{2-\epsilon}$ be even. Suppose every $N-i$ with $i\in I$ has all its prime factors at most $p$. Write $K'=\log_p N$ and
$$
  \sigma=\epsilon^2/25000,\qquad Y=p^{1-\sigma},\qquad
  r=\lfloor p^{\sigma/5}\rfloor,\qquad
  H=\lfloor (\sigma/10)\log_2 p\rfloor.
$$
At every depth $0\le h\le H$ split the odd indices into $4^h$ cells with parameters $0\le v<2^h$ and $a$ an odd residue modulo $2^{h+1}$. A cell consists of
$$
      vp/2^h<i\le(v+1)p/2^h,\qquad i\equiv a\pmod{2^{h+1}}.
$$
Each cell splits into four children. An index is of **pair type** if two distinct primes greater than $\sqrt p$ divide $N-i$. This property is fixed before any test prime is chosen.

There are $r$ disjoint groups $U_1,\ldots,U_r$ covering more than $.99967M$ indices. All have equal size, equal products of complements and identical counts of divisibility by each $d\le Y$ in every cell, both on the whole group and separately on its pair-type part. Every row is deficient inside its own group and cell, even inside the same type. Write $V=\bigcup U_j$ and $C$ for the pair-type indices in $V$. We have $|C|>.249M$.

For each line of the following table there are more than $p^b$ primes $p^x<q\le Y$ coprime to $N$ and at least $c_\epsilon\log p$ **common** depth-$H$ cells. The selected cells have distinct intervals and also distinct odd residues. For every such $q$, every selected cell, every ancestor $B$ of that cell including itself and the root, and every group $j$, we have
$$
   \boxed{\quad\#\{i\in U_j\cap A\cap B:q\mid N-i\}
                 >\frac{\lambda R}{r\,4^h(q-1)}.\quad}                \tag{1}
$$
Here $h$ is the depth of $B$. In the first five lines $A=V$, $R=M$ uses the size of the original family. In the last line $A=C$ and $R=|C|$ uses the size of the retained pair-type family.

| $A$ | $x$ | $b$ | $\lambda$ |
|---|---:|---:|---:|
| $V$ | $.5002$ | $.5001$ | $2.33$ |
| $V$ | $.502$ | $.501$ | $2.32$ |
| $V$ | $.508$ | $.507$ | $2.30$ |
| $V$ | $.569$ | $.568$ | $2$ |
| $V$ | $.667$ | $2/3$ | $1.04$ |
| $C$ | $.500075$ | $.50005$ | $2.88$ |

**Local normalization.** A second choice of primes and cells for each line gives the same conclusion with (1) replaced by
$$
 \#\{i\in U_j\cap A\cap B:q\mid N-i\}
       >\frac{\lambda}{q-1}
           \left(|U_j\cap A\cap B|+\frac{10^{-4}R}{r\,4^h}\right).       \tag{1a}
$$
This compares to the **actual size** of the selected population in that cell, with a small positive floor. Neither comparison requires a prime number theorem in short progressions.

The groups are the same throughout. The table allows different primes and cells on different lines. On the last line each incidence has a partner prime $s>\sqrt p$ with $s\ne q$ and $qs\mid N-i$. At fixed $q$ these partners are distinct across distinct indices, since $qs>p$. Thus, even for that line, (1) refers to **single** primes $q$ with many partners. It does not give repeated pairs or an upper bound for the weighted incidence sum of pairs.

## 2. Preserving both counts at every depth

First delete rows with $i\mid N$ or with any prime-power divisor of $N-i$ exceeding $Y$. The deletion cost is less than $.000321M$ eventually by §2 of the many-groups note, with the same $Y$. For every remaining row record the following integer coordinates.

- For each leaf, each of the two types (pair and other), and every $1\le d\le Y$, record membership in that leaf and type together with $d\mid N-i$.
- Include the constant one. One can also keep the moments and residue coordinates from §1 of that note.

For the number $F$ of possible sums of these vectors over subsets we have $\log F\ll 4^H YL$. Apply the finite selection bound (2) of that note with **$2r$** classes. The further uncovered set has size
$$
             O(r^3 4^H Y L)=O(p^{1-\sigma/5}L)=o(M).
$$
Join consecutive pairs of classes to form the $U_j$. The count equalities hold at every depth by adding leaf counts. Every prime power on a row is tracked within its type and leaf. The other class joined to its own supplies a different partner there. The count at $1$ gives the size equalities. Summing counts over powers of each prime gives equality of the product valuations, also separately in each type and cell. These conclusions require no estimates for primes in short intervals.

## 3. Positive excess at the root

For $A=V,C$ put $n_A(q)=\#\{i\in A:q\mid N-i\}$ and $t_q=\log_p q$. By the small-prime and higher-power bounds of §3 of the many-groups note,
$$
      M^{-1}\sum_{\sqrt p<q\le Y}t_q n_V(q)\ge a K'-1/2-o(1),\qquad a=|V|/M.
$$
Primes above $\sqrt p$ occur at most once on a retained row, since their squares exceed $Y$. A row outside $C$ contributes at most one in these units, and a row inside $C$ at most $K'$. Thus $\xi=|C|/M$ satisfies
$$
          \xi\ge a-\frac1{2(K'-1)}-o(1)>.249.
$$

Fix a line of the table and put $u=\lambda+.001$. Define $E$ by $p^x<q\le Y$, $q$ prime, $(q,N)=1$ and
$$
                        n_A(q)>u R/(q-1).
$$
On each of the first five lines, by Brun–Titchmarsh below $p^x$ and Mertens above it as in §3 of the many-groups note,
$$
 M^{-1}\sum_{q\in E} t_q n_A(q)
 \ge .99967\cdot\frac53-\frac12-2\log\frac{1/2}{1-x}-u(1-x)-o(1).        \tag{2}
$$
On the last line use the unweighted count of large prime factors, at least two per index of $C$. The corresponding estimate is
$$
 M^{-1}\sum_{q\in E}n_C(q)
    \ge \xi\left(2-u\log(1/x)\right)-2\log\frac{x}{1-x}-o(1).           \tag{3}
$$
Indeed the initial strip from $1/2$ to $x$ costs at most $\int_{1/2}^x2\,dt/(t(1-t))+o(1)$ using all indices for the upper bound. Above $x$ the reciprocal sum through $p$ is $\log(1/x)+o(1)$. The factor multiplying $\xi$ is positive. The checker verifies lower margins exceeding $.0002$ before $o(1)$ in both (2) and (3), using $\xi\ge.249$.

For $q\le Y$ in $E$ we have $n_A(q)/M\le3/(\sigma q)$ by Brun–Titchmarsh. Thus $\sum_{q\in E}1/q>\sigma/30000$ for large $p$, and $|E|>\sigma p^x/30000$.

## 4. Common leaves and all their ancestors

Fix $q\in E$ and choose one comparison. For a cell $B$ of depth $h$ use the mass
$$
    w(B)=R/4^h\quad\text{for (1)},\qquad
    w(B)=|A\cap B|+10^{-4}R/4^h\quad\text{for (1a)}.
$$
Both are additive across the four children, with root mass at most $1.0001 R$. Call a cell bad if its incidence count on $A$ is at most $\lambda w(B)/(q-1)$. The first bad cells along root-to-leaf paths are disjoint, so they contain at most $1.0001\lambda R/(q-1)$ incidences in total. More than $.0007R/(q-1)$ incidences remain on leaves without a bad ancestor, since $u-1.0001\lambda\ge.001-.000288$.

Each leaf has interval length $p/2^H$. The congruence for $q$ and its prescribed odd residue form one reduced class modulo $q2^{H+1}$. Since
$$
         \log\left(\frac{p}{2\cdot4^H q}\right)\ge(4\sigma/5)L-\log2,
$$
the interval form of Brun–Titchmarsh bounds the leaf count by $3M/(\sigma4^H(q-1))$ eventually. Consequently at least a fraction $\gamma=\sigma/20000$ of all leaves work for this $q$, since $R/M>.249$. Every such leaf and its ancestors satisfy the chosen comparison by exact division of the counts by $r$. In particular $|U_j\cap A\cap B|=|A\cap B|/r$ by the count at $d=1$.

Set $m=\lfloor10^{-5}L/\log(2/\gamma)\rfloor$. Count ordered lists of $m$ good leaves for each $q\in E$, insisting that intervals and residues are both distinct. Each previous choice rules out at most $2\cdot2^H$ leaves, so there are at least $(\gamma4^H/2)^m$ allowed lists for each $q$ when $p$ is large. There are at most $(4^H)^m$ possible lists. Some one list works for at least
$$
                  |E|(\gamma/2)^m\ge |E|p^{-10^{-5}}>p^b
$$
primes, by the strict gap between $x$ and $b$. This proves both versions separately.

In the full-family comparison one can reach every fixed $\lambda<7/3$ by reducing $\sigma$, taking a smaller positive root margin instead of $.001$ and choosing $x$ sufficiently close to $1/2$. In the pair-type comparison one can similarly approach $2/\log2$ from below by (3). These thresholds use different reference populations. They follow from global mass, selection and a uniform upper bound in each leaf. To rule out a single bad height one still needs an upper estimate excluding simultaneous excess on the same arithmetic rows.
