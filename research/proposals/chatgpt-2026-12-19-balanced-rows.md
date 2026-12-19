# Equal products on disjoint sets of deficient rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** The finite selection and counting lemmas in §§1–2 are checked in [the branch build](https://github.com/paulbado/Goldbachproof/actions/runs/50498425153). The size estimate and additional coordinates of §3 and the analytic implications of §4 are mathematical arguments outside Lean. The exclusion of a first failure remains open.

Let $P,N$ be positive integers. Let $J$ be any subset of the odd primes through $P<N$. Call $i$ deficient at rank $Q$ if $i\le Q$ and every prime power dividing $N-i$ divides $N-j$ for some other odd prime $j\le Q$. Different powers can have different partners. Put
$$
 \mathcal L_0=\{q^a:q\ {\rm prime},\ a\ge1,\ q^a\mid N-i\text{ for some }i\in J\},
 \qquad m_t(S)=\#\{i\in S:t\mid N-i\}.
$$

## 1. A common set of earlier rows

[WilliamsonParityRows.lean](../../Goldbach/WilliamsonParityRows.lean) proves that there is $A\subseteq J$ of size at most $|\mathcal L_0|$ such that each $i\in J\setminus A$ can be joined to a subset of the members of $A$ strictly below $i$, forming a set $U$ with
$$
  m_t(U)\equiv0\pmod2\quad(t\in\mathcal L_0),\qquad
                 \prod_{j\in U}(N-j)\ \text{a square}.
$$
Every member of $U$ is deficient at **every** $Q\ge i$. If $N-i>1$, there is at least one partner, so two distinct deficits already exist at $Q=i$. The same choice of $A$ works for all these cutoffs. Process the indices in increasing order, retaining an index only if its incidence vector is independent of earlier retained vectors over the field of two elements. Each missing vector is a sum of the earlier ones. The parity condition sums over the positive powers of each prime to give even valuations.

More generally the parity construction works with any finite set of labels $\mathcal L$. Any prescribed subset outside the retained set can be completed to an even relation by adding retained indices, by symmetric difference. In particular there are at least $2^{\max(0,|J|-|\mathcal L|)}$ even relations, including the empty set.

[WilliamsonPowerBound.lean](../../Goldbach/WilliamsonPowerBound.lean) gives a finite estimate under the bad-family hypotheses. Here $N$ is even, each complement on the full set of odd prime rows is nonprime and all its prime divisors are strictly below $P$. The number of labels is at most the number of distinct prime bases present on the full set plus $\lfloor\sqrt N\rfloor$. Indeed if $a\ge2$, put $y=q^{\lfloor a/2\rfloor}$. Since $q$ is odd, $y-1$ for even $a$ and $y-2$ for odd $a$ are codes of opposite parity in $[0,\lfloor\sqrt N\rfloor)$. Recover $y$ from the code and $q$ from the least prime divisor of $y$.

For prime $P\ge3$, $P+2\le N$ and the full $J$, this gives at least
$$
          2^{\max(0,\,1+|\mathrm{topMissing}(P,N)|-\lfloor\sqrt N\rfloor)}
$$
even relations for $\mathcal L_0$. The [top test](../../Goldbach/WilliamsonTopRows.lean) counts missing odd primes $r<P$ with $2r>P-3$ by testing the unique possible odd index in $[3,P]$ congruent to $N$ modulo $r$, when it exists. The extra one counts the row $P$ itself beyond the available bases.

## 2. Exact counts and products

[WilliamsonBalancedRows.lean](../../Goldbach/WilliamsonBalancedRows.lean) proves the following for any finite $\mathcal L$ containing $\mathcal L_0\cup\{1\}$. There is a possibly different $A\subseteq J$ with
$$
       2^{|A|}\le\prod_{t\in\mathcal L}(1+m_t(J)).
$$
For every $i\in J\setminus A$ there exist disjoint $S,T\subseteq J$ such that $i\in S$ and every other member of $S\cup T$ belongs to $A$ and is strictly smaller than $i$. Simultaneously
$$
    m_t(S)=m_t(T)\quad(t\in\mathcal L),\qquad
    |S|=|T|,\qquad
    \prod_{j\in S}(N-j)=\prod_{j\in T}(N-j).
$$
All members of $S\cup T$ are deficient at every $Q\ge i$. Retain an index precisely when adjoining it keeps the vectors of counts distinct for all subsets of the retained set. A collision must use the new index on just one side. Cancel the intersection. The count for $1$ gives equality of sizes and summing the counts for each prime base gives equality of valuations. The union has even counts, so §1 gives persistence.

There is a second conclusion, proved as `balanced_partition` in the same file. Choose a **single pair** of disjoint sets $S,T\subseteq J$ having identical counts and maximizing $|S\cup T|$. Then the same product and size equalities hold, all rows in the union are deficient at $P$, and
$$
                 2^{|J\setminus(S\cup T)|}\le\prod_{t\in\mathcal L}(1+m_t(J)).
$$
Otherwise two subsets of the remainder would have identical vectors. After removing their common part we could enlarge the pair. This argument uses a maximum over finitely many pairs. It does not assert that both sides of this pair are contained in the earlier set $A$.

**A small example in the band.** Take $P=4261$, $N=1123608$, so $P^5\le N^3$ and $N^{25}\le P^{42}$. Take $S=\{17,4253\}$ and $T=\{2131,2143\}$. The factorizations are
$$
 \begin{array}{ll}
 N-17=7\cdot151\cdot1063,&N-4253=5\cdot211\cdot1061,\\
 N-2131=7\cdot151\cdot1061,&N-2143=5\cdot211\cdot1063 .
 \end{array}
$$
Thus every prime-power count agrees, the products are both $1257697203805$, and the four indices are deficient at $P$. Yet $N-5=13\cdot19\cdot4549$ with $4549>P$ prime. This illustrates why an equal-product relation on a subset alone cannot resolve the full-family question. [Finite checks](../../scripts/all_moduli_20261219.py) include the example.

## 3. Size of the common set in the residual band

Let $P$ tend to infinity, $0<\epsilon<1/3$ be fixed, $P^{5/3}\le N\le P^{2-\epsilon}$ even, $L=\log P$. Fix $C\ge0$ and a subinterval of $[1,P]$ of length $H$ with $P/L^C\le H\le P$ (the full interval of indices can equivalently be taken as $(0,P]$). Let $J$ be any subset of the odd prime indices there on which all prime factors of $N-i$ are at most $P$. In particular one can use the full set of prime rows under the bad-family hypotheses. Set
$$
 Y=H/L^3,\qquad k=\lfloor\sqrt{H\log L/L^3}\rfloor,\qquad
 \mathcal L=\mathcal L_0\cup\{1,\ldots,\lfloor Y\rfloor\}.
$$
Then the common set $A$ of §2 can be taken to satisfy
$$
                   |A|\ll_{\epsilon,C} H\log L/L^2. \tag{1}
$$
The same estimate holds if we also require simultaneous equality of the first $k$ power sums of the indices and exact agreement in every residue class modulo every $d\le k$. Each side then has at least $k+1$ indices.

**Proof of the cost bound.** The logarithm of the product in §2 costs $O(YL)$ up to $Y$. Above $Y$ each factor costs at most $m_t(J)\log2$. Prime powers of exponent at least two cost $O(\sqrt N \log N(1+H/Y))$, which is negligible. For the primes $Y<q\le P$ we need the total count of pairs $(i,q)$ with $N-i=mq$. Those with $(m,N)>1$ require $i\mid N$ and cost $O(L^2)$ in total. Otherwise
$$
          (N-P)/P\le m\le N/Y,\qquad T=H/m\ge P^{\epsilon-o(1)}.
$$
At each $m$ the variable $q$ ranges over an interval of length at most $T$. The direct two-dimensional upper sieve in [the progression note](chatgpt-2026-12-19-owner-progression.md) §6, equation (9), applies with length $T$ and logarithmic parameter $L$. Its proof uses only the interval length, $\log T\gg_\epsilon L$, $(m,N)=1$ and $Nm=P^{O(1)}$. Hence the cost is at most a constant depending on $\epsilon$ times
$$
       \frac H{L^2}\sum_{\substack{(N-P)/P\le m\le N/Y\\(m,N)=1}}
               \frac{\mathfrak S(Nm)}m\ll_C \frac{H\log L}{L^2}.
$$
Here the harmonic mean proof in the same section gives the logarithm of the endpoint ratio plus $o(1)$, since the lower endpoint is $\gg P^{2/3}$ and the ratio is $O(L^{C+3})$. This proves (1) without any distribution hypothesis about shifted primes.

For the extra coordinates, append the sums of $i^j$ for $1\le j\le k$ and the counts of each residue class for each $1\le d\le k$ to the integral vectors used in §2. Their added logarithmic cost is at most
$$
    \sum_{j=1}^k\log(1+|J|P^j)+
      \sum_{d=1}^k d\log(1+|J|)=O(k^2L)=O(H\log L/L^2).
$$
Use the same retention rule on these extended vectors. For the single maximal pair one can impose all the extra equalities by maximizing the union under the extended vector condition. The identical cost bound applies to the number of uncovered indices. If the common size of $S,T$ were at most $k$, Newton's identities and equality of the power sums would give identical monic polynomials with these sets of roots. This contradicts disjointness and $i\in S$.

For $H=P$ and all prime rows, (1) makes $A$ a vanishing fraction of the rows by the prime number theorem. Thus a hypothetical failure forces large equal-product relations already at almost every prime cutoff. The proof works on any subset with the stated factor support. Establishing an incompatibility with the arithmetic of a *full* prime family remains necessary.

## 4. A signed discrepancy shared by two disjoint halves

Here is a pointwise consequence for the collective-deficit question. It uses the **sieve calculation** of [the all-moduli note](chatgpt-2026-12-19-all-moduli.md) §5. We do not assume its distribution estimate (1) at the given height.

Suppose $P$ is prime with predecessor $p$, $P^{5/3}\le N\le P^{2-\epsilon}$, and every odd prime row through $P$ has prime factors strictly below $P$. In this section use $L=\log p$, $K'=\log_p N$ and take $J=I$ to be all odd primes through $p$. Put $\delta=.24\epsilon$, or $\delta=.0784$ in the band through $P^{1.68}$ with $\epsilon=.32$. Write $\theta=1-\delta$ and $D=p^\theta$. Let $Q_0=\sqrt p/L^{B_0}$ with $B_0$ sufficiently large for Bombieri–Vinogradov with a saving of four logarithms.

Take the maximal pair of §2, including all integer labels through $p/L^3$ and all the occurring prime powers. Apply §3 with the cutoff $p$, using $K'\le2-\epsilon/2$ for large $p$. This gives
$$
 |S|=|T|=\tfrac12|I|+O_\epsilon(p\log L/L^2).
$$
They have equal products and all their rows are deficient already at $p$. The moment and residue conditions of §3 may be imposed simultaneously. Since $D\le p/L^3$ eventually, the signed errors
$$
        e_s(U)=m_s(U)-|U|/\varphi(s),\qquad (s,N)=1,\quad s\le D
$$
agree **exactly** for $U=S,T$.

Use the following explicit coefficients, all independent of which rows were selected. Start with $c_s=0$ for every $s\le D$. Make both of these additions, only for moduli coprime to $N$.

1. Add $\log_p q$ to $c_q$ for every prime $Q_0<q\le D$.
2. For each integer $(N-p)/p\le k\le N/D$ coprime to $N$, put $z_k=\sqrt{D/k}$ and use the Selberg coefficients $\lambda_{k,d}$ of (6)–(7) in the all-moduli note, with sign $\mu(d)$ and zero off the squarefree support coprime to $N$. For every $d,e\le z_k$ add
$$
             (K'-\log_p k)\lambda_{k,d}\lambda_{k,e}
$$
to $c_{k[d,e]}$, where $[d,e]$ is the least common multiple.

Then for all sufficiently large $p$ we have the common lower bound
$$
 \boxed{\displaystyle
   \sum_{s} c_s e_s(S)=\sum_{s} c_s e_s(T)>.0035\,|S|.}               \tag{2}
$$
The sums here and below run over the support of $c_s$. Every modulus is greater than $Q_0$ and at most $D$. The composite contribution requires a divisor $k$ in the stated range. The coefficients can have either sign.

**Proof.** Fix either half $U$. Its mean logarithmic mass $\sum_{i\in U}\log_p(N-i)/|U|$ is $K'+o(1)$. Higher powers cost $o(|U|)$ in total in these units by the fixed-owner argument, since $|U|\asymp p/L$. Rows with $i\mid N$ cost $o(|U|)$ as well. The sum for prime bases up to $Q_0$ on $U$ is bounded above by half of that on $I$ by equality of counts and disjointness. Bombieri–Vinogradov and Mertens bound this by
$$
          |U|\sum_{\substack{q\le Q_0,\ q\ {\rm prime}\\(q,N)=1}}
                   \frac{\log_p q}{q-1}+o(|U|).
$$
For $Q_0<q\le D$ keep the signed discrepancy in the first addition. The two reference terms together cost at most $(\theta+o(1))|U|$. For $D<q\le p$, each occurrence has $k=(N-i)/q$ in the indicated range and $\log_p q\le K'-\log_p k$. After excluding $i\mid N$, the corresponding square
$$
      \left(\sum_{\substack{d\le z_k\\kd\mid N-i}}\lambda_{k,d}\right)^2
$$
equals one on these occurrences. It is nonnegative on all other rows with $k\mid N-i$. Sum the expanded square on the whole half, retaining the signed discrepancies in the second addition. Its reference sum is exactly the same as in the all-moduli calculation with $m_I$ replaced by $|U|$. All bases are $\le p$ by consecutivity. Consequently
$$
 \frac{\sum_s c_s e_s(U)}{|U|}\ge
 K'-\theta-2\delta-2(K'-\theta)\log\frac{2-K'-\delta}{2-K'-2\delta}-o(1).
$$
The rational margins checked for (5) in that note put this above $.0035$ since the right side before the vanishing term is at least $K'$ times $.0119$ in the full-band choice and at least $K'$ times $.0022$ in the narrower choice, up to $o(1)$. Here $K'\ge5/3$.

**Size of the common set of discrepancies.** We have $|c_s|\le 3\tau(s)^2$ by the four choices per prime in the all-moduli calculation, and $|e_s(U)|\ll pL/s$. The same weighted Cauchy bound as in that calculation, applied in reverse to (2), gives
$$
     \sum_s|e_s(U)|\gg_\epsilon p/L^{19}.
$$
Terms of relative size at most $L^{-22}$ compared with $|U|/\varphi(s)$ have total $O(p/L^{21})$ by $\sum_{s\le D}1/\varphi(s)\ll L^2$. Each remaining term is $O(pL/Q_0)$. Thus at least $\sqrt p/L^{B_0+21}$ distinct moduli satisfy
$$
              |e_s(S)|=|e_s(T)|>L^{-22}|S|/\varphi(s)
$$
for large $p$. This is a common set of moduli for the same two halves. It does not assert that all discrepancies are positive, or that such a simultaneous deviation is impossible at an exceptional height.
