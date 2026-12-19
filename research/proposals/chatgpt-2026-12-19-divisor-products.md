# All divisors of a common product in the simultaneous tests

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Necessary condition for independent review. Pointwise exclusion is open.
- **Inputs** [Common products](chatgpt-2026-12-19-common-products.md), especially §§2–4.
- **Checks** [Finite identities for the centered products](../../scripts/divisor_products_20261219.py)

## 1. A common integer with a growing number of factors

Keep $L=\log P$, $M=P/L$, the scores $S,T$ and the root thresholds $a,b,\beta$ of the common products result. Put $L_2=\log L$.

**Proposition.** If $W=0$, for all sufficiently large $P$ there is a squarefree $R=P^{o(1)}$ coprime to $N$, with $\Omega(R)\gg\sqrt{L_2}$, and a set of more than $P^{.5008}$ primes $q>\sqrt P$ such that
$$
            T_q>.011,\qquad T_{qd}>.01\quad\text{for every } d\mid R.       \tag{1}
$$
All prime factors of $R$ are between $e^{\sqrt L}$ and $e^{L^{3/4}}$. The same conclusion holds separately with more than $P^{.51}$ primes, $S_q>.0402$ and $S_{qd}>.04$.

For the fixed $k$ Cartesian product assertion of the common products note there is also an improvement when $k\ge2$. The same conclusion there holds with $\gg_k (L L_2^2)^{1/k}$ primes in **each** of the $k$ sets.

These statements concern moduli below $P$. The extension from $q$ to $qd$ controls normalized counts in different residue classes. It does not produce a contradiction from the number of classes.

## 2. A bound on all the differences

Use the disjoint prime windows $\mathcal R_j$ of §2 of common products, with fixed $k$, and their union $\mathcal R$. Denote their outer exponents by $\theta_0,\theta_k$. Use $k=1$ for (1). Let $\mathcal D$ consist of the squarefree products of at least one and at most $L_2$ primes of $\mathcal R$. Both $\max\mathcal D$ and $|\mathcal D|$ are at most $\exp(L_2 L^{\theta_k})=P^{o(1)}$. Thus even the largest products leave every retained root $q$ of that note in the same exponent cells, with $qd\le P^{1-\sigma/2}$, where $\sigma=10^{-10}$.

For any one of the five components $X$ of the tests use the difference
$$
 \Delta_d X_q=\sum_{e\mid d}\mu(d/e) X_{qe}
$$
with $\mu$ the Möbius function. Uniformly in the root,
$$
                 \boxed{\quad A=\sum_{d\in\mathcal D}
                         \frac{|\Delta_d X_q|^2}{d}\ll_k 1 .\quad}              \tag{2}
$$
In particular this bounds a sum over a growing number of orders of differences.

Let $G(i)$ include the sign of the actual count in $X$. The constant centering cancels. Write
$$
 Z_d(i)=\prod_{r\mid d}(\mathbf1_{r\mid N-i}-1/r),\qquad
 Y(i)=\sum_{d\in\mathcal D}(\Delta_d X_q) Z_d(i).
$$
Expansion gives $\Delta_d X_q/d=(q/M)\sum_{q\mid N-i,\ i\le P} G(i) Z_d(i)$, and therefore
$$
                   A=\frac qM\sum_{q\mid N-i,\ i\le P}G(i)Y(i).                \tag{3}
$$
The individual components are $O(L)$ by bounded weights and the trivial count in a residue class, including the reference. Hence $|\Delta_d X_q|\ll L\,2^{L_2}\ll L^2$ and $|Y(i)|\le P^{o(1)}$. For the prime count, indices through $P^\alpha$, $\alpha=\sigma/100$, cost $o(1)$ in (3) as at most one lies in the class and $q/M\le LP^{-\sigma}$. All remaining contributing indices are $P^\alpha$-rough.

We claim that for the rough support $\mathcal I_q$ in §3 of common products,
$$
                       \frac qM\sum_{i\in\mathcal I_q}Y(i)^2\ll_k A+o(1).
$$
Use the same nonnegative linear sieve majorant on the index with level $P^{3\alpha}$. The expansion has $P^{o(1)}$ terms, with total absolute coefficient sum $P^{o(1)}$. Thus the scaled counting errors are $O(LP^{3\alpha-\sigma+o(1)})=o(1)$.

For the missing main terms when a sieve divisor and a modulus have a common factor, one needs a sharper bound on the coefficients with reciprocal weights. As before write $c$ for the product of the distinct selected primes in a monomial. The sum of its absolute coefficients weighted by $1/c$, over the expanded square, is at most
$$
 O(L^4)\prod_{r\in\mathcal R}(1+8/r)=L^{O_k(1)}.
$$
Indeed the absolute expansion at a prime chosen in just one of the two products contributes $2/r$ for each of the two choices. If chosen in both, it contributes $1/r+3/r^2\le4/r$. The earlier bound for the lost divisor sum is now $O(L(1+2L_2)\exp(-L^{\theta_0}))$ since $qc$ has at most $1+2L_2$ prime factors. After scaling the product of these bounds with $L$ is $o(1)$.

The main term has the same bounded sieve factor as before. In the independent Bernoulli expectation two different products $Z_d,Z_e$ have mean product zero, by a prime in the symmetric difference. Each squared product has mean $\prod_{r\mid d}(1/r)(1-1/r)\le1/d$. This proves the claim. By (3), Cauchy and $q|\mathcal I_q|/M\ll1$ we get $A\ll_k\sqrt A+o(1)$ and hence (2).

## 3. All divisors simultaneously

Now set $k=1$, $H=\sum_{r\in\mathcal R}1/r=L_2/4+o(1)$. Draw $m=\lfloor c\sqrt H\rfloor$ primes independently with probabilities $1/(Hr)$, with $c>0$ a sufficiently small fixed constant. Let $E$ be the event that all draws are distinct. Its complement has probability $O(m^2e^{-\sqrt L})=o(1)$. For $J\subseteq\{1,\dots,m\}$ write $d_J$ for the product of the corresponding draws. If $|J|=j\ge1$ then (2) gives
$$
          \mathbb E[\mathbf1_E |\Delta_{d_J} X_q|^2]
                      \le C j!/H^j
$$
since a given squarefree product has exactly $j!$ orderings. The constant $C$ is common to all five components and all roots. The expressions restricted to $E$ are interpreted as zero off it.

For any good root, Cauchy and $\binom mj\le m^j/j!$ give
$$
 \mathbb E\left[\mathbf1_E\sum_X\sum_{J\ne\varnothing}|\Delta_{d_J}X_q|\right]
    \le 5\sqrt C\sum_{j=1}^m \binom mj\frac{\sqrt{j!}}{H^{j/2}}
    \le 5\sqrt C\frac c{1-c}.
$$
Choose $c<1$ with the last bound below $10^{-4}/4$. By Markov the draws are distinct and the displayed sum is at most $10^{-4}$ with probability above $1/2$ for large $P$. On this event put $R=d_{\{1,\dots,m\}}$. By inversion
$$
              X_{qd}-X_q=\sum_{e\mid d,\ e>1}\Delta_e X_q
$$
so every component changes by at most $10^{-4}$ for every $d\mid R$. This suffices for (1) since $a-b>10^{-4}$. Averaging over more than $P^{.5+\beta+10^{-6}}$ good roots, one realization works for more than $P^{.5+\beta}$ of them.

## 4. Larger common sets for fixed $k\ge2$

Return to the $k$ disjoint windows and let $\eta=10^{-4}/2^k$. For a fixed good root call a prime $r$ acceptable if $|\Delta_r X_q|\le\eta$ for all components. By (2) the probability of an unacceptable draw in any one window is $O_k(1/L_2)$. Condition the draws independently in each window on acceptability. Under these conditional laws a tuple of one draw per window fails any bound
$$
                  |\Delta_{d_J}X_q|\le\eta,\qquad |J|\ge2
$$
with probability $O_k(1/L_2^2)$ in total. Indeed for fixed $J$ the second moment is $O_k(1/L_2^{|J|})$ by (2), since the acceptable reciprocal mass in each window is $\gg_k L_2$ and the representation of $d_J$ is unique. Inversion shows that all subproducts work whenever the bounds hold.

Take $C_k\ge1$ bounding the conditional failure probability times $L_2^2$. Apply the distinct Cartesian product argument of §4 of common products, replacing $\log L$ in the failure bounds by $L_2^2$ and taking
$$
          m=\left\lfloor\left(\frac{L L_2^2}{4\cdot10^6(C_k+k)}
                         \right)^{1/k}\right\rfloor .
$$
The largest conditional atom is still at most $\exp(-L^{\theta_0})$, and $m^{k-1}/L_2^2=o(L^{\theta_0})$. Thus conditional success for all tuples with distinct draws in each window has probability at least $P^{-1/(2\cdot10^6)}$.

The common sampling law before conditioning is independent of the root. In this law the probability of acceptability of all $km$ draws for any fixed good root is at least $\exp(-O_k(m/L_2))=P^{-o(1)}$ since $k\ge2$. Multiplying the two probabilities and summing over the good roots gives a realization with more than $P^{.5+\beta}$ successful roots. This proves the improvement.
