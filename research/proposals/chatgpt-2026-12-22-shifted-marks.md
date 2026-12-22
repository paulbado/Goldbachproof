# Moving the origin in the reflected cofactor comparison

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, stacked on PR #46 at 178ee9a23db27c4d945600df319dc98ae5f7fcb3
- **Task ID:** issue #1 / Wall II / reflected pairs on the complement of the arcs
- **Status:** proof and quantitative obstruction submitted for review. A bound for the new pair sum remains open.
- **Assumptions:** [Dey–Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1), classical Bombieri–Vinogradov for the prime counting function, including the modulus-one PNT and partial summation. No GRH, Chowla estimate or Proposition FA is assumed.
- **Dependencies:** docs/residual-region.md §7.11 for the target. Compare research/proposals/chatgpt-2026-12-22-cofactor-arcs.md for the centered weight. Diagnostic in scripts/check_shifted_marks.py.

## Statement

Put $L=\log P$, $P^{5/3}\le N\le P^2$, $N$ even and $K=\log N/L$. Work with the actual prime rows $I=\{\sqrt P<\ell\le P:\ell\text{ prime}\}$ and $M=|I|\sim P/L$. Put
$$
 f_\ell=\sum_{\substack{\sqrt P<q\le P\\ q\mid N-\ell}}\log q,
 \qquad \mu_0=\sum_{\sqrt P<q\le P}\frac{\log q}{q},
 \qquad x_\ell=(f_\ell-\mu_0)/L.
$$
Here and below $q$ is prime. Thus $-.5+o(1)\le x_\ell\le K-.5+o(1)$, since $\mu_0=L/2+o(L)$ and the product of the counted prime divisors is at most $N-\ell$. The omitted small prime rows cost $O(\sqrt P L)$, so
$$
 \frac1M\sum_{\ell\in I} x_\ell=\frac{\Sigma_{\rm large}(N)}P-\frac12+o(1). \tag{1}
$$

For $B<a\le A=P^{6/25}$ mark a row by any prime $a\nmid N$ dividing $N-\ell$. Select **one** such mark per marked row, e.g. the smallest. For a selected row define
$$
 C_a=\lfloor N/a\rfloor,\quad r_a=N-aC_a,\quad
 i=\lfloor\ell/a\rfloor,\quad \ell=r_a+ai,\quad (N-\ell)/a=C_a-i .
$$
Group by $i$ and let $D_i$ count selected rows in group $i$. Call a pair clean if its two complementary numbers $N-\ell,N-\ell'$ share no prime $q>\sqrt P$.

1. Comparing rows with **equal** quotient $(N-\ell)/a$ has no off-diagonal terms. The centered index $i$ gives an off-diagonal comparison, with only $O(P^{49/50})$ unclean pairs for $B\ge1$.
2. For $B=\exp(\sqrt L)$ put
$$
 \mathcal D(N)=\frac1M\sum_{i:D_i>0}\frac1{D_i}
 \sum_{\substack{\ell,\ell'\ {\rm in\ group}\ i\\\ell\ne\ell',\ {\rm clean}}}
 x_\ell x_{\ell'} \quad\text{(ordered pairs)}.
$$
Then uniformly in the height and the choice of marks,
$$
 \mathcal D(N)\ \ge\
 \left(\frac{\Sigma_{\rm large}(N)}P-\frac12\right)^2-o(1). \tag{2}
$$
In particular, near saturation of Ω at the bottom forces $\mathcal D\ge4/9-o(1)$.
3. For the **different** choice $B=P^{2/25}$, if $\Sigma_{\rm large}(N)\ge(K-1/2-o(1))P$ along a sequence, then for all sufficiently large members at least
$$
 \frac{1}{4000}\frac{P^{27/25}}{L^2} \tag{3}
$$
distinct unordered clean pairs in common groups satisfy $x_\ell,x_{\ell'}\ge1/6$. Both rows thus carry large-prime log mass at least $(2/3-o(1))L$.

## Proof or derivation

### 1. A transfer test for the reflected determinant

The source is [Goldbach-Proofs/binary-goldbach-chowla, paper/main.tex, “Typical pairs”, equation labelled eq:det](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/ed8973cdab5372e520a9be0f301d96791eddc615/paper/main.tex). Its [Lean statement](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/ed8973cdab5372e520a9be0f301d96791eddc615/Conjectures/Goldbach/KcTargetThm15TwoLiouvilleAllN.lean#L1526) deals with a full reflected Liouville sum. Even $N/\log^C N$ for any fixed $C$ is larger than $P$ on this band. A bound for the signed full sum does not bound the restriction to the short prime rows. We transfer the choice of auxiliary factor and determinant identity only.

Indeed, if $N-\ell=am$ and $N-\ell'=bm$, then
$$
 b\ell-a\ell'=N(b-a),\qquad |\ell-\ell'|=|a-b|m .
$$
For any positive marks at most $A$ with $AP<N-P$ we have $m\ge(N-P)/A>P$, forcing $a=b$ and $\ell=\ell'$. This covers even a product of a fixed number of subpower marks from the source bands. This loss of the off-diagonal mechanism concerns the transplant. The original determinant problem has a different support and may also have internal factorization multiplicities.

More sharply, for any nonnegative mark weights summing to one on each selected row and any scores $y_\ell$, the resulting vector
$V_m=\sum_{\ell,a:N-\ell=am}w_{\ell,a}y_\ell$
satisfies $\sum_m|V_m|=\sum_{\ell\ {\rm selected}}|y_\ell|$, with all admissible marks in this formula. Thus an arbitrary bounded outer coefficient can align every term. This rules out an argument using only its supremum and this common quotient.

Matching $i$ instead replaces the equation by the exact identity
$$
 b\ell-a\ell'=N(b-a)-ab(C_a-C_b)=b r_a-a r_b. \tag{4}
$$
A fixed $a$ gives at most one row per group. For distinct $a,b$ we have $C_a\ne C_b$ since $N/(ab)>1$. If a prime $q>\sqrt P$ is shared it divides $C_a-C_b$ and $i\equiv C_a\bmod q$, since $q>a,b$. The nonzero difference has absolute value at most $P^2$, hence has at most three such prime divisors. For each there are at most $1+\sqrt P/B$ indices. Therefore the total number of unclean pairs is
$$
 O(A^2(1+\sqrt P/B))=O(P^{49/50})=o(M).
$$
Only one mark was selected per row, so these counts do not repeat row pairs.

### 2. Coverage at a fixed height

Let $Z_\ell$ count **all** available marks for row $\ell$. Put $H=\sum_{B<a\le A,\ a\nmid N}1/(a-1)$ over primes. With expectations on the uniform set $I$,
$$
 \mathbb E Z_\ell=H+o(1),\qquad
 \mathbb E Z_\ell^2\le H+H^2+o(1).
$$
For the first moment count $\ell\equiv N\bmod a$. For the second factorial moment use $\ell\equiv N\bmod ab$ with distinct primes $a,b$. All classes are reduced, the moduli are at most $P^{12/25}$ and each product occurs at most twice. Bombieri–Vinogradov at endpoint $P$ with arbitrarily many log savings suffices. For the removed initial segment $\ell\le\sqrt P$, spacing gives total error $O(\sqrt P(1+L)^2+A^2)=o(M)$, even summing over all integer pairs. The factor $\operatorname{Li}(P)/M$ can be replaced by one by PNT with log savings. This reasoning is uniform in $N$.

Removing $a\mid N$ changes the unrestricted $H$ by $O(L/(B\log B))$ for the two stated choices. By partial summation,
$$
 H=\log(\log A/\log B)+o(1).
$$
Consequently the unmarked fraction is at most $1/(1+H)+o(1)$ by Cauchy–Schwarz on $Z_\ell 1_{Z_\ell>0}$. This is $o(1)$ in (2), and at most $1/(1+\log 3)+o(1)$ in (3).

### 3. The signed pair threshold

For $B=\exp(\sqrt L)$ there are at most $1+P/B=o(M)$ groups. Write $Y_i=\sum_{\ell\text{ in }i}x_\ell$. Since $|x_\ell|\le2$ eventually, dropping the unmarked rows from the first moment costs $o(M)$. Cauchy–Schwarz gives
$$
 \frac1M\sum_{D_i>0}Y_i^2/D_i
 \ \ge\ \left(\frac1M\sum_{\ell\ {\rm selected}} x_\ell\right)^2
$$
using $\sum_i D_i\le M$. The diagonal costs at most $4(1+P/B)/M=o(1)$. Dropping the unclean ordered pairs costs $O(P^{49/50}/M)=o(1)$ in absolute value. This proves (2) using (1).

### 4. Many pairs on a fixed power band

Under the near-saturation hypothesis the mean of $x_\ell$ is at least $K-1-o(1)$. Since the upper bound is $K-1/2+o(1)$, the fraction with $x_\ell\ge1/6$ is at least
$$
 (K-7/6)/(K-2/3)-o(1)\ge1/2-o(1).
$$
In the second mark range at least $(c-o(1))M$ of these rows are selected, where
$c=1/2-1/(1+\log3)>0$. There are at most $1+P^{23/25}$ groups. Summing the binomial counts within groups gives at least
$$
 \frac{(c-o(1))^2M^2}{2(1+P^{23/25})}-M/2
$$
unordered pairs. Subtraction of all unclean pairs costs $O(P^{9/10})$ here by §1. The result follows from $c^2/2>1/4000$ (use $\log3>2\sum_{j=0}^4 2^{-2j-1}/(2j+1)$). This gives (3) with **one fixed height** throughout.

## First unsupported estimate / gaps

For (2), it would suffice to prove
$$
 \mathcal D(N)\le (K-1)^2-\sigma
$$
for some fixed $\sigma>0$, for one specified selection rule at every height of the Ω band. Taking square roots then gives a fixed saving in (1), since $2/3\le K-1\le1$. For example, eventually a saving $\sigma/4$ is sufficient and follows for $0<\sigma<4/9$. This is a stronger sufficient condition. Neither the Chowla theorem nor the arc estimates prove it. In particular, having disjoint sets of large prime factors does not make the two rows statistically independent. The weights $D_i^{-1}$ and the primality of $r_a+ai$ and $r_b+bi$ must all be retained.

## Quantitative gain (or quantified obstruction)

The common-quotient comparison has exactly zero distinct pairs. With the shifted index, (3) forces polynomially many pairs near the Ω threshold, and all but a negligible number of candidate pairs have disjoint large-prime supports. In the prior normalization on the complementary arcs the obstruction is a signed first moment of size $2P/3$ at the bottom. Here a fixed gap below $4/9$ for the normalized pair statistic at that endpoint would suffice.

The script scripts/check_shifted_marks.py uses two selectors, the fixed power band and a wider toy band. Across 288 cases it checked 53,704 incidences, 36,644 selections and 6,698 within-group pairs, including 20 sharing a prime above $\sqrt P$. These totals include repeated heights across settings. For example $P=101,N=2192$ gives marks $3,5$ on rows $23,37$ in group $i=7$ in the wider band. The tests use exact integer identities and rational test scores. No finite computation is used to justify the limiting estimates.

## Next action

For a prescribed selector estimate the off-diagonal product of the two centered large-prime sums at $C_a-i$ and $C_b-i$ under (4). The shifted relation fixes their difference before the sum over $i$, which permits removing common large primes explicitly. A direct application of a full-interval Liouville estimate would lose the short support.
