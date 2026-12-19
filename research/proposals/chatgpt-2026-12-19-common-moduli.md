# Simultaneous deficits and marked excess in the same residue classes

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Proposed necessary condition for review. The common classes have not been excluded.
- **Inputs** [Combined levels](chatgpt-2026-12-19-combined-levels.md), [marked indices](chatgpt-2026-12-19-marked-indices.md), [signed crossing](chatgpt-2026-12-19-rough-crossing.md), [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md).
- **Checks** [Integer comparison of all simultaneous costs](../../scripts/common_moduli_20261219.py)

## 1. An intersection at one height

Let $P^{5/3}\le N=P^K\le P^2$ with $N$ even. Put $M=P/\log P$. On primes $\sqrt P<q\le P$ write $t_q=\log_P q$, $\nu_q=t_q/q$ and
$$
 \begin{aligned}
 m_q&=\frac qM\#\{\ell\le P:\ell\text{ odd prime},\ q\mid N-\ell\},\\
 X_q(J)&=\frac qM\sum_{i\le P}J(i;K,t_q)
                    \left(\mathbf1_{q\mid N-i}-1/q\right).
 \end{aligned}
$$
Use the revised $z_1$ of §3 of the combined calculation, and define
$$
 \begin{aligned}
 D_q&=-X_q(\mathbf1_{P^-(i)>P^{z_1},\ 2\le\Omega(i)\le3}),\\
 B_q&=X_q(B),\quad L_q=X_q(B_{11}),\quad H_q=X_q(F).
 \end{aligned}
$$
Here $B,B_{11}$ are exactly the two nonnegative mark weights of §1 of the marked note. A mark imposes $p\mid i$ and a least prime factor of $i/p$ below $p$ and above a prescribed power of $P$. The weight $B_{11}$ restricts to $3\le\Omega(i)\le11$. Use the signed $F$ of the crossing note with its restriction $i>P^{.99999}$. Every test uses its own specified grid. Define
$$
 S_q=\min(m_q-1.4,D_q,B_q,H_q),\qquad
 T_q=\min(S_q,L_q),\qquad
 W=P^{-1}\sum_{\ell\le P,\ \ell\text{ odd prime}}\sum_{q>P,\ q\mid N-\ell}\log q .
$$

**Proposition.** At every such height for all sufficiently large $P$,
$$
       \boxed{\quad W+\sum_q\nu_q S_q>1/12,\qquad
                    W+\sum_q\nu_q T_q>.0106 .\quad}               \tag{1}
$$
Both have strict limiting margins. In particular, if every odd prime index has a $P$-smooth complement, the following two statements hold simultaneously.

| Set of prime moduli | Lower bound on $\sum \nu_q$ | Lower bound on cardinality |
|---|---:|---:|
| $S_q>.04$ | $.010$ | $P^{.51}$ |
| $T_q>.01$ | $.0008$ | $P^{.5008}$ |

Every modulus in the second set has more than $1.41M/q$ odd primes in the class $N\bmod q$. In **that class** there is a shortage of more than $.01M/q$ unweighted two- and three-factor indices at cutoff $z_1$, and an excess of more than $.01M/q$ marks on three- through eleven-factor indices, both against the reciprocal counts. The wide and signed excesses also exceed $.01M/q$. The first set has the stronger thresholds $1.44$ and $.04$ without the eleven-factor restriction. The two sets need not be nested.

## 2. Uniform estimates on arbitrary subfamilies

The key point is that the following estimates hold with any subset of moduli chosen after looking at the counts. Minimizing several already integrated bounds would not imply (1).

For a dyad of primes within a fixed exponent cell, restrict to any subset $\mathcal Q$. In the completion estimates multiply the prime coefficient by $\mathbf1_{q\in\mathcal Q}$. All relevant estimates allow this. In the Cauchy step only the bound on that coefficient is used before the square is majorized by summing over integers. In particular the post-Cauchy Poisson summation in the modulus has the same smooth weight for every subset. Trivial divisor errors also hold for any subset.

In the upper sieve use the same bilinear coefficients across the moduli, as in §3 of semiprime indices. The continuous term is multiplied by the **actual** sum $\sum_{q\in\mathcal Q} t_q/q$, without any assumption on the subset. The absolute remainder estimate for the two sequences in §3 of marked indices also retains this common main term. The same is true of §2 of the signed crossing note, where the combined divisor has unique splitting at its lower sieve cutoff. All remainders are additive $o(1)$ after the indicated normalization and summing the dyads. No relative error for a thin subset is needed. The number of grid cells is fixed.

For the terminal strip $t_q>1-\epsilon$ the prime-index mass is $O(\epsilon)+o(1)$ by the terminal estimate of semiprime indices. The negative sides of the mark discrepancies cost at most their reference masses, also $O(\epsilon)+o(1)$ by roughness and bounded multiplicity. For the signed weight and the deficit use the actual rough upper bound as well. The support has least factor larger than $P^{1/1200000}$ in the signed case, with a fixed bound on absolute multiplicity. The smaller terminal sieve cutoff in §2 of the crossing note applies. All bounds are uniform in the subset by nonnegativity of the majorants. The same deletion argument handles fixed shrinking neighborhoods of transition points in the distribution estimates as in the combined note. Let the omitted widths tend to zero after the limit in $P$.

## 3. The price of each test

Work on the common refinement of the input grids. Use $d_c$ for the fine level in §3 of the combined note, $d_m$ for the rounded absolute level of the marked note, $R$ for the ordinary rough-index count and $C$ for the normalized upper sieve function. All prices here are per unit of $\nu_q$. Let
$$
 c_D=C(d_c/z_1)/d_c-R_2(1/z_1)-R_3(1/z_1).
$$
The upper sieve applied to the primes and the two disjoint composite classes gives, for every subset $\mathcal Q$,
$$
   \sum_{\mathcal Q}\nu_q D_q
      \ge \sum_{\mathcal Q}\nu_q(m_q-c_D)-o(1).                  \tag{2}
$$
This is the comparison underlying (1) of the combined note, before the prime mass is evaluated.

For the two nonnegative marks before truncating multiplicity, write $c_B$ and $c_L$ for the respective upper prices $R(1/y)+J(d_m)$ of (4)–(6) of marked indices. The initial interval of indices omitted in those marks costs $o(1)$ on any subset by the bounded mass per index. The comparison (2) holds with $B_q,c_B$ and with the untruncated $L_q,c_L$ by the same argument using the least-factor identity. After truncation in $L_q$ one must subtract the **single global cost**
$$
        E_*=(K_{m,+}-1/2) H(K_{m,+})
$$
of (7) of marked indices. Here $K_{m,+}$ is its height cell's right endpoint, and $H(K_{m,+})$ there is an ordinary count of discarded pairs. This deduction is valid for every subset because one drops the favorable reference term and bounds the remaining nonnegative actual loss by the full enlarged set, including the subtraction through $\sqrt P$ on that enlargement.

For $H_q$ the comparison (2) holds with price at most $c_B+10^{-6}$. Indeed the crossing mesh refines the marked mesh in both coordinates, so its exponent $.9999d$ is at least the wide marked exponent $.99d_m$. Its ordinary price is therefore at most $R(1/(.99d_m))$. The bound on the sieve gap in §2 of the signed note **before** integrating in $q$ is $2\cdot199980\cdot10000\cdot6/19!<10^{-6}$ per unit of reciprocal log mass. This proves the comparison for the signed weight.

## 4. Selecting the minimum

Partition the primes into sets according to the term attaining $S_q$, breaking ties by the displayed order. Apply (2) and its versions each on its own set. For the first term the price is exactly $1.4$. Adding yields
$$
 \sum_q\nu_q S_q
 \ge\sum_q\nu_q\{m_q-\max(1.4,c_D,c_B+10^{-6})\}-o(1).
$$
For $T_q$ include $c_L$ in the maximum and subtract $E_*$ once. Over all primes the mass of $m_q$ is $K-1/2-W+o(1)$ by §2 of semiprime indices. Only **now** replace $\nu_q$ on each whole cell by its width up to $o(1)$ using Mertens.

The checker imports the integer upper bounds of the combined and marked scripts. The grids for the comparison have widths $1/3000$ and $1/8000$, refining the marked grids. The signed price was already compared with $c_B$, so the signed grid does not have to divide this comparison grid. The two minimum lower enclosures for (1) before vanishing errors are $.0837400684449$ and $.0106957765036$. For the second the least enclosure occurs in the cell with right endpoint $K=5996/3000$. The lower endpoint of each fine cell is used in the positive height term.

For the cardinality statement, both minima are bounded above by $D_q$, at most the ordinary reference $R_2(1/z_1)+R_3(1/z_1)+o(1)<6.31$. Here $1/z_1<19$ and the script bounds both integrals at $19$. If $W=0$ the weighted mass of $S_q>.04$ must have limiting lower bound strictly above $.010$, since $.04/2+6.31\cdot.010<1/12$. Likewise $.01/2+6.31\cdot.0008<.0106$. For a fixed $\beta>0$ the mass through $P^{.5+\beta}$ is $\beta+o(1)$. Any set of at most $P^{.5+\beta}$ primes has mass at most $\beta+o(1)$, by taking the smallest primes first since $\log q/q$ decreases, and bounding their last prime by $P^{.5+\beta+o(1)}$ using the prime number theorem. This proves both cardinality bounds.

These results exclude separation of the tests onto different moduli as a way for a counterexample to avoid simultaneous excess. They are necessary conditions. An upper bound on the resulting intersection at a prescribed height is still missing.
