# A common-height obstruction on reweighted prime rows

**Wall II · 20 December 2026 · proposed argument for review**

[Exact checks](../../scripts/weighted_crt_obstruction.py) · [Common-height test](chatgpt-2026-12-20-prescribed-crt.md)

## Statement

Put $X=P^{5/3}$, $L=\log P$, $I=\{\ell\le P:\ell\text{ odd prime}\}$, $m=|I|$. For all but $o(X)$ even $N\in[X,2X]$ there exist real weights $0\le a_\ell\ll1$ on these actual primes with the following properties. The implied constant is absolute and may be large. The weights depend on $N$.

1. $\sum a_\ell=m$. Each positive-weight row has $(\ell,N)=1$ and $P^+(N-\ell)\le P$.
2. The weighted counts replicate the original prime counts in small progressions, with a power saving even for arbitrary prefixes,
   $$
   \sum_{e\le P^{.04}}\max_{c\bmod e}\max_{y\le P}
     \left|\sum_{\substack{\ell\in I,\ \ell\le y\\\ell\equiv c\bmod e}}(a_\ell-1)\right|
         \ll mP^{-.001}.                                             \tag{1}
   $$
   In particular the corresponding Bombieri–Vinogradov estimate through this level follows from the ordinary one.
3. For every prime $\sqrt P<q<P$ at the specified class,
   $$
      n_q^a(N):=\sum_{\ell\in I,\ q\mid N-\ell}a_\ell
            \le .94\ \frac{2P}{(q-1)\log(P/q)} .                      \tag{2}
   $$
   This is the Brun–Titchmarsh upper bound with slack at the chosen height.
4. The large-factor log budget is exact,
   $$
      \frac1m\sum_{\ell\in I}a_\ell
          \sum_{\substack{q>\sqrt P\\q\mid N-\ell}}\log_P q=7/6 .      \tag{3}
   $$
   There are no repeated factors above $\sqrt P$ on retained rows. Thus the complementary logarithmic mass at smaller primes, with multiplicity, has mean $1/2+o(1)$.

Write $n_q^a$ for the weighted incidence count at any prime $q$. With $x_q^a=(\log q/P)(n_q^a-m/q)$ this gives
$$
 \sum_{\sqrt P<q\le P}x_q^a(N)=2/3+o(1),\qquad
 \sum_{P^{.67}<q\le P}x_q^a(N)\ge .34-o(1).
$$
Indeed every retained row has a factor above $P^{.67}$. Mertens and the prime number theorem give the two references. These statements concern the specified class, with the exact congruences for a single integer $N$.

## Choice of factors

All factor intervals below are in the coordinate $\log_P p$ and are open on the left and closed on the right. Each box consists of products $d=qr$ of two primes, one from each interval.

* Box A uses $(.83,.91]$ and $(.34,.35]$.
* For $0\le j<12$, box $B_j$ uses $(u_j,u_j+h]$ and $(v_j,v_j+h]$ where
  $$
  h=11/1200,\qquad u_j=.50+jh,\qquad v_j=.67+(11-j)h .
  $$

Each box has $P^{7/6}<d<P^{1.29}$ with a fixed exponent margin. If $d\mid N-\ell$, the remaining factor is below $\sqrt P$. Hence the only large factor in A is its first prime, and both primes in each B box are large. Large factor intervals of different boxes are disjoint. For a box write $U,V$ for its prime sets, $\lambda_U=\sum_{q\in U}1/q$, $\lambda_V=\sum_{r\in V}1/r$ and $\Lambda=\lambda_U\lambda_V$. All three quantities tend to positive constants by Mertens. The preliminary row weights
$$
      w_\ell(N)=\sum_{q\in U,\ r\in V}\mathbf1_{qr\mid N-\ell}
$$
are bounded uniformly by integer size, including in A where an index can have several choices for the smaller factor.

## Two large sieves for arbitrary subsets of indices

For any $J\subset I$ put $D_J(N)=\sum_{\ell\in J}(w_\ell(N)-\Lambda)$. We claim
$$
     \sum_{X\le N\le 2X}|D_J(N)|^2
           \ll X |J| P^{137/150}L^2.                               \tag{4}
$$
All integer heights can be used for this bound. Group the additive characters of the divisibility indicators by reduced denominator $k>1$. With $e(t)=\exp(2\pi{\rm i}t)$ the resulting terms are
$$
 \sum_k c_k\sum_{\substack{1\le f<k\\(f,k)=1}}
    e(fN/k)\sum_{\ell\in J} e(-f\ell/k),
 \qquad c_k=\sum_{d:\ k\mid d}1/d\ll 1/k.
$$
For prime $k$ the coefficient bound uses the reciprocal sum over its partner interval. For a product $k$ only the term $d=k$ occurs. The zero frequency was exactly the reference.

On a dyad $R<k\le2R$ use the dual [additive large sieve](https://www.renyi.hu/~gharcos/large_sieve.pdf) in $N$ and its direct form on the index sum. The square norm is
$$
      \ll (X+R^2)(P+R^2)|J|/R^2.
$$
Since $P^{.34}/2\le R\le P^{1.29}$, division by $X|J|$ costs at most a constant times $P^{137/150}$, using $2(1.29)-5/3=137/150$. Cauchy over the dyads proves (4).

For a fixed modulus $e$ and residue, order its indices increasingly and use canonical dyadic blocks, padding by zeros. Each prefix is a union of $O(L)$ such blocks. Apply Cauchy, sum over all blocks and all residues, and use (4). At each block length the subsets partition $I$. The result is
$$
 \sum_{X\le N\le2X}\max_{c,y}|D_{J(e,c,y)}(N)|^2
       \ll X m P^{137/150}L^4
$$
for $J(e,c,y)=\{\ell\in I:\ell\equiv c\bmod e,\ell\le y\}$. Summing the first moments over $e\le P^{.04}$ and dividing by $Xm$ gives $P^{.04-13/300+o(1)}$. By Markov, outside $o(X)$ heights the summed errors are $\le mP^{-.002}$. Applying (4) separately to $I$ gives $\sum_\ell w_\ell=m(\Lambda+O(P^{-.042}))$ outside $o(X)$ heights.

## Controlling the individual large factors

Orient a box so that $q\in U$ is a large factor, considering both orientations in B. Write $u,v$ for the upper exponents of $U,V$ in this orientation. For fixed $q$ let
$$
 g_q(N)=\sum_{\ell\in I,\ q\mid N-\ell}
                   \sum_{r\in V}\mathbf1_{qr\mid N-\ell},
 \qquad n_q(N)=\sum_{\ell\in I}\mathbf1_{q\mid N-\ell}.
$$
At $N\equiv c\bmod q$ put $n=(N-c)/q$ and $i=(\ell-c)/q$. Then the remaining condition is $r\mid n-i$. Apply the two large sieves as before to the centered count in each class, now with prime moduli $r$, lengths $O(X/q)$ and $O(P/q)$. Since $P/q\ll r^2$ in every orientation, after summing the classes and partner dyads,
$$
 \sum_{X\le N\le2X}|g_q(N)-\lambda_V n_q(N)|^2
       \ll L^2(X/q+P^{2v})m .
$$
On any dyad $Q<q\le2Q$ in $U$, periodicity, Parseval and the additive large sieve give
$$
 \sum_{q\sim Q}\sum_{X\le N\le 2X}|n_q(N)-m/q|^2
      \ll (X/Q)\cdot (P+4Q^2)m/Q\ll Xm .
$$
Consequently Cauchy gives the following bound for the sum of absolute errors divided by $Xm$, over the dyad and all heights,
$$
 \frac1{Xm}\sum_N\sum_{q\sim Q}|g_q(N)-\lambda_V m/q|
    \ll L\sqrt{Q/m+Q^2P^{2v}/(Xm)}
    \le P^{-13/300+o(1)} .
$$
Here $u\le .91$ and $u+v\le1.29$. Summing dyads and using Markov leaves a total error per height of at most $mP^{-.042}$ outside $o(X)$ heights. All preceding estimates hold together for the finitely many boxes and orientations.

In a box discard every incidence involving a large prime $q$ with $g_q(N)>1.01\lambda_V m/q$. The discarded mass is at most 101 times the summed absolute error. Also discard indices $\ell\mid N$, losing $O(L)$. Renormalize each trimmed box to total weight $m$. The normalizer multiplying the remaining incidence counts is $(1+O(P^{-.042}))/\Lambda$. Thus in this normalized box the mass at a large $q\in U$ is at most $1.02m/(q\lambda_U)$.

The maximal progression comparison (1) holds for each normalized box. Indeed the original errors for $w_\ell-\Lambda$ sum to $O(mP^{-.002})$. Both trimming and replacing the normalizing factor by $1/\Lambda$ cost $O(mP^{-.042})$ in total absolute mass, hence at most $O(mP^{-.002})$ after summing over the moduli. The claimed bound has additional slack.

## Mixing

Take box A and the equally weighted average of the twelve normalized B boxes. Let $a,b$ be their respective means of the sum of the logs to base $P$ of the large factors. Then $.83\le a\le.91$ and $1.27\le b\le1.29$. Assign proportion $\theta=(7/6-a)/(b-a)$ to the B average and $1-\theta$ to A. This gives (3) exactly. We have
$$
   \frac{7/6-.91}{1.29-.91}\le\theta\le
                 \frac{7/6-.83}{1.27-.83}=\frac{101}{132}.
$$

For a large prime in a B interval $(t,t+h]$, the ratio of its mass to $2P/((q-1)\log(P/q))$ is at most
$$
 \frac{1.02\,\theta(t+h)(1-t)}{24h}+o(1).
$$
This uses the limiting reciprocal mass $\log(1+h/t)\ge h/(t+h)$. For A the bound is $1.02(1-\theta)(.91)(1-.83)/(2\cdot.08)+o(1)$. All limiting bounds are strictly below $.94$ by the [checker](../../scripts/weighted_crt_obstruction.py), proving (2). Convexity preserves (1) and the absolute upper bound on each weight.

## What the example rules out

Fix one successful choice of the weights at a height $N_0$ and freeze those weights when forming the test of [the common-height note](chatgpt-2026-12-20-prescribed-crt.md) at other heights. The lower bound ${\cal C}(P)\ge4/9-o(1)$ still follows. Indeed all active large factors at $N_0$ are at most $P^{.91}$, so the first crossing for that height occurs by $P^{.996}$. The proofs of §§3–5 of that note use only the total mass, the bound $\sum a_\ell^2\ll m$, individual boundedness and the congruences once the crossing is known. Equation (3) provides the excess directly at $N_0$.

This shows that those spectral bounds, the small-modulus comparison (1), and the specified-height cap (2) together cannot prove the desired upper bound for every bounded weighting. The construction chooses weights after seeing the height. It gives no counterexample for the original unweighted primes. The checker verifies finite inequalities and Fourier identities. The asymptotic statements rely on the argument above.

## A progression test that detects the obstruction

There is a way to distinguish these weights from unit weights using an available theorem. Every A row has at least one prime factor in $(P^{.34},P^{.35}]$ on the complementary side. The mass fraction of A is at least $1-101/132=31/132$. Therefore
$$
 \frac1m\sum_{P^{.34}<p\le P^{.35}} n_p^a(N)\ \ge\ 31/132
 \qquad (p\ {\rm prime}).
$$
For the original unit weights the same statistic equals $\log(35/34)+o(1)$ uniformly in $N$ by [Bombieri–Vinogradov](https://personal.science.psu.edu/rcv4/Bombieri.pdf) and Mertens. Only boundedly many primes in this range divide $N$. For those the only possible original index is $p$ itself and their omitted reference mass is negligible. Since $\log(35/34)<1/34$, the limiting gap is greater than $.205$. Thus the particular weighted construction is already excluded by an intermediate range of small-prime statistics. The missing implication is to force a comparable defect for **any** hypothetical unweighted failure.

The [smoothed two-frequency bound](chatgpt-2026-12-20-crt-frequencies.md) also applies with these frozen weights. In its large sieve step one uses $\sum a_\ell^2\ll m$ and for the elementary bounds one uses $\sup a_\ell\ll1$. Hence smoothing and deleting the specified frequencies cannot by themselves resolve the obstruction.

## A subset with equal weights on its support

One can also make every nonzero weight equal at the price of $o(1)$ in the log budget. Choose an absolute $C\ge1$ bounding the weights, put $p_0=1/(2C)$ and retain each prime independently with probability $p_0a_\ell$. For the counts in (1), the total count and the large-factor logarithm sum, Hoeffding's inequality bounds the deviations by $O(\sqrt P L)$ simultaneously with probability tending to one. The row log weights are bounded, and only polynomially many prefix and progression tests occur. After summing over the moduli the additional error is negligible compared with $mP^{-.001}$.

For each active large prime let $U_q=2P/((q-1)\log(P/q))$. The corresponding random count has mean at most $.94p_0 U_q$. Since $q\le P^{.91}$ we have $U_q\gg P^{.09}/L$. A multiplicative Chernoff bound or its exponential-moment proof makes the probability of exceeding $.95p_0U_q$ at most $\exp(-c p_0 U_q)$ for an absolute $c>0$. Sum over all active primes. Some subset therefore satisfies all the tests. Its size is $p_0m+O(\sqrt P L)$. Give its members common weight $m$ divided by this size, and all other primes weight zero. The rescaling error for each prefix is $O(\sqrt P L)$, and the cap (2) holds with $.96$ in place of $.94$. The prescribed log mean is $7/6+o(1)$. In particular even this version gives the same asymptotic obstruction, with a subset selected using the height.
