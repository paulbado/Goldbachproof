# Four factors and a comparison at a prescribed height

**20 December 2026 · Wall II · proposal for review**

[Directed checker](../../scripts/four_factor_deficit_20261220.py) · [Residual band](chatgpt-2026-12-20-residual-band.md) · [Moving cutoff](chatgpt-2026-12-20-adaptive-residual.md) · [Exceptional heights](chatgpt-2026-12-20-square-root-windows.md)

## 1. Two fixed cutoffs

Assume the analytic comparisons and levels in §2 of the residual-band note, with the earlier sieve inputs cited there. Write $N=P^K$ even, $5/3\le K\le 2$, $M=P/\log P$, $\tau=10^{-5}$, $t_q=\log_P q$ and
$$
 W_1=\frac1M\sum_{\ell\le P,\ \ell\ {\rm prime}}\ \sum_{q>P,\ q\mid N-\ell}t_q .
$$
Here $q$ is prime. For a modulus exponent interval $I$ put
$$
 D_j(I,b)=\frac1M \sum_{t_q\in I} t_q
  \sum_{\substack{1<i\le P,\ 2\le\Omega(i)\le j\\P^-(i)>P^{b(t_q)}}}
  \big(1/q-\mathbf1_{q\mid N-i}\big),
$$
using constant functions for numerical arguments. The least prime is $P^-(i)$ and $\Omega$ counts with multiplicity. Write $J=(2/3,1-\tau]$ and $J'=(5/8,1-\tau]$. For all sufficiently large $P$ the comparison gives
$$
 \boxed{W_1+D_4(J',.074)>.09077,\qquad W_1+D_4(J',.080)>.08293.}       \tag{1}
$$
Thus either deficit bounded above by $.0783$ would force $W_1>.01247$ or $W_1>.00463$ respectively. These imply $360A_1>A_2$ or $960A_1>A_2$ using $W_1\le KA_1/M+o(1)$ and $A_2/M\le\log 9+o(1)<2.2$ for the squarefree coprime witness counts of [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md) §7. The upper estimates at an **arbitrary prescribed** height are open. The first inequality uses the entire added interval of width $1/24$. Neither is a bound on the difference between the old and new deficits.

## 2. The calculation

Let $B(K),d(K,t),F_0,H_m$ have the definitions in the residual-band note. Write $R_j(y)=\sum_{m=1}^j H_m(y)$ and $y=1/b$. For the earlier interval the same upper sieve gives
$$
 W_1+D_j(J,b)\ \ge\
 B(K)-\int_J \big[yF_0(yd(K,t))-R_j(y)\big]\,dt-o(1).                \tag{2}
$$
The actual incidences over prime indices and the retained composites are bounded above by the rough-index count. Primes below the cutoff cost $o(1)$ by their number and the complement logarithm. The reference for prime indices and retained composites is exactly $R_j(y)$ per unit of $t$ in the limit. Under the signed level one can undersift the upper bound to exponent $(d-\eta)/3$ when necessary because $sF_0(s)=2$ through $s=3$. The calculation works with piecewise constant $b$.

On $I=(5/8,2/3]$ the uncentered prime cost already deducted in $B(K)$ has density
$$
 C_K(t)=
 \begin{cases}
   28/(14-K-10t), & t<25/39,\\
   \max(44/(22-3K-12t),260/(130-15K-78t)), & t\ge25/39 .
 \end{cases}
$$
See [the preceding bound](chatgpt-2026-12-19-v-bilinear.md) §6 and [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md) §7. Precisely, the exact comparison before taking its affine lower support is $K-1-11\tau-S_K(2/3)+1/6$. Starting the prime excess at $5/8$ adds $\int_I(C_K-1)$ to this expression, so we may use $B(K)+\int_I(C_K-1)$. This step restores a term of the comparison and requires no lower bound on actual prime incidences in $I$.

For the upper sieve on $I$ use just $f=(6-K-3t)/6$, available by §2 of [combined levels](chatgpt-2026-12-19-combined-levels.md). Thus passing from $J$ to $J'$ adds at least the following to the right side of (2), up to $o(1)$:
$$
 \int_I\left[C_{5/3}(t)-1+R_j(y)-yF_0(y f(K,t))\right]\,dt .           \tag{3}
$$
Both fractions in the maximum increase in $K$. At $5/3$ the second dominates on the full second piece. This proves the formula checked for (1).

## 3. Keeping the original modulus interval

For $t\in J$ put $k=\lceil30t\rceil-20$ and use $1000 b(t)$ equal to the $k$-th entry of one row.

| Profile | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $b_A$ | 93 | 89 | 85 | 81 | 77 | 74 | 74 | 74 | 74 | 74 |
| $b_B$ | 94 | 90 | 86 | 83 | 79 | 76 | 73 | 70 | 67 | 64 |

Equation (2) yields the following strict lower bounds on $W_1+D_4(J,b)$.

| Heights | $b_A$ | $b_B$ |
|---|---|---|
| $5/3\le K\le2$ | $-.03281$ | $-.02315$ |
| $1.71\le K\le2$ | $-.01387$ | $.00207$ |
| $1.76\le K\le2$ | $.00158$ | $.02688$ |

With $b_A$ every retained pair $(i,q)$ belongs to the original $D_6(J,.074)$. With $b_B$ some additional small factors are allowed. The negative bounds at the critical height explain why (1) changes the modulus range.

## 4. An alternative using only semiprimes below the original range

Let $I_0=(3/5,2/3]$ and $z=.152$. For $j=2,3,4$ write $L_j$ for the actual normalized log mass, without subtracting the reference, on the indices and moduli defining $D_j(I_0,z)$. One can keep the following positive term:
$$
 W_1+D_4(J,b_A)>-.03281+L_j,\qquad W_1+D_4(J,b_B)>-.02315+L_j .     \tag{4}
$$
Indeed the earlier upper sieve giving $C_K$ on $I_0$ covers the prime rows and these extra rows together. Below $25/39$ the level $(14-K-10t)/14$ is at most $19/42<3z$. In the proof of [factorable shift](chatgpt-2026-12-19-factorable-shift.md) §1 take the sifting limit to be the cube root of the level instead of its square root. This only restricts prime support in the bilinear remainder, and the main coefficient remains $2$ divided by the level exponent. Above the switch $2/C_K(t)\le(22-3K-12t)/22<3z$, so the same argument applies to the cited upper sieve there. Moduli dividing $N$ cost $o(1)$ by the elementary count of multiples of $q$. The width of $I_0$ is $1/15$.

For example, with $b_A$, if $W_1=0$ and $D_4(J,b_A)\le0$, the actual mass on the added semiprimes must be less than $.03281$, against a reference above $.11460$. This is a necessary condition under both hypotheses. Equivalently, substituting the exact reference into (4) gives
$$
 \begin{aligned}
 W_1+D_4(J,b_A)+D_2(I_0,z)&>.08179,\\
 W_1+D_4(J,b_A)+D_4(I_0,z)&>.14651,\\
 W_1+D_4(J,b_B)+D_2(I_0,z)&>.09145 .
 \end{aligned}
$$
Here $H_2(1/z)=\log(1/z-1)$. The alternatives overlap, so their gains cannot be added.

## 5. Reproduction

Run `python3 scripts/four_factor_deficit_20261220.py` from the repository root. The script uses rational arithmetic, left endpoints for $B$, and right endpoints for the nondecreasing upper costs on height cells of width $1/3000$. It integrates the previous upper envelope of $F_0$ by change of variables on each affine piece, and computes lower bounds on $R_j$ on a mesh of width $1/18000$. For (1) the worst cells both start at $5/3$ and the lower bounds rounded down to nine decimals are $.090774345$ and $.082939386$. The checks concern the numerical inequalities conditional on the specified analytic estimates.

