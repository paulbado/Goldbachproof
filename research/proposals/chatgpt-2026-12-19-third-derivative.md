# A distribution gain on both sides of the square root of the height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Analytic estimate for independent review. Prime-only exclusion is open.
- **Inputs** [Two frequency shifts](chatgpt-2026-12-19-dual-shifts.md), especially §§2–4, and the classical second derivative test.
- **Checks** [Exact vertex certificate](../../scripts/third_derivative_20261219.py)

## 1. Two levels

Use the notation of the linked proof. Take $5/3\le K\le2$, $Q=P^t$, $t<1$. Set
$$
 d=(5-K-2t+s)/6+\delta.
$$
The distribution estimate there holds with this $d$ for either of the following choices, uniformly on compact subsets of the indicated ranges.

| Coefficients | $s$ | Conditions | Gain $\delta$ |
|---|---:|---|---|
| Bilinear, squarefree support | $1-t$ | $t\ge33/40$, $7K/15<t\le20K/37$ | $(15t-7K)/246$ |
| Absolute, arbitrary divisors | $0$ | $(7K+10)/25<t\le(20K-30)/7$ | $(25t-7K-10)/246$ |

Precisely, take $s'=\max(0,s-\eta)$, $b\le P^{s'}$, $r\le P^{d-\eta-s'}$ in the signed estimate on $rb$, with any sufficiently small fixed $\eta>0$. For the first row assume each prime factor of $b$ is at most $P^{\max(.1,d/3)}$. For the second row use $b=1$ and take the absolute value after the sum over $q$ for each divisor. Either parity convention of the input estimate is allowed.

The first row gives a strict gain even for $t=K/2<1$, where the second derivative argument alone has no gain. For example at $K=5/3$, $t=5/6$ the extra level is $5/1476$.

## 2. Using a third derivative after the two shifts

The completion in §2 of the linked proof needs $K-t-2d+s>0$, verified below. With exactly its notation, do the two shifts and periodize as in §3. For the phase $G$ of the final sum, twice integrating the fifth derivative of the square root phase, of fixed sign, gives
$$
 |G'''(k)|\asymp W/T^3,\qquad W=nal/(QT).
$$
This holds on the common interval where the four arguments are comparable to $T$. Any added linear twist leaves this derivative unchanged.

For clarity, a phase on an interval of length $O(T)$ with third derivative of absolute size $\asymp \lambda$ and constant sign has exponential sum bounded by
$$
 O(T\lambda^{1/6}+T^{1/2}\lambda^{-1/6}).
$$
The trivial bound suffices if $\lambda\ge1$ or $\lambda\le T^{-3}$. Otherwise difference with $H_1=\lfloor\lambda^{-1/3}\rfloor$. The second derivative bound on each difference with shift $a$ is $O(T(a\lambda)^{1/2}+(a\lambda)^{-1/2})$. Thus the square of the sum is
$O(T^2/H_1+T^2(H_1\lambda)^{1/2}+T(H_1\lambda)^{-1/2})$, as required. The argument works on subintervals, so partial summation handles the amplitude.

This replaces the bound for $Z_{a,l}$ by
$$
 |Z_{a,l}|\ll (1+H/u)(T^{1/2} W^{1/6}+T W^{-1/6}).
$$
Both terms after substitution increase with $T$, even before the factor $T^{1/2}$ from completion. In (4) of that proof replace the last two terms inside brackets by
$$
 \left(\frac{n A_0 B_0 T_0^2}{Q H^{12}}\right)^{1/24}+
 \left(\frac{Q T_0^7 E D}{n H^{12}}\right)^{1/24}.
$$
Indeed the fourth root from the shifts divides by $H^{1/2}$ and the averages of $a^{-1/6}$ and $l^{-1/6}$ cost $O(A^{-1/6})$ and $O(B^{-1/6})$. Periodization and shift cutoffs cost at most $g^{1/4+1/24}$, absorbed by $g^{1/2}$. The other terms and the gcd average are unchanged, also with the splitting of §6 for arbitrary divisors.

## 3. Sizes and splitting

Write $h=d+t-1$, $r_0=d-s$, $\tau=h+r_0$, $x=3\delta$ and $A_0=P^{2x}$, $B_0=P^{4x}$. At the global exponents the prefactor in the normalized square has exponent $x$. To make the two new terms at most $P^{-x}$ we need
$$
 12h-2\tau+t-K\ge30x,\qquad K-t+12h-7\tau\ge18x.
$$
The first is an equality. The second reduces respectively to $37t\le20K$ and $7t\le20K-30$. Here $K-t-2d+s>1/10$ and $h-4x>0$. For $s=1-t$ we also have
$$
 h-2x\ge\max(2s/3,d/3,.1),\qquad h-4x\ge s/2 .
$$
All these assertions are affine on the two closed polygons. The checker enumerates their vertices by pairwise intersection. For $s=1-t$ a prime factor exceeding $P^{2s/3}$ can be used alone in the first factor $b_1$. Otherwise, if any prime factor has size exponent between $s/3$ and $2s/3$, isolate it. If all are smaller than $s/3$, multiply them up to the first crossing of $s/3$, or take them all if the total is smaller. In the last two cases put the larger of the two resulting products in $b_1$. Thus $b_1\le P^{h-2x}$, $b_2\le P^{h-4x}$.

After multiplication by the prefactor $H^2\sqrt{nT_0/Q}/Q$, each bound increases with the local lengths $R,S$ for $H$ proportional to $RS$, $T_0=HR$ and fixed global split bounds. To see this for the last term, the worst inverse powers from $E D$ are $H^{-2}$, leaving a positive power of $H$. Use the global lengths. Decreasing the level by $\eta$ and replacing $s$ by $s'$ saves at least $5\eta/2$ in the exponent of the prefactor. As $h$ drops by $\eta$ and $\tau$ does not increase, the bracket exponents worsen by at most $14\eta/24$ for the new terms and at most $\eta$ overall. This leaves a power saving after the smooth losses, and $t+s'<1$ gives the diagonal saving. The assertion follows.

## 4. Third derivative in the completed modulus frequency

A complementary estimate uses [the completed frequency](chatgpt-2026-12-19-dual-modulus.md) instead. Keep its §2 notation $j_0=K-2t+h+r_0$, and again put $x=3\delta$. In this section we use
$$
                  \delta=(8K+8-23t-8s)/246 .
$$
The full split $s=1-t$ permits $17K/37\le t\le K/2$, with $t<1$ and $\delta=(8K-15t)/246$. The absolute split $s=0$ permits
$$
       17(K+1)/54\le t\le (39K-43)/25,\qquad
       t<(8K+8)/23,\qquad t<1 .
$$
The same level convention as §1 applies. For the full split, factors of $b$ are allowed up to $P^{\max(.12,d/3)}$.

Here we use the proof of (11) of the completed-frequency note with $a_1=2x$, $a_2=4x$, replacing the second derivative test on the final interval by the third derivative test of §2 above. Indeed the same calculation with the fifth derivative before the shifts gives absolute third derivative comparable to $W/J^3$ afterwards, now with $W=Qal/J$. Thus the last two terms of (11) become
$$
              (QP^{6x}/J^4)^{1/24}+(JE_1E_2/Q)^{1/24}.
$$
As in (12) there, the product with $\sqrt J$ can be estimated at $P^{j_0}$ after replacing $E_i$ by $O(P^{-a_i}P^{j_0}/J)$ for $J\le P^{j_0}$. The required bounds at that endpoint are
$$
               4j_0-t=30x,\qquad t-j_0\ge18x .
$$
For the full split $j_0-r_0-2x\ge\max(.12,d/3,2s/3)$ and $j_0-r_0-4x\ge s/2$, so the splitting argument of §3 works with these two capacities. For the absolute split $j_0-r_0-4x\ge0$ suffices. All these inequalities and the completion condition $K-t-2d+s\ge1/10$ are checked at the polygon vertices. The constraints (4) of the completed-frequency note are replaced here by these direct checks. The gcd average, diagonal estimate and final power saving there use no further condition, since $h>0$, $d<t$ and $2h+(j_0-t)/2=x$. This proves the second pair of levels.
