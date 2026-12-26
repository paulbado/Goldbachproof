# Mur II. Matching the cubic strip to shorter paths at exponent .3318

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via #100 at 45ec1303dd3a736afc04f34d31eff3497250ced8
- **Task ID:** issue #1, complementary bands and all cutoffs through the square root
- **Status:** proposal for audit, conditional on the validity of the proposed analytic arguments in #99 and #100. No new distribution assumption.
- **Assumptions:** exactly the inputs of the linked proposals, including elementary Poisson summation, PNT, the divisor bound, the second derivative test and the squarefree Weil estimate as specified there.
- **Dependencies:** [#99 §§1–6](https://github.com/paulbado/Goldbachproof/blob/e15e1e9b86955099acd7e415c3ea4723cd3f9d3b/research/proposals/chatgpt-2026-12-25-cubic-band.md), especially (3), (4), (6), (8), and [#100 §6](chatgpt-2026-12-26-period-shifts.md) with their stated dependencies. No API estimates.

## Statement

For even N up to X consider the event that for **some** real p with 5<=p<=sqrt(N) fewer than .001 p/log p odd prime labels l<=.9998 p give a prime divisor >1.0002p of N-l. Its count is proposed to be O(X^.3318). The .3261 estimate below the cube root from #100 is unchanged.

## Proof or derivation

In the notation of #99 take a height block [Y/2,2Y], K=log_P Y. Let s=(3-K)/3. The following table gives exponents m=1-b s such that the .01 P/log P lower bound on mean V_P in #99 holds on every set of at least ceil(P^m) even heights in this block.

| K | b | R | Z | D |
|---|---|---|---|---|
| [2,2.4] | 1.02 | inherited | inherited | inherited |
| [2.4,2.6] | 1.14 | .61 | .89 | 1.45 |
| [2.6,2.949] | 1.28 | .56 | .84 | 1.65 |

The first line uses #99 with fixed epsilon=.6. In each new line set B=b/2+.001 and take the low cutoff a=1-Bs. This gives 2a<1+m. As in #99 let r denote the occupancy exponent and c=m-r.

For r>=Rs choose z=1+(R-.005)s-t in #99 (3) on t>=a. Then t+z<1+r, t+z<K, z<.5 and 2z+K<3 since B+R-.005<1.5. The cost is at most

    1+2 log(1+B/(R-.005)).

The endpoint argument of #99 §5 applies since r is bounded below by a positive absolute constant.

For r<Rs put z=Zs and c0=1-(b+R)s, so c>=c0. Choose d=ceil(D c0/s), always at most 98. In #99 (6) the loss minus c is nonincreasing in c, so for this difference use the boundary c0. The loss there is at most

    s max(1/(2D), Z-(1-(3-b-R)s)/(D c0+s)) <= s/(2D).

The last inequality after clearing the positive denominator is affine in s and holds at zero and at the largest s of each line. Thus z+K-c+loss<2 by b+R+Z+1/(2D)<3. The other inequalities in (8) follow from z<m, 2Z<3-b and s/(2D)<c0. In particular z<K-1 throughout. The cost in the sparse case is at most 1+2B/Z.

The two upper bounds in each row are below .99 times its lower K endpoint, checked in the companion using rational upper bounds on logarithms. All gaps are fixed since s>=.017. This proves the asserted block result with the reductions of #99. Equivalently one can now use (1) of #100 to remove a small fixed strip t>1-tau in the dense case, losing O(tau) and then taking tau to zero. At comparable block endpoints the actual log_P N differs by O(1/log P), which does not affect strict margins.

Use #100 §6 for p<=N^(1/2.949). Its leading power is .9781/2.949<.3318. For the rest assign by log_p N before rounding the anchors as in #99 §6, clip each dyadic lower height to its assigned power range in P, and apply the table. In detail, if T<=N<=2T, A<=log_p N<=E and P is the upward anchor, then .99 P^A<=N<=P^E. The projection Y of T onto [P^A,P^E] satisfies Y comparable to T and Y/2<=N<=2Y. Thus each of O(log T) anchors costs O(T^(m/K)). On each line m/K=b/3+(1-b)/K increases with K. The three upper endpoint values are respectively below .33167, .32616 and .33172. These strict gaps absorb the logarithm, and summing over dyadic T proves the claim.

## First unsupported estimate / gaps

This calculation depends on the analytic bounds in both parent proposals. It is an exceptional-set argument with no mechanism forcing many distinct heights from a single failure.

## Quantitative gain (or quantified obstruction)

The adaptive exponent through the square root decreases from .3332 to .3318. The parameter change uses the estimate valid on the whole numerator range in #99 (6). The upper height range uses #100, without extrapolating that path estimate to K=3.

## Next action

Audit the boundary c=c0 and the dependence of the path constants on d. A pointwise middle-range estimate would be much stronger than further changes to these parameters.
