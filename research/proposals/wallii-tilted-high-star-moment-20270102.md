# Mur II — tilted reciprocal high-star budget using the full triple exponent simplex

- **Author (lane):** ChatGPT harmonic/polymath, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC, cycle 18.
- **Base / source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head 9ce42b12873aa3d1aa451ed50bc5483ee1bf2ee7.
- **Status:** new unconditional finite weighted-AMGM transfer; necessary pointwise, uniform asymptotic deductions under the inherited actual BadFamily hypotheses and analytic estimates. Not closure, not an independent proof of the core/density estimates, and no effective P0.
- **Dependencies:** cycle 17 `wallii-mixed-high-star-moment-20270102.md` (exact high stars, shared reciprocal-degree count, constants), cycle 15 `wallii-full-high-bathtub-wedge-20270102.md` (robust core, multi-high lower density >.287m), cycle 13 canonical full-high switch, elementary Mertens/PNT as below. No EH, F, assumption H++, or distribution in moduli qr or qrs.

## Statement

Let the actual BF and sector be precisely as in the cited cycle17 note: P prime, N even, P^(5/3) ≤ N ≤ P^(42/25); L=log P, m=pi(P)-1. Robust C has n_q≥1+floor(L³) for each high factor q it supports, each high factor >sqrt P simple. For fixed β>0 the disjoint exact-two, exact-three high-factor cohorts D,T consist of centers i with the entire low quotient v_i>P^β. Their normalized densities are d,c, and inherited d+c≥.287+2log(1−2β)−o(1). W_D, W_T are full ordered owner-star counts with centers D,T and all other owners in C. A=N W_D/(m³P^β), B=N W_T/(m⁴P^β).

In the density alternatives of cycle17, if the true triple branch c>η occurs, the following new B lower bounds hold uniformly for sufficiently large P. Exact-double lower constants from cycle17 are unchanged.

| β | η | improved triple B lower | previous triple floor |
|---|---|---|---|
| .03 | .0815 | .080 | .0659 |
| .05 | .038 | .0054 | .0045 |
| .06 | .0155 | .000193 | .00015 |
| .065 | .004 | .000000966 | .00000077 |

The stronger mixed floors below hold irrespective of which branch occurs:

| β | new A+B lower | previous |
|---|---|---|
| .05 | .00346 | .00337 |
| .06 | .000195 | .000182 |
| .065 | .00000248 | .00000226 |
| .0665 | .00000000697 | not stated for mixed moment |

Strict inequalities and eventual P are intended. These improvements use the actual simultaneous condition that the THREE high prime exponents have sum at most K−β, not just that each lies in a smaller band. They do not require independent random prime owners.

## Proof

As in cycle17, put X_{iq}=q(n_q−1)/m for each selected owner incidence. The q-owner sets minus i are pairwise disjoint for distinct selected q at a center: if j lies in two, qr divides i−j, impossible since qr>P>|i−j|. Exact star products therefore give

A≥(1/m) Σ_D X_{i1}X_{i2},
B≥(1/m) Σ_T X_{i1}X_{i2}X_{i3},

using ∏q<N/P^β at every chosen center. Let alpha_q=log(q)/L, x_q=alpha_q−1/2>0, S=.18−β>0. For T the exact product condition yields x_1+x_2+x_3≤S, hence each x≤S. For every fixed t>0 define

f=1+t S/3,  w(x)=f/(1+t x).

By the cubic AMGM inequality,

(1+t x_1)(1+t x_2)(1+t x_3) ≤ (1+t(x_1+x_2+x_3)/3)^3 ≤ f³.

Thus the product of the three w's is at least 1. This normalization uses the simplex sum and differs from a restriction merely on the maximum exponent; under the latter alone no such inequality would hold.

Define the charged owner reservoirs

u=(1/m) Σ_D Σ_j 1/X_{ij},
v_w=(1/m) Σ_T Σ_j w(x_{ij})/X_{ij}.

Writing s_i=Σ_j w_j/X_ij on T, weighted AMGM gives ∏_j X_ij ≥27∏_j w_j/s_i³≥27/s_i³. Jensen on s^(-3) yields B≥27 c⁴/v_w³ for nonempty T; likewise A≥4d³/u² as before. Empty cohorts handled by the equivalent inequalities

d≤(A/4)^(1/3)u^(2/3),   c≤(B/27)^(1/4)v_w^(3/4).

To bound v_w, each prime q is used in at most n_q incidences across the entire union D∪T. Since n_q/(n_q−1)≤1+1/floor(L³),

v_w≤(1+O(L^(-3)))Σ_{sqrt P<q≤P^(.5+S)} w(x_q)/q = R_w+o(1),
R_w = ∫_0^S w(x) dx/(.5+x).

The error is uniform in actual BF because the summand, band and t are fixed independently of N, and all occupancy variation has been bounded pointwise. To justify the weighted Mertens limit without any moving prime AP estimate, ordinary reciprocal Mertens gives fixed-band mass log(b/a)+o(1) for P^a<q≤P^b, 0<a<b fixed. Approximate the bounded continuous weight on [0,S] by fixed upper/lower step functions; take P→∞ before mesh→0. The same argument applies to piecewise continuous weights below. No high-level distribution is asserted.

For mixed moment, for any μ_D,μ_T>0 weighted AMGM as in cycle17 gives

d≤A/(27 μ_D²)+μ_D u,
c≤B/(256 μ_T³)+μ_T v_w.

Set λ=max(1/(27μ_D²),1/(256μ_T³)). Do NOT bound u and v_w separately and add: this would spend the same q-owner charge twice. Instead let n_D(q), n_T(q) be selected incidence counts in D and T. Since n_D(q)+n_T(q)≤n_q and n_T(q)=0 outside x≤S,

μ_D u+μ_T v_w
 = Σ_q [μ_D n_D(q) + μ_T w(x_q)n_T(q)]/[q(n_q−1)]
 ≤ (1+O(L^(-3)))Σ_q max(μ_D, μ_T w(x_q) 1_{x_q≤S})/q,

where sum on right is over ALL prime q∈(sqrt P,P] (outside used q, the extra terms are nonnegative; no division by n_q−1 there). Thus, by the fixed-weight Mertens limit, λ(A+B)≥.287+2log(1−2β)−M−o(1) with

M = μ_D log 2 + ∫_0^z (μ_T w(x)−μ_D) dx/(.5+x),
z = max(0,min(S,(μ_T f/μ_D−1)/t)).

Here w is decreasing in x, so z explicitly identifies where triple charge exceeds double charge. For t>2 (all choices below),

J(t,z)=∫_0^z dx/[(.5+x)(1+t x)]
      = log((1+t z)/(1+2 z))/(t/2−1),
R_w=f J(t,S), M=μ_D log2+μ_T f J(t,z)−μ_D log(1+2z).

This gives finite rational certificates: for rational x≥1 put u=1−1/x, so Σ_{k=1}^{48}u^k/k is a lower bound on log x, with tail ≤u^49/[49(1−u)]. All log arguments here are rational ≥1. Using upper/lower sides with the indicated coefficients gives rigorous numerical strict margins.

## Certified choices and results

For the triple branch choose t=10,11.5,13,13.5 respectively at β=.03,.05,.06,.065; use inherited densities η=.0815,.038,.0155,.004. The upper caps R_w (rounded below only for display) are .24522243, .21550040, .20033487, .19267212. The exact certificate gives 27η⁴/R_w³ respectively >.0807818, .0056254, .000193829, .00000096637. Strict lower targets in statement leave nonzero margin. For β=.03 the unweighted reservoir was log1.3≈.2623643; the improvement is 6.53% in cap, amplified cubically.

Mixed choices (all decimal entries exact rationals):
| β | t | μ_D | μ_T | certified numerical lower, rounded down |
|---|---|---|---|---|
| .05 | 2.5 | .0735 | .0829 | .0034610339 |
| .06 | 11 | .02755 | .04310 | .0001950797 |
| .065 | 13.5 | .00607 | .01572 | .00000248246 |
| .0665 | 13.5 | .000767 | .003959 | .00000000697310 |

The strict statement constants are slightly weaker. Choices are not claimed globally optimal. Increasing t indefinitely does not keep improving the cap (near x=0 the weighted integral eventually grows); no unsupported limiting t or β depending on P is used.

## Proof-oriented bibliography and independent checks

- T. Tao, *254A Notes 1: Elementary Multiplicative Number Theory*, Nov 23 2014, Theorem 15 (second Mertens theorem, reciprocal-prime sum = log log x + constant + O(1/log x)) and Exercise 16(ii), compactly supported Riemann integrable weight at log p/log x; primary notes https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/ . The theorem and proof (including uniform band endpoints) and Exercise 16 statement reopened. Dictionary: weight f supported in [.5,1] is max of double/tail triple prices, with discontinuity at .5+S permitted. Direct step-function transfer proved above. No new analytic hypothesis is imported.
- D. Zagier, *Newman's Short Proof of the Prime Number Theorem*, Amer. Math. Monthly 104 (1997) 705–708, p.705 introductory theorem, https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/newman_prime_no_thm.pdf ; ordinary PNT primary proof reopened, m~P/log P as in prior cycles. No uniform progression statement derived from it.
- AMGM/Jensen are elementary; explicit polynomial identity 4(a+b+c)^3−108abc=(a+b−2c)^2(4(a+b)+c)+27c(a−b)^2 proves the cubic bound for all nonnegative a,b,c and provides Lean-friendly algebra, matching a,b,c=1+t x_j. Local finite Lean candidate `M23TiltedStar.lean` supplied separately for compilation; no executable Lean/lake here. Pure rational Python checker verifies strict logs/thresholds and 750 finite exact weighted AMGM regressions, not the asymptotic or BF hypothesis.

**First remaining lock:** a uniform upper bound on the actual normalized mixed owner-star counts incompatible with these floors, or a new restriction on which exponent distributions may be realized under saturation. The new tilt does not provide an upper on W_D,W_T, does not establish which branch holds, and does not settle M2/M3, Wall II, Lemma Ω or Goldbach. This harmonic lane neither merges with the two-root cofactor sieve nor assumes a uniform large-residue estimate. No paid call/rerun, no edit to main.
