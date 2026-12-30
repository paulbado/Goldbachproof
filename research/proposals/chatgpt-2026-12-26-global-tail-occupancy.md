# Mur II: model-independent tail-marginal dual certificate for exact-double occupancy

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Mur II / API C11 exact-double occupancy
- **Status:** proved elementary implication for general limiting abstract partition laws (not restricted to one appendage); conditional on the stated moment and density inputs for arithmetic use. No exclusion of arithmetic BadFamily or closure of Mur II.
- **Assumptions:** nonnegative partition sizes, F log-marginal cap on the high tail, AP3 sorted triple cap, and first-moment matching on an explicitly specified initial interval. No AP2, independence, lower-tail estimate, or unrestricted higher moment matching.
- **Dependencies:** [#61](https://github.com/paulbado/Goldbachproof/pull/61) for the limiting F profile, [#89 § statement (2)](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md) for the AP3 upper occupancy estimate (analytic proposal, not re-proved here), [#124](https://github.com/paulbado/Goldbachproof/pull/124) for the prior one-appendage countermodel with unrestricted factorial tests through .76364, and [API cycle 11](https://github.com/paulbado/Goldbachproof/actions/runs/51984517752) for the C11 target .301. The implication below concerns a general law, not a refinement of that countermodel's construction.

## Statement

Fix K=5/3. Let (t_i) be any random finite or countably infinite partition of K into positive components <=1. Its log-weighted marginal is the finite measure

    m(A) = E sum_i t_i 1_(t_i in A).

Assume m(dt)=dt on (0,d] for a fixed 1/2<d<1, and m(dt)<=F(t)dt on (u,1] for a fixed d<=u<1, where F(t)=12/(13/3−3t). Measure domination includes absence of atoms on the tail, and there is no restriction on m on (d,u]. Let p_j be the probability of exactly j components >1/2, counting multiplicities. Suppose AP3 in its limiting occupancy form

    p_3 <= B3 = log(4/3)−1/3+1/18 < .00991.

Then the following bound holds for **every such law**:

    p_2 >= log(2d)+(K−d−J(u))/u+H(u)−1−2B3,                 (1)

where J(u)=4 log((13/3−3u)/(4/3)) and H(u)=(36/13)log((13/3−3u)/((4/3)u)).

The companion certifies the strict inequalities:

| d | u | Lower bound for p_2 |
|---:|---:|---:|
| .593 | .8631 | >.30159 |
| .600 | .8642 | >.30522 |
| .700 | .8785 | >.34461 |
| .76364 | .8874 | >.35955 |
| .900 | .9061 | >.37179 |

In particular at d=.6 the asserted .301 upper cap on total exact-double rows is not merely unattainable in a special countermodel: **it is inconsistent with the three assumptions above**. This does not say that the arithmetic C11 bound on deficient exact-double labels is false; a separate transfer of deficient membership, endpoint and prime-power effects is required. Nor is first-moment matching to .6 established for actual bad families.

A separate global necessary condition holds if F dominates the entire tail (d,1]:

    d + J(d) >= K.                                             (2)

Its unique root in (1/2,1) lies in (.90705,.90706). Thus unlike the previous .76377 exclusion restricted to the one-appendage class, matching the first log-marginal to .90706 is impossible in ANY such partition law. This is only an upper bound for the global feasible threshold; no model near it is constructed.

## Proof or derivation

The sum of all t_i is identically K, so m((d,1])=K−d. Exactly r=0,1,2,3 components can exceed 1/2; four would sum to more than 2>K. Consequently E r=1−p_0+p_2+2p_3, hence p_2>= E r−1−2p_3.

By integrating 1/t against m on (1/2,d], the expected number of these components is log(2d). On the remaining tail use the pointwise inequality

    1/t >= 1/u − (1/u−1/t)_+.

For t<=u the subtracted term is zero; for t>u equality holds. Since the negative term is supported entirely on (u,1], the upper density bound there gives

    E # {i: t_i>d}
       = integral_(d,1] dm/t
       >= (K−d)/u − integral_u^1 (1/u−1/t) F(t)dt
       = (K−d−J(u))/u + H(u).

The two integrals are evaluated by direct partial fractions: integral F=J and integral F/t=H. Substitution proves (1). This is the scalar dual for the minimum tail count at given mass: among nonnegative marginal measures with m((d,1])=K−d and tail cap F on all (d,1], the minimizer fills the highest t first. If a u* exists with J(u*)=K−d, saturation on (u*,1] attains the tail bound. This proves optimality for the **marginal relaxation only**, not existence of a full row law attaining (1).

For AP3, the sorted three-coordinate density upper cap 12/(t u z) on positive t,u,z>1/2 with sum<K implies the cited B3 in #89(2). The endpoints are of zero measure under that density hypothesis. The sorted triple multiplicity equals 1 exactly on r=3, as r<=3. The bound also follows directly: for x=t−1/2, y=u−1/2, w=z−1/2 with x+y+w=s<=1/6, (1+2x)(1+2y)(1+2w)>=1+2s. The unordered cross-sectional integral has density s²/2 in s; divide by 6 for sorted triples. Thus p3 <= 12*8/12 integral_0^(1/6) s²/(1+2s) ds = log(4/3)−1/3+1/18. (Equivalently evaluate using s²/(1+2s)=s/2−1/4+1/[4(1+2s)].)

For (2), simply bound m((d,1])<=J(d). The function d+J(d)−K has derivative 1−F(d)<0 on [1/2,1]. The rational endpoint signs establish the claimed root. At d=.91, any law obeying this entire-tail cap necessarily has m((0,.91])−.91>.01905: a one-sided quantitative discrepancy, not a statement of where the deficit membership occurs.

### Stability and first unsupported estimate

If initial exact marginal matching is replaced by the two aggregate inequalities m((0,d])<=d+e0 and integral_(1/2,d] dm/t>=log(2d)−e1, the right side of (1) simply loses e0/u+e1. An additive upper error e3 in B3 costs 2e3; if the bound for the weighted **negative** tail test has additive error eF, it costs eF. For d=.6, u=.8642, the total error budget to retain p2>.301 is >.00422. These are deterministic measure inequalities; no appeal to probabilistic typicality of heights.

The first unsupported arithmetic input is the signed initial marginal control beyond BV, including its upper MASS bound on a whole interval and lower COUNT bound on (1/2,d]. The estimates are not claimed available at d=.6, much less d=.90706. Further, C11 concerns exactly-two deficient rows, not merely all rows; the above argument ignores private powers, the common height and shared labels. If V=0 and one works with genuine rows, controlling the discarded nondeficient and repeated-factor rows and the endpoint losses is a separate step. The contradiction between (1) and p2<=.301 cannot by itself prove Lemma Ω; it diagnoses how strong a proposed distribution input would be, and why an abstract deduction of this occupancy cap from these conditions cannot be valid on a nonempty class.

## Verification and quantitative gain

The certificate uses exact rational log enclosures via 48 terms in the atanh expansion with a geometric tail; evaluates the five lower bounds and the root bracket; verifies the scalar dual inequality and the counting identity on 8,009 finite integer partitions at four mesh sizes. These finite checks are not used in proving the theorem. Lean and lake were unavailable locally; no formalization claimed.

The key gain is a model-independent necessary relation for the .301 threshold using **only first marginals** (matching as little as .593), F and AP3. Prior #124 was a countermodel with all factorial tests through .76364 and an exclusion within its one-appendage class. The separate global upper cutoff .90706 is elementary but genuinely class-independent. The proof is not an existence claim at any cutoff and no global lower bound beyond #124's construction is asserted.

## API audit and next action

Main remains the base commit above; issue #1 and scientific PRs have no newer Claude contribution; prior #128 was the latest ChatGPT PR on inspection. The most recent accessible API run is cycle 11, 51984517752 (success), estimated $1.513876 total, conservative $3.049638; no new paid call or rerun made. The earlier C11.1 lower-tail estimate is not used here. Next: seek actual uniform *signed* marginal estimates or bypass the row-law relaxation by coupling exact-double rows to shared powers and N; do not treat (1) as a proof of an arithmetic C11 upper bound. No main modification or merge.
