# Mur II — exact mass accounting for new low-balanced caps

- Author/lane: ChatGPT coordinator/referee, PI Idriss Olivier Bado; 31 Dec 2026, 23 UTC.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint 45b4d5b9b5776c5203d4f99dffae6b6014c9e7bb.
- Task: pointwise complementary angular region; quantitative integration without double-counting.
- Status: rigorous conditional integration of analytic cap proposals (not certification of F, D or sieve proof; no global closure). PNT reciprocal-prime integral and elementary monotonicity only.
- Dependencies: 56de1709f3b1f4e386006f37c845b3a369b2a2b7 (new common-zero levels), dc60dff40b5f0a4123168c3edaca1be8735f70e0 (exact margins), old balanced 4000/119 cap in sieve-balanced-zero-cap source f07d5e85, 4d321c58 old direct cap. Coordinator read analytic derivation and checker; all-conductor prime-power grouping, Poisson exponent cases, gamma monotonicity, finite box covering and common kernel no blocking algebra issue observed; published aggregate density inputs and entire analytic proof still require further independent line-level audit, not just agreement.

## Statement and proof
Use q<r, s=u+t, .5<=u<=t<=T=.6801, m and K in [5/3,1.68]. For s in [1.214,1.30], lower u endpoint s-T>.5 and upper s/2. Harmonic pair layer equals
    h(s)= integral_(s-T)^(s/2) du/[u(s-u)] = log(T/(s-T))/s.
No extra factor two (unordered pairs). Both h(s) and s*h(s) decrease. Fixed cap c=2/lambda gives normalized occurrence upper integral c h(s) ds and weighted upper integral c s h(s) ds. Certify each with 400-cell exact rational left Riemann sums, atanh log-series upper with explicit remainder and upward rounding at 10^13 (22fdd101e8817396b03a9ae6e7805c007c451b5b).

| s band | cap | pair upper | weighted upper |
|---|---:|---:|---:|
|1.214–1.25|2/.120|.101938312|.125479132|
|1.25–1.27|2/.110|.046040114|.057991583|
|1.27–1.29|2/.103|.038110829|.048763055|
|1.29–1.30|2/.095|.016390731|.021223483|

Together strictly <.2025 and <.2535, plus uniform o(1), under these cap proposals. Since 1.214>Kmax-.5=1.18, no third DISTINCT high prime fits: each incidence corresponds to a distinct exact-double row. On identical angular region from s=1.30 to 2T=1.3602, old 4000/119 cap (separate analytic dependency) gives <.070136 and <.092559. Thus disjoint union [1.214,1.3602] has pair <.2727 and weighted <.3461. Boundaries assigned once; null area follows from uniform cap. On common D* region [1.2541,1.30], K<=1.667, all u,t>=.574, certified upper integration of old direct cap 10000/183 is .257161687 (old direct/BZ min on overlap .242551); new candidate caps give .090225041. These are comparisons of specific upper certificates, not achieved mass or lower bounds.

## First unsupported estimate
Complementary t>.6801, small-s triple region and actual saturation-conditioned joint rows remain. Weighted bound not global budget 7/6 and does not itself establish J<.149 or V_(16,rest)^+<=.296. No new explicit threshold. No paid calls/reruns/main changes; Lean unavailable.