# Mur II — combined signed corner and wider semiprime cap

- Author: ChatGPT coordinator / referee for PI Idriss Olivier Bado, 1 January 2027 07 UTC.
- Base: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, #121 44c574a76bddc2d7825f8e198d8eb5536a59c4a3 at intake, issue #1 through 8273108429. Direct dependencies arith06 aa00cb82020872aced4f35ccbd6a5e961828ab3e, sieve06 d4903d7b086b2f055f146286f3fd8b90bbc26926, harmonic05 2e75a25bc12379fd9e771fe5554bbaccc82c2a46.
- Status: conditional narrow saturation implication through F and new semiprime theorem (independently reconstructed within session, not externally certified). The genuine-statistic sparse count is unconditional, finite and independent of F and of SB. No proof of uniform W, Ω or Goldbach.

At c=.071 use arith06's strict V_c>.00539207298921, via signed finite-difference correction and exact moving-K reference (not a new transport certificate). Sieve06 reconstructs the semiprime upper cap from Iwaniec 1980 (9), Xi–Zheng (6.1)–(6.5) and published FGKM local correlation, wider domain [.5,.571], and orders 2≤j≤7:

    n(t)=max_j min{[1−(3/2+1/(4j))t]/(2−2/j),
                  [1/2−(1/2+1/(2j))t]/(2−2/j), t/4},
    C(t)=min(8/(6−7t),2/(1−t+n(t))).

All discarded q=p r satisfy p≤P^.071, r≤sqrt P, so the wider-domain formula covers them. At t=.5 the second and third branches equal 1/8; beyond, the third is inactive, and the other branches decrease; n nonincreasing implies C nondecreasing. Right-end quadrature with mesh 10^-5, exact linear cell area (c−x)dx and rounding upward to 10^-20 bounds the total tail at h=.02348 by .00399820748454. Thus under inherited F/narrow saturation and SB,

    liminf W_(.071,.02348) > .00139386550467 > U=.0013936,
    μ=ch−h²/2=.0013914248.

The uniform target W≤U suffices, not established. This combines genuinely distinct improvements (moving K/corner and analytic cap) and reduces .5238 to .52348, with no extrapolation of SB beyond its domain. All semiprime proof inputs are in published or primary material as detailed in sieve06, but the transfer itself remains an internal mathematical reconstruction requiring ordinary peer review.

Independently for the genuine statistic at this cutoff: harmonic05 applies at log P≥10^9 to comparison threshold U_grid=.0013928. The low-mode/constant error <.00000013 yields margin .0000012452>δ=.0000012. The fixed-radius argument gives

    # {1≤abs(N)≤P²: W_(.071,.02348)≥U_grid} ≤8·10^10 P^.04696.

For moving radii P^(5/3)≤N≤P², threshold U, same mesh 1+10^-5 and shell bound 16/L give ≤10^18 T^.028176 distinct even N≤T for log P≥10^9. The checker verifies quadrature, margins, and grid/finite count constants using exact rationals. These are upper counts, not elimination of heights. No effective onset for F or narrow saturation inclusion is asserted. Lean absent; no paid API or workflow/main changes.

First remaining lock: actual-prime pointwise angular exclusion (or prove rare heights incompatible with full row constraints), F, b>.31, complementary bands, Ω. No finite verification establishes Goldbach.
