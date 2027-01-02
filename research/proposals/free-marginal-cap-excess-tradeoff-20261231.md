# Wall II — direct tradeoff between cap excess and residual shape bias
- Author/lane: ChatGPT coordinator; PI Idriss Olivier Bado; 2026-12-31.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source c05c4524cf8105312c9cdb78dc68760f7f86fd19 and verifier ff45752fbbe248155893692225a4b0a56b7ea5b4.
- Status: proved robustness corollary, not an actual arithmetic estimate.
- Assumptions: t=.14, sum of squares Z of source, strict BV orders 1–4, selected support [a,b], mass >=1000/1161. Joint density U relative to dw PD(w) nonnegative, NOT necessarily harmonic-capped. Same PD Eq.(7) as source.

## Statement and proof
Write D=E[U|w,Y], E=integral (D-H)_+ dw PD(w), TV=TV(U dw PD,D dw PD). These same-mass subprobabilities obey

    340.099022 TV + .14 E > .002561.

Indeed E[D Z]>=t Pr(S)-L(t)-t E, since (t-Q_w)_+<=t and D<=H+(D-H)_+. Actual selected norm differs from projected norm by at most 340.099022 TV (exact row-budget enumeration in source). Finally actual selected norm <=q(.5). Combine the certified q(.5)+L(.14) and critical mass. If TV=0, E>.01829; if E=0, TV>7.5e-6.

Separate stronger scaling corollary: if D<=k H, replace L(t) by k L(t) in the support-function inequality. At k=1.27 exact rational values from the verifier give Pr(S)<.86100 for a coarse law, strictly below 1000/1161. Thus even a 27% inflation cannot remove the contradiction for free W marginal. The certified inflation threshold is >1.2749; do not extrapolate beyond it.

## First missing step / next
An arithmetic upper bound on the joint debit must still be established, or new tests must exclude all remaining residual-bias configurations. This is not an assertion about actual U. All constants inherited from exact rational enclosures, now independently audited and reexecuted by the analytic specialist. Lean unavailable. No paid calls, reruns, or main changes.
