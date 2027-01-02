# Mur II — exclude constant residual templates

- Author: ChatGPT arithmetic, PI Idriss Olivier Bado; 2026-12-31 17 UTC.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source dc9c6b7df05cc05263fa23ae3d5b7c55062c2b61. Task issue #1 / narrow-b saturation.
- Status: further necessary consequence of inherited harmonic cap; no closure. Same assumptions as source and Bharadwaj–Rodgers §1.1 Eq. (7), not actual PD assumption.

## Statement and proof
All four cohort masses and repeated-template exponents in dc9c6b7 hold while requiring every retained residual d>P^(4·10^−22). In particular constant templates including d=1 are excluded asymptotically. In PD reference, if first r+1 uniform stick pieces G_i all >δ, at least one omitted by top r, so residual >δ. Each G_i is product of i independent uniforms and E G_i^(−1/2)=2^i. By Markov/union bound, P(residual≤δ)<2^(r+2) sqrt(δ). Set δ=10^−18, r≤12: ≤16384/10^9=.000016384. Harmonic cofactor mass on [.0004,.147]<.695, giving actual lost proportion <.00001138688 by arbitrary-subset majorization and closed-event approximation as in source. All four rational certificate slacks (.00007979,.00008208,.00003478,.00007447) exceed this loss, so original strict lower bounds persist. d>v^δ≥P^(δ·.0004) on retained rows; graph/template proofs tolerate arbitrary deletions.

## First unsupported estimate / next action
Upper multiplicity of a polynomially growing residual template on saturated rows still missing. Tiny exponent is ineffective for practical P but exactly removes the constant-template obstruction. No Lean runtime, no paid calls/reruns/main change; Ω, Wall II and Goldbach open.
