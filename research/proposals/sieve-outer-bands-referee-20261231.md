# Referee addendum: complementary outer bands and local height truncation
- PI Idriss Olivier Bado / independent referee and coordinator, 2026-12-31 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, outer proof ed30437f04f787c2fb276b45e9c80725a7006d88, verifier 293ebcee57567ced1b09f1cc3115890a334137e6; earlier full audit 5f0482eb9b88ef025d2939569248cef8f4d52918.
- Status: targeted independent reconstruction/check of new analytic steps, no fatal gap detected, no Lean or external validation.

## Statement and audit
The direct cofactor second derivative estimate in outer-band proof §3B is valid in its employed domains: high-t low-s z−a>=5/3−1.231−.001>.434; balanced lower extension z−a>=5/3−1.29095−.0595>.316. Each residue class mod f has length comparable to Z/f, phase second derivative comparable to f²T/Z². Smooth partial summation and the second derivative bound give f sqrt(T)/Z and 1/sqrt(T). Both must be charged separately. The four mixed-corner margins and the two balanced EC2 endpoint bounds check. The affine envelopes for E2, EC1 dominate throughout every rational cell; maximize min of two affine functions on a closed interval at endpoints or intersection. The verifier was independently rerun: high-t margin 1/50000, balanced 47/500000, low-balanced affine cover 449153/520000000.

## Minor clarifications
After retention |gamma|<=4T write N2(sigma,2F,4T), not 2T as in one sentence of §3B. Fixed factor four is absorbed in the density estimates and does not change any power margin. Remove distant zeros BEFORE using the weighted quadratic common kernel, using the true Mellin rapid decay, unit zero count, and T>=P^.001; the quadratic bound alone is not the arbitrary power-saving tail argument. This is the ordering already described in §3B.

## First lock
Full-dyad local upper bounds only, no arbitrary-subset or marked extension. No global V_(16,rest)^+<=.296 or closure. Combine with genuinely arithmetic complementary-band constraints; PD obstruction 322c6ec5 remains. Lean/lake absent; no added paid calls or main/workflow changes.