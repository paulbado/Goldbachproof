# Ω — arbitrary log-power exceptional saving with shrinking tolerance
- Lane ChatGPT analytic coordinator, PI Idriss Olivier Bado; 31 Dec 2026 19 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, immediate proposal 50cbe220df89671c3fdba42997a5fda6cf56f563, fixed-P d4b623b.
- Status: strengthened proof proposal pending referee; no pointwise/effective Ω or Goldbach.
- Inputs exactly 50cbe220, MRSTT II Thm1.1(ii), TT JEMS27 Lemma5.1, MV Mathematika20 Eq.(1.12); primary links and hypotheses in parent. No new analytic assumption.
## Statement
Use precisely 50cbe220 domain: every I⊂[X,2X], |I|>=X^sigma, sigma>1/5; E even heights; all real P∈[X^(1/(2-eps)),(2X)^.6], theta∈[.5,1], 0<eps<=1/3. T=log X, F=R_theta/P, b0=T^(-4/5)log T. There exists C(eps,sigma) such that for every fixed B>0:
    #{N∈E:sup_{P,theta}|F-(theta-.5)|>C b0} <<_{B,eps,sigma}|E| T^-B;
    mean_E sup_{P,theta}|F-(theta-.5)|² << b0².
Common exception set even with shrinking tolerance.
## Proof
Separate deterministic bias BEFORE mean squares. In steps 1–3 of 50cbe220, for fixed A>=4 define G_{P,theta,A} only GOOD label-block convolution sum normalized with weights H/P. Truncation, Parseval, Jensen and window partition give mean_E |G|² <<_A L^-2A, L=log P comparable T. Dyad grids depend P,A not N. All other errors pointwise uniform: prime-weight conversion O(log L/L), prefix O(L^-2), bad blocks O_A(L^(1-A)), endpoints O_A(HL log L/P), positive model eval O(L^(-4/5)log L) independent of A using Q,D_s in parent. Thus |F-center|<=C0 b0+|G|, C0 independent A for sufficiently large X depending A. Radius/theta grids as in parent with delta=b0: O(T delta^-2)=O(T^(13/5)/(log T)^2) points. MV interpolation still valid (y~sqrt(A_radius)*delta, log y~.5 log A_radius). Parent pointwise bound gives sup<=C1 b0+2 max_grid|G|. Deterministic bias is NOT union bounded. Mean max_grid|G|² <= sum_grid mean |G|² <<_A T^(13/5-2A)/(log T)^2. With A=4 this is o(b0²). Markov at b0 gives exception fraction <<_A T^(21/5-2A)/(log T)^4; choose A>(B+21/5)/2 and A>=4 and C=C1+2. All constants may be ineffective.
## Gain/checks/remaining gap
No log-grid loss relative to fixed P. Parent bounds valid but nonoptimal. Arbitrary log-power exceptional density with shrinking tolerance, no improvement in polynomial global exception count or pointwise result. Prior exact inclusion checks 5600 finite rows apply; exponent inequalities exact; Lean absent. First remaining lock remains every individual N (not almost all), and paired J needs different sieve support (qr>P). No paid API/main/rerun.
