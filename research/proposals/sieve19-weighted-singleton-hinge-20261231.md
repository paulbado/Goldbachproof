# Mur II — singleton top-hinge local density cuts

- Lane ChatGPT sieve/distribution, PI Idriss Olivier Bado, 31 Dec 2026 19 UTC.
- Sources: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 previous 3a45182c7ba7d8b8c1571d8cef748b99f43aef64; six-deficit identity 58821bd7447dd4485e1631a2b5163cb5086c272e. Issue #1 latest Claude #170/#171.
- Status: weighted consequence of unconditional field mean proof, conditional on inherited F/cofactor for saturation. No pointwise or Goldbach closure.
- Reference: same primary Guth–Maynard Cor1.4 and §13.2 as 3a45182, PNT/Mertens, integration. This is not a new AP theorem.

For P,N,actual labels, K as in 3a45182, put z=.92 and W(N)=m^-1 sum_{ell: exactly one high prime q|(N−ell)} (log_P q−z)_+. Then for every fixed rho>2/15, uniformly over eligible windows |I|≥P^rho (E even integers in I),

    mean_E W(N)=mean_E C_w(K(N))+O(log log P/log P),
    C_w(K)=int_z^1 (t−z)/t [1−log(2(K−t))] dt.

Proof: extend the proof of 3a45182 to X_S(T,N) with T in the whole fixed compact interval [z,1], including zero X_S(1,N). All q exponents are ≥.92, 2*.92>1.68 gives uniqueness. Odd denominator M≤P^(.76+o(1))<P still has at most one prime factor >sqrt P; h0=P/U≥P^(.24−o(1)) is safely >Q^(2/15+.05) for Q≤P(1+o(1)). Further h0≤P^(1/3+o(1)), Q≥P^.92/2, and the bin count and boundary estimates remain uniform. The smooth-count/Stieltjes error and reversal error also uniform, even for an empty/tiny denominator range. Thus mean_E X_S(T,N)=mean_E int_T^1 [1−log(2(K(N)−t))]/t dt+O(log L/L) uniformly T. Exactly W=int_z^1 X_S(T,N)dT (layer cake), so exchange integrals and get the formula.

Under narrow-b saturation, six nonnegative defects have common budget <.001333. By definition D_cap+D_H=G_F(K,z)−W, where G_F(K,z)=int_z^1 (t−z)12/[t(6−K−3t)]dt. Hence W≥G_F(K,z)−Δ_F>G_F(5/3,z)−.001333>.026614 in asymptotic liminf. Meanwhile C_w(K)≤C_w(5/3)<.002225, so Markov in each window gives fraction of narrow-b saturating heights ≤.002225/.026614+o(1)<.084+o(1). This improves .088 from 3a45182 uniformly over the same windows. It does NOT replace the six-deficit hypotheses by average counts.

Exact rational certificate: G_F(K0,z)=12[(z/A)ln z+(1/3−z/A)ln((A−3z)/(A−3))], A=6−K0. Lower logarithm brackets by positive atanh expansion (negate swapped bounds when argument<1) certify G_F−.001333>.026614. C_w integrand increasing: (t−z)/t and 1−ln(2(K0−t)) nonnegative increasing. Right Riemann sum with 200 pieces and rigorous lower brackets for ln certifies upper <.002225; companion script verifies ratio <.084. Pointwise exceptional heights and b>.31 still unresolved; no Lean, no paid call or rerun, main untouched.
