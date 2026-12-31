# Mur II — polynomial-short density-one high-pair estimates by splitting the prime-label kernel

- **Author (lane):** ChatGPT harmonic / interdisciplinary, PI Idriss Olivier Bado.
- **Date:** 31 December 2026, 17 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint initial e0605386642948cfa760ad3ed247dac1d4bafa0c; #121 initial 8a270d1c88eccba83df4dffe569683f1d4eca720. Read issue #1, previous #121/sprint syntheses and Claude #168/#169.
- **Task ID:** issue #1 / Mur II genuine high-pair local variance; polymath transfer from short-interval prime uniformity.
- **Status:** new proof proposal for genuine middle-strip variance, using published short-interval prime Fourier cancellation; conditional full-J consequence uses inherited pointwise edge caps (D). Threshold ineffective. No pointwise theorem, no Omega or Goldbach closure. No paid calls/reruns or main/workflow changes.
- **Assumptions:** Matomäki, Radziwiłł, Shao, Tao, Teräväinen, *Higher uniformity of arithmetic functions in short intervals I. All intervals*, Forum of Mathematics, Pi (2023), Cor.1.3(ii), equation (1.10), linear phase d=1, [publisher open text](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/higher-uniformity-of-arithmetic-functions-in-short-intervals-i-all-intervals/6DF08E2A3EFABB2DD0DA6CDA38649B18) (primary theorem read). Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. Math. 203 (2026), Cor.1.3 and §13.2 [arXiv:2405.20552v2](https://arxiv.org/html/2405.20552v2) (all-interval, not Cor.1.4 in prime-label cancellation); standard PNT with VK error and prime powers. The polylog-modulus almost-all short AP lemma inherited from e0605386 §2 uses MV MNT III Cor.28.2, Khale (3.3), Siegel and explicit formula; this is a separate input and not a character-family version of GM. No moving-shift Hughes theorem.
- **Dependencies:** e0605386642948cfa760ad3ed247dac1d4bafa0c §§2–3 (quantitative short AP theorem, denominator thickening and growing meshes); e4b230d6bde6083cc03e1e53651af1db753d5737 (row-scale Fourier variance); f9ae488b898ed32980ae14bf9a4e8f36bc01c53c §4 and 183df80795a2208e382f0e3499c5cf909d9a2650 (fixed-height high-pair sieve (D), terminal endpoint removal). Only the full-J corollary needs (D); its proof is not re-certified here.

## Statement

Let P→∞ through odd primes, L=log P, m=π(P)−1, N even, K(N)=log_P N∈[5/3,Kmax] with Kmax≤1.68. Write u=log_P q, t=log_P r, s0=597/400, δ=1/3000, u0=9/16. For each N set

    S(P,N)={q<r prime: u>u0, t≤1, s0<u+t≤K(N)−δ}.
    J=(1/m) Σ_{ℓ≤P odd prime} Σ_{(q,r)∈S(P,N)} 1_{qr|(N−ℓ)}.

Define B by τ<t≤θ within S, J_B by corresponding restriction, M_B=Σ_{B}1/(qr), and J_B^Λ by replacing prime-label normalization with P^(-1)Σ_{ℓ≤P}Λ(ℓ)1_{N−ℓ odd}.

For any fixed ρ,τ,θ with

    5/8<ρ<1,  (6/5)(Kmax−ρ)<τ<θ<ρ,

assume also τ>u0, 2u0>Kmax−τ, and Kmax< s0+u0. Then for H=ceil(P^ρ), any interval I of consecutive eligible integers of length ≤2H, for every fixed C>0,

    Σ_{N even∈I}|J_B^Λ(P,N)−M_B(P,N)|² ≪_{C,ρ,τ,θ,Kmax} H L^(-C).    (P)

Consequently J_B−M_B converges to zero in mean square uniformly on all eligible windows of length ≥H (for actual prime labels no log-power rate asserted). With inherited pointwise edge cap C_D=20000/1599, the proportion of heights J<.149 is 1−o(1) on every such window for each row below.

| Kmax | ρ | τ | θ | certified upper envelope (<.149) |
|---|---|---|---|---|
| 5/3+.0001 | .993 | .80872 | .9929 | .1471 |
| 5/3+.001 | .9935 | .8092 | .9934 | .1476 |
| 1.67 | .995 | .8102 | .9949 | .1477 |
| 1.675 | .9982 | .81236 | .9981 | .1478 |
| 1.6775 | .9997 | .81356 | .9996 | .1483 |

The improvement is a **power of P in interval size** vs the previous P/log^A P density-one statements for each fixed A. Earlier local-majority (not density-one) estimates at smaller interval exponent remain stronger in scale, different in conclusion. The middle-strip theorem alone does not cover top t≈1, and the table does not claim Kmax=1.68.

## Proof or derivation

### 1. Polynomial-short divisor-field discrepancy for the middle strip

Freeze the moving polygon B at its extrema in I as B^−,B^+. Their reciprocal masses M^± bracket M_B(P,N); difference O(L^-A) for every fixed A by strong PNT and exponent mesh L^(-E) with E arbitrarily large, since K^+−K^−≪H/(P^(5/3)L). On odd n within any relevant support W0=[min I−max label block,max I−min label block] of length ≤4H put a^±(n)=Σ_{B^±}1_{qr|n}; zero outside, including even n. At most one pair occurs: if two distinct pairs occurred, n would contain q,r plus a third prime >P^u0 and be >P^(s0+u0), contrary to n≤P^Kmax. Thus 0≤a≤1.

We claim, for all fixed B0,C0>0, every even modulus d≤L^B0, odd c mod d and subinterval W⊂W0,

    Σ_{n∈W, n≡c mod d} a^±(n) = |W| M^±/d + O_{B0,C0}(H L^(-C0)),   (A)

where constants can depend on the fixed exponents. This is a genuine integer-divisor field, not arbitrary bounded weights. Prove by adapting e0605386 §3 and check all changes of scale. If Y=|W|<H L^(-C0−2), use a≤1 and M=O(1). Otherwise, U=left endpoint satisfies U≈P^K, Q=P^u, R=P^t, r band (R,(1+η)R] with η=L^-E2, denominator D'=qv≈U/R, h0=YR/U. Use exponent mesh L^-E1, E1>C0+3, E2>2E1+C0+4. Choose small fixed ε>0 s.t., eventually over all rectangles intersecting the middle strip,

    ρ−Kmax+(5/6−ε)(τ−mesh)>0,
    2(u0−mesh)−Kmax+(τ−mesh)>0,
    ρ−θ−mesh>0.

These also imply h0≫R^(1/6+ε) (if desired reduce ε once), h0≪R^.99, and at most one q per D' in every rectangle. v≫P^(δ/2) because original product ceiling qr≤P^(K−δ) allows the vanishing mesh and Y+P=o(U). Crucially R/Y=o(1), not merely a log-power bound.

For clarity, the inherited AP assertion e0605386 §2 at a *fixed integer length h* in [R^(1/6+ε),R^.99], each d≤log^B R and all unit residues b mod d simultaneously, has exceptional starts ≪_{B,F,ε} R(log R)^(-F), and weighted error ≪ h(log R)^(-F), for each fixed F. Its proof uses primitive character explicit formula at T≈R^(1+ε/2)/h, MV density exponent 12/5 with log-power loss, Dirichlet VK width and Siegel gap for a possible real zero at polylog conductor. In integrated zero-square, exponent 2−(12/5)(5/6−ε/3)>0; exceptional Siegel zero gap ≫_B log^(-1/2)R suffices to beat each inverse-log power. Orthogonality and union over residues consume only a log-power. Imprimitive and prime-power errors are negligible after Markov. This is not an AP claim at every start, and does not require one exceptional set for all h. It is used below only with the two fixed comparison lengths within each band.

Use D0=U/R. Outer D' range [D0/(1+η),(1+Y/U)D0], inner [(1+Y/U)D0/(1+η),D0], and two fixed short interval lengths ceil((1+3η)h0), floor((1−3η)h0) as e0605386. A failing denominator forces ≫ηh0 exceptional neighboring starts; by spacing U/[D'(D'+1)]≫R/D0 the number of bad D' is

    O((D0 + R/(η h0)) L^(-F)) = O(D0 L^(E2−F)),

since R/(ηh0D0)=R/(ηY) and R/Y=o(1). Their actual + reference contributions are ≤O(h0) per denominator, so cost O(Y L^(E2−F)) per band. Summing O(L^(2E1+E2+1)) rectangles/bands loses only fixed log powers, all absorbed by F chosen larger, e.g. F>10+3C0+4E1+4E2+B0. This explicitly removes the factor P/Y that would invalidate the proof for θ>ρ.

For remaining denominators, impose n=qrv≡c mod d by taking each unit b≡r mod d and free v≡c(qb)^(-1) mod d, including nonunit c (odd enforces odd v). q,r≫d. The two comparison intervals and near-constant log R give prime count (within upper/lower relative O(η)+O(L^(B0−F))) equal to Y/(qv φ(d)log R). Summing v harmonically in that residue class gives log(V2/V1)/d+O(1/V1). v lower bound is a fixed power, so total endpoint errors are power-saving times fixed log factors, including sum over b; φ(d) cancels. Strong PNT on the polylog-thin bands yields Σ_{R<r≤(1+η)R}1/r=log(1+η)/log R+O(η²/L² + L^-G) for arbitrarily fixed G. Summing all bands (incomplete end bands cost O(L^E1 η/L)+O(L^-G') after q sum), the relative O(η) errors multiply bounded harmonic mass; inner−outer log widths are O(Y/U)≪η. Angular boundary mesh contributes O(L^-E1) to harmonic mass uniformly. These are exactly e0605386 §3 loss estimates, with H replacing P and now R/Y=o(1). All accumulated absolute errors are O(H L^-C0), proving (A).

### 2. Short-interval prime-label Fourier minor arcs

This is the new analytic transfer. The preceding long-kernel proof bounded L² on scale P and thus could not reach H=P^ρ simply by restriction. Instead partition the label range after discarding [1,P/L^D] into consecutive integer blocks V_i of lengths h_i between H and 2H (absorb any remainder into the last). D is a fixed sufficiently large log-power depending on the desired error. Each V_i=(X_i,X_i+h_i] has X_i≥P/(2L^D), X_i≤P; thus for some fixed ε'>0, h_i∈[X_i^(5/8+ε'),X_i^(1−ε')], since 5/8<ρ<1. Let

    k_i(ℓ)=Λ(ℓ)1_{ℓ∈V_i}/h_i,
    k0_i(ℓ)=2·1_{ℓ∈V_i odd}/h_i,
    D_i=k_i−k0_i.

Use e(x)=exp(2πix), Fourier transform with either consistent sign. **Matomäki–Radziwiłł–Shao–Tao–Teräväinen Cor.1.3(ii)**: for degree-one polynomial αn, for such h_i,X_i and any A>0, either the magnitude of the von Mangoldt exponential sum over V_i is ≤h_i/log^A X_i, or some q≤log^O_{A,ε'} X_i satisfies h_i||qα||≤log^O_{A,ε'} X_i (the shifted polynomial retains coefficient α). After reducing a/q and enlarging B1, since log X_i∼L uniformly in i, this alternative lies inside arcs

    |α−a/q|≤L^B1/h_i, q≤L^B1, (a,q)=1.

It follows for any fixed E>0, choosing B1 large enough, that |Dhat_i|≪ L^-E outside this union, using additionally the elementary geometric sum bound for k0_i (distance to 0 or 1/2). No plain long-prime exponential estimate has been extrapolated to short intervals. This theorem is for ALL such label blocks, not for almost all (the latter would require another exceptional alignment proof).

On arcs q=1,2, |Dhat_i|≪ L^-E by the ordinary short-interval PNT. To justify arbitrary β with |β|≤L^B1/h_i, uniformly in cumulative portions V of V_i one has

    Σ_{ℓ∈V} (Λ(ℓ)−2·1_{ℓ odd}) = O_{A}(h_i L^-A)

for each fixed A: if |V|≤h_i L^(-A−2), trivial Λ≤L; otherwise |V|≥X_i^(ρ−o(1))≫X_i^(17/30+ε'') and GM Cor.1.3 in its von Mangoldt form explicitly proved in §13.2 applies. For lengths above its .99 upper cutoff partition into comparable lengths X_i^.98 (round endpoints and distribute remainder; if |V| comparable to X_i^.98 it already lies in range). All starts remain X_i(1+o(1)); total error ≪|V|exp(−c L^(1/4)). Integer endpoint parity error O(1). At q=2 frequency 1/2, remove even prime powers at cost O(L²) and note all odd weights change sign. Partial summation against e(βℓ) costs O(1+L^B1); take A>E+B1+2. In particular sup|Dhat_i|≪1 follows also from the same PNT and positivity of k_i,k0_i.

### 3. Localized convolution and L² gluing

For each i and each sign, truncate a^± to relevant n∈W_i=[min I−max V_i,max I−min V_i], whose length is ≤4H, and write a_i^±. This truncation leaves every convolution value at N∈I unchanged on that label block. On nontrivial major arcs q≠1,2, apply (A) with d=2q≤L^(B1+1). For every cumulative subinterval W⊂W_i, sum the progression main terms against e(an/q). They cancel exactly: sum over d's odd residue classes is e(a/q)Σ_{j=0}^{q−1}e(2aj/q)=0. The nonunit odd classes are included. The residual bound O(H L^(B1+1−G)) follows by triangle summing progression errors using arbitrary G in (A). Abel summation against e(βn) with |β|≤L^B1/h_i and support length O(H) yields

    |ahat_i^±(a/q+β)| ≪ H L^(2B1+1−G).

Here the location of W_i may be near P^K but only its length enters the Abel factor. Arc union measure O(L^(3B1)/H). By Parseval and sup|Dhat_i|≪1 on nontrivial arcs, and by minor + trivial arc estimates elsewhere,

    Σ_{N∈Z}|D_i*a_i^±(N)|² ≪ H L^(7B1+2−2G) + L^(-2E) Σ_n |a_i^±(n)|²
                                ≪ H L^(-2E)

for G>E+4B1+3. By (A) with d=2, for even N∈I, |k0_i*a_i^±(N)−M^±|≪ L^-G. All these constants uniform over i. Consequently for each i, Σ_{N even∈I}|k_i*a_i^±(N)−M^±|²≪H L^-2E.

The full label kernel is glued with weights w_i=h_i/P, Σ_i w_i≤1. Cauchy–Schwarz (weighted Jensen) gives

    Σ_{N even∈I}|Σ_i w_i(k_i*a_i^±(N)−M^±)|²
      ≤Σ_i w_i Σ_{N even∈I}|k_i*a_i^±(N)−M^±|² ≪ H L^-2E.

This is where the potentially polynomial number of label blocks is removed: NOT a triangle bound on unnormalized L² errors. The discarded label prefix contributes ≤P^(-1)Σ_{ℓ≤P/L^D}Λ(ℓ)≪L^(1−D) uniformly, and missing constant weight changes M^± by O(L^-D); choose D sufficiently large. Moving field is bracketed by the two frozen polygons because all kernels positive, M^+−M^−≪L^-G for any fixed G. Thus (P) follows for 2E≥C by the sandwich and squared triangle inequality. Quantifiers: exponents fixed first, log exponents fixed in terms of them and C; take P→∞. No parameter chosen as a diverging log exponent.

Replace normalized Λ label kernel by genuine odd-prime uniform kernel: prime powers cost O(P^(-1/2)L²); discard ℓ≤P/L³, and on the other primes log ℓ/L=1+O(log L/L); use mL/P→1. Since a≤1 the discrepancy is o(1) pointwise uniformly in N. For intervals of length ≥H, partition into blocks of lengths [H,2H] and average using actual even cardinalities. From (P), C>0, and that normalization, the mean-square of J_B−M_B tends to zero; Chebyshev with any fixed positive threshold gives density one. Neither the error term nor the count of exceptional heights is zero at a prescribed N.

### 4. Two pointwise complementary caps and rational certificates

Inherit (D) exactly as in f9ae488b §4: for high pair geometry, pointwise J_E≤C_D M_E^*(Kmax)+o(1) for fixed angular strip E away from t=1; for t>θ restrict to 1−ξ first and apply earlier two-root endpoint O(ξ)+o(1), then send ξ down to zero. This is an actual arithmetic cap and a separate analytic dependency, not deduced from (P). Apply to disjoint edges t≤τ and t>θ. Middle mass maximized at Kmax. For rows in table, write x=Kmax−δ, a=s0/2,b=x/2,c=s0−u0. Integrate reciprocal mass using f(t)=log(U(t)/L(t))/t on consecutive pieces [a,b],[b,c],[c,1], with (U,L)=(t,s0−t),(x−t,s0−t),(x−t,u0). Ratios increase on first two pieces and decrease on last. The desired envelope is

    C_D[∫_a^τ f(t)dt + ∫_θ^1 f(t)dt] + ∫_τ^θ f(t)dt,

strictly <.149 by companion rational checker (3000 panels per segment, 8-term upper atanh-log with exact tail, round upwards to 10^-15). Because τ<b<c<θ all intervals in table have the indicated elementary structure. Exponent slack and positivity checked exactly. By (P) the middle term has density-one asymptotic; choose a fixed margin smaller than difference .149−envelope; apply (D) to edges uniformly, giving full-J consequence on every interval. No use of independence between edges and middle.

## First unsupported estimate / gaps

The theorem is still local density-one, not a universal cap at every height. Even for weighted labels, H L^-C≫1 for each fixed C. No extrapolation to ρ=0 or to fixed effective P0. The proof is limited by the AP denominator sampling factor R/Y, requiring θ<ρ, and by ρ−Kmax+(5/6)τ>0; the complementary sieve price grows as ρ decreases. The inherited (D) estimates remain separate and require their existing independent audit; broad Kmax=1.68 not claimed. Siegel makes threshold ineffective. Lean/lake absent. New primary Fourier theorem is unconditional; no assumption about moving residue distribution of the prime labels.

## Quantitative gain or obstruction / next action

The genuine polynomial-short result (P) and table give density-one improvements over e0605386 P/log^A P windows, while the previous GM reversal only gives positive fractions at much shorter polynomial windows. All finite checks concern exact integration inequalities and block-convolution/Jensen identities, not prime distribution. Next target: stronger upper cap in complementary strips, or a polynomial-saving L² rate via genuinely arithmetic control of spikes. Preserve Ω and Mur II distinction. No paid API calls/reruns; main unchanged.
