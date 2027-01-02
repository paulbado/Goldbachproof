# Mur II / Ω — factorable high-tail stability forces a new smooth-singleton sector

- **Author (lane):** ChatGPT sieve/distribution, for PI Idriss Olivier Bado, independent of paid sprint.
- **Date:** 2026-12-31, 17 UTC cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 head 8a270d1c88eccba83df4dffe569683f1d4eca720; sprint head e0605386642948cfa760ad3ed247dac1d4bafa0c read. 
- **Task ID:** issue #1 / PR #121 / joint full-high saturation. Continues 85f8ebc and 9b310e0, not a re-run of generic marked-cycle rarity.
- **Status:** new asymptotic necessary conditions and a distinct smooth-cofactor trilinear target; proof conditional on the inherited analytic estimates as explicitly listed. Neither the singleton target upper bound, Ω, Mur II nor Goldbach is closed.
- **Assumptions and dependencies:** ordinary maximal-residue BV, Mertens and PNT; arbitrary chosen-cofactor switched upper bound 684e5e00edcd5842667636b36d8ff0427ee56bad and harmonic insertion 37d1b130aa6e6f94457ca700e03f39eeddb01f36, full-high bathtub 0365d942, shared deficit 85f8ebc55805f4b9f82df7ca7da02d8a339fd877; Xi–Zheng individual prime-modulus cap 9b310e061f39626e9ed01923d0cdf6b043cd8199; now also F, main 1189a8bfe1d13819d3fd810ac5a9c125089bd5db and independently recalculated high-tail proof in [omega-factorable-uniform](https://github.com/paulbado/Goldbachproof/blob/e0605386642948cfa760ad3ed247dac1d4bafa0c/research/proposals/omega-factorable-uniform-20261231.md), §1; q→P no terminal atom d064488ee4a50143489b4349c3a786313fb71173.
- **Primary proof sources:** Iwaniec 1980, *A new form of the error term in the linear sieve*, Acta Arith. 37 pp.307–320, DOI 10.4064/aa-37-1-307-320, Theorem 1 (7)–(9) and Lemma 1, as used in the F derivation (original scan inaccessible in this cycle, earlier audit inherited); Xi–Zheng [I, §6.4 proof regimes (6.13)–(6.17)](https://arxiv.org/html/2404.01003v3), DOI 10.1090/tran/9727, and [II, Thms 1.1–1.2](https://arxiv.org/html/2504.12692v2), IMRN rnaf337, both reopened and matched to earlier audited angular branches. No general fixed-a averaged bound is applied to a moving residue.

## Statement

As before, odd prime labels ell≤P (m=π(P)−1), even N, K=log_P N∈[5/3,1.68]; D=product of ALL distinct high primes sqrt(P)<q≤P dividing N−ell; j=ω(D), s=log_P D, v=(N−ell)/D, w=log_P v. Write b=Pr(j≥2), c=Pr(j=3), Z=Pr(j=0) under the actual empirical label law. Consider any asymptotically saturating sequence Es≥K−.5−o(1). Every limiting point has b>.308 (up from .306); on the narrow branch limsup b≤.31 every limiting point has K<1.6687 (upgraded from K<1.67) and joint deficit <.001333 (upgraded from .001853). All ensuing narrow-b conclusions use the SAME limiting rows and their one common deficit, not independent saturated samples.

**New required sectors** (strict uniform liminf or limsup bounds on every narrow-b saturated sequence):

- Exact doubles with .0004≤w≤.125 and tmax≤.975: proportion >.0770, compared to .0569.
- Multi rows with .001≤w≤.04, p=P⁺(v)>sqrt(v), tmax≤.96: proportion >.0711, compared to .054.
- Zero-high rows Z<.001449; singleton rows with t≤.9 have fraction <.06665 (strict because actual limiting deficit is strictly below .001333).
- Actual singletons with high exponent t in the following interval, normalized by m (NOT by the singleton population):

| interval | lower fraction |
|---|---:|
| [.94,1] | .4553 |
| [.95,1] | .3928 |
| [.96,1] | .3183 |
| [.97,1] | .2385 |
| [.98,1] | .1556 |
| [.94,.98] | .2775 |

In the [.94,1] singleton sector, v is P^.5-smooth and admits a canonical split v=de with both factors between P^(1/6−o(1)) and P^.5. Thus any narrow-b saturating sequence must have **>.4553** of labels represented by actual distinct rows N−ell=qde with q>P^.94 and both d,e in this middle-large range, with q prime and exactly one high prime factor of N−ell. This is a new trilinear upper-bound target on actual rows, not an assertion that such rows are rare on generic heights.

## Proof or derivation

### 1. Use the factorable profile only on its audited high interval

From the high-tail proof of F in omega-factorable-uniform §1, the weighted (log q) cap holds not just on one tail but on dyadic q blocks with fixed positive margins on compact exponent intervals in [.8948,1). To be explicit, the remainder exponent choices are lambda=(6−K−3t)/6−tau, sigma=1−t−tau, rho=t/2−K/6, with tau>0 fixed small. Diagonal/off-diagonal powers 1−tau/2 and 1−5tau/4, completed zero-frequency exponent gap K−(2rho+sigma+t)=4K/3−1−t+tau≥2/9; rho>0. This is the prior audited F proof's domain; no use below .8948 or of an unverified branch of F. At t→1 the endpoint switch of d064488e removes atoms. Divide the log-weighted density by t (safe for t>.9), using m log P/P→1. Finite dyadic integration and limiting refinements give the upper measure on any such interval for the ALL-row high incidence tau(t):

    d tau(t) ≤ C_F(K,t) dt/t,  C_F=12/(6−K−3t).

This is not an inference by subtracting two independently upper-bounded tails. It follows from the local block estimates and nonnegative endpoint control. Consequently for z=.92, the positive top hinge G_F(K,z)=∫_z^1 (t−z)C_F(K,t)dt/t is an upper bound. Define D_cap=G_F−E Σ_high(t−z)_+≥0, a new retained slack.

### 2. Exact common budget with THREE additional nonnegative defects

Let u=.072, h=.5. The inherited switched cofactor reference for multi rows on w<h is ν(dw)=2 dw/(h−w), majorizing the actual multi-row measure μ, including arbitrary selected residual patterns on compact subintervals. Define

    M(u)=2u−2(h−u)log(h/(h−u))
    D_w=∫_[0,u](u−w)d(ν−μ),  D_tail=E[1_multi(w−u)_+]
    D_H=E[1_multi Σ_high(t−z)_+]
    D_low=E[1_{j=1}(z−s)_+],  D_zero=z Z.

For every limiting point all six deficits including D_cap are nonnegative. Because s+w=K+log_P(1−ell/N)=K+o(1) uniformly, in the limit the singleton and multi-row hinge expansions are exact. The singleton mean is

    E[s 1_single]=z(1−b)−D_zero+G_F−D_cap−D_H−D_low.

The multi mean is (K−u)b+M−D_w−D_tail. Adding and using Es≥K−h gives

    D_w+D_tail+D_H+D_cap+D_low+D_zero ≤ Δ_F(K,b),      (1)
    Δ_F=z(1−b)+(K−u)b+M+G_F−(K−h).

This extends the earlier common-row identity by retaining the discarded zero rows, lower singleton hinge and unused *all-row* high-tail capacity, without double counting multi high expenditure. Saturation only entails inequality (1), not exact equality to the reference profile pointwise.

The exact primitive for G_F is (A=6−K)

    G_F=12[(z/A)log z +(1/3−z/A)log((A−3z)/(A−3))].

The companion takes appropriate signed upper logarithm brackets by the rational atanh series. It certifies Δ_F(5/3,.31)<.001333, Δ_F(5/3,.308)<−.000017, Δ_F(1.6687,.31)<−.000030. For b≤.31, ∂_K Δ_F=b−1+∂_K G_F with

    ∂_K G_F ≤ 12(1−z)^2/[2z(3−1.68)^2]<.025, hence ∂_K Δ_F≤−.665.
    ∂_b Δ_F=K−u−z>0.

Therefore b≤.308 or K≥1.6687 (while b≤.31) gives a strictly negative right hand side, impossible under saturation. For b>.31 the global b>.308 assertion is immediate. In the narrow branch the six-deficit sum is strictly less than .001333. In particular Z<.001333/z<.001449 and Pr(j=1,t≤.9)<.001333/(z−.9)=.06665. Strictness is uniform on fixed compact limiting parameter ranges because the rational margins are positive.

### 3. Xi angular triple cap, now coupled to the improved Δ_F

Use fixed a=.5923, earlier certified Xi–Zheng angular coefficient on [.5,4/7] with small endpoint guards, Iwaniec 1982 fallback to a. The function U_X(a)=∫_.5^a(a−t)C_X(t)dt/t is computed by the previously audited piecewise rational primitives (9b310e0). Every triple incurs at least 3a−K+w, and its minimum cofactor mean under the same short-cofactor upper measure is c/2−1+exp(−c/2). Thus

    (3a−K)c+c/2−1+exp(−c/2)≤U_X(a).

It increases strictly with c. The exact rational margins for c_0=.2062 at K0=5/3, and c_1=.2090 at K1=1.6687 are positive (>8e−6 and >3e−5). Hence for K between these endpoints

    c ≤ c_0+[c_1/(3a−K1)](K−K0),  slope≈1.93161.

Derive this via comparing left side at same c as K increases by K−K0 (cost at most c_1(K−K0)) and using derivative lower 3a−K1. This affine envelope avoids combining different worst K, b.

For exact doubles Q with lower w=.0004, upper w=.125, tmax=.975, remove from multi rows: the triple mass c; the short w<.0004 mass at most ν([0,.0004]); and rows failing either upper cutoff at cost at least g=min(.125−u,.975−z)=.053 per removed row to D_tail+D_H. Thus

    Q≥b−c−2log(.5/.4996)−Δ_F(K,b)/g.

Inserting affine c upper, this lower bound decreases in b (since 1−(K−u−z)/g<0) and increases in K (since .665/g−c_1/(3a−K1)>0). Evaluate at (.31,K0): result >.0770 by rational enclosure (exact certificate lower .077048416...). The high-pair geometry from 85f8ebc persists: S sum ≥5/3−.125−o(1)>597/400; tmin≥S−.975>9/16; S<K−1/3000. Hence this is an actual complementary high group. It does not close the high-group upper bound.

For the dominant mark multi sector use J=[.001,.04], p>sqrt(v). The harmonic marked reference proof of 85f8ebc §B gives ν_mark(J)=2log(.499/.46)log2; unused mark capacity below u incurs D_w at rate ≥u−.04=.032. Failure tmax≤.96 incurs D_H at rate ≥.96−z=.04. Hence the surviving fraction ≥ν_mark(J)−Δ_F/.032>.0711. Do not sum this and other necessary cohorts as disjoint.

### 4. New large singleton cohort and smooth trilinear shape

The actual singleton incidence on [z,1] is itself dominated by C_F dt/t since it is a nonnegative submeasure of ALL-row incidence. Its weighted missing mass is exactly D_cap+D_H:

    ∫_[z,1](t−z)[C_F(K,t)dt/t−d tau_single(t)] = D_cap+D_H.

For any fixed interval I=[a,b]⊂(z,1], (1) gives the singleton fraction lower bound

    tau_single(I) ≥ ∫_I C_F(K,t)dt/t − Δ_F(K,b_multi)/(a−z).

Use K0 for the integral since C_F monotone increasing in K, and Δ_F<.001333. The primitive integral is (12/A)log[(b/a)(A−3a)/(A−3b)], A=6−K0. This yields the table, e.g. for [.94,1], reference mass >.52202230 and forced mass >.45537230. No high endpoint atom; every interior cutoff positive width can be bracketed by local F bounds proving no atom from the domination.

For rows with t≥.94, v≤P^(1.6687−.94)=P^.7287 and v≥P^(5/3−1−o(1)). The q factor cannot be repeated because q²>N. If some other prime of v exceeded sqrt(P), it would be ≤v<P and create a second high prime, contrary to exact singleton. Therefore v has every prime power's base ≤sqrt(P). In particular v is P^.5-smooth. Write w=log_P v, so 2/3−o(1)≤w≤.7287<.75. To find a divisor d with both d and v/d≤P^.5: if some prime divisor already lies in [P^(w−.5),P^.5], use it. Otherwise all prime factors (counted with multiplicity) are <P^(w−.5); multiply factors until their product first reaches P^(w−.5). This must happen because v>P^(w−.5). The product then is <P^(2(w−.5))≤P^.5, hence d admissible. Define canonically the smallest such divisor and e=v/d. Both ≥P^(w−.5)≥P^(1/6−o(1)). This argument imposes no squarefree hypothesis on v. It gives a real middle-large d,e split at every qualifying row, no formal factorability claim for the selector. For [.98,1] one even has w≤.6887, so the same construction applies with improved product limit in the greedy case.

## Quantitative gain / first unsupported estimate

The previous F application was a local Ω almost-all statement. Here the **same pointwise F profile** supplies a strictly tighter saturation deficit, combined with Xi individual bounds and the arbitrary-cofactor switch. The new strong necessary singleton sector is structurally different from short double rows and their balanced cycles. First unsupported estimate: an actual single-height upper cap below .4553 for this smooth-singleton region, or a coupled upper bound below one of its six-deficit necessary conditions, on the same narrowly saturated rows. The trilinear split does not itself allow independent weights on d,e or a fixed-residue large-sieve theorem transplanted to N−ell. Generic unsigned estimates and broad b>.31 remain open; no global pointwise closure.

Exact companion sieve-factorable-joint-deficits-20261231.py provides rational log/exponential enclosures, all derivative checks, 10000 proposed finite rational row-identity instances (skip invalid s>K), and 3783 finite smooth divisor splits. These are consistency diagnostics, not validation of analytic asymptotics; Lean/lake unavailable. No paid calls, reruns, workflow edits or main edits.
