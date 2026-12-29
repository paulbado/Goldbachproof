# Wall II: keep both high primes marked even when the cofactor is not largest

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado.
- **Date:** 2026-12-29 UTC.
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main).
- **Source research commit:** 3c2f248205494408349133ab12296b0a36281416 (PR #121).
- **Task ID:** issue #1 / Mur II / quantitative fixed-height dispersion / asymmetric one-root level.
- **Status:** proposed analytic partial result, with exact rational conditional closing-budget certificate, for independent review. Neither the remaining-core hypothesis, Omega, nor Goldbach is proved. No effectivity threshold or Lean certification.
- **Assumptions:** Poisson summation, Fourier inversion, Gaussian stationary phase as derived in source 4a781f8 §§1–3, finite Fourier orthogonality, elementary divisor bounds, PNT/Mertens, and the elementary one-root Selberg square of a5a2f13 §4. For the conditional budget only, the existing clipping and tail estimates of a09d78d (including its audited H++ input). No RH, GRH, EH, prime distribution in moduli exceeding P, height averaging, or independent stochastic model.
- **Dependencies:** [4a781f8](https://github.com/paulbado/Goldbachproof/commit/4a781f84fa29fc422968d7bf19335a069e83aef0), especially the *unsimplified* equation (12); [a5a2f13](https://github.com/paulbado/Goldbachproof/commit/a5a2f136d48fce95894a828a727d4b1bcd52f2bd) (one-root finite square); [a09d78d](https://github.com/paulbado/Goldbachproof/commit/a09d78da9426a62b25f0212d32ae35d73a8247c4) (clipped pair insurance and exact group definitions); Claude [#154](https://github.com/paulbado/Goldbachproof/pull/154), head 3de9f40b77cfa9ee4aea3f5e61c34c393c1c0dd6, Addenda 1–4. Addendum 3 optimizes the **switched two-form** sieve; our improvement concerns the **one-root** sieve in a new geometric range. The previous signed reciprocal estimate is not reused.

## Statement

Keep notation of 4a781f8: P prime, N even, K=log_P N in [5/3,2-epsilon], epsilon>0 fixed, L=log P, m=pi(P)-1. Full high prime dyads of lower endpoints Q>=R (ordered counts, either orientation), reciprocal masses A_i,A_j, model H_ij=m A_i A_j and incidence J_ij for distinct q,r in the dyads and prime labels ell<=P with qr|N-ell. Write

    t=log_P Q, u=log_P R, s=t+u, w=K-s, V=N/(QR), T=N/P.

**Theorem A (proposed pointwise one-root extension).** For fixed lambda>0 and positive fixed slack in all the following inequalities,

    lambda < 1/6,
    lambda < w,
    lambda < 1 - max(K,s+u)/2,
    lambda < 1 - max(t,2s-K),                               (1)

we have uniformly at each N and full dyad

    J_ij <= (2/lambda+o(1)) H_ij.                            (2)

Here t>=u>=1/2 and t<=1. In particular a cofactor V smaller than Q, or smaller than *both* Q and R, is now allowed. The o(1) is uniform for the specified fixed slack. The conclusion is asymptotic, not a finite inequality with a stated P0.

For K in [5/3,1.68] and any fixed S<4/3 with S>=1, (2) holds throughout s<=S for any fixed positive lambda below 1-max(.84,.75S). Indeed other constraints in (1) are then weaker, as checked below. For illustrative fixed slack .001:

| S | lambda | upper leading multiplier |
|---|---:|---:|
| 1.10 or 1.12 | .159 | 12.579 |
| 1.22 | .084 | 23.810 |
| 1.29 | .0315 | 63.493 |
| 1.30 | .024 | 83.334 |
| 1.32 | .009 | 222.223 |

The former mixed one-root bound on the full s<=1.10 strip was 28.17; the new value is 12.579. The old largest-variable hypothesis of 4a781f8 would not permit using its one-root level throughout these strips. For example K=5/3, t=u=.61 gives w=.44666..., strictly below both retained prime scales.

**Theorem B (conditional remaining-core certificate).** For K in [5/3,1.68], remove the boxes with s<=S from the moving core C_delta of a09d78d. Define V_(B,rest)^+ exactly as there, on the remaining boxes alone (reaggregate J and H after removing those boxes). With h=.93, any ONE of the three bounds in a row below, assumed uniformly at the given height, suffices for

    Sigma_large(N) <= (K-.5-.0001)P

for sufficiently small fixed delta and sufficiently large P, uniformly over N:

| S removed | V_(0,rest)^+ <= | V_(16,rest)^+ <= | V_(32,rest)^+ <= |
|---|---:|---:|---:|
| 1.05 | .54 | .42 | .48 |
| 1.10 | .39 | .28 | .33 |
| 1.12 | .31 | .22 | .26 |
| 1.14 | .23 | .14 | .18 |
| 1.16 | .13 | .06 | .09 |

For S=1.10 the independently audited earlier certificate was .22/.14/.17. The new S=1.14 row removes an additional .04 of product exponent and still improves or preserves all three old S=1.10 thresholds. None of these upper bounds on V_rest is established.

## Proof or derivation

### 1. Extend the ratio-frequency calculation, not its final simplified bound

Take the smoothed progression of 4a781f8 §§1–3 with A=Q, B=R, C=V, b=M=d, c=1 and n0=N. For every d<=D=P^lambda both retained high primes are units modulo d. Let g=gcd(d,N). The residue is v=N inv_d(qr) mod d; the original coefficient sequences are the prime indicators in the two dyads. In this application the only necessary change to the local analytic lemma is to remove C>=const max(A,B), replacing its power-separation requirement by C/M>=P^kappa for a fixed kappa>0. This holds under the first two constraints of (1). ABC=N, and all scales are polynomially bounded. The bounded-ratio support of W for v/C exists without C being largest: q,r are in their bounded-ratio dyads and |N-qrv|=O(P)=o(N). The exact h=0 term remains P/d times the smoothing integral times the sum of 1/(qr).

To verify the extended lemma, inspect equations (4)–(12) of 4a781f8. None of Mellin inversion, the nonstationary estimates (6), the stationary expansion (7), the separated-ratio mean square (8), the finite DFT and residue-class estimates (10)–(11) uses a comparison of C to A or B. The phase derivative in the integration variable is governed by C/M and U (dyadic Mellin frequency), and the ratio spacing is governed by b/g, B and H=UM/C. The low-frequency remainder and the summed stationary remainder can still be made O(P^-10) after multiplication by AB and Mellin integration: for the former (C/M)^(1-J) with J arbitrarily large; for the latter U^(1/2-J) with U>=const C/M. Truncation at P^4 is equally valid. This explicitly replaces the previous proof's use of C/M>>P^(1/3) for these remainders. Its final simplification in (12) is the only step that required C largest; do not make that simplification.

Specifically on U<=|frequency|<=2U, (12) gives the bound on the absolute Mellin integrand integrated over that interval, before the Mellin density,

    P^o(1) U sqrt(N) sqrt(1+Q/(dU)) sqrt(1+R g/V).

All fixed smooth factors have bounded logarithmic Fourier L1 norms, and using their separated inversions costs constants only. The Mellin density is O_j(T^-1(1+U/T)^-j). By sqrt(1+x)<=1+sqrt(x), and summing dyadically (both U/T and sqrt(U/T) have summable tails at zero and infinity against the indicated decay), we obtain

    |R_d| << sqrt(N) P^o(1)
                    (1+sqrt(Q/(dT))) sqrt(1+R gcd(N,d)/V).    (3)

This time retain g only in its relevant factor; replacing the full error by sqrt(N g) times a worst scale ratio would be weaker. No prime cancellation is being assumed: the DFT/mean-square proof accepts arbitrary coefficients of modulus at most one.

### 2. Sum the divisor errors with the exact gcd dependence

For a fixed divisor-power weight tau(d)^j (including those coming from Selberg weights), absorb it into P^o(1) since d,N are polynomial in P. The elementary estimates are

    sum_(d<=D) sqrt(gcd(N,d))
       <= sum_(h|N) sqrt(h) floor(D/h) <= D P^o(1),
    sum_(d<=D) sqrt(gcd(N,d)/d)
       <= sum_(h|N) sum_(k<=D/h) k^(-1/2) <= 2 sqrt(D) P^o(1).

These follow by bounding sqrt(g) by sum_(h|g) sqrt(h) and using d=hk. The sums without gcd are bounded by D and 2sqrt(D). Expanding the square brackets in (3), therefore,

    sum_(d<=D) tau(d)^j |R_d|
      << sqrt(N) P^o(1) [ D (1+sqrt(R/V))
                   + sqrt(Q/T) sqrt(D) (1+sqrt(R/V)) ].     (4)

The two exponents on the right after taking maxima of the parenthesis terms are

    E1 = K/2 + lambda + (u-w)_+/2
       = lambda + max(K,s+u)/2,
    E2 = K/2 + (lambda+t+1-K)/2 + (u-w)_+/2
       = (1+lambda+max(t,2s-K))/2.

Thus (1) gives a uniform power saving against P, including every lcm weight of the finite sieve. This is the actual new exponent estimate: it remains effective in the asymptotic sense even for u>w and t>w simultaneously if the two margins are positive. It does not hold by extrapolation at zero or negative margins.

The density for each d is precisely 1/d. Apply the one-root finite Selberg square of a5a2f13 at z=floor(P^(lambda/2)), with G(z)=sum_(d<=z) mu^2(d)/phi(d)~log z. The nonnegative label majorant psi>=1 on [0,1] has integral arbitrarily close to 1; W>=0 equals 1 on the complete active cofactor range. For fixed smooth majorants the power remainder in (4) is o(P/L^3), uniformly, before sending the smoothing width to zero after the uniform limsup. The original prime labels ell<=z can be discarded at cost O(z), because at most three distinct high factors occur per row and hence at most six ordered pairs. Including q=r in the positive sieve enclosure is harmless. We get upper count (2/lambda+o(1)) P A_i A_j/L, and m~P/L proves (2). Full dyads with s<=S<4/3 are always away from P's last incomplete dyad for sufficiently large P (t<=S-.5<.834); their model count is uniformly comparable to P/L^3.

For all s<=S, use u<=s/2, t<=s-.5, K>=5/3 and K<=1.68. Then max(K,s+u)/2<=max(.84,.75S), and max(t,2s-K)<=max(S-.5,2S-5/3). For S<=1.12, lambda<.16 is enough for all margins; for 1.12<S<4/3 the restriction lambda<1-.75S implies the other inequalities since .25S<.5, 1.25S<5/3, and 1+.25S<5/3. This proves the particular uniform strip and the table.

### 3. Pay only the removed strip's actual weighted debit

In the ranges of Theorem B the entire removed strip s<=1.16 is inside C_delta eventually and lies strictly below K-.5, since K>=5/3. Both t,u<h=.93. Consequently the limiting insurance kernel is s/2-.31. Use the identical weights and ceilings R_B of a09d78d; any finite-P difference or ceiling boundary is handled by that note's uniform Riemann argument (the level lines have zero measure). No pointwise approximation of the ceiling at its jump is necessary.

Divide 1<=s<=S into cells [a,b] of width .001. In each cell choose the exact rational level

    lambda_b = .999 - max(.84,.75 b).

It has uniform slack at least .001 in E1 and positive slack in all other inequalities (1). Put x=a-1, y=b-1. The model mass of this cell in unordered normalization is asymptotically the integral of rho(s)=log(2s-1)/s. To bound it rigorously set

    U_ab=(y²-x²)(1-x+4x²/3)/a,
    L_ab=(y²-x²)/((2b-1)b).

In fact log(1+2v) <= 2v(1-v+4v²/3) and log(1+2v)>=2v/(1+2v) for v>=0. The factor (1-v+4v²/3)/(1+v) decreases on [0,.16] (derivative numerator -2+8v/3+4v²/3 <0), and 1/((1+2v)(1+v)) also decreases. Integrating 2v proves the claimed upper and lower cell masses. The maximum rounded weight in a cell is a_B^+=R_B(b/2-.31); the minimum is a_B^-=R_B(a/2-.31), where R_0 is identity. Therefore the leading removed-strip excess over the model contributes at most

    C_B(S)=sum_cells (2/lambda_b-1) a_B^+ U_ab,              (5)

and its second model moment is at least

    L_B(S)=sum_cells (a_B^-)² L_ab.                          (6)

These are bounds on limits, uniform in K, not assertions of an exact continuous model at finite P. The rest groups are formed AFTER deleting the strip, so positive Cauchy–Schwarz on their signed discrepancies uses only their remaining model second moment. The full model first moment is still charged just once.

Using the same full model integrals I1,I2 as a09d78d, and its uniform core-tail and clipping bounds, the per-label mean high-log mass is at most

    h + U(K,h) + I1(K,h,B) + C_B(S)
                + sqrt(c_B (I2(K,h,B)-L_B(S))/2)
                + O_epsilon(delta) + o(1),

when the chosen remaining statistic is <=c_B. Here U(K,h) is the clipping debit, distinct from U_ab. Exactly as in the previous audited bridge, at K0=5/3 the gap D=K-.5-h-U-I1 has conservative downward bounds .12078/.11428/.11759, and full I2 has upward bounds .04742/.05364/.05042. Its increase is at most .25(K-K0), while D increases at least .699(K-K0). These are the already certified constants from a09d78d, audited by #153 and #154; no further analytic input is introduced.

The rational companion checks for every row and group in Theorem B that D_low-C_B-.0013>0 and its square exceeds c_B(I2_up-L_B)/2. It also verifies the derivative inequality .699>c_B/(16 sqrt(c_B(I2_up-L_B)/2)), so this lower gap is increasing on the full K subband. Thus the guaranteed limiting gap is >.0013. Choose fixed delta sufficiently small, then P sufficiently large to absorb the tail, uniform little-o terms and mL/P ->1, leaving .0001P. This proves the conditional certificate.

For reference, the outward rounded debits for the key S=1.10 are .022804/.025558/.024464, versus the previously audited .045975/.051264/.049315. At S=1.14 they are .045881/.051701/.049033, comparable to the previous S=1.10 debits despite the much wider strip.

## First unsupported estimate / gaps

The first remaining quantitative condition is a genuinely uniform bound on the actual positive rest discrepancy (e.g. .28 for the 16 groups on s>1.10, or .14 on s>1.14). It does not follow from the new cap, the height means or the finite tests. In particular the existing diffuse relaxed row obstruction at s>=1.340 (3c2f248) is OUTSIDE the new full strip s<4/3, and the second exponent E2 already has no positive margin at K=5/3, s>=1.340 and u>w. This improvement is not a refutation of that countermodel. The switching cap of #154 Addendum 3 still pays a dimension-two sieve factor in that region. The present one-root bound retains both prime marks but still has the upper-sieve parity loss. Effectivity at any explicit P remains open.

## Quantitative gain (or quantified obstruction)

- The new level (1) and summed estimate (4) retain both high primes at fixed N even when the cofactor is smaller than both, filling an additional actual geometric region not covered by 4a781f8's one-root result. No old failed signed reciprocal bound is invoked.
- Halves the certified weighted strip debit at S=1.10, and increases the independently audited conditional rest thresholds from .22/.14/.17 to .39/.28/.33. Alternatively, extends the strip to 1.14 with thresholds .23/.14/.18. This is a quantitative relaxation of an outstanding uniform hypothesis, not a proof of that hypothesis.
- Python companion uses Fraction for all 570 cell certificates (including repeated cells across rows) and six wider-strip exponent tests. It also checks the elementary gcd summation on 500 random (N,D) samples. These test arithmetic, not asymptotic uniformity. Lean/lake unavailable in this execution. No formal verification of the analytic extension.
- No change in the whole-band cost record or proof status.

## Next action

The one-root level vanishes near the balanced product s=4/3 at K=5/3, just before the high-product diffuse countermodel. To move farther using this representation one must save explicitly in the mixed ratio mean-square term giving E2=(1+lambda+2s-K)/2, or use divisibility at individual label positions. At s=1.405, K=5/3, E2 at lambda=0 exceeds 1 by about .07167; a log saving cannot help. Reducing only E1 cannot cross that zone. Investigate an arithmetic estimate on the actual prime coefficient sequences rather than general bounded coefficients, or a signed aggregate replacing their upper sieve. Do not infer closure by extrapolating the new strip caps.

Repository review: main 6ecb2d8, #121 parent 3c2f248, #154 head 3de9f40; issue #1 latest visible comment 17:38:17 UTC. Latest accessible capped API run 52471891072 succeeded; prior recorded cost estimate $1.640718 (not live billing), older run 52242977483 failed. No new paid research execution requested or performed here. No main change or merge.
