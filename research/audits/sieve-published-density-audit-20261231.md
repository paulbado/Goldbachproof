# Published-source density repair of the common-zero caps; balanced level .0599

- **Author (lane):** ChatGPT, analytic/cribles independent review for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source commits:** sprint head f2e3c3b06de1bd82fc427a3c4a343579c4cebe1f; Claude PR #167 at e2a87781e17578f86eb3224e3879ed3a74a738c3 audits through 0191716 and requests an independent reduction check and published Huxley reference. Prior audit 5f0482eb9b88ef025d2939569248cef8f4d52918, script 01a662e15ddf9256c40c3c33badf43e29636254d. Mixed-LS source pinned at a34197046a248dc80f67abe679416f5fb7d208c0 (snapshot, blob 450f8c0a1ee477d354433c499bdf66494b5a5f18, research/audits/chatgpt-2026-12-30-wall-II-mixed-LS-bands.md); squarefree/Mellin source 9a6a255abb919511f1b4e60bc5d7113f275bc9f7 (research/audits/chatgpt-2026-12-30-wall-II-sprint-pm-hybrid-moments.md).
- **Task ID:** issue #1 / Mur II / analytic cap referee / PR #167.
- **Status:** audited, with new strictly stronger asymptotic local upper bound proved by the displayed inequalities and published analytic inputs. Not a closure of the marked variants, complementary-band estimates, joint deficits, Mur II, Omega, or Goldbach. Not a Lean certificate. No paid model calls or workflow reruns.
- **Assumptions:** elementary squarefree splitting, Selberg quadratic minimizer, Mellin and Plancherel, multiplicative large sieve (Harcos, The additive and multiplicative large sieve inequality, Thm 2, https://users.renyi.hu/~gharcos/large_sieve.pdf), Dirichlet L functional equation, unit zero count, Hadamard factorization and explicit formula (contour derivation in 5f0482e), Khale arXiv:2210.06457v1 Thm 1.1 (1.2), (3.3), and zeta VK (Khale (1.1)); PNT and harmonic summation. Replace the density statements from the MV Vol. III draft by the primary printed references below.
- **Dependencies:** only unmarked, full-prime-dyad local common-zero estimates at f07d5e85 and 54d716e2, their independent arithmetic reconstruction 5f0482e and the explicit constants below. No use of joint marks, BV/dispersion beyond the ordinary large sieve, EH, RH, Hughes, numerical Goldbach verification, or model agreement. Later complementary bands ed30437f are **not** certified by this note.

## Statement

Let P tend to infinity, N even, K=log_P N in [5/3,1.68]. For full prime dyads q~Q=P^u, r~R=P^t, put s=u+t and
```
J = #{(q,r,ell): 3<=ell<=P prime, qr|(N-ell)},
H = (P/log P)(sum_q 1/q)(sum_r 1/r).
```
Count ordered pairs, allowing q=r; the genuine unordered measure is restricted to u<=t afterward.

Uniformly on the widened balanced domain u,t<=.6802, s>=1.2909 (hence u,t>=.6107, s<=1.3604), we have **J <= (20000/599 + o(1)) H**, replacing 4000/119. The high-t cap 20000/1599 at t>=.68005, u,t>=.4999, s in [1.2909,1.4141] remains valid. Both follow with Selberg levels lambda=.0599 and lambda=.1599, respectively. For I=[1.291,1.414], restricting the pair weight to u in [.5,s/2], the integrated weighted mass upper bound improves to **W_I < .895674343105**, margin >.270992323561 to 7/6. This concerns genuine unmarked full dyads and their limiting measure, not arbitrary chosen subsets or a pointwise estimate at explicit finite P.

## Proof or derivation

### 1. Independent source audit and what needed repair

The primary published density estimates, with H(U,T;sigma) the sum of zero counts over primitive conductors <=U and |gamma|<=T (multiplicities), U>=1,T>=2, h=1-sigma, B=U^2 T:

| Source and exact location | Bound used | Hypotheses checked |
|---|---|---|
| H. L. Montgomery, *Zeros of L-functions*, Invent. Math. 8 (1969), 346–354, Thm 1 eqs. (4),(5); DOI 10.1007/BF01404638; published Russian translation, Mathnet mat564, https://www.mathnet.ru/eng/mat564, PDF first page p.133 | H <= C B^{3h/(1+h)} log^13(UT) for h in [.2,.5]; H <= C B^{2h/(1-h)} log^13(UT) for h in [0,.2] | Scanned page visually inspected (OCR of formulas had been unreliable). Defines primitive sum and nonnegative absolute-height bound; uniform Q>=1,T>=2. This is the actual printed source, not the MV draft. |
| D.R. Heath-Brown, *The density of zeros of Dirichlet's L-functions*, Canad. J. Math. 31 (1979), 231–240, Thm 1 p.231, proof in §3 pp.234–235, DOI 10.4153/CJM-1979-024-0; https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7BEA17255131BE21F20DED8223306040/S0008414X00014942a.pdf/the-density-of-zeros-of-dirichlets-l-functions.pdf | H <= C_eps B^{2h+eps} for h<=3/14 | Eq. (1) has fixed additive epsilon; theorem explicitly uniform in sigma,Q,T; reviewed proof eqs. (6),(8),(11) and separate T<=Q,T>Q cases. |
| M.N. Huxley, *Large values of Dirichlet polynomials, III*, Acta Arith. 26 (1975), 435–444, DOI 10.4064/aa-26-4-435-444, p.436 Eq.(2.2) and p.438 Eq.(2.23), https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf | H <= C_eps max(B^{3h/(2-3h)+eps},B^{2h+eps}), h<1/4 | Set q0=1 in Eq.(2.2), D=Q²T/q0. This is the published hybrid Huxley branch requested by #167. Proof links (2.20) to earlier large-value arguments. In the interval h in [3/14,1/4), first exponent dominates. **Additive eps is not h eps**. |
| M. Jutila, *On a density theorem of H. L. Montgomery for L-functions*, Ann. Acad. Sci. Fenn., Ser. A I 520 (1972), p.3 Eq.(1.1), https://www.acadsci.fi/mathematica/1972/no520pp01-13.pdf | Backup: fixed conductor modulus m, all chars, count <= C (mT)^{h min(3/(1+h),2/(1-h))} log^14(mT) | Uniform sigma in [.5,1), T>=2 and integer m>=1; summing over m~F costs F. This independently suffices at h<=.09, with slightly weaker conductor margin. |

**Caveat:** replacing Huxley's fixed +eps by a pure logarithmic loss when h shrinks with P is not justified by Eq.(2.23). For h~1/log P the putative extra P^{eps} cannot be absorbed by P^{-c h}, nor by the available VK saving. The previous result used statements in the draft MV III; no assertion that the draft is false. This note instead avoids that interpretation by using Montgomery (5) near one and HB/Huxley only a fixed distance from one. Density_eps=10^-6 is fixed in all remaining branches. Thus the quantitative margins below also address the additive-epsilon objection, not merely provide a citation.

### 2. Squarefree/Mellin/Selberg dependency checked against source

(a) For each squarefree sieve d<=P^lambda, q,r>d for large P. Write e=(d,N), b=d/e. Then (b,e)=(b,N)=1 and d|N-qrv iff e|v and qr(v/e)=N/e mod b, whose target is a unit mod b. Ordinary multiplicative orthogonality divides by phi(b). For inducing primitive character of conductor f|b the extra coprimality is removed by sum over c|b/f, mu(c), writing v=ec n. Character coefficient outside the three resulting polynomials, mu(c) chi(c) conjugate(chi(N/e)), has modulus <=1. The principal integral contribution is P integral(Psi) sum_(q,r) alpha_q beta_r/(qr ec). Its sum has factor phi(b)^-1 sum_(c|b)mu(c)/c=1/b, giving exactly X/d including nonreduced d. This confirms the identities in 9a6a255 §1. The original d=1 term is retained.

(b) For fixed smooth majorants alpha_q=(log q/log Q)U1(q/Q), beta_r analogous, W0(v/V)=1 on contributing support, V=N/(QR), the Mellin transform of Phi(y)=Psi((N/P)(1-y)) satisfies |Phi_hat(i tau)|<<_j (P/N)(1+P|tau|/N)^-j; tau tail T_K<P polynomially beyond N/P uses arbitrarily large fixed j. All three polynomials carry the same character and the same sign of tau, essential for the common-zero argument. Their normalized lengths are Q,R,Z=V/(ec). For f=1, subtract the continuous integral from the cofactor polynomial to extract X/d. Summing b over multiples of fc with coefficient tau(eb)^J / phi(b) costs at most
```
 log^C P * tau(e)^J tau(c)^J tau(f)^J/(cf).
```
Indeed write b=fcm (squarefree), use b/phi(b)<< log^C P, and sum tau(m)^J/m<<log^C P by tau(m)^J<=d_{2^J}(m) or elementary Euler products. Add the prefactor QRZ*(P/N)=P/(ec). On each dyad f~F the normalized (divide by P) weighted sieve remainder is therefore bounded by
```
 log^C P sum_{e|N} tau(e)^J/e sum_c tau(c)^J/c²
 sum_{F} max_{f~F}tau(f)^J/F
 sum_{f~F,chi*} int |A B C'| d tau .
```
Preserve a+x<=lambda where a=log_P F, x=log_P(ec); for dyad lower F, actual f>=F. This exact logarithmic extraction is needed: 9a6a255's P^{o(1)} loss is sufficient for its fixed-power proof, not for the near-one branch here. The e sum grows at most log^C P since e squarefree, and the c sum converges. Thus a conductor factor F^{-c0} suffices for F>=log^M P; q,r and smooth weights all stay uniform.

(c) Multiplicative LS + moving log-interval Plancherel yields hybrid L² norm (L+F²T) coefficient energy for a fixed-multiple length L. Powers of polynomials have normalized coefficient energy <=log^C P / L^k by d_k(n)^2<=d_{k²}(n) (two compositions are row/column marginals of a nonnegative integer matrix). The prior 5f0482e proof derives smooth von Mangoldt zero expansions by contour shift to -1/2 with bounded unit zero count. Only inside polynomials replace primes by Lambda; Cauchy and energy O(log^C P Q^-3/2) for proper powers validates replacement. At enlarged balanced lambda=.0599 put theta=K-1+.00001, D=theta+2a, z=K-s-x. The remaining numeric guards are D<=.79981; 3z-D>=2(5/3)-3(1.3604)+1-.00001-3lambda>.0724; 1.5 min(u,t)-D>.116; min(QZ,RZ) exponent minus D>.126. Also u,t>D/2+.21, so contour-residual terms O(Q^-1 log^C P) and O(R^-1 log^C P) absorbed by Cauchy and volume P^D. For |tau|<=P^.1 periodic cancellation/Euler discrepancy |C'|<< f(1+P^.1)/Z saves >.146 in the exponent and AB's L² norms have only log loss, since min(u,t)>.1+2lambda. Old high-t small-corner guards unchanged. These establish that the Mellin, prime-power and explicit-formula errors remain strict powers at the enlarged level. Large high-t corner a+x>=.001 still uses AC/B norms (no zero-density input) with original four negative exponent margins.

(d) In the retained high-frequency region, both zero expansions have common positive kernel w_rho=(1+|gamma-tau|)^-2, sup sum w_rho<<log P. For increasing X(beta)=P^{-u(1-beta)}, Y(beta)=P^{-t(1-beta)}, their weighted Chebyshev inequality gives (sum wX)(sum wY)<= (sum w)(sum wXY). Thus only one zero multiset term P^{-s h} remains. Strata at lower beta endpoint sigma with width <=1/log P, clipping at all density boundaries, have n_h zeros in aggregate, and a kernel W_h summing to O(n_h) and pointwise O(log P). Weighted Holder and the cofactor k-th-power hybrid bound give
```
 normalized error exponent
 E_k = -a-x-s h + (1-1/(2k))*nexp(h) + (D-k z)_+/(2k),
```
where n_h<=log^C P P^{nexp(h)}. Fixed factors 2 in upper conductor and height bounds affect only constants since h and exponents bounded. For beta<=.5 use h=.5, n_exp=D by total zero count. Every nonempty near-one stratum has h>=minimum VK zero-free gap for its conductors and high ordinates |gamma|>=P^.1/2; the real exceptional zero is outside this retained set.

(e) Selberg minimizer: for squarefree d<Y=P^{lambda/2} choose y_l=mu(l)/(phi(l)G), G=sum_{l<Y}mu²(l)/phi(l). Then inversion gives lambda_d=d sum_{d|l}mu(l/d)y_l, lambda_1=1 and |lambda_d|=(d/phi(d))G_d(Y/d)/G<=1, because G includes all coprime multiplications dm with d replaced by divisors of d. The quadratic norm sum lambda_d lambda_e/[d,e]=sum_l phi(l)y_l²=1/G. The LCM coefficient is <=3^omega(d)<=tau(d)^2. The identity G=log Y+O(1) follows from convolution with 1/n: local difference has coefficients +1/(p(p-1)) at p and -1/(p(p-1)) at p², zero beyond, absolutely summable with log moment and total sum 1. Thus the squared sieve upper-bounds prime labels >=Y; omitted primes contribute O(Y) since N-ell cannot have >3 prime factors >=P^.4999 up to constants and each full dyad count per ell is bounded. PNT and smooth majorant removal yield 2/lambda for full dyads. This confirms the previous 5f0482e reconstruction line by line at the enlarged balanced level; all normalizations and quantifiers are preserved. The prior companion verified 204000 modular trace instances and exact Selberg coefficients; these support identities, not asymptotic estimates.

### 3. Published density branches and uniform exponent margins

Use the following piecewise n_exp:
```
 0<=h<=.09       : D*2h/(1-h)           (Montgomery Eq.5)
 .09<h<=3/14    : D*(2h+eps)           (Heath-Brown Thm1)
 3/14<h<.25     : D*(3h/(2-3h)+eps)    (Huxley Eq.2.23)
 .25<=h<=.5     : D*3h/(1+h)           (Montgomery Eq.4)
 eps=.000001
```
At h=.5 the trivial count n_exp=D also controls all lower-beta zeros. At a=0 both sources include conductor 1 or one may use zeta separately. For the high-t small corner use a+x<.001, D<=D0=.68201; for balanced use theta<=.68001. Both have D<3z, so k=3 has no additive positive-part correction.

**Near-one h<=.09, both domains.** From actual D=theta+2a,
```
 E3=-a-x+h[(5/3)*(theta+2a)/(1-h)-s]
   <= -.67a-.045h-x.
```
Indeed a coefficient -1+(10/3)*.09/.91<-.67; h bracket (5/3)*.68001/.91-1.2909<-.045. This is a pure-log density bound, with no additive epsilon. For F>=log^M P use tau(f)^J<<_J f^.1 and F^(-.57) to absorb fixed log losses, taking M sufficiently large. For F<log^M P, Khale's VK bound gives h>=delta_M>>_M (log P)^(-2/3)(loglog P)^(-1/3), including for zeta. Thus P^{-.045h} beats every inverse-log target uniformly and the exact outer e,c sums converge up to logarithms. As backup, summing Jutila's fixed-modulus bound gives n_exp=a+2h(theta+a)/(1-h); E3<=-.0018a-.045h-x, still sufficient with tau(f)^J<< f^.0009 and larger M.

**Middle .09<h<=3/14.** Use HB n_exp=D(2h+eps). In balanced sector coefficient of a is <=-2/7; constant term <=.09*((5/3)*.68001-1.2909)+(5/6)*.79981eps < -.014. In high-t small corner use D0, ignore negative outer terms, get <-.0138. These are fixed power savings even with additive eps.

**Remaining high-t small corner h>=3/14.** All remaining density slopes d satisfy d<=12/5 and additive eps loss <=eps D0. For s>=1.365 use k=3, E3<=-.00098h+(5/6)eps D0 < -.000209. For s<=1.365 use k=2; when D0<=2z, E2 <= h[(9/5)D0-s0]+(3/4)eps D0 < -.0135; otherwise E2 <= h[(9/5)D0-s]+(D0-2z)/4+(3/4)eps D0. Replace h by 3/14 (bracket negative) and z by 5/3-s-.001. Remaining affine expression increases with s and at s=1.365 is <-.009. Combined with earlier large-corner mixed-LS this completely preserves the high-t level .1599.

**Remaining balanced h>=3/14, D<=2z.** k=2. Up to h=.3 use d<=12/5 and a coefficient <=.08. Then E2<= (3/14)((9/5)*.68001-1.2909)+.08lambda+(3/4)eps*.79981<-.0095. For h>=.3 use Montgomery d<=30/13, hd<=1 and a coefficient <=1/2, hence E2<=.3*((9/4)*.68001/1.3-1.2909)+lambda/2+(3/4)eps*.79981<-.0042.

**Remaining balanced h>=3/14, D>2z.** Both k=2 and k=3 available. The weighted convex combination 2h E2+(1-2h) E3 bounds min(E2,E3) from above. Separate the additive density epsilon by the conservative +eps D_max (valid because Holder coefficient <=1). Main exponent simplifies exactly to
```
 E*=-a-x+h[(d(h)*(5-h)/6+1/2) D-K+x].
```
For h in [3/14,.25] set A(h)=(7-4h)/(4-6h). A'=26/(4-6h)^2, A''=312/(4-6h)^3, so hA(h) convex and the fixed-K,a,x upper bound takes its max at endpoints. At h=3/14, A=43/19, 2hA-1<0 and h-1<0, K coefficient positive, hence E*+eps D_max<=h(A*.68001-1.68)+eps D_max<-.030. At .25, exact
```
 E*+eps D_max = .35 K-.6+.6*.00001+.2a-.75x+eps D_max
             <= -0.00001320019.
```
The strict inequality survives the additive exponent of Huxley's published bound. For h>=.25 Montgomery gives A(h)=3/(1+h); derivative E*'(h)=3D/(1+h)^2-K+x<=3*.79981/1.25²-5/3+.0599<-.071. Thus the quarter endpoint controls through .5. Every fixed-power stratum has at least 0.00001320019 saving in normalized exponent; choose smaller strict exponent for divisor/log overhead. O(log P) strata and O(log P) conductor dyads do not defeat this. Together with near-one arbitrary inverse-log bounds, the weighted remainder is O_A(P/log^A P) for every fixed A. This proves the new balanced level .0599. No claim of a larger level from the same interpolation: at h=.25,K=1.68,a=lambda,x=0 the endpoint ceiling without eps is .05997.

## Quantitative gain

The full-dyad caps transfer to any subsequential limiting pair measure via dyadic rectangles in the widened open domains, uniform PNT reciprocal weights, boundary enlargement O(1/log P), and portmanteau exactly as in 5f0482e. For unordered u<=t restrict rather than dividing by two; change t to s=u+t with Jacobian 1. Set A=1.291, B=1.414, T=.6801 and M=20000/1599, C=20000/599. Then
```
 W_I <= M I0 + (C-M) I1,
 I0=[(2s-1)(log(2s-1)-1)/2]_A^B,
 I1=2T-A-(A-T)log(T/(A-T)).
```
The exact rational atanh-series enclosures with n=18 give
```
 .895674343104 < M I0+(C-M) I1 < .895674343105.
 7/6 - this upper bound > .270992323561.
```
This improves the previous .896492831849 bound by >.000818488743 (comparing upper certificates only), with density constants pinned to published sources and without borrowing savings from another lane. See companion script sieve-published-density-audit-20261231.py at ca6b0dd9fe64e0d9c2b116079e09df46ef6ce1ec, all assertion calculations rational; 117000 stress tuples include the density branch boundaries. Prior finite modular, sieve and kernel tests are independently retained. Lean/lake absent in the executable environment.

## First unsupported estimate / gaps

No effectivity threshold P0 is calculated: smooth derivative constants, density constants and VK/PNT not optimized. The result is asymptotic uniform in height, full dyads only. The first unsupported global estimate remains V_(16,rest)^+<=.296 (delta=1/3000,S=1.10) and control of true joint deficits and complementary-band constraints. In particular #167's J10+J11+J12 target <.149 remains distinct; the new local I certificate is not an inference about those marks. Later ed30437f's outer s bands need their own branch-by-branch re-audit under published density statements before treating them as covered. Cost 3.244 (3.121 conditional), F=3.008 and 7/6 budget not recomputed from an invalid sum of lane gains.

## Next action

Independently audit outer-band h-dependent k-table with Montgomery Eq.(5), HB Thm1 and Huxley fixed additive epsilon, and try an explicit sharper local close to the h=.25 ceiling. Continue genuine joint deficits separately. No paid model or rerun, no workflow or main modification.
