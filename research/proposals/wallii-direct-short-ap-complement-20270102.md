# Direct short-modulus ordinary AP complement and local true-pair law

- **Author/lane:** ChatGPT analytical/sieve specialist (analytic_next), coordinator independent check of exponents, Huxley input, Mellin and Gram normalization.
- **Date:** 2027-01-02 UTC.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint bf78d05a51cc1a0104c22cb758356b5ed4adbff2; clipping/BV source a09d78da9426a62b25f0212d32ae35d73a8247c4. Complements earlier HT3 notes, not assuming their large-divisor-level assertion.
- **New candidate result:** full joint local true-prime pair measure, R(P,N)<.222 outside log-sparse exceptions of every P-block. This is a paper proof subject to further independent analytic review; not kernel-certified or pointwise.
- **First remaining lock:** eliminate exceptional endpoints by uniform signed prime convolution or a different deterministic arithmetic deficit; prove analytic chain in Lean and obtain effective P0. No finite-to-infinite leap.

Status: candidate unconditional classical proof of ordinary small-modulus AP law, plus local almost-everywhere true-prime transfer using the already proved reciprocal low sector. It does not assume HT3 large-divisor-level law (44). Several classical estimates are reconstructed below; standard smoothed explicit formula, unit-height zero count and second derivative inequality are named inputs, not re-proved in full or Lean-formalized. Primary Huxley statement checked directly. No pointwise true-prime closure.

## 1. Statement and exact domain

Let P→∞ through primes, N even, P^(5/3)≤N≤P^1.68, K=log_P N. Let xi>0 sufficiently small fixed, delta=1/6000, e=min(xi/4,10^-6), H=K−1+e. The ordered prime box q∼Q=P^u,r∼R=P^t, .5≤u≤t≤1−xi, s=u+t in [1.24,K−delta], V=N/(QR)=P^(K−s). Fixed smooth compact nonnegative weights w_Q(q/Q),w_R(r/R),w_V(v_int/V), W_0((N−qrv_int)/P); w_V=1 throughout required positive support (compact fixed interval), W_0 smooth near [0,1]. Allow polylog-varying derivative seminorms. For any fixed A and d≤(log P)^A, b mod d, weighted ordinary AP count

A_(d,b)=Σ_{q,r prime, v_int≥1, qrv_int≡N−b (mod d)}
 log q log r w_Q(q/Q)w_R(r/R)w_V(v_int/V)W_0((N−qrv_int)/P)

equals X/d+O(P^(1−epsilon)), X=P(∫W_0) (Σ_q log q w_Q/q)(Σ_r log r w_R/r), epsilon>0 fixed once xi,delta and smoothing derivative data fixed. This is uniform in every N, b,d and boxes obeying domain, including o(1/log P) boundary perturbations because strict margins below. No coprimality hypothesis between b and d.

## 2. Mellin and short congruence reduction

F_N(x)=W_0((N−x)/P) on x>0, Mellin transform with x^(-iy) and dx/x. By integration by parts and rescaled support,
|Fhat_N(y)|≪_M (log P)^O(M) (P/N)(1+|y|P/N)^−M.
Tail |y|>P^H costs arbitrary power (T P/N=P^e); e fixed positive, choose M large. Only need |Fhat|≪P/N times polylog for |y|≤T=P^H.

tau=1/20000. At |y|≤P^tau both q,r>d, so v_int≡(N−b)(qr)^−1 (mod d). Poisson on this progression gives smooth integral/d with error
O_M((log P)^O(M)(V/d)(d(1+|y|)/V)^M);
derivatives of v^iy contribute (1+|y|)/V, nonzero frequencies integrate M times. Since V≥P^delta and tau<delta, arbitrary power saving after summing q,r and integrating. The continuous v integral decays rapidly beyond P^tau by IBP. Extend it to all y, invert Mellin, substitute ell=N−qrv, use w_V=1, gives X/d exactly.

At P^tau≤|y|≤T, g=gcd(N−b,d), f=d/g, v_int=g n, W=V/g=P^w, w=K−s−o(1). Then f coprime to (N−b)/g. Orthogonality on units mod f:
qr n≡(N−b)/g (mod f).
Normalize A_χ=Q^-1Σ_q log q w_Q(q/Q) χ(q)q^{iy}, B similarly length R, C_χ=W^-1Σ_n w_V(n/W)χ(n)n^{iy}. No need primitive decomposition of C; split short modulus f residue classes. χ imprimitive agrees with its primitive χ* on both q,r because q,r>d. Outer coefficient after multiplying lengths and Mellin bound is O(P/(g φ(f)) times polylog for each χ. Therefore per-character power saving of integral ∫|A B C| suffices, with no large-modulus divisor sum. All characters, all residues uniform.

## 3. Integer polynomial sup bound

For length M and log-phase f with r-th derivative of fixed sign and comparable to Y/M^r, 1≤Y≤M^r, define a_r=2^(-(r−2)). Then for any subinterval
|Σ e(f(n))|/M ≪_r (Y^(1/r)/M)^a_r +Y^(−a_r/r).
r=2 classical second derivative. For induction take J≈M Y^(-1/r), between 1 and M. If J=O(1) first bound is trivial; intervals shorter than J bounded trivially by J/M. Else vdC differencing yields normalized square O(1/J + J^-1Σ_{j≤J}|S_j|/M), difference phase derivative order r−1 comparable to (Yj/M)/M^(r−1) by derivative integration along lag j (same sign). Y_j=Yj/M≤Y^((r−1)/r)≤M^(r−1); for Y_j<1 use trivial bound ≤Y_j^-a_(r−1)/(r−1). Inductive first term ≤(Y^(1/r)/M)^a_(r−1); average second ≪(YJ/M)^(-a_(r−1)/(r−1))≈Y^(-a_(r−1)/r), summing power j^-b with b<1. 1/J bounded by first term; square root proves formula. Constants depend on r and derivative comparability, fixed.

For C split f residue classes into n=a+fj. Progression length M≈W/f=P^(w−o(1))≥P^(delta−o(1)); phase y log n/(2π) satisfies derivative assumptions with Y=|y|. With r=8192, a_r=2^-8190, beta=tau a_r/(2r), H/r<.00008301<delta, so first term saves much more than beta and second saves at least 2beta. Partial summation accommodates compact smooth weights, polylog derivative losses harmless. Summing classes and dividing W proves |C|≪P^(−beta) for P^tau≤|y|≤T, all χ. On t<H, stronger r=3 with h=log_P |y| gives |C|≪P^(−b0+o(1)), b0=min(h/6,w/2−h/6), because w≥K−2H−o≥.319998−o.

## 4. Basic sampled and continuous mean squares, t<H complement

For normalized polynomial F=X^-1 Σ_{n∼X} a_n n^{iy}, |a_n|≤P^o, mean square on |y|≤U is ≪P^o(1+U/X). Direct expansion: off-diagonal integral ≤O(X/|m−n|), apply 2|a_m a_n|≤|a_m|²+|a_n|² and sum reciprocal gaps O(log X). Demodulate by X^(-iy); derivative multiplies coefficients by bounded log(n/X), same estimate. For 1-separated y_j integrate the fundamental theorem of calculus for |F|² over disjoint intervals of length .5 around points; sample sum bounded by integral (|F|²+|F'||F|), then Cauchy. Applies to AC or C², since normalized convolution coefficients remain divisor-bounded (max divisor counts P^o), support lengths QW,W² respectively.

For t<H, split log-height dyads h∈[tau,H]. C sup bound b0 and A,B usual second moments give exponent
E=−b0 + [(h−u)_++(h−t)_+]/2.
If both active and b0=h/6, E≤5H/6−1.24/2≤−.0533325; if both active and b0=w/2−h/6, E≤7H/6−K/2+o≤−.0466655. Only A active (u≤t), h/6 branch E≤H/3−u/2≤H/3−(1.24−H)/2≤−.0533325, other branch E≤2H/3−K/2+t/2+o≤−.0466655. Neither active saves b0≥min(tau/6,.04666)>0. Finitely small margins absorb all P^o. Thus high integral saves power on this entire complement, including gap 1.24–1.295; no HT3 hypothesis.

## 5. AC block Gram, H≤t<.8165

Fix χ. Choose fixed smooth ambient ω≥0 equal 1 on compact support of a_n for A; vectors v_j(n)=Q^(-1/2) sqrt(ω(n/Q)) n^(-iy_j), coefficient vector Q^(-1/2) a_n/sqrt(ω) where a_n≠0 (0 otherwise), squared norm P^o. The Gram kernel is K(λ)=Q^-1 Σ_n ω(n/Q)n^{iλ}. For |λ|≤c0Q with c0 sufficiently small depending only on lower endpoint of ω support, Poisson in n: zero frequency ≪_M (1+|λ|)^−M by IBP; each nonzero mode phase λ log x−2πkQx on fixed scaled support has derivative ≥π|k|Q, all higher derivatives O_j(Q), so repeated IBP gives O_M((Q|k|)^−M). Sum O(Q^-M). For |λ|>c0Q second derivative ≍|λ|/Q² and partial summation give K≪sqrt(|λ|)/Q+1/sqrt(|λ|)≪sqrt(|λ|)/Q.

For J sample points 1-separated in a block length M≥1, Gram absolute row sum O(1+J sqrt(M)/Q+JQ^-A), last negligible for A large because J≤O(T+1). Schur and duality:
Σ_j|A(y_j)|²≪P^o(1+J sqrt(M)/Q).
On level |A(y_j)|≥P^-alpha choose time blocks M=Q²P^(-4alpha−4theta) where theta>0 tends to 0 sufficiently slowly (all polylog losses absorbed e.g. theta=(log P)^(-1/2) for fixed weights). If M≥1, J P^-2alpha≪P^theta(1+J P^(-2alpha−2theta)); absorb J-term to get J/block≪P^(2alpha+theta). #blocks O(1+P^(H−2u+4alpha+4theta)). If M<1, alpha>u/2−theta, so H−2u+6alpha>H for large P; trivial J≤O(T) fits. Thus uniform separated large-values bound:
J_alpha≪P^o(P^(2alpha)+P^(H−2u+6alpha)).
Here negative alpha as small as −o(1) allowed, since trivial A sup P^o.

Sample maxima of |AC| on unit intervals in high-height domain, group index mod 3 for separation. Trim if either amplitude <P^-10 (negligible), dyadic P^-alpha and P^-gamma strata O(log²P). C sup gives gamma≥beta−o. For each stratum contribution to ∫|AC|² bounded by each of
P^((H−u)_+−2gamma+o),
P^((H−2w)_++2gamma−2alpha+o),
P^o(P^(-2gamma)+P^(H−2u+4alpha−2gamma)).
These follow A sampled second, C sampled fourth (C²), and Gram large values, respectively. Put eta=beta/10. Unless first or second exponent saves eta, then 2gamma≤(H−u)_++eta, 2alpha≤(H−2w)_++2gamma+eta, hence last exponent ≤H−2u+2(H−2w)_++(H−u)_++3eta. If u≥H first estimate saves ≥2beta. Otherwise when 2w≥H this is ≤2H−3u+3eta≤−.139998+3eta. If 2w<H then ≤4H−3u−4w+3eta=u+4t−4+4e+3eta+o ≤.680001+3.266−4+.000004+3eta+o<−.05399. Therefore ∫|AC|²≪P^(-eta+o); B mean square≪P^o since t≥H. Cauchy gives desired high integral saving.

## 6. Unbalanced t≥.8165

Primary source Huxley, Large values of Dirichlet polynomials III, Acta Arith.26 (1975), p.435 Eq.(1.1), author scan https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf#page=1 retrieved: for 1/2≤sigma≤1,
Σ_{q≤Q, q0|q} Σ_{χ mod q}^{*} N(sigma,T,χ) ≪_eps (Q²T/q0)^{12(1−sigma)/5+eps}.
Take Q=q0=c the fixed primitive conductor of χ* (includes c=1 principal zeta); nonnegative count implies individual bound (cT)^{(12/5)(1−sigma)+eps}. For c≤(log P)^A, T=P^H, this is ≤P^{(12/5)H(1−sigma)+H eps+o(1)}, uniform in each such χ*, no exceptional zero omission. The Eq.(1.1) source says lower sigma range follows from Theorem 12.1 of [6]; source p.437 proof remark accessed separately. Count convention for positive vs absolute heights immaterial using conjugation and doubling (uniform both chars).

Replace B by Λ weighted prime and prime powers with χ*, error O(R^-1/2(log P)^C) pointwise. Smoothed explicit formula: write
1/(2πi R)∫_{Re z=2} −(L'/L)(z,χ*) R^{z+iy} w̃(z+iy) dz,
w̃(z)=∫ w_R(x)x^{z−1}dx. Shift to Re z=−1/2 along contours avoiding zeros; functional equation bounds log derivative on reflected line by O(log(c(2+|Im z|))), the gamma factors likewise. W̃ decays O_M((log P)^C (1+|Im z|)^−M) on fixed real range. Residual integral O(R^-3/2 polylog); possible zero at 0 contributes O(R^-1(1+|y|)^−M polylog); principal pole rapidly decays on |y|≥P^tau. This standard explicit formula uses no RH. Nontrivial zero term modulus ≤R^{β_ρ−1} times rapidly decaying kernel in γ_ρ+y. Classical unit-height zero count O(log(c(2+|γ|))) gives weighted kernel sum ≪polylog uniformly |y|≤T. Then Cauchy sum over zeros and integrate over y: far zeros δ_ρ=1−β_ρ≥δ0=beta/10 give L² norm squared ≪P^o sum_{|γ|≤2T,δ≥δ0} R^-2δ plus rapidly decaying remote tail (choose Mellin decay order >100). Explicit formula contour and unit-height zero count are standard named inputs; previous HT3 appendix gave detailed same contour and no new estimate is assumed here.

For β_ρ<.5 use total count O(T log(cT)) and weight ≤R^-1, saving P^{H−t+o}. For .5≤β_ρ≤1−δ0, Stieltjes summation against F(x)=#zeros with δ≤x gives upper (lower boundary nonpositive dropped)
R^-1 F(.5)+2 log R ∫_{δ0}^{.5} R^-2x F(x) dx.
By Huxley fixed conductor, 2t−(12/5)H ≥ .0009976. Choose eps_H=beta/10^7; far squared integral ≪ P^(-.00009 beta+o), since gap*δ0−H eps_H>.00009 beta. Prime-power error square costs P^{H−t+o}; poles/contour/remote costs negligible. Near zeros δ<δ0 have count ≤P^{(12/5)H δ0+H eps_H+o}<P^{.164 beta+o}, each kernel L¹≪polylog. C sup P^-beta, A trivial P^o ⇒ near integral saves .836 beta. AC mean square ≪P^o because length QW=P^(K−t−o)≥P^(K−1+xi−o)>T. Cauchy far gives saving .000045 beta−o. Uniform per character and small d. Pick global epsilon min of all strict margins e.g. beta/10^6, after o(1), with Mellin tail sufficiently high order depending on xi. This proves the stated AP estimate.

## 7. Sharp-box recovery, local true primes

All estimates explicitly use only finite derivative seminorms and support controls. For any desired fixed log-power M0 choose multiplicative partition q,r ratio 1+gamma, gamma=(log P)^−M0; number intervals O((log P)^(M0+1)). Smooth each interval using transition width gamma² in rescaled q/Q and r/R, derivative seminorms polylog; W0 approximates [0,1] with transition gamma. Poisson/Mellin/partial summation costs polylog, absorbed by strict power margins. For fixed polygon D in exponent plane choose lower interior rectangles and upper all intersecting rectangles; PNT with arbitrary log remainder gives harmonic mass of boundary rectangles O(gamma) (thickness O(gamma/log P) in exponent plane), and total smoothing transitions O(gamma) because number intervals × relative width gamma²/log P = O(gamma). PNT remainder exponent chosen to beat the polynomial count. Prime logarithm weights are removed by dividing by log Q log R; on each multiplicative box relative error O(gamma/log P), and same for harmonic main. q=r diagonal costs O(P^.84) (q²>P ⇒ each q at most one integer ell, q²≤N), even without log factors. Thus ordinary integer-label AP count for region D is P H_D,P/d + O(P/(d(log P)^M0)+P^(1−epsilon/2)), for every residue d≤log^A, with M0 arbitrarily fixed, by making partition fine enough.

Combine with low sector s≤1.24 in bf78d05 local reciprocal proof. Signed Ramanujan and Fourier L² replacement there now apply to full D=.5≤u≤t≤1−xi, s≤k−delta for fixed k∈[5/3,1.68]. Pointwise ordinary AP law holds whenever N≥P^k. For arbitrary consecutive block I length B≥P, define F_D(n)=Σ_{q<r,(u,t)∈D}1_{qr|n} on I−[1,P], else 0; F_D≤3 because n<P². For d0≤log^A define nu=1_[1,P] Σ μ(d0)c_d0(n)/φ(d0); signed AP errors sum ≤log^A times above, choose M0≫A. Main cancellation d0>1. Prime Fourier replacement as previous gives sup norm discrepancy O(P/log^(A/2)), hence Plancherel exceptional count O_eps(B/log^A), for each fixed D. Converting Λ to true primes uses PNT as before.

Moving K: take finite grid k_j=5/3+j/6000 of lower endpoints (81 values including 1.68), choose D_j with s≤k_j−delta; for each apply Fourier replacement over original whole B, then restrict estimate to N with K∈[k_j,k_j+1/6000]. Even if intersected slices B_j<P, original B avoids small-block loss. Union finite J, still O_eps(B/log^A). Missing top pairs s>k_j−delta force exact doubles (triple pair s≤K−.5≤1.18), full product has cofactor v≤P^(K−k_j+delta)≤P^(1/3000); canonical cofactor switch upper B(1/3000)=2log(1/(1−2/3000))<.001334 for normalized count. Pointwise terminal t>1−xi use established marginal O(xi)+o (pair factor count ≤3), choose xi small enough for cap .01. Alternatively explicit two-root terminal bound in wallii-effective-two-root-20270101.md §4 extends U from 9/16 to .5 with unchanged asymptotic coefficient (all q≥P^.5, q-factor singular multiplier→1, reciprocal prime endpoint error O(L^-2) still), xi=.00002 gives numerical cap 2/.15998²*.00002 log(.68002/.5)=.00048061094<.000482. Finite thresholds not relied upon. Pair harmonic law H_D≤H_2(1.68)<.209756667: half the full square has mass .5(log2)^2<.240818, while removing the unordered top triangle a=1−u,b=1−t,a+b<.32 removes at least .32²/4+.32³/6=.031061333..., from density 1/((1−a)(1−b))≥1+a+b; even generic half log2²<.241 suffices. With fixed epsilon=.0001 and xi terminal cap .01, true total pair count and hence R(P,N) <.222 for all but O_A(B/log^A) endpoints in every prescribed block length B≥P. Under explicit terminal extension, <.212. Invokes inherited canonical BV and marginal terminal estimate (not HT3) for missing strips. Previous row gate R≤.30697 gives high-mass criterion there, not pointwise; no Goldbach or full Omega closure. The optional .212 estimate requires separate verification of the explicit two-root terminal extension and is not counted as established. First unsupported arithmetic input remains elimination of every exceptional target (and formal analytic proof). No paid calls or repo writes.

## 8. Simpler local high-mass implication (not a substitute for joint law or pointwise bound)
The coordinator/analytic specialist notes that the high-mass conclusion alone does not require this heavier pair theorem. Fix xi>0, use F(n)=sum_{sqrt(P)<q≤P^(1−xi),q prime} log_P q 1_{q|n} on I−[1,P]. F≤3. For each q, d≤log^A P coprime to q, ordinary ell AP count equals P/(dq)+O(1); sum with weights ≤1 gives total error O(P^(1−xi)). Ramanujan replacement and local Plancherel as above proves mean truncated T=.5−xi+o(1) outside log-sparse exceptions in every B≥P (fixed tolerance). Terminal marginal O(xi)+o uniform from a09d78da §2. Choosing xi small after fixing tolerance yields mean T arbitrarily close to .5 for locally typical N, with much larger margin than the sufficient .30697 row-count gate. This elementary route may duplicate earlier first-moment observations; the genuine new target of Sections 1–7 is the joint pair law, not merely high-mass almost-everywhere. Neither route excludes an isolated bad height.
