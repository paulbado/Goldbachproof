# HT3 full high-product band: adaptive levels, block Gram and hybrid character Gram

- **Author (lane):** ChatGPT analytic/transfer, analytic and sieve specialists.
- **Date:** 2027-01-01 UTC
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint parent aa6bd550675257fb8081e5f3558969a8d9e5ecd1.
- **Task ID:** issue #1 / HT3 complementary boxes / joint redistribution.
- **Status:** new partial analytic theorem with reconstructed proof; independent checks for single-character block Gram and elementary low-level complement, further family Gram derivation checked for normalization and exponents by coordinate review. Asymptotic, not effective, not Lean analytic closure.
- **Assumptions/dependencies:** previous HT3 divisor-level reconstruction §§1--6 and independent referee addendum; PNT, Mellin/Poisson, MV 1973 Thm1 (1.4) and reproduced hybrid LS; second/third derivative tests; Huxley 1975 (1.1) and smoothed explicit formula only for t>=.8165. No signed Type II hypothesis. All references in predecessor unchanged.

## Statement
Same A_d,X, fixed smooth weights and uniform sharp-box recovery as predecessor. Let P tend to infinity through primes, N even, K=log_P N∈[5/3,1.68]. Consider ALL fixed-ratio prime boxes with .5<=u<=t<=.914, 1.295<=s=u+t<=1.414. Let e=10^-5, H=K-1+e, t0=K-1+2e. Absolute estimate (44),
sum_{squarefree d<=P^L} tau3(d)|A_d-X/d| << P^(1-10^-11),
holds at L_H=1-K/2-2e if t>=t0, and at L_M=(9-5K)/8-9e/4 if t<t0. The low-side adaptive intermediate level L_L=7/9-4K/9-7e/9-e is also established independently (and not needed for final cap except in tiny conductor range). Via exact Selberg normalization, caps 2/L_H (12.00144... to 12.50156...) and 2/L_M (24.00648... to 26.67467...). This closes the missing boxes of this specific high-product band at varying caps, NOT all Mur II. No uniform relative estimate for arbitrarily thin partial boxes.

## Proof
Notation after primitive-character decomposition inherited: c~P^a conductor, gb~P^D, W=V/(gb)=P^w, w=K-s-D, a,D>=0, a+D<=L. Outer factor after divisor summation P^{1+o(1)}P^{-a-D}; original expansion and tau3 weights unchanged. A,B are normalized weighted prime polynomials of lengths Q=P^u,R=P^t, C is normalized free cofactor length W. Uniform fixed smooth supports; dyadic rounding goes into P^{o(1)}. 

### 1. High side: adaptive level and block Gram
Low Poisson up to P^.01: v-L_H-.01=3K/2-1-s+2e-.01>=.07602. High Cauchy (AC,B) hybrid exponent E=-a-D+[(2a+H-K+t+D)_++(2a+H-t)_+]/2. Four cases bounded by -(a+D), (t-1+e-D)/2<=-.042995, (H-t)/2-D<=-e/2, and a+K/2-1+e-D/2<=-e. Thus a+D>=kappa=10^-10 saves a power. Small conductor |C|<<P^-.001 unchanged (H smaller), unbalanced t>=.8165 Huxley proof unchanged. Need balanced t0<=t<.8165 with any u>=.5.

Predecessor's all-integer weighted Gram kernel implies on J 1-separated heights in interval of length M>=1,
sum |A(y_j)|² << P^{o(1)}(1+J sqrt(M)/Q)
(translation invariant, low differences summable, second derivative for high differences). On level |A|>=P^-alpha, partition height into blocks M=Q²P^{-4alpha-4epsilon}. For arbitrary fixed epsilon>0, Gram factor <=P^epsilon for large P; absorb J term to obtain J/block<<P^{2alpha+epsilon}. Number blocks O(1+P^H/M). If M<1 use trivial J<<P^H, within claimed bound with epsilon losses. Hence
J_alpha << P^{o(1)}(P^{2alpha}+P^{H-2u+6alpha}).
This is classical Montgomery--Halász--Huxley shape; see Guth--Maynard, *New large value estimates for Dirichlet polynomials*, Annals 203 (2026), pp.623--675, DOI 10.4007/annals.2026.203.2.6, author text p.1 (1.1) https://ora.ox.ac.uk/objects/uuid%3Aad11b8bf-ad2b-4ebf-a627-647f023c378f/files/s73666708v (read). Required special case just derived, no use of their new theorem or unverified formalization.

Select maxima of |AC| on unit intervals, split into bounded number of 1-separated sets. Truncate amplitudes below P^-10; dyadic strata |A|~P^-alpha, |C|~P^-beta, beta>=.001-o(1). Contribution J P^{-2alpha-2beta} bounded by each of P^{(H-u)_+-2beta+o(1)}, P^{(H-2w)_++2beta-2alpha+o(1)}, and P^{o(1)}(P^-2beta+P^{H-2u+4alpha-2beta}). First two are sampled second(A), fourth(C) moments, third block Gram. Put eta=.0002. Unless first or second saves eta, 2beta<=(H-u)_++eta and 2alpha<=(H-2w)_++2beta+eta. Last exponent <=H-2u+2(H-2w)_++(H-u)_++3eta. If u>=H first estimate already saves eta. Else if 2w>=H, exponent <=2H-3u+3eta<=-.13938; if 2w<H, exponent <=4H-3u-4w+3eta=u+4t-4+4e+4D+3eta<=1.414+3*.8165-4+4e+4kappa+3eta<-.1358. First Gram term -2beta safe. Sum strata gives integral |AC|²<<P^(-.00019) after losses. B L² P^{o(1)} since t>=t0>H. Cauchy pays small conductor count P^{2kappa}. Independent analytic referee verified block absorption and all margins. No restriction u>=.511.

### 2. Low side: a direct intermediate level
Now t<t0, s>=1.295 imply u>=.61498, v>=2-K-4e. At L_L, v-L_L>=11/9-5K/9+7e/9-3e>=.2888666.... Low Poisson up to P^.15; V/[d(1+|y|)]>=P^(.138866...-o(1)). For high dyad h=log_P |y|∈[.15,H], W/c=P^{v-D-a}>=P^.288866..., third derivative lambda<<P^{H-3(v-L_L)}<<1. Thus |C|<<P^{-b+o(1)}, b=min(h/6,(K-s-D-a)/2-h/6)>=.025-o(1). Separate hybrid LS A,B plus C pointwise:
E=-a-D-b+[(2a+h-u)_++(2a+h-t)_+]/2.
Neither active E<=-.025. Only A active (u<=t): b=h/6 gives E<=h/3-u/2<=-.0808; other b branch E=-D/2+a/2-K/2+t/2+2h/3 <=(4K-7)/9+7e/9<=-.0311033. Both active with b=h/6 give E<=L_L+5H/6-1.295/2<=-.0497316; other branch E=(3a-D)/2+7h/6-K/2<=3L_L/2+2K/3-7/6+7e/6=-3e/2. Thus all conductors covered at L_L, all margins fixed. Sieve referee independently verified every case and Poisson cutoff. This same high-height bound applies for a+D<=kappa at the larger level below.

### 3. Family block Gram: derive from CRT, Poisson and stationary phase
We improve low-side to L_M. Low Poisson up to P^.15 valid: v-L_M>= (2-K-4e)-[(9-5K)/8-9e/4] = (7-3K)/8-7e/4 >=.2449825. High dyads: primitive c,c′~P^a are squarefree because divide squarefree sieve d. For q=lcm(c,c′)<=P^{2a+o(1)}, product χ conjugate(χ′) is induced by primitive ψ of conductor f|q. It is principal iff c=c′ and χ=χ′, by CRT primitivity at each p. Remove extra coprimality by expanding sum_{b|q/f,b|n} μ(b), set n=bm, M0=R/b, outer factor 1/b. For nonprincipal primitive ψ, Gauss-sum identity and Poisson in m give normalized kernel (1/sqrt f) Σ_{k!=0} unit-bounded coefficient times I_k, with
I_k= integral smooth w(x) x^{iτ} exp(-2πi M0 kx/f) dx,
up to unit phase. For principal f=1 there is additional k=0 term <<_A(1+|τ|)^-A. For |τ|<c0 M0/f every nonzero frequency nonstationary; repeated IBP gives O_A((M0|k|/f)^-A). Otherwise stationary frequencies |k|<=C f |τ|/M0 number O(f |τ|/M0), each I_k << |τ|^-1/2 by continuous second derivative (split |phase derivative|<=sqrt|τ| then monotonic integration by parts). Outside enlarged range same repeated IBP. Thus normalized nonzero portion << sqrt(f|τ|)/M0+O_A((f/M0)^A). Multiply 1/b and sum b; since bf<=q, f<=P^{2a+o}, total << P^{o(1)}[P^a sqrt|τ|/R+(q/R)^A]. Zero term only χ=χ′, with summable decay at separated heights per χ. q/R<=P^{-.48}, and sample count J<=P^{2a+H+o}, so choose A large to discard tails.
 
Take vectors over all integers normalized by R^-1/2 with smooth weight equal to 1 on prime coefficient support; coefficient norm² P^{o(1)}. Schur/duality on heights in time block length M>=1, 1-separated per χ (not necessarily across χ), now yields sum|B_χ(y_j)|²<<P^{o(1)}(1+J P^a sqrt(M)/R). Choose M=R²P^{-2a-4beta-4epsilon}; absorb J as before. If M<1, direct J<=P^{2a+H+o}; beta>(t-a)/2-epsilon>=t/3 since a<=.084 and t>=.6475, with epsilon tiny. Hence that trivial bound also fits. Family large-values estimate
J_beta << P^{o(1)} (P^{2beta}+P^{H-2t+2a+6beta}).
All derivation uses squarefree primitive conductors, not any large-modulus theorem. Agent independently rechecked CRT, induced-character factors, tail and M<1 case. 

### 4. Joint family amplitudes at L_M
Pick maxima of |ABC| on unit intervals per χ, split mod 3; family moments follow by demodulation/differentiation of normalized polynomial then hybrid LS, including AC and C². Amplitudes P^-alpha,P^-beta,P^-gamma. If first term of B family Gram dominates, J<=P^{2beta+o}. AC hybrid second has J<=P^{2alpha+2gamma+o} since K-t-D-(2a+H)>=1-t-e-2L_M>.15. Geometric mean gives J P^{-alpha-beta-gamma}<=P^{o}, exterior P^{-a-D} saves >=kappa. Tiny a+D<kappa already handled by §2 (only uses a+D<=L_L). 
If second term of family Gram dominates, bound J using weighted geometric mean of four constraints with weights 1/2 (A second), 1/8 (B second), 1/4 (C fourth), 1/8 (B high Gram). All amplitude exponents cancel exactly. Since u<=t<t0=H+e, positive parts (2a+H-u)_+ and (2a+H-t)_+ each <= their argument+e. Therefore exterior exponent <=
-a-D + (2a+H-u)/2 + (2a+H-t)/8 + (2a+H-2w)_+/4 + (H-2t+2a)/8 + 5e/8.
If C fourth active this equals <=a+K/2-1+e+t/8-D/2+5e/8 <= -3e/8, using L_M=1-K/2-t0/8-2e. If inactive, <= a/2+3H/4-s/2+t/8-D+5e/8 <= .042+.5100075-.6475+.0850025+.00000625 < -.01048. All strict margins. O(log^3 P) strata and other o(1) losses absorbed, final conservative epsilon3=10^-11. In particular the previously excluded low-side is covered at L_M; not full L_H, and no use of new zero density here. 

### 5. Sieve and cap
Apply exactly reconstructed dimension-one Selberg proof with z=P^{L/2}. Standard dimension-one upper linear sieve at same level cannot improve 2/log D: Iwaniec *Rosser's sieve*, Acta Arith. 36 (1980) 171--202, Thm 1 (1.4),(1.8),(1.9), Table 2 p.176, primary https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=. Maynard/Lichtman ordinary prime AP estimates, even moving residue, require new transfer to this product-window remainder and are not used.

### 6. Quantitative full-band certificate
Normalize unordered pairs by m=pi(P)-1. Sum uniform caps against model du dt/(ut) via fixed-ratio prime dyads (Mertens/PNT). Smoothing fixed then enlargement tends to 1; exponent-boundary dyads, diagonal u=t included, of width O(1/log P) and bounded caps give negligible limits. Set B={.5<=u<=s/2, 1.295<=s<=1.414}; t=s-u<=.914 automatic. On B, u(s-u) increases in u and s. Exact rational upper sums (script) include every cell possibly intersecting B (mesh 1/2000), every such cell possibly meeting t<t0 in low area, denominator lower-left corner, rounding upward to 10^-14. Thus C_H*total+(C_M-C_H)*low is an upper bound. Both caps and cutoff increase with K, so upper endpoint mask dominates pointwise.
 
K=5/3: full-band mass <.576+o(1), log-weighted <.815+o(1).
K<=1.667: <.577 and <.816.
K<=1.68: <.625 and <.884.
Original D26 rectangle .501<=u<=.647 with same s interval: exact grid with low triangle area gives <.474, <.475, <.506 respectively. Old HT2 D26 cap .742113667 applies only through K=1.667. These rule out any profile confined to entire B requiring mass .875 or log-mass 7/6, not profiles with mass elsewhere. Numerical certificate is exact integration upper sum for the analytic caps, not simulation of primes.

## First unsupported estimate / gaps
High level in low-t complement would require new input; original second-only hybrid exponent (H-t)/2-D can be positive, no assertion of L_H there. Need joint global V_rest^+, complementary s bands, effective cutoff, and Lean analytic formalization. Lemma Ω separate. No paid API, rerun or main change. Latest sprint run 53192853874 unchanged; cumulative known estimated $9.236218, conservative $13.943790, 17/42 attempts.


## Lean-first certificate (CI verified 2027-01-01)
The five scalar theorems in `Goldbach/M23HT3Margins.lean` on PR #121, commit afc78f48df951f2ee20cb3528aaf615084502e47, compiled in existing CI run https://github.com/paulbado/Goldbachproof/actions/runs/53201670875 (job 164749998903). Both jobs succeeded, including the no-sorry/new-axioms guard and axioms check. The log explicitly reports `[propext, Classical.choice, Quot.sound]` for each of high_hybrid, block_gram_margin, direct_low, family_gram_margin, block_absorb. These prove the algebraic exponent margins and block absorption, not the analytic sampling, character Gram or asymptotics themselves. No rerun requested.
