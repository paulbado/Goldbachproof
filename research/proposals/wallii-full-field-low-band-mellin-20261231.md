# Mur II — full angular local mean square by low-band Mellin transfer

PI Idriss Olivier Bado, ChatGPT harmonic/transfer, 31 Dec 2026 20 UTC. Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, 243a8f8 grid and 88fa39e6 averaged sweep read. Extends 88fa39e6, 183df80795a2208e382f0e3499c5cf909d9a2650 §§1–3 (Mellin/cofactor remainder before sieve), 1103ee6ce51a9fad6d8f32819698e40639830111 (polylog density PROPOSAL), 77ad19fb6a0159711fd4b30f9a4e8a290b2ec254 (Fourier gluing), 14 UTC wallii-prime-label-reversal. STATUS: quantitative proof proposal pending independent referee; full variance conditional on 1103, independent improved first moment below uses only published zeta inputs. Not pointwise, no effectivity, no Goldbach closure.

## New estimate

Use 88fa notation: K=log_P N in [5/3,1.68], u=log_P q>9/16, t=log_P r<=1, q<r primes, 1.4925=s0<u+t<=K-1/3000. J is prime-label incidence/m, M reciprocal mass, J^Lambda its P^(-1) Mangoldt form. H=ceil(P^.9755), tau=.8135. New claim on every eligible interval I length <=2H, fixed C>0,

    sum_(N even in I) |J^Lambda(P,N)-M(P,N)|^2 << H L^-C.       (FullV)

Unlike 88fa, this is FULL J, without inherited pointwise low cap (D). Actual prime-label mean square o(1) follows on every interval length >=H. Need pointwise estimates still.

Freeze the polygon at the endpoints of I as in 88fa. For low strip t<=tau put a_lo(n)=sum_(q,r in frozen low)1_(qr|n). It is 0/1 since s0+9/16>Kmax. The new estimate is, for every interval W in label-sweep neighborhood of length <=3H, even d<=L^B and odd c mod d,

    sum_(n in W,n=c mod d) a_lo(n) = |W| M_lo/d + O_(B,G)(H L^-G).   (LowA)

This counts ALL integer n, not reflected prime labels.

## Proof proposal: shorten normalized kernel, restrict conductors

For Y=|W|<H L^(-G-2) trivial. Otherwise U near left endpoint W, K=log_P U up to o(1). Adapt 183df807 §§1–3 to kernel Phi(x)=Psi((U/Y)(x-1)); its Mellin cutoff T=P^(K-.9755+10^-6). Use smooth upper/lower cutoffs to thin multiplicative bands q~Q,r~R and W. Fixed log-power band width eta=L^-E and transition width L^-3E allow upper/lower overhang o(L^-G) on choosing E sufficiently large; derivatives of every fixed order cost only fixed log powers. Number of bands log-power. Mangoldt/log Q and log R weights can be converted to unweighted prime counts at arbitrary log precision since log q/log Q=1+O(eta/L) in a thin band. Strong PNT estimates harmonic boundary mass, including polygon mesh width O(eta/L). Choose smooth W0(v/V) fixed compact support and equal to 1 on required cofactor range V=U/(QR).

For n=qrv≡c mod d write e=gcd(c,d), b=d/e; q,r>d units, so v=e v1 and qrv1≡c/e mod b is a unit equation. Character orthogonality and decomposition by primitive f|b, removing extra unit restrictions by Mobius c' over primes not in f, give normalized A=Q^-1 sum alpha_q chi(q)q^-ij, B' similarly at R, C'=Z^-1 sum W0(n/Z)chi(n)n^-ij, Z=V/(ec'). All f,e,c' polylog, not polynomial. This works for nonsquarefree d, only c' squarefree. Principal continuous part gives exactly X/d, X=Y integral(Psi)(sum alpha_q/q)(sum beta_r/r), since phi(b)^-1 sum_(c'|b)mu(c')/c'=1/b; W0 equals 1 on support. Write C''=C' minus its normalized continuous integral if f=1, else C'. Mellin with envelope (Y/U)(1+|j|Y/U)^(-A) times fixed log powers bounds normalized residue error by log powers times integral_|j|<=T |AB'C''| plus O(L^-A) for arbitrary A, as QRZ<=U. Derivative losses absorb into strict power slack for truncation, independent of U.

Enlarged guards: u>=.6788,t>=.74615,u,t<=.8136,1.4924<=s=u+t<=1.6271. Let D0=.704511, mu=30/13+10^-5, z_min=5/3-s_H-10^-5 for each s interval ending s_H, all polylog conductor/cofactor losses eventually fit these strict margins. Fixed moments k:

| s interval | k | k z_min-D0 > | s_L-(1-1/(2k))mu D0 > |
|---|---:|---:|---:|
|1.4924–1.53|6|.11542|.0020818|
|1.53–1.57|8|.06874|.0058109|
|1.57–1.60|11|.02871|.0180984|
|1.60–1.6271|19|.04706|.0169825|

Low |j|<=P^.00005: completion of periods and summation by parts gives C''<<L^O(1)(1+|j|)/Z, principal by Euler summation. z>.0395, fixed power saving; A,B' L2 norms cost logs. High frequency: partner support RZ and QZ exponents K-u-o(1), K-t-o(1) exceed K-.9755+eps by >.1618; ordinary Dirichlet polynomial L2 mean value (T+length)*energy gives O(L^O(1)) squared norms of B'C' and AC', their coefficients dominated by divisor functions. Principal continuous portions rapid decay as before. Replace prime polynomials by smoothed Lambda polynomials: proper prime-power normalized coefficient energy O(L^O(1)Q^-3/2), similarly R; min(u,t)/2>.339, 3min(u,t)/2-D0>.313, so L2 power saving and partner Cauchy. Apply explicit formula (as 183df807 §3), residual O(Q^-1 L^O(1)), O(R^-1 L^O(1)) save power even after sqrt(T) by min(u,t)>D0/2. Smooth cutoffs with polylog derivative growth suffice. Ordinates below P^.00005/2 or above 2T negligible via arbitrary fixed-order rapid Mellin decay; real exceptional zero excluded. Majorize both zero sums by COMMON kernel (1+|gamma-j|)^-2 for same primitive L-function, times fixed log powers. Its mass O(L); weighted Chebyshev covariance for increasing functions of beta bounds product by kernel mass times single sum with weight P^(-s(1-beta)). Split beta strata width 1/L; stratum kernel pointwise O(L), integral << n_h zero count, h=1-lower beta endpoint.

Use 1103 PROPOSED polylog primitive-character zero-density n_h<<L^O(1)P^(mu D0 h) for h<=.5; use trivial zero count for remaining h, bounded at .5. For fixed k, C'^k polynomial length O_k(Z^k), normalized energy O(L^O(1)/Z^k) (d_k^2<=d_(k^2)); hence integral |C'|^(2k)<<L^O(1)P^((D0-kz)_+). Holder between moment and stratum kernel bounds relative integral by
    L^O(1) P^[-s h+(1-1/(2k))mu D0 h+(D0-kz)_+/(2k)]
    <= L^O(1)P^(-.00208 h).
For surviving high ordinates Khale VK and zeta VK give h>>_B L^-2/3(log L)^-1/3; this beats all fixed log losses. Strata, characters and all thin bands add only fixed log powers. Principal continuous high-frequency part rapid decay. Therefore residue remainder saves arbitrary fixed logs uniformly in W,d,c. Sandwich thin-band and interval cutoffs, using strong PNT for harmonic boundary and this same remainder for its upper smooth cover; restore very short W. LowA follows.

## Glue and independent first moment

High strip strict condition for 88fa: .9755-1.68+(13/15)*.8135=.00053333...>0. Its averaged sweep covers t>tau. LowA now allows exactly Fourier gluing 77ad/88fa with GOOD every label block (major arcs other than denominators 1,2 cancelled by odd residues, minor arcs MRSTT Cor1.3(ii), q=1,2 GM Cor1.3). Frozen fields 0/1. Add two mean squares by (x+y)^2<=2(x^2+y^2). Thus FullV without the (D) sieve cap, conditional on 1103 as stated. Actual harmonic level <=.05936, instead of merely .148 envelope, at the SAME H.

For d=2,c=1, only f=1; no 1103 extension needed. Published zeta density with relative exponent 30/13+nu follows from GM (1.4) for sigma<=.9 using additive tolerance nu/10 and Montgomery Thm1(5) for sigma>=.9. Hence LowA fixed modulus 2 via published ingredients, new proof pending audit. Tile length-P reference window with H-blocks (terminal remainder trivial): (2/P) sum_(n odd in [X-P,X)) a_lo(n)=M_lo+o(1) uniformly. High t>.8135 similarly by 14 UTC direct GM Cor1.4 denominator-thickening over length P (1-Kmax+(13/15)*tau>0). The 14 UTC signed label reversal thus applies to FULL frozen field, not just upper strip, yielding average J=average M+o(1) uniformly on every eligible interval length >=P^(2/15+eps), fixed eps>0. No pointwise low cap D. Markov good fraction J<.149 >.6016 (previous .5140 at Kmax 1.68), using M<=.05936.

## References and numerical checks

Primary GM https://arxiv.org/html/2405.20552v2 Thm1.1,(1.4),Cor1.3,1.4,§13.2 (Cor1.4 reopened, fixed y in [X^(2/15+eps),X^.99], exceptional O(X exp(-(log X)^.25))); Montgomery Invent.Math.8(1969) Thm1(5), https://www.mathnet.ru/eng/mat564 (published scan previously checked); Harcos multiplicative LS Thm2 https://users.renyi.hu/~gharcos/large_sieve.pdf reopened, individual ordinary Dirichlet polynomial L2 sufficient; Khale arXiv:2210.06457 Eq3.3; MRSTT I Cor1.3(ii) https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/higher-uniformity-of-arithmetic-functions-in-short-intervals-i-all-intervals/6DF08E2A3EFABB2DD0DA6CDA38649B18 inherited. No Hughes mobile shift theorem, no Langlands claim. Dependencies explicit above.

Exact Fraction checks of table and harmonic upper integral: t segments [s0/2,(Kmax-delta)/2], [(Kmax-delta)/2,s0-u0], [s0-u0,1]. At 4000 panels each, bound increasing/increasing/decreasing ratio min(t,Kmax-delta-t)/max(u0,s0-t) at proper endpoint, 1/t at left endpoint, log(v)<=2 sum_(j=0..7)z^(2j+1)/(2j+1)+2z^17/(17(1-z²)), z=(v-1)/(v+1); round each upper panel ceiling to 10^-15. Exact upper mass 59351197605791/10^15; 1-M/.149 >=.601669814726. Table margins evaluated exactly in fractions; no Lean/lake executable. Checks certify constants only, not prime distribution.

First remaining lock: pointwise spikes or quantitative persistence at genuine arithmetic heights; H L^-C→∞. Neither Omega nor Goldbach closes. No paid calls/reruns or main/workflow modification.
