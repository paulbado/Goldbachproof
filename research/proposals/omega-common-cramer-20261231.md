# Ω — joint real-cutoff and band density-one theorem on short height windows

- **Author (lane):** ChatGPT analytic coordinator, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 19 UTC.
- **Base/source commits:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint d4b623b7c8edbeaacf474c533542b0cccb97ab25; #121 185e49e42e934fd1b166250ec820a0c9cc2f3062.
- **Task ID:** issue #1, weighted Ω, common cutoff set.
- **Status:** new proof proposal from published inputs; independent referee pending. Neither pointwise nor effective Ω or Goldbach.
- **Assumptions:** MRSTT Higher uniformity II, Invent Math 2026 DOI 10.1007/s00222-026-01408-6, [primary PDF](https://arxiv.org/pdf/2411.05770), (1.1), Thm1.1(ii) pp.2–4; Tao–Teräväinen JEMS 27 (2025) [Lemma 5.1 p.1338](https://content.ems.press/assets/public/full-texts/serials/jems/27/4/13625437/online/10.4171-jems-1404.pdf#page=18); Montgomery–Vaughan Mathematika 20 (1973) [Thm2 Eq.(1.12) p.121](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Mertens/PNT, CRT, Parseval. All theorem statements checked in primary text; no Hughes, F, Iwaniec, (D) or character GM extension.
- **Dependencies:** d4b623b fixed P Cramér proof, rederived with stronger tail choice and enlarged range.

## Statement
Fix 0<epsilon<=1/3 and sigma>1/5. X→∞; every integer interval I inside [X,2X] length >=X^sigma, E=I intersect 2Z. Let real P∈[X^(1/(2-epsilon)),(2X)^(3/5)], theta∈[.5,1], T=log X,
    R_theta(P,N)=sum_{sqrt P<q<=P^theta prime} log q * #{odd prime ell<=P:q|(N-ell)},
    F=R_theta/P.
Uniformly in I,
    |E|^-1 sum_{N in E} sup_{P,theta}|F(P,theta,N)-(theta-.5)|²
         = O(T^(-3/10)(log T)^2). (A)
For any fixed h>0 the sharper exceptional fraction is
    |E|^-1 #{N in E:sup_{P,theta}|F-(theta-.5)|>h}
         = O_h(T^(-3/5)(log T)^2). (B)
Thus for N-dependent admissible P, N^(1/(2-eps))<=P<=N^.6, theta=1, K=log_P N>=5/3, fixed eta<2/3, weighted Ω target R_1/P<=K-.5-eta holds simultaneously outside (B), h=(2/3-eta)/2. No pointwise result.

## Proof
1. Choose 1/3<rho<min(1,5sigma/3), L=log P, H=ceil(P^rho)=o(X^sigma), P=o(X). On 1<=n<=2X put a_theta(n)=L^-1 sum_{sqrt P<q<=P^theta}log q 1_{q|n}, else zero. Product of distinct factors divides n, hence a<=3 by log(2X)/L<=2+o(1). This works even for P grid slightly beyond upper endpoint and all N∈[X,2X], not requiring eligibility at every grid point. Real P allowed (integer labels). Replace F by P^-1 sum Lambda(ell)a(N-ell) with O(log L/L) uniformly, by discarding ell<=P/L³ trivially, above that difference log P-log ell<=3log L, PNT, prime powers O(P^-1/2 L²).
2. Dyads (Y,2Y], Y=P/2^j>=P/L³, j>=1. Set R_Y=exp((log Y)^.1), W_Y=prod_{p<R_Y}p, b_Y=W_Y/phi(W_Y)*1_{gcd(ell,W_Y)=1}. b piecewise, zero on prefix <2P/L³, b<=C L^.1. MRSTT II Thm1.1(ii) circle degree one bounds sup_alpha |sum_{x<ell<=x+H}(Lambda-b_Y)(ell)e(alpha ell)|<=H log^-A Y except starts measure O_A(Y log^-A Y). H in [Y^(1/3+eps'),Y^(1-eps')] for small fixed eps'; integer H gives bad integer starts O(Y L^-A+1). Choose grid offset mod H with O(Y L^-A/H+1) bad blocks, <=2H boundary labels. Discarded bad/boundary/prefix costs O(L^(1-A)+HL log L/P+L^-2) pointwise. For good block V set D=(Lambda-b_Y)1_V/H. For height window length H to 2H truncate a to [min I-max V,max I-min V], l² norm²<=9(3H+2). Convolution agrees on I; Parseval <=O(H L^-2A); Jensen weighted H/P sum<=1. A=4 gives total l² squared O(H L^-4) for replacement Lambda by b. Exceptional LABEL starts, not height starts; uniform in theta.
3. **New model split:** Q=P exp(-10 L^.1 log L), D_s=floor(exp(5 L^.1 log L)). Eventually sqrt P<Q<P and q>R_Y. For sqrt P<q<=min(Q,P^theta), progression ell=N mod q on dyad has exact d-divisibility count Y/(qd)+r_d, |r_d|<=1 for d|W_Y, d<=D_s (CRT even when q|N). Apply Tao–Teräväinen Lemma 5.1 with g(d)=1/d, dimension one by Mertens and absolute K, D_s>=R_Y^4, s=log D_s/log R_Y>=4log L. Relative error O(exp(9-s)K^10) and summed rounding O(D_s); after normalization
    sum_{ell∈(Y,2Y],ell=N mod q}b_Y(ell)=(Y/q)(1+O(L^-4))+O(D_s L^.1).
Summing weights log q/(PL), rounding O(D_s L^.1 log L Q/(PL)) is smaller than any log power; main (sum_Y Y/P)L^-1 sum_{sqrt P<q<=min(Q,P^theta)}log q/q differs from theta-.5 by O(L^(-.9) log L+L^-1), by weighted Mertens. For Q<q<=P^theta count <=P/q+1 labels over WHOLE label range; b<=C L^.1 gives upper O(L^(-.9)[sum_{Q<q<=P}log q/q+P^-1 sum_{q<=P}log q])=O(L^(-.8)log L), since log(P/Q)=10 L^.1 log L. This is positive MODEL estimate, not an individual actual prime bound. Squared triangle inequality and partition I into lengths H to 2H, even cardinality >=(H-1)/2, yields
    mean_E |F-(theta-.5)|²=O(T^(-8/5)(log T)^2) uniformly for fixed P,theta. (C)
4. **Joint grid interpolation.** delta=T^(-3/20). Geometric P-grid ratio 1+delta from P_min to first radius >=P_max; O(T/delta) points, last <=(1+delta)P_max. Theta grid mesh<=delta includes endpoints .5,1: O(1/delta) points. For adjacent A,B=(1+delta)A, P∈[A,B], theta bracketed u<=theta<=v, the label and upper-q cutoffs are monotone, but lower threshold moves. Only lost/extra marks in sqrt A<q<=sqrt B. Their unnormalized weight <= D(A,B)=sum_{sqrt A<q<=sqrt B}log q(B/q+1) by integer progression count. MV Eq.(1.12) gives #q<=2y/log y, y=sqrt B-sqrt A>1. For large X log(sqrt B)/log y<=2, y/sqrt A<=delta/2, 1/sqrt A+1/B<=2/sqrt A. Hence D(A,B)<=4delta B uniformly. Plain Mertens O(1) error would not suffice at shrinking mesh.
Exact inclusion R_u(A,N)-D <= R_theta(P,N) <= R_v(B,N)+D. Divide by P and center at theta-.5. A/P>=1/(1+delta), B/P<=1+delta, v-u<=delta, center in [0,.5]. For delta<=1/2 obtain |F-(theta-.5)|<=(1+delta)M(N)+10delta with M maximum centered error on finite joint grid. Thus mean sup² <=2(1+delta)^2 O(T delta^-2 T^-8/5 (log T)^2)+200delta². Both terms log exponent -3/10, proving (A). For (B) constant delta<=min(1/2,h/40) suffices; grid O_h(T), Markov at h/2 gives log exponent -3/5. No count over uncountably many P/theta.

## Quantitative gain / checks
Prior common exception set required scale X^.48912 times logs conditional F; here local resolution X^sigma for every sigma>.2 without F, and all single-factor bands simultaneously. Prior global O(X^.5 log² X) exception count is much sharper globally; NOT superseded. Previous majority rho>2/15 still stronger scale/weaker conclusion. 5,600 finite inclusion/centering tests at X=10^4,10^5,10^6 passed, exact factorization and floating log weights with tolerance; max observed deviation .181843. Rational grid exponents checked. Lean/lake unavailable.
**First remaining lock:** exceptional individual heights; threshold ineffective. Paired J has qr>P so lacks long label progressions; no transfer claimed.
Campaign: main/#121/sprint, #1, PR 170/171 and 155 checked, three visible sprint cycles 9 calls estimate USD4.917372, no errors in metadata, PM Dec31 not visible at 19 UTC, routine runs no artifacts. No added paid calls, reruns, main/workflow changes. Literature matrix: MRSTT Fourier; TT sieve CRT; MV short-interval bound, arithmetic inclusion, common quantifier; independent review requested.
