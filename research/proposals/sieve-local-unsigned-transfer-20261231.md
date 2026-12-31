# Wall II: uniform local averaging of the actual unsigned joint remainder via the Guth–Maynard exceptional-set transfer

- Author/lane: ChatGPT analytic/sieve specialist, for PI Idriss Olivier Bado.
- Date: 31 December 2026 UTC.
- Task: issue #1, high groups 10–12; transfer to the actual moving heights, not a new singleton model.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint bdf61a05a9995ce499f994b457f3f9f2099fb109 and coverage f2e3c3b06de1bd82fc427a3c4a343579c4cebe1f; read new Claude comments/PR #167. No main/workflow changes or additional API calls.
- Status: unconditional **uniform local first-moment theorem** for the actual unsigned T, signed S, and genuine group mass J; not a pointwise estimate or proof of Goldbach or Mur II. Explicit local scale exponent and density consequence. All constants implicit in short-interval PNT are asymptotic, not effective computational cutoffs.
- Dependencies: bdf61a0 (definition H(P,N), T,S, M, J and finite optimal square identities); 38345e75 (coarse planar area certificate). Published Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. of Math. 203 (2026), 623–675, DOI 10.4007/annals.2026.203.2.6, arXiv:2405.20552v2 Cor.1.4 and §13.2; ordinary reciprocal-prime Mertens/PNT; elementary denominator thickening, not any assumed moving-shift version of Hughes or an arithmetic progression theorem.

## Statement

Retain exactly the notation and clipping conventions of bdf61a0, with P prime, L=log P, m=pi(P)-1, K_min=5/3, K_max=42/25, s0=597/400, delta=1/3000. Eligible N are even integers in [P^K_min,P^K_max]. The pair domain H(P,N) consists of q,r primes satisfying u=log_P q>9/16, u<t=log_P r<=1, s0<u+t<=log_P N-delta; M(P,N)=sum_H 1/(qr). J=J10+J11+J12 counts pairs with positive integer v and odd prime ell=N-qrv<=P, normalized by m.

For an interval I of consecutive integers wholly in the height band, let E=I intersect 2Z, and use overline for its average over E. Let

    rho0 = K_max - (13/15)(s0/2) = 4133/4000 = 1.03325.

**Theorem.** For every fixed rho>rho0, uniformly for all such I of length |I|>=P^rho,

    overline{J} = overline{M}+o(1),
    overline{T}=o(m),   overline{S}=o(m).                         (L)

Here T,S are the *same* signed/unsigned level-.45 quantities as bdf61a0; in particular no nonnegativity of T is assumed. More precisely, for every integer label 1<=ell<=P simultaneously (no primality condition), set

    C_ell(P,I) = sum_{N in E} # {(q,r,v): (q,r) in H(P,N), v>=1, qrv=N-ell}.

Then uniformly over I and ell,

    C_ell(P,I)/|E| = overline{M}+o(1).                           (U)

There is at most one pair per integer N-ell in the whole high domain because a second pair would add a new prime >sqrt P to the product >P^s0, exceeding P^K_max. This is a count of actual triples, not an independent divisibility model.

The exact refined outer-grid area certificate at mesh 1/9600 gives limsup_P sup_N M(P,N)<=.059395527740771<.0594. Therefore (L) implies for every rho>1.03325,

    liminf_P inf_I  #{N in E: J(P,N)<.149}/|E|
           >= 1-.059395527740771/.149 > .601.                 (Q)

In particular, rho=1.04 works. There is still no right to conclude the .149 cap at the remaining heights. Unlike the earlier local signed mean square (which starts at row scale P/log^C P), (L) includes the missing unsigned T but only in larger height intervals and only in first moment.

## Primary result, exact quantifiers

Guth–Maynard Cor.1.4 in the primary paper https://arxiv.org/html/2405.20552v2, proof §13.2, establishes: for each fixed epsilon>0, whenever B^(2/15+epsilon)<=y<=B^.99, all except O_epsilon(B exp(-(log B)^(1/4))) integer starting points x in [B,2B] satisfy

    pi(x+y)-pi(x)= y/log x + O_epsilon(y exp(-(log x)^(1/4))).

The proof uses a zero-density estimate with exponent 30/13 and a mean-square short-interval bound; the original paper is published in Annals, not just a preprint. The fixed-length quantifier is important: we do not apply it at y=y(x) without an argument. We choose one fixed upper and one fixed lower y in each short multiplicative band, then deterministically thicken the starting points sampled by the distinct integer denominators d=qv. This turns the source's exceptional set into a uniform count of bad denominators for each moving X. The derived statement concerns **ordinary primes r**, not primes in an AP or reflected affine forms; parity is enforced in v. No claim that Cor.1.4 is uniform pointwise.

## Proof 1: reduce to one block and fixed rectangles

It suffices to prove (U) for intervals I=[N0,N0+H) in integers with H between ceil(P^rho) and 2ceil(P^rho), and rho in (rho0,1.1]. Indeed any longer interval partitions into such blocks, and the weighted averaging uses their actual numbers of even integers. If rho>1.1 use the already established weaker minimum length, e.g. rho=1.04. Fix ell, put X=N0-ell, Y=H, lambda=Y/X=o(1). Thus X>=P^(5/3)-P, X+Y<=P^K_max+1, and X and Y are uniform in ell. The integers n=N-ell range in [X,X+Y), with parity ell. Since q,r are odd, v has exactly that parity. For each fixed pair, the moving endpoint s<=log_P N-delta is contained between the two fixed endpoints at N0 and N0+H.

First prove a rectangle count. Let A=(u0,u1], B=(t0,t1] be fixed exponent intervals with
    u0>=9/16-1/D, t0>=s0/2-1/D, t1<=1,
for a fixed large integer D; assume every q,r in the exponent rectangle obeys qr<=X/P^(delta/2). (A bounded fixed factor on the right would also work.) The rectangle need not enforce q<r in its interior for this intermediate count; even an outer rectangle crossing the diagonal is harmless as an overcount. Take D large enough that
    K_max-t0 < 2u0,
    rho-K_max+(13/15-epsilon)t0 > 0
for some epsilon>0. This is possible for every rho>rho0. At rho=1.04, the concrete values D=24000 and epsilon=1/200 give a strictly positive margin 42953/14400000 > .0029. Then for either parity e of v,
    # {(q,r,v): log_P q in A, log_P r in B, v>=1, v=e mod 2,
         X<=qrv<X+Y}
      = (Y/2) log(u1/u0) log(t1/t0)+o(Y).                    (R)
The error is uniform in X,Y and in both parities for each fixed rectangle. Proof below.

## Proof 2: fixed relative r-bands, and the exceptional-set thickening

Fix 0<eta<=1/16. Divide r-range (P^t0,P^t1] into consecutive multiplicative bands (R,R_+] with R_+=(1+eta)R. Extend the last band to a full band for an upper bound; discard its final partial band for a lower bound. The band count is O_eta(L), and R lies between P^t0 and P up to bounded factors. Write d=qv, D0=X/R, h0=Y R/X=Y/D0. Then d must be in
    [D0/(1+eta), (1+lambda)D0]                             (upper),
and [ (1+lambda)D0/(1+eta), D0 ] suffices for the r interval to lie entirely inside [R,R_+] (lower). Each d in either range has at most one representation qv of the required type: if two different primes q in A divided d, their product >P^(2u0), whereas d<=2P^(K_max-t0)<P^(2u0) eventually. This controls multiplicity WITHOUT assuming bonus distribution for the qv subset. It is precisely where the high-root sector matters.

For d in the upper range put x_d=X/d and h_d=Y/d. Then x_d/R=1+O(eta+lambda), h_d/h0 in [1/(1+lambda),1+eta]. Moreover
    h0 >= c P^(rho-K_max) R >> R^(2/15+epsilon),
    h0/R = Y/X = o(1), h0 << R^.99,
uniformly: the first follows from the strict exponent margin and the others from Y<=2P^1.1 and X>=P^(5/3)-P. Thus the fixed integer y_+=ceil((1+3eta)h0) and y_-=floor((1-3eta)h0) both lie in the admissible Guth–Maynard range for starting points in [3R/4,3R/2], for all sufficiently large P.

For the upper estimate, consider every integer start z in [x_d-eta h0,x_d-1]. There are >=eta h0/2 such starts, all in [3R/4,3R/2]; interval (z,z+y_+] contains [x_d,x_d+h_d). If at least one such z is regular in Cor.1.4 at the fixed y_+, the actual prime count in the d interval (even if clipped by r band) is at most
    (1+3eta+o(1)) h_d/log R.                                 (a)
For the lower range, take z integer in [x_d+1,x_d+eta h0]; again >=eta h0/2 starts. Then (z,z+y_-] lies strictly within the uncut interval [x_d,x_d+h_d) and in (R,R_+]. Regularity at fixed y_- for at least one z gives actual count at least
    (1-4eta-o(1)) h_d/log R,                                  (b)
since h_d<= (1+eta)h0 in the lower range. These integer intervals also handle possible boundary primes exactly.

Call d bad for the respective bound if ALL its chosen starts are exceptional for that fixed y. For each fixed z, the number of possible distinct integer d containing z among their chosen starts is O(1+eta h0 D0/R). Indeed the starts have |X/d-z|<=eta h0+1 and successive integer d in the range give x_d gaps at least R/(2D0), by X/(d(d+1)). Counting pairs (d,z) therefore yields
    #bad * eta h0/2 << R exp(-c L^(1/4)) (1+eta h0 D0/R).
As Y>>P>=R up to a bounded factor, R/h0=X/Y=(R/Y)D0 << D0, so
    #bad <<_eta,epsilon D0 exp(-c L^(1/4)).                    (c)
This is uniform for every starting X in the allowed height band, including moving ell. No equidistribution of sampled starts was used. The uncut trivial prime count per bad d is <=h_d+2=O(h0); together with (c), their total contribution is O(Y exp(-c L^(1/4))), using the unique qv representation above. The lower-bound loss in (b) over bad d is no larger. Summation over O_eta(L) bands leaves o(Y), uniformly.

A naive transfer of the exceptional set without thickening counts up to R exceptional starts but may have only D0 denominators, and R/D0 can be a positive power of P. The width eta h0 removes this loss even for R>D0; the needed condition is Y>=R up to subpower factors. This and the threshold h0>=R^(2/15+epsilon) are different restrictions.

## Proof 3: parity-correct harmonic main term

For each q in the rectangle, the upper range of d=qv specifies v in
    [X/(qR_+), (X+Y)/(qR)],
and the lower range specifies v in
    [(X+Y)/(qR_+), X/(qR)].
The smallest endpoint is >>P^(delta/2), since q r<=X/P^(delta/2) throughout the rectangle, also after a bounded final-band extension. For a real interval [A,B] with A>=2, either parity gives the elementary formula
    sum_{A<=v<=B, v=e mod 2} 1/v = (1/2) log(B/A)+O(1/A);
compare monotone 1/x over cells of length 2, paying the two endpoints. In the lower case the range is nonempty for sufficiently large P (lambda=o(1)<eta). Thus the allowed upper/lower sums of 1/d are
    (1/2)[log(1+eta) +/- log(1+lambda)] sum_q 1/q
          + O(P^(-delta/2) sum_q 1/q).
The error is uniform, and sum_q 1/q=O(1) on fixed exponent ranges by reciprocal Mertens. Multiplying by Y/log R and using (a),(b) gives upper and lower bounds for the band count, with coefficients 1+3eta+o(1) and 1-4eta-o(1), respectively. All errors involving lambda or P^(-delta/2) are o(Y) after summing O_eta(L) bands, because log R>>L.

For the main term,
    sum_{bands} log(1+eta)/log R = log(t1/t0)+O_eta(1/L).
Indeed this is the left Riemann sum for the integral of 1/z on [t0 L,t1 L] with z=log R, spacing log(1+eta); the first/last incomplete subband costs O_eta(1/L). The sum over relevant q tends to log(u1/u0). Hence the upper/lower bounds for the normalized rectangle count differ from log(u1/u0)log(t1/t0) by at most relative factors 1+3eta and 1-4eta in the limsup/liminf, uniformly in X,Y. Send eta down to zero after the P limit to obtain (R). This is not an assertion about a fixed finite exceptional cutoff.

## Proof 4: moving two-location polygon and the two-sided count

Partition the exponent square by a fixed fine grid of step 1/D (D arbitrarily large, also satisfying the exponent margins previously required and 2/D<delta/2). Write K0=log_P N0 and K1=log_P(N0+H). Let inner cells have closure strictly within u>9/16,u<t<=1,s0<u+t<K0-delta (boundary t=1 may be omitted); let outer cells intersect the same high domain with endpoint K1-delta. The actual count is bounded by the sum of the inner rectangle counts and by the sum over the outer rectangles. Lower counts cannot duplicate triples: cells disjoint under a half-open convention and pairs have q<r. Outer cells can include diagonal q=r or a reversed order, which only overcounts. All such rectangles meet the requirements of (R). Specifically their t0>=s0/2-1/D and u0>=9/16-1/D, and their highest product exponent <=K1-delta+2/D. Choose the strict grid margin 2/D<delta/2 (e.g. D=24000); K1-K0=o(1), ell/N0=o(1), so qr<=X/P^(delta/2) eventually. The finite number of possible cells for fixed D makes the uniform error from (R) still o(Y).

The discrepancy between the outer and inner integration regions is contained in O(1/D + K1-K0)-thick neighborhoods of the finitely many bounding straight lines, uniformly in K0. More explicitly the excluded/included disputed cells are within 2/D of at least one of u=9/16, t=1, u=t, u+t=s0, u+t=K0-delta (in the corresponding linear coordinate; add K1-K0 for the last). Each such band has area O(1/D + K1-K0) by integrating one coordinate over [0,1]; 1/(ut) is uniformly bounded on the relevant rectangles. Therefore their integrals against du dt/(ut) differ by O(1/D)+o(1), uniformly. Reciprocal Mertens in every grid cell gives the same comparison for M(P,N0) and for all M(P,N) in the block. Since K1-K0=o(1) and D can be arbitrarily large, the inner/outer sums squeeze C_ell/(Y/2) and average M to the same limit up to o(1), uniformly in ell and the block. Replacing Y/2 by |E|=Y/2+O(1) changes the result by o(1). Combining blocks proves (U) for every eligible interval.

The stronger condition qr<=N/P^delta is maintained in the lower count. In the upper count the relaxation is only a fixed grid overhang and vanishes in the stated order of limits; it is not an assertion that arbitrary small cofactors are allowed.

## Proof 5: exact transfer to the unsigned T and genuine J

For bdf61a0's optimal finite square w(ell)=(sum_{e|ell} a_e)^2>=0, with support e<=z=floor(P^(9/40)) and coefficients c_d by square expansion, their finite identities give
    PM(P,N)/G+T(P,N) = sum_{ell<=P} w(ell) * #actual triples at N,ell.
Sum over N in E. By (U), the right side divided by |E| equals (overline{M}+o(1)) sum_{ell<=P} w(ell), since w>=0 and (U) is uniform. Also
    sum_{ell<=P} w(ell)=sum_d c_d floor(P/d)
                       = P/G+O(sum_d |c_d|) = P/G+O(z^2).
Here sum_d |c_d|<= (sum_e |a_e|)^2<=z^2 via the previously proved |a_e|<=1; z^2<=P^.45=o(m), G~.225 log P. Hence overline{T}=o(m). This is a signed average of T, not average |T|. For S, the same argument with signed weights lambda(ell)w(ell) uses the uniform error bounded by sum w=O(m). By bdf61a0's Davenport Fourier bound at alpha=0, sum lambda w=o(m); thus overline{S}=o(m). Finally the definition of genuine J gives average J=m^(-1) sum_{ell odd prime<=P} C_ell/|E| = overline{M}+o(1) exactly by (U), independent of the signed sieve.

For the refined area bound take D=9600 (separate from the proof of (R)) and include every intersecting outer cell by the exact inequalities of bdf61a0:
    i>=floor(9D/16), j>=i, i,j<D,
    16(i+1)>9D, 400(i+j+2)>597D, 3000(i+j)<=5039D.
Each cell's mass <=log((i+1)/i)log((j+1)/j)<=1/(ij), rounded upward to multiples of 10^-15. The companion checks exactly 3,346,498 cells totaling 59395527740771/10^15. Markov's inequality on nonnegative genuine J and (L) now prove (Q).

## Scope and first remaining lock

The uniformity is in interval location and all labels ell, not each height. The estimate overline{T}=o(m) does not control T^+, a mean square, or any single T(P,N). For example, even on an array satisfying all of these long local averages a bounded normalized spike on one height contributes O(P^-rho) to every allowed average; the local signed mean square alone need not preclude it either. This is a logical limitation, not an arithmetic counterexample. The new transfer provides an unconditional local normalization and >60.1% good heights in EVERY sufficiently long eligible interval; the prior signed mean-square theorem remains useful at much shorter intervals. To close (JP45), genuinely joint fixed-height dispersion or deterministic elimination of both possible remainder spikes remains necessary.

Finite checks: exact rational exponent inequalities and new area cap; 4067 integer interval containments verifying the upper/lower thickening construction on artificial nonnegative marks, independently of prime estimates. These only diagnose endpoint/margin errors; the proof is analytical. Lean/lake unavailable, no formal check. No paid calls or reruns. This does not establish the remaining global estimate V_(16,rest)^+<=.296, Lemma Omega, or Goldbach.
