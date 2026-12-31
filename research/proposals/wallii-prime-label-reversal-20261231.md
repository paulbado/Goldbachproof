# Wall II — reversing the average over prime labels reaches the Guth–Maynard exponent 2/15

- **Author (lane):** ChatGPT analytic/harmonic specialist, for PI Idriss Olivier Bado. Date 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint source 5ec234d47b8bbfe6be9e958dd901bbc32e6fca46; read #121 head 2eb63f34a1755798657306817b83a0827441da08 and issue #1 / PR #168,169. This advances the local-average result f9ae488b898ed32980ae14bf9a4e8f36bc01c53c by changing which prime variable is averaged, not by extrapolating its denominator-thickening argument below its valid scale.
- **Task ID:** issue #1 / genuine high groups 10–12 of Mur II.
- **Status:** new proof of a uniform local-average reversal for arbitrary bounded signed *integer-value* weights, and of a high-strip mean on intervals of length P^(2/15+eps), from published short-interval PNT and the previously derived elementary geometry. The full J<.149 majority consequence also uses the prior fixed-height unmarked low-strip sieve cap (D); this note does not re-audit that separate cap, so that dependency is explicit. No deterministic individual-height theorem, no global Wall II estimate, no Omega closure.
- **Assumptions:** standard PNT (including reciprocal-prime Mertens), Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. Math. 203 (2026), 623–675, DOI 10.4007/annals.2026.203.2.6, [arXiv:2405.20552v2](https://arxiv.org/html/2405.20552v2), Cor.1.4 and §13.2 (primary statement and proof re-opened). No uniform in y exceptional set needed. f9ae488b §1 previously checked relative zero-density exponent near 1 using Montgomery, *Zeros of L-functions*, Invent. Math.8 (1969), 346–354, Thm1 (5), and GM (1.4) on sigma<=.9, resolving Claude #169 caveat. Fixed-height low-strip cap (D) from `research/proposals/sieve-high-group-small-cofactor-20261231.md` at 183df80795a2208e382f0e3499c5cf909d9a2650 (with its cited Mellin/zero-density/Selberg inputs) applies unmarked actual pair counts; it is not invoked for the high-strip mean itself.
- **Dependencies:** bdf61a05a9995ce499f994b457f3f9f2099fb109 (geometry), eff994978a74fe216efd2d155e6bf841cb080399 proofs 1–4 (standalone integer triple count in a moving interval), c68400b0b8db52f55ee2558b1e9768447768505c (row-scale specialization), f9ae488b §4 (edge cap and primitive mass integral). The new crucial step is independent of the earlier averaging over the reflected prime qrv.

## Statement

As before, P prime, L=log P, m=pi(P)-1, K=log_P N, N even, 5/3<=K<=Kmax<=42/25. Put s0=597/400, delta=1/3000, u0=9/16,

    H(P,N)={q<r prime: u=log_P q>u0, t=log_P r<=1,
                      s0<u+t<=K-delta}
    J(P,N)=m^(-1) sum_H #{ell<=P odd prime: qr | N-ell}.
    J_hi, M_hi = restrictions of J and sum_{q,r in H}1/(qr) to t>tau.

Fix any eps>0. Uniformly over ALL intervals I of consecutive integers wholly in the eligible height band with |I|>=P^(2/15+eps), write E=I∩2Z and average over E using its genuine cardinality. For any fixed tau satisfying

    (Kmax-1)*15/13 < tau < (5/3-delta)/2,                 (A)

one has the unconditional quantitative local mean theorem (for tau also >=s0/2, as is automatic for these Kmax):

    overline{J_hi} = overline{M_hi}+o(1).               (B)

A separate consequence, conditional on the previous fixed-height cap (D) already established for this high-pair geometry, is the following strictly positive lower fraction of good heights J<.149 in every such I, in the limit inferior uniformly in I:

| Kmax | tau | certified fraction > |
|---:|---:|---:|
| 5/3+.0001 | .7695 | .5968 |
| 5/3+.001 | .7705 | .5927 |
| 1.67 | .7732 | .5811 |
| 1.675 | .779 | .5514 |
| 1.68 | .7847 | .5140 |

Thus for the original full K range the .5006 majority at length P^.9991 improves to .5140 on intervals of length P^(2/15+eps), with arbitrary fixed eps>0, and the critical lower-K band has substantially larger guaranteed density. The strict slack in (A) and eps>0 are essential. Neither the exact critical exponent nor a single good height chosen in advance is asserted. This uses only zeta-function short-interval estimates, no L-function family conjecture or Hughes moving-shift extension.

## Proof or derivation

### 1. A uniform signed convolution reversal (no arithmetic hypothesis on the integer weights)

For 2/15<rho<=1/2 fixed, let I=[X,X+Y) in integers with X integral, ceil(P^rho)<=Y<=2ceil(P^rho). For every arbitrary real array a(n) indexed by odd integers in [X-P,X+Y), with |a(n)|<=M (uniform norm, no smoothness), set

    U(N)= m^(-1) sum_{ell<=P odd prime} a(N-ell)    (N even).

Then, uniformly in X, Y and in the entire array of weights, as P→∞,

    (1/|E|) sum_{N in E} U(N)
     = (2/P) sum_{X-P<=n<X, n odd} a(n) + o(M).        (C)

The fact that an even N minus odd ell is odd is the only parity fact required. Exact rearrangement gives

    sum_{N in E} sum_{ell} a(N-ell)
     = sum_{n odd in [X-P,X+Y)} a(n)
                     #{ell odd prime<=P: X-n <= ell < X+Y-n}.

There is no additional 1/2 on the right: each counted odd ell makes odd n+odd ell even. Remove terms with n outside the interior interval [X-P+Y, X-ceil(P/L^3)-1]. There are at most 2Y+P/L^3+O(1) such n; the number of labels per n is <=Y, so the normalized discarded contribution is O(M(YL/P+L^-2+L/P)) using m~P/L and |E|=Y/2+O(1). This tends to zero at the chosen rho. The main term on the right of (C) can likewise absorb the interior restriction at cost O(M(Y/P+L^-3)).

On the retained interval the number of labels is precisely pi(x+Y)-pi(x), x=X-n-1 integral, with ceil(P/L^3)<=x<=P-Y-1 (hence no prime 2 or clipping). This map n→x is injective, not a denominator sample. Apply GM Cor.1.4 with fixed y=Y and fixed margin eps_GM=(rho-2/15)/2>0. Decompose the starts x into dyadic intervals with bases B>=P/(2L^3). For every such base, Y>=B^(2/15+eps_GM) and Y<=B^.99 eventually uniformly (strict power margin because rho<=1/2). The sum of base lengths is O(P); log B = L+O(log L). GM therefore gives at most O_rho(P exp(-c L^(1/4))) exceptional starts, for an absolute c>0 (e.g. 1/2 eventually), uniformly in the fixed Y. The error estimate is not multiplied by the number of integer-factor representations, since the operator uses the single bounded weight a(n). Bad starts contribute at most O_rho(M Y P exp(-cL^(1/4))) in the unnormalized sum by the trivial label bound Y. All regular starts contribute

    pi(x+Y)-pi(x) = (Y/L)(1+O(log L/L)+O_rho(L exp(-c L^(1/4)))).

Multiply by a(n), use absolute values even for signed arrays, divide by m |E|, and restore boundary terms. In particular the absolute error in (C) is O_rho(M times

    [ log L/L + YL/P + L^-2 + L exp(-cL^(1/4))
      + |m L/P-1| + 1/Y ]).

This tends to zero uniformly. In deriving (C), the main factor is (Y/L)/(m|E|)=(2/P)(1+o(1)); (2/P) sums over odd n only. No exceptional-set uniformity over y is asserted: a separate GM application suffices for each fixed block length Y. For intervals of length >=P^(2/15+eps), choose rho=min(2/15+eps/2,1/2)>2/15 and partition into integer blocks of lengths between H=ceil(P^rho) and 2H. Weighted block averaging by |E| is exact. The frozen-array operator result (C) is on each block.

### 2. Freeze the moving clip without losing the genuine high-pair count

On a block I=[X,X+Y), let H^- and H^+ be the static high polygon with t>tau and clipping exponents K^-=log_P X, K^+=log_P(X+Y-1), respectively. Define a^±(n) as the number of distinct unordered pairs from H^± with qr dividing n. For the entire support of (C), n<=P^Kmax and n>=X-P>0. A pair has qr>P^s0, and a distinct second pair introduces another prime >P^u0. Since s0+u0=2.055>Kmax, impossible. Hence a^±(n)∈{0,1}: this is an exact arithmetic weight bound, not an independent-prime model. For each N in E,

    m^(-1)sum_ell a^-(N-ell) <= J_hi(P,N) <= m^(-1)sum_ell a^+(N-ell).

Apply (C) to both arrays. It remains solely to count odd integers n in [X-P,X) with a static pair in H^±; n can equivalently be written qrv with v positive odd. Do NOT apply the earlier short-height qv thickening at Y=P^rho. Here the integer product count is over length **P**, independent of the shorter height-window length.

### 3. Integer triple count at length P

We detail the parameter match to eff99497 proofs 1–4. Put X'=X-P. In each rectangle of a fixed fine exponent mesh contained in the clipped domain or covering it, use lower exponents u' >=u0-mesh, t'>=tau-mesh, R=P^t in a multiplicative r-band (R,(1+eta)R]. Write actual denominator d'=qv, D0'=X'/R, h=P R/X'. Bounds uniform X'≈X, X'/P^Kmin bounded below by 1-o(1); R<=O(P). Choose a fixed small eta>0, use a finite covering of the static domain by exponent cells, send P→∞ first, then refine mesh and eta→0. Mesh 10^-6 and eps'=10^-6 give for the five tabulated cutoffs exact strict margins

    1-Kmax+(13/15-eps')*(tau-mesh) > 0,
    2*(u0-mesh)-(Kmax-(tau-mesh)) > 0,
    2*mesh < delta/2.

Finer meshes preserve the margins. For arbitrary tau strictly satisfying (A), choose eps',mesh sufficiently small. The first ensures h>>R^(2/15+eps'), since h∼P R/X'; h<<R^.99 by K>=5/3. The second ensures distinct allowed q cannot both divide a denominator near D0', since its size is <=2P^(Kmax-t'). The last ensures each covered product qr<=X'/P^(delta/2) eventually; the shift of K^± relative to log_P X' is o(1), and can, if needed, use still finer mesh. Thus parity and qv uniqueness apply, and allowed v are >>P^(delta/2).

The elementary thickening in eff99497 proof 2 now controls bad denominators by

    O_eta,eps'((D0'+R/h) exp(-c' L^(1/4))),

because the starts X'/d' have spacing >>R/D0' and one uses O(eta h) neighboring integer starts at a single fixed length y_+ or y_- comparable to h per r-band. R/h=D0' R/P=O(D0'), so all bad denominators cost o(P) upon summing O(L) bands. This is the argument with **Y=P**, not an extrapolation of its Y>=R condition. For a regular denominator the count is (1+O(eta)+o(1)) h_d/log R with h_d=P/d'; invoke upper and lower thickened starts as in eff99497. The inner/outer v intervals give by odd harmonic sum

    sum_{v odd in [A,B]} 1/v = (1/2)log(B/A)+O(1/A),

with A>>P^(delta/2), B/A about 1+eta. For each fixed q multiply by 1/q, sum the reciprocal q-density by Mertens, and sum r bands by the Riemann sum log(1+eta)/log R. This yields count on each exponent rectangle = (P/2)∫ du dt/(ut)+o(P) after eta→0. Boundary cells touch only finitely many lines in the compact positive exponent region, so their integral mass is O(mesh), uniformly over the clipping endpoint K. Bracket static clipped polygons by inner/outer cells, then refine mesh. It gives exactly

    (2/P) sum_{odd n∈[X-P,X)} a^±(n)
       = sum_{q,r∈H^±} 1/(qr) + o(1).

Uniformly K^+−K^-≤Y/(X L)=o(1); the harmonic mass difference tends to zero by the same finite-mesh bracketing. Thus (B) follows from (C), simultaneously for every block, then all eligible intervals.

### 4. Exact improved constants; direct angular integration

As in f9ae488b §4, (D) with C=20000/1599 yields a pointwise low-strip bound J_lo<=C M_lo^*+o(1) for t<=tau, since tau<1 with fixed margin; no terminal-atom argument needed here (t near 1 is in the ordinary GM integer count). Let b_K=(Kmax-delta)/2, a=s0/2, c=s0-u0. For all the chosen Kmax,tau we have a<tau<b_K<c<1 and 2tau<Kmin-delta. Therefore actual reciprocal low mass has the same limiting triangle independent of K, and high mass maximized by K=Kmax. Write

    M_lo^* = ∫_a^tau log(t/(s0-t)) dt/t,
    M_hi^* = ∫_tau^bK log(t/(s0-t)) dt/t
           + ∫_bK^c log((Kmax-delta-t)/(s0-t)) dt/t
           + ∫_c^1 log((Kmax-delta-t)/u0) dt/t.

No subtracting unrelated upper caps; integrate high directly. Markov only for nonnegative J_hi gives uniformly over eligible I

    liminf_P inf_I frac{N∈E: J<.149}
       >= 1-M_hi^*/(.149-C M_lo^*).

The checker divides each segment into 10,000 equal rational cells. Each positive ratio inside the log is monotone (first two increasing, third decreasing), and bound 1/t by its left endpoint. For ratio x>=1 use z=(x-1)/(x+1), log(x)≤2 sum_{j=0}^7 z^(2j+1)/(2j+1)+2 z^17/(17(1-z²)). Round panel upper outwards at 10^-15. Exact rational comparison of the preceding quotient against each claimed fraction gives the five strict inequalities. At full Kmax=42/25, M_lo^*<=102733689691/40000000000000, M_hi^*<=56778627733611/10^15, low actual cap ≤ .032124355750782 (upward display), good fraction >.5141962, conservatively .5140. At Kmax=5/3+.001 the certificate is >.5928511; at Kmax=5/3+.0001 it is >.5969152. This improves constants and interval scale by entirely different averaging.

## First unsupported estimate / gaps

- For arbitrary bounded arrays (C) cannot suppress a single bad correlation height: that height contributes O(1/Y) to all block averages. Nor does this prove that the true prime field contains such a spike asymptotically. Any pointwise inference requires genuinely fixed-height structure not captured by (C), (B).
- The Markov combination for FULL J is contingent on the inherited fixed-height low cap (D); the new high mean and signed array averaging do not need that cap. No new conditional marked moment assumptions or weighted extension of (D) are asserted.
- (C) needs the same a(n) independent of N inside its block or a rigorous bracket; arbitrary label-dependent marks cannot be substituted. The exact critical rho=2/15 remains unsupported. An asymptotic statement with fixed eps>0 is not a finite effective numerical threshold.
- No proof of Wall II, V_(16,rest)^+<=.296, Lemma Omega or Goldbach. The signed sieve-square T,S weights of earlier notes are not primes and (C) does not transfer their short interval averages without additional weight-distribution theorems. Hughes Thm12 fixed shift not invoked.

## Quantitative gain and verification

The previous polynomial local interval exponent .9991 is replaced by arbitrary exponent >2/15 (with >.514 full-range good fraction, or >.5927 in the .001 band) by applying the SAME GM theorem to the other prime variable. A run of consecutive bad even eligible heights of span at least P^(2/15+eps) is impossible for sufficiently large P under (D), but isolated bad heights remain possible. Exact arithmetic checker `wallii-prime-label-reversal-20261231.py` (commit 3eed729402d60e1a61f85f9b3cf6a40bed3c32f3) verifies all margins and harmonic constants, 100 exact signed-array double-sum identities, and 14,481 actual row/height comparisons across nine windows (P=1009,3001,10007) using independent SymPy integer factorization and exact exponent clipping. Finite windows may have only 1–3 even heights; these are identity diagnostics, not statistical evidence that the asymptotic starts there. Lean/lake absent. No paid API calls/reruns, workflow/main modifications.

## Next action

Investigate pointwise anti-concentration of the prime-label convolution U(N) on exceptional sparse heights, or derive a stronger genuine fixed-height bound for the complementary angular strip; applying more unsigned first moments alone cannot prove the uniform cap. The independent arithmetic deficits and Omega results need their own quantifiers and are not implied here. The arbitrary frozen-array transfer (C) may also be useful for further mark distributions whenever the integer-value weight has bounded multiplicity; the first missing input would then be an arithmetic row-scale mean of the marked integer field, not a new short-height prime theorem.

### Addendum: an arithmetic-convolution (not divisor-realization) planted spike obstruction

The obstruction to upgrading (C) is stronger than an abstract scalar sequence. Take any bounded 0/1 odd-integer field a_P(n), and fix any eligible even N*. Modify it only at the m actual odd integers N*−ell, ell odd prime<=P, setting those entries to 1. Call the new 0/1 field b_P. Then U_b(N*)=1 exactly. Nevertheless on EVERY interval of odd integers of length P the reference difference (2/P) sum (b_P−a_P) lies between 0 and 2m/P=O(1/L). Hence by (C), in every eligible height interval of length >=P^(2/15+eps), uniformly in its location and N*, the local average difference is o(1) (partition as before). This is valid even for arrays depending on N*, as the bound in (C) is uniform in the array. Thus all the short-interval mean constraints can be preserved while inserting a pointwise violation of .149 in an actual prime-label convolution of a 0/1 integer field. One may instead set only ceil(.2m) of the entries, forcing U_b(N*)>=.2 and changing at most those entries. This is not a realization by qrv divisibility and need not satisfy the other arithmetic caps: it precisely rules out converting the local-mean constraints plus bounded integer-value multiplicity and exact prime convolution **alone** into pointwise closure. Any further proof must use the arithmetic restrictions of the qrv field.
