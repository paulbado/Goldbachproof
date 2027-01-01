# Mur II — explicit sparse exceptional heights without Siegel ineffectivity
- **Author (lane):** ChatGPT coordinator / harmonic / referee, PI Idriss Olivier Bado.
- **Date:** 1 January 2027, 05 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 69cae22d66d6118049a7c6af5a4733a3b29b1b5e; sprint 2af6063368933daaf08f8e957ad0e532ebf089f7. Issue #1 through 8273108429, audits #176/#177 read.
- **Task ID:** issue #1 / actual angular excess / effectivity.
- **Status:** proved explicit finite inequality for genuine prime statistics, log P≥10^9; no effective narrow-saturation inclusion asserted. No dependence on Iwaniec 1982 or Pouly.
- **Assumptions:** Sedunova, *A partial Bombieri–Vinogradov theorem with explicit constants*, Publ. Math. Besançon (2018), 101–110, [Thm1.2 p.102](https://www.numdam.org/item/10.5802/pmb.24.pdf#page=3) (least prime factor restriction, exact ψ(y) reference, c1=42.2); Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, [Thms1 (1.4),2 (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf); Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, [Cor.1 (3.3) p.69, Thm9 (3.32) and Thm12 p.71](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf) (π lower, θ(x)<1.01624x, ψ(x)<1.03883x). Primary sources reopened; no ineffective BV or Siegel–Walfisz.
- **Dependencies:** finite sparse collision 4c717f1cfbeb180390353e7437b4c91e1af2745c; thresholds arith04 c6c72e2cded78f03b62c16d27318ba8009170874 and angular04 c468475ad8cd3baaf15dce02d7173dd0d6691d4a. Earlier effective cofactor switch 9579bb1 is not needed.
## Statement
Real P≥exp(10^9), m=π(P)−1, c=.071, h∈{.02465,.01855}, β=.5+h. Sum over p<r odd primes, p≤P^c, r≤sqrt(P), sqrt(P)<d=pr≤P^β, w_d=(log_P p)(log_P r), A_d(N)=# odd prime ell≤P in residue N mod d /m. W=Σ w_d A_d, μ=ch−h²/2. Let U=.0014485 (h=.02465), U=.0011475 (h=.01855), U_grid=U−.0000001. Then
    # {N integers:1≤|N|≤P², W(P,N)≥U_grid} < 3·10^10 P^(2h). (A)
For moving radii:
    # {even 1≤N≤T: ∃ P≥exp(10^9), P^(5/3)≤N≤P², W(P,N)≥U} ≤10^18 T^(6h/5). (B)
No emptiness claim. Both unconditional even for .01855; only inherited inference from F/narrow saturation to W≥U at .01855 uses Pouly, and at .02465 uses F and Iwaniec. This finite theorem does NOT give effective onset of inherited implications.
## Proof or derivation
### 1. Finite reciprocal-prime measure
L=log P. Define ν([0,t])=Σ_(3≤p≤P^t) log(p)/(p L) and ν' with denominator (p−1)L. For 0≤t≤1,
    |ν([0,t])−t|≤7/L, |ν'([0,t])−t|≤11/L. (1)
For n=floor(x), x≥1, factorial expansion gives nΣ_(d≤n)Λ(d)/d−log(n!)=Σ Λ(d){n/d}∈[0,ψ(n)]. Integral comparison n log n−n+1≤log(n!)≤n log n and ψ(n)≤2n place the Mangoldt sum between log n−1 and log n+2. Replacing n by x costs ≤log2. Removed prime powers cost Σ_p log p/[p(p−1)]≤2Σ_(j≥2)j^(−3/2)≤4 by log j≤sqrt j. Remove p=2 at cost <1. Changing p to p−1 costs ≤4/L. This proves (1).
For u=log_P p≤c, allowed r-exponent interval is (.5−u,.5−u+min(u,h)]; p<r automatic. C0=Σ_d w_d/d differs from ∫_0^c min(u,h)dν(u) by ≤14ν([0,c])/L. Integration by parts and (1) cost ≤14h/L replacing ν by Lebesgue. At L≥10^9,
    |C0−μ|≤2/L. (2)
### 2. Effective small-denominator discrepancy
Exact CRT: W=C0+E_low+Z, with E_low=Σ_p B_p(A_p−1/p), B_p=Σ_(r:pr in sector)w_(pr)/r, Z=Σ_d (w_d/d)Σ_(a mod d, gcd(a,d)=1)S(a/d)e(aN/d), S(x)=m^(-1)Σ_(ell odd prime≤P)e(−ell x).
For either endpoint p, partner interval width≤h so B_p≤t_p(h+14/L)<.025t_p by (1), t_p=log_P p. Bound D=Σ_(3≤p≤sqrt P)t_p|A_p−1/p|. RS Cor.1 gives m≥P/(2L). BT on (1,P+1] gives A_p≤8/(p−1) for p∤N. If p|N, A_p≤1/m≤1/p; uniformly difference≤9/(p−1).
Put Q1=L^12, Q0=sqrt(P)/L^12. For p≤Q1 or Q0<p≤sqrt P, (1)/BT bound combined contribution by (216 log L+297)/L: both exponent widths 12 log L/L, reciprocal measure errors 11/L and 22/L.
For prime q∈(Q1,Q0], Sedunova Thm1.2 applies since least prime divisor q>Q1. Sum max-y/max-reduced-residue errors relative to ψ(y)/(q−1) ≤42.2 F(P,Q0,Q1)L^(7/2), with F=14P/Q1+4sqrt(P)Q0+15P^(2/3)sqrt(Q0)+4P^(5/6)log(Q0/Q1).
At L≥10^9 F≤20P/L^12: first terms 18; last two each ≤P/L^12 (15e^(−L/12)L^6≤1, 4e^(−L/6)L^13≤1; log L≤sqrt L suffices). Thus ΣEψ(q)≤844P/L^(17/2).
Convert ψ to θ on both actual/reference terms at cost ≤2H(P) per q, H(P)=Σ_(p^k≤P,k≥2)log p≤2sqrt(P)L² by θ≤2x and k≤L/log2. Partial summation gives error π(P;q,a)−π(P)/(q−1) at most (Eψ(q)+2H(P))/log2. Normalize by m≥P/(2L); odd label correction ≤2Q0/m. Sum reduced middle errors versus 1/(q−1) bounded by
    3376 L^(−15/2)+16 L^(−9)+4/(sqrt(P)L^11)<1/L.
Weighted replacement 1/(q−1)→1/q costs ≤4/L. Nonreduced middle q|N cost ≤2/m+2/L^12<1/L since Σ_(q|N)t_q≤2. Hence D≤(216 log L+303)/L and
    |C0+E_low−μ|≤[2+.025(216 log L+303)]/L<.00000013. (3)
(log L)/L decreases for L≥10^9; log(10^9)<21 gives 1.22975·10^−7. This avoids Siegel ineffectivity, using only prime endpoint moduli, not composites.
### 3. Explicit sparse collision bound
For either h, U_grid−μ−.00000013>δ=.0000019 by rational arithmetic. W≥U_grid implies Z≥δ. For finite E of such distinct heights, e=|E|, set A=Σ_d(w_d/d)Σ_(a*)|S(a/d)|² and D0=Σ_d w_d. Finite Cauchy–Schwarz and congruence collision identity of spectral02 yields
    δ² e²≤A(e D0+(9/2)e(e−1)).
For N≠M, Σ_(d|N−M)w_d≤(log_P|N−M|)^2/2≤9/2 since |N−M|≤2P²≤P³. This is a per-pair bound, no interval-length cost.
For d in dyad [D,2D), D≥sqrt P, reduced fractions are separated mod1 by ≥1/(4D²). MV primal gives sum |S|²≤(P+4D²)/m≤5D²/m. Since w_d≤c/2 and sum of dyad lower endpoints ≤2Q, Q=P^β, get A≤5c Q/m≤.71 L Q/P. Dropping restrictions on r and θ(t)≤1.01624t give D0≤1.01624(Q/L)ν([0,c])≤.073 Q/L.
For L≥10^9, (9/2)A≤3.195 L exp(−(1−β)L)<δ²/2 (use 1−β>.47, e^x≥x³/6). Thus e≤2 A D0/δ²<3·10^10 Q²/P. This proves (A), including arbitrary real P.
### 4. Effective radius grid
Let P≤P'≤(1+10^−5)P. Increasing radius preserves every positive term except lower-product shell sqrt P<d≤sqrt P'. For reduced d in shell, BT and m≥P/(2L) give A_d≤9/φ(d) since d≤P^.51. For given p the r-exponent shell interval width≤1/L contributes ν' mass≤23/L, and ν'([0,c])≤.072. Nonreduced d contribute at most two prime labels per pair with ≤P^(c+.5) pairs, total normalized weighted mass≤4L P^(c−.5)<1/L. Hence shell W weight≤16/L because 9*.072*23+1<16.
BT on interval length P/10^5 (enlarge actual gap) gives m(P')−m(P)≤2(P/10^5)/(L−5log 10), so m(P')/m(P)≤1+.00004 L/(L−12). Squared log ratio≤(1+10^−5/L)^2. Product<1.00005, hence W(P',N)≥(W(P,N)−16/L)/1.00005. When W≥U the right side>U_grid.
For each dyadic band [Y,2Y], starting at max(Y,exp(10^9)), mesh with ratio 1+10^−5 and include one point above 2Y. Less than 100000 grid radii suffice; no need for prime exactly at grid point since (A) allows real P. For P^(5/3)≤N≤P² one has 1≤N≤(P')². Each grid radius ≤2.00002Y. Applying (A) gives ≤6·10^15 Y^(2h) distinct N per dyad. Finally P≤T^(3/5) and sum dyads costs less than 50 since 2h≥.0371 and 1−2^(−.0371)>1/50. This yields (B) with deliberately generous 10^18. Radii below exp(10^9) NOT included.
## Quantitative gain / first unsupported estimate / next action
Previously O(P^(2h)) and O(T^(6h/5)) had unspecified constants and onset. We now obtain explicit finite inequalities for genuine statistics at log P≥10^9, independent of Siegel ineffectivity, by using Sedunova only for middle prime endpoint moduli and paying two logarithmic strips with weight and BT. No effective F or preprint/narrow-saturation conclusion and no single-height exclusion. First lock remains uniform actual W≤U (or genuine prime-specific incompatibility with narrow saturation), plus F, broad b>.31, complementary bands and Ω. Lean/lake absent. Exact rational certificate and finite CRT diagnostics executed; no paid API or main/workflow edits.

### Addendum (same cycle): genuine W at the semiprime-candidate cutoff
The separate sieve lane proposes h=.02408. Independently of its candidate transfer and F, the proof above works for this h with U=.001422, U_grid=.001421, μ=.0014197568 and δ=.0000011, since U_grid−μ−.00000013=.0000011132>δ. The coefficient 2·.71·.073/δ²<9·10^10 and the (9/2)A bound remains <δ²/2. The same mesh gives (U−16/L)/1.00005>U_grid and the same dyadic summation factor <50. As 100000·9·10^10·(2.00002)^.04816·50<10^18, the fixed bound becomes <9·10^10 P^.04816 and moving bound ≤10^18 T^.028896 at log P≥10^9. This unconditional genuine-statistic result does not validate the proposed semiprime cap or prove saturated-height inclusion.
