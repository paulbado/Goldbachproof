# Mur II — mixed moment of canonical exact-double and pure-high triple owner stars
- PI Idriss Olivier Bado; cycle17 harmonic/polymath lane; Jan 2, 2027.
- Source PR121 f65832ed97dc8464a041f12b517d132868cc5bcf, main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Status: necessary pointwise uniform asymptotic paper deduction from earlier analytic branch estimates for hypothetical actual BF, not closure. Finite transfer proved below with exact-rational constants. No H++, F, EH, effective P0, or Lean certification.
- Dependencies: cycle15 `wallii-full-high-bathtub-wedge-20270102` (H>.287m and canonical full-high switch); cycle13 full-high switch §A only; earlier robust polylog core; PNT/Mertens. Cycle16 exact-double density and rough triarm checked for novelty. The new step is to spend the reciprocal-degree reservoir **once across disjoint exact-2 and exact-3 cohorts** on their differently normalized star moments, and exploit a smaller high-prime band on genuine triples.

## Setup and theorem
Let P prime→∞, N even with K=log_P N in [5/3,42/25], L=log P, m=π(P)−1. Hypothetical actual BF: all N−i (i odd prime ≤P) are P-smooth with prime factors <P. Work on the existing (1−o(1))m robust core C in which all prime powers are ≤P/L^5 and each supported high prime q>sqrt P has c_q=n_q−1≥floor(L^3) other owners; n_q is the number of C labels divisible by q after subtraction from N. There are at most three distinct high factors, all simple. H is the ≥2-high subset; v_i is the canonical low quotient after dividing by ALL high factors. B_β={i∈H:v_i>P^β}; its exact-double and true-triple subcohorts D_β,T_β have normalized densities d,c. By the cycle15 H-bound and full-high switch, for each fixed β in (0,.5),

d+c ≥ .287+2 log(1−2β)−o(1).

All asymptotics below are uniform in actual BF (N,P) in this compact sector, using fixed β and earlier uniform estimates. Define W_D and W_T to count genuine ordered 2- and 3-arm stars with centers respectively D_β,T_β, each arm selecting one other prime owner in C of its high factor, ordered by increasing high prime. They count ordered triples and quadruples of distinct labels respectively. Define the mixed normalized quantities

A = N W_D/(m^3 P^β),     B = N W_T/(m^4 P^β).

For the following fixed cutoffs, either W_D > C_D m^3 P^β/N or W_T > C_T m^4 P^β/N; in the stated alternative the relevant density is strictly greater than η. In either case A+B > C_mix simultaneously.

| β | η | C_D | C_T | C_mix |
|---:|---:|---:|---:|---:|
| .03 | .0815 | .0045 | .0659 | .0362 |
| .05 | .038 | .00045 | .0045 | .00337 |
| .06 | .0155 | .00003 | .00015 | .000182 |
| .065 | .004 | .00000053 | .00000077 | .00000226 |

This is a true high-only third arm when T branch is realized (distinct from the earlier unconditional two-high+rough low third arm). In the D branch the full quotient is exactly (N−i)/(qr), without omitted third high; the statement does not guarantee either particular alternative. The mixed inequality is a simultaneous necessary bound in either alternative, stronger than separately charging the full reservoir to each subtype. In terms of prior L-normalization, m^3~m P^2/L² and m^4~m P³/L³. The displayed strict constants are in exact m-normalization; replacing by L-normalization requires decreasing a constant slightly (or retaining strict margin from the checker).

## Finite transfer and proof
For a center i, write q_1<...<q_k for its entire high factor set (k=2 or 3). Other-owner fibers of distinct q_j are disjoint: if two labels i,j shared distinct high q,r, then qr|i−j yet qr>P>|i−j|. Thus selecting one other owner of each q_j produces distinct labels and exactly ∏ c_{q_j} choices per center, additive across centers. Set x_{ij}=q_j c_{q_j}/m>0. Let u=(1/m)∑_D∑_j 1/x_{ij}, v=(1/m)∑_T∑_j 1/x_{ij}. Each q selected at most n_q times across the **union**. Uniform robustness n_q/c_q=1+O(L^−3), and reciprocal prime Mertens on [sqrt P,P] imply

u+v ≤ (1+O(L^−3))∑_{sqrt P<q≤P}1/q = log 2+o(1).

For T_β, each high prime q has two others >sqrt P, and q times both times v_i=N−i<N. Therefore each q<P^(K−1−β)≤P^(.68−β). The triple-only reciprocal sum satisfies the sharper

v≤log(2(.68−β))+o(1) =: R_T+o(1)

by exactly the same counting, restricted to this fixed interval. No distribution in modulus qr or qrs is asserted. The canonical product ∏q_j < N/P^β for every selected center, so
A ≥ (1/m)∑_D x_{i1}x_{i2}, B ≥ (1/m)∑_T x_{i1}x_{i2}x_{i3}.

For arbitrary finite h positive k-tuples x, AM–GM on reciprocals yields ∏x≥ k^k/(∑1/x)^k per row. Jensen on s↦s^(−k) then gives
∑_i∏_j x_{ij} ≥ k^k h^(k+1)/(∑_{ij} 1/x_{ij})^k.
(If h=0 use 0 instead, not division by 0.) Alternatively Hölder gives the same inequality. Hence
A ≥ 4d³/u² if d>0,  B ≥ 27c⁴/v³ if c>0.
Equivalently, including empty cohorts by continuity,
d ≤ (A/4)^(1/3)u^(2/3),   c ≤ (B/27)^(1/4)v^(3/4).

These two inequalities with the shared reciprocal caps give a feasible-region restriction on any proposed simultaneous upper bounds for (A,B). For individual alternatives, the exact-rational checker gives .287−2[-log(1−2β)]>2η and 4η³/(log2)²>C_D, 27η⁴/R_T³>C_T. Thus d>η or c>η, proving the corresponding count.

For the simultaneous bound, for any positive rational μ_D,μ_T put a=3 μ_D/2, b=4 μ_T/3. Weighted AM–GM yields
d ≤ A/(12a²)+2au/3 = A/(27μ_D²)+μ_D u;
c ≤ B/(108b³)+3bv/4 = B/(256μ_T³)+μ_T v.
Indeed the first is AM–GM on (A/(4a²),au,au), the second on (B/(27b³),bv,bv,bv); all nonnegative, including empty cohorts. Let λ=max(1/(27μ_D²),1/(256μ_T³)). Then
d+c ≤ λ(A+B)+μ_D(u+v)+max(μ_T−μ_D,0)v
 ≤ λ(A+B)+μ_D log2+max(μ_T−μ_D,0)R_T+o(1).
Thus the mixed moment lower bound holds with explicit rational μ choices:
| β | μ_D | μ_T | certified lower for A+B (approximate, from lower bound arithmetic) |
|---:|---:|---:|---:|
| .03 | .157 | .157 | .0362156270 |
| .05 | .0731 | .0826 | .0033774627 |
| .06 | .0266 | .0421 | .0001826165 |
| .065 | .006 | .0156 | .0000022638 |
The strict C_mix constants follow, all with nonzero margin. For a future Lean polynomial AM–GM transfer without real roots, the exact identities (x+2y)^3−27xy²=(x−y)²(x+8y) and (x+3y)^4−256xy³=(x−y)²(x²+14xy+81y²) are nonnegative for x,y≥0, giving the requisite monotone cubic and quartic comparisons; no executable Lean claim is made. There is no independence assumption. The pointwise term u+v prevents charging Mertens twice and allows weighted combination of a second and third owner moment.

## Audit, source coverage and first open lock
- Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), theorem 2 eq. (1.10), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; primary PDF reopened. Applies to coprime residue and y>k, used in inherited supply/budget derivation, not for qrs.
- Vaughan, *The Bombieri–Vinogradov theorem*, §1 p.3 displayed max reduced residue/sup y≤x error bound x(log x)^−A + x^(1/2)Q(log(xQ))^6, https://personal.science.psu.edu/rcv4/Bombieri.pdf ; primary PDF reopened. Gives ordinary BV (cutoff sqrt x / sufficiently large log power) inherited in canonical low switch. Reflected large target N beyond ordinary modulus level still unsupported.
- PNT/Mertens and exact elementary AM–GM/Jensen: dictionary above, all intervals fixed, no newly asserted analytic input. Numerical checker `goldbach_poly17.py` uses rigorous rational log tails and 750 finite exact-rational regressions; these are supplementary to the finite proof, not proof of arbitrary P. No Lean/lake executable in this session; analytic inherited dependencies not recertified.
- First remaining lock is a genuine uniform mixed upper for the actual arithmetic W_D and W_T below the feasible region (or a contradiction for each alternative using arithmetic not generic hypergraph combinatorics). Cannot infer which branch occurs, nor infer Goldbach, Ω, or M2/M3 closure. No paid call/rerun or edits to main.
