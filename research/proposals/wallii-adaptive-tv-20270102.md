# Mur II — adaptive total-variation sparse collision theorem for actual rough squarefree divisibility
- **Author (lane):** ChatGPT harmonic/coordinator, with independent harmonic referee; PI Idriss Olivier Bado.
- **Date:** 2027-01-02 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source 2195b00ab51d0c5417570e85bc52916f32068277; sprint source 61681aa8829295d666d0c7b616861a459987b2cf.
- **Task ID:** issue #1, Mur II actual joint deficits and uniform analytic bounds.
- **Status:** proved on paper, subject to independent scientific review; unconditional sparse exceptional-set theorem for actual prime-label joint divisibility, NOT a pointwise M2/M3 bound. New quantifier: masks can change with N and can be chosen after inspecting every true incidence. Uniform over all rough squarefree moduli of product <P^beta rather than one fixed moment or one fixed mask. No assertion about weights depending on the individual label.
- **Assumptions/dependencies:** Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Thm 1 eq.(1.4), p.119, primary https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), Thm 9 (3.32), p.71, theta(x)<1.01624x, primary https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf ; ordinary PNT and elementary CRT, unique factorization. Both primary loci reopened. Parent spectral02-sparse-set-collision-20270101.md (fixed semiprime weights), wallii-global-moving-badfamily-exception-20270101.md (fixed prime weights), c34acf8bdb8b079367f73485345147212fb879f6 (local first moment with SW). No BV, SW, F, HT3, H++, or conjectural actual moment inputs in the new theorem.

## Statement
Fix B>=1, 0<gamma<=beta<1, gamma+beta>=1, and U=P^gamma, Q=P^beta, where P is a sufficiently large prime. L=log P, m=pi(P)-1, I=odd primes <=P, S(x)=m^(-1) sum_{ell in I} e(-ell x). Let D be ALL squarefree integers d>1, d<=Q, whose prime factors are >=U. (No bound on the order needed: omega(d)<=beta/gamma.) Define w(d)=prod_{p|d} (log p/L), w(1)=1, C_N(d)=#{ell in I:d|N-ell}, and
    Z_d(N)=d^(-1) sum_{a mod d,(a,d)=1} S(a/d)e(aN/d).
These are real. Define V(N)=sum_D w(d)|Z_d(N)| and T(N)=sum_D w(d)|C_N(d)/m-1/d|.

For every finite set E of h distinct integer heights in [1,P^B] where V(N)>=tau>0, the explicit finite inequality is
    tau^2 h^2 <= A [h D0+h(h-1)(exp(B)-1)],
    A=sum_D w(d)/d sum_{a*}|S(a/d)|^2,
    D0=sum_D w(d).                                             (1)
In particular, A<=(2P/U+8Q)/m<=10Q/m, D0<=8Q/L for L>=2, and T(N)<=8V(N) for all N. Provided 10Q/m*(exp(B)-1)<=tau²/2, m>=P/(2L),
    #{N in [1,P^B]: V(N)>=tau} <= 320 Q²/(P tau²).              (2)
Thus for any fixed 0<=a<(1-beta)/2, all but at most 20480 P^(2beta-1+2a) integer heights in [1,P^B] satisfy
    T(N)<P^(-a).                                                (3)
The coefficient 20480 comes from tau=P^(-a)/8; strict absorption eventually holds for fixed B,beta,a. No explicit starting P0 computed. This is simultaneously for every real N-dependent mask f_N(d) with |f_N(d)|<=1: |sum_D f_N(d) w(d)(C_N(d)/m-1/d)|<=T(N). It is NOT uniform over choices f(N,d,ell) on individual labels, and does not bound any particular exceptional N.

## Proof / new adaptive step
For each N,d choose sigma(N,d)=sign Z_d(N), with any choice at zero. More generally arbitrary real |sigma|<=1 may be used in the following calculation. Let T_d(a)=sum_{N in E} sigma(N,d)e(aN/d). Cauchy over (d,a*) with weights w(d)/d gives (tau h)^2<=A sum_D (w(d)/d) sum_{a*}|T_d(a)|². Crucially sigma varies with d; nevertheless adjoining nonprimitive modes is allowed for each d individually (sum of squares). Orthogonality yields
    (1/d)sum_{a mod d}|T_d(a)|²
    =sum_{N,M in E,d|N-M} sigma(N,d)sigma(M,d)
    <=sum_{N,M in E,d|N-M}1.
For N=M sum of w is D0; for N!=M, Delta=|N-M|>0, squarefreeness and positive weights yield
    sum_{d in D,d|Delta} w(d)
      <= prod_{p|Delta}(1+log_P p)-1
      <= exp(sum_{p|Delta}log_P p)-1 <= exp(B)-1.
This bounds every pair, including adversarial common-residue sets, and proves (1). No union over signs or cutoffs, no assumption of independent rows. This is the exact gain over fixed-weight collision notes.

For A split d into dyads D_j=2^j U. Primitive fractions distinct and 1/(4D_j²)-separated. MV Thm1 with actual sequence m^(-1)1_I gives sum |S|²<=(P+4D_j²)/m. As 0<=w(d)<=1, sum the dyads: sum P/D_j<=2P/U and sum 4D_j<=8Q. Let H=sum_{p<=Q}log p/(p L). Partial summation with Rosser–Schoenfeld gives H<=1.01624(1+log Q)/L<=1.52436<2 for L>=2. For D0 choose the largest prime p of d, write d=pr. Sum its weight over p<=Q/r <=1.01624 Q/(r L); dropping other restrictions on p and r, the sum of w(r)/r over squarefree r with factors <=Q is product(1+t_p/p)<=exp(H). Consequently D0<=1.01624 exp(1.52436) Q/L<8Q/L. The finite absorption in (1) gives h<=2 A D0/tau², then m>=P/(2L) proves (2).
Exact grouping of Fourier frequencies by reduced denominator gives C_N(d)/m-1/d=sum_{e|d,e>1}(e/d) Z_e(N), with e in D. By absolute values and positivity,
    T(N)<=sum_{e in D} w(e)|Z_e(N)| sum_{r: er in D,(e,r)=1}w(r)/r
        <=exp(H)V(N)<8V(N).
No reduced residue hypothesis, including d sharing factors with N. Taking tau=P^-a/8 proves (3) since Q L/P=o(P^-2a). Only the numerical m and absorption thresholds are needed for finite application; no uniform pointwise conclusion follows.

## Quantitative applications, scope
- beta=.77, gamma=.23, a=.01 gives one exceptional family of O(P^.56) heights for ALL choices of low-product rough joint prime-factor tests (order at most 3), including moving angular/marked masks selected from actual N. For fixed tolerance exponent .54 as in parent, but now all tests simultaneously. In particular each subcollection of these moduli has absolute error <=P^-.01 outside the SAME set; no union over a grid. Product >=P high-high M2 pairs are not in D.
- gamma=.5, beta=1-xi, xi<.5 gives only actual single high prime divisors. Previous c34acf8 full-band first moment now admits a global power-exception bound: choose fixed 0<epsilon<=1/3, 0<eta<=1; xi=min(epsilon/8, eta epsilon²/64, eta/8), Q=P^(1-xi). The uniform terminal bound of the audited moving-radius first-moment proof §2 (same Selberg harmonic cofactor argument with upper P instead of 2P) gives terminal log mass/P <=(8+o)xi/(epsilon-xi)^2<eta/5. Mertens and PNT give truncated baseline .5-xi+o. Take T(N)<eta/4. By (2) with tau=eta/32, at most O_{epsilon,eta}(P^(1-2xi)) total exceptional even heights in the entire band [P^(5/3),P^(2-epsilon)] (not only each P-block). This uses no SW and is a direct new consequence of adaptive sparse collision; old BadFamily exceptional estimates are separate and not claimed improved. No effective numerical P0 and no elimination of exceptional heights.
- Important: the previous compensated fake bounded row function is still a countermodel to inference from generic AP+L²+row weight. Here the exact expansion and arithmetic kernel require actual divisibility, so the new argument does not reuse that failed inference.

## Independent alternative (harmonic lane, not needed for (1))
For a block I0 of length P..2P, J=I0-[1,P], F(n)=sum_{d|n,d in D} w_d, h0=sum_D w_d/d, H(n)=(F(n)-h0)1_J with |w_d|<=1 (fixed). Bound F on J by 2^(2/gamma), since n<P². Major arcs a/b, b<=R=P^delta, |alpha-a/b|<=2R/(bP), delta<min(gamma,1-beta,.4). As d<=Q and coprime b, for b>1 |sum_{n in J,d|n} e(alpha n)|<=O(1/||ad/b||), because beta offset times d=o(1/b). Summing ALL integers d<=Q in each residue gives O(Q log b). Baseline h0 bounded, same bound. At b=1 each q-grid geometric sum minus normalized whole-grid sum is O(1) when |alpha|d=o(1): compare denominators to -2pi i alpha d and round two integration endpoints by <d. Hhat=O(Q) there. Hence major arc L² energy <=O(Q² R² log²P/P), Cauchy against Lambda norm O(sqrt(P log P)) yields O(Q R log^(3/2)P)=o(P) pointwise. On minor arcs Dirichlet with floor(P/R) gives b>R and b<=P/R and |alpha-a/b|<=1/b². Vaughan (Mathematika 24 (1977) 135–141, §3 p.137–138, primary https://personal.science.psu.edu/rcv4/personal/Publications/on_the_distribution_of_p_modulo_1.pdf , the explicit displayed bound with H=J=J'=1, log^7) gives |Lambda hat| << P R^-1/2 log^7P. Plancherel => O(B P^-delta log^14P) exceptions in each block length B>=P (partition into P..2P blocks), fixed tolerance. Standard sharpened log^4 formula would give log^8, but we record primary-supported log^14. This independent derivation is weaker than (2) in the present range; useful for alternate spectral formalization; no false claim of stronger cardinality. For local major arcs from 1248 sampled geometric sums at P<=200003 (xi=.32,delta=.29), max |Hhat|/(Q log(2b))<=.042; central per-divisor error<=1.526, finite float check only.

## Tests, dependencies and next lock
Companion adaptive-collision-check.py uses rational weight floor(64 log_P q)/64, exact Ramanujan expansion of both energies (no numerical complex phases). Executed 100 adaptive/signed cases, 39239 row/modulus CRT identities, 7531 off-diagonal collisions for P up to 2003, including close sets; no failure. No asymptotic inference. Main and workflow unchanged. Lean finite adaptive mask / prime log product candidate separate; analytic theorem not formalized.
First unsupported step: extend actual joint product moduli above P or derive pointwise exclusion of the remaining exceptional heights using arithmetic of those heights. No generic AP improvement alone is a solution. 
