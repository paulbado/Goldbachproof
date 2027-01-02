# Mur II: marked full-level audit and finite-support polynomial improvements

- **Author (lane):** ChatGPT coordinator + independent referee (mark_referee); arithmetic/sieve lane distinct from row-point lanes.
- **Date:** 2027-01-02 UTC, 01h cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint head 0fa499ed81cc268361179cf372016b7db73ab361; original marked candidate e9bd19cd4ad76209689d3dc55667a58c7f399cbd.
- **Task ID:** issue #1 / HT3 lower-t balanced strip; M2/M3 Lean-first.
- **Status:** audited partial analytical transfer **relative to the inherited unmarked HT3 estimates**; exact finite-cover algebra proved independently. Not an effective uniform global R estimate. No global ledger change.
- **Assumptions:** inherited smooth dyadic HT3 proof (200c87e839885a5363fd20e0153464c13f3c03d7, conjugated-dual and extended-family Gram); Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), p119, Thm 1, (1.4); van der Corput derivative estimates (Elkies notes pp1–3); Ford, sieve notes 2023, pp45–46 Thm4.1 and Lemma4.3 (https://ford126.web.illinois.edu/sieve2023.pdf#page=45); uniform fixed-exponent Mertens; prior marked note wallii-marked-full-level-20270102.md.
- **Dependencies:** previous note's variables and normalized divisor-bounded coefficients; smooth partitions, fixed number of markers. Independent referee checked the inherited L_M extension but this is not a kernel-verified analytic theorem.

## Statement

Write K in [5/3,1.68], .5<=u<=t<t0=K-1+2e_old, e_old=10^-5, s=u+t>=1.275. e=10^-6, H=K-1+e, L_H=1-K/2-2e, tiny kappa=10^-10. For s>1.295 the inherited low sieve level is L_M=(9-5K)/8-9e_old/4. For s<=1.295 use the previous L0. For fixed marked dyads with exponent sum j, sufficient adaptive conditions for full level L_H are

    alpha >= max(.001,H-t+.0005),
    alpha <= j <= min(K-s-H/3-.0034,(4-s-3t)/4-.002).

The number of marks is fixed (here <=7). For comparison with the previous specific degree2/degree5 marked envelope using L_M, there is a further integrated saving >0.0003 on s>=1.295. This is a saving in an upper cap, not a lower bound for actual R, and does not assert that the old or new envelope closes Mur II.

## Proof or derivation

### Repair required by independent referee
The old residual cutoff w_V(p1...pm n/V) is not separable. In each fixed compact dyadic physical support choose a smooth w_n(n/V') equal to one on the entire admissible residual support, V'=V/(product F_i). The old cutoff was also one there. Thus this replacement is an exact equality both for the sequence and its main term, not an approximation based on independence; this permits the A*C and B*markers grouping. All ratio supports fixed, derivative bounds uniform. Low Poisson zero mode for modulus d coprime to markers gives X/d times product omega_p/p; if p|d and p∤N, there is no solution. Sum over d:p|d with divisor-bounded weights /d is P^{o(1)}/p. This gives P^{1-alpha+o(1)} discrepancy after summing over markers. Diagonal repeated p costs sum_p(P/p²+1) times P^{o(1)}, since there are only boundedly many high factors in a row; ell=0 is separate as in old note.

High hybrid exponent for primitive good terms:
 E=-a-D+[(2a+h-K+t+j+D)_++(2a+h-t-j)_+]/2.
For both arms active E<=a+h-K/2-D/2<=-e. First alone E=(h-K+t+j-D)/2 <=(t+j-1+e-D)/2; from j<=K-s-H/3-.0034 and s>=1.275, t+j<=.855 (a deliberately loose bound), hence <-.072. Second alone <=(H-t-j)/2-D<=-.00025. Neither E=-a-D. For tiny a+D<kappa, w=K-s-j-D and w-H/3>=.0034-kappa, so the C third derivative exponent <=-.0017+kappa (other branch <=-.01/6). It supplies P^(-.001) as required in the old A*C block Gram; B*markers has length exponent t+j>H and divisor-bounded normalized coefficients. Active Gram exponent <=-.008+4e+4kappa+3*.0002<-.007395; inactive <=2*.680001-3*.59498+.0006<-.4243. Low Poisson residual slack K-s-j-L_H-.01>.0489.

Bad imprimitive markers p_i|l: fix bad primes first; sum l:b,p_i|l of 1/l <= (1+log P)/lcm(b,product distinct bad p_i). Each distinct bad prime outside b sums reciprocally to O(1), while each p|b gives O(1) choices since alpha>=.001. Repeated bad primes are grouped: summation loses full normalization P^{-j_b} even when the distinct primes are fewer. Replace exterior exponent by -a-D-j_b and second arm t+j_g (good exponents). Both active <=a+h-K/2-D/2-j_b/2; first alone <=(h-K+t+j_g-j_b-D)/2; second alone <=(H-t)/2-j_b-D<=-.00075 if any bad marker (using alpha>=H-t+.0005 and alpha>=.001); neither <=-j_b. p|g,p|c cases excluded because p∤N and coprimality. Consequently errors retain a power saving with fixed parameters. The original bands were checked separately by the referee using their exact endpoints and old margins; the adaptive conditions are sufficient and need not include every endpoint of the original bands. Independent referee found no additional gap within the inherited HT3 argument after this cutoff correction.

### Finite support improves the polynomial cover
Let n be the number of marked distinct divisors of v=(N-ell)/(qr), or the sum of independent Bernoulli thinning variables of probabilities omega_p on the actual finite set of such divisors. There is no probabilistic assumption about actual primes. Since v<=2P^{K-s}, for fixed alpha the integer number of available marks is <=B for all sufficiently large P. B=9 for s<=1.305, alpha=.043; B=12 for s>1.305, alpha=.029; B=45 and 42 respectively for alpha=.009. In each case (B+1)alpha>K-s uniformly. For a vector a write A(n)=sum_i a_i binom(n,i), with binom=0 for i>n. The following exact rational coefficient pairs satisfy A>=0, Bpoly>=0, A+Bpoly>=1, on every integer 0<=n<=B:
* 9: a=(1,-1,1), b=(0,1,-2/8).
* 12: a=(1,-1,1), b=(0,1,-2/11).
* 45: a=(1,-1,1,-68/75,47/75,-1/15), b=(0,1,-1,68/75,-47/75,149/630).
* 42: a=(1,-1,1,-1,1,-5/42), b=(0,1,-1,1,-1,2/3).

The supplied exact Fraction script verifies every integer (not floating-point inequalities). In degree2 the high polynomial is explicitly n(B-n)/(B-1). Thinning gives E binom(n,i)=sum_{distinct unordered i} product omega, so signed coefficient terms retain exact marked divisor main/errors at their common level. Use the nonnegative low polynomial with the L0 sieve and high with L_H; at surviving odd primes both squares are one. Main cap with lambda=log(beta/alpha) is
 (2/L0) sum_i a_i lambda^i/i! + (2/L_H) sum_i b_i lambda^i/i!.
This follows by Mertens and exclusion of repeated prime factors, not distributional independence. Degree2 gain over the previous specific degree2 cap = (2/L_H)lambda²/(B-1). Degree5 coefficients were located by finite LP but only feasibility is certified, not optimality.

### Additional near-edge degree7 band
Take t>=K-1-.002, alpha=.003, beta=.012, lambda=log4, all 1..7 marks j<=.084. Uniform Jmax>=.08989 for s<=2t0: first condition minimized at K=1.68,s=2t0; second >=.147975. t+j>=H+.0005 and alpha>=.001. Let T_d(lambda)=sum_{i=0}^d(-lambda)^i/i!. Use even Bonferroni low polynomial (degree6) and odd complement high polynomial (degree7). Main cap = (2/L0)T_6(log4)+(2/L_H)(1-T_7(log4)). Numerically T_6=.2516597365, 1-T_7=.7502926134. This is a separate allowed band, not extrapolation of the original multiplicity weights.

## Quantitative gain (exact brackets)

For s>1.295, C0=2/L_M>=24.0064, 12<=CH=2/L_H<=12.5002. Atanh 24-term rational log brackets with positive geometric tail prove:
- degree2 gain >.315 for lambda=log(68/43), B=9; >.210 for log(45/29), B=12.
- degree7 gain over prior degree5 cap >1.5 for old lambda=log(8/3) and >2.8 for log2, by separate C0 lower and CH upper bounds (low difference positive, high difference negative).
Four disjoint domains, all inside prior marked region: on 1.295<s<=1.305 and s/2<=t<K-1-.008, integrate min width at K=5/3, weight 1/(ut)>=4/1.305². For s>1.305 and s/2<=t<K-1-.008, triangle area at least (2*(2/3-.008)-1.305)^2/4, weight >=1/.68002². For near t>=K-1-.002, use s in (1.295,1.305] and (1.305,1.32], respectively: width .00202, both satisfy s/2<=t, weights as above. Exact rational lower bounds of gains summed (the supplied script) = .00033602477... >.0003. This uses the particular inherited marked envelope, not improvement over every possible alternative cap (take the min of all available caps in the final ledger). No effectivity.

## First unsupported estimate / gaps

Uniform pointwise R(P,N) below the deficit threshold still missing; no assumption equivalent to that conclusion is introduced. Full transitive analytic HT3 proof is not yet formalized in Lean. A separate Lean file M23MarkedOptimization.lean on existing moment branch is for finite covers and scalar adaptive inequalities only, not a proof of the analytic bound. No local lean/lake executable; ordinary existing PR CI only. See cycle status for exact SHA and CI state.

## Next action

Integrate the minimum of all certified relative caps, including the cutoff repairs; seek analytic improvement in the remaining high-t/low-product complement and a pointwise estimate rather than a density upgrade. More polynomial optimization is possible but cannot be assumed to solve the remaining global gap.
