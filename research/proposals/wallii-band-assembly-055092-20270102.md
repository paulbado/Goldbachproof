# Mur II — finite band assembly reaching global exponent 0.55092
- PI Idriss Olivier Bado, coordinator/referee, 2027-01-02 13 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, PR121 778bec841c8a00008e13bce86cd096621d59171b; same-cycle transfer note  e0fe670ab99802b4700ec1b93c216a4a4063ea6a (strong-global-exception-count).
- Status: paper parameter extension and finite union of fixed bands, dependent on prior stationary CRT reciprocal terminal estimate (cycle11 §§3.3–5, audit cycle13) and elementary fallback as specified below; neither formal proof of analytic input nor individual exclusion. No H++, F or conjectural distribution input. No computed starting threshold.

## Claim
The number of distinct even heights N≤X for which some prime P satisfies P^(5/3)≤N≤P² and actual BadFamily(P,N) is O(X^.55092), subject to the above previous analytic paper inputs. The same-cycle independent elementary fallback .55884 does not need the stationary CRT refinement; retain it if that refinement fails audit. This is NOT a count of binary Goldbach exceptions and cannot prove absence of one BF.

## 1. Parameter audit
Use exact stationary phase and CRT bound (10) of wallii-unweighted-reciprocal-terminal-20270102 §§3.3–4, with variable parameters (a,b,σ,h,u,θ,δ). All prerequisites: a−σ−3/2>0, 2(1−δ)−b−h>0, 0<θ<1, 0<u<1/4, h>σ>0, T=P^(1−δ) satisfies T²>N. First condition gives F/B grows as a power and hence F'≥1 for every shift; second gives R~min(B,x/(Fd1^θ)) grows as a power, with F'≤CM. Uniform squarefree CRT/Weyl-Weil normalization, ET finite Fourier truncation and Selberg proof unchanged. All 9 exponent expressions in earlier §4 now evaluated on each closed [a,b].
  
|a|b|σ|h|u|θ|δ|terminal anomaly margin lower|count power (1−2δ)/a|
|---|---|---|---|---|---|---|---|---|
|5/3|1.67|.1184|.1185|.237|.782|.0409|.00195732|.55092|
|1.67|1.68|.117|.1171|.236|.731|.0405|.00358133|.55029941|
|1.68|1.70|.1141|.1142|.230|.623|.040|.00425357|.54761905|
|1.70|1.74|.1084|.1085|.218|.393|.039|.00484200|.54235295|
|1.74|1.78|.1027|.1028|.207|.137|.0385|.01373270|.53045978|

The maximum of the nine exponents in EACH row is .9999, with strict margin .0001. The exact checker lists shift margins (.1297,.1219,.1058,.0735,.0402) and phase margins (> .048). Use collective P^ε with ε<.00005. All exponents are rational checks, not empirical asymptotics. The terminal anomaly margin is a−1+δ−(2/σ)(δ+δ²/[2(1−δ)]), lower bound via log series. No extension of a theorem from an average to a pointwise distribution.

On [1.78,1.83] use elementary fallback (8) only with σ=.0845,h=.0846,u=.18,δ=.03. All 8 exponents ≤.9999, shift margin .0254 and anomaly margin >.08896. Count power .94/1.78=.5280898877. On [1.83,2] use prior near-square moving-prime exceptional bound, giving O(X^(100/183)log²X), strictly smaller than X^.55092. All bands have fixed endpoints and overlap only boundaries.

## 2. Exact transfer (same-cycle poly proof)
For each band, total all-row high first-prime mass ≥(K−.5−o(1))m by BV/BT low-power bound, which works for every b≤1.83<2: repeated high prime powers contribute o(P) via convergence and prime-power count O(sqrt(N)log N). Remove terminal q>P^(1−δ) at cap (2/σ)(−log(1−δ))m. The remaining positive part of deviations from m/q has weighted sum at least the tabulated margin times m, by Mertens on (sqrt P,P^(1−δ)]. Choose common smaller anomaly constant .0015; all strict margins exceed it. Fix a sufficiently fine finite geometric grid of upper prime radii P'≥P with P'/P≤1.0001; PNT ensures such primes uniformly eventually. On enlarged fixed label set to P', the positive-part difference loses at most (m'−m)Σ 1/q≤.0002m over original moduli; normalization by log P' costs 1+o(1). Enlarge band to sqrt(P'/1.0001)<q≤P'^(1−δ). The fixed-label anomaly hence exceeds .001m'. Apply exact nonlinear sparse collision and MV dyadic variance: if e distinct heights exhibit anomaly, (.001m'e)^2≤(4+o(1))m'Q'[eπ(Q')+3e(e−1)] where Q'=P'^(1−δ). Four distinct q>sqrt(P'/1.0001) cannot divide a difference <=P'^b for b<2; absorb e² since Q'/m'→0. Get e=O(Q'^2/P'). Finite grid gives O(Y^(1−2δ)) for P∈[Y,2Y]. Dyadic Y≤X^(1/a) gives O(X^((1−2δ)/a)). Constants finite and may be enormous; no dependence on chosen N or P once band fixed.

Primary references and proof dictionaries same as pinned terminal and nonlinear sparse collision notes: Montgomery–Vaughan 1973 Thm1 (1.4) and Thm2 (1.10), Graham–Kolesnik derivative tests Thms2.1–2.2, Vaughan BV at ordinary square-root level, ordinary PNT/Mertens. Weil used only on genuinely nondegenerate squarefree CRT factors in previous stationary proof; not on degenerate frequencies or arbitrary composite moduli. The assembly strictly depends on that paper proof and prior low-mass bound. Use elementary fallback standalone if uncertain. First remaining lock: an individual obstruction even for a single member of this much smaller exceptional set. No effective or universal conclusion; no paid workflow rerun.
