# Mur II — genuine high-pair variance on polylogarithmically shorter height windows

- **Lane/author:** harmonic / interdisciplinary, ChatGPT for PI Idriss Olivier Bado, 31 December 2026, 16 UTC.
- **Source:** e4b230d6bde6083cc03e1e53651af1db753d5737 (15 UTC, genuine high-strip Fourier variance, previous row-scale result), continuation of b31f4646f62b9cfda66ceef9a975dfb84d9e392c and eff994978a74fe216efd2d155e6bf841cb080399. No new assumption about moving targets or Ω. Source proof and latest companion notes were inspected before extending the same research branch.
- **Status:** proof proposal, with unconditional classical analytic inputs, but ineffective threshold (Siegel). Extends first fixed-row-scale L² result to every window of length ≥ P/(log P)^A, for *any fixed* A. Neither pointwise J nor Mur II closed. Full-J corollary remains conditional on previous pointwise low cap (D). No main/workflow changes or paid calls.
- **Primary sources:** Montgomery–Vaughan, Multiplicative Number Theory III (authors' draft), https://personal.science.psu.edu/rcv4/Vol3/Vol3.pdf, Cor.28.2 p.201 (PDF p.208), uniform (qT)^(12(1−σ)/5) density bound with pure log loss; Khale https://arxiv.org/abs/2210.06457, (3.3), explicit VK region for conductor q≥3 and |t|≥10; classical de la Vallée Poussin zero-free region for |t|≤10 except possibly one real zero, and Siegel bound 1−β ≫ε q^(−ε), both as in Davenport, Multiplicative Number Theory, chapters 14 and 21 (ineffective latter); Davenport §17 p.117 explicit formula; Montgomery–Vaughan MNT II, Thm 17.1 p.69 eq.(17.29), https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf, Vaughan prime exponential bound; Siegel–Walfisz theorem for arbitrary fixed log powers. The exact locations of the density and VK inequalities were checked in the primary papers; the classical low-ordinate and Siegel steps are standard inputs, not new effective estimates.

## 1. Exact claim

Use the notation of e4b230d6: L=log P, P odd prime, K=log_P N in [5/3,Kmax], Kmax≤1.68; H consists of q<r primes ≤P with u=log_P q>9/16, t=log_P r≤1, s0=597/400<u+t≤K−δ, δ=1/3000. Choose fixed τ satisfying (6/5)(Kmax−1)<τ<(5/3−δ)/2. Write M_hi(P,N)=Σ_H,t>τ 1/(qr), and

    J_hi^Λ(P,N)=P^(-1) Σ_{1≤l≤P} Λ(l) Σ_{(q,r)∈H,t>τ} 1_{qr|(N−l)} 1_{N−l odd}.

The extra parity indicator discards powers of 2 and has no effect on odd prime labels. Then for every fixed C>0, uniformly on any interval I of eligible even heights of length ≤P,

    Σ_{N∈I, N even} |J_hi^Λ(P,N)−M_hi(P,N)|² ≪_{C,Kmax,τ} P L^(−C).     (Q)

Consequently for every fixed A>0, uniformly on every interval I of eligible heights of length ≥P/L^A, the average squared error of *actual normalized prime-labelled* J_hi from M_hi tends to zero. The old theorem required length ≥cP. The inherited J_lo≤(20000/1599)M_lo+o(1) pointwise implies density-one J<.149 on each such I for Kmax≤1.6775 (τ=.8132) and Kmax=5/3+.001 (τ=.8014), using e4b230d6 constants <.1464 and <.1165. This remains a density statement only.

## 2. Upgrade fixed-AP short intervals to polylogarithmic moduli

For fixed B,ε,F>0, all d≤(log R)^B and integer h∈[R^(1/6+ε),R^.99], there is a set of O_{B,ε,F}(R(log R)^(−F)) exceptional integer starts x∈[R/2,3R] outside which simultaneously for each unit b mod d,

    θ(x+h;d,b)−θ(x;d,b)=h/φ(d)+O_{B,ε,F}(h(log R)^(−F)).   (1)

Proof: redo e4b230d6 §1 with a parameter B. T≈R^(1+ε/2)/h chosen at a good height near this value. At half-integer endpoints, the primitive-character truncated explicit formula has error O(R log^c(dRT)/T+log^c(dRT)), hence ≪ h R^(−ε/2) log^c R+log^c R. Imprimitive corrections from prime powers of primes dividing d are ≪ log d log R. Integrate zero sums via Jensen as previously; smooth Gram coefficients ≪ R R^(β+β'−2)(1+|γ−γ'|)^−2, and unit-interval zero counts O(log(dT)) yield integral ≪ R log(dT) Σ R^(2β−2). This is uniformly ≪ R L_R^(−G) for any fixed G: β≤1/2 contributes ≪ T log(dT)/R; and dT≤R^(5/6−ε/3) for large R, so Cor.28.2 gives exponent 2−(12/5)(5/6−ε/3)=4ε/5>0. For |t|≥10, Khale (3.3) gives denominator 10.3 log d+9.791 log log d+61.306 (log |t|)^(2/3)(log log |t|)^(1/3), so d≤log^B R implies distance from 1 ≫_B L_R^(-2/3)(log L_R)^(-1/3). For conductor 1 use the ζ VK region. At |t|≤10 the ordinary zero-free region gives ≫1/log(2d) except possibly a real zero; Siegel's bound with exponent 1/(2max(B,1)) gives gap ≫_B L_R^(-1/2) even for that real zero. Therefore partial summation in β gives decay faster than every fixed inverse log power, with constants ineffective. Jensen produces integrated square O_{B,ε,G}(R h² L_R^−G) for every G. Orthogonality across characters gives the same for APs, and Chebyshev + union over at most d≤L_R^B residues (take G>3F+B+2) yields (1). Prime-power contribution has total weighted mass O(√R log² R), hence integrated O(h√R log² R); Markov at threshold h L_R^−F suffices. Real x in [j,j+1) yields exactly the same interval prime counts as integer j (h integer), so the measure estimate converts to integer cardinality. This does not invoke any conjecture on large moduli or on moving targets.

## 3. Uniform local divisor-field discrepancy with log-power modulus

Freeze H^± at the extremal target values of a block I of length ≤P. Set a^±(n)=#{q,r∈H^±:qr|n} on odd n in [X−P,X+P] (X=left endpoint), and zero elsewhere. Uniqueness s0+9/16=2.055>Kmax ensures a∈{0,1}. For arbitrary fixed B,C>0 and every even d≤L^B, every odd a0 mod d, and every W subinterval of support, prove

    Σ_{n∈W,n≡a0(d)} a^±(n) = |W| M_hi^±/d + O_{B,C}(P L^−C).       (2)

Short W of length Y<P L^−(C+2) are trivial by a≤1. Otherwise write W=[U,U+Y] with U≈X≈P^K. Choose exponent mesh Δ≈L^−E1 with E1>C+3 and multiplicative r-band width η=L^−E2 with E2>2E1+C+4. Bracket angular polygon by grid rectangles fully contained in it or touching it (a thin grid boundary strip contributes O(Δ)+O(L^−G) reciprocal mass for any G by strong PNT in log mesh; at most O(L^(2E1)) rectangles, so choose prime-estimate exponent larger). Complete bands (R,(1+η)R] subdivide each rectangle's r interval, with O(L^(E2+1)) bands; discard/upper-bound its incomplete end band by a complete one. Across all q rows the number of t-grid cells per q is O(L^E1), hence the total reciprocal mass of incomplete bands is O(L^E1 η/L)+O(L^−G); the two mesh scales are separate to avoid losing the log rate here.

For each band write D0=U/R, h0=Y/D0, λ=Y/U≪η. Exact denominator D'=qv lies in [D0/(1+η),(1+λ)D0] (outer) or [(1+λ)D0/(1+η),D0] (inner). The power margins from the old proof persist with Y≥P/L^(C+2):

    1−Kmax+(5/6−ε)(τ−Δ)>0,  2(9/16−Δ)>Kmax−(τ−Δ).

First ensures h0≫R^(1/6+ε), h0≪R^.99, and second ensures D' admits at most one eligible q in each rectangle. Also v≫P^(δ/2). Upper/lower comparison at fixed lengths h_+=ceil((1+3η)h0), h_−=floor((1−3η)h0) via nearby integer starts has ≥η h0/2 such starts per failing denominator, for large P. (1) bounds bad starts simultaneously over residues; neighboring denominator starts have spacing ≫R/D0. Counting denominator-start incidences bounds bad D' by

    O((D0+R/(η h0))L^−F) ≪ D0 L^(C+2+E2−F),

since R/h0=(R/Y)D0 and R≤P. Their actual and replacement count per denominator is O(h0) (uniform even if the target congruence is ignored), so summed cost per band O(Y L^(C+2+E2−F)). Choose F exceeding e.g. 10+3C+4E1+4E2+B to absorb all cells, bands and progression losses. This explicit loss accounting replaces the fixed-mesh/iterated-limit argument in the previous cycle.

For a good D'=qv, (1) on the bracketing intervals gives prime count in each unit b mod d equal to (within upper/lower error)

    (1+O(η)+O(L^(B−F))) Y/(qv φ(d) log R).

Indeed log r=log R+O(η) in the r-band, and the slightly enlarged comparison intervals remain within relative O(η) of R even for neighboring starts. Both q and r exceed d, hence are units. For a0 odd the free v satisfies v≡a0(qb)^(-1) mod d, which also enforces odd parity even when a0 is NOT a unit. Summing over v in this residue class uses

    Σ_{V1<v≤V2, v≡c(d)} 1/v = log(V2/V1)/d + O(1/V1),

uniformly in d,c (counting partial sums differ from length/d by ≤1). Since v≫P^(δ/2), total endpoint errors are power-saving times fixed polylogs. There are φ(d) unit choices of b, canceling φ(d). After restoring missing bad denominators at the stated trivial cost, each band gives main term Y/d · Σ_q 1/q · log(1+η)/log R with relative O(η) and additive O(Y L^−F' + Y P^(−δ/2) polylog(P)); the inner and outer log widths differ by O(λ), which is power-saving and η≫λ. By strong PNT, the harmonic prime mass in the band is log(1+η)/log R+O(η²/L²)+O(L^−G) for arbitrarily large fixed G. Summing over grid rectangles and bands, the relative errors are O(η) times total mass O(1); additive errors remain O(P L^−C) after the stated choices and G sufficiently large. Boundary strip errors and incomplete band mass were bounded above. This proves (2) uniformly with growing d. No equidistribution hypothesis for an arbitrary bounded integer field is used.

## 4. Quantitative Fourier transfer

Define k(n)=Λ(n)1_(1≤n≤P)/P, k0(n)=2·1_(1≤n≤P,n odd)/P and D=k−k0. For any fixed E>0 choose B>2E+12 and set major arcs |α−a/q|≤L^B/P, reduced q≤L^B. Their combined measure is O(L^(3B)/P). To handle the complement, Dirichlet approximates α by reduced a/q with q≤P/L^F0 and |β|=|α−a/q|≤L^F0/(qP) for F0>max(B,2E+12). If q>L^F0, Vaughan's bound normalized by P is O(L^4(q^−1/2+P^−1/5+√(q/P)))≪L^−E. If q≤L^F0, SW and partial summation yield

    khat(a/q+β)= μ(q)/φ(q) · P^(-1)∫_0^P e(βx)dx +O(L^−E),

uniformly in q,β (take the SW exponent > E+3F0+10 to absorb residues and partial-summation factor 1+P|β|). Off the arcs, either q>L^B with φ(q)≥√(q/2), or q≤L^B but |β|>L^B/P. Both give main O(L^−E). The elementary totient inequality follows prime-power-by-prime-power since p^(a−1)(p−1)≥p^(a/2), except p=2,a=1, which contributes factor 1/√2. k0hat is a geometric sum, small away from q=1,2 arcs. Thus |Dhat|≪L^−E off major arcs. On q=1,2 arcs, SW and the parity geometric/Riemann sum give Dhat=O(L^−E) (prime powers of 2 contribute O(L²/P), and odd smooth grid discretization error O((1+L^B)/P)).

On other major arcs, use (2) for d=2q≤L^(B+1) and discrepancy exponent G>E+4B+10. For any cumulative subinterval W, sum (2) against e(an/q); summing the constant main over odd residues is exactly zero for reduced q≠1,2 by the geometric series over q consecutive odd residues. Hence cumulative sum ≤ O(P L^(B+1−G)). Partial summation against e(βn) multiplies by at most 1+2π |β|·(2P)=O(L^B); note the interval location need not be bounded by P because only its length enters. Therefore |ahat|≪P L^(2B+1−G). Parseval: since |Dhat|≤O(1), total nontrivial-arc contribution ≤O(P L^(7B+2−2G))≪P L^−2E. On complement and q=1,2 arcs use sup |Dhat|≪L^−E and ∫|ahat|²=Σ|a|²=O(P). Thus

    Σ_N |D*a(N)|² ≪_E P L^−2E.       (3)

For every even N in I, k0*a^±(N)=M^±+O(L^−G) by (2) with d=2. The true moving J^Λ lies between the two frozen k*a^± because kernels nonnegative. M^+−M^−=O(L^−G) for every G (polygon boundary shift O(P/(XL)), use reciprocal PNT on a fixed sufficiently fine log mesh as §3). The triangle and sandwich inequalities give (Q), choosing E> C/2. No assumption that Fourier arcs disjoint is needed for this upper bound.

Actual J_hi differs uniformly by o(1) from J_hi^Λ: prime powers cost O(P^−1/2 log² P); odd prime labels l≤P/L³ contribute O(1/L²) by crude counting for both kernels and PNT for normalization; on the other labels Λ(l)/log P=1+O(log L/L), and π(P)−1~P/log P. The fields are bounded by 1, so the approximation is pointwise uniform. For P/L^A≤|I|≤P divide (Q) by |I|/2+O(1), take C>A. For longer intervals partition into blocks with lengths between P/2 and P, using their eligible endpoints; weighted averaging gives the same conclusion. No rate is claimed for actual prime labels beyond this uniform o(1) approximation.

## 5. Scope, tests and next lock

This is distinct from broad-window first-moment bounds and from the previous fixed-q local-L² proof. The new loss accounting relies essentially on a power gap between h0 and R^(1/6), and on inverse-log rates from growing-but-polylog denominators. It does **not** give control for intervals of length P^γ, γ<1 fixed, or pointwise exclusion, because P L^−C≫P^γ for each fixed C. Increasing C with P is not licensed by the ineffective Siegel constants or SW. Finite checker below checks exponent margins, parity cancellations and totient lower bound, not zero-density asymptotics. Lean/lake unavailable. No paid calls; no rerun. First remaining lock: quantitative genuinely arithmetic spike control (or a polynomial-saving L² rate), still separate from conditional (D), Ω and full deficits.

Checker (Python standard library, finite regression only):

```python
from fractions import Fraction as F
from math import gcd
from collections import Counter
for K,t in [(F(16775,10000),F(8132,10000)),(F(5,3)+F(1,1000),F(8014,10000))]:
    eps=F(1,100000)
    assert 1-K+(F(5,6)-eps)*t>0
    assert F(9,8)>K-t
    assert F(597,400)+F(9,16)>K
    print('K,t,short length margin,unique denominator',float(K),float(t),float(1-K+(F(5,6)-eps)*t),float(F(9,8)-K+t))
for q in range(1,201):
    phi=sum(gcd(a,q)==1 for a in range(q))
    assert 2*phi*phi>=q
    for a in range(q):
        if gcd(a,q)!=1 or q in (1,2): continue
        ctr=Counter(a*j%q for j in range(1,2*q,2))
        if q%2: assert len(ctr)==q and set(ctr.values())=={1}
        else: assert len(ctr)==q//2 and set(ctr.values())=={2}
print('totient and geometric cancellation checked through q=200')
for C in (1,5,10,100):
    B=2*C+13; E1=C+4; E2=2*E1+C+5; F0=10+3*C+4*E1+4*E2+B+1
    assert E2-E1+1>C
    assert F0-(C+2+E2)-(2*E1+E2+1)>C
print('mesh, exceptional-pair exponent losses checked C=1,5,10,100')
```

Output:
```
K,t,short length margin,unique denominator 1.6775 0.8132 0.00015853466666666667 0.2607
K,t,short length margin,unique denominator 1.6676666666666666 0.8014 0.00015865266666666668 0.2587333333333333
totient and geometric cancellation checked through q=200
mesh, exceptional-pair exponent losses checked C=1,5,10,100
```
