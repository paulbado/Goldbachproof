# Lemma Ω — prime-only sparse exceptional set, simultaneous real cutoffs, explicit lower-band count
- Author: ChatGPT polymath lane, PI Idriss Olivier Bado; 1 January 2027.
- Source main: `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`. Parent results: Ω factorable-tail and grid (`omega-factorable-uniform-20261231.md`, `d812fcbf7b1b4ed68c4c71bdd882041cded5029a`; high-tail source `d064488ee4a50143489b4349c3a786313fb71173`, Proposition F v3 `1189a8bfe1d13819d3fd810ac5a9c125089bd5db`); sparse collision `4c717f1cfbeb180390353e7437b4c91e1af2745c`; effective elementary weighted Mertens harmonic05 `2e75a25bc12379fd9e771fe5554bbaccc82c2a46`. Sprint base: `2f44726d9c2d17707fbaec1595c52e6094a9047a`.
- Task: Ω, not angular narrow saturation or Mur II deficits. Earlier Ω moving-cutoff exceptional count O((M X^(-1/(2−ε)) + X^.48912)log²X) used the interval-length term of the second additive large sieve. Transfer arithmetic sparse collision to genuine weighted prime moduli, allowing the enlarged-radius windows; optimize the θ cutoff with a smaller fixed positive margin. No duplicate of semiprime/multifactor collision note, which assumed factors ≤sqrt P and used lower Fourier-mode analysis.
- Status: unconditional explicit sparse count for genuine prime incidence on the lower band; conditional asymptotic attachment to Ω using the previously audited F tail. Neither pointwise Ω nor Goldbach proved. No reruns, paid calls, main/workflow edits.

## Statement
Let ε∈(0,1/3], X≥exp(2·10^9), and set θ=.9074, γ=.0001. For every real P, even N, denote

    R_θ(P,N)=Σ_(sqrt(P)<q≤P^θ, q prime) log q · #{odd primes ℓ≤P: q|(N−ℓ)}.

Then among integers N∈[X,2X] (in particular even heights), the number for which there exists any real P with N^(1/(2−ε))≤P≤N^(3/5) and R_θ(P,N)>(θ−.5+γ)P=.4075P is at most

    2·10^16 X^.48888.                                                   (1)

The same bound holds after restriction to any subset of the heights, including an interval of M terms or any progression, by intersection with the *one common set*, independently of the choice of P. No M term, log factor, or union over all prime cutoffs.

Conditional on the inherited uniform F-tail bound as in `omega-factorable-uniform-20261231.md` §1, for every fixed ε and sufficiently large X depending on ε and its error threshold, (1) also bounds the number of eligible heights for which some real P violates R_1(P,N)≤(K−.5−.002)P. No effective onset claimed for this last inference.

## Proof of sparse bound at a fixed enlarged radius
Uniformly in Y≥exp(10^9), r∈[1,2], 1/2<θ<1, write L=log Y, Q=Y^θ, m=π(Y)−1, and restrict moduli to odd primes sqrt(Y/r)<q≤Q. Put t_q=log q/L, A_q(N)=n_N(q;Y)/m, C=Σ t_q/q, F=Σ t_q A_q. The result for general r here compares to the exact finite center C, not an asymptotic center. The case of interest has r=1+10^-5.

Define S(x)=m^(-1)Σ_(ℓ odd prime≤Y)e(−ℓx). Since each q is PRIME, all nonzero Fourier classes are primitive (no lower modes):

    Z(N)=F(N)−C=Σ_q (t_q/q)Σ_(1≤a<q) S(a/q)e(aN/q).

This is real. Let E be a finite set of distinct integers 1≤N≤Y² with |Z(N)|≥δ>0, s=|E|. For s=0 there is nothing to show. Choose σ_N=sign Z(N). Weighted Cauchy, then enlarging the positive second energy to include a=0, gives

    δ²s² ≤ A Σ_q (t_q/q) Σ_(a mod q)|Σ_(N∈E)σ_N e(aN/q)|²,
    A=Σ_q(t_q/q)Σ_(1≤a<q)|S(a/q)|².

Congruence orthogonality yields the diagonal sD0, D0=Σ_q t_q, and off-diagonal Σ_(N≠M) σ_N σ_M Σ_(q|N−M)t_q. For distinct positive heights Δ=N−M ≠0, |Δ|≤Y², unique factorization gives Σ_(q|Δ)t_q≤log |Δ|/L≤2. When |Δ|=1 the sum is zero. Therefore

    δ²s² ≤ A(s D0+2s(s−1)).                                          (2)

Partition primes into dyads [D,2D), D≥sqrt(Y/r), sum of lower endpoints ≤2Q. Nonzero reduced fractions a/q in a dyad are distinct and circularly separated by ≥1/(4D²). Montgomery–Vaughan Thm1 (1.4), with sequence supported on 1≤ℓ≤floor Y and squared norm 1/m, implies Σ|S(a/q)|²≤(Y+4D²)/m≤6D²/m. As t_q≤1 and q≥D, A≤12Q/m. Rosser–Schoenfeld (3.5) at Y≥exp(10^9) gives m≥Y/(2L), and θ(x)≤1.01624x gives D0≤1.01624 Q/L<2Q/L. Thus A≤24 L Q/Y. Provided

    96 L exp(−(1−θ)L)≤δ²,

a rearrangement of (2) using 2A≤δ²/2 yields **s≤96 δ^-2 Q²/Y**. This is uniform even on arbitrary adversarially selected sparse height sets, not just intervals. For θ=.9074 and δ=4·10^-5 the sufficient condition holds for L≥10^9: using 1−θ>.09 and e^u≥u^4/24 gives 96L exp(−(1−θ)L)≤2304/(.09^4 L³)<δ². Thus s≤6·10^10 Y^.8148.

## Effective moving-cutoff transfer
Take r=1.00001, U=X^(1/(2−ε)), V=(2X)^(3/5), P_j=U r^j with P_j≤V, Y_j=rP_j. Define

    T_j(N)=Σ_(sqrt(P_j)<q≤Y_j^θ, q prime) log q · n_N(q;Y_j).

For every P_j≤P≤Y_j, T_j≥R_θ(P,N), by inclusion of BOTH denominator windows and label ranges. All eligible radii lie in [U,V]. Since Y_j≥P≥sqrt N, positive eligible heights are ≤Y_j². For fixed grid Y_j, T_j=m_jL_j F_j has exact mean μ_j=m_jL_j C_j (constant Fourier coefficient). Here C_j uses the enlarged q window, so its logarithmic width is at most θ−.5+.5 log r/L_j. The elementary estimate

    |Σ_(3≤p≤Y^u) log p/(p L)−u|≤7/L  (0≤u≤1)

is proved in harmonic05 §1, with no distribution theorem: factorial identity nΣ_(d≤n)Λ(d)/d−log(n!)∈[0,ψ(n)], ψ(n)≤2n, integral bounds and floor replacement, delete prime powers and 2. Consequently C_j≤θ−.5+15/L_j. Rosser–Schoenfeld Thm1 (3.2), π(Y)<(Y/L)(1+3/(2L)), gives μ_j/Y_j≤θ−.5+17/L_j (L_j≥10^9).

If a height violates the lower-band bound at any P in the cell, then

    T_j/Y_j>(θ−.5+γ)/r,
    (θ−.5+γ)/r−(θ−.5)>.000095,
    T_j−μ_j>.00009 Y_j.

Using m_j L_j≤2Y_j gives F_j−C_j>4·10^-5. Thus the fixed-grid count above applies. Geometric series with a=.8148 give Σ_j Y_j^a≤(rV)^a/(1−r^(-a)); 1−r^(-a)≥a(r−1)/r^(1+a)>7·10^-6, and r^a 2^(.6a)<2 (e.g. r^a≤r and 2^(.6a)<sqrt 2). Hence Σ_j 6·10^10 Y_j^a≤2·10^16 X^(.6a)=2·10^16 X^.48888. This proves (1). No per-prime cutoff union, no shell estimates or prime-gap assumptions, and no second interval LS.

## Ω attachment and smaller cutoff
Use the tail bound after F from the prior note, uniformly for K∈[5/3,2−ε]:

    R_1−R_θ ≤ [4 log((6−K−3θ)/(3−K))+o_ε(1)]P.

Let G_F(K)=K−θ−4log((6−K−3θ)/(3−K)). G_F' decreases on [5/3,2], hence G_F is concave. For θ=.9074, certify G_F> .00224 at both endpoints by using the seven-term alternating upper bound for log(1+x), x=3(1−θ)/(3−K)∈(0,1). Rational endpoint lower margins are >.00224199 and >.11202637. Then if R_θ≤(θ−.5+γ)P, we get R_1≤(K−.5−.002)P for any uniform tail error eventually below .00014, since G_F>.00224 and γ=.0001. This proves the conditional attachment as claimed. The new cutoff .9074 uses a smaller margin than the old .9076, rather than changing the inherited tail profile. The infimum for this profile and fixed η=.002 occurs at K=5/3 and root θ*≈.90736223644, giving infimum asymptotic count exponent .6(2θ*−1)≈.488834684; this numerical optimization is not needed for the rational certificate (and the endpoint remains open because strictly positive margin is necessary).

## Primary-source check, coverage, first lock
- Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134 [primary PDF, Thm1 Eq.1.4](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf): exact bound N+δ^{-1}−1 for arbitrary complex coefficients and spacing modulo 1. Reopened this cycle; only primal form applied, no independent-residue assumption.
- Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94 [primary PDF p.69, Thm1 (3.2), Cor.1 (3.5), Thms9,12](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf): explicit upper π form verified from page image; elementary Mertens proof inherited as detailed above. Bounds on θ and ψ used as in harmonic05. No Siegel issue.
- Iwaniec 1980 F tail and endpoint switch audited in parent Ω note, not independently re-certified in this lane. Conditional Ω attachment retains exactly that dependency and uniform o_ε(1), so F's onset is not effective here. The lower-band theorem (1) does not depend on F, Iwaniec, BV, hypotheses about moving N, or the paid sprint.
- Remaining first lock: prove deterministic absence of the sparse bad heights, or incompatibility of actual arithmetic Mur II/Ω saturation with membership in this exceptional set. The diagonal term Q²/Y=.8148 power in (2) is still unbounded; low exceptional density cannot solve pointwise Ω. Angular and two propositions/deficits not combined. Lean/lake unavailable (check below); accompanying finite integer/rational diagnostics verify identities and margins, not asymptotic emptiness. No claim of closure.

- Companion executed after optimizing exact integer power-cutoff search: all 6,720 primitive and signed-residue identities, 26,100 distinct pair collisions, and 85 radius inclusions passed; all rational margins passed. `command -v lean` and `command -v lake` returned absent.
