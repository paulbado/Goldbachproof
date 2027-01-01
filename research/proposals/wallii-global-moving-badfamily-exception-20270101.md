# Wall II — global moving-radius sparsity in the actual BadFamily sector (no F, no BV)

- **Author (lane):** ChatGPT coordinator for PI Idriss Olivier Bado; sieve, arithmetic, harmonic/transfer lanes independently assigned and compared.
- **Date:** 2027-01-01 UTC
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, research PR #121 source 902534ff76923a591dbd93243a0a7bb463f1d9a2.
- **Task ID:** issue #1, Mur II, actual M2/M3 global constraints and effectivity.
- **Status:** new paper derivation, unconditional asymptotic exceptional-height bound for actual BadFamily, with moving P; no assertion of elimination, no numerical threshold P0 computed. Lean finite algebra and rank-cut candidates added, awaiting their own CI. Not a formalization of the analytic estimates.
- **Dependencies:** m23-lean-first-mass-budget-20270101.md (proved repeated-power tail); m23-lean-incidence-private-terminal-20270101.md and sieve-m23.md §1 (Selberg square and singular-factor average); spectral02-sparse-set-collision-20270101.md (prior semiprime collision technique, previously not an actual BadFamily count). No Proposition F, narrow saturation, BV, Siegel-Walfisz, large-modulus AP PNT or independence.

## 1. Theorem and quantifiers

Fix 0 < ε ≤ 1/3. For sufficiently large real Y (depending on ε), let E_Y be the set of **distinct even heights N** such that for some prime P in [Y,2Y],

    P^(5/3) ≤ N ≤ P^(2−ε),   BadFamily(P,N).

Then

    |E_Y| ≤ 16300 Y^(1−ε²/7).                                    (1)

In particular the number of distinct even N≤X admitting such a prime radius is O_ε(X^(3/5−3ε²/35)), by summing the dyadic Y up to X^(3/5). The constant 16300 in (1) holds eventually; no numerical starting point is asserted. The proof uses only the first-power mass of **all actual rows** (rather than conditional joint deficits), a new polynomial terminal cutoff, and the sparse-height primitive-mode inequality. The moving-radius claim is proved directly, not by union over P.

Set L=log Y, I={i prime:3≤i≤Y}, m=|I|, K=log_Y N, η=ε²/14, β=1−η, γ=1/100, U=Y^γ, Q=Y^β, t_q=log q/L. For N∈E_Y, all N−i, i∈I, have prime factors <2Y, and
    5/3 ≤ K ≤ 2−ε+O(1/L).
In particular N≤Y² for sufficiently large Y (fixed ε). Y need not be prime. Define C_N(d)=#{i∈I:d|N−i} (do not confuse this with the sieve constant below).

## 2. Sieve lane: extend the terminal bound to a polynomial band

For any even N in the stated height sector, without BadFamily, count
    T=#{(i,q): i∈I, q prime, Q<q<2Y, q|N−i}.
Since 2η<ε, Q²>N eventually, so each row contributes at most one terminal q. Drop i≤Y^(1/4) and i|N at cost O(Y^(1/4)+L)=o(Y/L). For the rest write b=(N−i)/q; gcd(b,N)=1 (otherwise a prime dividing b and N divides the prime i). Cofactors satisfy
    A=(N−Y)/(2Y) ≤ b ≤ B=N/Q.
For any such b the admissible q lie in an interval of length ≤X_b=Y/b. Uniformly log X_b ≥ (ε−η)L−O(1), X_b≪Y^(1/3), z_b=√X_b/L^5→∞, and both q and N−bq exceed z_b. Sieve the two linear forms at level z_b. For squarefree d, the local root count ν is multiplicative with ν(p)=1 if p|Nb, 2 otherwise (N is even so ν(2)=1); since gcd(b,N)=1 there is no identically zero form. The remainder in the interval count is ≤ν(d).

For clarity, the precise Selberg calculation inherited from the parent is as follows. Put g(p)=ν(p)/p, h(p)=g(p)/(1−g(p)), and G_M(z)=Σ_{d≤z} μ²(d)h(d) with M=Nb. Only squarefree d enter; h extended multiplicatively. For squarefree-supported λ_d, λ_1=1, expand the nonnegative square (Σ_{d|q(N−bq),d≤z}λ_d)^2. Its main quadratic form is Σ_{d,e}λ_dλ_e g([d,e]). The identity 1/g(gcd(d,e))=Σ_{l|gcd(d,e)}1/h(l) makes it Σ_l y_l²/h(l), y_l=Σ_{l|d}λ_d g(d). Choose y_l=μ(l)h(l)/G_M(z); inversion yields λ_1=1, main term 1/G_M. For squarefree d,
    |λ_d|=(∏_{p|d}(1+h(p))) Σ_{j≤z/d,(j,d)=1} μ²(j)h(j)/G_M(z)≤1,
since all products j times a divisor of d are included in G_M. Thus error ≤(Σ_{d≤z}τ(d))²=O(z²(1+log z)²).

Define the positive constant
    c_M=∏_{p|M}(1−1/p) ∏_{p∤M}(p−1)²/[p(p−2)].
Uniform lower bound G_M(z)≥c_M[(log z)^2/2−O(1+log z)]: for independent Bernoulli inclusions of p≤z with probabilities g(p), the event that the product of the selected primes is ≤z becomes more probable when 2/p decreases to 1/p. Normalization gives G_M/G_2≥∏_{2<p≤z,p|M}(p−2)/(p−1)≥c_M/c_2. For G_2 convolve τ(n)/n with coefficients of (1+h(p)X)(1−X/p)^2 at each p. Away from p=2 the three nonconstant coefficients are O(p^−2) and at p=2 the polynomial is finite. Their absolute second log moment converges; their total coefficient sum is c_2. The elementary sum Σ_{n≤x}τ(n)/n=(log x)^2/2+O(1+log x) gives the claimed lower bound. In particular no two-sided asymptotic with an uncontrolled dependence on M is invoked.

As log z_b=.5 log X_b−5 log L, the number for each b is at most
    (8+o_ε(1))Y/[b c_{Nb}(ε−η)^2 L²] + O(Y/(b L^8)).
Sum the error O(Y/L^7). For the main term set R_N(b)=1_{(b,N)=1}/(b c_{Nb}). The parent short harmonic average is uniform even for the present wider interval: b c_N R_N(b)=Σ_{d|b}a_N(d), squarefree a_N with a_N(p)=−1 for p|N, 1/(p−2) otherwise. The absolutely convergent Σ_d a_N(d)/d=c_N. Uniformly 1/c_N and Σ_d |a_N(d)|/√d are ≤exp(O(√L)): for p∤N absolute product converges; for p|N split p≤L (sum of p^−1/2 ≤2√L) and p>L (≤3L/log L factors). Expanding and using the harmonic interval estimate for d≤A, error O(d/A), and for d>A error O(1+log(B/A)), yields
    Σ_{A≤b≤B} R_N(b)
       = log(B/A)+O(A^−1/2 exp(O(√L))(1+log(B/A)))
       = η L+log 2+o(1).
Here A≫Y^(2/3), and endpoints incur only the stated harmonic error. Since m≥Y/L−1 for large Y (Rosser–Schoenfeld Cor. 1 (3.5), p.69), the terminal normalized mass satisfies
    T/m ≤ 8η/(ε−η)^2+o_ε(1)
         ≤ (4/7)(42/41)^2+o_ε(1) = 7056/11767+o_ε(1).           (2)
This new estimate covers Q=Y^(1−ε²/14), not just Y/log Y. For t_q up to log(2Y)/L=1+o(1), the same upper bound holds for weighted terminal mass Σ_{Q<q<2Y}t_q C_N(q)/m.

## 3. All-row mass and low band (no BV)

By unique factorization and smoothness, sum of log(N−i)/mL equals Σ_{q<2Y} t_q C_N(q)/m plus the nonnegative repeated-power contribution. The elementary bound in m23-lean-first-mass-budget-20270101.md, now with radius Y, n≤N≤Y² and N≤(2Y)^(2−ε), gives R=Σ_{q,k≥2} log q C_N(q^k)=o_ε(Y). Its proof only uses interval packing and π(Y)≪Y/log Y and the elementary tail O(√N log N), which is o(Y) at fixed ε. Hence the first-power total is ≥K−o_ε(1), uniformly.

For reduced residues q≤U use Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), Thm 2 (1.10), p.121, with x=1,y=Y−1, modulus q, residue N mod q:
    C_N(q) ≤ 2(Y−1)/[(q−1)log((Y−1)/q)].
For q|N only i=q can occur; their total normalized log mass is ≤3/m. With m≥Y/L−1,
    Σ_{q≤U}t_q C_N(q)/m ≤ 2γ/(1−γ)+o(1).
Here weighted Mertens Σ_{q≤x}(log q)/q=log x+O(1), also with q−1 in place of q. Effective elementary derivation: floor identity log(⌊x⌋!)=Σ_{d≤x}Λ(d)⌊x/d⌋ and Chebyshev ψ(x)=O(x) give Σ Λ(n)/n=log x+O(1); higher powers and replacing q by q−1 cost absolutely convergent sums. For ψ use θ(x)<1.01624x (Rosser–Schoenfeld Thm 9 (3.32), p.71) and sum θ(x^(1/k)). No ineffective zero-free-region input.

Define actual primitive prime-mode excess
    Z(N)=Σ_{U<q≤Q} t_q (C_N(q)/m−1/q).
Weighted Mertens gives Σ_{U<q≤Q} t_q/q=β−γ+o(1). Subtract low estimate, (2), and this mean from first-power mass:
    Z(N) ≥ K−β−7056/11767−[2γ/(1−γ)−γ]−o_ε(1)
         ≥ 2/3−7056/11767−101/9900−o_ε(1)
         > 1/20
eventually, since the fixed rational margin is >.0568 before errors. Importantly this holds for every alleged bad height at ANY radius P in [Y,2Y] using the same label set I and same Z.

## 4. Harmonic/transfer lane: sparse collision counts, not a mean over an interval

Let S(x)=m^−1 Σ_{i∈I}e(−ix), e(x)=exp(2πix), and h=|E_Y|. Character orthogonality gives Z(N)=Σ_{U<q≤Q}(t_q/q)Σ_{1≤a<q}S(a/q)e(aN/q). Define
    A_s=Σ_{U<q≤Q}(t_q/q)Σ_{a=1}^{q−1}|S(a/q)|²,  D0=Σ_{U<q≤Q}t_q.
By Cauchy with these nonnegative weights and then adding the missing principal modes before orthogonality,
    (h/20)^2 ≤ A_s Σ_{q}(t_q/q)Σ_{a=1}^{q−1}|Σ_{N∈E_Y}e(aN/q)|²
            ≤ A_s Σ_{N,M∈E_Y} Σ_{q|N−M}t_q
            ≤ A_s [h D0+3h(h−1)].                             (3)
For N=M all q divide zero; for N≠M the sum is over distinct prime divisors, hence ≤log_Y|N−M|≤3 (indeed <2 eventually). This is the finite arithmetic gain, independent of the encompassing interval's length.

Partition primes into dyads D≤q<2D starting at D=U. For each dyad, distinct reduced a/q have separation ≥1/(4D²) on the circle. Montgomery–Vaughan Thm 1 (1.4), p.119, gives Σ|S|²≤(Y+4D²)/m (using floor Y and support [1,floor Y]). Since t_q/q≤1/D, sum dyads D≤Q to obtain
    A_s ≤ (2Y/U+8Q)/m ≤ 10Q/m
because η≤1/126<γ and Q≥Y/U. Also D0≤1.01624Q/L by Rosser–Schoenfeld. For Y large m≥Y/(2L), so A_s≤20L Y^−η→0. Once 3A_s≤(1/20)^2/2, (3) implies
    h ≤ 2 A_s D0/(1/20)^2 ≤ 16259.84 Q²/Y.
This proves (1) with upward-rounded 16300. h=0 needs no division. The diagonal persists; A_s D0 need not tend to zero. Summing over dyadic radii ≤X^(3/5) (finite small radii give bounded heights) proves the moving-height corollary.

## 5. Independent sieve lane: simpler finite alternative

For a fixed radius P and primes P<q≤TP (T>1 fixed), genuine good-row hits G(N)=Σ_q C_N(q) are distinct rows when N<P²; each has a factor ≥P. Put A=mΣ_q 1/q, D=Σ_q m(q−m)/q². For any set E of h heights in H consecutive integers with G(N)≤b A (0≤b<1), q>P makes the m labels distinct residues. With v_{q,a} the number of E in class a and x_q=Σ_{a∈I}v_{q,a}−hm/q, the two-block Cauchy inequality plus Parseval gives
    Σ_{a=1}^{q−1}|Σ_{N∈E}e(aN/q)|²≥q² x_q²/[m(q−m)].
Weighted Cauchy, Σ_q x_q≤−(1−b)hA, and MV Thm 1 yield
    h ≤ (H+(TP)^2) D/[(1−b)^2 A²] ≤ (H+(TP)^2)/[(1−b)^2 A].
With H≤P^(2−ε) and fixed T, ordinary PNT by partial summation in [P,TP] gives A~P log T/log²P. T=√e (Euler's number) minimizes T²/log T at 2e. Hence O(P log²P) bad heights, independently of the more powerful (1). This is an alternative check, not a claim of Goldbach prime-row density.

## 6. Arithmetic lane: all-rank cuts (exact additional necessary conditions)

Under FirstFailure(P), BadFamily(P,N), N≥6 and any odd prime 3≤s<P, there exist an odd prime i≤s and a prime s≤q<P dividing N−i. Otherwise restricting to i≤s makes BadFamily(s,N), contradicting FirstFailure. This is stronger than the immediate-predecessor condition. Let ρ_N(q)=1+((N−1) mod q), in [1,q]. As i≤s≤q, the rank condition is exactly that the intervals [ρ_N(q),q] for q<P with ρ_N(q) an odd prime cover all odd prime ranks s<P. A descending scan keeping the smallest eligible ρ_N(q) computes this in linear time in the number of primes. At any cut 2s>P−3 the witness q is private (shared_odd_bound). If a known high prime r≥s has an owner j>s, it is private too and has distinct prime base from the witness (otherwise shared_odd_bound). The new Lean module M23RankCuts contains these three implications.

Scope is essential: this new filter belongs to the minimal-rank bridge, not all arguments of WallIIAt under PreviousRankConditions alone. Example P=103, p=101, N=404, s=97: previous rank condition holds (owner 101, N≥3p+3), but q in [97,103) are only 97,101, with residues 16,0. No allowed i≤97. N−3=401 prime so this is NOT BadFamily. Infinite previous-only obstruction: choose even N≡0 mod p and N≡1 mod every odd prime <p by CRT, arbitrarily large N≥3p+3. Every smaller cut fails. No inference on actual bad heights from this CRT construction.

## 7. Numerical and formal audit

- Prior Lake CI 53124698402 and 53125171891 completed successfully. The new exact-double declarations printed [propext] or [propext, Classical.choice, Quot.sound] only. No sorryAx. Local Lean/lake unavailable for this turn; the new module M23RankCuts and the scalar absorption module M23CollisionAbsorb have #print axioms and will require their own CI logs. The latter proves the algebraic absorption and a sufficient diagonal threshold for an integer exceptional set to be empty, NOT the analytic energy bound.
- Harmonic lane checked 15 rational Cauchy/orthogonality tests, 7780 weighted difference product tests, and 64832 terminal uniqueness/cofactor tests, using exact cutoff powers and floor(64 log_Y q)/64 rational weights for the finite checks. Five radii ≤10007; 160 sampled heights; no bad height claimed. Sieve lane checked 235 rational two-block inequalities and exact good-row distinctness. Arithmetic lane scanned 2290 previous-condition cases for prime radii 11..150 and even N≤10P, finding 1186 failing some additional cut, 401 failing a high cut. Companion wallii-global-moving-check-20270101.py independently reproduced 50,724 cuts, including 21,934 high cuts, and checked the rational constants, 15 finite spectral Cauchy cases, 3,795 difference products, and 121,350 terminal row checks for the new moving-radius cutoff at ε=1/4. All passed (not an asymptotic or proof of closure).
- Analytic dependencies verified against primary Montgomery–Vaughan PDF https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf Thms 1 and 2 (pp.119,121), and Rosser–Schoenfeld https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf Cor.1 and Thm9 (pp.69,71). The earlier Hughes reflected short-window obstruction remains; no new Hughes transfer or Ω claim is made. Arithmetic bibliography: Shorey–Tijdeman survey §0,2 https://pub.math.leidenuniv.nl/~tijdemanr/shoretij.pdf, and Erdős, On consecutive integers (1955), Thm 1 https://combinatorica.hu/~p_erdos/1955-04.pdf require full consecutive/primitive progression products, not our sparse prime-label interval. No import of those theorems into (1).
- Sprint campaign: active Jan 1; latest visible run 53106682036 previously audited at ac531633 and #179 (two unavailable responses, prior roles not fresh). No new campaign output at source check; known estimates $7.075790 actual logged estimates and $10.307790 conservative planning including failed guards, 14/42 counted. No calls, reruns, workflow changes or main modifications.

## 8. First unsupported estimate

Equation (3) turns actual bad-family smoothness into a power-saving exceptional set even if the radius moves. It does not exclude a single height. A deterministic pointwise bound on the primitive middle-band discrepancy Z below 1/20, or a significantly better diagonal control (or a way to force many exceptional heights from a single minimal failure), remains missing. The rank-cut filter is genuine but no theorem yet shows it removes the residual exceptional set. A computable threshold for (1) should be extractable from the explicit sieve, elementary product bounds, BT, and explicit Chebyshev/prime counting inequalities; no actual threshold is certified. Lean-first next target: formalize finite Fourier collision inequality, actual log factorization and terminal sieve, replacing their analytic assumptions by proofs. No Goldbach or M2/M3 closure claimed.

## 9. Height exponent refined by stratifying K

For any fixed ε>0 in the sector and any ζ>0, the power of X in §1 can be improved to **62/105+ζ ≈ .59047619+ζ**, independently of ε in the exponent (the implied constant depends on ε,ζ). In fact write K_P=log_P N∈[5/3,2−ε]. Partition that compact interval into finitely many bands [a,b] with sufficiently small mesh. On a given band use (1) with ε_b=2−b (positive, at most 1/3) and sum dyadic Y≤X^(1/a) since N≥P^a. The exponent for that band is
    (1−(2−b)^2/7)/a.
At b=a=k, this is ≤62/105 because
    105 k [62/105−(1−(2−k)^2/7)/k]
      = (3k−5)(5k+9) ≥0.
Uniform continuity on the compact interval lets us choose a fixed finite partition so every band exponent ≤62/105+ζ. The union has only a finite multiplicative cost. No claim at ζ=0 from this transfer and no uniformity as ε→0. This quantifier refinement does not reduce the number of possible failures to zero.

## 10. CI audit and correction

Run 53130861850: the three new rank-cut theorems all built with transitive axes [propext, Classical.choice, Quot.sound], as printed in job 164526832988. The scalar collision module failed on the name of the ordered-field cancellation lemma (mul_le_mul_right rather than mul_le_mul_right₀); Lean printed sorryAx as a consequence of the failed elaboration, so that module was NOT certified on that run. This follow-up corrects that name; the next CI must build and independently print axioms before certification. No placeholder or axiom was added.
Second CI 53131115706 job 164527631549 reported that mul_le_mul_right₀ is also not present in the pinned Mathlib. Replaced cancellation by contradiction, ring identities and the elementary strict-order multiplication lemma; no new axiom and no hidden hole. Waiting on the next CI. Rank module had already passed independently.


## 11. Uniform complementary band approaching the square scale

The preceding proof can be made uniform for variable ε in
    sqrt(42 log L/L) ≤ ε ≤ 1/3,    L=log Y,
for all sufficiently large Y. This is a new quantified extension of the fixed-ε conclusion; no numerical Y0 claimed. In particular with the lower endpoint ε_Y the same definition of E_Y gives
    |E_Y| ≤ 16300 Y / (log Y)^6,
even for N up to P^(2−sqrt(42 log log Y/log Y)), P∈[Y,2Y]. This includes a band with limiting K=2, which the fixed-ε statement itself does not cover.

Uniformity audit: η=ε²/14 satisfies η L≥3 log L, while ε L≥sqrt(42 L log L). Hence Q²>N uniformly (2η≤ε/21 for ε≤1/3 and N≤(2Y)^(2−ε)), and log X_b≥(ε−η)L−O(1). Thus log z_b≥(ε−η)L/2−5 log L−O(1) tends to infinity with relative error O(log L/(ε L))→0, independently of ε in this range. The Selberg lower bound has absolute constants, and the main-term factor 8+o(1) in §2 is now uniform. The harmonic average has η L+log2+o(1), uniformly since A≫Y^(2/3), so its relative error is O(1/log L). The ratio η/(ε−η)^2 is uniformly bounded, and the discarded rows and sieve errors remain o(Y/L). Thus (2) is uniform. For the repeated-power tail in §3, choose L0=floor(sqrt L) in the proved elementary bound; the error from powers >Y is O(sqrt N log N/Y)=O(L exp(−ε L/2)) uniformly o(1). All remaining terms are independent of ε and o(1). The BT and weighted Mertens errors are uniform because γ is fixed, Q≥Y^(1−1/126), and log N≤2L eventually. Therefore the same discrepancy margin >1/20 holds uniformly (the rational margin was >.0568). In §4 the A_s D0 bound is uniform; absorption follows from A_s≤20L exp(−η L)≤20/L², hence 3A_s≤60/L²≤1/800 for sufficiently large L. Finally Y^(1−2η)=Y exp(−2η L)≤Y/L^6 for all ε in the specified range. The near-square strip ε<sqrt(42 log L/L), including N extremely close to P², remains outside the proof. No pointwise conclusion from this extension.



## 12. Complementary near-square sector, no ε at all for the global count in N

There is a simpler moving-radius fallback that works even at the endpoint N≤P². With Y large, let E consist of any distinct N≤4Y² admitting BadFamily(P,N) for a prime P∈[Y,2Y]. For the same fixed I of odd prime labels ≤Y and every prime q∈(2Y,4Y], there are no hits N≡i (mod q), i∈I, for N∈E, since q>P. Apply the finite two-block proof in §5 with these fixed prime moduli, q>Y, H≤4Y²+1, and b=0. Its applicability does not require distinct hits (here all are zero), nor primality of Y. Put A=mΣ_{2Y<q≤4Y}1/q. Rosser–Schoenfeld (3.5),(3.6) imply eventually π(4Y)−π(2Y)≥Y/L, and m≥Y/(2L), so A≥Y/(8L²). With spacing ≥(4Y)^−2 the bound is
    |E| ≤ (H+16Y²)/A ≤ 162 Y L²
eventually. No BV or ordinary AP PNT; this fallback's weak asymptotic suffices for complementary high K.

Now fix ζ>0 and count N≤X with ANY prime P satisfying P^(5/3)≤N≤P² and BadFamily(P,N), without a fixed gap from the square. Split K_P at 9/5. For K_P≤9/5, §9 applies with the compact range [5/3,9/5] (ε≥1/5). For K_P≥9/5, N≥P^(9/5) implies Y≤X^(5/9); dyadic summation of the fallback gives O(X^(5/9) log² X), strictly lower order than X^(62/105+ζ). The finitely many small radii give only a bounded number of N because N≤P². Hence in the **whole** original balanced sector, including the near-square complementary band,
    #{N≤X even: ∃ prime P, P^(5/3)≤N≤P² and BadFamily(P,N)}
       = O_ζ(X^(62/105+ζ)).
The exponent no longer depends on ε; no union over individual prime radii, no narrow saturation or F hypothesis, and no singleton elimination. This counts bad families in the project, not necessarily binary Goldbach exceptions.
