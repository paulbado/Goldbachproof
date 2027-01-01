# Mur II — entirely composite labels with near-main two-sided affine tuple counts and maximal log-BV, yet excessive angular mark

- PI Idriss Olivier Bado, polymath lane, 1 January 2027 05 UTC. Mathematical source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 poly04 head 69cae22d66d6118049a7c6af5a4733a3b29b1b5e (checker 78945d0); angular work c468475; earlier centered tilt 57419b3442ad9ecc78514b87edbd6513d2025d4c. New ingredients: removing EVERY genuine prime from the base, matching maximal BV after that removal, simultaneous near-main **lower and upper** affine-tuple counts with moving slopes and shifts and subpolynomial windows, exact cardinality by nested random rounding. These are not the same as the one-sided rough caps of poly04 or isolated energy tests.
- **Status:** proved abstract-interface obstruction, NOT a counterexample about actual prime labels, NOT full F/narrow saturation/high-factor caps, NOT exact Hardy–Littlewood asymptotics. No Goldbach or Mur II closure; asymptotic, no effectivity threshold. No paid calls/reruns/main edits.

## 1. Statement and exact margins

Let P tend through primes, m=pi(P)-1, L=log P, T=log L, z=exp(T^(3/2)), H0=exp(T^5), u=P exp(-sqrt L), X=P^(5/3). Fix angular cut c=.071, h and alpha from table. For a fraction at least 10^(-8) of even N in [X,2X], one can construct A=A_(P,N) of exactly m distinct **composite** integers in [u,P] all coprime to primes <z, satisfying:

(i) for every fixed A0>0 there exists fixed B such that sum_(q≤sqrt(P)/L^B) max_(a,q)=1 sup_(y≤P) |#{ell∈A:ell≤y,ell≡a mod q}−[pi(y)−1_(y≥2)]/phi(q)| ≪_A0 P/L^A0. All fixed-degree weighted low-prime factorial simplex moments up to sum t_i≤.5 have ordinary reciprocal limits.

(ii) Fix k,B0. For ALL systems of k primitive integral affine forms L_i(x)=a_i x+b_i, a_i≠0, pairwise nonproportional (a_i b_j−a_j b_i≠0), coefficients ≤P^B0 in modulus, all integer start intervals, clip the starts to where every L_i(x)∈[u,P]. If resulting integer interval has J≥H0 starts, define ν(p)=# of residues x mod p for which at least one L_i(x)≡0(p), and S=∏_p(1−ν(p)/p)(1−1/p)^(-k). For admissible systems, count of starts with every L_i(x)∈A lies between Lcoef^k J S/L^k and Ucoef^k J S/L^k. Inadmissible systems have count zero, since obstruction prime ≤k<z eventually (primitive means no individual form identically zero mod p). All systems and windows at once, for each fixed k and coefficient-power B0; slow diagonal yields one sequence of A's per row. In particular k=1 implies AP counts within these factors of J q/(phi(q)L) for reduced q,a and windows containing ≥H0 clipped starts. This is valid for all q in e.g. full-label q≤P/(2H0), hence all compact exponents q≤P^(1−η); NO relative lower bound if fewer than H0 starts.

(iii) Define t_p=log_P p, w_pr=t_p t_r, D={odd primes p<r≤sqrt P:p≤P^c, sqrt P<pr≤P^(.5+h)}, v(n)=Σ_D w_pr 1_(pr|n). Then W=(1/m)Σ_(ell∈A)v(N−ell) exceeds the last column R:

| h | alpha | Lcoef | Ucoef | mean lower (rounded down) | intermediate T* | R |
|---:|---:|---:|---:|---:|---:|---:|
| .02465 | .081 | .990 | 1.057 | .00144857648639 | .00144855 | .00144852 |
| .01855 | .122 | .985 | 1.086 | .00114756821448 | .00114755 | .00114752 |
| .02465 | .112 | .986 | 1.079 | .00144943290403 | .00144940 | .00144935 |
| .01855 | .182 | .978 | 1.127 | .00114883188553 | .00114881 | .00114879 |

First two rows already exceed current uniform target .0014485/.0011475, with <6%/<9% tuple upper inflation per form. Last two exceed prior conditional saturation benchmarks .00144929863269/.001148762088587. No simultaneous four-cut assertion, nor exact coefficient-1 tuple asymptotic.

## 2. A rough-composite affine tuple lemma (new)

From z as above let V=∏_(p<z)(1−1/p)~exp(−gamma)/log z and Z_C={u≤ell≤P:ell has no prime factor <z, ell not prime}. Uniformly in systems and J as in (ii),

    #{x in clipped interval: all L_i(x) in Z_C} = (1+o_(k,B0)(1)) J V^k S.       (1)

Proof (including moving coefficients): first impose roughness only. At a prime p, forbidden starts are ν(p) residues. For squarefree d supported on p<z, simultaneous forbidden conditions have ρ(d)=∏_(p|d)ν(p) by CRT; their count in a J-integer interval is Jρ(d)/d+O(ρ(d)). Primitive forms give ν(p)≤k. Adjacent Bonferroni truncations at r=2floor(T²) and r+1 produce main product with an additive symmetric-tail error bounded by J Σ_(j≥r)(Σ_(p<z)ν(p)/p)^j/j!, and floor error ≤2(1+k z)^(r+1). The first is O_A(J L^(-A)) for every fixed A, by Mertens and r~2T²; second exp(O_k(T^(7/2))) negligible relative to J/L^A. A prime with ν(p)=p already makes rough count zero. In admissible case S≥s_k>0 because ν≤min(k,p−1) and ∏_(p>2k)(1−k/p)(1−1/p)^(-k)>0. Set D0=∏_i |a_i| ∏_(i<j)|a_i b_j−a_j b_i|≥1, log D0≪_(k,B0)L. Outside D0, ν(p)=k for p>k. For p≥z, total reciprocal contribution from p|D0 ≤log D0/(z log z)=o(L^(-A)) for every A; generic factors contribute O(k²/z). Consequently truncated product is V^k S(1+o(1)) uniformly; not just for fixed slopes/shifts.

Now exclude tuples with at least one prime output. For each i, if L_i(x) itself is prime in [u,P], it cannot be divisible by any prime z≤p<Y=exp(T²), since Y<u. At those primes impose L_i(x) ≠0 mod p, except p|a_i (automatically nonzero). Use same Bonferroni on this enlarged family, ≤k forbidden residues per p, floor error ≤2(1+kY)^(r+1)=exp(O_k(T⁴)), still tiny relative to J/L^A. Mertens gives additional factor ∏_(z≤p<Y,p∤a_i)(1−1/p)=(1+o(1)) log z/log Y = (1+o(1)) T^(-1/2), where omitted primes dividing a_i have reciprocal sum O(L/(z log z)). Thus rough tuples with prime ith output ≤(1+o(1)) T^(-1/2) J V^k S. Union bound over fixed k proves (1), using no genuine-prime tuple theorem. All affine forms may vary with P,N; only polynomial coefficient size, nonproportionality and J≥H0 matter.

## 3. Composite-density base and exact maximal prefix BV (new weight)

Choose a_ell=κ/(V log ell−1) on Z_C, zero otherwise; κ makes Σ a_ell=m. Unlike poly04, the −1 is needed to cancel the removed genuine-prime density. It is positive eventually, sup a_ell=O(log z/L)=o(1) (κ~1 follows below). For reduced a mod q, q≤P, rough AP count prefix [u,y] from the one-root Bonferroni argument is

    (y−u)_+ V R_q/phi(q) + O_A((P/q)L^(-A)+exp(O(T^(7/2)))),
    R_q=∏_(p≥z,p|q)(1−1/p)=1+O(L/z).

Indeed small prime factors dividing q already avoid the forbidden zero residue; remaining independent floors give above. Sum errors up to sqrt P ≪_A P L^(1−A)+sqrt P exp(O(T^(7/2))). Relative error of R_q summed against baseline ≪P L/z ⋅ O(log P) absorbs all log powers. Subtract genuine primes from this count: for q≤sqrt P/L^B the actual maximal-prefix/max-residue classical BV applied to counts π (via partial summation of usual ψ; prime powers and lower endpoint negligible) bounds summed discrepancy from ∫_u^y dt/(phi(q)log t) by ≪_A P/L^A with B sufficiently large. Partial summation against monotone weight 1/(V log ell−1), sup and total variation O(log z/L), preserves all fixed log-precision estimates. Exact pointwise cancellation:

    (V−1/log t)/(V log t−1)=1/log t.

Thus at q=1, PNT and omitted interval [1,u] imply κ=1+O_A(L^(-A)) for every fixed A; the cutoff u has u/P=exp(−sqrt L) so all log powers negligible. More generally base weighted AP prefixes equal the π(y)−1_(y≥2) profile divided by φ(q), with summed maximal discrepancies ≪_A P/L^A at log-BV range. This derivation only requires genuine BV in small/moderate q, **not** at large q; for large q the two-sided tuple lemma (1) was independently proved by elementary CRT and excluding prime outputs via an extra sieve. On Z_C, uniformly a_ell=(1+o(1))/(V L).

## 4. Centered angular tilt, height selection, and normalized BV (poly04 argument retained)

Restrict D to D' with p≥P^.001; distinct low/high endpoint sets. Let g(n)=Σ_(pr∈D')w_pr(1_(p|n)−1/p)(1_(r|n)−1/r); f_N(ell)=1+alpha g(N−ell). For n=N−ell with N in the height block, sum of distinct prime logarithms t_p is ≤Kmax=1.6687 eventually. Then v≤Kmax²/4<.7, g≥−c Kmax+o(1) by expanding pair and bounding partner reciprocal sums ≤c+o(1); g≤Kmax²/4+mu+o(1), mu=ch−h²/2. Hence fmin=1−alpha c Kmax and fmax=1+alpha(Kmax²/4+mu), up to o(1), are strictly within Lcoef,Ucoef (exact checker). Even-height averages of the odd moduli are reciprocal with error O(1/X), and in gv unmatched pairs have zero complete CRT covariance because a centered endpoint occurs once. Matching pair contributes w_pr²(1−1/p)(1−1/r)/(pr). Number of pairs ≤P^(.5+h), hence floor cost O(P^(1+2h)/X)=o(1), uniform in ell. Weighted Mertens gives E_N v(N−ell)=mu+o(1) and E_N gv≥I−a0³/6+o(1), a0=.001, where

    I = integral_(x=0)^h integral_(s=x)^c s(.5+x−s) ds dx
      = h(6c²+6c²h−8c³−2h²−h³)/24.

Omitted angular area s<a0 costs at most a0³/6. Thus unnormalized expected weighted W≥mu+alpha(I−a0³/6)+o(1).

For any subset S of labels let T_S(N)=Σ_(ell∈S)a_ell g(N−ell). Primitive Fourier identity for each p,r gives coefficient w_pr/(pr) at each primitive b/(pr). On even N the doubled frequencies remain distinct with spacing ≥P^(-1−2h) (odd moduli), so normalized dual large sieve on length ~X costs O(1). On each dyad D0≤pr<2D0, the primal large sieve costs P+4D0² and squared Fourier weights ≤D0^(−2); D0≥sqrt P here. Summing O(L) dyads yields E_N|T_S|²≪L Σ_(ell∈S)a_ell². Prefix maximal decomposition into dyadic intervals then yields E_N sup_y|T_(S∩[1,y])|²≪L³ Σ_(ell∈S)a_ell². Sum over residue classes, use Cauchy and Σa²≤m; for D_B=sqrt P/L^B,

    E_N Σ_(q≤D_B) max_a sup_y|T_(q,a,y)|≪D_B L^(3/2)sqrt m ≪ P/L^(B−1).

Set M_N=Σ a_ell f_N(ell), E|M_N−m|≪sqrt P, and M_N≥(fmin+o(1))m. Thus after excluding o(1) heights M_N/m=1+o(1), normalized probabilities ξ_l=m a_l f_N(l)/M_N sum to m and are o(1). Base BV plus preceding tilt and normalization (summed reference term O(|M_N−m| Σ_(q≤D_B)1/φ(q))=O(|M_N−m|L)) gives ordinary max-prefix and max-residue BV with any fixed precision, taking B sufficiently large in both genuine BV and tilt estimates then applying Markov. For a fixed finite precision list remove o(1) heights, then slow diagonal. The angular normalization changes height-averaged W by o(1) since v<.7 and E|M_N/m−1|=o(1). In each row exact computed mean lower exceeds T* by >1.75e−8, and W≤.7. Hence fraction of heights exceeding T* eventually >2e−8 before removing o(1); ≥1e−8 after all requirements.

## 5. Nested unit rounding preserves lower AND upper affine counts

For a selected height use independent U_ell uniform [0,1], choose A^-={U_ell≤(1−η)ξ_l}, A^+={U_ell≤(1+η)ξ_l}, η=ceil(sqrt(P)L²)/m=o(1), so A^-⊂A^+. With high probability |A^-|≤m≤|A^+| and diameter |A^+\A^-|=O(sqrt P L²) (Hoeffding). For any A of size m between them, all affine tuple counts are bracketed by those of A^- and A^+. Pairwise nonproportional forms have coincident values at at most k(k−1)/2 integer starts. On remaining starts in the clipped interval, each uses k distinct labels, probabilities on Z_C are between (fmin+o(1))/(V L) and (fmax+o(1))/(V L). By (1), expected tuple counts for A^± are bounded between (fmin+o(1))^k J S/L^k and (fmax+o(1))^k J S/L^k, since the O(k²) coincidence contribution is negligible uniformly. Changing one U_l affects at most k starts (nonzero slope) and at most kJ variables used. Bounded differences gives 2exp(−2s²/(k³ J)) at deviation s, so s=C_(k,B0)sqrt(JL) suffices for simultaneous success by union bound: polynomially many coefficient systems and clipped endpoints (starts have |x|≤P+P^B0 by nonzero integral slope); all J≥exp(T^5) and S≥s_k absorb relative error sL^k/J=o(1). This yields (ii) with strict margins for all systems/windows. Inadmissible systems cannot produce any A labels. The same Hoeffding union bound on q≤P, residues and integer prefixes, as poly04, gives error ≤3 sqrt((P/q+1)L) from means for each A^±. Modification from tilted mass-m reference costs O(sqrt P L²/φ(q)) plus small discrepancies; more conservatively O(sqrt P L²) per q gives acceptable summed O(P/L^(B−2)). Rounding summed errors ≪sqrt(P L D_B)+D_B sqrt L; absorb in any fixed log power by choosing B larger. Angular discrepancy O(sqrt(P L)+sqrt P L²)=o(m) by weighted Bernoulli Hoeffding plus nested diameter, so strict gap T*>R survives. There exists a simultaneous successful sample; for each fixed finite list repeat and slowly diagonalize. The construction depends on N.

Low-simplex weighted factorial moments follow poly04 §4: reduced q≤D_B use BV; for D_B<q≤sqrt P use AP upper with k=1 from (ii) (for full-label interval J≫sqrt P≫H0), and weighted reciprocal Mertens on strip .5−B log L/L<sum t_i≤.5 gives o(1). Nonreduced q need a prime factor of N dividing a label; since label rough p≥z, normalized single-mark mass ≤Σ_(p|N,p≥z)t_p(P/p+1)/m≪L/z+L/P=o(1), multiply by bounded other factorial total from log-sum Kmax. Fixed degrees, only bounded continuous simplex tests asserted.

## 6. Primary sources and bibliographic audit

- [Montgomery–Vaughan, The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), p.122, Thm1 (1.4), and Lemma1 (duality): discrete points separation, weighted squared sums bounded by interval length + inverse separation times mass squared. Both primal and dual needed above; checked primary PDF. No well-factorable result imported.
- [Vaughan, The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), Thm1 and pp.1,3, maximal y and residue formulation through sqrt(P)/log^B(P). Apply only to true-prime subtraction, not to pseudolabels or large moduli. Together with [Vaughan Ch.1 Thm19, Mertens](https://personal.science.psu.edu/rcv4/571s25/Class571-01.pdf), weighted reciprocal log products and V asymptotics. 
- [Goldston–Pintz–Yıldırım, Primes in tuples I](https://www.claymath.org/library/proceedings/vol07.pdf), printed p.132, equations (21)–(22), local ν and singular series for shifts; compared the primary displayed local products. Our moving primitive slopes are covered by the elementary determinant proof above, not by importing any prime-tuples asymptotic. Kevin Ford sieve notes (indexed primary Thm2.5 and §7 equations 7.10–7.12, direct PDF blocked) provide analogous local-root framework; not a dependency.
- No new unverified preprint or Langlands theorem used. The bounded difference inequality is standard elementary probabilistic concentration (can also prove via conditional martingale Hoeffding with ranges k), independent of primality.

## 7. Scope / first remaining lock

Even mutually consistent near-main two-sided counts of ALL fixed primitive affine tuples over ultra-long polylog windows fail to exclude the angular excess while simultaneously ordinary log-BV, exact cardinality and true factor arithmetic hold; in fact no label is prime. Strengthening classical cap2 down to factors very close to 1, adding affine additive/multiplicative pattern tests as above, and proving all of them from a relaxed interface cannot suffice. A genuinely prime-specific relation, actual factor identity or signed angular dispersion is still required, or a transfer using additional saturation hypotheses unavailable to this model. Not obstruction to primality itself, exact HL (coefficient1), high-order growing k, a single fixed A across heights, genuine F/narrow saturation, or full large-residue joint conditions. No numerical or formal finite check proves the asymptotic theorem; Lean/lake unavailable. 

Executed checker: 4 exact rational margin rows, 36 exact rational cancellation checks (density-weight identity), 1,038 exact CRT interval-floor and extra-filter checks, 400 nested/toggle tuple tests with entirely composite toy sets of sizes 211⊂376⊂542; all passed. These are finite algebra and monotonicity diagnostics, not experimental verification of asymptotic HL/BV or actual primes. Lean/lake not found.
