# Mur II — genuine deficient rows coexisting with an early terminal record

- Lane: arithmetic / referee; PI Idriss Olivier Bado; 2027-01-02 09 cycle.
- Base: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 3d68b4a0425594a2633ecbb308a031240159d845. Prior `wallii-smooth-rank-counterfeit-20270102.md` showed a two-witness counterfeit; `wallii-record-prime-gaps-20270102.md` showed a single early owner with no control of the other rows. **New here:** quantitatively many genuinely deficient unused rows, with privacy tested against the entire actual prime-label set, not an artificial graph or a chosen subset.
- Status: unconditional paper proof of an arithmetic counter-obstruction to rank/record constraints plus many actual deficits. Explicit constants in the eventual inequalities, no optimized numerical P0. Not a BadFamily construction, not a counterexample to Wall II or Goldbach. No Lean certification of analytic estimates; finite diagnostics are separate. No paid calls/workflow changes.
- Dependencies: definition `Deficient` and `Private` in Goldbach/WilliamsonMurII.lean; exact private-base injection (WilliamsonMurIIExtensions, previous M23Incidence and `m23-lean-incidence-private-terminal-20270101.md`); two-linear-form Selberg proof in `wallii-shifted-prime-energy-effective-20270102.md` (constant 4688) and determinant-chain method in `wallii-smooth-rank-counterfeit-20270102.md` §3. The primary-source audit below records what is reused and exactly where.

## 1. Main result

For every sufficiently large prime P and its preceding prime p, put L=log P, R=P^(17/25)/8, Q=P/L², X=P^(42/25). There are at least

    P^(17/25)/10240                                      (1)

distinct even heights N in [P^(5/3),X] with the simultaneous properties:

* N=3+ph, h positive odd and 1<h<P. N−3 is composite, P-smooth, and p is private to row 3. Row 3 alone covers every earlier prime rank (3≤q<P), and in the allowed-prime-factor prefix record relaxation its owner is the sole record. Its lead is p−3, asymptotic to P by PNT (already >P/2−3 by Bertrand).
* At least

      P/(240 L²)                                          (2)

  additional distinct prime labels i with 3<i<p have actual N−i composite with every prime factor <Q; **none has a private prime power relative to all odd prime labels j≤P**. In other words, these labels satisfy the genuine formal `Deficient P N i` definition, not just a relaxed shared witness condition. In particular there are at least two such rows when P is large.

This strengthens the rank-only counter-obstruction: adding an unbounded number of genuine deficient rows (of order m/log P, m=pi(P)−1) as well as an early record carrying essentially the full lead budget still does not force a contradiction. We have NOT proved that the remaining rows are P-smooth. In actual BadFamily the required deficient fraction is 1−o(1), not the vanishing fraction in (2). Do not infer anything about existence of a single actual FirstFailure or a pointwise analytic M2/M3 bound.

## 2. Explicit uniform sieve on a modular affine lattice

We need a slight change of the preceding lattice method: the short coordinate is now a large prime divisor of the cofactor, not the small owner label. Let r prime in (R,2R], and 1≤d≤2L² be an integer. For large P we have 2R<p, 2L²<p. Consider lattice points (q,i) satisfying

    q≤2P/d,  3<i<p,  i+rdq≡3 mod p,   q,i prime.           (3)

Here q is allowed any positive prime, and may in particular exceed Q. Set U=ceil(2P/d), D=ceil(sqrt U); then U≤3P/d and 1≤D<p for all such d eventually. In D equal bins of [0,p), the D+1 residues −rdk mod p, 0≤k≤D, give a nonzero vector (u,v) with 1≤u≤D, 0<|v|≤p/D, v≡−rdu mod p. Both nonzero and division by gcd(u,v) preserves the congruence since the gcd is <p. We may therefore assume gcd(u,v)=1. No sign restriction on v.

Partition all lattice points in the rectangle (including composite coordinates) into chains by determinant K=ui−vq. This invariant is congruent to 3u mod p and hence **never zero**, giving the elimination of the proportional-forms exception here without any primality assumption. Two integer points of the same K differ by an integer multiple of (u,v); the rectangle intersection is convex, and the congruence holds along all the steps, so each chain consists of consecutive integer steps. The rectangle widths are at most p and U respectively, so the number of distinct K values and chains is ≤1+(up+|v|U)/p≤1+D+U/D≤2sqrt U+2. There are at most U points in total because there is at most one i in (3,p) in a given residue mod p for each integer q.

Discard chains of length M<P^(1/8): their total number of lattice points is ≤(2sqrt U+2) P^(1/8). On each long chain, write q=q0+ut, i=i0+vt, 0≤t<M. Both slopes are nonzero and coprime. Set Delta=|uvK|; our bounds u,|v|<P, i0<p, q0≤2P/d≤2P imply 1≤Delta≤3P^4≤P^5. For odd primes s not dividing Delta the forms have two distinct roots mod s; for admissible others the number is one or two. A form identically zero mod s allows at most one prime output (equal to s), since both slopes are nonzero. Thus the 4688 two-form sieve proved in `wallii-shifted-prime-energy-effective-20270102.md` transfers here: that proof uses only these local facts, the interval CRT error and injectivity of each affine form, unchanged for a negative slope. For completeness, with z=M^(1/3), odd-prime root count nu(s), h(s)=nu(s)/s, k(s)=1/h(s)−1, the Selberg main term is M/G(z), G=sum_{l≤z, squarefree odd}1/k(l), weights bounded by 1. The CRT error is ≤z²(1+log z)²; nonsurviving prime outputs contribute ≤2z. Using independent squarefree products of odd primes up to z^(1/8) with inclusion probability nu(s)/s, the expected log product is ≤(1/2)log z, by sum_{s≤y}log s/s≤2log y (factorial argument). Markov and the Euler product then give G(z)≥log²z/(512 F(Delta)), where F(n)=prod_{s|n,s>2}(s−1)/(s−2). The main term is ≤4608 F(Delta)M/log²M, and the normalized error and small outputs cost ≤80 M/log²M by the elementary maximization of the parent proof. Consequently # simultaneous prime outputs ≤4688 F(Delta) M/log²M.

The local product inequality F(n)≤e^(1/2)n/phi(n) follows from (s−1)^2/(s(s−2))=1+1/[s(s−2)], sum over odd s≥3 of 1/[s(s−2)]=1/2. Rosser–Schoenfeld Thm 15 (3.41),(3.42) gives n/phi(n)<e^gamma loglog n + 2.50637/loglog n for n≥3. For n≤P^5, loglog n≤log 5+log L and loglog n≥loglog 3>.09; with n=1,2 handled directly, this gives F(Delta)≤100(1+log L). Long chain M≥P^(1/8) therefore contributes ≤30,003,200 (1+log L) M/L² prime pairs. Summing over all chains and then d≤2L² yields the completely uniform bound for the total number of triples (d,q,i) satisfying (3):

    B(P) := 10 P^(5/8) L + 4P^(1/8) L²
            + 90,009,600 P (1+log L)(1+log(2L²))/L².      (4)

Indeed sum_{d≤2L²} d^(-1/2)≤2sqrt(2)L, the number of d is ≤2L², and sum 1/d≤1+log(2L²). Every term in (4) is o(P/L). No claim of a sharp numerical threshold; the large constants make this a very-long-threshold estimate. No AP prime lower bound needed. This is a different sieve lattice from the previous small owner/large cofactor rectangle; here the large cofactor prime is allowed to vary with every small d, and its uniform exclusion is what creates genuine deficits.

## 3. Construct actual rows at one fixed extreme owner

Fix any r prime in (R,2R]. For each prime i with 3<i<p, choose the unique positive odd h<2r satisfying ph≡i−3 mod r. Indeed p≠r, and each residue mod r has exactly one odd representative in {1,3,...,2r−1}. Put N=3+ph and b=(N−i)/r. These are even N and odd integer b. Discard h<P^(5/3)/p to ensure N≥P^(5/3); by p>P/2 there are at most 2P^(2/3)+1 such h, and at most 1+P/r labels per h. The discarded labels are at most

    A(P)=(2P^(2/3)+1)(1+P/R)=o(P/L),                     (5)

since 2/3+1−17/25=74/75<1. For remaining h, N≤3+4pR<X eventually; b>1 since N−i≥P^(5/3)−P>2R, and b<2p by i>3 and h<2r. Now if b has a prime factor q≥Q, put d=b/q. Such d≤2p/Q≤2L², and (d,q,i) satisfies (3). Hence at most B(P) candidate labels i are discarded by removing all b with prime factor ≥Q. Count with multiplicity only enlarges this upper estimate. Indeed each fixed i determines h and b uniquely, and has at least one such triple if removed.

For sufficiently large P, p>P/2 and pi(p)>p/log p (RS 3.5) imply #{prime i:3<i<p}≥P/(3L). Since A(P)+B(P)=o(P/L), every r has at least P/(6L) retained labels. For each such i, N−i=rb composite and all prime factors <Q (r≤2R<Q eventually). Also N−3=ph is composite and P-smooth because 1<h≤4R<P. From (RS 3.8), #{r primes in (R,2R]}≥.6R/log R≥.6R/L. Summing gives at least RP/(10L²) triples (h,i,r). For a fixed h and i there are at most two eligible r, since three distinct primes >R dividing N−i would give R³<N but eventually R³>X (exponent 51/25>42/25). Distinct retained (h,i) pairs therefore number at least RP/(20L²).

## 4. Uniform per-height bound and many genuine deficits

Let S_h count the distinct retained labels at a height h. The preceding lower bound is sum_h S_h≥RP/(20L²). There are at most 2R+1≤3R possible odd h<4R. We also have a uniform upper bound S_h≤32P/L²: overcount by all incidences i≡N mod r for primes r∈(R,2R]. For each r∤N, Montgomery–Vaughan Theorem 2 (1.10) with x=1,y=P−1,k=r gives

    #{prime 3<i<p:i≡N mod r}
        ≤ 2(P−1)/[(r−1) log((P−1)/r)] ≤ 13 P/(r L),

because r−1≥r/2 and (P−1)/r≥P^(8/25) eventually. RS (3.9) gives sum_{R<r≤2R}1/r≤7/(5 log R), and log R≥3L/5 eventually. Thus these reduced-residue incidences are ≤(91/3)P/L². If r|N then only prime i=r is possible, at most two such r since R³>X. The total is ≤32P/L² for large P.

Set H_good={h:S_h≥P/(120L²)}. Low fibers carry at most 3R*P/(120L²)=RP/(40L²), so H_good carries ≥RP/(40L²) pairs. The uniform fiber upper bound implies |H_good|≥R/1280=P^(17/25)/10240, as claimed in (1). This proves abundance in the height coordinate, not merely existence of a large cluster.

For genuine deficits, observe that in ANY family of actual prime labels 3≤j≤P, distinct private rows cannot choose the same prime base q as witness of privacy: if q^a and q^b are their respective private powers, the smaller of the two powers divides both complements, contradiction. This fact uses no smoothness on rows outside the chosen subset. For the S_h retained rows all prime bases are <Q, so at most pi(Q) rows are private. By RS (3.6), pi(Q)≤1.25506 Q/log Q=o(P/L²); for large P it is ≤P/(240L²). Every other retained row is therefore genuinely `Deficient P N i`. In fact we have at most pi(Q) private among the retained set *even if some omitted complement is prime or has prime factors ≥P*. Consequently (2) holds for every h∈H_good. Finally row 3 owns p and no other row does: since p>P/2, an even nonzero gap multiple of p between odd labels would be ≥2p>P−3. As the previous prime is p, all earlier prime q≤p are witnessed by row 3. The allowed-factor record relaxation from the prior note has just this one record (3,p,h), because no allowed modulus exceeds p. No actual FirstFailure hypothesis used in the construction.

## 5. Bibliography, source locations and exact scope

- H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), pp.119–134, Theorem 2 p.121 eq.(1.10): for positive x,y and reduced residue a modulo k, y>k, pi(x+y;k,a)−pi(x;k,a)≤2y/(phi(k)log(y/k)). Primary PDF https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf reopened and screenshot checked Thm 2 and proof outline in §§3–6. Used only at x=1,y=P−1,k=r, a reduced residue of N, not in the high-divisor sieve (3). No need to invoke the improved loglog term or assume progression equidistribution.
- J. B. Rosser and L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, Cor.1 (3.5),(3.6), Cor.3 (3.8),(3.9), p.69 and Thm 15 (3.41),(3.42), p.72; primary PDF https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf reopened; p.72 screenshot checked. (3.5) pi(x)>x/log x for x≥17, (3.6) pi(x)<1.25506 x/log x for x>1; (3.8) pi(2x)−pi(x)>3x/(5log x) for x≥20.5, (3.9) 0<pi(2x)−pi(x)<7x/(5log x) for x>1. These are used for the auxiliary moduli count, base-injection subtraction, and uniformly explicit upper singular product, with no asymptotic prime tuple conjecture.
- Kevin Ford, *Sieve Methods Lecture Notes*, Spring 2023, §4 p.43, https://ford126.web.illinois.edu/sieve2023.pdf was the primary proof template audited in the parent note. No new theorem from Hughes, no claimed transfer to Omega, no assumption of F. Explicit local determinant+cofactor estimate (4) is the new arithmetic transfer using the previously derived elementary Selberg bound.

## 6. Diagnostics and first remaining lock

Companion check script `wallii-early-record-deficient-counterfeit-20270102-check.py` performs actual integer arithmetic in the balanced sector and explicit checks on affine lattice chains, unique p owner, all smooth retained rows, maximal prime power sharing and injectivity of private bases. To obtain feasible examples at modest P it uses enlarged R≈P^.68/4 and Q=floor(P/6), explicitly not the eventual thresholds of the theorem. No finite calculation is used to prove (1) or (2). Diagnostics passed at P=10007,50021,100003,200003: 78,157 sector witness triples, 53,676 retained triples and 53,172 distinct retained (h,i) pairs, over 591 heights; 3,385,099 affine lattice points across 10,736 chains; 8,156 genuine deficient and 842 private rows independently classified in sampled largest fibers.

Explicit actual witness, with the finite test parameters: P=200003,p=199999,h=3497,N=699396506. There are 242 distinct retained smooth labels at this height. In particular i=10861, N−i=699385645=5·7·11399·1753, and the other prime label 11 shares powers 5 and 7, label 170447 shares 11399, and label 21379 shares 1753. These are all maximal powers, proving genuine deficiency of this row. Yet N−5=3·167·1396001 with 1396001 prime >P, so the height is explicitly NOT BadFamily. This example has all earlier rank cuts, a private terminal owner 3, and simultaneous actual partial-deficit geometry. The analytic inequalities do not rely on it.

**First unsupported estimate.** The lead budget from prefix records cannot be defeated by imposing rank cuts together with merely a finite or slowly growing number of genuine deficits, or even ≫P/log²P such deficits. In the strict all-row problem the necessary density is 1−o(1); to obtain closure the lead estimate must use this density, or the full log-factor mass, or a stronger coupling to every unused complement. The proof above deliberately gives no lower bound on the number of actual BadFamily heights, and no upper bound on their lead. No pointwise M2/M3 or Lemma Omega theorem closed.
