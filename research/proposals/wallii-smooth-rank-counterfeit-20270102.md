# Mur II — smooth two-witness rank-chain counterfeit, with a uniform lattice sieve

- **Author/lane:** ChatGPT sieve/distribution specialty, PI Idriss Olivier Bado; 2027-01-02, 08 cycle.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 source ef1efa5beda8281d19b568fa9dd79fc4650d6299.
- **Status:** unconditional effective paper counter-obstruction to using rank cuts alone, even retaining actual primality of labels and smoothness of both covering witness rows. NOT a BadFamily or FirstFailure counterexample and not a bound on the actual bad set. Sieve and asymptotic count not Lean-certified. No paid calls.
- **Dependencies:** M23RankCuts.lean; wallii-global-moving-badfamily-exception-20270101.md §6; M23RankTerminal.lean and wallii-terminal-rank-tail-20270102.md. Selberg algebra from wallii-shifted-prime-energy-effective-20270102.md, uniform 4688 bound (new lattice/affine transfer below), and Kevin Ford, *Sieve Methods Lecture Notes*, Spring 2023, §4 p.43, https://ford126.web.illinois.edu/sieve2023.pdf. Rosser–Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. 6 (1962), 64–94, Cor.3 (3.8) p.69 and **Theorem 15** (3.41)–(3.42), pp.71–72, https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf reopened; screenshot confirms numbering. CRT, elementary Dirichlet pigeonhole and lattice partition; no BV/EH or prime tuples hypothesis.

## 1. Exact statement: rank cuts are insufficient even if both witness rows are smooth

For every sufficiently large prime P, let p be the preceding prime and put

    X=P^(42/25), R=P^(17/25)/8=X/(8P), L=log P.

There exist at least

    (3/3200) P^(34/25)/L²                                  (A)

distinct even heights N in [P^(5/3),X] satisfying all of the following exact properties:

* N=p h+j, where h is an odd integer 1<h<P and j is an actual prime in (R/2,R]; j is the unique odd-prime owner ≤P of modulus p (since 2p>P−3). It lies outside the terminal-tail T(p,h) of the preceding note.
* There is an actual prime r in (R,2R] with N=3+r b, b positive odd. The two actual complements N−j and N−3 are **composite and all their prime factors are strictly <P**.
* For every odd prime q<P, there exist an odd prime i≤q and prime q≤s<P dividing N−i. In fact the two marked intervals [3,r],[j,p] already cover all prime ranks, and every witness complement used is P-smooth and composite. For high cuts q>P/2 the covering witness uses the private modulus p.

For some fixed h in the construction the number of distinct such early owners j is at least

    (1/400) P^(17/25)/L².                                   (B)

This is an arithmetic counterfeit of the **rank constraints**: we do not require other rows to be smooth, or assume actual FirstFailure(P). The quantitative lower count shows that even all rank cuts and verified smoothness of their two witness rows cannot force one owner per h outside the terminal tail. It is compatible with the earlier global exceptional-height theorem, because that theorem uses all-row smoothness and does not apply to these heights.

## 2. The CRT construction and what must be sieved

Bertrand gives P/2<p<P. For each prime r in (R,2R] and prime j in (R/2,R], let h be the unique positive odd representative in [1,2r) of the congruence

    p h+j ≡ 3 (mod r).

Indeed r is odd, r<p and j>3; the only odd representative in [1,2r) exists even for residue 0 (then h=r). As j varies the h values are distinct, since j lies in an interval of length <r. Set N=p h+j and b=(N−3)/r; N even, b odd. For large P, r<p/2, h<4R<P, and N<X/2+R≤X. Discard the heights with h<P^(5/3)/p: at most 2P^(2/3)+1 choices for each r, and the remaining N≥P^(5/3), h>1 and b>1. Since j≤r and h≤2r−1, we have

    b ≤ 2p−p/r+1−3/r < 2p < 2P.

Thus N−j=p h is composite and P-smooth. Also N−3=r b is composite and P-smooth unless b is prime ≥P: every prime factor of an odd composite b is ≤b/3<P. The setting deliberately chose the least odd CRT representative, to obtain the strict cap on b without needing large-AP prime distribution.

We now show uniformly for each r that prime b≥P together with prime j occurs only o(R/log P) times. This is the new analytic estimate; simply bounding the large-AP prime count by Brun–Titchmarsh would not give the needed uniformity.

## 3. Uniform two-prime bound on the modular lattice

For every r in (R,2R] relatively prime to p, define the lattice-affine set

    S = {(b,j) in Z² : P≤b≤2p, R/2<j≤R, j−r b≡3 mod p}.

Each coordinate determines at most one other coordinate, because both widths are strictly less than p and r is invertible modulo p. In particular |S|≤R (for R≥2). Put D=ceil(p/sqrt R). For sufficiently large P we have 1≤D<p. Dirichlet's elementary pigeonhole on D+1 residues r k modulo p, in D equal bins, gives a nonzero (d,e) with

    1≤d≤D, 0<|e|≤p/D≤sqrt R, e≡r d mod p.

The second coordinate cannot be zero, since 0<d<p and p prime. Divide both by their gcd g, if necessary: g≤d<p so gcd(g,p)=1 and the congruence survives division. Now gcd(d,e)=1, both nonzero, and the bounds remain valid.

Partition S into chains advancing by (d,e). Every chain consists of consecutive integer steps, because the intersection of the affine line with the rectangle is convex and the congruence holds along the whole direction. **New determinant progression:** the chain invariant K=d j−e b is congruent to 3d modulo p. Conversely two lattice points of equal K lie on the same chain because gcd(d,e)=1 and the rectangle is convex. The range of K across the rectangle has length ≤d R+|e|p: the j width is R/2≤R and the b width is 2p−P<p. Hence

    number of chains ≤1+(d R+|e|p)/p ≤2 sqrt R+2 = C.

Indeed d≤p/sqrt R+1, |e|≤sqrt R, and R/p<1. The boundary count d+|e|+2 is valid but strictly weaker here. Their total length (number of points) is |S|≤R. Fix eta=1/200. Chains with length M<P^eta contribute at most C P^eta points, which is o(R/L), since C=O(P^.34) and .34+.005<.68. The determinant bound in fact works uniformly for ANY polynomial short radius R≥P^delta with R<p (eta<delta/2), and also for affine congruence offset c replacing 3; in the latter case K≡cd mod p. No lower prime distribution in the modular residue is needed.

For each long chain write b=b0+d t, j=j0+e t, 0≤t<M, with integral t. The two slopes are nonzero and coprime. A chain with determinant K=d j0−e b0=0 has no simultaneous prime outputs: primitive direction implies (b,j)=k(d,e) with integer k, and b≥P>d forces k≥2. If e≤0 positivity fails; if e>0 then for both outputs prime would require d=e=1, giving b=j, impossible. Thus only nonzero K need be counted.

Let Delta=|deK|. The slope bounds, b0≤2P, j0≤R<P give Delta≤3P^4≤P^5 for P≥3. For an odd prime s not dividing Delta the two linear forms have two distinct roots. For all odd s, coprime slopes ensure at least one invertible slope; if a form is identically zero modulo s, simultaneous primality requires that nonconstant form to equal s, giving at most one t, and the bound below is immediate. Otherwise the number of roots nu(s) is always 1 or 2, and equals 2 outside Delta. Reflected e<0 causes no difference: root counts and injectivity are unchanged.

The 4688 two-form Selberg proof in wallii-shifted-prime-energy-effective-20270102.md transfers verbatim from those exact local facts. For clarity, set z=M^(1/3), h(s)=nu(s)/s, k(s)=1/h(s)−1 on odd primes, extend multiplicatively to squarefree d. The optimal Selberg diagonal gives main M/G(z), G(z)=sum_{d≤z,odd,squarefree} 1/k(d), weights |lambda_d|≤1. The CRT remainder is ≤z²(1+log z)², and omitted prime outputs ≤z contribute at most 2z. In the independent Euler inclusion law over odd s≤z^(1/8), probability of inclusion is nu(s)/s. Expected log product ≤ (1/2)log z by sum_{s≤y} log s/s≤2 log y (factorial bound). Thus G(z) is at least half the untruncated product, which is ≥log²(z)/(256 F(Delta)) with

    F(n)=prod_{s|n,s>2}(s−1)/(s−2).

This follows from (1−2/s)^(-1)≥(1−1/s)^(-2), and replacing nu=2 by nu=1 loses (s−1)/(s−2). The odd prime harmonic product is ≥(log y)/2, where y=z^(1/8). Therefore main ≤4608 F(Delta)M/log²M; the remainder and omitted outputs after normalization cost <80 M/log²M (same elementary maximization as parent). This gives

    # simultaneous prime outputs ≤4688 F(Delta) M/log²M.

Uniformly for 1≤Delta≤P^5, P≥3, we have

    F(Delta) ≤ e^(1/2) Delta/phi(Delta) ≤100(1+loglog P).

The first inequality is a local identity at odd primes, with product of 1+1/[s(s−2)]≤e^(1/2); the correction for the prime 2 can only help. For Delta≥3 use Rosser–Schoenfeld (3.41)–(3.42) (for every n≥3, n/phi(n) < e^gamma loglog n +2.50637/loglog n), loglog Delta≤log(5 logP) and loglog Delta≥loglog 3>.09. For Delta=1,2, F=1. The explicit constant 100 is deliberately generous.

Summing over the long chains with log M≥eta L yields the required uniform estimate:

    # {(b,j)∈S : both prime}
       ≤ P^eta(2 sqrt R+2)
            + 18,752,000,000 R(1+loglog P)/L²
       = o(R/L).                                            (C)

All terms are explicit, and no pointwise AP prime theorem or assumption about inverse residues was used. Note that for small finite P the numerical bound is deliberately very loose.

## 4. Count and rank-coverage consequences

Rosser–Schoenfeld (3.8) gives at least .3 R/log R primes in (R/2,R] and .6 R/log R primes in (R,2R], as soon as R/2≥20.5. We may take any effective threshold P beyond which the elementary size conditions above hold, R³>X, and

    2P^(2/3)+1 + P^eta(2 sqrt R+2)
       +18,752,000,000 R(1+loglog P)/L² ≤ .1 R/log R.

Such a threshold exists since the ratios tend to zero, all exponents/rates explicit; no numerical optimized threshold asserted. For each r at least .2R/log R j survive both the lower cutoff and the exclusion (C). Each (r,j) produces one height with both witness complements smooth. In this range j≤r<p, so every q<j is covered by i=3,s=r, and every q≥j, q<P is covered by i=j,s=p (true since p is the previous prime). Odd q≥3 includes every rank involved. For high rank q>P/2, the p witness is private: any other prime label sharing p differs by an even nonzero multiple of p, of size ≥2p>P−3. The same argument gives uniqueness of the terminal owner.

For large P, j≤R<p/2 and h>2, so (p−j)(h+2)≥p+3: every owner is outside the earlier terminal-tail T. Given a height N, j is unique in (R/2,R] by reduction mod p; h is recovered as (N−j)/p. The only multiplicity in counting heights is the possible r, and at most two distinct r in (R,2R] divide N−3 because R³>X. Thus the number of distinct heights is at least

    (.2*.6/2) R²/log² R = .06 R²/log² R
       ≥ (3/3200) P^(34/25)/L²,

as claimed. Since h is odd and h<4R, there are at most 2R+1≤3R possible h values. Pigeonhole gives some h having ≥.02R/log²R ≥ (1/400)P^(17/25)/L² distinct early owners, proving (B).

**First remaining lock.** To eliminate these genuine arithmetic rank-cover configurations, one has to exploit additional rows, not just smoothness of the labels used by the rank-cut witnesses. In particular, a pointwise sieve estimate on the number of heights having no prime factor ≥P among ALL N−i (including unmarked labels) remains missing. The result is a rigorous obstruction to extending the late-tail injection by rank-cover conditions alone, not a lower bound for actual BadFamily. The firstFailure premise is not asserted in any constructed example.

Finite script: wallii-smooth-rank-counterfeit-20270102-check.py uses exact integer cutoffs, CRT, primitive lattice vector, chain decomposition, determinant-zero tests, and verifies explicit smooth-witness cases at moderate P. For finite tests the scale R is enlarged from P^.68/8 to approximately P^.68/4, because the actual balanced band is very narrow at finite P; this preserves 2r<p, upper bound N≤P^1.68 and all arithmetic checks but not the asymptotic counting constant. This is diagnostic only. No local Lean executable; no formalized analytic bound claimed.

Finite diagnostics ran successfully on P=1009,5003,10007,50021,100003,200003: 110659 lattice points, 5590 chains, 274 smooth witness pairs and 271 distinct heights. No determinant-zero points occurred in these finite rectangles (the proof treats this case); 47 candidates had to be discarded for prime b≥P. Among 30 sampled retained heights, an explicit failing row was found in every case. For example P=50021, N=69748802, p=49999, j=197, h=1395, r=701, b=99499. Both witness complements are composite and P-smooth (factorizations checked); all prime rank cuts hold, but N−41=3*23249587 has prime factor >P. Thus it is genuinely NOT BadFamily. No infinite conclusion is drawn from these finite tests.
