# Fixed-power widening — a constant fraction of genuine deficits under extreme rank coverage

- Arithmetic lane, PI Idriss Olivier Bado; 2027-01-02 09 cycle.
- Source: PR #121 3d68b4a0425594a2633ecbb308a031240159d845, same-cycle baseline `wallii-early-record-deficient-counterfeit-20270102.md` and growing-band addendum. This is a genuinely stronger transfer using a two-dimensional lattice sieve, not a restatement of the one-dimensional chain estimate or an assumed singular-series average.
- Status: unconditional paper proof, eventual explicit constants; no claim of numerical starting threshold or Lean certification. No BadFamily existence claimed, no Goldbach/M2/M3 closure. No paid calls. All source dependencies are those audited in the baseline (RS Cor.1,3; MV Thm 2 (1.10); Selberg algebra), with the new two-dimensional geometry proved below from Bezout and CRT.

## 1. Theorem

Let P be a sufficiently large prime, p its preceding prime, L=log P. Put

    theta=10^(-7), H=P^(17/25)/4, A=H P^(-theta),
    Q=P/L², X=P^(42/25).

There exist at least P^(17/25)/207360 distinct even heights N=3+ph in [P^(5/3),X] for which the single private terminal owner 3 covers every earlier prime rank, and at least

    theta P/(1920 L) = P/(1.92*10^10 L)                    (1)

**genuinely deficient unused prime labels** 3<i<p, all of their complements composite with every prime factor <Q. Here the deficit count is a fixed positive proportion of m=pi(P)−1 asymptotically; the explicit constant is very small. Thus all rank cuts plus a fixed positive fraction of actual deficient rows and a lead >P/2−3 do not by themselves force a contradiction. This does not rule out a contradiction using the 1−o(1) deficient fraction necessary for actual BadFamily. We have no assertion about P-smoothness of all unused rows.

## 2. Remove a sparse set of auxiliary primes before sieving

For each auxiliary prime r in (A,H/8], put V=H/r so 8≤V≤P^theta. For every integer 1≤d≤2VL² use

    U=ceil(2PV/d),   P/L²≤U≤3P^(1+theta)/d.

The last upper bound holds for large P since 2PV/d≥P/L²>1. Define the integral homogeneous lattice

    L_{r,d}={(u,v)∈Z²: v+rd u≡0 mod p}.

The scaled sup norm is max(|u|/U, |v|/p). Call an auxiliary r exceptional if for some d in that range there is a nonzero vector in L_{r,d} of scaled norm ≤P^(-7/10). Such a vector has

    |u|≤3P^(3/10+theta)/d,    |v|≤P^(3/10).

Both coordinates are nonzero: d≤2P^theta L²<p, r<p, p is prime; a zero coordinate would force the other to be a multiple of p, with absolute value strictly smaller than p. Negating both coordinates if needed, we may take u>0. For fixed d,u,v, the congruence r≡−v/(du) mod p specifies at most one possible r in (A,H/8]⊂(0,p). Here p∤du since both positive d,u<p. Consequently even allowing all integer r, the number exceptional is bounded by

    E(P) ≤ 6P^(3/5+theta) sum_{d≤2P^theta L²}1/d
         ≤ 6P^(3/5+theta)(1+log(2P^theta L²)).              (2)

The reciprocal-prime sum over these r costs at most E(P)/A ≤24 P^(−2/25+2theta)(1+log(2P^theta L²))→0. By RS Cor.3 (3.8),(3.9), as in the growing-band version, J=floor(log_2(H/(8A)))≥theta L/(2log 2) complete dyads (A 2^j,A 2^(j+1)] each contribute ≥.3/L to sum 1/r, yielding sum over all auxiliary r ≥(.15/log 2)theta>theta/5. At most J+1 dyads cover the band, each contribution ≤1.4/log A≤7/(3L), yielding sum over all ≤4theta eventually. Thus for the nonexceptional auxiliary primes,

    theta/10 ≤ sum_good_r 1/r ≤4theta                      (3)

for all sufficiently large P. This new exclusion uses only an elementary congruence count, not any assumed regularity of prime residues.

## 3. Explicit basis geometry for all remaining r and d

Fix nonexceptional r, admissible d, U as above and write L0=L_{r,d}. The covolume of L0 is p since a basis is (1,−rd),(0,p). Set D=ceil(sqrt U)<p (as U≤3P^(1+theta)). Dirichlet pigeonhole on D+1 residues −rd k mod p in D equal half-open bins gives 1≤u≤D, 0<|v|≤p/D, v+rd u≡0 mod p. Divide by gcd(u,v), which is <p, to get a primitive vector a=(u,v) still in L0 with the same bounds. Its scaled sup norm satisfies

    P^(-7/10)< lambda=max(u/U,|v|/p) ≤2/sqrt U.

The lower bound is exactly nonexceptional status; no lower bound on a coordinate separately is assumed. By Bezout choose integer b=(u',v') with u v'−v u'=p. Then b∈L0 since mod p this identity gives u(v'+rd u')≡0 and u nonzero mod p. The two vectors form a basis (det p equals the covolume). More explicitly, for z∈L0 both coefficient numerators det(z,b), det(a,z) are divisible by p by their common mod p congruence, so the coefficients are integers.

Replace b by b+ka for an integer k to reduce its coordinate corresponding to the larger scaled component of a:
- If u/U≥|v|/p, take |u'|≤u/2. The determinant identity gives |v'|/p≤1/u+|v|/(2p)≤1/(lambda U)+lambda/2.
- If |v|/p≥u/U, take |v'|≤|v|/2. The determinant identity gives |u'|/U≤p/(|v|U)+u/(2U)≤1/(lambda U)+lambda/2.

Thus in either case the sum of scaled sup norms of the two basis vectors is at most

    Lambda=(3/2)lambda+1/(lambda U)
      ≤3/sqrt U+P^(7/10)/U
      ≤4 P^(−3/10) L².                                   (4)

This explicit basis construction handles the potentially anisotropic lattice; only after excluding (2) is the boundary error controlled.

## 4. Uniform arithmetic two-dimensional sieve

We need to count prime pairs q,i in the affine lattice i+rd q≡3 mod p, 0<q≤U, 0<i≤p (an enlargement of the original admissible region). Let m be any positive integer coprime to p. For each fixed residue pair (a0,b0) mod m, its intersection with this affine lattice is a nonempty coset of m L0: write q=a0+mx,i=b0+my, and because m is invertible mod p the congruence for y+rd x mod p has a solution. Difference of two solutions gives m times a homogeneous lattice vector. Scale the coordinates by U,p respectively, mapping the rectangle bijectively to (0,1]²; the scaled m L0 basis has cell area m²/U and total scaled sup norm ≤m Lambda. For any coset, the half-open parallelograms based at its points tile the plane. A cell anchored at a point of the rectangle lies within its m Lambda-neighborhood; conversely any point in the square shrunk by m Lambda has anchor inside the rectangle. Hence if delta=m Lambda≤1/4, the count lies between (1−2delta)² U/m² and (1+2delta)² U/m²; the absolute discrepancy from U/m² is at most 5 U Lambda/m. This argument includes endpoints (cell boundaries of measure zero) and is uniform in the translated residue pair, without assuming arbitrary residue distribution.

Set z=P^(1/8), and let m be any squarefree odd integer supported on odd primes ≤z with m≤z². Then m<p, gcd(m,p)=1 and m Lambda≤4P^(−1/20)L²≤1/4 eventually. The number nu(m) of residue pairs for which m divides qi is multiplicative with

    nu(s)=2s−1,  g(s)=nu(s)/s²=2/s−1/s²    (s odd prime).
    nu(m) ≤ m 2^omega(m).

Therefore the count of lattice points with m|qi has main U g(m), multiplicative g, and absolute error ≤5U Lambda 2^omega(m). This density is now **independent of the affine slopes and their small prime factors**, in contrast to the one-dimensional chain bound.

For completeness the Selberg square algebra is unchanged: squarefree weights rho_d supported d≤z (odd primes), rho_1=1; expand (sum_{d|qi}rho_d)^2, main quadratic form sum_{d,e}rho_d rho_e g([d,e]). Let k(s)=1/g(s)−1>0 extended multiplicatively squarefree, G=sum_{d≤z, odd squarefree}1/k(d). Put t_l=mu(l)/(G k(l)); define rho_d g(d)=sum_{u≤z,d|u}mu(u/d)t_u over odd squarefree u. Then rho_1=1, main term 1/G by inversion and 1/g(gcd(d,e))=sum_{l|gcd(d,e)}k(l). Absolute rho_d≤1 because 1/(g(d)k(d))=sum_{e|d}1/k(e), and multiplying by the numerator sum_{j≤z/d,(j,d)=1}1/k(j) only counts terms contained in G (distinct ej). Thus the entire CRT/boundary remainder costs at most 5U Lambda z²(1+log z)^2, using 2^omega([d,e])≤tau(d) tau(e), sum_{d≤z}tau(d)≤z(1+log z).

The main lower bound follows without a singular factor. In the Euler product over odd primes s≤y=z^(1/8), use independent inclusions with probability g(s)≤2/s. Expected log product ≤4log y=(1/2)log z by the elementary factorial estimate sum_{s≤y}log s/s≤2log y. Markov gives at least half of the normalization product in squarefree products ≤z, and

    1/(1−g(s))=(1−1/s)^(-2).
    prod_{3≤s≤y}(1−1/s)^(-1) ≥ (log y)/2.

Hence G≥(log z)^2/512. This is the baseline elementary Selberg lower bound with the singular factor removed by the exact two-variable density.

Any prime pair not sifted has q≤z or i≤z. The congruence gives at most one i in (0,p] for each q, and at most 1+U/p choices q for each i because rd invertible mod p. So omitted prime outputs contribute ≤z(2+U/p). Combining all terms, the prime pair count is

    ≤512 U/log²z +5U Lambda z²(1+log z)² + z(2+U/p)
    ≤33000 U/L²                                          (5)

eventually, uniformly in nonexceptional r and every admissible d. Indeed 512/log²z=32768/L², the second term is O(U P^(−1/20)L^4)=o(U/L²) by (4), and the last is o(U/L²) from U≥P/L², p>P/2. No unverified distribution theorem entered (5); this elementary square-sieve argument is the new two-dimensional transfer.

## 5. Complete the arithmetic construction

For each good auxiliary r, choose h odd in [H,2H] and prime i with 3<i<p satisfying ph≡i−3 mod r, put N=3+ph, b=(N−i)/r. All such N are even in the desired sector for sufficiently large P, because P/2<p<P and P^(17/25−2/3)→∞. There are ≥P/(3L) prime labels i by RS (3.5), and for each i at least H/(2r)−1≥V/4 allowable h, since r≤H/8. Thus ≥PV/(12L) candidate pairs. We have b>1 odd, b<2PV. If q≥Q is a prime divisor of b, write b=dq; d≤2VL², i+rdq≡3 mod p. Each bad (h,i) gives one or more such triples (d,q,i); any one triple determines h. We can bound the number discarded by summing (5) over d≤2VL²:

    B(P,V)≤99000 (PV/L²)(1+log(2VL²)).

Divide by PV/L: uniform limsup ≤99000 theta=.0099<1/24 because V≤P^theta. Thus at least PV/(24L) actual pairs per good r survive, with b having all prime bases<Q and r<Q.

Since A³=P^(51/25−3theta)/64>X eventually, each (h,i) occurs for at most two r (three distinct factors >A would exceed N−i). Summed distinct pairs ≥PH/(48L)*sum_good 1/r≥theta PH/(480L) by (3). Let S_h be the fiber count of retained distinct i. The MV Brun–Titchmarsh inequality at x=1,y=P−1,k=r for r∤N gives at most 13P/(rL) prime labels per r, exactly as baseline §4, and at most one when r|N. There are at most two r|N because A³>X. Consequently S_h≤(13P/L)*4theta+2≤54theta P/L. At most H odd h in the fixed interval; fibers with S_h<theta P/(960L) carry ≤theta PH/(960L), leaving ≥theta PH/(960L) in the others. Hence ≥H/51840 good heights.

For each such h, every retained row N−i=rb is composite and all prime bases are <Q. Distinct private rows choose distinct prime bases of private prime powers, regardless of OTHER rows' factorization, as the smaller power would otherwise be shared. Thus among retained labels at most pi(Q)≤3P/L³≤theta P/(1920L) are private for large P. Every remaining retained i satisfies the exact `Deficient P N i` property relative to all odd prime labels≤P, giving (1). Row 3 has N−3=ph composite and P-smooth, p private by the even gap bound 2p>P−3, and it witnesses all earlier prime ranks. These conclusions do not assert actual FirstFailure.

## 6. First remaining lock

Unlike the previous narrow/growing-band counterfeit, this shows **a fixed positive fraction** of genuine unused deficiencies is compatible with the strongest possible singleton early terminal record. Our tiny constant cannot approach 1−o(1). For an actual closure attempt, it remains necessary to use the full smoothness constraints or their joint near-total deficit mass; an arbitrary positive-density subset does not suffice. This is a rigorous counter-obstruction to weakening that requirement, not to actual M2/M3 or Lemma Omega. All asymptotic thresholds are uniform in r,d,N by the displayed inequalities; they have not been optimized numerically. New basis/count geometry and analytic sieve are not machine-certified.

Finite standalone diagnostic `wallii-early-record-deficient-fixed-band-20270102-check.py` independently tested Bezout basis completion and reduction, exact rational scaled bounds, translated integer counts over 38,135 residue pairs, 407 CRT root-count checks and 144 bases at p≤49,999 with q widths p/3, p, 3p+9 (19,066,728 total counted lattice points over checked moduli). All tests passed; this tests the exact affine geometry including rectangles wider than p, not the asymptotic prime-pair sieve. No finite inference to (1).
