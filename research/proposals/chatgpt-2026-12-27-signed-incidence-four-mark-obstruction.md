# Wall II: natural-scale four-mark obstruction for a full signed-incidence family

- Author (lane): ChatGPT, independent analytical research lane for PI Idriss Olivier Bado.
- Date: 2026-12-27.
- Base commit: `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`.
- Task ID: Wall II / fixed-multiplier incidence / 2026-12-27-1207.
- Status: proposed unconditional analytical lemma, with proof below using published sieve and prime-distribution theorems; independent review pending. Not a proof of Lemma Ω or Goldbach. No claim concerning arbitrary shorter windows, growing multipliers, or explicit computable X_0.
- Assumptions: m is a fixed odd prime. X tends to infinity; X <= N < 2X, N even, m does not divide N, and either 3 divides N or m is not 2 mod 3. Constants may depend on m. No RH, EH, Chowla or binary prime-tuple asymptotics.
- Dependencies: Bombieri–Vinogradov in its standard prime-counting, maximum-over-reduced-residues form (arbitrary log saving), Brun–Titchmarsh, Mertens for primes, and the dimension-two Diamond–Halberstam–Richert (DHR) sieve. This is a new, separate lane from the near-root transfer in PR #138.

## Statement

Write L=log X, H=floor(X/L^3), z=(2X)^(1/17), and consider ALL prime labels ell in (H/2,H] with ell=N mod m. Define q=(N-ell)/m and r=N-q; for large X these are odd and >1. The eligible family E retains those labels for which ell*q*r is squarefree and every prime factor p of either side n=q,r satisfies p^17 >= n. A signed mark is a prime p|n with p^2 <= n, distinguished by side. Let h(ell) be the number of marks. Then h <= 34; h=0 is exactly a prime pair q,r.

For k=2,3 let B_k=sum_{ell in E} sum_{j=0}^k (-1)^j binom(h(ell),j), and let G be the number of successes. Define

    C_3=B_2-G=sum_{h>=3} binom(h-1,2),
    C_4=G-B_3=sum_{h>=4} binom(h-1,3),

where sums refer to the full eligible family. Let

    M=(li(H)-li(H/2))/phi(m),
    g_N(p) = 2/m                               if p=m,
           = 0                                 if p!=m, p|N,
           = 1/(p-1)                           if p!=m, p not|N, p|(m-1),
           = 2/(p-1)                           otherwise,
    V_N(z)=prod_{p<z}(1-g_N(p)).

The admissibility assumptions imply 0<=g_N(p)<1 for all primes. Uniformly over admissible N, for sufficiently large X,

    c_m M V_N(z) <= C_3, C_4 <= C_m M V_N(z)              (1)

with positive constants depending only on m. In particular BOTH corrections are >>_m H/(phi(m) L^3). The local product matters: it need not be bounded above by a constant times L^(-2) uniformly over N, since prime divisors of N can increase it. The conclusion is an order comparison with the full local product, not the assertion that either correction exceeds a prime-pair main term.

## Proof or derivation

### 1. Exact identities and local densities

The alternating binomial identity for h>=1 is sum_{j=0}^k (-1)^j binom(h,j)=(-1)^k binom(h-1,k), with out-of-range coefficients zero. For h=0 the sum is 1. This proves the C_3,C_4 formulas. The screen implies the number of prime factors of either side is <=17, hence h<=34.

Among prime labels the reduced congruence ell=N mod m is fixed. For p!=m, the two divisibility tests are ell=N mod p (q side) and ell=(1-m)N mod p (r side). If p|N both classes are zero and unavailable among reduced classes. If p not|N and p|(m-1), only the q class is reduced; otherwise both are reduced and distinct (p!=m). For p=m, the m lifts of ell=N mod m to mod m^2 give uniform q mod m, with bad classes q=0 or N, distinct. At p=2 the density is zero; the only possible saturation at p=3 when m!=3 is excluded by the hypothesis. The CRT therefore yields the displayed multiplicative local density for squarefree d, including the case m|d.

The DHR dimension bound follows uniformly from
    prod_{w<=p<y}(1-g_N(p))^(-1)
        <= (log y/log w)^2 (1+A_m/log w)  (2<=w<y).
Indeed outside finitely many small primes, g_N(p)<=2/(p-1); the ratio of (1-2/(p-1))^(-1) to (1-1/p)^(-2) is 1+O(p^-2). Mertens with O(1/log w) error and a fixed enlargement of A_m for small w give the claimed bound. It also gives V_N(z)>>_m (log z)^(-2), uniformly N.

### 2. Force FOUR independent, genuine marks before sifting

For j=1,2,3,4 choose distinct primes p_j in the following disjoint exponent bands:
    
    X^.0590 < p_1 <= X^.0592,
    X^.0593 < p_2 <= X^.0595,
    X^.0596 < p_3 <= X^.0598,
    X^.0599 < p_4 <= X^.0601.

Exclude primes dividing Nm(m-1). The number of excluded primes in each band is O_m(1), so their total reciprocal weight tends to zero. All p_j>z for sufficiently large X since .059>1/17. With t=p_1*p_2*p_3*p_4, t<=X^.2386. Impose p_1,p_2|q and p_3,p_4|r. This fixes a unique reduced label residue mod mt. Each of the four forced primes is <sqrt(q),sqrt(r) for large X, so these are actual signed marks, not merely divisors.

Count the multiset of incidences (ell,p_1,p_2,p_3,p_4) with ell prime in (H/2,H] satisfying these conditions. Sift this multiset by p<z dividing qr. The disjointness of forced and sifting primes is crucial. For each squarefree d supported on p<z, the count A_d of incidences with d|qr satisfies

    A_d = M T_X g_N(d) + R_d,
    T_X=sum_{admissible t} 1/phi(t)
       = prod_j sum_{p_j in band, p_j not|Nm(m-1)} 1/(p_j-1).

Indeed each t gives at most 2^omega(d) reduced classes mod mtd (including m^2 when applicable). The ratio of their number to phi(mtd) has precisely the local factors from section 1. Uniformly over N, Mertens gives T_X=(1+o(1))T_0, where

    T_0=log(.0592/.0590)*log(.0595/.0593)*
        log(.0598/.0596)*log(.0601/.0599)>0.

The modulus t identifies its four separate band primes uniquely. This precludes an extra multiplicity factor in the next estimate.

### 3. Weighted Bombieri–Vinogradov, with all modulus costs included

Set D=X^.258. For d<=D, Q=mtd<=m X^.4966. Since H is X times a logarithmic factor, eventually Q<=H^(1/2)/(log H)^B for any fixed B. Let E(Q) denote the largest absolute prime-count discrepancy on (H/2,H] among reduced classes modulo Q. The map (t,d)->Q is injective because t has four prime factors >z and d has only primes <z (with the fixed factor m removed). Thus for any A>0,

    sum_{d<=D} 4^omega(d) |R_d|
       <= sum_Q 8^omega(Q) E(Q)
       <= (sum_Q E(Q))^(1/2)
          * (sum_Q 64^omega(Q) E(Q))^(1/2)
       <<_{m,A} H/(log X)^A.                           (2)

Here d is always restricted to squarefree divisors of the sifting product. For the second factor, Brun–Titchmarsh gives E(Q)<<H/(phi(Q)L) uniformly on the stated range (including the main term). The Euler product
    sum_{Q<=H} 64^omega(Q)/phi(Q) << (log H)^64
follows by bounding with the product over p<=H; the contribution of all positive powers of p is 64*p/(p-1)^2. Hence the second factor grows by only a fixed log power, absorbed by an arbitrarily large log saving from BV. This explicitly covers the 4^omega(d) remainder weight in DHR, not just an unweighted average. No averaging over N is used.

### 4. DHR lower bound remains positive after four forced primes

The dimension-two DHR theorem gives a lower bound of the shape

    S >= M T_X V_N(z) [f_2(log D/log z)-o(1)]
         - 2 sum_{d<D} 4^omega(d)|R_d|.

Here the o(1) is uniform under the uniform dimension constant; see Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, Cambridge Tracts in Mathematics 177 (2008), Thm 9.1. A published transcription of both bounds is in C. S. Franze and P. H. Kao, *Almost-prime values of reducible polynomials at prime arguments*, J. Number Theory 210 (2020), 292–312, equations (19)–(20), https://arxiv.org/abs/1812.11280. The DHR dimension-two sifting limit is beta_2 approximately 4.266, as tabulated in C. S. Franze, *Sifting limits for the Lambda^2 Lambda^- sieve*, JNT 131 (2011), Table 1, https://arxiv.org/pdf/1012.3809#page=2. This is the DHR threshold, NOT the weaker 4.516 threshold from the latter paper's own alternative sieve.

In fact log D/log z -> 4.386, so f_2(4.35)>0 safely below our limiting parameter and above beta_2. Combining (2), T_X->T_0 and V_N(z)>>_m L^-2 gives at least
    (f_2(4.35) T_0 /4) M V_N(z)
sifted incidences for sufficiently large X. The two explicit numerical margins are .5-.4966=.0034 in the BV modulus exponent, and 4.386-4.35=.036 in the DHR parameter; neither is a borderline equality.

### 5. Squarefree and coprime removal, and conversion to row corrections

The sifted sides have no prime factor below z and q,r<2X, so their factors satisfy the required per-side screen. For q or r divisible by a square p^2 with p>=z, count the raw q in an interval of length O_m(H) with the corresponding congruence, obtaining at most O_m(H/z+sqrt(X)) rows by summing H/p^2+1. If gcd(q,r)>1, it has a prime p|N, p>=z; there are at most 17 such primes and their raw row count is O_m(H/z+1). The prime label ell cannot divide q or r: the quotient would be an integer >1 of size O_m(L^3)<z, contrary to roughness. These arguments delete O_m(H/z+sqrt(X)) rows. Each row has at most binom(34,4) forced incidences, so the discarded incidence mass is o(M V_N(z)), even without PNT bounds for the discarded rows.

Consequently at least (f_2(4.35)T_0/8) M V_N(z) forced incidences remain on E. For a row with h marks, its number K of forced incidences is <=binom(h,4) because the bands and sides identify each quadruple. For h>=4,

    binom(h-1,3)=(4/h)binom(h,4)>=(4/34)K.

It follows that C_4 >= c_4 M V_N(z) where c_4=(4/34)*f_2(4.35)T_0/8>0. Moreover
    binom(h-1,3)=(h-3)/3 * binom(h-1,2)
implies C_3 >= (3/31) C_4. This proves the lower sides of (1), and even implies a positive natural-scale number of rows with >=4 genuine marks (divide by binom(34,4) in the incidence lower bound).

### 6. Matching upper bounds, with the actual local product

Every eligible row has both q,r>=X/(2m) eventually. Its screen implies no prime factor below z_-=(X/(2m))^(1/17). Apply the dimension-two DHR upper sieve to the plain prime-label sequence (no forced primes), at the same D, sifting p<z_-. The same CRT calculation and weighted BV estimate, now with Q=md, give |E| <<_m M V_N(z_-). The ratio V_N(z_-)/V_N(z)=1+o(1) uniformly because the interval [z_-,z) has constant endpoint ratio and sum_{z_-<=p<z} 1/p=o(1); g_N(p)<=2/(p-1) there. Finally C_3<=binom(33,2)|E| and C_4<=binom(33,3)|E|. This proves (1).

## First unsupported estimate / gaps

The proof concerns a long label interval (length comparable to X/log^3 X), fixed m, and a relatively weak roughness screen. It does not supply a positive G, a sufficiently small upper coefficient for C_3 relative to B_2, or control in short windows with growing m. A necessary next estimate for this attack is a uniform signed, joint correlation bound yielding B_2-C_3>0 (equivalently B_3+C_4>0); separate upper orders of magnitude are insufficient. The four-mark obstruction specifically forbids treating the post-triple Bonferroni error as lower-order. It does NOT forbid an exact reconstruction or a sufficiently sharp bounded-coefficient estimate. The proof is asymptotic, with no numerical X_0 or Lean formalization. The small lower coefficient c_4 is only an obstruction to little-o, not a quantitative comparison that resolves positivity.

## Quantitative gain (or quantified obstruction)

Both second- and third-order truncation errors persist at the full local main-term scale, for EVERY admissible N sufficiently large (not only a subsequence or on average). Forcing four marks spends .2386 of the exponent and leaves .258 for dimension-two sifting; this succeeds only because the DHR threshold is below 4.386. The argument works with a varied fixed roughness exponent eta whenever 4 eta + beta_2 eta < 1/2, by choosing the four bands just above eta and leaving positive slack (other conditions unchanged). Thus the method isolates a genuine contribution beyond triples even in the full family.

Numerical diagnostic (independent small-integer implementation): 4,818 exact local density checks, including the m^2 case; 18,334 admissible even N between 50,000 and 600,000 for m=3; 96,125 eligible rows. Distribution of h: 0:4300, 1:19466, 2:29614, 3:20239, 4:12925, 5:7148, 6:1676, 7:674, 8:83. Both alternating identities checked for each N; no failures. In the diagnostic X=N varies per N. This does not test the asymptotic four narrow bands (which may be empty at modest X). Lean executable unavailable. Script supplied separately.

## Next action

Investigate whether partial exact recovery via the position-resolved incidence graph furnishes a sharply signed estimate at fixed N; any proposed neglect of h>=4 must be replaced by a new bound or cancellation. Do not rerun a paid API workflow. Current monitored scheduled run 52065671641 completed successfully; no newer run was visible at the time of this cycle. No paid calls or main modifications were made.

