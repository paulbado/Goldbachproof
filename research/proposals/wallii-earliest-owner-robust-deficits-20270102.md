# Early owner 3 with positive-density, deletion-robust true deficits for almost every preceding prime

- **Author (lane):** ChatGPT arithmetic/combinatorial and geometry lane, PI Idriss Olivier Bado.
- **Date:** 2027-01-02, 10 UTC cycle.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source PR #121 head 1d6bac8bf284b619db8f5d7afba3d8b1303a947f.
- **Task:** issue #1, actual rank cuts and genuine deficit multiplicity.
- **Status:** unconditional asymptotic paper counter-obstruction, not BadFamily construction, FirstFailure claim, or Wall II closure. All constants in the new mean and deletion bound explicit apart from eventual PNT errors; no numerical starting threshold or Lean certification.
- **Dependencies:** `Goldbach/WilliamsonMurII.lean`, `Goldbach/M23RankCuts.lean`, `Goldbach/WilliamsonMurIIExtensions.lean` (definitions/rank-cut/odd spacing). H. L. Montgomery and R. C. Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, Theorem 1 (1.4), p.119, proof §§1–2, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf ; primary source reopened and theorem checked. PNT from e.g. D. Zagier, *Newman's Short Proof of the Prime Number Theorem*, Amer. Math. Monthly 104 (1997), 705–708, theorem and full proof, https://www.ms.uky.edu/~sohum/ma330/files/manuscripts/newman_prime_no_thm.pdf ; PNT used also to derive reciprocal-prime sum below by partial summation. The optional "ordinary" qualification uses earlier independently audited #180, `wallii-global-moving-badfamily-exception-20270101.md` theorem (1), not a new proof of that theorem. No use of F, Hughes extension, smooth-number AP theorem, or uniform prime AP asymptotic.
- **Novelty versus previous work:** `wallii-fast-shift-robust-deficits-20270101.md` got positive-density robust rows over all terminal-owner residues collectively for most preceding primes, and used an average bad-class removal. The fixed-band note at source 1d6bac8 got earliest owner 3 for EVERY sufficiently large prime, but a very small fixed deficit fraction 1/(1.92e10). Here we strengthen the former to the SINGLE earliest residue 3 and to a pointwise nested-power removal lemma, and derive much larger fractions for almost every preceding prime. The every-prime earlier result is not superseded in its quantifier.

## 1. Exact statement

Let real Y tend to infinity, p prime in [Y,21Y/20], P its next prime, L=log Y. Put

    J=[(5/4)Y^(5/3), (3/2)Y^(5/3)], H=|J|=Y^(5/3)/4.
    B_p={N even in J: N≡3 (mod p)}.
    I_p={odd primes ≤p}, I_P={odd primes ≤P}, m_p=|I_p|.

For sufficiently large Y uniformly in p, all N∈B_p lie in [P^(5/3),P^(42/25)], have N=3+ph with h>1 odd and h<P, and the single prime label 3 satisfies every rank-cut witness condition at lower prime ranks q<P. This includes the true smooth nonprime witness N−3=ph, and p is private at owner 3 and hence the unique owner of p.

For an integer R≥1 call i∈I_p **R-robust deficient** (relative to ALL labels I_P) if every prime power q^a|N−i, a≥1, has at least R distinct other labels j∈I_P also divisible by q^a on complement N−j. Equivalently, for EVERY set of fewer than R other labels deleted from I_P, i remains deficient in the resulting labelled family. The definition includes deletion of owner 3 if i≠3; no claim that rank witnesses remain after deletion.

For a fixed α∈(5/6,1] and C≥0 put T=Y^α/L^C. Suppose R=R(Y)≥1 with R π(T)=o(Y/L), for example either of the two choices below. Except for at most 3Y^(2/3) preceding primes p (for sufficiently large Y), uniformly in the remaining p,

    (1/|B_p|) Σ_(N∈B_p) (# of R-robust deficient labels with all
      prime factors of N−i ≤T)/|I_P|
          ≥ 1−log((5/3)/α) − o(1).                        (A)

The robust rows counted are genuine unused labels i≠3, and their complements are composite, with all prime factors strictly <P. We prove (A) without asserting that all other complements are P-smooth.

Concrete consequences, with numerical thresholds eventual/unoptimized:

1. For any fixed B≥0, T=Y/L^(B+4), R=floor(L^B), mean ≥1−log(5/3)−o(1). At least 23% of the |B_p| heights have ≥|I_P|/3 robust deficient labels.
2. For T=Y^(11/12), R=floor(Y^(1/24)), mean ≥1−log(20/11)−o(1). At least 10% of |B_p| heights have ≥|I_P|/3 robust deficient labels.

The quoted proportions can additionally require that N is NOT BadFamily(P,N), after excluding at most O(Y^(2/3)) preceding primes total as shown in §6. The statements are asymptotic. These much larger fractions of genuine multi-deficit and singleton early-rank-cover examples still do not reach the 1−o(1) true deficit fraction available in an actual bad family: the theorem in `m23-lean-incidence-private-terminal-20270101.md` (source 52f4da1, statement §1, arithmetic transfer proof below it) proves uniformly in K=log N/log P with 5/3≤K≤2−ε that the private fraction in BadFamily is at most (8/(2−K)^2+o(1))loglog P/log P, by injection into low prime bases and the terminal two-form sieve. That analytic bound is a paper result, not a Lean certificate. Actual FirstFailure(P) is not asserted here.

## 2. Rank cover, balanced sector, and terminal uniqueness

PNT implies uniformly for sufficiently large p that P≤(101/100)p, since π(1.01p)−π(p)>0. Thus P≤(2121/2000)Y<1.061Y, and (1.061)^(5/3)<5/4. On the other end (3/2)Y^(5/3)≤Y^(42/25) eventually; hence J is in the specified sector, with Y≤p<P. For N∈B_p parity implies h=(N−3)/p odd; size gives h>1 and h≪Y^(2/3)<p<P for large Y. Hence N−3=p h is composite, every prime factor <P. Also P<2p, so two distinct odd-prime labels in [3,P] cannot both yield a complement divisible by p: their difference would be a nonzero even multiple of p, at least 2p>P−3. For every prime 3≤q<P we have q≤p (consecutive primes), so i=3, r=p satisfies i≤q≤r<P and r|N−i. Thus all arithmetic witness conditions of firstFailure_rank_cut are fulfilled, although the hypothesis of that theorem, actual FirstFailure, is NOT asserted. The full rank system is covered by this singleton as a matter of divisibility, not by wrongly reversing the theorem.

|B_p|=H/(2p)+O(1) since N enumerates an even arithmetic progression of spacing 2p; absolute discrepancy ≤1 for a closed interval. In particular eventually |B_p|≥H/(3p). Also m_p≥Y/(2L), and |I_P|=m_p+1 exactly.

## 3. Smoothness on a common interval, with no AP hypothesis

Choose the common odd candidate interval J'=[(5/4)Y^(5/3),(3/2)Y^(5/3)−ceil(21Y/20)] of length H'=H−O(Y). Let A be its odd integers all of whose prime factors are ≤T. Since α>5/6, T^2>X=(3/2)Y^(5/3) eventually, so any odd n∈J' has at most ONE distinct prime q>T dividing it (or any such prime to a power ≥2). Therefore nonsmooth odds are counted disjointly by primes T<q≤X. Since q>2, the count in J' divisible by q is H'/(2q)+O(1) with absolute error ≤1. Summing, with the possible endpoint q>X−ceil(21Y/20) also covered by its O(1) error,

    |A| = H'/2 ·(1−Σ_(T<q≤X) 1/q)+O(1+π(X)).             (1)

Here π(X)=O(Y^(5/3)/L)=o(H), while H'=H(1+o(1)). For the harmonic sum use partial summation of π(t)=(1+o(1))t/log t uniformly on t≥T (T→∞). Explicitly,

    Σ_(T<q≤X)1/q = π(X)/X−π(T)/T + ∫_T^X π(t)/t² dt
                  = log(log X/log T)+o(1)
                  = log((5/3)/α)+o(1).

Boundary convention π(t)=#{q≤t}. Uniformity follows because sup_{t≥T}|π(t)log(t)/t−1|→0 and the integral log(log X/log T) stays bounded. Thus |A|=(d_α+o(1))H/2 where d_α=1−log((5/3)/α). For all n∈A and i∈I_p we have n+i even in J. Conversely n+i≡3 mod p then N=n+i belongs to B_p. These form distinct pairs (N,i); there is no multiplicity from an alternative n. By the lower size of n>T and P<N−i for the sector eventual, such smooth complements cannot themselves be prime. No assertion is made on smooth numbers in an individual residue class.

## 4. Large sieve bound works simultaneously for every owner residue

Write e(x)=exp(2πix), Ahat(a/p)=Σ_(n∈A)e(an/p), and

    E_p=(1/p) Σ_(1≤a<p)|Ahat(a/p)|².

The main point is that even the fixed owner 3 is accessible, without averaging over owner residues. The reduced fractions a/p over p∈[Y,21Y/20] have circular spacing ≥(21Y/20)^(-2). The actual A support lies in an integer interval of length ≤H+2, and coefficients are 0 or 1. MV Theorem 1 (1.4) (S(x) over consecutive integer support of length M; pairwise distinct fractions modulo one, circular separation δ; inequality sum_r |S(x_r)|²≤(M+δ^(-1))·sum |a_n|²) gives

    Σ_p E_p ≤ (H+2+(21Y/20)^2)|A|/Y ≤ 3YH              (2)

for all sufficiently large Y (|A|≤H+1). Explicitly H/Y²→0 and 21²/20²<1.103, so 3 suffices. Hence E_p>HY^(1/3) for at most 3Y^(2/3) primes p. The theorem's a_n are integer-indexed on a consecutive support, with no AP distribution premise. Neither p nor residue is held fixed in applying the large sieve; the exceptional set depends on the chosen A, but not on owner residue.

Put A_p(r)=#{n∈A:n≡r mod p}; then E_p=Σ_(r mod p)(A_p(r)−|A|/p)^2 by finite Parseval. The prime labels I_p are distinct residues modulo p (including residue 0 from label p). For any c mod p,

    C_p(c)=Σ_(i∈I_p) A_p(c−i)
          = |A|m_p/p + Δ_p(c),    |Δ_p(c)|≤sqrt(m_p E_p). (3)

This is Cauchy–Schwarz on distinct residues; equivalently use the additive Fourier identity. Uniformly in all c, on the good p set,

    |Δ_p(c)|/(m_p|B_p|) ≤ 3p sqrt(HY^(1/3)/m_p)/H
                        ≤ 10 sqrt(L) Y^(-1/6),

using p≤1.05Y, m_p≥Y/(2L), H=Y^(5/3)/4. In particular choose c=3, a SINGLE residue, not the sum over prime owner labels. Since |B_p|=H/(2p)+O(1), the C_p(3) pairs are a subset of all smooth row pairs over B_p×I_p with normalized count

    C_p(3)/(m_p|B_p|) = d_α+o(1),

uniformly in good p. We only need this lower bound on the actual smooth-pair count. The small endpoint loss H−H'=O(Y) was handled before applying the sieve and does not implicitly discard a large AP contribution.

## 5. A pointwise robust-deficiency lemma for any actual labelled family

Fix ANY even N>P and real prime threshold T<P, any R≥1. For each prime q≤T and each a≥1, let S(q,a) be the finite set of labels i∈I_P with q^a|N−i. The S(q,a) are nested decreasing in a. The set of labels occurring in ANY S(q,a) of size ≤R is itself of size ≤R: since powers grow and N−i>0, the nonempty such sets are finite, hence there is a largest (if none, the union is empty). Equivalently take the first exponent a with |S(q,a)|≤R, which exists since all sufficiently high powers exceed N. All larger exponents give subsets of this same set. This argument uses actual powers and no smoothness assumption about the other rows.

If every prime base of N−i is ≤T and i fails R-robust deficiency, then some prime power q^a|N−i has |S(q,a)|≤R. Therefore at a SINGLE height,

    # {T-smooth labels failing R-robust deficiency} ≤ R π(T).   (4)

In particular R=1 gives the usual private-base injection. Formula (4) is simultaneously valid for all labelled subfamilies (with the S sets defined on that subfamily); it needs no averaging over classes and remains valid for all heights. Robustness here means every individual i has ≥R other witnesses for each of its powers, so after deletion of ANY fewer than R other labels all powers still have at least one witness. This permits a set of deleted labels chosen after seeing the powers and row i. Conversely if some power has <R other witnesses, deleting that set destroys deficiency; hence equivalence with the deletion quantifier. The witnessing labels may vary across powers. This is not the claim that one other label shares all powers.

At most Rπ(T) smooth labels per N are lost. By PNT π(T)≈T/log T, so for the two choices (polylog and power) the loss relative to m_p is respectively O(L^(-4)) and O(Y^(-1/24)). Subtract from C_p(3) over B_p and divide by |I_P|=m_p+1 to obtain (A). Since N−3=ph contains p>T, the owner 3 was never among the retained T-smooth rows. All retained complements are composite because N−i>T in this sector.

For f_N the robust fraction of all I_P, 0≤f_N≤1. If a proportion b of heights have f_N≥1/3, then mean ≤1/3+(2/3)b, hence

    b ≥ (3/2)(d_α−1/3−o(1))=1−(3/2)log((5/3)/α)−o(1).

For α=1 this limit exceeds .23. For α=11/12 this exceeds .10. Rational certificates: log((1+t)/(1−t))≤2(t+t³/(3(1−t²))) from the positive atanh series for t∈(0,1), using t=1/4 gives log(5/3)≤23/45; using t=9/31 gives log(20/11)≤8163/13640. Thus the first lower proportion limit is ≥7/30>.23 and the second ≥2791/27280>.10. Strict margins absorb all eventual errors. No numerical bound on Y₀ asserted.

## 6. Optional removal of actual BadFamily(P,N), yielding verified-theorem ordinary counter-obstructions

To require a height not in BadFamily, use only the earlier global moving-radius theorem (1), independently re-derived by Claude PR #180, in wallii-global-moving-badfamily-exception-20270101.md. Its exact statement: at fixed 0<ε≤1/3, for all sufficiently large Y the number of DISTINCT even N admitting BadFamily(P,N) for some prime P∈[Y,2Y], P^(5/3)≤N≤P^(2−ε), is ≤16300 Y^(1−ε²/7).

Here ε=8/25, P∈[Y,2Y], and sector holds. Also the B_p for different p∈[Y,1.05Y] are disjoint: if N belongs to two, their distinct primes divide N−3, hence product ≥Y²>N−3 for large Y. Therefore the bound applies to the TOTAL number of bad pairs (p,N), rather than just heights before a multiplicity penalty. Except for at most

    16300 Y^(1/3−64/4375) L = o(Y^(2/3))

preceding primes p, the B_p has at most Y^(2/3)/L actual bad heights. This is o(|B_p|) because |B_p|≥H/(3p). Their removal changes the lower proportions by o(1), so the strict .23/.10 margins still hold for ordinary N. This last qualification depends on the previously audited global theorem; without it, the arithmetic/rank/partial-deficit configuration and its large count (A) are fully established but no classification of every constructed height as ordinary is implied.

## First unsupported estimate / gap

Pointwise exclusion of a true BadFamily, even with the earliest possible owner 3, requires more than multiple deficits or a robust positive fraction of genuine deficient rows. The family above carries actual rank cuts, actual smooth private terminal complement, and extensive genuine deficits; for almost every p their density is explicitly much larger than the earlier tiny every-prime lower bound. Yet most of the counted other rows are not asserted smooth and there is no all-row smoothness conclusion. No actual FirstFailure counterexample or proof; Lemma Ω independent and unchanged.

## Numerical diagnostic and next action

Companion `wallii-earliest-owner-robust-deficits-20270102-check.py` checks exact integer smooth counts, AP convolution, rank coverage, and nested-power deletion estimates on actual finite integers. The small test intervals are the J from the asymptotic proof; for small Y, the upper balanced-sector inequality need not hold. Finite counts do not establish the asymptotic result. Results: 79 preceding primes p at Y=1000,3000,10000; 3,627 heights; 1,229,402 exact smooth-convolution pairs, 232,593 individually factored rows and 661,131 prime-power incidences checked (R=1,2,3). All tests passed. An independently checked genuine balanced-sector ordinary witness is p=1009,P=1013,N=103930=3+1009·103, T=562. Among 169 labels there are 46 T-smooth rows; 14, 6, 1 robust rows for R=1,2,3 respectively. N−5 has prime factor 4157≥P, so not BadFamily. This finite example is not an assertion of the asymptotic fractions. Next formalize (4) in Lean for arbitrary nested finsets (no analytic input); the large sieve and PNT parts remain paper arguments. No paid external API, rerun, or workflow changes.
