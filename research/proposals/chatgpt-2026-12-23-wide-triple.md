# Mur II. A triple sieve on the full band from 5/3 to 7/4

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, AP3, low total prime exponent, large conductors and short cofactors
- **Status:** proposed analytic proof for independent audit. Pointwise in N, asymptotic in P. No effective threshold or conclusion for Goldbach.
- **Assumptions:** ordinary PNT and Mertens, Poisson and Fourier inversion, the primitive Gauss sum formula, [Heath-Brown, A New k-th Derivative Estimate, Theorem 1, p.3](https://arxiv.org/pdf/1601.04493).
- **Dependencies:** [#87](https://github.com/paulbado/Goldbachproof/blob/954a0567bbbff48240d7add18974d7a9acacfc64/research/proposals/chatgpt-2026-12-23-triple-sieve.md) §§1–6 for the normalization, sieve and mixed mean square (4), [#75](https://github.com/paulbado/Goldbachproof/blob/e07b7dd149c037385aa99dbb774ceed12b1b4c73/research/proposals/chatgpt-2026-12-23-full-pair.md) §§2–5 for the hybrid bound, decomposition and restricted estimate (7). Continues [the wider-band calculation](https://github.com/paulbado/Goldbachproof/pull/82#issuecomment-7984176182) and [Claude's Addendum 4](https://github.com/paulbado/Goldbachproof/blob/e5f48390dea39f70c48a148094db184fd37b033a/research/audits/claude-2026-12-23-audit-72-79.md). No assumption of the small-conductor S restriction in that calculation.

## Statement

For any prime P tending to infinity and even N with 5/3<=K=log N/log P<=7/4, set L=log P. For odd primes l<=P count triples of distinct primes sqrt(P)<q<r<s<=P dividing N-l. Let nu put mass L/P on their ordered exponent triples (t,u,z)=(log q, log r, log s)/L. In any set A of dyadic cells of side Delta=log(2)/L we propose

    integral_A t u z d nu <= [4/(2-K)] (#A) Delta^3 + o(1).               (1)

The error is uniform in the set and height. Equivalently for continuous nonnegative tests as an upper bound, use density 4/((2-K)t u z) on 1/2<t<u<z, t+u+z<K, with additive o(1). There is no extra lower bound on t+u+z. The limiting sieve level is 1-K/2 even when K>12/7.

Put h=K-3/2 and C=4/(2-K). Then

    nu(total) <= (C/12)(log(1+2h)-2h+2h²) + o(1),
    integral (t+u+z-1) d nu <= C h³/9 + o(1).                           (2)

At K tending to 7/4 these bounds are <.040621+o(1) and <=1/36+o(1). If the sum over rows of the logs of the distinct bases in (sqrt(P),P] is >=(K-1/2-o(1))P, rows with exactly two such bases must contribute at least h-C h³/9-o(1) to the normalized sum of t+u-1. At the upper endpoint this is 2/9-o(1).

## Proof or derivation

### 1. Setup and inputs

Use d in (0,.001] fixed. Work on dyadic prime cells with lower exponents t<=u<=z all >=.5+d, S=t+u+z and beta=K-S>=d. Set

    rho=d/100, eta=d/1000, k=ceil(5/d), c=d/(100 k³), omega=c/100,
    v=K-1, v'=v+omega/10, T=P^v', V=v+3eta, lambda=1-K/2-rho.

Here v excludes the Mellin slack. Use #87 §1 with the same nonnegative smooth majorants of the three Lambda weights, retaining only prime powers with base >D=P^lambda coprime to N. Denote the squarefree sieve modulus by j<=D, (j,N)=1. Let A_j count the weighted tuples with j dividing the label N-b n_1 n_2 n_3 and let X0 be the continuous cofactor sum times phi(N)/N, as there. We claim for any fixed A0

    sum_j tau(j)^A0 |A_j-X0/j| << P^(1-delta)                            (3)

with delta>0 depending on d. The plateau [1/10,1.1] covers the full support in the continuous integral, including negative labels. With primitive conductor f|j use inclusion-exclusion on b for multiples of m=m_N m_j as in #87, so m_N|rad(N), m_j|j and (m,f)=1. In particular f m_j|j. At f=1 subtract the continuous cofactor integral times 1/m before estimating the normalized product. Its signed sum has density phi(jN)/(jN) and division by phi(j) gives exactly phi(N)/(Nj). The log Fourier transform of the label cutoff is bounded by O_B((P/N)(1+P|y|/N)^(-B)) for every B, giving truncation at T with power-small error and a prefactor O(P) after normalization. Thus the normalized product integral in #87 §1 must save a power after the indicated character and modulus sums.

On |y|<=P^(d/4), group one prime against the rest for f>=P^omega using the hybrid bound of #75 (4) with frequency exponent d/4. For smaller conductors use the centered cofactor supremum with ordinary mean squares on two primes and the trivial third supremum. On the higher dyads replace each restricted prime-power polynomial by the full Lambda polynomial in turn. For the variable of exponent p the discrepancy has supremum P^(lambda-p+o(1)). The other prime and the group of remaining prime times cofactor both have exponents below v since the other two primes each exceed .5+d and beta>=d. The normalized replacement cost by ordinary Cauchy including the modulus sum has exponent

    2 lambda + v' - K/2 - p/2 <= -1/12 + omega/10 - 2rho.

The continuous principal term on high dyads is rapidly decreasing. Decompose the three full polynomials into factors by the order-200 identity in #75 §3. Call a single factor an atom. Truncated Möbius atoms have exponents <=.005+o(1), and all others are smooth. The shifts from log Fourier separation of the outer cutoff are at most P^(d/8) up to a negligible tail. We can make the atom exponents sum to their parent exponent exactly by rescaling the exponents in each decomposition by 1+O(1/L), since there are boundedly many atoms and the original sum is within O(1/L). This changes corresponding length bounds by bounded factors. All groupings below concern these real exponents.

We use three estimates. Products before normalization have divisor-bounded coefficients, with fixed character phases absorbed when working at a single character.

* The high-frequency centered cofactor and any individual smooth atom of exponent >=.05 have supremum <=P^(-3c+o(1)). For the cofactor use the progression length Z=P^beta/(mf) for m<=P^(d/8) and the trivial bound for larger m. The length is >=P^(.8d) in the former range. The k-th derivative estimate in #87 §4 has the three savings (.8kd-v')/(k(k-1)), .8d/(k(k-1)), d/(2k²(k-1)), each >4c. The same proof applies with m=1 on smooth atoms, since the shifted frequency remains comparable. On the low range the centered cofactor bound follows from integral comparison and principal subtraction or character orthogonality.
* For a normalized direct polynomial of length P^x the integrated square is at most P^((v'-x)_++o(1)), where r_+=max(0,r). On a measurable E inside the frequency interval the bound is also P^o(1)(1+|E| P^(v'/2-x)) by #75 (7). The latter follows by Schur's test from the normalized smooth kernel at difference l bounded by a constant times (1+|l|)^(-2)+sqrt(T)/P^x.
* For a group of total length exponent b0 on |y| comparable to Y>=P^(d/4)/4, the integrated square summed over primitive characters at fixed f and divided by phi(f) is at most

      P^o(1) Y P^(-b0) (1+E0/(fY)) + O(P^(-100)),

  by #87 (4). E0 is the product of the direct lengths, replacing any chosen smooth length M by min(M,fY/M). This is the mixed estimate using spacing of reduced fractions on character residue classes. In the group containing the discrete cofactor, leaving that factor direct gives a further 1/m by extracting m and shortening its length. No Möbius factor is dualized.

### 2. Large conductors. Test the pairs of long factors again

A full split partitions the atoms **and the cofactor** into two groups each of exponent >=V. If such a split exists use #75 (6) with v' in place of its frequency exponent. For conductors comparable to P^w, omega<=w<=lambda, the terms have exponents

    -w, (v'-x)/2, (v'-K+x)/2, w+v'-K/2,

where x is one group's exponent. The last is <=-rho+omega/10. As in #87 §3 fix m_N,m_j before hybrid summation. The j weight costs P^o(1)/(P^w m_j) because f m_j|j. A factor m^(-1/2) is obtained by counting tuples with the cofactor divisible by m in the coefficient squared norm before Cauchy. Thus the remaining m sums cost subpower.

Suppose there is no full split. For the first prime use the second as anchor, and for the other two use the first as anchor. For prime p with anchor a no subset of its atoms has exponent in [V-a,K-V-a]. Here V>a, 2(V-a)<K-V-a since K+a-3V>=3.5-2K+d-9eta>0, and 2(K-V-a)>p since p+2a<=S and K<2-6eta. Also p>V-a. Taking the first crossing of the lower endpoint shows there must be exactly one smooth atom above the upper endpoint. Write the three resulting exponents as

    g1>K-V-u,   g2,g3>K-V-t.

The new step is to apply the same no-split assumption to **each pair of these atoms**. Each pair sums to more than V, since t+u<=2S/3, 2t<=t+u and 2(K-V)-2K/3>V on the full band. It therefore exceeds K-V. Adding the three inequalities gives G=g1+g2+g3>3(K-V)/2, hence

    x=K-G<.26,      g3>.40.

In the mixed bound group 1 and 2 together, and group 3 with the residual of exponent x including the cofactor. With H=fY the effective lengths satisfy E0<=H for the first group and E0<=H P^(x-g3) for the second. The loss allowed in Addendum 4 is unnecessary. Cauchy and summing as before cost exponent w+v'-K/2 at most. This argument works also for small conductors on the high dyads. It proves the large-conductor part at the restored level.

### 3. Small conductors. A partition of the prime factors with one weight

For f<=P^omega we may now assume a full split exists. If any prime atom has exponent >=v/2+eta it is smooth. Use that split and dualize this atom if beneficial. In its group of exponent b0>=V the effective-length ratio E0/(fY) is at most P^(b0-2g) for that atom of exponent g. Thus the mean square saves at least min(b0-v',2g-v')>=eta, while the other group's ordinary square costs subpower. Cauchy and summing small conductors cost <=P^(-eta/2+omega+o(1)). We can henceforth assume all prime atoms are shorter.

Write

    U=1-v/4-10eta,     W=K-U=5v/4+10eta.

We exhibit two direct groups of exponents x,y<=U and a weight of exponent a with x+y+a=K. The weight will be the cofactor or a product of smooth atoms each of exponent >=.05. It will satisfy either

    (i)  a<=v/2+eta,  or
    (ii) a<=7/16-d/2 and min(x,y)>=9/16+d/3.

Choose the closest partition of the **prime atoms alone**, with sums X>=Y, X+Y=S, minimizing X-Y. No subset sum lies strictly between Y and X. If Y>=V the ordinary mean squares against the cofactor supremum finish the proof. If Y<V and X<=U use the cofactor as weight, satisfying (i) since beta<=K-1.5-3d.

Otherwise X>U, Y<V. Each atom on the X side has size >=X-Y>U-V>.05 by minimality, and is smooth. Let M be the largest.

* If X>=W use M as weight with x=X-M<=Y and y=K-X<=U.
* If X<W and Y+M>=W use M with x=Y, y=K-Y-M<=U.

These give (i). In the remaining case Y+M<W, take any whole prime of exponent p other than the parent of M. Then p+M is a prime-atom subset sum. It is <X because p<=S-1-2d and M<W-Y with W<1. Hence p+M<=Y. We obtain

    M<=Y-.5-d,       Y>=(X+.5+d)/2>.65.

Accumulate X atoms up to the first crossing of W-Y, possible since S>W. Use their product as the weight. Its exponent a satisfies

    W-Y<=a<W-Y+M<=W-.5-d<=7/16-d/2.

Use x=Y and y=K-Y-a<=U. Since Y<V, we have y>1-3eta-a>=9/16+d/3. This is (ii). The product need not have a smooth coefficient sequence. Only one atom supplies the supremum and the ordinary square of the product polynomial supplies the fourth moment.

### 4. The cost of a weight longer than the square-root scale

Let Z be the normalized weight polynomial at high frequencies. For the centered cofactor one can discard the continuous term here. We have

    sup |Z| <= P^(-3c+o(1)),    integral |Z|^4 <= P^(R+o(1)),
    R=(v'-2a)_+.

The second estimate is the direct ordinary mean square on Z² with divisor-bounded coefficients. It is important not to use a single smooth factor's dual fourth moment for a product.

Set b0=(v'-x)_+ + (v'-y)_+. Where |Z|<=P^(-b0/2-c) ordinary Cauchy suffices. On a dyadic level |Z| comparable to P^(-s) we have 3c-o(1)<=s<=b0/2+c+o(1) and measure <=P^(R+4s+o(1)). Apply Cauchy to the two direct groups on this same set. For groups with exponent >=v' use the ordinary bound, and for the others use the restricted bound in §1. Twice the exponent for the integral, apart from o(1), is bounded by

    -2s + sum_(j in {x,y} with j<v') (R+4s+v'/2-j)_+ .                 (4)

The sum is over the two positions with multiplicity. For the empty active set this saves 6c. For any nonempty choice of active terms the affine expression increases with s, so substitute s=b0/2+c. Retaining -2s here is essential.

In (i) use R<=v'-2a+3eta. If only x is short the active exponent before the 4c slack is b0+R+v'/2-x <= 5v'/2-2(K-y)+3eta, negative by at least 15eta since y<=U. The same applies on exchanging positions. With both groups short, b0=2v'-K+a. One active term costs at most 9v'/2-2K+3eta since x,y>=K-a-v'. Two active terms cost at most 9v'-4K+6eta. Both are negative with fixed slack throughout the band.

In (ii) only a>v/2+eta remains, hence R=0. With just one short group x, the active cost before the 4c slack is 3v'/2-2x<=-d/2. With both short, one active term costs at most

    b0+v'/2-x <= 5v'/2-K+a-x <= -d/2,

and two cost 3b0+v'-x-y=7v'-4K+4a<=-d. The extra 8c for two terms is harmless. The integral saves at least c up to subpower losses. The small conductor and divisor sums cost at most P^(omega+o(1)) by uniformity per character and m. This completes (3).

### 5. Interior and boundary

The Selberg square of #87 §5 gives 2/lambda as limiting upper coefficient for fixed d after the smooth majorants shrink. It uses the cofactor density phi(N)/N just once. Cells meeting the lower prime strip cost O(d)+o(1) exactly as in #87 since each row has at most three distinct bases above sqrt(P).

For beta<d we supply a uniform update to #87 (6). Fix b<=P^d coprime to N after deleting labels dividing N. For an occupied cell write t<=u<=z as before, so J=t+u+z>=K-.002 and t>=.499 for large P. Prescribe residues of three smooth integer variables modulo a squarefree modulus l0<=P^.002. The weighted count equals the continuous volume divided by l0³, with error

    O((P/b) P^(-.03)).                                                 (5)

Indeed use Mellin truncation at P^(v+.001). Below P^.01 the three normalized sums are approximated by their residue density integrals with individual errors O((1+|y|)P^(-.499)) by total variation. From P^.01 to P^.4 all nonzero shifted frequencies are nonstationary by the scale bound P^(.499-.002) and Poisson, and the zero integral has rapid decay. For |y| comparable to P^w above P^.4 the largest scale contributes at most a constant times

    P^(w/2-z)+P^(-w/2)

by additive orthogonality, Poisson and the second derivative test as in #87. The remaining factors cost exponent ((w-t)_+ + (w-u)_+)/2 by ordinary Cauchy. For the second term the resulting exponent is at most max(-w/2,w/2-.499). For the first term the cost increases with w. We have u< v+.001 since u<=(K-.499)/2+o(1). At the upper endpoint the exponent is therefore at most

    1.5(v+.001)-J/2-z/2 <= 1.5(v+.001)-2(K-.002)/3 < -.037.

This proves (5) with slack. It uses the actual sum J of the exponents instead of charging both smaller factors at .499.

For clarity, sieve the product of the three variables and the label with a Selberg square at P^.001. Its local surviving proportion at p is (1-1/p)^3 times 1 if p|Nb and 1-1/(p-1) otherwise. Summing (5) over at most l0³ residue triples per modulus and over l0<=P^.002 with divisor-bounded coefficients still saves a power. As in #87 §6 the denominator is at least a constant times L^4 phi(Nb)/(Nb), by grouping the radicals of four harmonic sums with the last restricted to integers coprime to Nb. Remove small prime labels once globally. There are O(L²) cells per b with volume O(P/b) each. The normalized cost is at most a constant times

    N/(L phi(N)) sum_(b<=P^d,(b,N)=1) 1/phi(b) + o(1) << d+o(1)

by Mertens, for every fixed d with absolute limiting constant. Let d decrease after taking the limsup. This proves (1) uniformly, since only O(L³) occupied cells need be counted.

For (2), at a given sum of offsets s=t+u+z-1.5 the ordered simplex volume element is s² ds/12, and t u z>=(1+2s)/8. Integration from 0 to h gives both formulas. Removing the normalized baseline of at most 1 per row and the triple excess gives the claimed exact-double requirement.

## First unsupported estimate / gaps

Check the repeated full-split test, the closest partition, and the active terms in (4) independently. The first missing closing bound on this route is a uniform upper estimate strictly below h-C h³/9 for excess on rows with exactly two window bases, assuming the stated total mass. No such estimate or effective starting height is established.

## Quantitative gain (or quantified obstruction)

At K=12/7 and 7/4 the coefficients are 14 and 16 on the full domain. Addendum 4 allowed limiting large-conductor coefficient 24 at 7/4 and left the low-S small-conductor case open. This improves the proposed level there from 1/12 to 1/8. The Python companion tests 32,244 decompositions including 244 designed to require a product weight, and scans 3,000 finite heights near the upper edge. At P=101, N=2434 the normalized count .04569 exceeds the limiting .040621 bound if one drops the asymptotic error. No finite cutoff follows. Lean only checks selected scalar inequalities.

## Next action

Test the exact-double constraint at the upper edge, with the marginal profile charged jointly across singletons and double rows. A bound averaged over N would not suffice.
