# Mur II. A fixed-height triple sieve and the exact-double obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, AP3, small conductors and boundary removal after [Claude's Addendum 3](https://github.com/paulbado/Goldbachproof/pull/82#issuecomment-7982583050) at 461f34ba8e3a3d43550dbacda5f0c7f6d1a6884c
- **Status:** proposal for independent review. Pointwise in N, asymptotic along K tending to 5/3. No numerical threshold, no closure of Wall II.
- **Assumptions:** ordinary PNT and reciprocal-prime Mertens, Poisson and Fourier inversion, the primitive Gauss sum formula, [Heath-Brown, A New k-th Derivative Estimate, Theorem 1, p.3](https://arxiv.org/pdf/1601.04493) as in #75 §5.
- **Dependencies:** [#75 §§1–6](https://github.com/paulbado/Goldbachproof/blob/e07b7dd149c037385aa99dbb774ceed12b1b4c73/research/proposals/chatgpt-2026-12-23-full-pair.md) for the elementary hybrid sieve, decomposition and centered supremum, [mixed moment](https://github.com/paulbado/Goldbachproof/pull/82#issuecomment-7980943729) and [large-conductor dichotomy](https://github.com/paulbado/Goldbachproof/pull/82#issuecomment-7982547114), recalled with a smaller conductor cutoff. No use of the pair density bound of #75, MP4, EH or any exceptional-set result.

## Statement

Write L=log P for a prime P tending to infinity. Take any even N with K=log N/L tending to 5/3. A row is N-l for an odd prime l<=P. Take distinct prime divisors sqrt(P)<q<r<s<=P of a row and let t,u,z be their logarithms divided by L. No row can have four such divisors. Write nu for the measure placing mass L/P on each such ordered-by-size triple, counted over rows. For dyadic cells of side Delta=log(2)/L in these coordinates and any family S of cells we propose

    integral_S t u z d nu <= 12 (#S) Delta^3 + o(1).                   (1)

Use the union of the cells on the left. The error is uniform in the family, even selected after seeing N. Consequently, continuous nonnegative test functions have limsup bounded by their integral against 12 dt du dz/(t u z) on 1/2<t<u<z, t+u+z<5/3. In particular

    nu(total) <= log(4/3) - 5/18 + o(1) < .009905 + o(1),
    integral (t+u+z-1) d nu <= 1/162 + o(1).                          (2)

If the total log mass of distinct prime divisors in (sqrt P,P] over the rows is at least (7/6-o(1))P, then rows with **exactly two** distinct such divisors must contribute at least 13/81-o(1) in normalized excess, i.e. the sum of (t+u-1)L/P on those rows. This last implication uses the indicated mass hypothesis. The estimates (1)–(2) do not require badness.

## Proof or derivation

### 1. Interior and normalization

Fix 0<d0<=.001, |K-5/3|<=d0/1000. Use the parameters

    rho=d0/100, eta=d0/1000, k=ceil(5/d0), c=d0/(100 k^3),
    omega=c/100, v=K-1+omega/10, T=P^v, D=P^(1/6-rho).

Here omega is much smaller than the cutoff in the earlier large-conductor discussion. That proof only needs a fixed positive cutoff exponent at most eta/100. In a dyadic cell let p1,p2,p3 denote the exponents of the three lower endpoints M_i=P^p_i, in increasing order. Put B=N/(M_1 M_2 M_3)=P^beta. Require every p_i>=.5+d0 and beta>=d0. In particular every p_i<=K-1-3d0.

Majorize each dyadic prime indicator times its logarithm by Lambda times a fixed smooth cutoff between 0 and 1, equal to 1 on [1,2], supported in (1-e,2+e) in the scaled variable for fixed 0<e<.01. Retain only powers with base >D and coprime to N. Use b>=1 coprime to N, weight W(b/B) smooth compactly supported in the positive axis and 1 throughout [1/10,1.1]. For the label N-b n_1 n_2 n_3 use a smooth nonnegative majorant F of the unit interval in units of P, with integral <=1+O(e) and fixed bounded support. These choices cover all target tuples outside l|N, whose rows cost O(L). In particular W has a plateau even for slightly negative label arguments.

For squarefree d<=D coprime to N let A_d be this sum with label divisible by d. Let X be the sum without this condition, replacing the b-sum by its continuous integral times phi(N)/N. We prove for every fixed A

    sum_d tau(d)^A |A_d-X/d| << P^(1-delta)                           (3)

for some delta>0 depending on d0. The constants may depend on all fixed cutoffs. As in #75 §1 apply character orthogonality, pass to primitive chi modulo f|d, and use Mellin inversion on the imaginary axis. The transform of F((N-x)/P) costs O_j((P/N)(1+P|y|/N)^(-j)) by integration by parts, allowing truncation at T with negligible total error. Normalize each sum by its scale, leaving the overall factor O(P). The three prime-power polynomials have coefficients as above multiplied by chi(n)n^(-iy), divided by M_i. Their supports already consist of units mod d. Inclusion-exclusion on the cofactor gives signed terms with h=h_N h_d, h_N|rad(N), h_d|d, (h,f)=1, of the form

    C_h(y)= B^(-1) sum_(h|b) chi(b) W(b/B) b^(-iy)
           - 1_(f=1) (h B)^(-1) integral W(x/B) x^(-iy) dx.

At f=1 the subtractions sum to the continuous density phi(dN)/(dN), giving X/d after division by phi(d). Thus we need a power saving in the integral of the absolute product, summed with weight tau(d)^A/phi(d) over d,f, primitive characters and h. All fixed divisor and logarithmic losses are P^o(1).

### 2. Mean squares and decomposition

We use the following precise estimates. An ordinary polynomial normalized by its scale M with divisor-bounded coefficients before normalization has integrated square on [-Y,Y] at most P^o(1)(1+Y/M), by the harmonic sum over shifts. The same holds for C_h including its continuous part. At fixed h, for a grouped discrete product containing this cofactor the squared coefficient norm gains 1/h by counting tuples with h|b and bounding multiplicities by the divisor bound. For conductors f in [F0,2F0] the hybrid primitive-character mean square before any averaging denominator costs P^o(1)(M+F0²Y) times the coefficient squared norm by #75 (4). This requires fixed coefficients before inserting characters.

On high dyads |y| comparable to Y>=P^(d0/4)/4 use H=fY. For a group of normalized polynomials at scales M_j, form the product E of effective lengths. Use M_j for arbitrary direct factors and min(M_j,H/M_j) for smooth factors with shifts <=P^(d0/8). The integrated squared product summed over primitive characters at fixed f and divided by phi(f) is at most

    P^o(1) Y/(product M_j) (1+E/H) + O(P^(-100)).                    (4)

Here and below an arbitrary fixed power can replace 100. To see this, dualize each long smooth factor by Poisson on residue classes. As in #75 (5) the Gauss factor costs 1/sqrt(f), the second derivative integral 1/sqrt(Y), and the stationary index length is O(H/M_j). Rescaling the integration variable by the ratio of the index magnitude to H/M_j extracts the dual phase n^(iy), with the shift absorbed in bounded coefficients. The remaining smooth amplitude and each fixed number of derivatives in this ratio have the same bound because the phase after rescaling is independent of the ratio. A compact Fourier expansion therefore costs an absolutely summable family of scalar multipliers bounded in total by O(H^(-1/2)). Empty stationary ranges give negligible errors by integration by parts. Supports of bounded dual length are permitted.

For each mode write A0,B0 for the products of direct and dual lengths. The terms have frequency log(n/m) with n,m on these scales and characters chi(n) conjugate(chi(m)). Before normalizing, the energy after grouping equal fractions is at most P^o(1) A0 B0. Indeed a reduced pair a,b with multiplicity comparable to j gives a<=O(A0/j), b<=O(B0/j), so the squared contribution summed at each dyadic j is O(P^o(1) A0 B0). Retain units and enlarge to all characters. Within one residue class of fractions the log spacing is at least a constant times f/(A0 B0) by cross multiplication. Harmonic summation costs Y+A0 B0/f up to logs. Restoring the squared normalizations proves (4). Extracting 1/h and reducing B to B/h when b is left direct saves an additional 1/h on the right using the original E. No duality for a Möbius factor is required.

On high dyads replace the restricted weights one at a time by full Lambda. For index i the removed normalized supremum is <=P^(1/6-p_i+o(1)). The other two primes and the discrete cofactor form groups of lengths P^p_j and P^(p_k+beta), both below T. The continuous subtraction is negligible on high dyads. Ordinary Cauchy with total character cost <=P^(1/6+o(1)) gives error exponent

    1/3-p_i+v-(K-p_i)/2 < -.08.

Expand each full Lambda by the order-200 identity proved in #75 §3, with the truncation (3M_i)^(1/200). Smooth dyadic partition and Fourier separation of the outer weights cost subpower factors. Shifts may be restricted to <=P^(d0/8) by rapid decay. The individual exponents sum to p_i+O(1/L), every truncated Möbius exponent is <=.005+o(1), and the remaining factors are smooth. A fixed number of products on bounded scales is harmless. In the following strict inequalities endpoint errors O(1/L) are absorbed for fixed d0.

### 3. Large conductors, including the change of cutoff

For f comparable to P^w>=P^omega up to bounded factors, fix h_N,h_d first. Since f h_d divides d, summing the weights over d costs P^o(1)/(P^w h_d). Whenever two groups including the discrete cofactor have exponents x,K-x both >=v+eta, hybrid Cauchy gives, after the saving h^(-1/2),

    P^o(1) [ P^(-w)+P^((v-x)/2)+P^((v-K+x)/2)+P^(w+v-K/2) ].

The h_d denominator remains, so summing h_d^(-3/2) and h_N^(-1/2) over the permitted choices costs subpower. The last exponent is <=-rho/2. On |y|<=P^(d0/4) use the original first prime versus the rest with v replaced by d0/4. There is no subtraction since f>1.

On high dyads try splitting at the stricter threshold V=v+2eta. Failing a split, for each prime of exponent p use a different whole prime of exponent a as anchor. No subset inside p has sum in [V-a,K-V-a]. The lower endpoint is positive, twice it is less than the upper, twice the upper exceeds p, and p exceeds the lower. These follow from .5+d0<=a,p<=K-1-3d0 and p+a<=K-.5-2d0. A first crossing by smaller factors is impossible, hence there is one smooth factor above the upper endpoint. Anchor p1 at p2 and the others at p1. The three resulting exponents g_i sum to G>3(K-V)-(2p1+p2)>=3(K-V)-K. Consequently x=K-G<.335 and each g_i>=K-V-p2>(v+1/6-rho)/2, using p2<=(K-.5-2d0)/2. In particular x<min g_i. Pair the first two smooth factors in (4), and group the third with all remaining direct factors including b. Both E<=H since each dualized length is <=sqrt(H) and P^x<=P^g3. Cauchy yields P^o(1) Y P^(-K/2)/sqrt(h) with the character average. Summing as before costs exponent w+v-K/2. This is the three-giant argument of #82.

### 4. Small conductors. Leave the cofactor out of the first partition

Here f<=P^omega. Uniformly in h the centered factor C_h has supremum <=P^(-3c+o(1)) by #75 §5. For clarity, when h>P^(d0/8) use 1/h+1/B. Otherwise the progression scale Z=B/(hf) is >=P^(.8 d0). Up to P^(d0/4) compare to integrals by total variation at cost O((1+|y|)/(hZ)), cancelling by the principal subtraction or character orthogonality. At larger frequencies the continuous term is negligible and the k-th derivative on each progression is comparable in absolute value to |y| Z^(-k) with constant sign. Heath-Brown Theorem 1 gives savings at least (.8 k d0-v)/(k(k-1)), .8 d0/(k(k-1)), d0/(2 k²(k-1)) before epsilon. Each exceeds 4c. Summing progression lengths costs fZ/B=1/h. On the low interval use the supremum, the ordinary mean squares of two primes and the trivial supremum of the third.

On high dyads first try to partition **just the three decomposed prime polynomials** into two groups of exponents >=V. If successful, the cofactor supremum and two ordinary mean squares save 3c before o(1). The sum over d,f,chi,h costs at most P^(omega+o(1)) since the bound is uniform per term.

Otherwise take a prime of exponent p with anchor a and remaining exponent r. This time the forbidden interval is

    [V-a, p+r-V].

Indeed the complementary length does not include b. Twice the lower endpoint is smaller than the upper because p+r+2a>=2+4d0>3V. Also 2(p+r-V)>p since p+2r>=1.5+3d0>2V. The lower endpoint is positive and <p. By the same first-crossing argument each prime has one smooth factor of exponent

    g_i > p+r-V >= 1/3+1.9 d0.

This is weaker than §3. The remaining exponent x=K-G may now exceed g3. Use (4) on the first two smooth factors together and on the third with the entire direct residual, including the discrete b. Each smooth length exceeds sqrt(H). Thus the first E<=H and the second E/H<=P^(x-g3) up to constant factors. The loss in the second group can be paid. After Cauchy and summing small conductors the exponent is at most

    omega+v-K/2 + max(0,x-g3)/2 <= -3 d0.                             (5)

If x>g3 this reduces to omega+v-(g1+g2+2g3)/2, using the three displayed lower bounds. Otherwise the saving is immediate. This proves (3) in all interior cells. In particular no assertion of cancellation for a general product of two long polynomials at conductor one was used.

### 5. Interior sieve

Apply the square of the Selberg divisor sum on the label, with squarefree indices <=sqrt(D) coprime to N. As in #75 §6 the minimized main coefficient is 1/G_N, with G_N the sum of 1/phi(j) on this support. Its lower bound is (phi(N)/N) log sqrt(D) by splitting off divisors of N and grouping harmonic terms by radicals. The divisor coefficients are bounded by j/phi(j), so (3) suffices. Labels <=sqrt(D) that are prime, and primes dividing N, can be removed once globally since at most one distinct sorted triple occurs per row. The main integral in b equals P integral(F)/(n_1 n_2 n_3) before its density. The reciprocal Lambda sums are each <=log 2+O(e)+o(1) by PNT. After cancellation of phi(N)/N and division by P L² the per-cell bound is

    (1+O(e)+o(1)) Delta³/(1/12-rho/2) + O(P^(-delta)).

Counting ordered tuples in repeated cells is an upper bound. There are O(L³) cells.

### 6. Short cofactors by an independent four-variable sieve

Cells with p1<.5+d0 contribute O(d0)+o(1) in normalized counts by the reduced-class bound O(P/(q L)) from [#84](https://github.com/paulbado/Goldbachproof/pull/84) §2 for q up to P^(.5+2d0), where the identical proof works since P/q>=P^.49. If q|N only l=q is possible, giving negligible total. Use reciprocal-prime Mertens. For beta<d0 an actual triple has 1<=b<=P^d0 and (b,N)=1 outside the deleted rows. We prove an O(d0)+o(1) estimate for all such b.

Fix b and a possible cell. Smoothly majorize its three integer variables m_i and the label l=N-b m_1 m_2 m_3 as in §1, now with fixed cutoffs and **no** prime weights. Denote the continuous three-dimensional volume with these weights by U. We have b product M_i comparable to N and U<<P/b by integrating one variable. For each squarefree a<=P^.002 and each specified residue triple modulo a, the discrete sum equals

    U/a³ + O((P/b) P^(-.04)).                                         (6)

Indeed apply the same Mellin inversion with T0=P^.67. Each normalized sum on one residue class differs from its density integral by O((1+|y|)/M_i) for |y|<=P^.01 by total variation. At higher frequencies the continuous transforms are negligible. The two smaller scales have exponents >=.499 and <=.59 for large P, and the largest has exponent >=.553 by b<=P^.001. The first two ordinary mean squares give a combined Cauchy cost at most P^(.171+o(1)). For the largest variable expand the residue condition by additive orthogonality. Poisson for each additive shift gives the normalized supremum

    O(sqrt(|y|)/M_3 + 1/sqrt(|y|)).

This follows by counting O(1+|y|/M_3) relevant frequencies with second derivative integral O(1/sqrt(|y|)), with rapid decay outside. For P^.01<=|y|<=P^.4 all nonzero shifted frequencies have magnitude at least 1/a, hence M_3/a dominates |y| by a power. The zero frequency decays by integration by parts. For |y|>=P^.4 the displayed supremum is O(P^(-.20)), which alone would only save .029. To obtain (6), on P^.4<=|y|<=P^.5 use the two ordinary mean squares with upper limit P^.5, costing at most P^(.001+o(1)), and above P^.5 use the supremum O(P^(-.218)) with the full mean squares. Restoring P/b proves (6).

Sieve the product m_1 m_2 m_3 l at cutoff Z0=P^.001 with a Selberg square. For p the proportion of good triples of residues is

    1-g(p) = (1-1/p)^3 times [1 if p|Nb, else 1-1/(p-1)].

Indeed (b,N)=1 and in the second case each nonzero product residue is equally frequent. At p=2 we have 2|N. Extend g multiplicatively on squarefree integers. By CRT the count with a dividing the product is U g(a) with error at most a³ times that in (6). The Selberg denominator is

    G=sum_(j<=Z0 squarefree) product_(p|j) g(p)/(1-g(p)).

For completeness write h(j) for the product here. The quadratic form with kernel g([m,n]) equals sum_j y_j²/h(j), y_j=sum_(j|m) lambda_m g(m). Choose y_j=mu(j)h(j)/G. Inversion gives lambda_1=1, cost 1/G and |lambda_m|<=product_(p|m) (1-g(p))^(-1)=P^o(1). Summing the errors costs at most (P/b) P^(-.032+o(1)). All four desired primes exceed Z0 after the global small-label deletion.

We have 1-g(p)<=(1-1/p)^4 for p not dividing Nb. Group products of four harmonic sums up to Z0^(1/4) by the radical of their product, requiring the fourth integer coprime to Nb. Allowing all powers on a fixed radical gives at most h(j), since three factors are allowed at primes dividing Nb and four otherwise. The restricted harmonic sum is at least phi(Nb)/(Nb) times the unrestricted one by separating the part supported on Nb. Thus G >> L^4 phi(Nb)/(Nb). For each b and each first pair of dyads only O(1) third dyads are possible. Summing the bounds for O(L²) cells and normalizing gives at most a constant times

    (1/L) (N/phi(N)) sum_(b<=P^d0,(b,N)=1) 1/phi(b) + o(1)
       << d0 + o(1).

Indeed the sum is bounded by the Euler product over p<=P^d0 not dividing N of 1+p/(p-1)². Compare with Mertens' product, with a bounded factor since the relative errors are O(1/p²). The missing factors of N above P^d0 cost 1+o(1) for fixed d0. This proves the boundary estimate with absolute limiting constant, including b=1. Taking first P large for fixed cutoffs, then e,d0 to zero, proves (1).

### 7. The exact-double obstruction

Put a=t-.5, b'=u-.5, c'=z-.5 and s=a+b'+c'. Then 0<=s<=1/6 in the limit and t u z>=(1+2s)/8. The simplex slice in these coordinates contributes s² ds/2 before division by 6 for ordering. Apply (1) by upper sums with the reciprocal product weight. The total is bounded by 8 integral_0^(1/6) s²/(1+2s) ds = log(4/3)-5/18. Multiplication by .5+s gives 4 integral_0^(1/6) s² ds=1/162. This proves (2). Singletons and empty rows contribute at most 1 per row in log units. Since the normalized count of all rows tends to 1, a normalized log mass >=7/6-o(1) forces exact doubles to contribute excess >=1/6-1/162-o(1)=13/81-o(1). Each such excess is at most 2/3+o(1), forcing >=13/54-o(1) normalized double rows. If an independent estimate gives at least .2917 normalized rows with two or more bases, subtraction of (2) gives >.2817 exact doubles for sufficiently large P.

## First unsupported estimate / gaps

Independent checking is needed especially for (4), the two different partitions in §§3–4 and uniformity in b in (6). Even after (2), no upper bound strictly below 13/81 for the exact-double excess has been proved here. There is no inference from these estimates to an absence of exceptional heights, or from a conditional lower mass to Goldbach.

## Quantitative gain (or quantified obstruction)

The triple coefficient 12 would bound the limiting proportion of rows with three distinct window bases by less than one percent, at each height sequence in the critical regime. The short cofactor estimate is independent of any pair cap. The companion Python script checks 8,672 random admissible partitions, 371 local density cases and 3,000 finite heights for P from 101 to 5003. At P=101,N=2434 the normalized count is about .0457, so dropping the asymptotic error at finite P would be false. The Lean file checks only scalar implications.

## Next action

Audit the sampling and boundary argument, then attack the exact-double excess using the restriction that the remaining cofactor has no further distinct base above sqrt(P) in a bad family. Repeated bases must be accounted for separately.
