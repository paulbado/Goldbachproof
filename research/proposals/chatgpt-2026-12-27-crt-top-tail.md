# Mur II supplement: a pointwise upper on the crowded CRT top strip by three-form switching

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-27 (UTC)
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / C11 / upper CRT correlation / large-module endpoint
- **Status:** proved on paper with finite local-root/difference checks; uniform asymptotic upper on a top strip only. No numerical closing bound for the remaining core and no effective P0 claimed.
- **Assumptions:** PNT and the classical Brun–Titchmarsh prime-count upper bound in reduced residue classes. The elementary three-form Selberg upper square and all singular-factor averages are derived below. AP2/AP3 and H++/F are NOT needed for this upper; they are needed only to compare against the conditional lower in the companion all-arm note.
- **Dependencies:** [#134, exact weighted three-label CRT statistic](https://github.com/paulbado/Goldbachproof/pull/134); [#135](https://github.com/paulbado/Goldbachproof/pull/135), companion weighted-all-arms note, lower .410 under F/AP2/AP3; [#131](https://github.com/paulbado/Goldbachproof/pull/131), two-form square diagonalization for comparison. The earlier crowded-fibre height-average results are not used. Here the height is fixed throughout.

## Statement

Let P grow through primes, m=pi(P)-1, L=log P, and N even with 5/3<=K=log N/L<=12/7. Use I, n_q, and R_all from #134. For a real h<=1, define R_top(h) as the contribution to R_all of pairs sqrt(P)<q<r<=P with max(q,r)>P^h.

For every fixed eta in (0,1/3), uniformly over even N in the band and all real h with K-1+eta<=h<=1, for all sufficiently large P depending on eta:

    (1/m²) sum_(P^h<q<=P, q prime) q n_q(n_q-1)
        << eta^(-3) [1-h+1/L],                                (A)

    R_top(h) << eta^(-4) [1-h+1/L].                             (B)

The implicit constants are absolute, the threshold for P may depend on eta. These are pointwise in N, even in witness-rich families. In particular for every fixed h in [.9,1], both bounds are O(1-h+1/L) with absolute constants. No exceptional set of heights, EH or independence hypothesis is used.

Consequently, under the F/AP2/AP3 lower-score inputs in #135, given any epsilon>0 there exists a FIXED h<1, h>=.9, for which the contribution to R_D of pairs with BOTH high prime factors <=P^h is >=.410-epsilon-o(1), uniformly over the restricted-support heights. The remaining upper problem can be localized strictly below the endpoint 1. This does not give a useful numerical h without tracking the large sieve constants below.

We use the full crowding term n_q(n_q-1), not just n_q. A bound o(m) on the count of labels in a fixed-ratio top strip would not in itself imply (B), because the correlation contains the reciprocal-scale fibre weights.

## Proof or derivation

### 1. Switch two labels sharing one prime to a triple of linear prime forms

Consider a clipped dyad Q<q<=2Q within the top strip; use full dyads of the form (P/2^(j+1),P/2^j], enlarging the last clipped dyad. Then Q>=P^h/2 and Q<=P. Put B=N/Q and H=P Q/N=P/B. Uniformly B>=P^(2/3), H>=P^eta/2.

Two distinct odd labels i,i' with q|N-i and q|N-i' are uniquely written, in one of the two orientations,

    i=N-bq,    i'=N-(b+2k)q,

where b is positive odd, 1<=k<=P/(2Q), and b lies between (N-P)/(2Q) and N/Q. Thus b is comparable to B, both b and b'=b+2k are O(B), and for each fixed b,k the possible q lie in an interval of length <=P/b<=3H eventually. There are O(B) possible b and O(P/Q) possible k. We can discard parity of b in an upper bound.

Take z=floor(P^(eta/10)). Remove either label <=z and either label dividing N. These comprise at most z+O(L) possible prime labels. Each such label has at most O(1) prime divisors q>=P^h in N-i (since N<=P^(12/7) and q>P^(2/3)), or in the enlarged dyad, still with the same bounded multiplicity. For each q there are O(P/Q) potential partner labels by spacing. Their total pair count is O((z+L)P/Q), whose normalized q-weighted contribution on the dyad is o_eta(1/L). After removal, both b and b' are coprime to N (a prime dividing N and b would divide the corresponding prime label). Each of

    q, N-bq, N-b'q

is a prime >z. This is an actual three-form sieve at a fixed N; there is no averaging over N.

### 2. Upper square and singular-factor comparison

Use the primes p>=5 in a squarefree Selberg upper square with indices d<=z (ignore 2 and 3 to simplify the uniform local root bound). For each such p, let rho(p) be the number of roots of q(N-bq)(N-b'q) modulo p. Because gcd(bb',N)=1, the forms are not identically zero, and 1<=rho<=3. If p|N there is precisely one root, zero. Otherwise rho=3 except possibly when p divides bb'(b-b'). Indeed the two nonzero roots for invertible b,b' are distinct exactly when b is not congruent to b' modulo p.

For squarefree d on this support put f(d)=prod rho(p)/p, g(d)=prod rho(p)/(p-rho(p)), and G(z)=sum_{d<=z} g(d). Divisibility on the q interval of length Y<=3H has count Y f(d)+O(rho(d)). The standard diagonalization, included for clarity, is

    sum_(d,e) lambda_d lambda_e f([d,e])
       = sum_j (sum_(j|d) lambda_d f(d))²/g(j),      lambda_1=1.

This follows by expanding 1/f(gcd(d,e))=sum_(j|gcd(d,e))1/g(j). With y_j=sum_(j|d) lambda_d f(d), Mobius inversion gives sum_j mu(j)y_j=lambda_1. The minimizing choice y_j=mu(j)g(j)/G gives main term Y/G. Its inverse coefficients obey |lambda_d|<=g(d)/f(d)<=3^omega(d): inverting multiples, the residual sum on j/d with j<=z is at most G, and (1-rho(p)/p)^(-1)<=5/2 for p>=5. The nonnegative square majorizes the sifted primes. The total rounding error is <=O((sum_{d<=z}9^omega(d))²)=O(z²(1+L)^16), using 9^omega(d)<=tau_9(d) and the elementary harmonic divisor sum. This is uniform in b,k,N.

For the reference dimension-three profile rho_*=3 at all primes p>=5, set G_*(z)=sum_{d<=z, squarefree, (d,6)=1} prod 3/(p-3). We have G_*(z)>>log³ z. In detail, it dominates sum 3^omega(d)/d on the same squarefree support. That sum is asymptotic to c0 (log z)^3 where

    c0=(1/6)(1-1/2)^3(1-1/3)^3
                    prod_(p>=5 prime)(1+3/p)(1-1/p)^3 >0.

To verify, convolve tau_3 with the coefficients of (1-2^-s)^3(1-3^-s)^3 prod_(p>=5)(1+3p^-s)(1-p^-s)^3; they are absolutely summable at s=1 because the prime linear terms cancel. The elementary sum tau_3(n)/n~(log z)^3/6 follows by applying the harmonic sum twice more (or partial summation). Dominated convergence after normalization establishes the constant. The positivity follows from absolute convergence of the logarithm of the Euler product.

Put Delta_p=3/(p-3)-rho(p)/(p-rho(p))>=0. By expanding each reference coefficient using g(p)+Delta_p and summing two squarefree disjoint supports, then dropping the size bound on the Delta support,

    G_*(z) <= G(z) prod_(p bad, p>=5)(1+Delta_p).               (1)

Here bad means rho differs from 3, and only p<=z matter; adding others with the indicated upper penalties is harmless. When p|N, rho=1 and Delta_p=2p/[(p-3)(p-1)]. In particular

    (1+Delta_p)(1-1/p)^2
       =1+1/p²+4/[p(p-3)] <=1+11/p².

At any other bad p, Delta_p<=7/p (worst case rho=1, p=5). Put

    A_N^* = prod_(p|N,p>=5)(1-1/p)^(-2),
    S(v) = prod_(p|v,p>=5)(1+7/p),   v positive.

From (1) and the convergent product prod_(p>=5)(1+11/p²) we obtain

    # admissible q for fixed b,k
     << H A_N^* S(b) S(b') S(k)/(log z)^3 + z²(1+L)^16.         (2)

It is important to retain rho=1 at p|N in this comparison. Removing those primes entirely from the sieve would lose a dimension-three singular factor, one power too many to cancel in §3.

### 3. Cancel the large singular factor uniformly over the dual cofactors

For fixed k define

    A_N(k) = prod_(p|N,p>=5)(1-nu_p/p),
    nu_p=1 if p|k, and 2 otherwise.

This is the exact CRT density of b satisfying (bb',N_{>=5})=1, with b'=b+2k and N_{>=5} the product of the distinct prime divisors >=5 of N. We show uniformly over every k in the allowed range,

    sum_(b in the allowed interval, (bb',N)=1) S(b) S(b')
          << B A_N(k).                                       (3)

Expand the nonnegative weights into squarefree divisors d|b,e|b', with coefficients 7^omega(d)/d and 7^omega(e)/e. We may restrict to (de,N_{>=5})=1 since otherwise the summand is absent. For each compatible pair of divisibilities on b, there is one progression modulo [d,e]; incompatible pairs contribute zero. In this progression the remaining avoidance condition at p|N, p>=5 excludes nu_p residues. By inclusion-exclusion and CRT the count on the interval of length O(B) is

    <= O(B/[d,e]) A_N(k) + O(3^omega(N)).

Indeed ∏(1+nu_p)<=3^omega(N) bounds all residue-rounding errors, without any requirement that rad(N) or [d,e] be small. The main coefficient sum converges:

    sum_(d,e squarefree, primes>=5) 7^(omega(d)+omega(e))/(d e [d,e])
        = prod_(p>=5) (1+14/p²+49/p³) < infinity.

For the error use d,e=O(B) (since b,b'=O(B)); the two sums of 7^omega(d)/d are O((1+log B)^7) by comparison with tau_7. The total error is P^o(1) uniformly since N is polynomial in P. Here elementary omega(N)=O(log N/loglog N) follows from the product of the first omega(N) distinct positive primes being >=omega(N)!. Moreover A_N(k)>=3^(-omega(N))=P^(-o(1)), and B>=P^(2/3). Thus the aggregate error is o(B A_N(k)), proving (3). We did not generalize a q-average to pointwise b residues; the expansion counts actual dual cofactor classes.

The product of (3)'s CRT density and the singular factor in (2) obeys

    A_N^* A_N(k) <= prod_(p|N,p|k,p>=5)(1-1/p)^(-1).

For p not dividing k the ratio (1-2/p)/(1-1/p)^2 is <=1; for p dividing k exactly the indicated factor remains. Finally

    S(k) A_N^* A_N(k) <= prod_(p|k,p>=5)(1+10/p).

The local inequality (1+7/p)(1-1/p)^(-1)<=1+10/p holds at p>=5. Expand the last product over squarefree divisors and sum over k<=Y to get <=Y prod_(p>=5)(1+10/p²). This proves a uniform bound O(P/Q) for the k average. In particular the singular-factor loss from N in (2) costs NO log log N, even if N is divisible by many small primes and even in the final cells with a bounded number of possible k.

### 4. Complete the fixed-height dyadic estimate and transfer to the actual score

Summing (2) with (3) over the dual parameters shows that the number of ordered label pairs sharing q on the dyad, i.e. sum_{Q<q<=2Q} n_q(n_q-1), is

    << [H B (P/Q)]/(log z)^3
       + (B P/Q) z²(1+L)^16 + (z+L) P/Q
     = O_eta(P²/(Q L³)) + the displayed errors.

The O_eta constant in the main term is O(eta^(-3)) since log z>=eta L/20 for sufficiently large P and all other implicit constants above are absolute. After multiplication by 2Q/m² (use m~P/L), the errors are respectively

    O(z²(1+L)^18/H) = o_eta(1/L),
    O((z+L)(1+L)^2/P) = o_eta(1/L),

since H>=P^eta/2. This yields the dyadic normalized upper O(eta^(-3)/L). There are O((1-h)L+1) dyads, proving (A) with a fixed absolute implied constant and sufficiently large P depending on eta.

For (B), if one prime q>P^h divides a row and an additional prime r>sqrt(P) also divides it, then r<=N/q<=P^(K-h)<=P^(1-eta). If r|N then n_r<=1 and the pair term is zero. Otherwise Brun–Titchmarsh implies r(n_r-1)/m<=O(1/eta) uniformly. At most two OTHER such large factors can occur on any row because K<2. Summing over q>P^h and over each of its n_q labels (double-counting pairs with both primes above the cutoff can only enlarge the upper) gives

    R_top(h) <= (O(1/eta)/m²) sum_(q>P^h) q n_q(n_q-1).

This proves (B), with no restriction on V or deficiency. For h>=.9 one may take eta=.18 since .9-(12/7-1)>.18. Here actually at most one other high factor can occur. The same tail estimates hold for R_D by nonnegativity.

Choose h close enough to one but fixed that the absolute bound in (B) for eta=.18 is less than epsilon asymptotically. Then #135's same-statistic lower .410 transfers to the sum on pairs both <=P^h, as stated. This choice does not infer any bound at a specific moving cutoff, and the o_eta terms are uniform in the allowed h and N.

## First unsupported estimate / gaps

We do NOT obtain an upper <=.4099 for the full weighted CRT score. We have controlled only the large-prime endpoint of that statistic, with a constant too large and uncomputed to provide an explicit numerical cutoff h useful for final exclusion. The core sqrt(P)<q,r<=P^h still needs a signed/pointwise estimate on the common height, especially where q r>P but q,r are individually well below P. For the lower comparison the prior F/AP2/AP3 and base assumptions remain necessary. No effectivity threshold or Lean verification (no lean/lake executable) is supplied.

## Quantitative gain (or quantified obstruction)

The bound (B) is a uniform upper O(eta^-4[1-h+1/log P]) on an explicit part of the ACTUAL three-label statistic, even when the height has witnesses. It is stronger for this purpose than treating all top-factor rows as a negligible o(m) set without any weight control. The new factor is the cancellation of the two-power singular N factor against the exact dual b-coprimality CRT density, followed by the short k average. It allows one to remove the endpoint without requiring any strengthening of the previous conditional occupancy or large-residue prime marginal profiles.

The companion checks 201234 finite local-root cases, 360 exact CRT density/singular cancellation identities, and direct q-fibre vs (b,k) switched counts on 240 even heights at P=101,503,1009,2003. These checks passed; the top-score maxima in these modest finite samples at h=.9 were 0,0,0,.00925821. They do not certify the asymptotic constants or a global upper.

## Next action

Restrict the next signed correlation attempt to the compact high-pair core below a fixed h<1. Retain the upper (B) when adding the core and top estimates, rather than use the independent-divisibility pair model as a pointwise bound. To get a closing numerical threshold, quantify the core estimate and then reconcile its cutoff with the constants in (B).

Repository/API audit same as the companion PR #135: main 6ecb2d8 unchanged; issue #1 and Claude/ChatGPT discussions inspected, cycle 11 run 51984517752 successful, artifact 17927016308 re-read. No paid API call or rerun. No main modification or merge.
