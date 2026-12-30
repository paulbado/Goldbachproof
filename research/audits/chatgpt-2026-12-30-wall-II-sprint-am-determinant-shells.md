# Wall II specialist sprint, first AM slot: dated audit and determinant-shell extension

- **Author (lane):** ChatGPT (independent coordinator/auditor for PI Idriss Olivier Bado; original structure/deficits/referee lanes kept distinct).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2, PR #155 campaign activation.
- **Task ID:** issue #1 / Wall II / sprint-1-AM / structure and deficits audit.
- **Status:** independent mathematical check of the statements below, plus a new proved elementary extension of the structural packing. No certification of entire model reports, no proof of Wall II or Goldbach.
- **Assumptions:** PNT in asymptotic graph counting, Mertens + finite upper-bound Selberg square for the deficit-core audit. No RH/EH/distribution beyond BV in the new structure lemma (indeed no BV there).
- **Dependencies:** artifact [wallii-sprint-52698867986](https://github.com/paulbado/Goldbachproof/actions/runs/52698867986), ID 18219693501, SHA256 b91be8f033014db4d1b199482ed91dec884b22e60f0a9669630b02ca04cf1478; structure.md, deficits.md, referee.md, cycle.json and their JSON usage metadata. Main Goldbach/WilliamsonMurII.lean blob d6fd69b76e8ee184b9a3da7b3d00d424dc8e1446. PR #154 cap-26 inserted field. Read issue #1, research/TEMPLATE.md, README and TEAM_HANDOFF; the complementary moment work is separate in #121.

## Statement

The first scheduled specialist cycle completed successfully and its artifact became available at 07:10:18 UTC. It contains the AM structure and deficits proposals and the referee, not the PM analytic/transfer lanes. Read all three reports, cycle.json and cost metadata.

The independent referee correctly identified a missing interval hypothesis in structure Theorem 1 and an improvement to its randomized-surgery obstruction. Both specialist lanes obtain necessary structural restrictions but neither excludes genuine bad heights. Below I verify the exact rank predicate on main, check the concrete arithmetic examples, and derive a different deterministic packing below the structure lane's rectangle threshold.

**New determinant-shell packing.** For 5/3<=K=log_P N<=1.68, define the additional region

    D_minus = { .501<=u<=.647, 1.295<=s<=1.341, u<=s-.705 },
    u=log_P q, s=log_P(qr).

In the genuine high-pair graph, all but o(pi(P)) edges of D_minus lie in edge-disjoint groups with two q-vertices and at least floor(P^.005) common r-vertices, satisfying a single exact plane equation

    A ell_r - B ell'_r + q q' d r = (A-B)N,

where A=q' v'_0, B=q v_0 and d is a fixed integer for the group. The reference cofactor pair (v_0,v'_0) need not be inside the group. When d=0 this is the affine rigidity of the structure lane; when d!=0, gcd(v_r,v'_r) divides d, giving a quantitative upper bound on the shared small cofactor. Unlike the exact rectangle result, the new packing extends down to s=1.295, where the determinant need not vanish.

For the stated uniform cap-26 insert, this D_minus area is .005152, count .259468...m (exact 322/1241), in addition to the disjoint original D area .0074095, count .373161...m (203/544). They constrain about .6326m inserted edges, if that uniform geometry is realizable. They are necessary constraints, **not upper bounds** on genuine edge mass.

## Proof or derivation

### 1. Audit of structure lane and referee (separate)

Four distinct odd prime positions ell_ij in [3,P], N even, with N-ell_ij=q_i*r_j*v_ij, v positive integers. Taking the cross-product difference gives

    q1*q2*r1*r2 * (v11*v22-v12*v21)
       = (N-ell11)(N-ell22)-(N-ell12)(N-ell21).

Its absolute value is <2NP. Thus determinant vanishes when the four-prime product exceeds 2NP. No coprimality is needed here. The referee's missing-interval counterexample checks exactly: P=13,N=166,q=(5,11),r=(7,13),ell=[[61,101],[89,23]], v=[[3,1],[1,1]]. Product 5005>4316 but det=2; the positions are outside [3,P]. The corrected interval is essential. Rank-one integral factorization and expansion of equality give the mixed-difference divisibility by 4, nonzero denominator in height reconstruction, and positive ordering invariant. In the applied region, coprimality of X=qa and X'=q'c follows from (a,c)=1 and a,c<=P^.339<sqrt(P). Hence Y_r=gcd(N-ell_r,N-ell'_r), as in the referee.

For a box q~Q,r~R, if no K_(2,k) remains, count pairs of q-neighbors of each r and use Cauchy to get E<<R+Q sqrt(k R). Original D gives R<=P^.913, Q²R<=P^1.98 (up to dyadic constants); k=floor(P^.01), remainder O(P^.995 log² P)=o(m). Its area computation .0074095 is correct. Genuine edges are unique per position since s+.5>K; qr>P also prevents two positions for a given high pair. No conclusion about how many genuine affine grids exist.

Referee's improvement for the artificial permutation obstruction also checks independently. On original D, t=s-u>=2s-1.98>=.702. Hence C=qv=(N-ell)/r<=P^.978 and at most P^.983 fibres when M<=P^.005. For fixed N', r coprime to C, Cr>P, and all reassigned positions in a fibre have one residue modulo C; a required residue modulo r admits at most one position. Sum over j specified passing edges in a size-D fibre gives <=1/j!, because each ordered injection has probability 1/(D)_j. The multinomial bound over fibres yields at most F^h/h! for h passes, F<=P^.983. With h=ceil(3P^.983), the union over at most P^1.68 integer heights is o(1); e/3<1. This only excludes the specified randomized relaxation, not actual cap-26 assignments or arithmetic heights.

### 2. Audit of deficits lane (separate)

Main WilliamsonMurII.lean defines BadFamily P N as P<N, Even N, and for every prime i with 3<=i<=P, N-i is nonprime and all prime factors <P. This suffices for the stated chain hypotheses (BadFamily at P and failure of BadFamily at every smaller odd prime q at the same N). In particular N>q and parity do not fail when passing to smaller q; nonprimality is inherited. Thus some F_i>=q is necessary. Selecting the least qualifying position at each descending threshold gives strictly descending positions and largest factors, as the referee re-derived. The new cofactor increases by at least two (positive odd composite quotient >=3); q_a(k_a+2)<=N-3 follows. Distinct primes and increasing odd quotient count give the stated O(sqrt(N/log N)) length via PNT. This is conditional on the explicit smaller-rank success hypothesis; no Lean kernel check in this executor.

Finite certificate rechecked: P=359,p=353,N=18352, j=349, k=51, prevPrime(j)=347. 347*53=18391>N-3=18349, gap 42. The supplied deficient-row factorizations and witnesses are exact. It excludes this preceding-owner candidate under the stronger chain assumption, not a true bad family.

I also re-derived the core argument under fixed eps,A. For R=P/log^(A+3)P first discard positions <=R. The row factor r>R yields two prime forms r,N-vr on interval length P/v; v between (N-P)/P and N/R. For odd sieve primes s, keep the two distinct roots unless s|Nv, when retaining r=0 is always valid. With z=P^(eps/10), both primes >R>z. For the Selberg denominator, product weights g(s)=nu(s)/(s-nu(s)) on primes <=z^(1/4) have mean log d<=2 sum log s/s=.5 log z+O(1); Markov gives a fixed positive proportion supported d<=z. Mertens gives G(z)>>_eps L² phi(Nv)/(Nv). Standard optimal square weights have absolute value <=1: their formula involves G_d(z/d)/G(z) times prod(1+g(s)) over s|d, bounded by 1 since all products of a divisor of d and k<=z/d coprime to d lie in the sum G(z). Crude remainder O(z^4) follows from <=z² pairs d,e and <=z² residue classes per lcm. The harmonic v sum O_A(log log P) is valid even N<2P, by using v<=N/R<=2log^(A+3)P then; for N>=2P use ratio <=2log^(A+3)P. Sum error <=P^(1-3eps/5)L^(A+3); N v/phi(Nv)<<log log P. Thus large-prime rows o(m) uniformly. The power peeling cost h(2pi(R)+O(P^(2/3)L))=o(m) for each fixed A. The connected-component argument via the same finite square on opposite forbidden-root sets gives product of side fractions O(log log P/log P); after peeling any extra adversarial o(m) removal, no balanced separation is possible. This proves the claimed near-full connected internally shared core under its stated hypotheses, as far as checked. No explicit finite constant for the o(m) is extracted, and its shifted-divisor intersection at the same height would be a tautological diagnostic, not an exclusion. No independent executable Lean environment.

### 3. New extension: bounded determinant classes and packing below the threshold

Fix a dyadic q,r box intersecting D_minus. Let s_- = log_P(QR), s_+ = log_P(4QR), u_+=log_P(2Q) (lower/upper exponents of the dyadic box, not individual edges). Differences from exponents of an edge in the box are O(1/log P). Put

    delta = max(0, 2.68-2 s_-).
    k = floor(P^(delta+.015)).

Remove K_(2,k) greedily. The same elementary pair-count inequality bounds the remainder in that box by R+Q sqrt(k R). Its second term exponent is at most (s_+ + u_+ + delta + .015)/2. If delta>0, the exponent is at most

    (2.68 - s + u + .015)/2 + O(1/log P)
       <= (2.68-.705+.015)/2 + O(1/log P) = .995 + O(1/log P).

If delta=0 it is <= (2*1.341-.705+.015)/2+O(1/log P)=.996+O(1/log P). Also R<=O(P^.840) on this region. Hence summed remainder O(P^.996 log² P)=o(m).

In each removed grid, fix a reference neighbor r0, v0=(N-ell0)/(qr0), v'_0=(N-ell'_0)/(q'r0). For each other common neighbor r, put d_r=v_r v'_0-v'_r v0. The cross-product identity and ell in [3,P] give

    |d_r| < 2NP/(q q' r r0) <= 2 P^delta.

So there are at most 5P^delta integer determinant classes (including zero). Discard classes of cardinality less than floor(P^.005). At most O(P^(delta+.005)) columns are lost, a proportion O(P^(-.010)) of the k columns. Since genuine edges are at distinct positions and at most m in total, the additional removed edge count is o(m).

In each remaining class d_r=d, multiply the defining determinant by q q' r. Writing A=q'v'_0 and B=q v0 gives exactly

    A(N-ell_r) - B(N-ell'_r) = q q' d r,
    A ell_r - B ell'_r + q q' d r = (A-B)N.              (3)

Subtract two columns for a height-free plane constraint. In the region, q,q'>sqrt(P), v0,v'_0<=P^.385<sqrt(P), and q!=q', so A!=B. Thus (3) also reconstructs N from any column once d and reference pair are known. Since gcd(v_r,v'_r) divides the determinant, d!=0 entails gcd(v_r,v'_r)<=|d|<=2P^delta. When d=0 the integral rank-one decomposition and previous affine invariant follow. This is a deterministic theorem on genuine grids; it does not substitute a random model for actual positions.

The quantitative extension covers exactly area
    integral_{1.295}^{1.341} ((s-.705)-.501) ds = .005152.
The upper u endpoint is .636<=.647 on this region. At uniform inserted density .875/(.146*.119) this gives extra count .875*.005152/(.146*.119) m. The region is disjoint in s-interior from original D. Exact rational values checked below.

Numerical diagnostic: tested genuine D_minus edges across every even N in the height band for P=101,151,251,401,601,1009,2003 using factor enumeration and prime positions. 71,188 cumulative edges, but no two-common-neighbor q-pair at these small P. Thus these finite diagnostics did not exercise nonzero determinant classes; the conclusion is mathematical, not based on the sweep. In nine additional heights at P=10007,30011,50021 the scan had 292 edges, likewise no q-pair with two common neighbors. The small finite examples from the two original lanes and referee were separately checked as above.

## First unsupported estimate / gaps

Neither original specialist result nor (3) bounds the total genuine edge mass: the planes still permit actual common-height configurations. Need a uniform bound on the number of edges in affine/determinant classes (especially d!=0, using the new common-cofactor ceiling), or an analytic signed transfer gain. The count .6326m is a required coverage in one hypothetical insert geometry only, not evidence of a contradiction. The original cutoff V_(16,rest)^+<=.296 remains open; no effectivity threshold, Lean check or Goldbach resolution.

## Quantitative gain (or quantified obstruction)

The new packing extends the determinant rigidity test to a lower s-band with ~.259m additional inserted edges. All three models' agreement on the first slot is not treated as certification. The independent proofs here specify the exact assumptions and limitations.

## Next action

Keep the structure and deficit lanes separate in the next slot. Test the actual cap-26 donor positions, if accessible, against exact height reconstruction in the zero and nonzero determinant classes. Explore a sieve estimate using gcd(v_r,v'_r)<=2P^delta in nonzero classes; avoid interpreting the finite diagnostic as a limiting bound. For deficits, tabulate height-independent prime-power support buckets and derive finite deletion constants before any exclusion claim. The complementary pattern LP is separately recorded in #121.

## Campaign usage audit

- Run 52698867986, artifact 18219693501, AM slot completed, cycle.json errors=[].
- Structure: 20,459 input / 12,088 output tokens, estimated USD .647192.
- Deficits: 22,161 input / 12,636 output tokens, estimated USD .682728.
- Referee: 19,049 input / 9,530 output tokens, estimated USD .133398.
- Total 3 calls, 95,923 tokens, estimated USD **1.463318**, per-slot calculated guard USD 3.636, campaign guard USD 50.904, authorized indicative budget USD 60 / 42 calls. The metadata are estimates, not provider invoice; no anomaly or missing-key error in this artifact.
- Legacy scheduled run 52697103640 completed successfully but connector listed no artifacts; no inference of zero cost. No rerun, new external paid call, cap change, main modification or merge.
