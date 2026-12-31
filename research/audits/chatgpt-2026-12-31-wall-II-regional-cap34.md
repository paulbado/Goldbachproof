# Mur II sprint: regional BV switching raises admissible complement cap to 34

- PI Idriss Olivier Bado; coordinator/sieve lane; 2026-12-31 UTC.
- Base main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; read sprint head 08aa90641015f470e0a30fb38f75b3296a4e3fcc at start.
- Dependencies: adaptive cap29.5 (97ea2c34); five MIX regions (2d40b03287822dd96fd909cb160035d017623675), canonical prefixes (e26ab7d3/ff0f3f18), short-residual marked theorem (0ca9e9b5043e391d273c3d6d1138595bfe5a33c7), BV switching and harmonic law (3ef9104/06834b7/546c4e6da441d5abd3f2254544c60acfcf23e1c7). New high-t analytical proposal f07d5e8520236c995c0dc6a7c1b2d8c6ac425291.
- Status: rigorous quantitative transfer CONDITIONAL on inherited analytical inputs. Exact rational verification executed. No global Wall II, Omega or Goldbach closure. Lean/lake unavailable; no paid calls or reruns.

## Claim

I=[1.291,1.414], s=u+t, .5<=u<=t<=1, K=log_P N in [5/3,42/25], h(u,s) normalized unordered pair density as in previous notes. Let W_I=integral_I s h(u,s) du ds. Assume inherited BV and marked dyad bound 2/.1599; five original MIX convex regions with density M/(ut), M=10000/799. If h<=C/(ut) off those five regions, **C=34** suffices uniformly for

    W_I <= 7/6 - 19950966557/3000000000000
    W_I <= K-.5 - 29101905371/3000000000000.

Margins .0066503221856667 and .0097006351236667. Previous adaptive caps 28 (fixed) and 29.5 (variable). If additionally h<=M/(ut) on t>=.818, then C=36 suffices with margins .0178151697666667 (fixed), .0275494942213333 (variable). The new high-t proposal f07d5e85 implies the weaker .818 assumption, subject to audit. First assertion independent of any high-t extension.

## New regional transfer

Fix region A_s of u independent of cofactor v and a common cofactor event B independent of u within each (K,s) slab. Let H be exact harmonic fraction of B, whose members are uniquely represented by marked tuples admitting the marked theorem for u in A_s. Put D_A=M integral_{A_s} du/(u(s-u)). The marked theorem bounds mass on B intersect A_s by H D_A. BV on B^c bounds its entire all-u mass by (1-H)E_K(s), E_K=2/(s+.5-K). The pointwise cap integrated over u outside A_s gives C_out(s). These three estimates cover all rows (overlap only strengthens the upper bound). Thus

    f_all(s) <= C_out(s)+(1-H)E_K(s)+H D_A(s).

If D_A<=E_K, lower-bound H safely. Intersect this bound with the earlier all-u envelope and the full pointwise column bound by MINIMUM; never sum overlapping gains. No independence of actual prime-labelled rows and u assumed.

## Geometry and uniqueness

For a<=s<=b, k_l<=K<=k_h, c in {.50,.51,...,.65}, take A_s={u>=c,t>=.682}, or any subset thereof. Sorted distinct marks .015<=x_j<...<x_1<.5, j=1,2,3, with U_j=sum x_i. Set Wmax=k_h-a,
    Umin=max(0,.682-c),
    Umax=min(k_l-b-.01,.99-min(b/2,b-.682)).
Admit Umin<=U_j<=Umax and U_j+x_j>Wmax, and U_i+x_i<=Wmax for every i<j. Remaining exponent of v after taking the marks is <x_j; hence exactly the j largest factors counting multiplicity, unique. Earlier dominance exclusions make the three classes disjoint; repeated large factors need not be included. Group every mark with q against r. Then u+U_j>=.682 and t>=.682; u+U_j<=.99 by Umax; t<=b-.5<=.914; residual W>=.01 by Umax. These are exactly inherited marked theorem hypotheses, including fixed-number extension. Marks >=P^.015 and below sqrt P; factors dividing N have negligible harmonic mass. Uniform harmonic main-term law gives H as sum of reciprocal mark integrals (uniqueness). Not a claim about distribution of actual prime rows. Boundary shaving and finite slab limits as in prior proofs.

## Exact certificate

408 K/s boxes, mark grid Q=800. Whole cells satisfy conditions by integer endpoint bounds. Reciprocal-axis integrals lower-bounded by floor(10^12/(i+1))/10^12 and products accumulated via integer prefix sums, then round H down at 10^-9. Prior all-u H recomputed from pinned adaptive script and its dependencies (not copied decimals). D=4000 integration grid; same cellwise pointwise cap and rounding as 2d40b032. For the regional cut A_s is union of WHOLE u-cells with u>=c,t>=.682; D_A upper uses exactly selected cells, C_out remaining cells. Triangle boundary cells overcounted, all upper contributions rounded upward at 10^-12. Each K box is subdivided into 10 intervals; use right K endpoint and left s endpoint for E_K, left endpoint for comparison K-.5. Assert E_K>=D_A on all cuts. Exact verifier ran without failure.

|Input|C|margin K-.5|margin 7/6|
|---|---:|---:|---:|
|Original MIX|34|.0097006351236667|.0066503221856667|
|Original MIX|36|-.0012110521896667|-.0045726033003333|
|+ t>=.818|36|.0275494942213333|.0178151697666667|

C34 improves previous MINIMUM bound by at least .041186150091 weighted mass uniformly across all 80 intervals. Negative margins only failure of certificate, not arithmetic counterexamples.

## Negative trial and next lock

Alternative without ANY pointwise cap below t=.6801 tested regional low-t 1-3 marks plus soft two-mark disjoint event with residual-prime cutoff (harmonic fraction >=1-log 2). Margins negative, plain: -.0388183073966667 variable, -.0519849740633333 fixed; soft: -.0386744565936667, -.0518411232603333. Does not refute strategy, only this certificate.

Bibliographic matrix: Bharadwaj–Rodgers arXiv:2402.11884 Lemma8 eq(7) for comparison, not imported as moving-N law. Harcos hybrid LS and Baier differencing inherited from 0ca9e9b5. Separate analytical lane f07d5e85 checks MV III Ch28 and Khale zero-free region. Hughes reflected transfer not used; RH/anonymous formalization not assumed. Deficit and cycle lanes independent.

First lock: independent analytic audit (short-residual theorem and new unmarked caps), then use the I certificate at the correct global objective V_(16,rest)^+ <= .296, S=1.10, delta=1/3000 with complementary bands and true joint deficits. Local W_I<=7/6 is NOT global closure. No practical effective P0, no main/workflow changes.
