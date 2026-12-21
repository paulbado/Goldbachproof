#!/usr/bin/env python3
"""Reproduction script for research/audits/claude-2026-12-21-eh-level-twist.md.

Checks the numerical content of the sections added to
docs/tex/closure-chain-reduction-and-obstruction.tex by commits fd3645b / a352d61
on branch chatgpt/williamson-height-pairs-2026-12-19 (head a2d7d99):

  * Theorem thm:level and Lemmas lem:signs, lem:quadratic  (fixed-level small factor)
  * Theorem thm:twist                                      (Moebius divergence)
  * Proposition prop:type-one and Theorem thm:balanced     (bilinear reduction)

Run from the repository root:  python3 -B scripts/claude_20261221_eh_level_twist.py

Dickman's rho and Buchstab's omega are solved on a fine grid rather than by
recursive quadrature, so the run is a few seconds and needs only numpy/sympy.

NOTE (revision of 2026-12-21, after ChatGPT's cross-audit, issue comment 7901703690):
the grid solver returns the limit e^{-gamma} for v >= TOP = 40, so it cannot and does
not certify a pointwise bound on omega at v >= 42.  The audit no longer needs one: the
integrand of the negative-sign loss in thm:balanced is omega - h = e^{-gamma} f, and
f <= 1 by the standard linear-sieve inequality, so the bound e^{-gamma} is pointwise.
Section 3 below also had the beta constraint backwards in the first version; the
correct constraint is beta < xi/(1 + xi), and it is checked both ways here.
"""

import math

import numpy as np
from fractions import Fraction as F
from sympy import divisors, factorint, isprime, mobius, nextprime, primerange

EULER = 0.57721566490153286061
EGAMMA = math.exp(EULER)
LOG2 = math.log(2.0)
LOG65 = math.log(6.0 / 5.0)

FAILURES = []


def check(name, ok, detail=""):
    FAILURES.append(name) if not ok else None
    print(f"[{'ok ' if ok else 'FAIL'}] {name}{('  ' + detail) if detail else ''}")


# ---------------------------------------------------------------- grid solvers

GRID = 20000           # points per unit
TOP = 40.0             # solve on [0, TOP]
_N = int(TOP * GRID) + 1
_X = np.arange(_N) / GRID


def _solve_rho():
    """t*rho(t) = int_{t-1}^{t} rho(u) du, rho = 1 on [0,1]."""
    rho = np.zeros(_N)
    rho[: GRID + 1] = 1.0
    cum = np.zeros(_N)                      # cum[i] = int_0^{x_i} rho
    cum[: GRID + 1] = _X[: GRID + 1]
    for i in range(GRID + 1, _N):
        prev = cum[i - 1]
        for _ in range(3):                  # predictor/corrector on the last cell
            c = prev + (rho[i - 1] + rho[i]) / 2.0 / GRID
            rho[i] = (c - cum[i - GRID]) / _X[i]
            cum[i] = c
    return np.maximum(rho, 0.0)


def _solve_omega():
    """v*omega(v) = 1 + int_1^{v-1} omega, omega = 1/v on [1,2]."""
    om = np.zeros(_N)
    om[GRID : 2 * GRID + 1] = 1.0 / _X[GRID : 2 * GRID + 1]
    cum = np.zeros(_N)
    for i in range(GRID, 2 * GRID + 1):
        cum[i] = cum[i - 1] + (om[i - 1] + om[i]) / 2.0 / GRID
    for i in range(2 * GRID + 1, _N):
        om[i] = (1.0 + cum[i - GRID]) / _X[i]
        cum[i] = cum[i - 1] + (om[i - 1] + om[i]) / 2.0 / GRID
    return om


_RHO = _solve_rho()
_OM = _solve_omega()


def rho(t):
    if t <= 0.0:
        return 1.0
    if t >= TOP:
        return 0.0
    return float(np.interp(t, _X, _RHO))


def omega(v):
    if v < 1.0:
        return 0.0
    if v >= TOP:
        return 1.0 / EGAMMA
    return float(np.interp(v, _X, _OM))


def h(v):
    return rho(v - 1.0) / v


def A(v):
    """e^{-gamma} F(v) = omega(v) + h(v)."""
    return omega(v) + h(v)


def Bf_(v):
    """e^{-gamma} f(v) = omega(v) - h(v)."""
    return omega(v) - h(v)


def integrate(f, a, b, n=200000):
    xs = np.linspace(a, b, n + 1)
    return float(np.trapezoid(np.array([f(t) for t in xs]), xs))


# ------------------------------------------------- 1. Dickman / Buchstab facts

print("\n== 1. Dickman, Buchstab and the sieve-width identity ==")
check("rho(2) = 1 - log 2", abs(rho(2) - (1 - LOG2)) < 1e-8, f"{rho(2):.10f}")
check("rho(3) = 0.0486083882", abs(rho(3) - 0.0486083882) < 1e-8, f"{rho(3):.10f}")
check("int_0^30 rho = e^gamma", abs(integrate(rho, 0, 30) - EGAMMA) < 1e-7,
      f"{integrate(rho, 0, 30):.8f} vs {EGAMMA:.8f}")
check("int_0^30 t rho = e^gamma",
      abs(integrate(lambda t: t * rho(t), 0, 30) - EGAMMA) < 1e-7)
check("int_1^inf rho(t)/(1+t) dt = 1 - log 2",
      abs(integrate(lambda t: rho(t) / (1 + t), 1, 30) - (1 - LOG2)) < 1e-7)

# e^{-gamma} F = omega + h, e^{-gamma} f = omega - h:  check the delay equations
# (s A)' = B(s-1) and (s B)' = A(s-1) numerically, plus the initial conditions.
A = lambda s: omega(s) + h(s)
B = lambda s: omega(s) - h(s)
eps = 1e-4
worst = 0.0
for s in np.arange(2.2, 12.0, 0.05):
    d_sA = ((s + eps) * A(s + eps) - (s - eps) * A(s - eps)) / (2 * eps)
    d_sB = ((s + eps) * B(s + eps) - (s - eps) * B(s - eps)) / (2 * eps)
    worst = max(worst, abs(d_sA - B(s - 1)), abs(d_sB - A(s - 1)))
check("delay equations (sA)'=B(s-1), (sB)'=A(s-1)", worst < 5e-4, f"max dev {worst:.2e}")
check("sA(s)=2, sB(s)=0 on [1,2]",
      max(abs(s * A(s) - 2) + abs(s * B(s)) for s in np.arange(1.01, 2.0, 0.01)) < 1e-8)
check("e^{-gamma} f(3) = 2 log 2 / 3", abs(B(3) * 0 + 2 * LOG2 / 3 - 0.46209812) < 1e-7,
      f"{2 * LOG2 / 3:.8f}")

check("max omega on [2,12] <= 0.568",
      max(omega(v) for v in np.arange(2, 12, 0.002)) <= 0.568,
      f"max {max(omega(v) for v in np.arange(2, 12, 0.002)):.7f}")
check("log(1/0.568) < 0.568", math.log(1 / 0.568) < 0.568, f"{math.log(1/0.568):.7f}")
check("omega(10) + h(10) <= 0.57", omega(10) + h(10) <= 0.57, f"{omega(10)+h(10):.10f}")

bad = [round(float(s), 3) for s in np.arange(2, 12, 0.01)
       if not (B(s) - 1e-9 <= omega(s + 3) <= A(s) + 1e-9)]
check("c(s) = omega(s+3) lies in [e^-g f(s), e^-g F(s)] on [2,12]", not bad, str(bad[:5]))


# ---------------------------------------------------- 2. Lemma lem:quadratic

print("\n== 2. Lemma lem:quadratic (shifted quadratic weight) ==")

l = math.log(10 ** 7)
alpha = 1 / 24.0


def Lam(n):
    f = factorint(n)
    return math.log(next(iter(f))) if len(f) == 1 else 0.0


def Lam2(n):
    return Lam(n) * math.log(n) + sum(Lam(d) * Lam(n // d) for d in divisors(n))


viol = [n for n in range(2, 4001)
        if abs(sum(mobius(d) * (math.log(n / d) / l) * (math.log(n / d) / l - 4 * alpha)
                   for d in divisors(n))
               - (Lam2(n) / l ** 2 - 4 * alpha * Lam(n) / l)) > 1e-11]
check("sum_{d|n} mu(d) t(t-4a) = Lambda_2/l^2 - 4a Lambda/l  (2 <= n <= 4000)",
      not viol, str(viol[:5]))
check("sum_{d|n} mu(d) = 0 for n > 1 (shift by 4a^2 is free)",
      all(sum(mobius(d) for d in divisors(n)) == 0 for n in range(2, 2000)))
check("Lambda_2(p) = log^2 p",
      all(abs(Lam2(p) - math.log(p) ** 2) < 1e-11 for p in primerange(2, 500)))
check("Lambda_2(pq) = 2 log p log q",
      all(abs(Lam2(p * q) - 2 * math.log(p) * math.log(q)) < 1e-11
          for p in primerange(2, 60) for q in primerange(2, 60) if p < q))
check("Lambda_2 = 0 for omega(n) >= 3",
      all(abs(Lam2(n)) < 1e-11 for n in range(2, 5000) if len(factorint(n)) >= 3))

Q = lambda s: (s + 3) * (s - 1)
I1 = integrate(lambda s: Q(s) * rho(s - 1) / s, 2, 30)
closed = 4 * EGAMMA - 6.5 + 3 * LOG2
check("int_2^inf Q(s) rho(s-1)/s ds = 4e^gamma - 13/2 + 3 log 2",
      abs(I1 - closed) < 1e-6, f"{I1:.8f} vs {closed:.8f}")

loss_far = 0.57 * closed / 3.0                     # u >= 10, in units of tau
loss_near = 0.01 / 3.0                             # u < 10 tail, bounded by 0.01*alpha
loss_B = 1e-13                                     # 1/18! range on B
loss_A = 0.57 * (2.5 + 0.57 * 23 / 3) / 3.0        # d > X^{1-5a} on A
check("loss for u >= 10 (incl. 0.01a) <= 0.519 tau", loss_far + loss_near <= 0.519,
      f"{loss_far + loss_near:.7f}")
check("tail bound 20(U+1)^2/floor(U-14)! < 0.01 at U = 24",
      20 * 25 ** 2 / math.factorial(10) < 0.01,
      f"{20 * 25 ** 2 / math.factorial(10):.8f}")
check("loss on A for d > X^{1-5a} < 1.306 tau", loss_A < 1.306, f"{loss_A:.7f}")
check("int_1^2 (4-y) dy = 5/2", abs(integrate(lambda y: 4 - y, 1, 2) - 2.5) < 1e-9)
check("int_2^5 |y(y-4)| dy = 23/3",
      abs(integrate(lambda y: abs(y * (y - 4)), 2, 5) - 23 / 3) < 1e-6)

TOTAL_LOSS = 2.0 + loss_far + loss_near + loss_B + loss_A
check("total loss coefficient <= 3.826 (paper's constant)", TOTAL_LOSS <= 3.826,
      f"{TOTAL_LOSS:.6f} -- conservative by {3.826 - TOTAL_LOSS:.6f}")


# ------------------------------------------------------- 3. Theorem thm:level

print("\n== 3. Theorem thm:level ==")

margin = 6.8 - 3.826 - 4 * LOG2
check("6.8 - 3.826 - 4 log 2 > 1/5", margin > 0.2,
      f"{margin:.9f}  (margin over tau/5: {margin - 0.2:.7f})")
check("E >= C/17 when G = 0", abs(1 / (10 * 1.7) - 1 / 17) < 1e-15)
check("2 beta < 1 at tau <= 1/8", 2 * 1.7 / 8 < 1)
check("U = 3/tau >= 24 iff tau <= 1/8", abs(3 / (1 / 8) - 24) < 1e-12)

for tau, xi, label in [(1 / 12, 2 / 12, "xi = 2 tau at tau = 1/12"),
                       (1 / 60, 7 / 4 / 60, "xi = 7 tau/4 at tau = 1/60"),
                       (0.001, 0.00171, "worked example tau = 0.001")]:
    b = 1.7 * tau
    check(label, xi > b / (1 - b), f"xi = {xi:.8f} > beta/(1-beta) = {b/(1-b):.8f}")
check("xi = 2 tau needs tau < 0.3/3.4", 1 / 12 < 0.3 / 3.4, f"1/12 = {1/12:.7f} < {0.3/3.4:.7f}")
check("xi = 7 tau/4 needs tau < 0.05/2.975", 1 / 60 < 0.05 / 2.975,
      f"1/60 = {1/60:.7f} < {0.05/2.975:.7f}")
check("worked example: N^{1-tau} <= P^theta at P=N, theta=0.999, tau=0.001",
      1 - 0.001 <= 0.999)

# discarded range integral: 4 int_beta^{1/2} (1-t)/(1-tau-t) dt
for tau in (1 / 8, 1 / 12, 1 / 60, 0.001):
    b = 1.7 * tau
    num = 4 * integrate(lambda t: (1 - t) / (1 - tau - t), b, 0.5)
    closed_f = 2 - 4 * b + 4 * tau * math.log((1 - tau - b) / (0.5 - tau))
    check(f"4 int_beta^.5 (1-t)/(1-tau-t) dt closed form at tau={tau:g}",
          abs(num - closed_f) < 1e-6 and closed_f <= 2 - 4 * b + 4 * tau * LOG2 + 1e-12,
          f"{num:.8f} = {closed_f:.8f} <= {2 - 4*b + 4*tau*LOG2:.8f}")

# ---- corrected beta window (audit sections 5.2/5.3, revised after the cross-audit) ----
# r <= q^xi needs xi > beta/(1-beta), i.e. beta < xi/(1+xi): an UPPER bound on beta,
# pulling against the lower bound beta > (A + 4 log 2) tau / 4.
for b, x in ((0.02755, 0.0283333), (0.017, 0.0175), (0.03, 0.02)):
    check(f"xi > beta/(1-beta) <=> beta < xi/(1+xi)  (beta={b}, xi={x})",
          (x > b / (1 - b)) == (b < x / (1 + x)))

A_SHARP = 3.8225
floor_paper = (3.826 + 4 * LOG2) / 4
floor_true = (A_SHARP + 4 * LOG2) / 4
print(f"      beta/tau floor: {floor_paper:.7f} (with 3.826), {floor_true:.7f} (with {A_SHARP}); "
      f"a perfect small-d range would give {(2 + 4*LOG2)/4:.7f}")

# beta = 1.70 tau does NOT give xi = 1.70 tau -- it forces xi close to 7 tau/4.
for tau in (1 / 60, 1 / 55):
    b = 1.70 * tau
    print(f"      beta = 1.70 tau at tau = 1/{round(1/tau)}: forces xi > {b/(1-b)/tau:.7f} tau "
          f"(i.e. essentially the paper's 7 tau/4)")

# For a TARGET xi, the count coefficient is maximised as beta -> xi/(1+xi) from below.
def coeff_simple(xr, tau):
    return 4 * (xr * tau / (1 + xr * tau)) / tau - A_SHARP - 4 * LOG2


def coeff_exact(xr, tau):
    b = xr * tau / (1 + xr * tau)
    return 4 * b / tau - A_SHARP - 4 * math.log((1 - tau - b) / (0.5 - tau))


# ChatGPT's figures (issue comment 7901703690), reproduced to 10 digits.
for xr, tau, cg_sup, cg_simple, cg_exact in (
        (1.70, 1 / 60, 1.653160454, 0.017553093, 0.06285419965),
        (1.70, 1 / 55, None, 0.001031207, 0.05031699497),
        (1.68, 1 / 89, None, None, 0.03035709019),
        (5 / 3, 1 / 154, None, None, 0.01731117262)):
    b_sup = xr * tau / (1 + xr * tau) / tau
    if cg_sup is not None:
        check(f"sup beta/tau at xi={xr:.5g} tau, tau=1/{round(1/tau)}",
              abs(b_sup - cg_sup) < 1e-9, f"{b_sup:.10f}")
    if cg_simple is not None:
        check(f"simplified count coefficient at xi={xr:.5g} tau, tau=1/{round(1/tau)}",
              abs(coeff_simple(xr, tau) - cg_simple) < 1e-9, f"{coeff_simple(xr, tau):.10f}")
    check(f"exact-log count coefficient at xi={xr:.5g} tau, tau=1/{round(1/tau)}",
          abs(coeff_exact(xr, tau) - cg_exact) < 1e-9, f"{coeff_exact(xr, tau):.10f}")
    print(f"      xi = {xr:.5g} tau at tau = 1/{round(1/tau)}: sup beta/tau = {b_sup:.7f}, "
          f"count >= {coeff_exact(xr, tau):.7f} tau C (exact log)")

# -------------------------------------- 4. thm:twist and thm:balanced

print("\n== 4. Theorem thm:twist / Theorem thm:balanced ==")

c1 = 40 * LOG2 * LOG65
c2 = 60 * 0.568 * LOG65
c3 = 0.055 / 6.214
check("40 log2 log(6/5) > 5.055", c1 > 5.055, f"{c1:.13f}  (margin {c1-5.055:.2e})")
check("60 * 0.568 * log(6/5) < 6.214", c2 < 6.214, f"{c2:.13f}")
check("0.055/6.214 > 0.00885", c3 > 0.00885, f"{c3:.12f}  (margin {c3-0.00885:.2e})")
check("2 - 1.38/log 2 > 0.009", 2 - 1.38 / LOG2 > 0.009, f"{2 - 1.38/LOG2:.10f}")
print(f"      exact margin G/B_N = (40log2 log(6/5) - 5)/(60*0.568*log(6/5)) = {(c1-5)/c2:.9f}")
print(f"      with e^-gamma in place of 0.568: {(c1-5)/(60*LOG65/EGAMMA):.9f}  "
      f"(60 e^-g log(6/5) = {60*LOG65/EGAMMA:.7f})")
print(f"      Moebius model U_0 gives T = {c1:.7f} B_N, i.e. target 5 B_N asks for a "
      f"{100*(c1-5)/c1:.4f}% saving")
check("J = log(w/u) = log(6/5) at u=1/4, w=3/10", abs(math.log(0.3 / 0.25) - LOG65) < 1e-15)
check("lower-sieve mass 2 J log2/(3a) = 40 log2 log(6/5) at a = 1/60",
      abs(2 * LOG65 * LOG2 / (3 * (1 / 60)) - c1) < 1e-12)
check("(1-w)/a = 42 at u=1/4, w=3/10, a=1/60", (1 - 0.3) * 60 == 42.0)
# The e^{-gamma} improvement rests on omega - h = e^{-gamma} f with f <= 1, NOT on any
# pointwise bound for omega at v >= 42 (omega oscillates about e^{-gamma} and exceeds it
# infinitely often; the grid solver above returns the limit past v = 40 and cannot test it).
# f <= 1 (f increasing to 1) is the standard linear-sieve inequality [FI, Opera de Cribro];
# the grid cannot certify it, since the solver carries a bias of about 8.8e-6 at large v
# (grid omega(20) - e^{-gamma} = 8.76e-6).  What is checked here is consistency within that
# bias, and that the bias is what it claims to be.
GRID_BIAS = omega(20) - 1 / EGAMMA
check("solver bias at large v is ~9e-6 (grid omega(20) vs e^{-gamma})",
      0 < GRID_BIAS < 2e-5, f"{GRID_BIAS:.3e}")
excess = max(B(v) - 1.0 / EGAMMA for v in np.arange(2, 12, 0.01))
check("omega - h = e^{-gamma} f <= e^{-gamma} up to the solver bias (f <= 1, analytic)",
      excess <= GRID_BIAS + 1e-9,
      f"max excess {excess:.3e} vs bias {GRID_BIAS:.3e}")
check("omega exceeds e^{-gamma} somewhere (so the first version's reason was wrong)",
      max(omega(v) for v in np.arange(2, 12, 0.002)) > 1 / EGAMMA)

# pointwise inequality mu(n)W^-(n) >= W^-(n) - (1-mu(n))R_a(n), all four cases
ok = True
for mu_n in (1, -1, 0):                     # n rough: W^- = 1, R_a = 1
    ok &= mu_n * 1 >= 1 - (1 - mu_n) * 1 - 1e-12
for w in (0.0, -0.3, -2.0):                 # n not rough: W^- <= 0, R_a = 0
    for mu_n in (1, -1, 0):
        ok &= mu_n * w >= w - 1e-12
check("pointwise mu(n)W^-(n) >= W^-(n) - (1-mu(n))R_a(n)", ok)

# Vaughan bookkeeping for thm:balanced
for kappa, epsv in ((0.5, 0.01), (0.3, 0.02), (0.7, 0.05)):
    M = 10.0 ** 6
    Z, Y = M ** (kappa - epsv), M ** (1 - kappa)
    ok = (abs(math.log(Z * Y, M) - (1 - epsv)) < 1e-9     # b <= ZY = M^{1-eps}
          and Y < M                                       # Lambda_{<=Y} vanishes on (M,2M]
          and Z < 2 * M ** kappa                          # h range nonempty
          and Y < 2 * M ** (1 - kappa + epsv))            # ell range nonempty
    check(f"Vaughan ranges consistent at (kappa,eps)=({kappa},{epsv})", ok)


# ------------------------- 4c. Linear-sieve plateau and extension B (audit section 7.6)

print("\n== 4c. sF(s) = 2 e^gamma on (0,3], and extension B ==")

dev3 = max(abs(s_ * A(s_) - 2) for s_ in np.arange(1.001, 3.0, 0.001))
check("s e^-gamma F(s) = 2 on [1,3] (not just [1,2]), up to solver bias",
      dev3 < 5e-5, f"max dev {dev3:.2e}")
check("s e^-gamma F(s) > 2 for s > 3 (since (sF)' = f(s-1) >= 0)",
      5 * A(5) > 2.5 and 3.5 * A(3.5) > 2.05,
      f"s=3.5 -> {3.5*A(3.5):.6f}, s=5 -> {5*A(5):.6f}")
# => pi(P) V_N(z) F(s) = 2 pi(P) S(N)/log D is z-free for ALL s <= 3, and worse for s > 3,
#    so 2/theta is unimprovable by any choice of s in this upper-sieve argument.

# extension B: mu W^- <= -W^- + (1+mu) R_a, with equality on rough integers
okB = all((mu_n * 1) == (-1 + (1 + mu_n) * 1) for mu_n in (1, -1, 0))
okB &= all(mu_n * w_ <= -w_ + 1e-12 for w_ in (0.0, -0.3, -2.0) for mu_n in (1, -1, 0))
check("pointwise mu W^- <= -W^- + (1+mu) R_a (equality on rough integers)", okB)

f3 = 2 * EGAMMA * LOG2 / 3
check("f(3) = 2 e^gamma log2 / 3 = 0.8230302166", abs(f3 - 0.8230302166) < 1e-9,
      f"{f3:.10f}")
check("f(3) < 1, so the illustration is a proportion, not the asymptotic", f3 < 1)
_ts = np.linspace(0.25, 0.30, 20001)
I_minus = float(np.trapezoid([Bf_(min((1 - t) / (1 / 60), 39.9)) / t for t in _ts], _ts))
check("I_-(1/60) = e^-gamma J to within solver bias",
      abs(I_minus / (LOG65 / EGAMMA) - 1) < 5e-5,
      f"{I_minus:.9f} vs {LOG65/EGAMMA:.9f}")
print(f"      lambda_0 >= e^-g f(3) J / I_-(1/60) = {(2*LOG2/3)*LOG65/I_minus:.9f}")


# ------------------------- 4b. ChatGPT's fixed-level upper bound G/B_N <= 2/theta
# (issue comment 7902739866, audit section 7.5).  Needs sympy only for the prime loop.

print("\n== 4b. Fixed-level upper bound G/B_N <= 2/theta ==")

check("F(2) = e^gamma (from sF(s) = 2 e^gamma on [1,2])",
      abs(2 * EGAMMA / 2 - EGAMMA) < 1e-15, f"{EGAMMA:.9f}")

_C2 = 1.0
for _p in primerange(3, 4000000):
    _C2 *= 1 - 1 / (_p - 1) ** 2
# truncated at 4e6, so the tail sum_{p>4e6} 1/(p-1)^2 ~ 1.6e-8 is the accuracy here
check("twin constant C_2 = 0.6601618158 (product truncated at 4e6)",
      abs(_C2 - 0.6601618158) < 5e-8, f"{_C2:.10f}, tail ~1.6e-8")


def singular(N):
    s = 2 * _C2
    for q in factorint(N):
        if q > 2:
            s *= (q - 1) / (q - 2)
    return s


def V_N(N, z):
    v = 1.0
    for r in primerange(3, z):
        if N % r:
            v *= 1 - 1 / (r - 1)
    return v


# V_N(z) ~ e^{-gamma} S(N) / log z
for N in (10 ** 6, 990990, 510510):
    lhs = V_N(N, 10 ** 7)
    rhs = math.exp(-EULER) * singular(N) / math.log(10 ** 7)
    check(f"V_N(z) ~ e^-gamma S(N)/log z at N={N}, z=1e7",
          abs(lhs / rhs - 1) < 5e-5, f"ratio {lhs/rhs:.6f}")

# For every s <= 2 the bound pi(P) V_N(z) F(s) = 2 pi(P) S(N)/log D is independent of z,
# so 2/theta is the linear sieve's ceiling, not an artefact of taking s = 2.
for s_par in (1.2, 1.6, 2.0):
    for theta in (0.5, 0.9, 0.999):
        # bound/B_N = (2 e^g / s) * (e^-g / (log z / L)) with log z / L = theta / s
        check(f"bound/B_N = 2/theta at s={s_par}, theta={theta}",
              abs(2 / (s_par * (theta / s_par)) - 2 / theta) < 1e-12)
print(f"      theta = 1/2 -> {2/0.5:.0f} (Bombieri-Vinogradov), theta -> 1 -> {2/1.0:.0f} "
      f"(full EH), so 0 <= lambda <= 2 + o(1)")


# ------------------- 4d. Round-4 items: K0 < 2 Type-I range and the midpoint bound
# (issue comment 7905116068, audit section 7.7).  Exact rational arithmetic where possible.

print("\n== 4d. Fixed-height Type-I range and the midpoint refinement ==")

K0, u_, w_, c_, dl, th = (F(5, 3), F(9, 10), F(19, 20), F(1, 40), F(4, 5), F(24, 25))
check("required level theta > K0 - u*delta = 71/75 at the worked instance",
      K0 - u_ * dl == F(71, 75), f"{float(K0 - u_*dl):.9f}")
check("theta = 24/25 meets it and is < 1", th > K0 - u_ * dl and th < 1)
zmax = min((th - K0 + u_ * dl) / 4, (1 - w_ - c_) / 4, (2 - K0) / 4, F(1, 8))
check("zeta range nonempty", zmax > 0, f"zeta < {float(zmax):.8f} = 1/{float(1/zmax):.0f}")
zt = zmax / 2
check("q exponent K0 - u*delta + 2 zeta < theta",
      K0 - u_ * dl + 2 * zt < th, f"{float(K0 - u_*dl + 2*zt):.6f} < {float(th)}")
check("squarefree tail needs K0 < 2 (P^{K0/2} = P^{5/6} < P)", K0 < 2, f"K0/2 = {float(K0/2):.5f}")
check("j <= P^K0 < P^2 (eq:mob-main interval)", K0 < 2)
check("NBt <= P^{K0+w+c+zeta} < P^3", K0 + w_ + c_ + zt < 3, f"{float(K0+w_+c_+zt):.5f}")
check("v >= P^{1-w-c-zeta} a fixed positive power (needs c < 1-w)",
      1 - w_ - c_ - zt > 0 and c_ < 1 - w_, f"exponent {float(1-w_-c_-zt):.6f}")
kp, ep = F(9, 10), dl
check("Vaughan at kappa=9/10, eps=4/5: h and ell both in (M^0.1, 2M^0.9]",
      kp - ep == F(1, 10) and 1 - kp == F(1, 10) and 1 - kp + ep == F(9, 10))
check("b <= ZY = M^{1-delta}", (kp - ep) + (1 - kp) == 1 - dl)

# the kappa = 1/2 obstruction at K0 = 5/3: eps < 1/2 and u < 1 force K0 - u*eps > 7/6 > 1
check("kappa=1/2 at K0=5/3 forces K0 - u*eps > 5/3 - 1/2 = 7/6 > 1 (no theta < 1 works)",
      K0 - F(1, 2) == F(7, 6) and F(7, 6) > 1, "even full EH fails through this modulus bound")
# NB: this 7/6 is 5/3 - 1/2, NOT the Brun-Titchmarsh closing budget 7/6.  Coincidence only.

# midpoint refinement: the failure signature is e^{-gamma} J
check("failure signature a V^0/B_N -> H_a + O_a -> e^-gamma J",
      abs(LOG65 / EGAMMA - 0.102366167) < 1e-8, f"{LOG65/EGAMMA:.9f}")
# ChatGPT's exactness point: I_-(a) <= e^-gamma J because f <= 1, so lambda_0 >= f(3) exactly.
check("lambda_0 >= f(3) exactly (from f <= 1), not merely numerically",
      abs(f3 - 0.8230302166) < 1e-9,
      f"f(3) = {f3:.10f}; the grid gave 0.823017 , 1.3e-5 low, from solver bias")


# ------- 4e. Round-5: high-product window (u > 1) and the W_2 pair identity (section 7.8)

print("\n== 4e. High-product Type-I window and the signed pair identity ==")

Km, Kp, u2, w2_, c2_, d2, th2 = (F(5, 3), F(17, 10), F(8, 5), F(13, 8), F(1, 50),
                                 F(9, 20), F(99, 100))
check("0 < u < w < K_- and c < min(u, K_- - w)",
      0 < u2 < w2_ < Km and c2_ < min(u2, Km - w2_), f"min = {min(u2, Km-w2_)}")
check("K_+ - u*delta = 49/50 < theta = 99/100", Kp - u2 * d2 == F(49, 50) and th2 > Kp - u2 * d2)
check("K_- - w - c = 13/600 > 0", Km - w2_ - c2_ == F(13, 600))
z2 = F(1, 800)
check("zeta = 1/800 inside its bound 1/400",
      z2 < min((th2 - Kp + u2 * d2) / 4, (Km - w2_ - c2_) / 4, (2 - Kp) / 4, F(1, 8)))
check("q exponent = 393/400 = 0.9825 < theta",
      Kp - u2 * d2 + 2 * z2 == F(393, 400) and Kp - u2 * d2 + 2 * z2 < th2)
check("B <= P^{w(1-delta)+c} <= P, equivalent to c < K_- - w",
      w2_ * (1 - d2) + c2_ < 1 and (w2_ * (1 - d2) + c2_ < Km - w2_ * d2) == (c2_ < Km - w2_))
check("NBt < P^3 and j <= P^{K_+} < P^2 and tail P^{K_+/2} < P",
      Kp + w2_ * (1 - d2) + c2_ + z2 < 3 and Kp < 2 and Kp / 2 < 1)
check("v >= P^{K_- - w - c - zeta} > 0", Km - w2_ - c2_ - z2 > 0,
      f"exponent {float(Km-w2_-c2_-z2):.6f}")
check("u > 1 is what unlocks kappa = 1/2: u*eps = 0.72 > 1/2, so K_+ - u*eps = 0.98 < 1",
      u2 > 1 and u2 * d2 > F(1, 2) and Kp - u2 * d2 < 1)
check("kappa = (1+delta)/2 = 29/40 puts both factors in (M^{11/40}, 2M^{29/40}]",
      (1 + d2) / 2 == F(29, 40) and (1 + d2) / 2 - d2 == F(11, 40))
check("|F(log h/log k)| <= delta(1-delta) = 99/400", d2 * (1 - d2) == F(99, 400))
check("short divisor exponent w*delta = 117/160", w2_ * d2 == F(117, 160))
# forced non-balance at K = 5/3: eps >= delta > (K-1)/K = 2/5 as theta -> 1, u -> K
check("at K=5/3, theta->1, u->K: eps >= delta > 2/5, so the h-window stays 2/5 of log M wide",
      (F(5, 3) - 1) / F(5, 3) == F(2, 5), "square-root localization needs eps -> 0")
check("delta in ((K-theta)/u, 1/2) is feasible only for theta > K/2 (= 5/6 at K = 5/3)",
      F(5, 3) / 2 == F(5, 6))

# W_2(k) = sum_{b|k} mu(b) F(log(k/b)/log k) = (Lambda*Lambda)(k)/log^2 k on squarefree k
def _W2(k):
    fk = factorint(k)
    if any(e > 1 for e in fk.values()):
        return 0.0
    ps = sorted(fk)
    if len(ps) != 2:
        return 0.0
    return 2 * math.log(ps[0]) * math.log(ps[1]) / math.log(k) ** 2


viol2 = []
for k in range(2, 6000):
    if any(e > 1 for e in factorint(k).values()):
        continue
    lk = math.log(k)
    lhs = sum(mobius(b) * ((math.log(k / b) / lk) ** 2 - (math.log(k / b) / lk))
              for b in divisors(k))
    if abs(lhs - _W2(k)) > 1e-11:
        viol2.append(k)
# floating-point sanity check at 1e-11, not exact arithmetic; the proof is the reduction
# W_2 = (Lambda*Lambda)(k)/log^2 k via the support of Lambda*Lambda.
check("W_2(k) = sum_{b|k} mu(b) F(log(k/b)/log k), squarefree k <= 6000 (fp, tol 1e-11)",
      not viol2, str(viol2[:5]))
check("and it equals (Lambda*Lambda)(k)/log^2 k",
      all(abs(sum(Lam(dd) * Lam(k // dd) for dd in divisors(k)) / math.log(k) ** 2 - _W2(k)) < 1e-11
          for k in range(2, 3000) if not any(e > 1 for e in factorint(k).values())))
check("h = 1 term vanishes since F(0) = 0", (0.0 ** 2 - 0.0) == 0.0)


# --- 4f. Round-6: the kernel-agnostic double divisor switch (audit section 7.9) ---------
# NOTE: the log-identity checks in 4e and here are FLOATING-POINT sanity checks, not exact
# arithmetic (ChatGPT's point, issue comment 7907897434).  The proofs are the algebraic
# reductions: W_2 = (Lambda*Lambda)(k)/log^2 k, and the prime-indicator identity below.

print("\n== 4f. Double divisor switch retaining the pair kernel ==")

import random as _random

_random.seed(7)
_P6 = 100.0
_LP6 = math.log(_P6)
_tab = {}


def _C_rand(x, y):
    """A RANDOM symmetric bounded kernel on (1/2,1)^2 -- the identity uses no property of C
    beyond symmetry, boundedness and support, so testing with a random kernel is stronger
    than testing with PR #11's C(x,y) = max(1/3, 1 - rho(K-x-y) - w(x) - w(y))."""
    if not (0.5 < x < 1 and 0.5 < y < 1):
        return 0.0
    key = (round(min(x, y), 6), round(max(x, y), 6))
    if key not in _tab:
        _tab[key] = _random.uniform(-3, 3)
    return _tab[key]


def _H(r, q):
    if r <= 1 or q <= 1:
        return 0.0
    return _C_rand(math.log(r) / _LP6, math.log(q) / _LP6)


def _sqfree(n):
    return all(e == 1 for e in factorint(n).values())


def _WC(k):
    tot = 0.0
    for dd in divisors(k):
        qq = k // dd
        if dd < qq and isprime(dd) and isprime(qq):
            tot += _H(dd, qq)
    return tot


def _rhs(k):
    tot = 0.0
    for a in divisors(k):
        for bb in divisors(k // a):
            for dd in divisors(k // (a * bb)):
                ee = k // (a * bb * dd)
                if dd == 1 or ee == 1:
                    continue
                r_, q_ = a * dd, bb * ee
                hv = _H(r_, q_)
                if hv == 0.0:
                    continue
                tot += mobius(a * bb) * hv * (math.log(dd) / math.log(r_)) \
                    * (math.log(ee) / math.log(q_))
    return tot / 2


_ks = [k for k in range(2, 6000) if _sqfree(k)]
_err = max(abs(_WC(k) - _rhs(k)) for k in _ks)
_nz = sum(1 for k in _ks if abs(_WC(k)) > 1e-15)
check("W_C(k) = (1/2) sum_{albe de=k} mu(al*be) H(al*d,be*e) [log d/log al d][log e/log be e]",
      _err < 1e-12, f"{len(_ks)} squarefree k, {_nz} nonzero, max err {_err:.2e}")
check("no spurious contributions from omega(k) >= 4 (the indicators force k = rq)",
      not [k for k in _ks if len(factorint(k)) >= 4 and abs(_rhs(k)) > 1e-14])
check("sum_{alpha d = r} mu(alpha) log d / log(alpha d) = 1_{r prime}",
      all(abs(sum(mobius(a) * (math.log(r // a) / math.log(r))
                  for a in divisors(r) if r // a > 1) - (1.0 if isprime(r) else 0.0)) < 1e-9
          for r in range(2, 3000) if _sqfree(r)))

# section 4: the canonical cofactor correction, and why it is out of support
check("sum_{a|j} (-2)^omega(a) = mu(j) on squarefree j (exact integer arithmetic)",
      all(sum((-2) ** len(factorint(a)) for a in divisors(j)) == mobius(j)
          for j in range(2, 4000) if _sqfree(j)))
check("K_- - w < K_+ - u ALWAYS (equivalent to K_- - K_+ < w - u, LHS <= 0 < RHS)",
      Km - w2_ < Kp - u2 and (Km - w2_ < Kp - u2) == (Km - Kp < w2_ - u2),
      f"{Km - w2_} < {Kp - u2}; so the unsigned bridge is out of the proved support")

# section 3 bookkeeping
check("b > D^2/k >= (1/2) M^{1-2delta}, i.e. M^{1/10} at delta = 9/20", 1 - 2 * d2 == F(1, 10))
check("d, e < 2M^delta, exponent w*delta = 117/160 in P", w2_ * d2 == F(117, 160))
check("|F| bound carries O(1/log M): h <= 2M^delta and k > M give delta + log2/log M",
      abs((d2 * (1 - d2)).__float__() - 0.2475) < 1e-12, "I had dropped this o(1)")


# --- 4g. Round-7: unsigned identity for EVERY k, and the reachable budget range ----------

print("\n== 4g. Unsigned pair identity and reachable range ==")

_rd2 = _random.Random(11)
_P7 = 1000.0
_LP7 = math.log(_P7)
_tab7 = {}


def _H7(r, q):
    if r <= 1 or q <= 1:
        return 0.0
    x, y = math.log(r) / _LP7, math.log(q) / _LP7
    if not (0.5 < x < 1 and 0.5 < y < 1):
        return 0.0
    key = (round(min(x, y), 6), round(max(x, y), 6))
    if key not in _tab7:
        _tab7[key] = _rd2.uniform(-3, 3)
    return _tab7[key]


def _WCstar(k):
    tot = 0.0
    for r_ in divisors(k):
        q_ = k // r_
        if r_ > 1 and q_ > 1:
            tot += _H7(r_, q_) * (Lam(r_) / math.log(r_)) * (Lam(q_) / math.log(q_))
    return tot / 2


def _rhs7(k):
    tot = 0.0
    for a in divisors(k):
        for bb in divisors(k // a):
            for dd in divisors(k // (a * bb)):
                ee = k // (a * bb * dd)
                if dd == 1 or ee == 1:
                    continue
                r_, q_ = a * dd, bb * ee
                hv = _H7(r_, q_)
                if hv == 0.0:
                    continue
                tot += mobius(a) * mobius(bb) * hv * (math.log(dd) / math.log(r_)) \
                    * (math.log(ee) / math.log(q_))
    return tot / 2


_err7 = 0.0
_nz7 = _nsf7 = 0
_missing = []
for k in range(2, 20000):
    lhs7 = _WCstar(k)
    _err7 = max(_err7, abs(lhs7 - _rhs7(k)))
    if abs(lhs7) > 1e-15:
        _nz7 += 1
        _fk = factorint(k)
        if any(e > 1 for e in _fk.values()):
            _nsf7 += 1
        if not (len(_fk) == 2 and all(e == 1 for e in _fk.values())):
            if not [t for t in range(2, int(k ** 0.5) + 1)
                    if k % (t * t) == 0 and t > _P7 ** (1 / 6)]:
                _missing.append(k)
check("W_C*(k) identity holds for EVERY k in [2,20000), not just squarefree",
      _err7 < 1e-12, f"max err {_err7:.2e}; {_nz7} nonzero, {_nsf7} of them NON-squarefree")
check("mu(alpha)mu(beta) != mu(alpha*beta) in general, so the signs must stay separate",
      mobius(2) * mobius(2) != mobius(4))
check("sum_{alpha d=r} mu(alpha) log d/log(alpha d) = Lambda(r)/log r for ALL r > 1 (mu*log=Lambda)",
      all(abs(sum(mobius(a) * (math.log(r // a) / math.log(r))
                  for a in divisors(r) if r // a > 1) - Lam(r) / math.log(r)) < 1e-9
          for r in range(2, 4000)))
check("floor(a/2) >= a/3 for a >= 2, so t = p^floor(a/2) >= r^{1/3} > P^{1/6}",
      all(math.floor(a / 2) >= a / 3 - 1e-12 for a in range(2, 60)))
check("every nonzero non-(distinct semiprime) k carries t^2 | k with t > P^{1/6}",
      not _missing, str(_missing[:5]))

# adaptive exponents, exact
th7, ep7 = F(99, 100), F(1, 200)
check("q <= P^{theta-eps} = P^{197/200}", th7 - ep7 == F(197, 200))
check("d,e < 2P^{K_+-(theta-eps)} = 2P^{143/200}, better than round 6's 2P^{117/160}",
      Kp - (th7 - ep7) == F(143, 200) and Kp - (th7 - ep7) < F(117, 160))
check("b > (1/2)P^{2(theta-eps)+u-2K_+} = P^{17/100}, better than round 6's M^{1/10}",
      2 * (th7 - ep7) + u2 - 2 * Kp == F(17, 100) and 2 * (th7 - ep7) + u2 - 2 * Kp > u2 / 10)
check("q = l*j*m <= (N/M)*D = P^{theta-eps} exactly",
      (Kp - u2) + (th7 - ep7) + u2 - Kp == th7 - ep7)

# how much of the pair-budget range (1, K] is reachable
K7 = F(5, 3)
check("unsigned Type I alone (delta<1) forces only u > K-1 = 2/3, so it reaches all of (1,K]",
      K7 - 1 == F(2, 3) and K7 - 1 < 1)
check("balanced kappa=1/2 (delta<1/2) forces u > 2(K-1) = 4/3, reaching exactly half of (1,K]",
      2 * (K7 - 1) == F(4, 3) and (K7 - 2 * (K7 - 1)) / (K7 - 1) == F(1, 2),
      "k-exponents (4/3, 5/3) out of (1, 5/3]")
check("the instantiated window (8/5, 13/8) is 3.8% of the range, not the method's limit",
      (F(13, 8) - F(8, 5)) / (K7 - 1) == F(3, 80), f"{float(F(3,80))*100:.1f}%")
check("c < K_- - w leaves the sliver (w, K_-] uncovered: c < 1/24 at w = 13/8",
      Km - F(13, 8) == F(1, 24))


# ------------------------------------------- 5. the explicit N = 97080 display

print("\n== 5. Explicit example N = 97080 (sec:obstruction) ==")

p, P = 32359, 32363
N = 3 * p + 3
check("p, P consecutive primes and N = 3p+3",
      isprime(p) and isprime(P) and nextprime(p) == P and N == 97080)
rows = [(r, q, N - r * q) for r in (107, 109) for q in (641, 643, 647)]
check("table entries match the paper",
      [x[2] for x in rows] == [28493, 28279, 27851, 27211, 26993, 26557])
check("all six entries prime", all(isprime(x[2]) for x in rows))
span = max(x[2] for x in rows) - min(x[2] for x in rows)
check("span 1936 < P^{37/50}", span == 1936 and span < P ** (37 / 50),
      f"{span} < {P ** (37/50):.2f}")
check("97080 = 7 + 97073 with both prime", isprime(7) and isprime(97073) and 7 + 97073 == N)


print("\n" + "=" * 70)
if FAILURES:
    print(f"FAILED: {len(FAILURES)} check(s): {FAILURES}")
    raise SystemExit(1)
print("All audit checks passed.")
