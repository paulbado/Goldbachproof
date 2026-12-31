"""Claude Code independent checks for the 31 Dec sprint geometry/interface notes.

Written from scratch (does not import the ChatGPT companions). Exact integer /
Fraction arithmetic only, plus one small brute-force search for the blow-up.
Run: python3 -I check_geometry.py
"""
from fractions import Fraction as F
from math import gcd, isqrt, prod, log
from itertools import combinations


def is_prime(n):
    if n < 2:
        return False
    for d in (2, 3, 5, 7, 11, 13):
        if n % d == 0:
            return n == d
    # deterministic Miller-Rabin for n < 3.3e24
    dd, s = n - 1, 0
    while dd % 2 == 0:
        dd //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        x = pow(a, dd, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def trial_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


# ---------------------------------------------------------------- 1. C6 witness
print("== 1. genuine C6 (364a17c, addendum 6d06db4)")
N = 1_559_234_502_622
rows = [(14029, 1058507, 105, 6058807), (10301, 1058507, 143, 8175821),
        (10301, 1441579, 105, 15448327), (9923, 1441579, 109, 12565169),
        (9923, 1277501, 123, 7484593), (14029, 1277501, 87, 15149599)]
Qs = sorted({r[0] for r in rows})
Rs = sorted({r[1] for r in rows})
for P in (20_000_000, 20_000_003):
    if P == 20_000_003:
        assert trial_prime(P)
    # K in (5/3, 1.68): P^5 < N^3 and N^25 < P^42
    assert P**5 < N**3 and N**25 < P**42
    for q, r, v, ell in rows:
        assert trial_prime(q) and trial_prime(r) and trial_prime(ell)
        assert q * r * v == N - ell and 3 <= ell <= P
        assert q * q > P and r * r > P
        # Dhi: 1.346 <= s <= 1.414, t >= 2s - 1.99
        assert P**673 <= (q * r)**500 <= P**707
        assert (q * q * r)**100 <= P**199
        # one dyad
        assert 8192 <= q < 16384 and 1048576 <= r < 2097152
    # induced: of the 9 pairs, exactly the 6 listed have N mod qr <= P
    present = {(q, r) for q, r, _, _ in rows}
    for q in Qs:
        for r in Rs:
            res = N % (q * r)
            if (q, r) in present:
                assert res <= P
            else:
                assert res > P, (q, r, res)
    M = min(q * r for q, r, _, _ in rows)
    assert 2 * N * P < M * M          # uniform C4 bound < 1
    c4 = F(2 * N * P, M * M)
    print(f"  P={P}: all row/dyad/strip/chord checks pass; 2NP/M^2 = {float(c4):.4f}")
A = prod(r[2] for r in rows[0::2])
B = prod(r[2] for r in rows[1::2])
assert (A, B, A - B, gcd(A, B)) == (1356075, 1356069, 6, 3)
D = prod(Qs) * prod(Rs)
assert D * A == prod(N - r[3] for r in rows[0::2])
assert D * B == prod(N - r[3] for r in rows[1::2])
jb = F(3 * 20_000_000 * N**2, D)
Mmin = min(q * r for q, r, _, _ in rows)
jb_crude = F(3 * 20_000_000 * N**2, Mmin**3)
print(f"  A={A}, B={B}, gcd=3, j=3 bound with D: {float(jb):.2f}; with min(qr)^3 (note's 112.53): {float(jb_crude):.2f}")
assert 52 < jb < 53 and 112 < jb_crude < 113 and 6 < jb

# ------------------------------------------------- 2. radius-7 / gcd exponents
print("== 2. gcd criterion exponents in D (s>=1.58, K<=1.68)")
Kmax, s0 = F(42, 25), F(79, 50)
ex = {j: 1 - Kmax + j * (Kmax - s0) for j in range(2, 8)}
assert ex[6] == F(-2, 25) and ex[7] == F(1, 50)
assert max(ex[j] for j in range(2, 7)) == F(-2, 25)
# 7 P^.02 < P^.03 for P >= 7^101 ; 6 P^-.08 < 1 for P >= 6^13
assert F(1, 100) * 101 > 1 and F(2, 25) * 13 > 1
# radius-7 edge-count exponent
e7 = F(7, 2500) + F(74, 75)
print(f"  j<=6 max exponent {ex[6]}, j=7 exponent {ex[7]}, root-marked count exponent {float(e7):.6f}")
assert e7 < 1 and e7 + F(9, 1000) < 1
# balanced radius-6 exponent
e6 = F(3, 1000) + F(74, 75)
assert e6 < F(99, 100)

# -------------------------------------------- 3. frustration packing (d393ba0)
print("== 3. radius-26 expansion exponent (d393ba0)")
eps = F(1, 10000)
W = F(5, 3) - F(41, 25)
assert W == F(2, 75)
start = 1 - eps - F(41, 25)                  # Y_1 >= .5 P^(1-eps-1.64)
growth = W - 5 * eps
assert growth < 1 - F(19, 20) - 2 * eps and growth < 1 - F(4, 5) - 2 * eps
final = start + 25 * growth
assert final == F(211, 15000)
# fundamental cycle length at radius 26 is <= 52; potentials <= P^(26/10)
assert 2 * 26 == 52 and F(26, 10) * F(1, 52000) == eps / 2
# D_C per cycle: 2(K-1) >= 2j/40 for all j <= 26 and K >= 5/3
assert all(2 * (F(5, 3) - 1) > F(2 * j, 40) for j in range(7, 27))
assert F(1, 4) * F(1, 10) == F(1, 40)
print(f"  exponent {final} = {float(final):.6f} > 0; valuation margin (2/3)/26 - 1/40 = {F(2,3)/26 - F(1,40)}")


# ---------------------------------- 4. abstract blow-up: deletion fraction 1/6
print("== 4. C6 blow-up: min balancing deletion (brute force m=1,2)")
labels = [105, 143, 105, 109, 123, 87]        # base edge i joins fibre i, i+1


def blowup(m):
    E = []
    for i in range(6):
        for a in range(m):
            for b in range(m):
                E.append(((i, a), ((i + 1) % 6, b), labels[i]))
    return E


def balanced(E):
    # parity side: even fibres are 'q', odd fibres 'r'; edge gain v = a_q * b_r
    adj = {}
    for x, y, v in E:
        adj.setdefault(x, []).append((y, v))
        adj.setdefault(y, []).append((x, v))
    pot = {}
    for root in adj:
        if root in pot:
            continue
        pot[root] = F(1)
        st = [root]
        while st:
            x = st.pop()
            for y, v in adj[x]:
                want = F(v) / pot[x]
                if y in pot:
                    if pot[y] != want:
                        return False
                else:
                    pot[y] = want
                    st.append(y)
    return True


for m in (1, 2):
    E = blowup(m)
    assert not balanced(E)
    best = None
    for k in range(0, m * m + 1):
        ok = any(balanced([e for i, e in enumerate(E) if i not in set(S)])
                 for S in combinations(range(len(E)), k))
        if ok:
            best = k
            break
    assert best == m * m
    print(f"  m={m}: {len(E)} edges, minimum deletion {best} = 1/6 of edges")
print("  (C4 balance in the blow-up holds by projection; not brute-forced)")

# ------------------------------------------- 5. cycle spanner (0d9e9e3)
print("== 5. asymmetric Moore bound and PD constants (0d9e9e3)")
span = F(41, 50) + F(2, 15)
assert span == F(143, 150)
assert (2 ** 7) < 3 ** 6                      # 2^(7/6) < 3
assert 8 * (4 + 3) == 56
lam_lo, lam_hi = F(2, 3), F(7, 10)
assert lam_lo < log(2) < lam_hi
p1 = lam_lo - lam_hi**2 / 2
assert p1 == F(253, 600)
assert F(3, 10) * p1 == F(253, 2000) > F(1, 8)
assert lam_hi + lam_hi**2 == F(119, 100)
assert F(1, 8) / 11 == F(1, 88)
dmass = F(6, 100) * F(11, 100) * 3 / F(8, 10)
assert dmass == F(99, 4000)
assert F(11, 20) * dmass == F(1089, 80000)
print(f"  span exponent {span}, D mass {dmass}, Var>={F(253,2000)}, cov>={F(1,88)}")

# genuine 4-cycle, P = 1000003
P = 1000003
N4 = 10119771550
q4, r4 = (28097, 28099), (120047, 120049)
ells = (889873, 721291, 169591, 997)
k = 0
for q in q4:
    for r in r4:
        assert is_prime(q) and is_prime(r) and is_prime(ells[k]) and ells[k] <= P
        assert (N4 - ells[k]) == 3 * q * r
        k += 1
print("  genuine 4-cycle at P=1000003 verified (all v=3)")

# ------------------------------------------- 6. marked C4 spanner (370b81a)
print("== 6. marked C4 core (370b81a)")
worst = F(0)
for j in range(11):
    a = F(1291, 1000) + F(5, 1000) * j
    b0 = max(F(6, 1000), F(1342, 1000) - a)
    b1 = b0 + F(4, 1000)
    assert a + b0 >= F(1342, 1000)
    assert 1 + Kmax - 2 * (a + b0) <= F(-4, 1000)
    worst = max(worst, a + F(5, 1000) - F(3625, 10000) + b1)
assert worst == F(1987, 2000)
assert 1 + Kmax - 2 * F(1346, 1000) == F(-12, 1000)
assert 2 + 2 * 2 ** 0.5 < 5
area_lo = (F(121, 1000)**2 - F(66, 1000)**2) / 2
area_hi = (F(144, 1000)**2 - F(76, 1000)**2) / 2
assert area_lo == F(2057, 400000) and area_hi == F(748, 100000)
mk = area_lo * 3 / F(621, 1000) * F(4, 1000) / F(55, 1000)
assert mk == F(187, 103500)
assert area_hi * 3 / F(644, 1000) > F(348, 10000)
lam = log(9 / 7)
assert 0.25 < lam < 0.26 and 1 - 0.25 + 0.26**2 / 2 < 0.79
# genuine Dhi C4
P = 1000003
N5 = 10232359924
qq, rr = (3011, 2657), (45307, 75511)
ell5, v5 = (906649, 996979, 509, 90847), (75, 45, 85, 51)
k = 0
for q in qq:
    for r in rr:
        assert is_prime(q) and is_prime(r) and is_prime(ell5[k])
        assert q * r * v5[k] == N5 - ell5[k]
        assert P**673 <= (q * r)**500 <= P**707
        k += 1
assert v5[0] * v5[3] == v5[1] * v5[2] == 3825
print(f"  worst core exponent {worst}; Dlo mark mass {mk}; Dhi C4 at P=1000003 verified (3825)")

# ------------------------------------------- 7. PD split-anchor (1b7ebb8)
print("== 7. PD split anchor (1b7ebb8)")
lo, hi = F(5, 3), F(42, 25)
C_lo, C_hi = lo - F(65, 100), hi - F(55, 100)
assert C_lo > 1 and C_hi - 1 == F(13, 100)
# case (ii) sum density (1/W) log(2W-1) <= 2(W-1) on (1, C_hi]
for i in range(1, 1001):
    Wv = 1 + (float(C_hi) - 1) * i / 1000
    assert log(2 * Wv - 1) / Wv <= 2 * (Wv - 1) + 1e-15
sd = 1 + 2 * (C_hi - 1)
assert sd == F(126, 100)
split_len = 1 - hi / 2
assert split_len == F(16, 100)
pair_abs = sd / split_len
assert pair_abs == F(63, 8)
relcap = F(11, 20) * F(21, 4) + F(9, 20) * max(13, F(13, 2) + pair_abs * (hi / 2)**2)
assert relcap == F(699, 80) < F(10000, 799)
prod_cap = F(11, 20) * F(35, 16) + F(9, 20) * (2 + sd)
assert prod_cap == F(21361, 8000)
single_band = F(11, 20) + F(9, 20) * (F(15, 2) + pair_abs * (hi - F(155, 100)))
assert single_band < F(40, 9) and F(40, 9) <= 2 / (1 - F(55, 100))
assert 12 / (5 - hi - 1) > F(36, 7) and F(36, 7) > F(40, 9)
# positive sub-threshold events
assert hi - F(57, 100) - F(62, 100) == F(49, 100)    # remainder < .5: no second high stick part
assert lo - 1 > F(666, 1000)
ev = F(9, 20) * F(8, 10) * F(2, 33)
ev2 = F(9, 20) * F(1, 10) * F(11, 666)
assert ev == F(6, 275) and ev2 == F(33, 44400) > F(74, 100000)
assert log(33 / 31) > 2 / 33 and log(666 / 655) > 11 / 666
print(f"  pair cap {relcap}, product cap {prod_cap}, events >= {ev} (all) and {ev2} (I slab)")

# ------------------------------------------- 8. referee numbers
print("== 8. referee constants")
assert F(7499799, 837500) > F(895, 100) and F(1119, 140) > F(799, 100)
assert min(F(7499799, 837500), F(1119, 140)) > F(21361, 8000)
print("  slab minima 8.955 / 7.993 exceed split-anchor product cap 2.670")
print("ALL CHECKS PASSED")
