# independent float re-implementation of the 10d5a5e hybrid certificate (J=3,4, all)
from math import log
import numpy as np
K = 1.667
def u_of(t): return 2/7*(max((14-K-10*t)/14, 1-K/6-t/2)-.0005)
def pen_int(l, r, E, z, w):
    xs = np.linspace(l, r, 801)
    return np.trapezoid(2*(1-xs/w)/(xs*np.minimum(E-xs, 3*z)), xs)
tot = {3: 0.0, 4: 0.0, 'all': 0.0}; cells = {3: 0, 4: 0}
for i in range(480):
    a = .5001+.0005*i; b = a+.0005
    ks = {}
    for k in range(2, 12):
        mu = (k-(k+1)*b)/(k-1)-.001; nu = a/k-.001
        if mu > 0 and nu > 0: ks[k] = (mu, nu)
    for l in range(180):
        v = .0751+.00125*l; V = v+.00125
        if v <= u_of(a): continue
        z = V+.0001
        Dk = {}; ck = {}
        for k, (mu, nu) in ks.items():
            if V < max(mu, nu):
                D = mu+nu-V
                if D <= 0: continue
                Dk[k] = D
                caps = []
                if V < nu: caps += [mu, nu-V]
                if V < mu: caps += [nu, mu-V]
                caps = [c for c in caps if c > 0]
                if caps: ck[k] = min(max(caps), D)-.0001
        if not Dk: continue
        D = max(Dk.values())
        if D <= 2*z: continue
        L0 = 2*log(D/z-1)/D
        contrib = (b-a)*log(V/v)
        tot['all'] += contrib*L0
        maxcap = max(ck.values()) if ck else 0
        for J in (3, 4):
            best = -1e9
            for wi in range(72):
                w = .20+.005*wi
                if not (z < w < maxcap): continue
                eta = J-(1-v)/w
                if eta <= 0: continue
                # pieces: E(x)=max D_k over k with c_k >= x
                bps = sorted({z, w} | {c for c in ck.values() if z < c < w})
                pen = 0.0; ok = True
                for n in range(len(bps)-1):
                    lft, rgt = bps[n], bps[n+1]
                    Es = [Dk[k] for k in ck if ck[k] >= rgt]
                    if not Es: ok = False; break
                    E = max(Es)
                    if E-rgt <= 0: ok = False; break
                    pen += pen_int(lft, rgt, E, z, w)
                if not ok: continue
                best = max(best, L0-pen/eta)
            if best > 0:
                tot[J] += contrib*best; cells[J] += 1
print(tot, cells)
