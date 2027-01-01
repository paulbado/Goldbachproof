"""Rational lower/upper quadrature for the imaginary full-level angular sieve caps."""
from fractions import Fraction as F
D = 2400
Q = 10**13
h = 93*D//100
cutoff = (F(5,3)-F(1,3000))*D
res = {g:[0,0,0,0] for g in (10,11,12)}
for i in range(D//2,D):
    for j in range(i,D):
        if i+j > cutoff:
            break
        w0 = min(i,h)+min(j,h)-h
        w1 = min(i+1,h)+min(j+1,h)-h
        for g in res:
            if 16*w1 > (g-1)*D and 16*w0 <= g*D:
                res[g][1] += (8*Q+i*D-1)//(i*D)
                res[g][3] += (8*D*Q+i*j*j-1)//(i*j*j)
            if j>i and i+j+2<=cutoff and 16*w0>(g-1)*D and 16*w1<=g*D:
                res[g][0] += 8*Q//((i+1)*D)
                res[g][2] += 8*D*Q//((i+1)*(j+1)**2)
assert res == {
    10:[1815432946530,1859241054459,2351011443810,2412471492401],
    11:[1437007376384,1472739435863,1802547199480,1850489013787],
    12:[677334021342,704674972835,859668186291,894967512402],
}
tot = [F(sum(v[k] for v in res.values()),Q) for k in range(4)]
assert tot[0]/F('1.624')**2>F('.149')
assert tot[0]*F('3.3996')/8>F('.16699')
assert tot[2]*F('3.3996')/8>F('.21303')
assert F('3.033254')*tot[0]/8>F('.149')
assert F('2.377711')*tot[2]/8>F('.149')
print(res, [float(x) for x in tot])
print("Exact checks passed.")
