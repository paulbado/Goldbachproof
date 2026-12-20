"""Pointwise comparisons on Wall II. Run from the repository root with Python 3."""
from contextlib import redirect_stdout
from io import StringIO

if not __debug__:
    raise RuntimeError("Enable assertions")

with redirect_stdout(StringIO()):
    from residual_band_20261220 import (
        Q, U, PU, prefix, K0, tau, cuts, gains, level, prior, logpair,
        lo, C, fmt
    )

# Fixed right-closed cells for the exponent of the prime modulus.
profiles = {
    "contained": [93, 89, 85, 81, 77, 74, 74, 74, 74, 74],
    "wider": [94, 90, 86, 83, 79, 76, 73, 70, 67, 64],
}
edge = Q(2,3)
bridge = Q(19,125)   # .152
pts = {Q(1000,b) for row in profiles.values() for b in row} | {1/bridge,Q(25,2)}
assert max(pts)<16
# Same directed recurrences as in the previous count checker, with a longer
# interval and only the contributions through multiplicity four.


def lower_counts():
    g=18000
    n=16*g
    old=[0]*g+[C]*(n+1-g)
    data={y:[Q(0),Q(1)] for y in pts}
    for j in range(2,5):
        new=[0]*(n+1)
        for i in range(j*g+1,n+1):
            r=i-g
            new[i]=new[i-1]+old[r-1]//r
        old=new
        for y in pts:
            data[y].append(Q(old[g*y.numerator//y.denominator],C))
    return data


data=lower_counts()
assert data[Q(500,37)]==lo[:5]
H2=logpair(1/bridge-1)[0]
assert data[1/bridge][2] <= H2
assert (14-K0-10*Q(3,5))/14<3*bridge
assert (22-3*K0-12*Q(25,39))/22<3*bridge
for j in range(2,5):
    bridge_ref=H2+sum(data[1/bridge][3:j+1])
    print("Bridge through",j,"reference lower",fmt(bridge_ref/15,False))


def bound(k,row):
    ans=Q(0)
    for i,b in enumerate(row):
        left=Q(20+i,30)
        right=min(Q(21+i,30),1-tau)
        y=Q(1000,b)
        ans-=(right-left)*sum(data[y])
        width=Q(0)
        for u,v,line in zip(cuts,cuts[1:],gains):
            l,r=max(left,k*u),min(right,k*v)
            if r<=l:
                continue
            width+=r-l
            a1,a2=y*level(k,l,line),y*level(k,r,line)
            assert 1<=a2<a1<=10
            slope=Q(1,2)-Q(line[1],line[2])
            ans+=(prefix(U,PU,a1)-prefix(U,PU,a2))/slope
        assert width==right-left
    return ans


def show(q):
    i=(q.numerator*10**9)//q.denominator
    return f"{'-' if i<0 else ''}{abs(i)//10**9}.{abs(i)%10**9:09d}"


def certify(row,grid=3000):
    out={}
    for i in range(5*grid//3,2*grid):
        kl,kr=Q(i,grid),Q(i+1,grid)
        out[kl]=prior(kl)-bound(kr,row)
    for t in [K0,Q('1.71'),Q('1.76'),Q('1.8')]:
        val,k=min((v,k) for k,v in out.items() if k>=t)
        print('K >=',t,'worst left',k,'lower',show(val))
    return out


for name,row in profiles.items():
    print(name)
    out=certify(row)
    floor=min(out.values())
    print("two-factor addition",show(floor+H2/15))
    print("four-factor addition",show(floor+(H2+sum(data[1/bridge][3:]))/15))


    if name=="contained":
        assert floor>Q("-.03281")
        assert min(v for k,v in out.items() if k>=Q("1.76"))>Q(".00158")
        assert floor+H2/15>Q(".08179")
        assert floor+(H2+sum(data[1/bridge][3:]))/15>Q(".14651")
    else:
        assert floor>Q("-.02315")
        assert min(v for k,v in out.items() if k>=Q("1.71"))>Q(".00207")
        assert floor+H2/15>Q(".09145")

# A single fixed cutoff throughout. Use the earlier upper density on
# [5/8,2/3] evaluated at K0 since it is increasing in K.
def simple(b,grid=3000):
    y=Q(1000,b)
    a=Q(5,8)
    t=Q(25,39)
    lowcap=Q(28,10)*logpair((14-K0-10*a)/(14-K0-10*t))[0]
    lowcap+=Q(260,78)*logpair((130-15*K0-78*t)/(130-15*K0-78*edge))[0]
    row=[b]*10
    worst=[]
    for i in range(5*grid//3,2*grid):
        kl,kr=Q(i,grid),Q(i+1,grid)
        r=y*(6-kr-3*a)/6
        l=y*(6-kr-3*edge)/6
        assert 1<=l<r<=10
        extra=lowcap+(edge-a)*(sum(data[y])-1)-2*(prefix(U,PU,r)-prefix(U,PU,l))
        worst.append((prior(kl)-bound(kr,row)+extra,kl))
    v,k=min(worst)
    print("Simple",b,k,show(v))
    return v


assert simple(74)>Q(".09077")
assert simple(80)>Q(".08293")
assert (Q(".09077")-Q(".0783"))*360 > 2*Q("2.2")
assert (Q(".08293")-Q(".0783"))*960 > 2*Q("2.2")
