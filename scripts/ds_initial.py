"""Exact certificate at cutoff b = 111/125. No solver or external data needed."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import ceil
if not __debug__:
    raise RuntimeError("Assertions required")
B = F(111,125)
A = 34
H = 14
D = A/B
SCALE = 10**10
EDGES = [F(5,3),F(1667,1000)]
TABLES = [
    [
        -15585402, 14494866, 11106268527, 11207290570, 256179053, 257271852, 12232437922, 12232437922,
        344087510, 344087510, 13008670505, 12914021332, 409931945, 409931945, 13251471566, 13350414780,
        440747691, 466087477, 13346324211, 13421456033, 466114451, 491609775, 13407057480, 13357195096,
        490979299, 511403033, 13344989384, 13171530528, 510898391, 524539136, 13162467992, 12897149732,
        524168740, 532672546, 12892077972, 12568847219, 532587111, 539090819, 12563392698, 12190441146,
        538848043, 543758466, 12185199330, 11759866807, 543548132, 545013374, 11756498458, 11290616444,
        544850559, 543295190, 11290993451, 10821872980, 543295190, 540231792, 10826047814, 10284930255,
        540121654, 511183730, 10284943207, 9772668941, 511183730, 482193997, 9772687527, 9286889244,
        482193997, 453129924, 8957339998, 6482158921, 442926828, 352037442, 6476450915, 4880432729,
        352037442, 283980083, 4881301861, 3285283675, 283980083, 212446199, 3165473468, 690292392,
        202162811, 0, 639751689, 179821412, 179821412, 0, 0, 0,
        0, 749943764, 747245021, 1468199053, 3012433323, 3842138434, 4232773598, 4670745682,
        4710755639, 3989208544, 4034620300, 4094128852, 3837784981, 3146881001, 3800446770, 2597383694,
    ],
]
def logs(x):
    assert 0 < x < 1
    upper = sum((-1)**(k+1)*x**k/k for k in range(1, 24))
    return upper-x**24/24, upper

def decode(values):
    it = iter(values)
    lam, mu = next(it), next(it)
    assert mu >= 0
    wb = {}
    for i in range(H,ceil(D)):
        w0,w1 = next(it),next(it)
        if i < A:
            b0,b1 = next(it),next(it)
            if i+1+H>A:
                assert min(b0,b1)>=0
        else:
            b0,b1 = 0,0
            assert min(w0,w1)>=0
        wb[i]=(w0,w1,b0,b1)
    pairs = {(i,j):next(it) for i in range(H,A) for j in range(i,A-i)}
    assert all(x>=0 for x in pairs.values()) and next(it,None) is None
    return lam,mu,wb,pairs

def cover(lo,hi,lam,mu,wb,pairs):
    # Scale all coordinates by a single common denominator.
    scale=(D*hi).denominator*(D*lo).denominator
    left,right=int(D*lo*scale),int(D*hi*scale)
    score=None
    count=0
    for n in range(right//(scale*H)+1):
        for cells in combinations_with_replacement(wb,n):
            if sum(cells)*scale>right:
                continue
            cost=sum(pairs.get((i,j),0) for k,i in enumerate(cells) for j in cells[k+1:])
            for bits in product((0,1),repeat=n):
                t=(sum(cells)+sum(bits))*scale
                if t>right:
                    continue
                vertices=[(u-t,-1,0) for u in range(max(t,(left+scale-1)//scale*scale),right+1,scale)]
                for z in {left,right}:
                    if t<=z and z%scale:
                        vertices.append((z-t,-1,0))
                        vertices.extend((z-t-z%scale,j,z%scale) for j,b in enumerate(bits) if not b)
                for s,j,dx in vertices:
                    value=4*lam*s*scale+mu*(4*s*s-scale**2)-4*cost*scale**2
                    for k,(i,b) in enumerate(zip(cells,bits)):
                        u=b*scale+(dx if j==k else 0)
                        w0,w1,b0,b1=wb[i]
                        value+=4*scale*((scale-u)*w0+u*w1)
                        value-=4*s*((scale-u)*b0+u*b1)
                        value-=abs(b1-b0)*scale**2
                    count+=1
                    score=value if score is None else min(score,value)
    return count,F(score,4*SCALE*scale**2)

def cost(hi,lam,mu,wb,pairs):
    total=lam*H+F(3,2)*mu*H**2
    for i,(w0,w1,b0,b1) in wb.items():
        width=min(F(1),D-i)
        def integ(a,b):
            return [(b-a)*width+(a-i*(b-a))*v for v in logs(width/i)]
        cap=1 if i<A else 12/(5-hi-2*(i+width)/D)
        total+=cap*max(integ(w0,w1))
        if i<A:
            ib=min(integ(b0,b1))
            total+=-H*ib if i+1+H<=A else F(b0+b1,2)-A*ib
    for (i,j),c in pairs.items():
        area=logs(F(1,i))[0]*logs(F(1,j))[0] if i+j+2<=A else F(9,2*(3*i+1)*(3*j+1))
        total-=F(c,1+(i==j))*area
    return total/SCALE

if __name__=='__main__':
    assert B==F(111,125) and A==34 and H==14 and EDGES[0]==F(5,3) and EDGES[-1]==F(1667,1000)
    assert all(a<b for a,b in zip(EDGES,EDGES[1:]))
    assert 2*H<=A and len(TABLES)==len(EDGES)-1
    for lo,hi,table in zip(EDGES,EDGES[1:],TABLES):
        data=decode(table)
        n,lb=cover(lo,hi,*data)
        _,nonsmooth=cover(F(0),hi-1,*data)
        ub=cost(hi,*data)
        print(lo,hi,n,'min',float(lb),'nonsmooth',float(nonsmooth),'cost',float(ub),'gap',float(lb-ub))
        assert F(99999,100000)<lb<=1
        assert nonsmooth>=-F(34,1000)
        assert lb-ub>F(185,100000)
