"""K- and s-adaptive exact canonical pair/triple certificate.
Uses previous companion scripts' mass routines, with K bounds and grid replaced.
"""
from fractions import Fraction as F
from math import floor
from pathlib import Path
from hashlib import sha1
here=Path(__file__).resolve().parent
def checked_source(names,blob):
    p=next(here/n for n in names if (here/n).is_file())
    raw=p.read_bytes()
    assert sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==blob
    return raw.decode()
def load(names,blob):
    src=checked_source(names,blob).split('edges=')[0]
    ns={}
    exec(src.replace('Q=4000','Q=2000'),ns)
    return ns
B=load(['chatgpt-2026-12-31-wall-II-dominant-two-largest.py','sieve-dominant-two-largest-20261231.py'],'355e7c0952fccffb2ad8e921976bc9cbb02ec241')
C=load(['chatgpt-2026-12-31-wall-II-dominant-three-largest.py','sieve-dominant-three-largest-20261231.py'],'edb628c6926e30847f05facb4cb665c06182e219')
K0,K1=F(5,3),F(42,25)
edges=sorted(set([F(1291,1000),F(1364,1000),F(1414,1000)]+[F(j,4000) for j in range(5170,5656,10)]))
N=8
H=[]
for i in range(N):
    kl=K0+(K1-K0)*F(i,N);kh=K0+(K1-K0)*F(i+1,N)
    for n in (B,C):n['K0']=kl;n['K1']=kh
    hh=[]
    for a,b in zip(edges,edges[1:]):
        h1=F(0)
        if a>=F('1.364'):
            R=kl-b-F('.01')
            assert 2*F('.182')>kh-a
            h1=B['log_bounds'](R/F('.182'))[0]
        h2=B['mass'](a,b,a>=F('1.364'))[0]
        h3=C['mass'](a,b)[0]
        h=F(floor((h1+h2+h3)*10**9),10**9)
        assert 0<h<1
        hh.append(h)
    H.append(hh)
    print(i,len(hh),'mean H',float(sum(hh)/len(hh)),flush=True)

src=checked_source(['chatgpt-2026-12-31-wall-II-canonical-cap26.py','sieve-canonical-cap26-20261231.py'],'bda8ff10f1f7b695f62509364508e92cf2f153b5').split('n=80;')[0]
for high in (False,True):
    # high=True separately assumes the proposed high-t density extension.
    this=src.replace('return all(A(u,s) for u,s in pts)', 'return all(1000*(s-u)>=818*D for u,s in pts) or all(A(u,s) for u,s in pts)') if high else src
    env={};exec(this,env)
    usecols=[]
    for hh in H:
        usecols.append([(s0,s1,hh[next(i for i,(a,b) in enumerate(zip(edges,edges[1:])) if a<=s0 and s1<=b)],d,c0,c1) for s0,s1,h,d,c0,c1 in env['cols']])
    for cap in ([F(28),F('29.5'),F(30)] if not high else [F(31),F(32)]):
        var=[];fixed=[]
        for i,cc in enumerate(usecols):
            env['cols']=cc
            for j in range(10):
                kl=K0+(K1-K0)*F(10*i+j,10*N);kh=K0+(K1-K0)*F(10*i+j+1,10*N)
                val=env['bound'](kh,cap)
                var.append(kl-F('.5')-val);fixed.append(F(7,6)-val)
        out=min(var),min(fixed)
        print('high t',high,'cap',cap,'var/fixed gap',out,list(map(float,out)),flush=True)
        if not high and cap==28: assert out[1]==F(15301731353,3000000000000)>0
        if not high and cap==F('29.5'): assert out[0]==F(759145529,600000000000)>0
        if not high and cap==30: assert out[0]<0
        if high and cap==31: assert out==(F(1664999983,200000000000),F(3837697309,1500000000000))
        if high and cap==32: assert out[0]<0
