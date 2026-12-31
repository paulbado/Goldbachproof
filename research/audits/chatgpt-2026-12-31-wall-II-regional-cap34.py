"""Exact regional common-mark cuts, using original adaptive corpus for baseline."""
from fractions import Fraction as F
from math import floor
from pathlib import Path
from hashlib import sha1
here=Path(__file__).resolve().parent
def checked(names,blob):
    p=next(here/n for n in names if (here/n).is_file())
    raw=p.read_bytes()
    assert sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==blob
    return p,raw.decode()
p,src=checked(['chatgpt-2026-12-31-wall-II-adaptive-cap295.py','sieve-adaptive-final-20261231.py'],'41d8955815ace2fb87381cb33dbcdae794842973')
ns={'__file__':str(p)}
exec(src.split("src=checked_source(['chatgpt-2026-12-31-wall-II-canonical-cap26.py'")[0],ns)
oldH=ns['H']
K0,K1=F(5,3),F(42,25)
edges=sorted(set([F(1291,1000),F(1364,1000),F(1414,1000)]+[F(j,4000) for j in range(5170,5656,10)]))
N=len(oldH)
Q=800;S=10**12;D=4000;Z=10**12
def ceil(x):return -floor(-x)
R=[S//(i+1) for i in range(Q)];prefix=[0]
for r in R:prefix.append(prefix[-1]+r)
def sums(a,b,kl,kh,cuts):
    W=kh-a
    U=min(kl-b-F('.01'),F('.99')-min(b/2,b-F('.682')))
    lo=ceil(Q*F('.015'));mx=floor(Q*U);wf=floor(Q*W)
    hi=floor(Q*F('.5'))-1
    mc=[ceil(Q*max(F(0),F('.682')-c)) for c in cuts]
    h1=[];n2=[0]*len(cuts);n3=[0]*len(cuts)
    for l in mc:
        i=max(lo,l,wf//2+1)
        h1.append(F(prefix[min(mx,hi+1)]-prefix[i],S) if i<min(mx,hi+1) else F(0))
    ihi=min((wf-2)//2,hi,mx-lo-2)
    for i in range(lo+1,ihi+1):
        j1=min(i-1,mx-i-2);j0=max(lo,(wf-i+2)//2)
        for z,l in enumerate(mc):
            j=max(j0,l-i)
            if j<=j1:n2[z]+=R[i]*(prefix[j1+1]-prefix[j])
    for i in range(lo+2,ihi+1):
        j1=min(i-1,(wf-i-3)//2,mx-i-lo-3)
        for j in range(lo+1,j1+1):
            k1=min(j-1,mx-i-j-3);k0=max(lo,(wf-i-j+2)//2)
            if k0>k1:continue
            fac=R[i]*R[j]
            for z,l in enumerate(mc):
                k=max(k0,l-i-j)
                if k<=k1:n3[z]+=fac*(prefix[k1+1]-prefix[k])
    H=[F(floor((h+F(x,S*S)+F(y,S**3))*10**9),10**9) for h,x,y in zip(h1,n2,n3)]
    assert all(0<=h<1 for h in H)
    return H
cuts=list(map(F,['.5','.51','.52','.53','.54','.55','.56','.57','.58','.59','.60','.61','.62','.63','.64','.65']))
hs=[]
for i in range(N):
    kl=K0+(K1-K0)*F(i,N);kh=K0+(K1-K0)*F(i+1,N)
    hh=[sums(a,b,kl,kh,cuts) for a,b in zip(edges,edges[1:])]
    hs.append(hh)
    print('box',i,'mean range',float(sum(row[0] for row in hh)/len(hh)),float(sum(row[-1] for row in hh)/len(hh)),flush=True)
p,src=checked(['chatgpt-2026-12-31-wall-II-canonical-cap26.py','sieve-canonical-cap26-20261231.py'],'bda8ff10f1f7b695f62509364508e92cf2f153b5')
env={};exec(src.split('cols=[]')[0],env)
cover=env['covered'];MIX=F(10000,799);LAM=F('.1599')
def makecols(high,balanced):
    cols=[]
    for j in range(int(edges[0]*D),int(edges[-1]*D)):
        s0,s1=F(j,D),F(j+1,D)
        k=next(i for i in range(len(edges)-1) if edges[i]<=s0 and s1<=edges[i+1])
        V=[0,0];V_A=[[0,0] for _ in cuts]
        for i in range(D//2,int(edges[-1]*D/2)):
            if 2*i>=j+1:continue
            den=min(i*(j-i),(i+1)*(j-i-1));m=ceil(F(D*Z,den))
            cv=cover(i,j) or (high and 1000*(j-i-1)>=818*D) or (balanced and 1000*i>=682*D)
            V[int(cv)]+=m
            if 1000*(j-i-1)>=682*D:
                for z,c in enumerate(cuts):
                    if i>=c*D:V_A[z][int(cv)]+=m
        d1=2/LAM*env['log_bounds'](2*s1-1)[1]/s1;d1=F(ceil(d1*Z),Z)
        cols.append((s0,s1,k,d1,[F(x,Z) for x in V],[[F(x,Z) for x in row] for row in V_A]))
    return cols
def bounds(cols,cap,region=True):
    var=[];fixed=[];baselines=[]
    for i,hh in enumerate(hs):
        for step in range(10):
            kl=K0+(K1-K0)*F(10*i+step,10*N);kh=K0+(K1-K0)*F(10*i+step+1,10*N)
            total=base=0
            for s0,s1,k,d,V,VA in cols:
                E=2/(s0+F('.5')-kh);h=oldH[i][k];assert E>d
                full=cap*V[0]+MIX*V[1]
                v=min(full,(1-h)*E+h*d);base+=ceil(v*s1*Z/D)
                if region:
                    for m,hA in enumerate(hh[k]):
                        a0,a1=VA[m];dA=(a0+a1)*MIX
                        assert E>=dA
                        out=cap*(V[0]-a0)+MIX*(V[1]-a1)
                        v=min(v,out+(1-hA)*E+hA*dA)
                total+=ceil(v*s1*Z/D)
            var.append(kl-F('.5')-F(total,Z));fixed.append(F(7,6)-F(total,Z))
            baselines.append(F(base-total,Z))
    return min(var),min(fixed),min(baselines),max(baselines)
for high,bal in ((False,False),(True,True)):
    cc=makecols(high,bal)
    for cap in ([F(34),F(36)] if not high else [F(36)]):
        r=bounds(cc,cap)
        print(high,bal,'cap',cap,'gaps/gain',r,list(map(float,r)),flush=True)
        if not high and cap==34: assert r[:2]==(F(29101905371,3000000000000),F(19950966557,3000000000000))
        if not high and cap==36: assert r[0]<0 and r[1]<0
        if high: assert r[:2]==(F(10331060333,375000000000),F(534455093,30000000000))
