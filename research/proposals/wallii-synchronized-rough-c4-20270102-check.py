"""Finite exact sanity checks; relaxed cuts, never an asymptotic BF certification."""
from math import isqrt
from collections import defaultdict
from itertools import combinations
from fractions import Fraction as F

def primes_up_to(n):
    flags = bytearray(b'\1')*(n+1)
    flags[0:2] = b'\0\0'
    for p in range(2,isqrt(n)+1):
        if flags[p]:
            flags[p*p:n+1:p] = b'\0'*(((n-p*p)//p)+1)
    return flags,[p for p in range(2,n+1) if flags[p]]

def factors(n,primes):
    out=[]
    for p in primes:
        if p*p>n: break
        if n%p==0:
            out.append(p)
            while n%p==0: n//=p
    if n>1: out.append(n)
    return out

def verify_c4(P,N,R,T,dlo,c4):
    # c4=(q1,q2,d1,d2,i11,i12,i21,i22,a)
    q1,q2,d1,d2,i11,i12,i21,i22,a=c4
    assert len({i11,i12,i21,i22})==4
    assert len({q1,q2,d1,d2})==4 # all d are prime in this checker
    assert R<=q1<q2<2*R and q2-q1<=T
    assert i11-i12==2*q1*a and i21-i22==2*q2*a
    assert 0<2*abs(a)*R<=P
    u11,u12,u21,u22=((N-i11)//q1,(N-i12)//q1,(N-i21)//q2,(N-i22)//q2)
    assert (N-i11)%q1==0 and (N-i12)%q1==0 and (N-i21)%q2==0 and (N-i22)%q2==0
    assert u11%d1==0 and u21%d1==0 and u12%d2==0 and u22%d2==0
    assert u12-u11==u22-u21==2*a
    k=(u11-u21)//(d1*d2)
    assert u11-u21==u12-u22==k*d1*d2
    det=(N-i11)*(N-i22)-(N-i12)*(N-i21)
    assert det==2*a*q1*q2*d1*d2*k
    Delta=i11-i12-i21+i22
    assert Delta==2*a*(q1-q2) and 0<abs(Delta)<=F(P*T,R)
    # Actual cofactor bound with individual q denominators (then dyad simplification).
    assert abs(k)*d1*d2 <= F(N*(q2-q1),q1*q2)+F(P,R)
    if F(N*T,R*R)+F(P,R)<d1*d2:
        assert k==0
    return k

def pack_bin(P,N,R,T,dlo,rows):
    remaining=defaultdict(list)
    for q,d,i in rows: remaining[q].append((d,i))
    witness=[]
    def colors(es,q):
        for (d1,i1),(d2,i2) in combinations(es,2):
            if d1==d2: continue # all d prime here; exact proxy for coprimality.
            if d2<d1: d1,d2,i1,i2=d2,d1,i2,i1
            assert (i1-i2)%(2*q)==0
            yield (d1,d2,(i1-i2)//(2*q)),(i1,i2)
    while True:
        seen={}; found=None
        for q in sorted(remaining):
            for color,(i1,i2) in colors(remaining[q],q):
                if color in seen and seen[color][0]!=q:
                    q1,i11,i12=seen[color]
                    d1,d2,a=color
                    found=(q1,q,d1,d2,i11,i12,i1,i2,a)
                    break
                seen[color]=(q,i1,i2)
            if found: break
        if not found: break
        witness.append(found)
        q1,q2,d1,d2,i11,i12,i21,i22,a=found
        remaining[q1].remove((d1,i11)); remaining[q1].remove((d2,i12))
        remaining[q2].remove((d1,i21)); remaining[q2].remove((d2,i22))
    rem=[(q,d,i) for q,es in remaining.items() for d,i in es]
    E=len(rem); Q=sum(bool(es) for es in remaining.values()); D=len({d for q,d,i in rows})
    H=max((sum(1 for dd,ii in es if ii!=i and d==dd) for q,es in remaining.items() for d,i in es), default=0)
    A=2*(P//(2*R)); M=1+P//(2*R*dlo)
    count=0
    for q,es in remaining.items():
        local=defaultdict(int)
        for c,_ in colors(es,q):
            assert c[2]!=0
            local[c]+=1; count+=1
        assert all(v<=M for v in local.values())
    assert 2*count<=D*(D-1)*A*M
    assert E*E<=Q*((1+H)*E+D*(D-1)*A*M)
    assert len({i for q,d,i in rows})==len(rows)
    assert E+4*len(witness)==len(rows)
    ks=[verify_c4(P,N,R,T,dlo,w) for w in witness]
    return witness,ks

def run():
    values=[]
    for P in [200,500,1000,2000,4000]:
        # Small-scale relaxed q lower cut (sqrt(P)) and d cut sqrt(P), huge bins;
        # true N and prime i,q,d and exact divisibilities are retained.
        base=int(P**1.67)
        flags,primes=primes_up_to(max(P,isqrt(base+1000)+1))
        ps=[p for p in primes if 3<=p<=P]
        for N in range((base+1)//2*2,(base+1)//2*2+160,2):
            rows=defaultdict(list)
            for i in ps:
                fs=factors(N-i,primes)
                hs=[q for q in fs if isqrt(P)<q<=P]
                if not hs: continue
                q=min(hs)
                ds=[d for d in fs if 3<=d<=isqrt(P) and d!=q]
                if not ds: continue
                d=min(ds)
                R=1<<(q.bit_length()-1); T=R
                rows[R].append((q,d,i))
            for R,es in rows.items():
                ws,ks=pack_bin(P,N,R,R,3,es)
                values.extend((P,N,w,k) for w,k in zip(ws,ks))
    print('finite actual colored cycles (relaxed filters):',len(values))
    print('nonzero k:',sum(k!=0 for *_,k in values),'rank-one:',sum(k==0 for *_,k in values))
    print('first examples:',values[:3])
    assert values
    P,N=20000,15248880
    w=(3527,3529,7,29,15767,8713,7129,71,1)
    flags,_=primes_up_to(P)
    assert all(flags[x] for x in w[:8])
    assert verify_c4(P,N,2048,2,3,w)==0
    print('explicit relaxed actual rank-one example:',P,N,w)
    theta=F(41,1000); rho=F(2,100); h=F(2,3); beta=F(205,100000); s=F(997,1000); Kmax=F(168,100)
    assert 1+rho-theta/2==F(1999,2000)<1
    assert 1+rho-theta/2-beta/2<1
    assert 1-h+theta==F(1123,3000)
    assert 1-s<2*beta and Kmax+theta-2*s<2*beta

if __name__=='__main__': run()
