"""Finite tests using actual primes and smooth complements, not proof of asymptotics."""
import cmath, math, random
def primes(n):
    s=bytearray(b'\1')*(n+1); s[:2]=b'\0\0'
    for i in range(2,math.isqrt(n)+1):
        if s[i]: s[i*i::i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if s[i]]
def smooth(n,P,ps):
    for p in ps:
        if p>=P or p*p>n: break
        while n%p==0: n//=p
    return n<P
def trial(P,E,ps,fft=False):
    H=max(E)-min(E)
    assert H<=P and all(N%2==0 for N in E)
    J=list(range(min(E)-P,max(E)-2,2)); M=len(J)
    assert M==(H+P-1)//2
    S={n for n in J if smooth(n,P,ps)}
    X=J[-1]; Y=J[0]
    kappa=M*math.log(Y)/(M*(math.log(P)+5)+1.01624*(P+math.sqrt(X)*math.log2(X)))
    assert kappa*len(S)<=M+1e-8
    ev=[N//2%M for N in E]; ip=[(i-1)//2%M for i in ps if 2<i<=P]
    assert len(set(ev))==len(ev) and len(set(ip))==len(ip)
    r=[0]*M; mask={((n+1)//2)%M for n in S}
    assert len(mask)==len(S)
    for e in ev:
        for i in ip: r[(e-i)%M]+=1
    h=len(ev); m=len(ip); total=h*m
    assert sum(r)==total
    sm=sum(r[b] for b in mask)
    actual=sum(smooth(N-i,P,ps) for i in ps if 2<i<=P for N in E)
    assert actual==sm
    energy=M*sum(v*v for v in r)
    assert sm*sm<=len(S)*sum(v*v for v in r)
    assert kappa*sm*sm<=energy+1e-6
    if fft:
        Eh=[sum(cmath.exp(2j*math.pi*k*e/M) for e in ev) for k in range(M)]
        Ih=[sum(cmath.exp(2j*math.pi*k*i/M) for i in ip) for k in range(M)]
        nonzero=sum(abs(Eh[k])**2*abs(Ih[k])**2 for k in range(1,M))
        assert math.isclose(nonzero,energy-total*total,rel_tol=1e-7,abs_tol=1e-5)
        rho=max(abs(z) for z in Eh[1:])/h
        assert (sm/total)**2*kappa<=1+rho*rho*(M/m-1)+1e-7
    return len(S)/M,sm/total,kappa
def main():
    rng=random.Random(20270102); results=[]
    for P in [31,61,127,251,509,1009,2003,4001,8191,16381]:
        ps=primes(P); assert ps[-1]==P
        lo=2*math.ceil(P**(5/3)/2); hi=2*math.floor(P**(42/25)/2)
        maxsteps=min(P//2,(hi-lo)//2)
        for j in range(12):
            start=lo+2*rng.randrange(1+(hi-lo)//2-maxsteps)
            E=sorted(rng.sample(range(start,start+2*maxsteps+1,2),min(2+j,maxsteps+1)))
            results.append(trial(P,E,ps,fft=(P<=251)))
    L=100
    r=(1.01624/.49)*(1+(42/25)/math.log(2)*L*math.exp(-4*L/25))
    assert r<3
    assert ((5/3)*L-1)/(L+8)>=1.5
    assert .2727+1218*math.exp(-L/6)/math.sqrt(L)+(3*1.01624/math.log(2))*math.exp(-L/3)/math.sqrt(L)<1
    assert .75-1.25506*.5*L/(L-math.log(2))>.117
    print("PASS",len(results),"actual smooth-complement clusters; 48 direct DFT comparisons")
    print("sample smooth-support maximum",max(a for a,b,c in results))
    print("sample smooth-pair maximum",max(b for a,b,c in results))
    print("sample kappa range",min(c for a,b,c in results),max(c for a,b,c in results))
    print("PASS endpoint ratios at L=100 (analytic monotonicity in proof)")
if __name__=="__main__": main()
