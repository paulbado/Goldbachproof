"""Finite exact coefficient and algebra checks; no asymptotic or Goldbach certificate."""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, log, prod

M=250000
spf=list(range(M+1))
mu=[1]*(M+1)
phi=list(range(M+1))
for p in range(2,M+1):
    if phi[p]==p:
        for j in range(p,M+1,p):
            if spf[j]==j: spf[j]=p
            phi[j]=phi[j]//p*(p-1)
            mu[j]*=-1
        for j in range(p*p,M+1,p*p): mu[j]=0

def factors(n):
    out=[]
    while n>1:
        p=spf[n];out.append(p)
        while n%p==0:n//=p
    return out

def divs(n):
    out=[1]
    for p in factors(n):out += [p*d for d in out]
    return out

# Coefficients of log of each prime in log D * lambda.
# The dictionary indexed by primes is an exact integer log-vector.
def addlog(vec,n,c):
    while n>1:
        p=spf[n];vec[p]+=c;n//=p

def clean(v):return {p:c for p,c in v.items() if c}

def check_coefs(D,t):
    cap=min(D*D,D*t)
    direct={}
    for d in range(1,D+1):
        if not mu[d]:continue
        for e in range(1,D+1):
            if not mu[e]:continue
            m=d//gcd(d,e)*e
            if not D<m<=cap:continue
            v=direct.setdefault(m,defaultdict(int))
            s=mu[d]*mu[e]
            addlog(v,D,s);addlog(v,e,-s)
    count=0
    for m in range(D+1,cap+1):
        if not mu[m]:continue
        v=defaultdict(int);addlog(v,D,mu[m])
        small=[u for u in divs(m) if u*D<m]
        for u in small:
            r=m//u
            if spf[r]==r:addlog(v,r,mu[u])
        for u in small:
            for w in small:
                if gcd(u,w)>1:continue
                s=mu[u]*mu[w]
                addlog(v,D,s);addlog(v,w,s);addlog(v,m,-s)
        assert clean(v)==clean(direct.get(m,{})),(D,m,clean(v),clean(direct.get(m,{})))
        count+=1
    return count

def check_convolution(N,M0):
    # exact f_N=(1/n)*g_N on n<=M0, with local g_N rules.
    def g(n):
        ans=F(1)
        while n>1:
            q=spf[n];e=0
            while n%q==0:n//=q;e+=1
            if N%q==0:
                if e!=1:return F(0)
                ans*=-F(1,q)
            elif e==1:ans*=F(1,q*(q-1))
            elif e==2:ans*=-F(1,q*(q-1))
            else:return F(0)
        return ans
    out=[F(0)]*(M0+1)
    for d in range(1,M0+1):
        gd=g(d)
        if gd:
            for k in range(1,M0//d+1):out[d*k]+=gd/k
    for n in range(1,M0+1):
        assert out[n]==(F(mu[n]**2,phi[n]) if gcd(n,N)==1 else 0)

def profile(N,t):
    J=sum(mu[u]/phi[u]*log(t/u) for u in range(1,t+1) if gcd(N,u)==1)
    S=0.
    for u in range(1,t+1):
        if not mu[u] or gcd(N,u)>1:continue
        for v in range(1,t+1):
            if not mu[v] or gcd(N*u,v)>1:continue
            h=log(t/max(u,v))
            S+=mu[u]*mu[v]/(u*v)*(log(v/max(u,v))*h-h*h/2)
    # exact analytic gcd split, evaluated numerically.
    S2=0.
    for k in range(1,t+1):
        if not mu[k] or gcd(N,k)>1:continue
        j=sum(mu[n]/n*log(t/(k*n)) for n in range(1,t//k+1) if gcd(N*k,n)==1)
        S2-=mu[k]/(2*k*k)*j*j
    assert abs(S-S2)<1e-10,(N,t,S,S2)
    return J+phi[N]/N*S

def check_harmonic_profiles():
    n=0
    for N in [2,6,10,30,42,66,210,2310,30030,6*97,6*997]:
        for t in range(2,101):
            v=profile(N,t);n+=1
            if t==3:assert abs(v-(log(3)-phi[N]/(2*N)*log(3)**2))<1e-10
            if t==5 and N%6==0:assert abs(v-(log(5)-phi[N]/(2*N)*log(5)**2))<1e-10
    return n

def model_sum(N,D,t):
    # deterministic arithmetic comparison, not actual prime counts or rigorous errors
    n=0.
    for m in range(D+1,D*t+1):
        if not mu[m] or gcd(N,m)>1:continue
        s=m/D
        small=[u for u in divs(m) if u*D<m]
        coef=mu[m]
        for u in small:
            r=m//u
            if spf[r]==r:coef+=mu[u]*log(r)/log(D)
        for u in small:
            for v in small:
                if gcd(u,v)==1:coef+=mu[u]*mu[v]*log(v/s)/log(D)
        n+=coef/phi[m]
    return n*log(D)

def check_triple_reduction():
    # Substitute integer values for each formal log prime and log D.
    # All checks are exact integer polynomial evaluations, not float logs.
    checks=0
    for D in range(2,32):
        ld=137
        def L(n):
            a=0
            while n>1:
                q=spf[n];a+=q%23+7;n//=q
            return a
        for m in range(D+1,min(6*D,D**3)+1):
            if not mu[m]:continue
            ds=divs(m)
            low=[d for d in ds if d<=D]
            for s in [1,2,3,4]:
                direct=0;E=0
                for d in ds:
                    for e in ds:
                        g=d//gcd(d,e)*e
                        if d<=D and e<=D:
                            for f in ds:
                                if g//gcd(g,f)*f==m:
                                    direct+=mu[d]*mu[e]*mu[f]*(ld-L(e))*(ld-L(f))**s
                        elif d>D and e>D:
                            val=sum(mu[f]*(ld-L(f))**s for f in ds
                                    if g//gcd(g,f)*f==m)
                            if len(factors(g))>s:assert val==0
                            E+=mu[d]*mu[e]*(ld-L(e))*val
                correction=0
                for u in ds:
                    if u*D<m:
                        q=m//u
                        if spf[q]==q:
                            correction+=mu[u]*(ld**s-(ld-L(q))**s)*L(q)
                rhs=mu[m]*ld**(s+1)+correction+E
                assert direct==rhs,(D,m,s,direct,rhs)
                checks+=1
    return checks

def check_actual_switch():
    # Diagnostic D only; compare exact log-vectors on true prime rows.
    checks=0; rows=0
    ps=[q for q in range(3,501) if spf[q]==q]
    for P in ps:
        if P<7:continue
        D=max(2,isqrt(P))
        for N in [2*P,3*P+3,4*P]:
            if N>4*P:continue
            cap=min(D*D,5*D)
            direct=defaultdict(int);by_m=defaultdict(int)
            for i in ps:
                if i>P:break
                if gcd(i,N)>1:continue
                a=N-i;ds=divs(a);rows+=1
                for m in ds:
                    if D<m<=cap:by_m[m]+=1
                for d in ds:
                    if d>D:continue
                    for e in ds:
                        if e>D:continue
                        m=d//gcd(d,e)*e
                        if D<m<=cap:
                            sg=mu[d]*mu[e]
                            addlog(direct,D,sg);addlog(direct,e,-sg)
            switched=defaultdict(int)
            for m,bm in by_m.items():
                addlog(switched,D,bm*mu[m])
                small=[u for u in divs(m) if u*D<m]
                for u in small:
                    r=m//u
                    if spf[r]==r:addlog(switched,r,bm*mu[u])
                for u in small:
                    for v in small:
                        if gcd(u,v)==1:
                            sg=bm*mu[u]*mu[v]
                            addlog(switched,D,sg);addlog(switched,v,sg)
                            addlog(switched,m,-sg)
            assert clean(direct)==clean(switched),(P,N,D)
            checks+=1
    return checks,rows

if __name__=='__main__':
    n=sum(check_coefs(D,12) for D in range(2,101))
    for D in [101,137,211,337]:n+=check_coefs(D,25)
    print('exact lcm coefficient vectors:',n)
    for N in [2,6,30,42,210,2310,30030]:check_convolution(N,1000)
    print('exact f_N convolution coefficients:',7000)
    print('double integral vs gcd-square profiles:',check_harmonic_profiles())
    for N in [6,30,210]:
        for t in [5,19,50]:
            for D in [100,1000,5000]:
                x=model_sum(N,D,t);a=profile(N,t)
                print('model diagnostic',N,t,D,round(x,7),round(a,7),round(x-a,7))
    print('triple polynomial reductions:',check_triple_reduction())
    print('actual height/switch and prime rows:',check_actual_switch())
    print('PASS; finite diagnostic cutoffs only.')
