#!/usr/bin/env python3
"""Certified signed corner functional and sharp K0 marginal envelope."""
from fractions import Fraction as F
from math import factorial, comb
import importlib.util
from pathlib import Path
from functools import lru_cache
from collections import Counter
spec=importlib.util.spec_from_file_location('a05',Path(__file__).with_name('arith05-corner-moment-transport-20270101.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
@lru_cache(None)
def parts(k,d,minv=0):
 if d==0:return ((),) if k==0 else ()
 if k<d*minv:return ()
 return tuple((h,)+v for h in range(minv,k//d+1) for v in parts(k-h,d-1,h))
def polyconv(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def multiplicity(a):
 x=factorial(len(a))
 for c in Counter(a).values():x//=factorial(c)
 return x
@lru_cache(None)
def cone_poly(exps,typ):
 d=len(exps); dp=[[1]]
 for b in exps:
  if typ=='x':
   g=[0]*b+[factorial(b)]
   h=[factorial(j)*comb(b,j) for j in range(b+1)]
  else:
   g=[(-1)**j*factorial(j)*comb(b,j) for j in range(b+1)]
   h=[0]*b+[(-1)**b*factorial(b)]
  ndp=[[0]*(len(dp[0])+b) for _ in range(len(dp)+1)]
  for s,v in enumerate(dp):
   for sh,p in [(0,g),(1,[-x for x in h])]:
    for j,z in enumerate(polyconv(v,p)):ndp[s+sh][j]+=z
  dp=ndp
 return dp
@lru_cache(None)
def integ(exps,a,typ='x'):
 d=len(exps)
 if a<=0:return F(0)
 if a>=d:return F(1,prod([r+1 for r in exps]))
 val=F(0)
 for s,v in enumerate(cone_poly(exps,typ)):
  b=a-s
  if b<=0:break
  val+=sum(F(co,factorial(d+j))*b**(d+j) for j,co in enumerate(v) if co)
 assert 0<=val<=F(1,prod([r+1 for r in exps])),(exps,a,typ,val)
 return val
def prod(L):
 v=1
 for x in L:v*=x
 return v
def cap(t,kind):
 if kind=='MV':return 2/(1-t)
 if kind=='IW':return min(2/(1-t),8/(6-7*t)) if t<=F('.66') else 2/(1-t)
 if kind=='PO':return min(2/(1-t),2/(2-F('2.5')*t)) if t<=F('.79') else 2/(1-t)
@lru_cache(None)
def upper_err(exps,c,kind,typ):
 d=len(exps);a=d-F(1,2)/c;lo=F(1,2);tot=F(0);mass=integ(exps,a,typ)
 while lo<d*c:
  hi=min(d*c,lo+F('.025'))
  upmass=integ(exps,d-hi/c,typ)
  tot+=(mass-upmass)*(cap(hi,kind)-1)
  lo=hi;mass=upmass
 return tot
@lru_cache(None)
def moment_bounds(c,n,kind):
 M=[F(1)]; lo=[F(1)]; hi=[F(1)]
 for k in range(1,n+1):
  M.append(sum(comb(k-1,j-1)*M[k-j]/j for j in range(1,k+1)))
  em=ep=F(0)
  for d in range(1,k+1):
   if 2*d*c<=1:continue
   for rr in parts(k,d,1):
    multiplic=factorial(k)*multiplicity(rr)//(factorial(d)*prod(map(factorial,rr)))
    r=tuple(x-1 for x in rr)
    em+=multiplic*integ(r,d-F(1,2)/c,'y')
    ep+=multiplic*upper_err(r,c,kind,'y')
  lo.append((M[k]-em)/3**k);hi.append((M[k]+ep)/3**k)
 return lo,hi
@lru_cache(None)
def difco(d,b,n):
 if sum(b)+d>n:return ()
 p=[F(1)]
 for j in b:
  p=polyconv(p,[F(0)]*(j+1)+[F((-1)**j*comb(r-1,j),factorial(r)) for r in range(j+1,n-d+2)])
 return tuple(F(p[k] if k<len(p) else 0)*factorial(k)/3**k for k in range(n+1))
def lb_shift(c,Q,kind):
 n=len(Q)-1;M=[F(1)]
 for k in range(1,n+1):M.append(sum(comb(k-1,j-1)*M[k-j]/j for j in range(1,k+1)))
 ref=sum(q*z/3**k for k,(q,z) in enumerate(zip(Q,M)))
 E=F(0)
 for d in range(1,n+1):
  if 2*d*c<=1:continue
  for k in range(n-d+1):
   for bb in parts(k,d):
    coef=sum(a*b for a,b in zip(Q,difco(d,bb,n)))/factorial(d)*multiplicity(bb)
    if coef>=0:E+=coef*integ(bb,d-F(1,2)/c,'x')
    else:E-=coef*upper_err(bb,c,kind,'x')
 return ref-E

# exact K0 reference conditional G nondecreasing and constant at/above a0
GM=6-m.K0
def gam_br(l,r):return m.scale(F(12,GM),m.add(m.logbr(r/l),m.logbr((GM-3*l)/(GM-3*r))))
def ref0(ws,g):
 m0=m.nu_br(0,m.u);m1=gam_br(m.z,1)
 # both endpoint weights: first negative, second positive, use signed interval multiply automatically
 tot=m.add(m.scale(m.gv(ws,g,m.u),(m.b-m0[1],m.b-m0[0])),
           m.scale(m.gv(ws,g,m.a0),(1-m.b-m1[1],1-m.b-m1[0])))
 for w0,w1 in zip(ws,ws[1:]):
    l=max(F(0),w0);r=min(m.u,w1)
    if r>l:
        A,B=m.coeff_at(ws,g,(l+r)/2)
        term=m.add(m.scale(A+B/2,m.nu_br(l,r)),(-2*B*(r-l),-2*B*(r-l)))
        tot=m.add(tot,term)
    l=max(m.z,m.K0-w1);r=min(F(1),m.K0-w0)
    if r>l:
        A,B=m.coeff_at(ws,g,m.K0-(l+r)/2)
        term=m.add(m.scale(A+B*m.K0,gam_br(l,r)),m.scale(-4*B,m.logbr((GM-3*l)/(GM-3*r))))
        tot=m.add(tot,term)
 return tot

# Use candidate SB only in the original provisionally audited domain.
def semicap(t):
    n=max(min((1-(F(3,2)+F(1,4*j))*t)/(2-F(2,j)),
              (F(1,2)-(F(1,2)+F(1,2*j))*t)/(2-F(2,j)),t/4) for j in (3,4,5))
    return 2/(1-t+n)
def separate_tail(c,h):
    assert c==F('.071') and h<F('.02408')
    v=F(0);step=F(1,100000);n=int((c-h)/step)
    assert n*step==c-h and (F('.02408')-h)/step==int((F('.02408')-h)/step)
    for j in range(1,n+1):
        l=h+(j-1)*step;r=l+step;t=F(1,2)+r
        cap=8/(6-7*t)
        if l>=F('.02408'):
            cap=min(cap,semicap(t))
        v+=m.up(step*(c-(l+r)/2)*cap)
    return v

if __name__=='__main__':
    # For moving K, F(K−1) dominates the entire kernel integral.
    # Uniform factor 48/(3-K1)^2 times maximum support length .08 is < lower-bound endpoint 9.
    assert (1-m.z)*48/(3-m.K1)**2 < 9
    assert 12/(3-m.K0)==9
    assert m.a0-(m.K1-1)>0
    assert 6-m.K0-6*m.z<0 # stronger than needed for decreasing t denominator
    ws=list(map(F,m.WS));totalchecks=0
    table={
      F('.068'):(F('.02963'),F('.001580'),F('.001579')),
      F('.069'):(F('.02970'),F('.001615'),F('.001614')),
      F('.071'):(F('.02407'),F('.0014215'),F('.0014205')),
      F('.074'):(F('.01765'),F('.001153'),F('.001152'))}
    for c,k,_,co,lam,g in m.DATA:
        c=F(c);Q=[F(x,m.SCALE) for x in co];lam=F(lam,m.SCALE);g=[F(x,m.SCALE) for x in g]
        assert all(v==m.gv(ws,g,m.a0) for w,v in zip(ws,g) if w>=m.a0)
        tests=m.verify(c,ws,Q,lam,g);totalchecks+=tests
        # Both old moment estimate and sharpened reference functional are rigorous lower bounds.
        old_q=m.poly_lb(c,Q);lo,hi=moment_bounds(c,len(Q)-1,'MV')
        corner_q=sum(a*(lo[j] if a>=0 else hi[j]) for j,a in enumerate(Q))
        signed_q=lb_shift(c,Q,'MV')
        assert all(isinstance(x,F) for x in (old_q,corner_q,signed_q))
        assert signed_q>=corner_q>=old_q
        ref=ref0(ws,g)[0];old_ref=m.ref_lb(ws,g)[0];assert ref>old_ref
        v=signed_q+ref
        h,U,Ug=table[c];tail=m.cap_tail(c,h,k);w=v-tail;mu=c*h-h*h/2
        assert w>U and U/F('1.0005')>Ug>mu
        print('c',float(c),'checks',tests,'new V',float(v),'reference gain',float(ref-old_ref),
              'weighted moment gain',float(corner_q-old_q),'signed gain',float(signed_q-old_q),
              'h',float(h),'cap',k,'tail',float(tail),'W',float(w),'mean',float(mu),flush=True)
        if c==F('.071'):
            assert v>F('.00539207298921')
            h=F('.02350');U=F('.001395');Ug=F('.001394');tail=separate_tail(c,h);w=v-tail;mu=c*h-h*h/2
            assert w>F('.00139565759835')>U and U/F('1.0005')>Ug>mu
            print('candidate semiprime combination',float(h),float(w),float(mu),flush=True)
    assert totalchecks==1452

    # Independently test the exact clipped-simplex integration of monomials
    # in simple dimensions, uniform densities, and symmetry of reflected cubes.
    assert integ((0,0),F(3,2))==F(7,8)
    assert integ((1,0),F(1,2))==F(1,48)
    assert integ((1,0),F(3,2))==F(19,48)
    assert integ((0,0,0),F(5,2))==F(47,48)
    from random import Random
    rng=Random(2027010106)
    for _ in range(100):
        d=rng.randrange(1,6);r=tuple(sorted(rng.randrange(4) for _ in range(d)));a=F(rng.randrange(100*d+1),100)
        assert integ(r,a,'x')+integ(r,d-a,'y')==F(1,prod([b+1 for b in r]))

    # Check finite-difference kernel identity before applying any prime estimates:
    # Δ_d Q(y/3)/prod(y_i) equals the explicitly computed symmetric x-polynomial.
    from itertools import combinations,permutations
    count=0
    for _ in range(100):
        d=rng.randrange(1,5);n=rng.randrange(d,8);Q=[F(rng.randrange(-5,6),17) for _ in range(n+1)]
        y=[F(rng.randrange(1,11),10) for _ in range(d)]
        def q(z):return sum(v*z**j for j,v in enumerate(Q))
        true=sum((-1)**(d-j)*q(sum(t,F(0))/3) for j in range(d+1) for t in combinations(y,j))
        shifted=F(0)
        for k in range(n-d+1):
            for bb in parts(k,d):
                B=sum(a*b for a,b in zip(Q,difco(d,bb,n)))
                shifted+=B*sum(prod((1-v)**b for v,b in zip(y,bbb)) for bbb in set(permutations(bb)))
        assert true==prod(y)*shifted,(d,n,true,shifted)
        count+=1
    print('all',totalchecks,'Sturm checks and 100 reflection +',count,'finite difference identities passed.')
