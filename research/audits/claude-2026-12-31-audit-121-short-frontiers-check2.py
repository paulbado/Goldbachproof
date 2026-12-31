"""Independent rigorous re-certification of every cell certificate in the four notes.

Different method from the authors' verifiers:
  * interval arithmetic (mpmath.iv, 120-bit) for log/exp, instead of atanh series brackets;
  * formulas re-coded from the note TEXT (closed forms re-derived by me, see draft);
  * in the short-frontier and triple notes the max over c in [0,1] of C c-(1+R)G(c) is taken
    EXACTLY via the closed form (1+R)(1-u+u log u), u=1-2C/(1+R) (concave max), not a tangent;
  * the G-envelope integral is split at exact rational breakpoints computed independently.
Parameter tables (the certificate data) are copied from the authors' scripts.
Exit code 0 iff every claimed bound is certified.
"""
import sys, os
from fractions import Fraction as Q
from mpmath import iv
iv.prec = 120
def I(x):
    x=Q(x); return iv.mpf(x.numerator)/iv.mpf(x.denominator)
import mpmath
def _fr(e):
    m=mpmath.mpf(e)
    man,ex=m.man,m.exp
    return Q(man)*Q(2)**ex
def lo(x): return _fr(x.a.a)
def hi(x): return _fr(x.b.b)
LOG=lambda x: iv.log(I(x))
def U_bt(b):  b=Q(b); return 2*(I(b)*LOG(2*b)+I(1-b)*LOG(2*(1-b)))
def U_iw(a):  a=Q(a); assert Q(1,2)<a<Q(2,3); return 8*(I(a/6)*LOG(2*a)+I(Q(1,7)-a/6)*LOG((6-7*a)/Q(5,2)))
def H_pp(K,z):
    C=5-Q(K); z=Q(z); return 12*(I(z/C)*LOG(z)+I((1-2*z/C)/2)*LOG((C-2*z)/(C-2)))
def Gc(c): c=I(c); return c/2-1+iv.exp(-c/2)
def cmax(C,coef):
    """exact max_{0<=c<=1} C c - coef*G(c), coef>0, as an interval"""
    C=Q(C); coef=Q(coef)
    if C<=0: return I(0)
    u=1-2*C/coef
    if u<=0 or hi(I(u))<=lo(iv.exp(I(Q(-1,2)))):  # stationary point beyond c=1
        return I(C)-I(coef)*Gc(1)
    uI=I(u)
    if lo(uI)<=hi(iv.exp(I(Q(-1,2)))):   # ambiguous: bound by both
        return iv.mpf([min(lo(I(C)-I(coef)*Gc(1)),lo(I(coef)*(1-uI+uI*iv.log(uI)))),
                       max(hi(I(C)-I(coef)*Gc(1)),hi(I(coef)*(1-uI+uI*iv.log(uI))))])
    return I(coef)*(1-uI+uI*iv.log(uI))
fails=0
def need(ok,msg):
    global fails
    if not ok: fails+=1; print("FAIL",msg)

K0,K1=Q(5,3),Q('1.67')
# ---------------- 7fcafe8 ----------------
b=Q('.59'); U=U_bt(b)
need(hi(U)<Q('.032577268'),'U_.59')
F=lambda b,K,c: I((3*b-K)*c)+Gc(c)
need(lo(F(b,K0,Q('.24534')))>hi(U),'c<.24534')
need(lo(F(b,K0+Q('.0001'),Q('.246')))>hi(U),'c<.246')
need(hi((U-F(b,K0+Q('.0001'),Q('.2')))/I(Q('.08')))<Q('.088665'),'Dlow')
def triple_upper(K,b,s0):
    r=(s0-1)/(2*b-s0); assert 1<s0<2*b and 3*b>K
    return I(r)*U_bt(b)+cmax(K-1-r*(3*b-K),1+r)
gaps=[]
for j in range(34):
    l=K0+(K1-K0)*Q(j,34); h=K0+(K1-K0)*Q(j+1,34)
    gaps.append(lo(I(l-Q('1.5'))-triple_upper(h,Q('.61525')+Q('.91')*(h-K0),h-Q('.5')+Q('.001'))))
need(min(gaps)>Q('.0021'),'triple uniform'); print('7fcafe8 uniform min gap (exact c-max)',float(min(gaps)))
g=lo(I(K0-Q('1.5'))-triple_upper(K0,Q('.6178'),Q('1.17'))); need(g>Q('.0021'),'endpoint'); print('7fcafe8 endpoint s0=1.17 gap',float(g))
# pattern credits of the inherited weighted-I dual (own evaluation)
path=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','proposals','weighted-I-janossy-uniform-20261231.py')
import ast
src=open(path).read()
dual=ast.literal_eval(src.split('dual = ',1)[1].split('\nK=Q',1)[0])
def ff(n,k):
    r=1
    for i in range(k): r*=(n-i)
    return r
def A(n):
    tot=0
    for (kind,m),v in dual:
        term=1
        for a,k in zip(n,m): term*=ff(a,k)
        tot+= (-1 if kind=='partialBV' else 1)*v*term
    return Q(tot,10**16)+Q('0.0000000000001704')
for n,c in [((0,0,1)+(0,)*7,'.8617'),((1,1)+(0,)*8,'.9939'),((3,)+(0,)*9,'1.3624')]:
    need(A(n)>=Q(c),'credit'); print('  credit',n[:3],float(A(n)),'>=',c)
print('  credit for empty pattern (not listed in note):',float(A((0,)*10)),
      ' single [.05,.10]:',float(A((1,)+(0,)*9)),' single [.10,.15]:',float(A((0,1)+(0,)*8)))

# ---------------- 14442d6 ----------------
ks=Q(11,200)
data2=[('.001','.625796','.477528','.192577','.628963','.474367','.194527','.0162'),
('.005','.630479','.470026','.186764','.633753','.469738','.188292','.0136'),
('.01','.636549','.464107','.179050','.639796','.460292','.180550','.0099'),
('.015','.642741','.456732','.171174','.646031','.452627','.172400','.0058'),
('.02','.649080','.449344','.162945','.652406','.444838','.163897','.0013')]
for row in data2:
    kap,b0,a00,_,b1,a01,_,claim=map(Q,row); worst=None
    for j in range(100):
        l=K0+(K1-K0)*Q(j,100); h=K0+(K1-K0)*Q(j+1,100)
        b=b0+(b1-b0)*Q(j+1,100); a0=a00+(a01-a00)*Q(j+1,100)
        s0=h-Q('.5')+kap; d=s0-1; al=2*ks*a0
        assert 0<d and s0<2*b and h<3*b and b<1 and al<1
        R=(d+al)/(2*b-s0); C=h-1+al-R*(3*b-h)
        up=I(R)*U_bt(b)+cmax(C,1+R)-I(al)+I(ks*a0*a0)
        v=lo((I(l-Q('1.5'))-up)/I(1+al/d)); worst=v if worst is None else min(worst,v)
    need(worst>claim,'short '+str(kap)); print('14442d6 kappa',float(kap),'min',float(worst),'claim',float(claim))

# ---------------- 37de46f / 6ef345d shared envelope ----------------
def env_integral(K,b,z,mu,beta,kind):
    lines=[(Q(0),Q(0)),((1+beta)*K-z-3*beta*b,1+beta)]
    lines.append((K-z-mu,Q(1)) if kind=='count' else ((1-mu)*K-z,1-mu))
    roots=[a/d for a,d in lines[1:] if d>0]
    W=max([Q(0)]+roots)
    assert W<Q('.08')
    br={Q(0),W}
    for i in range(len(lines)):
        for j in range(i+1,len(lines)):
            (a1,d1),(a2,d2)=lines[i],lines[j]
            if d1!=d2:
                x=(a1-a2)/(d1-d2)
                if 0<x<W: br.add(x)
    br=sorted(br); tot=I(0)
    for x,y in zip(br,br[1:]):
        m=(x+y)/2; a,d=max(lines,key=lambda L:L[0]-L[1]*m)
        assert a-d*x>=0 and a-d*y>=0
        # int_x^y 2(a-dw)/(1/2-w) dw = 2[d(y-x)+(a-d/2)log((1/2-x)/(1/2-y))]
        tot+=2*(I(d*(y-x))+I(a-d/2)*LOG((Q(1,2)-x)/(Q(1,2)-y)))
    return tot
def shared(l,h,kap,b,z,mu,kind,Uf):
    s0=h-Q(1,2)+kap
    assert Q(1,2)<b<z<1 and z>=Q('.8') and z<s0<2*b and 3*b>h and 0<mu<1
    beta=(s0-z)/(2*b-s0)
    return lo((I(l-Q(1,2)-z)-I(beta)*Uf(b)-H_pp(h,z)-env_integral(h,b,z,mu,beta,kind))/I(mu))
import re
def table(fname):
    s=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','proposals',fname)).read()
    blk=s.split('data={',1)[1].split('\n}',1)[0]
    return ast.literal_eval('{'+blk+'}')
for fname,Uf,ncell,tag in [('sieve-shared-cofactor-frontier-20261231.py',U_bt,500,'37de46f'),
                           ('sieve-iwaniec-shared-frontier-20261231.py',U_iw,300,'6ef345d')]:
    for kind,rows in table(fname).items():
        for row in rows:
            kap,b0,z0,m0,b1,z1,m1,claim=map(Q,row); worst=None
            for i in range(ncell):
                l=K0+(K1-K0)*Q(i,ncell); h=K0+(K1-K0)*Q(i+1,ncell); t=Q(i+1,ncell)
                v=shared(l,h,kap,b0+(b1-b0)*t,z0+(z1-z0)*t,m0+(m1-m0)*t,kind,Uf)
                worst=v if worst is None else min(worst,v)
            need(worst>claim,f'{tag} {kind} {kap}')
            print(tag,kind,'kappa',float(kap),'min',float(worst),'claim',float(claim),flush=True)
for kind,b,z,mu,claim in [('count','.653211','.950083','.678610','.0007'),('mass','.653200','.950076','.416661','.0012')]:
    v=shared(K0,K0+Q('.00005'),Q('.023'),Q(b),Q(z),Q(mu),kind,U_bt); need(v>Q(claim),'narrow')
    print('37de46f narrow',kind,float(v),'claim',claim)
# Iwaniec triple cap and narrow branch
a=Q('.59413'); need(lo(F(a,K1,Q('.213')))>hi(U_iw(a)),'iw triple')
QD=I(Q('.306')-Q('.213'))-2*LOG(Q('.5')/Q('.4996'))-I(Q('.001853')/Q('.0509'))
need(lo(QD)>Q('.0549'),'QD'); print('6ef345d QD lower',float(lo(QD)))
print('FAILS',fails); sys.exit(1 if fails else 0)
