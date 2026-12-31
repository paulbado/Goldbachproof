"""Adversarial synthetic checks of the pointwise row inequalities and of the linear deductions.

(a) Row inequalities are tested on random SYNTHETIC rows (j in {0,1,2,3}, t_i in (1/2,1],
    w>=0, constraint s+w<=K), including boundary-biased draws, instead of actual prime rows.
(b) The linear elimination giving (4) of 14442d6 and (3) of 7fcafe8 is tested by sampling
    random feasible "ledgers" satisfying the hypotheses and checking the conclusion.
(c) Enumerates every low-mark pattern allowed on triple rows (w<=.16677) and evaluates the
    inherited weighted-I dual A(n) on each, to scope §4 of 7fcafe8.
"""
import random, math, os, ast
from fractions import Fraction as Q
random.seed(20261231)
def G(c): return c/2-1+math.exp(-c/2)
def U_bt(b): return 2*(b*math.log(2*b)+(1-b)*math.log(2*(1-b)))
bad=0
def rows(K,n):
    for _ in range(n):
        j=random.choice((0,1,2,2,3))
        for _ in range(100):
            ts=[random.choice((random.uniform(.5,1),random.uniform(.5,.52),random.uniform(.9,1))) for _ in range(j)]
            s=sum(ts)
            if s<=K: break
        else: continue
        w=random.uniform(0,K-s) if random.random()<.7 else K-s
        yield j,ts,s,w
# shared-cofactor / Iwaniec row price (both notes use the same inequality)
for K in (5/3,1.668,1.67):
    for kap,b,z,mu,kind in [(.001,.628,.94,.674,'count'),(.02,.65,.949,.678,'count'),(.001,.6278,.9397,.4178,'mass'),
                            (.04,.6666,.964,.688,'count'),(.04,.6666,.964,.4164,'mass')]:
        H=K; s0=H-.5+kap; beta=(s0-z)/(2*b-s0)
        for j,ts,s,w in rows(K,40000):
            A=sum(max(0,b-t) for t in ts); T=sum(max(0,t-z) for t in ts)
            X=(1 if kind=='count' else s)*(j==2 and s>s0)
            g3=(1+beta)*(H-w)-z-3*beta*b
            g2=(H-w-z-mu) if kind=='count' else (1-mu)*(H-w)-z
            Gw=max(0,g3,g2) if j>=2 else 0
            if s>z+beta*A+T+mu*X+Gw+1e-12: bad+=1
print('shared-envelope synthetic row violations:',bad)
# 14442d6 / 7fcafe8 pointwise: triple debit, low double, short double
bad2=0
for K in (5/3,1.67):
    b=.62; s0=K-.5+.001; r=(s0-1)/(2*b-s0)
    for j,ts,s,w in rows(K,100000):
        C=sum(max(0,b-t) for t in ts)
        if j==3 and C<3*b-K+w-1e-12: bad2+=1
        if j==2 and s<=s0 and s-1>r*C+1e-12: bad2+=1
        if j==1 and s>1: bad2+=1
print('triple/low-double synthetic violations:',bad2)

# (b) ledger test for (4) of 14442d6: sample feasible class fractions & masses
ks=11/200; viol=0; tested=0
for _ in range(200000):
    K=random.uniform(5/3,1.67); kap=random.choice((.001,.01,.02))
    s0=K-.5+kap; d=s0-1; b=random.uniform(.6,.66); a0=random.uniform(0,1)
    if not(s0<2*b): continue
    w=[random.random() for _ in range(5)]; S=sum(w); a,c,e,l,h=[x/S for x in w]
    Xlow=random.uniform(0,d*l); X=h*random.uniform(d,K-1)
    Gtr=G(c)+random.uniform(0,.01)       # any admissible E[1_T w]>=G(c)
    U=(3*b-K)*c+Gtr+(2*b-1)*l-Xlow+random.uniform(0,.02)   # BT budget consistent with (2)
    if U>U_bt(b): continue               # must respect actual cap
    Bmax=1-e-ks*a*a+(K-1)*c-Gtr+Xlow+X   # (1) with E[1_T w]=Gtr
    al=2*ks*a0; R=(d+al)/(2*b-s0); C=K-1+al-R*(3*b-K)
    rhs=1+(1+al/d)*X+R*U_bt(b)+C*c-(1+R)*G(c)-al+ks*a0*a0
    tested+=1
    if Bmax>rhs+1e-12: viol+=1
print('ledger test of (4):',tested,'feasible samples,',viol,'violations')
# ledger test of (3) of 7fcafe8
viol=0; tested=0
for _ in range(200000):
    K=random.uniform(5/3,1.67); b=random.uniform(.6,.66); s0=random.uniform(1.0001,min(1.2,2*b-.01)); r=(s0-1)/(2*b-s0)
    c=random.uniform(0,.3); Ew=G(c)+random.uniform(0,.02)
    ET=min(c*(K-1)-Ew, c*(K-1))                 # E[1_T(s-1)] <= (K-1)c - E[1_T w]
    CT=(3*b-K)*c+Ew                             # E[1_T C_b] >= this
    room=U_bt(b)-CT
    if room<0: continue
    ED0=r*room*random.random()                  # E[1_D0(s-1)] <= r E[1_D0 C_b] <= r(U-CT)
    rhs=r*U_bt(b)+(K-1-r*(3*b-K))*c-(1+r)*G(c)
    tested+=1
    if ET+ED0>rhs+1e-12: viol+=1
print('ledger test of 7fcafe8 (3):',tested,'samples,',viol,'violations')

# (c) pattern scope of 7fcafe8 §4
path=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','proposals','weighted-I-janossy-uniform-20261231.py')
src=open(path).read()
dual=ast.literal_eval(src.split('dual = ',1)[1].split('\nK=Q',1)[0])
edges=[Q(x) for x in ['.05','.10','.15','.20','.25','.30','.374','.40','.45','.49','.50']]
def ff(n,k):
    r=1
    for i in range(k): r*=(n-i)
    return r
def A(n):
    tot=0
    for (kind,m),v in dual:
        t=1
        for x,k in zip(n,m): t*=ff(x,k)
        tot+=(-1 if kind=='partialBV' else 1)*v*t
    return Q(tot,10**16)+Q('0.0000000000001704')
wmax=Q('1.6667667')-Q('1.5')
pats=[]
def rec(n,i,rem):
    if i==len(edges)-1: pats.append(tuple(n)+(0,)*(10-len(n))); return
    k=0
    while k*edges[i]<=rem:
        rec(n+[k],i+1,rem-k*edges[i]); k+=1
rec([],0,wmax)
print('triple-row patterns (lower-edge sum <= .16677):',len(pats))
for n in sorted(pats):
    print('  ',n[:4],'A=',f'{float(A(n)):.6g}')
