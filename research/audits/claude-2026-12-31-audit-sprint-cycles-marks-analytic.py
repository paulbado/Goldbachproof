"""Claude Code independent checks, sprint analytic lane 31 Dec 2026 (common-mark BV, short-residual, disjoint, dominant 2/3, cap26/29.5, LS ceiling, high-t ZD).
Floats are used for cross-checks of rational certificates already verified exactly by the ChatGPT companions."""
print("== 1. common-mark-BV (3ef9104) tables")
from math import log
K=5/3
E=lambda s:2/(s+.5-K)
Df=lambda s,l:(2/l)*log(2*s-1)/s
Dh=lambda s,l:(2/l)*(s-1.3)/(.5*(s-.5))
two=[(1.291,1.300,.074,.103,.108,.144,.119,.4077),(1.300,1.310,.065,.089,.117,.150,.117,.2914),(1.310,1.320,.055,.074,.127,.157,.115,.2018),(1.320,1.330,.045,.060,.137,.163,.113,.1337),(1.330,1.340,.035,.046,.147,.169,.111,.083),(1.340,1.350,.025,.032,.157,.175,.109,.047),(1.350,1.360,.015,.019,.167,.180,.107,.022),(1.360,1.364,.015,.017,.167,.177,.108,.0129)]
one=[(1.364,1.370,.182,.1989,.0971,.1339),(1.370,1.375,.182,.1947,.0963,.077),(1.375,1.380,.182,.1906,.0954,.036),(1.380,1.385,.182,.1866,.0944,.010),(1.385,1.388,.182,.1842,.0938,.0025),(1.388,1.390,.182,.1827,.0933,.00024)]
I1=I2=0
for a,S,b1,c1,b2,c2,lam,G in two:
    l1,l2=log(c1/b1),log(c2/b2); g=(E(S)*(1-(l1+l2)/2)-Df(S,lam))*l1*l2
    W=K-S-c1-c2; print('2m',S,round(g,5),G,g>=G,'W-lam',round(W-lam,5)); I1+=G*(S-a); I2+=G*(S-a)*(a+S)/2
for a,S,b,c,lam,G in one:
    l=log(c/b); g=(E(S)-Df(S,lam))*l; W=K-S-c
    print('1m',S,round(g,5),G,g>=G,'W-lam',round(W-lam,5),'uniq',1.68-a<=2*b); I1+=G*(S-a); I2+=G*(S-a)*(a+S)/2
print('sum G ds',I1,' sum s G ds',I2)
hi=[(1.300,1.316,.190,.300,.050,5.40),(1.316,1.330,.182,.285,.050,4.19),(1.330,1.340,.182,.274,.052,3.22),(1.340,1.350,.182,.259,.057,2.39),(1.350,1.360,.182,.245,.061,1.71),(1.360,1.370,.182,.233,.063,1.16),(1.370,1.380,.182,.221,.065,.73),(1.380,1.390,.182,.210,.066,.40),(1.390,1.400,.182,.199,.067,.17),(1.400,1.405,.182,.194,.067,.093),(1.405,1.410,.182,.190,.066,.038),(1.410,1.414,.182,.186,.066,.011)]
J1=J2=0
for a,S,b,c,lam,G in hi:
    l=log(c/b); g=(E(S)-Dh(S,lam))*l; W=K-S-c
    print('hi',S,round(g,4),G,g>=G,'W-lam',round(W-lam,5),'uniq',1.68-a<=2*b); J1+=G*(S-a); J2+=G*(S-a)*(a+S)/2
print('hi sum',J1,J2)
print("== 2. short-residual (0ca9e9b) tables")

K=5/3; lam=.1599
E=lambda s:2/(s+.5-K)
Df=lambda s:(2/lam)*log(2*s-1)/s
Dh=lambda s:(2/lam)*(s-1.3)/(.5*(s-.5))
two=[(1.291,1.30,.076,.121,.123,.196,.7574),(1.30,1.31,.071,.111,.112,.175,.6214),(1.31,1.32,.077,.118,.137,.210,.5080),(1.32,1.33,.058,.087,.131,.197,.4132),(1.33,1.34,.072,.106,.127,.187,.3340),(1.34,1.35,.052,.075,.147,.212,.2679),(1.35,1.36,.051,.072,.143,.202,.2128),(1.36,1.364,.015,.021,.175,.245,.1935)]
one=[(1.364,1.37,.182,.2866,2.1701),(1.37,1.38,.182,.2766,1.7794),(1.38,1.39,.182,.2666,1.4378),(1.39,1.40,.182,.2566,1.1404),(1.40,1.41,.182,.2466,.8830),(1.41,1.414,.182,.2426,.7904)]
tot=tot39=0
for a,S,b1,c1,b2,c2,G in two:
    L1,L2=log(c1/b1),log(c2/b2); g=(E(S)*(1-(L1+L2)/2)-Df(S))*L1*L2
    W=K-S-c1-c2
    # l_A max: t>=.682 case u<=S-.682, both marks: u+c1+c2 ; t<.682 case: u<=S/2 + c1 ; l_B: t+c2 with t<.682
    lAmax=max(S-.682+c1+c2, S/2+c1); lBmax=.682+c2
    lmin=min(.5+b1+b2, a-.682+b1, a/2+b2)
    print('2m',S,round(g,5),G,g>=G,'W',round(W,5),'lmax',round(max(lAmax,lBmax),4),'lmin',round(lmin,4)); tot+=G*(S-a)*(a+S)/2
for a,S,b,c,G in one:
    L=log(c/b); g=(E(S)-Df(S))*L; W=K-S-c
    print('1m',S,round(g,5),G,g>=G,'W',round(W,5),'lAmax',round(S/2+c,4),'uniq',1.68-a<=2*b)
    tot+=G*(S-a)*(a+S)/2
    if a>=1.39: tot39+=G*(S-a)*(a+S)/2
print('all-u',tot,'>=1.39',tot39)
hi=[(1.30,1.31,.190,.3466,8.2024),(1.31,1.32,.185,.3366,7.4418),(1.32,1.33,.182,.3266,6.6312),(1.33,1.34,.182,.3166,5.7285),(1.34,1.35,.182,.3066,4.9220),(1.35,1.36,.182,.2966,4.1998),(1.36,1.37,.182,.2866,3.5524),(1.37,1.38,.182,.2766,2.9721),(1.38,1.39,.182,.2666,2.4529),(1.39,1.40,.182,.2566,1.9895),(1.40,1.41,.182,.2466,1.5781),(1.41,1.414,.182,.2426,1.4273)]
th=0
for a,S,b,c,G in hi:
    L=log(c/b); g=(E(S)-Dh(S))*L; W=K-S-c
    print('hi',S,round(g,4),G,g>=G,'W',round(W,5),'lAmax',round(S-.8+c,4),'uniq',1.68-a<=2*b+1e-12)
    th+=G*(S-a)*(a+S)/2
print('high',th)
print("== 3. disjoint events, dominant two/three (continuous H vs certified lower sums)")

K0,KH=5/3,1.68; lam=.1599
E=lambda s:2/(s+.5-K0)
D=lambda s:(2/lam)*log(2*s-1)/s
# disjoint events table
rows=[(1.364,1.37,.070,.104,.123,.182,1,0,.4393),(1.37,1.38,.064,.094,.123,.182,1,0,.3689),(1.38,1.39,.063,.087,.119,.179,1,0,.3058),(1.39,1.40,.073,.096,.109,.160,1,0,.2256),(1.40,1.41,.080,.102,.102,.144,1,0,.1598),(1.41,1.414,.082,.106,.106,.136,0,0,.1759)]
tot=0
for a,b,b1,c1,b2,c2,e1,e2,G in rows:
    L1,L2=log(c1/b1),log(c2/b2)
    E1=0 if 2*b1+b2>=KH-a-1e-12 else 1; E2=0 if b1+2*b2>=KH-a-1e-12 else 1
    g=(E(b)*(1-(E1*L1+E2*L2)/2)-D(b))*L1*L2
    disj=(.182+b1+b2)>KH-a  # A prime >.182 plus p1p2 with b1+b2>=.182
    print('disj',a,round(g,5),G,g>=G,(E1,E2)==(e1,e2),'W',round(K0-b-c1-c2,4),'AB disjoint',b1+b2>=.182 and .364>KH-a)
    tot+=G*(b*b-a*a)/2
print('disjoint add',tot)
# replacements in short-residual double rows
rep=[(1.34,1.35,.052,.075,.147,.212,.5357,.2679),(1.35,1.36,.051,.072,.143,.202,.4256,.2128),(1.36,1.364,.015,.021,.175,.245,.3865,.1935)]
ex=0
for a,b,b1,c1,b2,c2,G,old in rep:
    L1,L2=log(c1/b1),log(c2/b2)
    print('rep',a,'b1+2b2',round(b1+2*b2,3),'>=',round(KH-a,3), round((E(b)*(1-L1/2)-D(b))*L1*L2,5),G); ex+=(G-old)*(b*b-a*a)/2
print('replacement extra',ex)
# two-largest continuous H
def H2(a,b,n=200000):
    Wm=KH-a; Rm=K0-b-.01; s=0
    xlo=.015; xhi=.5
    if a<1.364: xlo=max(xlo,1.364-a); xhi=min(xhi,.99-b/2)
    else: xhi=min(xhi,.182)
    dx=(xhi-xlo)/n
    for i in range(n):
        x=xlo+(i+.5)*dx
        ylo=max(.015,.182-x,(Wm-x)/2); yhi=min(x,Rm-x)
        if a<1.364: ylo=max(ylo,.682-a/2); yhi=min(yhi,.308)
        if yhi>ylo: s+=log(yhi/ylo)/x*dx
    return s
tab=[(1.291,1.30,.3150957899),(1.33,1.34,.2858514808),(1.36,1.364,.3087349959),(1.364,1.37,.1874386917),(1.39,1.40,.2021377387),(1.41,1.414,.2391731383)]
for a,b,h in tab: print('H2',a,round(H2(a,b),6),'claimed lower',h)
# three-largest a>=1.364 continuous H
def H3(a,b,n=1500):
    Wm=KH-a; Rm=K0-b-.01; s=0; d=.182/n
    for i in range(n):
        x=(i+.5)*d
        for j in range(n):
            y=(j+.5)*d
            if y>=x: break
            if x+2*y>Wm: continue
            zlo=max(.015,.182-x-y,(Wm-x-y)/2); zhi=min(y,Rm-x-y)
            if zhi>zlo: s+=log(zhi/zlo)/(x*y)*d*d
    return s
G3=[(1.364,1.37,.2756),(1.39,1.40,.1447),(1.41,1.414,.1492)]
for a,b,G in G3:
    h=H3(a,b); print('H3',a,round(h,5),'gain',round((E(b)-D(b))*h,4),'claimed',G)
print("== 4. exponent margins")
from fractions import Fraction as F
# short-residual large-conductor branches at K=1.68 (worst), theta<=K-1+eps
eps=F(1,10**5); lam=F(1599,10000)
for K in (F(5,3),F(42,25)):
    th=K-1+eps
    print('K',float(K),'(th-.682)/2',float((th-F(682,1000))/2),'(th-(K-.99))/2',float((th-(K-F(99,100)))/2),'th-K/2+lam',float(th-K/2+lam))
al=F(1,10**6); g=F(1,10**25); z=F(1,100)-al
k=int((F(68,100)+eps)/z-F(1,2)); print('k max',k,'m1',float(z/2-68*al-(2**70-2)*g),'m2',float(z/2-2*g),'m3',float(F(1,100)-2*al-2**68*g))
# common-mark-BV small conductor (W>=19/375)
al=F(1,10**4); g=F(1,10**6); z=F(19,375)-al
print('3ef9104 m1',float(z/2-12*al-(2**14-2)*g),'m2',float(z/2-2*g),'m3',float(F(19,375)-2*al-2**12*g))
# high-t ZD
print('ZD margin t>=.8175',float(2*F(8175,10000)-F(12,5)*F(68001,100000)),' t>=.818',float(2*F(818,1000)-F(12,5)*F(68001,100000)))
th=F(68001,100000); print('ZD branches',float((th-F(8175,10000))/2),float((F(914,1000)-1+eps)/2),float(F(84,100)-1+lam+eps))
# monomial LS ceiling box
for K in (F(5,3),F(42,25)):
  for u in (F(641,1000),F(645,1000)):
    for t in (F(651,1000),F(655,1000)):
      for a in (F(1,10),F(14,100)):
        h=K-1; zz=K-u-t; D=h+2*a
        assert zz<=u<=t<=D<=u+zz
        gap=(h-t)/2; need=h-(u+t)/2+a
        assert gap>=F(7,1200) and need>=F(7,60)
print('monomial box hypotheses and gaps 7/1200, 7/60 verified at 16 corners')
# brute-force check of pointwise LS lower bounds on small monomials
import itertools, random
random.seed(1)
for _ in range(2000):
    u,zz=sorted([random.random(),random.random()]); t=max(u,zz)+random.random()*.5
    D=random.random()*3
    for i,j,k in itertools.product(range(5),repeat=3):
        L=i*u+j*t+k*zz; v=max(D-L,0)
        assert v>=D*(1-j)-i*u-k*zz-1e-12
        if t<D<=2*t: assert v>=(D-t)*(2-i-j-k)-1e-12
print('pointwise LS minorants verified on random samples')
