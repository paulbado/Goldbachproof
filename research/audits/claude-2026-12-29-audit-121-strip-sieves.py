from fractions import Fraction as Fr
import math
eta=Fr(1,1000); Kmin=Fr(5,3)
print("== 586486c sigma table")
for Kmax,lam in [(Fr(168,100),Fr(105,1000)),(Fr(7,4),Fr(95,1000)),(Fr(2),Fr(60,1000))]:
    sig=min((Fr(1,2)-lam)/2,Fr(1,8),(Kmin-Fr(101,100)-lam)/2,(Fr(3,2)-(Kmax-1+eta)-lam)/6)
    print(float(Kmax),float(lam),float(sig),float(1+sig-Fr(101,100)-lam), "cap",2/float(lam),"VE",float((2/lam-1)**2*Fr(2,10000)))
print("== 586486c wide strip")
for s,Kmax,lam in [(1.05,1.68,.075),(1.05,1.75,.070),(1.05,2,.035),(1.10,1.75,.030),(1.10,2,.005)]:
    s,Kmax,lam=Fr(str(s)),Fr(str(Kmax)) if Kmax!=1.75 else Fr(7,4),Fr(str(lam))
    ms=[1-s-lam+(Fr(1,2)-lam)/2,1-Fr(7,8)*s-lam,1-s-lam+(Kmin-s-lam)/2,(7-Kmax-Fr(9,2)*s-7*lam-eta)/6]
    print(float(s),float(Kmax),float(lam),float(min(ms)), Kmin-s-lam>2*(s-1)+2*lam, Fr(3,2)-(Kmax-1+eta)-lam>0)
print("== 586486c bridge")
D0=Fr(11,100);a=math.sqrt(1-.01/.60)
print((1-a)*.11+a*.00018-.000840667, Fr(26,200)*(Fr(100,3)-1)*Fr(2,10000))
print("== a5a2f13 thmA")
for Kmax,s,u,lam in [(1.68,1.10,.5,.071),(1.75,1.10,.5,.048),(1.68,1.20,.5,.038),(1.68,1.22,.5,.025),(1.75,1.17,.5,.025),(1.68,1.29,.64,.008)]:
    Kmax=Fr(7,4) if Kmax==1.75 else Fr(str(Kmax)); s,u,lam=map(lambda x:Fr(str(x)),(s,u,lam))
    ms=[1-s-lam+u/2,(3-Kmax-s-3*lam-eta)/2,1-s+(Kmin-1-lam)/2]
    print(float(Kmax),float(s),float(u),float(lam),[round(float(x),5) for x in ms],"cap",float(2/lam), "K-s-lam",float(Kmin-s-lam), "t<=",float(s-u))
print("== a5a2f13 cells")
cells=[(1,1.02,.100),(1.02,1.04,.092),(1.04,1.06,.085),(1.06,1.08,.078),(1.08,1.10,.071)]
CE=Fr(0)
for a,b,lam in cells:
    a,b,lam=map(lambda x:Fr(str(x)),(a,b,lam)); Kmax=Fr(168,100)
    CE+=Fr(1,4)*(2/lam-1)*((b-1)**2-(a-1)**2)
    if a==1:
        ms=[1-b-lam+(Fr(1,2)-lam)/2,1-Fr(7,8)*b-lam,1-b-lam+(Kmin-b-lam)/2,(7-Kmax-Fr(9,2)*b-7*lam-eta)/6]
    else:
        ms=[1-b-lam+Fr(1,4),(3-Kmax-b-3*lam-eta)/2,1-b+(Kmin-1-lam)/2]
    print(float(a),float(b),float(lam),[round(float(x),5) for x in ms])
print("CE",CE,float(CE), Fr(132275821,2165358000)==CE)
for D0,I2,c in [(.12078,.04742,.14),(.11428,.05364,.10),(.11759,.05042,.12)]:
    print(D0-float(CE)-math.sqrt(c*I2/2), .699-c*.25/(4*math.sqrt(c*I2/2)))
# exact integral check of unordered mass vs bound
f=lambda s: math.log(2*s-1)/s
import scipy.integrate as si
for a,b,_ in cells: print(a,b,si.quad(f,a,b)[0],(b-1)**2-(a-1)**2)
print("== 1e111e7 table")
for Kmax,s0,l0,lam,wc,ld in [(1.68,1.22,.025,.080,.090,.100),(1.75,1.22,.008,.035,.045,.090),(1.79,1.20,.002,.005,.015,.090)]:
    Kmax=Fr(7,4) if Kmax==1.75 else Fr(str(Kmax)); s0,l0,lam,wc,ld=map(lambda x:Fr(str(x)),(s0,l0,lam,wc,ld))
    old=[1-s0-l0+Fr(1,4),(3-Kmax-s0-3*l0-eta)/2,1-s0+(Kmin-1-l0)/2]
    t=s0/2
    mid=[wc-lam,t-lam,min(Fr(5,4)-Kmax+t,1-Kmax/2)-lam,1-Kmax/2-lam,(3-2*Kmax+t-eta-3*lam)/2,(2-2*Kmax+3*t-3*lam)/2]
    dr=1-Kmax/2-wc/2-ld
    print(float(Kmax),"old",round(float(min(old)),5),"mid",[round(float(x),5) for x in mid],"dir",float(dr),"caps",float(2/l0),float(8/lam**2),float(8/ld**2))
print("== cumulative strip debit if cells are extended (Kmax=1.68, weight .25)")
Kmax=1.68;eta=.001;Kmin=5/3
for S in [1.10,1.12,1.14,1.16,1.18,1.20,1.22]:
    CE=0; a=1.0; h=.005
    while a<S-1e-9:
        b=a+h; l=min(1-b+.25-.0015,(3-Kmax-b-eta-2*.0015)/3,(1-b+(Kmin-1)/2-.0015)*2)
        CE+=.25*(2/l-1)*((b-1)**2-(a-1)**2); a=b
    print(S, round(CE,4))
