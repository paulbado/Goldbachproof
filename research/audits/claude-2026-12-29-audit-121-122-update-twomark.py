from fractions import Fraction as F
from math import log
Km = F(1667,1000)
A = F(2,7)*((14-Km)/14-F(5,10000)); B = F(2,7)*F(10,14)
print("A,B:", A, B, A==F(6163,24500), B==F(10,49))
S = lambda k,t: (k-(k+1)*t)/F(k-1)+t/F(k)
u = lambda t: A-B*t
# check first branch active on [.5,1)
print("branch2 <= branch1 at t=.5..1:", all(F(2,7)*(1-Km/6-t/2-F(5,10000)) <= u(t) for t in [F(1,2),F(3,4),F(1)]))
for j,targ in [(2,[F(4058,6875),F(18147,31250),F(24044,44125),F(1991,3950)]),(3,[F(3637,7250)])]:
    for k,x in zip(range(2,6),targ):
        # solve S_k(t) = (j+2) u(t), linear
        s0=S(k,F(0)); s1=S(k,F(1))-s0; u0=(j+2)*A; u1=-(j+2)*B
        t=(u0-s0)/(s1-u1); print("j",j,"k",k,t,t==x)
    print(" k>=6 at t=.5 (j=2):", [S(k,F(1,2)) <= 4*u(F(1,2)) for k in range(6,12)])
    if j==3: print(" j=3 k=3..5 at .5:", [S(k,F(1,2)) < 5*u(F(1,2)) for k in range(3,6)], "slopes", [ -1-F(2,k-1)+F(1,k) for k in (3,4,5)], -5*B)
print("j=4 k=2: S_2(.5)=", S(2,F(1,2)), " 6u(.5)=", 6*u(F(1,2)), " crossing:", (6*A-S(2,F(0)))/(S(2,F(1))-S(2,F(0))+6*B))
# ratio S_k/u decreasing on two-mark band: derivative sign of S'u - S u' = S'(A-Bt)+B S
for k in range(2,6):
    for t in [F(1,2),F(55,100),F(4058,6875)]:
        sp=-1-F(2,k-1)+F(1,k); assert sp*u(t)+B*S(k,t) < 0
print("ratio decreasing OK; max ratio", S(2,F(1,2))/u(F(1,2)), F(6125,1221))
env2 = .091*(log(1.34)**2/2)*(log(2.02)/u(F(4058,6875)))
print("two-mark envelope (tight u at band end):", env2, " stated .022365 uses .30^2/2,.71/.13:", .091*.3**2/2*.71/.13)
# triple cell
mu=2-3*.5002-.0001; nu=.5001/2-.0001; D=mu+nu-3*.14975; z=.1498
print("triple: 2*.14975<mu",2*.14975<mu,".14975<nu",.14975<nu,"D>2z",D>2*z, D, 2*z, "3*.1496+4*.1498>1", 3*.1496+4*.1498>1)
print("coef", .0001*log(.14975/.1496)**3/6*2*log(D/z-1)/D, " u(.5001)=", float(u(F(5001,10000))))
