from fractions import Fraction as F
# h(s)=log(T/(s-T))/s and s*h(s) decrease on T<s<=2T.
T=F('0.6801');scale=10**13
def logupper(x):
    assert x>=1
    z=(x-1)/(x+1)
    return 2*sum(z**(2*j+1)/F(2*j+1) for j in range(12))+2*z**25/(25*(1-z*z))
def ceil(x):return -(-x.numerator//x.denominator)
def cert(a,b,cap,n=400):
    a,b,cap=F(a),F(b),F(cap)
    assert T<a<=b<=2*T and a-T>=F('.5')
    step=(b-a)/n
    sm=sw=0
    for i in range(n):
        s=a+i*step
        l=logupper(T/(s-T))
        sm+=ceil(scale*l/s)
        sw+=ceil(scale*l)
    return step*cap*F(sm,scale),step*cap*F(sw,scale)
total=weight=F(0)
for a,b,cap in [('1.214','1.25',F(2,F('.12'))),('1.25','1.27',F(2,F('.11'))),('1.27','1.29',F(2,F('.103'))),('1.29','1.3',F(2,F('.095')))]:
    m,w=cert(a,b,cap)
    print(a,b,float(m),float(w))
    total+=m;weight+=w
print('new core',float(total),float(weight))
assert total<F('.2025') and weight<F('.2535')
m2,w2=cert('1.3',str(float(2*T)),F(4000,119))
print('old balanced strip',float(m2),float(w2))
print('adjacent unified K<=1.68',float(total+m2),float(weight+w2))
assert total+m2<F('.2727') and weight+w2<F('.3461')
# Previous direct cap when K<=1.667 on s>=1.186 and u,t>=.574. 
# Compare on common region where s>=.574+T=1.2541, old cap 10000/183.
old,new=F(0),F(0)
for a,b,cap in [('1.2541','1.27',F(2,F('.11'))),('1.27','1.29',F(2,F('.103'))),('1.29','1.3',F(2,F('.095')))]:
    x,_=cert(a,b,F(10000,183))
    y,_=cert(a,b,cap)
    old+=x;new+=y
print('common old cap / new cap upper',float(old),float(new))
assert new<F('.091')
# This compares upper certificates for two particular caps, not a lower bound on real mass.
old_min=old-cert('1.291','1.3',F(10000,183))[0]+cert('1.291','1.3',F(4000,119))[0]
print('old D* min old BZ on overlap, upper',float(old_min))
