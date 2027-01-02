from fractions import Fraction as F
def logbounds(v,n=10):
    x=(v-1)/(v+1)
    assert 0<=x<1
    lo=2*sum((x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return lo,lo+2*x**(2*n+1)/(F(2*n+1)*(1-x*x))
def up(x):
    d=10**14
    return F(-(-x.numerator*d//x.denominator),d)
def rs(l,r,n,f):
    step=(r-l)/n
    return sum((up(step*f(l+i*step)) for i in range(1,n+1)),F(0))
e=F(1,10**6);K0=F(5,3);K1=F('1.68')
def C(K):return 2/(1-K/2-2*e)
def U(K,h):return rs(h,F(1),10000,lambda t:12*(t-h)/(t*(5-K-2*t)))
h=F('.917');a=F('.044');b=F('.08');r=F('.30785');d0=F(1,6000)
Bint=2*a-(1-2*a)*logbounds(1/(1-2*a))[0]
tau=C(K0)*rs(F(1),K0-F('.5'),5000,lambda s:logbounds(2*s-1)[1]/s)/3
def f(y):return logbounds(h/(K0-h-y))[1]/(K0-y)+logbounds((h+y)/h)[1]/(K0-h-y)
def weighted(l,r,n,wint):
    step=(r-l)/n
    return sum((up(wint(l+(i-1)*step,l+i*step)*f(l+i*step)) for i in range(1,n+1)),F(0))
I=C(K0)*(weighted(F(0),a,4000,lambda l,r:(r-l)*(b-a))+weighted(a,b,4000,lambda l,r:(r-l)*(b-(l+r)/2)))+(b-a)*2*logbounds(1/(1-2*d0))[1]
margin=K0-F('.5')-h-U(K0,h)-(K0-h-b)*r-Bint-(b-a)*tau-I
print('gate',float(U(K0,h)),float(Bint),float(tau),float(I),float(margin));assert margin>F('.0002')
assert C(K1)<13
assert 1/(1-K1/2-2*e)**2<40
assert f(b)<F('.4')
assert 12*(1-h)**2/(2*h*(3-K1)**2)<F('.026')
assert r+F('.04608')+F('.071712')+F('.026')<1
# dynamic exact-pair charge cutoff
h=F('.9217');s0=K1-F('.499');smin=K0-F('.499')
def charge(s):return (F(1,2)-h/(3*s))*logbounds(2*s-1)[1]
J=C(K1)*rs(F(1),s0,5000,charge)
d=F(1,5);x=d/2;upper=(K1-h-F('.5'))*d + x-x*x/2+x**3/6
g=K1-F('.5')-h-U(K1,h)-J-upper
# derivative lower of the endpoint contribution
lower=12*(smin/2-h/3)*logbounds(2*smin-1,1)[0]/s0
print('charge',float(J),float(g),float(lower));assert g>F('.001');assert lower>F('.8')
# polygon upper certificate
v=lambda u:min(F('.997')-u/2,F('1.31')-u)
p=sum((up(logbounds(v(u)/u,6)[1]/(2000*u)) for u in (F(k,2000) for k in range(1000,1310))),F(0))
print('polygon',float(p));assert p<F('.058')
h=F('.9217');d=F('.296');s0=F('1.181')
J=rs(F(1),s0,5000,charge)
x=d/2;upper=(K0-h-F('.5'))*d+x-x*x/2+x**3/6
g=K0-F('.5')-h-U(K0,h)-J-upper
print('local pair charge',float(J),float(g));assert g>F('.0008')
assert 1-d-12*(1-h)**2/(2*h*(3-K1)**2)>0
