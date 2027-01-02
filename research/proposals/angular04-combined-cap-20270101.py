"""Exact finite rational certificates, conditional on the stated analytic inputs."""
from fractions import Fraction as F
def upper(x,y,step,func,weight=lambda a,b:b-a):
    n=(y-x)/step
    assert n.denominator==1
    # ceil each term to 1e-20 to control integer denominators
    scale=10**20; acc=0
    for i in range(1,int(n)+1):
        b=x+i*step; a=b-step
        z=func(b)*weight(a,b)*scale
        acc += -(-z.numerator//z.denominator)
    return F(acc,scale)
c=F(71,1000); V=F("0.00532699111")
for h,threshold,grid_threshold in [(F(".01855"),F(".0011475"),F(".0011465")),(F(".0186"),F(".001154"),F(".001152"))]:
    tail=upper(h,c,F("0.00001"),lambda x: 2/(F(3,4)-F(5,2)*x),lambda a,b:(b-a)*(c-(a+b)/2))
    mean=c*h-h*h/2
    w=V-tail
    assert w>threshold and threshold/F("1.0005")>grid_threshold>mean
    print("h",float(h),"tail<=",float(tail),"W>",float(w),"mean",float(mean),"fixed",float(2*h),"moving",float(F(6,5)*h))
K=F(5,3)
def hpp(t): return 12/(5-K-2*t)
def ff(t): return 12/(6-K-3*t)
def mv(t): return 2/(1-t) if t<1 else F(10**5)
def iw(t): return 8/(6-7*t)
def pou(t):
    for k in range(2,7):
        if t<=F(k+1,k+3):
            return 2/((k-(k+1)*t)/(k-1)+t/k)
    raise ValueError(t)
def base(t,prof): return min(mv(t),prof(t))
step=F(1,60000)
for name,prof in [("H++",hpp),("F (if full profile valid)",ff)]:
    old=upper(F(1,2),F(1),step,lambda t:base(t,prof))
    classical=upper(F(1,2),F(2,3),step,lambda t:min(base(t,prof),iw(t)))+upper(F(2,3),F(1),step,lambda t:base(t,prof))
    new=upper(F(1,2),F(3,4),step,lambda t:min(base(t,prof),pou(t)))+upper(F(3,4),F(1),step,lambda t:base(t,prof))
    print(name,"baseline",float(old),"published Iwaniec",float(classical),"provisional Pouly",float(new))
    assert new < (F("3.035") if name=="H++" else F("2.865"))
h=F(".01855")
a=(F(".1")-c)/3
uncovered=F(3,2)*(h-a)**2
mean=c*h-h*h/2
cap=1+(F(".0011475")-mean)/uncovered
method_lower=mean+F(5,3)*uncovered
assert cap<F("1.022") and method_lower>F(".0011475")
print("ideal Maynard uncovered area",float(uncovered),"required complement avg <=",float(cap),"best envelope >=",float(method_lower))
