from fractions import Fraction as Q
K=Q(5,3); c=Q(5,24); a=K-Q("1.414"); b=K-Q("1.295")
x=Q(".28"); d=Q(".35"); half=Q(1,2)
def lb(r,n=16):
    assert r>=1
    z=(r-1)/(r+1)
    l=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return l,l+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def cells(l,h,step=Q(1,10000)):
    while l<h:
        u=min(l+step,h); yield l,u; l=u
slack=Q(10); mcH=mwH=swH=Q(0)
for L,H,A in [(a,x,Q(8)),(x,d,Q("6.8")),(d,b,Q("6.8"))]:
    for l,h in cells(L,H):
        ml=A*lb(min(l,d)/c)[0]; mh=A*lb(min(h,d)/c)[1]
        slo=2/(half-l)*(1-lb(h/c)[1])
        assert A<=2/(half-l) and mh<8
        slack=min(slack,slo-(8-ml))
        mcH+=(h-l)*mh
        mwH+=(h-l)*(K-l)*mh
        swH+=(h-l)*(K-l)*(8-ml)
def C(t):
    return 8*max(Q(0),x-max(a,t))+Q("6.8")*max(Q(0),b-max(x,t))
def Fmin(t):
    r=(half-t)/(2*(b-t))
    return Q(1) if r<=1 else 1/(1+lb(r)[1])
gap=min(Fmin(h)-C(l) for l,h in cells(c,d))
W=8*(x-a)*(K-(a+x)/2)+Q("6.8")*(b-x)*(K-(b+x)/2)
assert slack>Q(".0664") and gap>Q(".1206") and W<K-half
assert mcH<Q(".325975") and mwH<Q(".439063") and swH<Q(".850789")
assert 8*(b-a)<1 and Q(".875")/Q(".119")+Q(".6")<8
assert Q(".875")*(Q("1.295")+Q("1.414"))/2>Q(7,6)
