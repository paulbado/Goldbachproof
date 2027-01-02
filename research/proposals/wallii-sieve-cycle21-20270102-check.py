from fractions import Fraction as F
l,u,al,au=map(F,("1.295","1.414",".501",".647"))
def log_bounds(x,n=20):
    assert x>=1
    t=(x-1)/(x+1)
    s=2*sum((t**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return s,s+2*t**(2*n+1)/((2*n+1)*(1-t*t))
def sums(K,n=256):
    h=K-1;a0=l-h;c=2/(1-K/2)
    U=2*(h*log_bounds(au/a0)[1]+(1+h)*log_bounds((1-a0)/(1-au))[1])
    da=(a0-al)/n; H=F(0)
    for j in range(n):
        x=al+j*da;y=x+da
        H+=log_bounds((u-y)/(l-y))[1]+(u-l)/x
    H*=c*da
    da=(au-a0)/n; premium=F(0)
    for j in range(n):
        x=a0+j*da
        premium+=((u-x-h)-h*log_bounds((u-x)/h)[0])/x
    premium*=c*da
    return U,H,premium,U+H+premium
# Uniform monotonicity bounds: H' >= -c*(log(1.2)+.119/.615) > -5.
assert F("12.5")*(F(".2")+F(".119")/F(".615"))<5
# Premium' >= -c*(a1-a0)*log(1.2)/a0 > -1.
assert F("12.5")*F(".032")*F(".2")/F(".615")<1
assert 8*l-5-1>0
for K,t in [(F(5,3),F(".769")),(F("1.68"),F(".884"))]:
    a=sums(K)
    print(str(K),[float(x) for x in a], "target", float(t))
    assert a[-1]<t
