import mpmath as mp, numpy as np
mp.mp.dps=40
# --- sieve01 ideal-level thresholds ---
def A(k,th):
    # area of 0<u<t<=1/2, u+t>1/2, max(k t, k u + t) <= th
    f=lambda t: max(mp.mpf(0), min(t, (th-t)/k) - max(mp.mpf(0),mp.mpf(1)/2-t)) if k*t<=th else mp.mpf(0)
    return mp.quad(f,[mp.mpf(1)/4, th/(k+1) if th/(k+1)<.5 else mp.mpf(1)/2, mp.mpf(1)/2])
for th in (1,1.2,1.4):
    print("k2",th, A(2,th), mp.mpf(1)/16-(1.5-mp.mpf(th))**2/12)
for k,th in ((3,1.2),(3,1.45),(4,1.6),(4,1.9)):
    print("k",k,th, A(k,th), (th/k-mp.mpf(1)/4)**2 - th**2/(2*k**3*(k+1)))
t2=mp.mpf(3)/2-mp.sqrt(12*(mp.mpf(1)/16-mp.mpf('0.04911'))); print("theta2*",t2, A(2,t2))
# --- sieve00 exact integral ---
S=mp.mpf(5)/3-mp.mpf(1)/3000; a=mp.mpf(9)/16; L=mp.mpf('0.93')+a; b=S-1; c=L/2; d=S/2
I=8*((b-a)+(1-L)*mp.log(b/a)+(S-L)*mp.log(c/b)+S*mp.log(d/c)-2*(d-c))
print("I closed",I)
h=mp.mpf('0.93')
def inner(u):
    lo=max(u,L-u); hi=min(1,S-u); return max(0,hi-lo)*8/u
print("I quad", mp.quad(inner,[a,b,c,d]))
# brute-force region check vs original group definition
rng=np.random.default_rng(1); n=4_000_000
u=rng.uniform(.5,1,n); t=rng.uniform(.5,1,n); s=u+t
W=np.minimum(u,.93)+np.minimum(t,.93)-.93+np.maximum(2*.93/3-s/2,0)*(s<=5/3-.5)
g=np.ceil(16*W); orig=(u<t)&(s<=float(S))&(s>1.10)&(g>=10)&(g<=12)
simp=(u>float(a))&(u<float(d))&(t>np.maximum(u,float(L)-u))&(t<=np.minimum(1,float(S)-u))
print("region mismatch",np.sum(orig!=simp))
print("theta*",mp.sqrt(I/mp.mpf('0.149')),"c0",8*mp.mpf('0.149')/I,"3I/8",3*I/8)
