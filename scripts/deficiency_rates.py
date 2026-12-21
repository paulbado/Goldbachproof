import random, math
P=10007; X=int(P**(5/3))
M=2*X+10
spf=list(range(M+1))
for i in range(2,int(M**.5)+1):
    if spf[i]==i:
        for j in range(i*i,M+1,i):
            if spf[j]==j: spf[j]=i
def fac(n):
    f={}
    while n>1:
        p=spf[n]; f[p]=f.get(p,0)+1; n//=p
    return f
I=[l for l in range(3,P+1) if spf[l]==l]
random.seed(3)
for trial in range(5):
    N=2*random.randrange(X//2,X)
    F={l:fac(N-l) for l in I}
    # count rows divisible by q^a
    cnt={}
    for l,f in F.items():
        for q,v in f.items():
            for a in range(1,v+1): cnt[(q,a)]=cnt.get((q,a),0)+1
    deficient=[l for l,f in F.items() if all(cnt[(q,a)]>=2 for q,v in f.items() for a in range(1,v+1))]
    smooth=[l for l,f in F.items() if max(f)<P]
    defsm=[l for l in deficient if max(F[l])<P]
    # geometric absences: primes q in (P/2,P) with no odd multiple in [N-P,N]
    G=sum(1 for q in I if q<P and 2*q>P and not any((N-P)<=q*m<=N for m in range(max(1,(N-P)//q),N//q+2) if m%2==1))
    print(f"N={N}: rows={len(I)} smooth={len(smooth)/len(I):.3f} deficient={len(deficient)/len(I):.3f} deficient|smooth={len(defsm)/max(1,len(smooth)):.3f} geomAbs/|I|={G/len(I):.3f} (3/20 bound: {3*P/(20*math.log(P))/len(I):.3f})")
