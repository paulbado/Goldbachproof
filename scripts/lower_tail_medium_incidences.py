import random, math
P=10007; X=int(P**(5/3)); M=2*X+10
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
I=[l for l in range(3,P+1) if spf[l]==l]; L=math.log(P); sP=math.sqrt(P)
random.seed(5)
for trial in range(6):
    N=2*random.randrange(X//2,X); K=math.log(N)/L; sN=math.sqrt(N); eta=1/60
    D=[];med=0;smean=0;med_all=0;nosmall_med=[]
    for l in I:
        f=fac(N-l); s=sum(v*math.log(q) for q,v in f.items() if q<=sP)/L; smean+=s
        m=sum(1 for q in f if sP<q<=sN); med_all+=m
        if s<K-1-eta: D.append(l); med+=m
    print(f"K={K:.3f} mean s={smean/len(I):.3f} |D|/|I|={len(D)/len(I):.3f} (Markov>= {1-0.5/(K-1-eta):.3f}) medium incid. on D / |D| = {med/len(D):.3f}  all rows avg medium = {med_all/len(I):.3f} (log K={math.log(K):.3f})")
