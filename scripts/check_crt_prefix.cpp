// Rigorous integer checks for the actual prime-index crossing at fixed P.
// g++ -std=c++17 -O3 -fopenmp -Wall -Wextra check_crt_prefix.cpp -o /tmp/crtp
// OMP_NUM_THREADS=6 /tmp/crtp 4001 5003
// Optional longer run with 10007. The procedure assumes at most one crossing.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error "Enable assertions"
#endif

using I = std::int64_t;
using Wide = __int128;
constexpr I H = 1000000000000LL;

struct Interval { I lo, hi; };

// H times log((b+a)/(b-a)) with 0 <= a/b <= 1/3. The floor recurrence
// underestimates the scaled odd powers by less than 9/8. Each of the
// 17 doubled terms loses less than 2*(9/8+1). The tail starting at
// degree 35 costs at most 2*H*(1/3)^35*9/(8*35) < 1.
Interval series(I a, I b){
    assert(a>=0 && 3*a<=b && b<21000);
    I t=H*a/b, s=0;
    for(int j=1;j<=33;j+=2){
        s+=2*(t/j);
        t=I(Wide(t)*a*a/(b*b));
    }
    return {s,s+74};
}
Interval logarithm(int n){
    int e=0, u=1;
    while(2*u<=n){u*=2; ++e;}
    Interval a=series(1,3), b=series(n-u,n+u);
    return {a.lo*e+b.lo,a.hi*e+b.hi};
}
Wide power(int x, int e){
    Wide r=1;
    while(e--) r*=x;
    return r;
}
bool cutoff(int q, int P){
    // q^250 <= P^249 iff q^250/P^250 <= 1/P.
    // The logarithm comparison below is made with disjoint intervals.
    auto x=logarithm(q), y=logarithm(P);
    if(250*x.hi<=249*y.lo) return true;
    assert(250*x.lo>249*y.hi);
    return false;
}

struct Column{
    int q;
    Interval logq,base;
    std::vector<int> count;
};
void run(int P){
    assert(P>=31 && P<=10007);
    std::vector<int> idx;
    for(int n=3;n<=P;n+=2){
        bool ok=true;
        for(int p:idx){
            if(p*p>n) break;
            if(n%p==0){ok=false; break;}
        }
        if(ok) idx.push_back(n);
    }
    int m=int(idx.size()), ncut=0;
    std::vector<Column> cols;
    Interval total={0,0}, logP=logarithm(P);
    for(int q:idx) if(q*q>P){
        auto l=logarithm(q);
        total.lo+=m*l.lo/q;
        total.hi+=(m*l.hi+q-1)/q;
        Column c={q,l,total,std::vector<int>(q)};
        for(int p:idx) ++c.count[p%q];
        cols.push_back(std::move(c));
        if(cutoff(q,P)) ++ncut;
    }
    const Wide denom=Wide(H)*H*P;
    const I mustCross=I((denom+logP.lo-1)/logP.lo);
    const I mayCross=I((denom+logP.hi-1)/logP.hi);
    int first=2, right=P*P/2;
    while(first<right){
        int mid=(first+right)/2;
        if(power(2*mid,3)>=power(P,5)) right=mid;
        else first=mid+1;
    }
    first*=2;
    assert(power(first,3)>=power(P,5) && power(first-2,3)<power(P,5));
    const int M=(P*P-first)/2+1;
    constexpr int B=8192;
    std::vector<std::pair<int,int>> E;
    I top=0;
    // A row has at most three distinct divisors above sqrt(P) per
    // prime index, so the running sum is bounded by 3*m*logP.hi.
    assert(3*m*logP.hi<INT64_MAX/2);
    #pragma omp parallel for schedule(dynamic,1) reduction(max:top)
    for(int a=0;a<M;a+=B){
        int n=std::min(B,M-a);
        std::vector<I> sum(n);
        for(int k=0;k<ncut;++k){
            const auto &c=cols[k];
            int q=c.q, rem=(first+2*a)%q;
            const I limit=mayCross+c.base.lo;
            for(int j=0;j<q;++j){
                int count=c.count[rem];
                rem+=2;
                if(rem>=q) rem-=q;
                if(!count) continue;
                const I increment=count*c.logq.hi;
                for(int i=j;i<n;i+=q){
                    if(sum[i]<0) continue;
                    sum[i]+=increment;
                    top=std::max(top,sum[i]-c.base.lo);
                    if(sum[i]>=limit){
                        // Recompute the lower endpoint only for candidates.
                        int N=first+2*(a+i);
                        I low=0;
                        for(int d=0;d<=k;++d)
                            low+=cols[d].logq.lo*cols[d].count[N%cols[d].q];
                        assert(low-c.base.hi>=mustCross);
                        sum[i]=-1;
                        #pragma omp critical
                        E.emplace_back(N,k);
                    }
                }
            }
        }
    }
    assert(E.size()<=1);
    std::cout<<"P "<<P<<" heights "<<M<<" first "<<first<<" crossings "<<E.size()<<'\n';
    if(E.empty()){
        // A step without an incidence can only decrease the prefix.
        assert(top<mayCross);
        std::cout<<"all prefixes <= "<<top<<"/"<<H*P
                 <<", threshold >= "<<H<<"/"<<logP.hi<<'\n';
    }else{
        int N=E[0].first, k=E[0].second;
        // No other height crosses, so no modulus is deleted.
        Wide lo=0,hi=0;
        I a=0,b=0;
        for(int d=k+1;d<int(cols.size());++d){
            const auto &c=cols[d];
            I mult=I(c.count[N%c.q])*c.q-m;
            I v=mult*(mult<0?c.logq.hi:c.logq.lo)/c.q-1;
            I w=mult*(mult<0?c.logq.lo:c.logq.hi)/c.q+1;
            auto t=std::minmax({Wide(a)*v,Wide(a)*w,Wide(b)*v,Wide(b)*w});
            lo+=2*t.first; hi+=2*t.second;
            a+=v; b+=w;
        }
        const Wide D=Wide(P)*H*P*H;
        assert(lo<=hi && 25*hi<11*D);
        // Divide by D first to avoid overflowing a 128-bit product.
        const Wide step=D/1000000000;
        assert(D==step*1000000000);
        std::cout<<"N "<<N<<" t "<<cols[k].q<<" C * 10^9 in ["
                 <<I(lo/step)-1<<", "<<I(hi/step)+1<<"]\n";
    }
}
int main(int argc,char**argv){
    if(argc==1){run(4001);run(5003);}
    for(int i=1;i<argc;++i) run(std::stoi(argv[i]));
}
