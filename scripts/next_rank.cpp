// Check every even N between 4*10^18 (exclusive) and (2,000,000,011)^2 (exclusive).
// g++ -O3 -std=c++17 -fopenmp -Wall -Wextra next_rank.cpp -o /tmp/next_rank
// OMP_NUM_THREADS=8 /tmp/next_rank
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error "This certificate requires assertions"
#endif
using u64 = uint64_t;
using u32 = uint32_t;
using std::vector;
constexpr u64 P=2000000011ULL, X=4000000000000000000ULL, F=X+2;
constexpr u64 H=(P*P-1-X)/2;
constexpr u32 cap=9781, gap=(cap-3)/2, chunk=1U<<27;
constexpr u32 K=(H+chunk-1)/chunk;
static_assert(H==22000000060ULL && F+2*(H-1)==P*P-1 && F-cap>P);

bool prime(u64 a){
    for(u64 d=2;d*d<=a;++d) if(a%d==0) return false;
    return a>=2;
}

vector<u32> divisors(){
    vector<bool> ok((P+1)/2,true);
    for(u64 p=3;p*p<=P;p+=2) if(ok[p/2])
        for(u64 i=p*p/2;i<ok.size();i+=p) ok[i]=false;
    vector<u32> out;
    out.reserve(100000000);
    for(u32 p=3;p<=P;p+=2) if(ok[p/2]) out.push_back(p);
    assert(out.back()==P);
    return out;
}

struct Record {u32 maxp=0; u64 at=0; u64 hits=0;};
inline void clear(u64* s,u32 k){ s[k>>6]&=~(1ULL<<(k&63)); }
inline u32 start(u64 low,u32 p){
    u32 x=low%p;
    u32 delta=x?p-x:0;
    if(delta&1) delta+=p;
    return delta/2;
}
Record check(u64 offset, u32 n, const vector<u32>& pr, const vector<u32>& ell){
    const u64 first=F+2*offset, low=first-cap;
    const u32 end=n+gap;
    vector<u64> mask((end+63)/64+1,~0ULL);
    u64* bits=mask.data();
    // Process small divisors in cache-sized blocks.
    const u32 block=1U<<19;
    const u32 cut=std::upper_bound(pr.begin(),pr.end(),131072U)-pr.begin();
    vector<u32> pos(cut);
    for(u32 i=0;i<cut;++i) pos[i]=start(low,pr[i]);
    for(u32 s=0;s<end;s+=block){
        u32 stop=std::min(s+block,end);
        for(u32 j=0;j<cut;++j){
            u32 p=pr[j], t=pos[j];
            for(;t<stop;t+=p) clear(bits,t);
            pos[j]=t;
        }
    }
    for(u32 i=cut;i<pr.size();++i){
        const u32 p=pr[i];
        for(u32 t=start(low,p);t<end;t+=p) clear(bits,t);
    }
    // At position i, the odd complement is low+2*(i+(cap-p)/2).
    Record r;
    for(u32 i=0;i<n;i+=64){
        u32 len=std::min(64U,n-i);
        u64 todo=len==64?~0ULL:((1ULL<<len)-1);
        for(u32 p:ell){
            const u32 j=i+(cap-p)/2, k=j>>6, shift=j&63;
            u64 valid=bits[k]>>shift;
            if(shift) valid|=bits[k+1]<<(64-shift);
            u64 kept=todo&~valid;
            if(!kept){
                if(p>r.maxp){
                    r.maxp=p;
                    r.at=first+2ULL*(i+__builtin_ctzll(todo));
                }
                r.hits+=len;
                break;
            }
            todo=kept;
        }
    }
    assert(r.hits==n);
    return r;
}
int main(){
    assert(prime(P));
    for(u64 x=2000000001;x<P;x+=2) assert(!prime(x));
    vector<u32> pr=divisors(),ell;
    for(u32 p:pr) {if(p>cap) break;ell.push_back(p);}
    printf("next prime %llu, odd sieving primes %zu, odd indices %zu, chunks %u\n",
           (unsigned long long)P,pr.size(),ell.size(),K);
    fflush(stdout);
    vector<Record> records(K);
    u32 done=0;
    #pragma omp parallel for schedule(dynamic,1)
    for(u32 j=0;j<K;++j){
        u64 offset=u64(chunk)*j;
        u32 n=std::min<u64>(H-offset,chunk);
        records[j]=check(offset,n,pr,ell);
        #pragma omp critical
        {
            ++done;
            if(done%8==0 || done==K){
                printf("%u/%u chunks complete\n",done,K);
                fflush(stdout);
            }
        }
    }
    Record all;
    for(const auto& r:records){
        if(r.maxp>all.maxp) {all.maxp=r.maxp; all.at=r.at;}
        all.hits+=r.hits;
    }
    assert(all.hits==H);
    printf("N = %llu..%llu by 2, count %llu, max least summand %u at %llu\n",
           (unsigned long long)F,(unsigned long long)(P*P-1),
           (unsigned long long)all.hits,all.maxp,(unsigned long long)all.at);
}
