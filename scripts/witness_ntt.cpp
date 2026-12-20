// Exact counts at consecutive even heights. Compile with assertions enabled.
// g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra scripts/witness_ntt.cpp -o /tmp/witness_ntt
// OMP_NUM_THREADS=8 /tmp/witness_ntt
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error "This verification requires assertions"
#endif
using u32=std::uint32_t;
using u64=std::uint64_t;
using std::vector;
constexpr u32 mod=2013265921U, gen=31;
constexpr u32 n=1U<<27, countN=1U<<25, w=n-countN;
constexpr u32 cap=2*w+3, B=307;
constexpr u64 base=2000000011ULL;
constexpr u64 first=base*base+1, last=first+2*(countN-1);
constexpr u64 low=first-cap, high=last-3;
static_assert(high==low+2*(n-1) && (low&1) && cap<base);
static_assert((base+1)*(base+1)>high && low/B>base);
static_assert(mod*2ULL < (1ULL<<32) && mod>n && (mod-1)%n==0);
inline u32 mul(u32 a,u32 b){return u64(a)*b%mod;}
inline u32 add(u32 a,u32 b){u32 t=a+b;return t<mod?t:t-mod;}
inline u32 sub(u32 a,u32 b){return a>=b?a-b:a+mod-b;}
u32 power(u32 x,u32 k){
    u32 a=1;
    for(;k;k>>=1,x=mul(x,x)) if(k&1)a=mul(a,x);
    return a;
}
vector<u32> prime_list(){
    for(u64 d=2;d*d<=mod;++d)assert(mod%d);
    vector<bool> f((base+1)/2,true);
    for(u64 p=3;p*p<=base;p+=2)if(f[p/2])
        for(u64 j=p*p/2;j<f.size();j+=p)f[j]=false;
    vector<u32> pr;
    pr.reserve(100000000);
    for(u32 p=3;p<=base;p+=2)if(f[p/2])pr.push_back(p);
    assert(pr.back()==base);
    return pr;
}
// Output flags for low+2j=b*q. Make a separate sorted list for each b.
// The first odd multiple of b >= low corresponds to q0.
vector<unsigned char> witnesses(const vector<u32>& pr){
    vector<vector<u32>> indices((B+1)/2);
    #pragma omp parallel for schedule(dynamic,1)
    for(u32 k=0;k<indices.size();++k){
        u32 b=2*k+1;
        u64 q0=(low+b-1)/b;
        if(!(q0&1))++q0;
        u64 q1=high/b;
        assert(q0>base && q0<=q1 && (q0*b-low)%2==0);
        u32 length=1+(q1-q0)/2;
        vector<u64> ok((length+63)/64,~0ULL);
        for(u32 p:pr){
            if(u64(p)*p>q1)break;
            u32 rem=q0%p, r=rem?p-rem:0;
            if(r&1)r+=p;
            for(u32 j=r/2;j<length;j+=p)ok[j/64]&=~(1ULL<<(j%64));
        }
        auto& out=indices[k];
        u64 j0=(q0*b-low)/2;
        for(u32 j=0;j<length;++j)if((ok[j/64]>>(j%64))&1){
            u64 v=j0+u64(b)*j;
            assert(v<n);
            out.push_back(v);
        }
    }
    vector<unsigned char> mark(n);
    for(auto& list:indices)for(u32 v:list){
        assert(mark[v]==0);
        mark[v]=1;
    }
    return mark;
}
// Forward transform by decimation in frequency, inverse by decimation
// in time. Twiddle factors with step n/(2h) stored contiguously at h.
void roots(vector<u32>& r, bool inverse){
    u32 g=power(gen,(mod-1)/n);
    assert(power(g,n)==1 && power(g,n/2)==mod-1);
    if(inverse)g=power(g,mod-2);
    constexpr u32 step=8192;
    #pragma omp parallel for schedule(static)
    for(u32 a=0;a<n/2;a+=step){
        u32 t=power(g,a);
        for(u32 i=a;i<a+step;++i,t=mul(t,g))r[n/2+i]=t;
    }
    for(u32 h=n/4;h;h/=2){
        #pragma omp parallel for schedule(static)
        for(u32 i=0;i<h;++i)r[h+i]=r[2*h+2*i];
    }
}
template<bool inverse>
void transform(vector<u32>& x,const vector<u32>& r){
    for(u32 h=inverse?1:n/2;h>0 && h<n;h=inverse?h*2:h/2){
        const u32 span=std::min(4096U,h);
        #pragma omp parallel for schedule(static)
        for(u32 j=0;j<n/2;j+=span){
            const u32 a=j&(h-1), left=2*(j-a)+a;
            u32 *u=x.data()+left,*v=u+h;
            const u32 *z=r.data()+h+a;
            for(u32 t=0;t<span;++t){
                u32 c=u[t], d=v[t];
                if constexpr(inverse)d=mul(d,z[t]);
                u[t]=add(c,d);
                v[t]=inverse?sub(c,d):mul(sub(c,d),z[t]);
            }
        }
    }
}
int main(){
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    auto pr=prime_list();
    auto ell_end=std::upper_bound(pr.begin(),pr.end(),cap);
    u32 m=ell_end-pr.begin();
    std::printf("odd primes %zu, indices %u, cap %u\n",pr.size(),m,cap);
    auto mark=witnesses(pr);
    u64 hits=std::count(mark.begin(),mark.end(),1);
    std::printf("marked %llu, odd multipliers through %u\n",(unsigned long long)hits,B);
    vector<u32> x(n),y(mark.begin(),mark.end()),r(n);
    for(u32 i=0;i<m;++i)x[(pr[i]-3)/2]=1;
    roots(r,false);
    transform<false>(x,r);
    transform<false>(y,r);
    assert(x[0]==m && y[0]==hits);
    #pragma omp parallel for schedule(static)
    for(u32 j=0;j<n;++j)x[j]=mul(x[j],y[j]);
    roots(r,true);
    transform<true>(x,r);
    const u32 norm=power(n,mod-2);
    u64 sum=0;
    for(u32 j=0;j<n;++j){
        x[j]=mul(x[j],norm);
        assert(x[j]<=m);
        sum+=x[j];
    }
    assert(sum==u64(m)*hits);
    u32 worst=std::min_element(x.begin()+w,x.end())-x.begin();
    u64 total=0;
    for(u32 j=w;j<n;++j)total+=x[j];
    std::printf("even N %llu..%llu, heights %u, total %llu\n",
                (unsigned long long)first,(unsigned long long)last,countN,(unsigned long long)total);
    std::printf("minimum %u at N %llu\n",x[worst],(unsigned long long)(first+2*(worst-w)));
    for(u32 j:{w,w+1,w+countN/3,w+countN/2,n-2,n-1,worst}){
        u32 c=0;
        for(u32 i=0;i<m;++i)c+=mark[j-(pr[i]-3)/2];
        assert(c==x[j]);
        std::printf("direct %llu %u\n",(unsigned long long)(first+2*(j-w)),c);
    }
    assert(total==64771895219594ULL && x[worst]==1786578);
    assert(first+2*(worst-w)==4000000044033857026ULL);
    assert(u64(x[worst])*37*100000>23*145000000000ULL);
}
