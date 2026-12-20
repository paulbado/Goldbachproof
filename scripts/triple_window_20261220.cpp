// Integer certificate for the exact three-factor deficit on [23055,26169].
// g++ -O3 -std=c++17 -fopenmp triple_window_20261220.cpp -o /tmp/triple_window
// OMP_NUM_THREADS=6 /tmp/triple_window
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions are part of the certificate
#endif

using namespace std;
using i64 = int64_t;
using wide = __int128_t;
using Vec = vector<int>;
constexpr int S=8192, F=1<<16, mod=998244353;
constexpr i64 J=1000000000;
constexpr int bound=63000; // screening level, in millionths
constexpr i64 fineUnit=i64(1)<<40, report=100000000000LL;
constexpr int targetP=23563, targetN=246032820;
constexpr i64 targetLo=6749370093LL, targetHi=6749370095LL;

int power(int a,int k) {
    i64 v=1;
    for(;k;k>>=1,a=i64(a)*a%mod) if(k&1) v=v*a%mod;
    return int(v);
}
void transform(Vec &v,bool inv) {
    for(int i=1,j=0;i<F;i++) {
        int bit=F/2;
        while(j&bit) {j^=bit; bit>>=1;}
        j^=bit;
        if(i<j) swap(v[i],v[j]);
    }
    for(int step=1;step<F;step*=2) {
        int w=power(3,(mod-1)/(2*step));
        if(inv) w=power(w,mod-2);
        for(int i=0;i<F;i+=step*2) {
            i64 z=1;
            for(int j=i;j<i+step;j++) {
                int x=v[j], y=z*v[j+step]%mod;
                v[j]=x+y<mod?x+y:x+y-mod;
                v[j+step]=x-y>=0?x-y:x-y+mod;
                z=z*w%mod;
            }
        }
    }
    if(inv) {
        int u=power(F,mod-2);
        for(int &x:v) x=i64(x)*u%mod;
    }
}

constexpr i64 unit=i64(1)<<50;
i64 logpart(int n,int d) {
    // 2 atanh(n/d) for 0<=n/d<=1/3. Return a lower bound at scale unit.
    assert(0<=n && 3*n<=d);
    i64 term=wide(unit)*n/d, tot=0;
    for(int k=1;k<=31;k+=2) {
        tot+=2*(term/k);
        term=wide(term)*n*n/(i64(d)*d);
    }
    return tot;
}

i64 fixedlog(int q) {
    int h=0;
    while((2<<h)<=q) ++h;
    i64 z=h*logpart(1,3)+logpart(q-(1<<h),q+(1<<h));
    assert(h<=14);
    // 0 <= unit*log(q) - z < 1500.
    return z;
}
int logweight(int q) {
    return int(wide(S)*fixedlog(q)/unit);
}

wide fifth(i64 a) {return wide(a)*a*a*a*a;}
wide cube(i64 a) {return wide(a)*a*a;}
int group(int q, int p) {return fifth(q)<=cube(p)?1:0;}

void verify(int A, int B) {
    assert(23055<=A && A<B && B<=26169);
    assert((mod-1)%F==0 && power(3,(mod-1)/2)==mod-1);
    for(int d=2;d*d<=mod;d++) assert(mod%d);
    Vec least(B+1),omega(B+1),pr;
    for(int p=2;p<=B;p++) if(!least[p]) {
        pr.push_back(p);
        for(int j=p;j<=B;j+=p) if(!least[j]) least[j]=p;
    }
    for(int j=2;j<=B;j++) omega[j]=1+omega[j/least[j]];

    vector<Vec> key(2,Vec(F)),cum(2,Vec(B+1));
    for(int j=2;j<=B;j++) for(int k=0;k<2;k++) {
        bool good=omega[j]==3 && least[j]>2+k;
        cum[k][j]=cum[k][j-1]+good;
        if(j<=A && good) key[k][j/2]=1;
    }
    assert(i64(cum[0][A])*21*S<mod);
    for(auto &v:key) transform(v,false);
    vector<pair<int,int>> q0[2],extra;
    vector<i64> reference(B+1), rs(2);
    int last=0;
    for(int p=A;p<=B;p++) {
        while(last<int(pr.size()) && pr[last]<=p) {
            int q=pr[last++]; if(q*q<=A) continue;
            int z=logweight(q);
            rs[group(q,A)]+=(J*(z+2)+q-1)/q;
            if(q*q>B) {
                if(q<=A) q0[group(q,B)].push_back({q,z});
                else extra.push_back({q,z});
            }
        }
        reference[p]=rs[0]*cum[0][p]+rs[1]*cum[1][p];
    }

    const int first=9000000, lastN=345000000;
    // This rectangle contains the entire target band at every P in [A,B].
    assert(cube(2*first)<=fifth(A) && B*B<=2*lastN);
    // Bounds for each p <= P < p+1, refined when an entire block cannot decide.
    vector<wide> fine(B+1);
    vector<i64> weight(B+1);
    for(int q:pr) weight[q]=wide(fineUnit)*fixedlog(q)/unit;
    for(int p=A;p<=B;p++) for(int q:pr) {
        if(q>p) break;
        if(q*q<=p) continue;
        fine[p]+=(wide(J)*(weight[q]+3)+q-1)/q*cum[group(q,p)][p];
    }
    Vec retire(B+1,B);
    for(int q:pr) {
        // A multiple of 3 requires q^5 > (p+1)^3 in the lower count.
        if(fifth(q)>cube(B+1)) continue;
        int a=A-1,b=B;
        while(b-a>1) {
            int u=(a+b)/2;
            if(fifth(q)>cube(u+1)) a=u;
            else b=u;
        }
        retire[q]=a;
    }
    const int midpad=A/2, count=F-midpad;
    int blocks=(lastN-first+count)/count;
    Vec lastCheck(blocks),answers(blocks),firstPass(blocks),checks(blocks),where(blocks);
    vector<i64> other(blocks), peak(blocks);
    auto up = [&](i64 x,int p) {
        // units 1e-6. x is the lower log mass at scale S.
        i64 den=J*S*p;
        return int((wide(reference[p]-x*J)*1000000+den-1)/den);
    };
    #pragma omp parallel for schedule(dynamic,1)
    for(int r=0;r<blocks;r++) {
        int start=first+r*count, stop=min(lastN+1,start+count);
        int base=start-1-midpad;
        Vec total(F);
        for(int k=0;k<2;k++) {
            Vec v(F);
            for(auto [q,z]:q0[k]) {
                // Complement 2j+1. Its index j starts at base.
                int h=((q-1)/2-base%q+q)%q;
                for(;h<F;h+=q) v[h]+=z;
            }
            transform(v,false);
            for(int j=0;j<F;j++) total[j]=(total[j]+i64(v[j])*key[k][j])%mod;
        }
        transform(total,true);
        for(int m=start;m<stop;m++) {
            int N=2*m;
            i64 x=total[m-1-base];
            if(m==start || m==stop-1) {
                i64 check=0;
                for(int k=0;k<2;k++) for(auto [q,z]:q0[k])
                    for(int n=N%q;n<=A;n+=q) if(omega[n]==3 && least[n]>2+k)
                        check+=z;
                assert(check==x);
            }
            int crude=up(x,B);
            if(crude>0) crude=(i64(crude)*B+A-1)/A;
            firstPass[r]=max(firstPass[r],crude);
            int best=crude;
            if(crude>=bound) {
                checks[r]++;
                Vec inc(B-A+1);
                for(int k=0;k<2;k++) for(auto [q,z]:q0[k]) {
                    int n=A+1+(N-A-1)%q;
                    for(;n<=B;n+=q) if(omega[n]==3 && least[n]>2+k)
                        inc[n-A]+=z;
                }
                for(auto [q,z]:extra)
                    for(int n=N%q;n<=B;n+=q) if(omega[n]==3 && least[n]>2)
                        inc[max(q,n)-A]+=z;
                best=0;
                for(int p=A;p<=B;p++) {
                    x+=inc[p-A];
                    best=max(best,up(x,p));
                }
            }
            if(best>=bound) {
                lastCheck[r]++;
                // Independent direct count, active from max(n,q) to q^2-1
                // and subject to the retirement cutoff when 3 divides n.
                vector<i64> delta(B-A+2);
                for(int q:pr) if(q*q>A) {
                    i64 z=weight[q];
                    for(int n=N%q;n<=B;n+=q) if(omega[n]==3 && least[n]>2) {
                        int a=max(A,max(q,n)), b=min(B,q*q-1);
                        if(least[n]==3) b=min(b,retire[q]);
                        if(a<=b) {delta[a-A]+=z;delta[b+1-A]-=z;}
                    }
                }
                i64 direct=0;
                best=0;
                for(int p=A;p<=B;p++) {
                    direct+=delta[p-A];
                    wide den=wide(J)*fineUnit*p;
                    wide numerator=fine[p]-wide(direct)*J;
                    i64 upper=(numerator*report+den-1)/den;
                    best=max(best,int((numerator*1000000+den-1)/den));
                    if(N==targetN && p==targetP) {
                        assert(least[p]==p);
                        assert(cube(N)>=fifth(p) && N<=p*p);
                        wide lower=0;
                        for(int q:pr) if(q*q>p && q<=p) {
                            assert(group(q,p)==group(q,p+1));
                            int k=group(q,p);
                            lower+=(wide(J)*weight[q]/q)*cum[k][p];
                            for(int n=N%q;n<=p;n+=q) if(omega[n]==3 && least[n]>2+k)
                                lower-=wide(J)*(weight[q]+3);
                        }
                        assert(lower*report>wide(targetLo)*den);
                        assert(upper<=targetHi);
                        peak[r]=upper;
                    } else {
                        other[r]=max(other[r],upper);
                        assert(upper<targetLo);
                    }
                }
            }
            if(best>answers[r]) {answers[r]=best;where[r]=N;}
        }
    }
    i64 num=0,num2=0;
    for(int n:lastCheck) num2+=n;
    for(int n:checks) num+=n;
    int r=max_element(answers.begin(),answers.end())-answers.begin();
    cout<<"P in ["<<A<<","<<B<<"], heights "<<2*first<<" through "<<2*lastN<<" by 2, count "
        <<lastN-first+1<<", blocks "<<blocks<<"\n";
    cout<<"Core counts "<<cum[0][A]<<' '<<cum[1][A]<<", crude cap "
        <<*max_element(firstPass.begin(),firstPass.end())<<", refined "<<num<<" heights, direct "<<num2<<" heights\n";
    cout<<"Final upper bound "<<answers[r]<<" millionths, attained as a bound at "
        <<where[r]<<"\n"<<flush;
    i64 special=*max_element(peak.begin(),peak.end());
    assert((special!=0)==(A<=targetP && targetP<=B));
    cout<<"Top direct cap outside target bin "<<*max_element(other.begin(),other.end())
        <<"; target bin cap "<<special<<" (units 1e-11)"<<endl;
    assert(answers[r]<67500);
}


int main() {
    // P^.069 >= 2 and P^.108 < 3 throughout this interval.
    // Check the four boundary inequalities by directed logarithms.
    auto smaller=[](int a,int x,int b,int y) {
        return a*(fixedlog(x)+1500)<b*fixedlog(y);
    };
    assert(smaller(1000,2,69,23055) && smaller(108,26169,1000,3));
    assert(smaller(1000,3,112,23055) && smaller(125,26169,1000,5));
    assert(30*(fixedlog(2)+1500)<21*unit && 690000000<(1<<30));
    int edge[]={23055,23500,24000,24500,25000,25500,26000,26169};
    for(int j=0;j<7;j++) verify(edge[j],edge[j+1]);
}
