// C++17. Directed integer bounds for the tilted Selberg square.
// Compile with g++ -O3 -std=c++17 adaptive_sieve_20261219.cpp -o adaptive_sieve
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <cstdint>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using I=int64_t;
constexpr I T=100000000;
I floorQ(I x,I y){ assert(x>=0 && y>0);return x/y; }
I ceilQ(I x,I y){ assert(x>=0 && y>0 && x<INT64_MAX-y);return (x+y-1)/y; }
I mulD(I x,I y){ assert(x>=0 && y>=0 && (x==0 || y<INT64_MAX/x));return floorQ(x*y,T); }
I mulU(I x,I y){ assert(x>=0 && y>=0 && (x==0 || y<INT64_MAX/x));return ceilQ(x*y,T); }
I divD(I x,I y){assert(x>=0 && x<INT64_MAX/T);return floorQ(x*T,y);}
I divU(I x,I y){assert(x>=0 && x<INT64_MAX/T);return ceilQ(x*T,y);}
constexpr I c=T*84/100;
I f(I s,I u,bool up){
    I v=max<I>(0,s+u-T);
    assert(s>=0 && s<8*T/10 && u>=0 && u<8*T/10);
    I h= v==0 ? 0 : up ? divU(mulU(v,v),2*s) : divD(mulD(v,v),2*s);
    I a=T+h, b=s+(up ? floorQ(mulD(u,u),2) : ceilQ(mulU(u,u),2));
    return up ? T+mulU(c,a)-mulD(c,b) : T+mulD(c,a)-mulU(c,b);
}
I J(I l,I h){
    I x=mulU(h,h), y=mulD(l,l), v=max<I>(0,2*h-T);
    I plus=ceilQ(x,2)+ceilQ(mulU(mulU(v,v),v),6);
    I minus=floorQ(mulD(y,l),3)+floorQ(mulD(y,y),4);
    return T+mulU(mulU(c,c),plus-minus);
}
I price(I lo1,I hi1,I lo2,I hi2,I hi3){
    I m2=mulD(lo1,lo1)+lo2;
    I m3=mulU(mulU(hi1,hi1),hi1)+3*mulU(hi1,hi2)+hi3;
    I ans=INT64_MAX;
    for(I r=125*T/100;r<=150*T/100;r+=T/100) {
        I d=mulD(r,3*T-2*r);
        assert(d==mulU(r,3*T-2*r));
        I v=m3-2*mulD(d,m2)+mulU(mulU(d,d),hi1);
        I den=4*mulD(mulD(mulD(r,r),r),r-T);
        ans=min(ans,divU(v,den));
    }
    return ans;
}
void run(I a,I e0,I e1,int n){
    I g=T-a, full=0;
    vector<I> lo(n+1),hi(n+1),ul(n+1),uh(n+1),m(n+1);
    for (int i=0;i<=n;i++){
        lo[i]=floorQ(a*i,n);hi[i]=ceilQ(a*i,n);
        ul[i]=divD(2*(a-hi[i]),g-hi[i]);uh[i]=divU(2*(a-lo[i]),g-lo[i]);
    }
    for(int i=0;i<n;i++){
        I x=lo[i], X=hi[i+1], l1=0,h1=0,l2=0,h2=0,h3=0,pen=0,diag=0;
        for(int j=0;j<=i;j++){
            I y=lo[j], Y=hi[j+1], v=max<I>(0,x-Y), V=X-y;
            I s=divD(2*v,g-Y), S=divU(2*V,g-y);
            I F=f(s,ul[j+1],true), q=f(S,uh[j],false);
            I a0=T+divD(mulD(e0,v),T-mulD(e0,x));
            I a1=T+divU(mulU(e0,V),T-mulU(e0,X));
            I b=divD(mulD(mulD(2*s,mulD(q,q)),a0),g-y);
            I B=divU(mulU(mulU(2*S,mulU(F,F)),a1),g-Y);
            I z=mulD(b,v),Z=mulU(B,V);
            assert(b<=B && z<=Z && Z<=2*T);
            l1+=b; h1+=B; l2+=mulD(b,z); h2+=mulU(B,Z); h3+=mulU(mulU(B,Z),Z);
            if(i==j)diag=B; else pen+=mulU(B,m[j]);
        }
        auto up=[&](I z){return mulU(a,ceilQ(z,n));};
        auto down=[&](I z){return mulD(a,floorQ(z,n));};
        I first=down(l1);
        m[i]=up(h1);
        pen=up(pen+mulU(diag,m[i]));
        I cap=price(first,m[i],down(l2),up(h2),up(h3));
        I q=mulU(J(ul[i+1],uh[i]),T-mulD(e0,x));
        full+=divU(2*mulU(q,T-first+cap+pen),g-X);
    }
    I cost=mulU(a,ceilQ(full,n)), gap=T-mulU(g,e1)-cost;
    cout<<"alpha "<<a<<" min delta "<<mulD(a,e0)<<" gap "<<gap<<" in units 1/"<<T<<endl;
    assert(mulD(a,e0)>=8928000);
    assert(gap>160000);
}
int main(){
    int n=4096;
    assert(n>=256 && n<=100000);
    run(27900000,32000000,32100000,n);
    run(27820000,32100000,32300000,n);
    run(27650000,32300000,32700000,n);
    run(27310000,32700000,33333334,n);
}
