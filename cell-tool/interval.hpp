#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <cstdint>
#include <bit>
#include <cfenv>
#include <array>
#include <iostream>
#include <iomanip>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
inline void require(bool cond,const char* msg){if(!cond) throw runtime_error(msg);}
inline double up(double a){
    if(a==0) return numeric_limits<double>::denorm_min();
    return bit_cast<double>(bit_cast<uint64_t>(a)+(a>0?1:-1));
}
inline double dn(double a){return -up(-a);}
inline void init(){
    require(fegetround()==FE_TONEAREST && up(1)>1 && dn(-1)<-1,"floating point mode");
    volatile double u=up(0);
    require(u>0 && u*2>u,"subnormal handling");
}
// Endpoints passed in pairs are exact binary64. A lone number denotes a
// decimal literal, inflated by a neighbour unless integral and below 2^53 in magnitude.
struct I{
    double a,b;
    I(double x,double y):a(x),b(y){require(x<=y && isfinite(x) && isfinite(y),"invalid interval");}
    I(double x=0):I(x==trunc(x)&&abs(x)<0x1p53?x:dn(x),x==trunc(x)&&abs(x)<0x1p53?x:up(x)){}
    double mid()const{return .5*(a+b);}
    double width()const{return up(b-a);}
    bool has(double x)const{return a<=x && x<=b;}
};
inline ostream& operator<<(ostream& os,I x){return os<<'['<<x.a<<','<<x.b<<']';}
inline I pt(double x){return I(x,x);}
inline I hull(I x,I y){return {min(x.a,y.a),max(x.b,y.b)};}
inline I meet(I x,I y){return {max(x.a,y.a),min(x.b,y.b)};}
inline I low(I x,double a){return {max(x.a,a),x.b};}
inline I high(I x,double b){return {x.a,min(x.b,b)};}
inline I operator-(I x){return {-x.b,-x.a};}
inline I operator+(I x,I y){return {dn(x.a+y.a),up(x.b+y.b)};}
inline I operator-(I x,I y){return {dn(x.a-y.b),up(x.b-y.a)};}
inline I operator*(I x,I y){
    double a=x.a*y.a,b=x.a*y.b,c=x.b*y.a,d=x.b*y.b;
    return {dn(min(min(a,b),min(c,d))),up(max(max(a,b),max(c,d)))};
}
inline I operator/(I x,I y){
    require(y.a>0||y.b<0,"division straddles zero");
    return x*I(dn(1/y.b),up(1/y.a));
}
inline I sq(I x){
    double u=x.a*x.a,v=x.b*x.b;
    return {x.has(0)?0:dn(min(u,v)),up(max(u,v))};
}
inline I root(I x){
    require(x.a>=0,"negative radicand");
    return {max(0.,dn(sqrt(x.a))),up(sqrt(x.b))};
}
inline I absI(I x){return x.a>=0?x:x.b<=0?-x:I(0,max(-x.a,x.b));}
// exp(x/128), degree 16. On [-1/2,1/2] remainder <= 2/(2^17 17!) < 1e-19.
// Repeated squaring and monotonicity. No assumption about libm exp/log/pow.
inline I expAt(double x){
    require(abs(x)<=64,"exp range");
    if(abs(x)<1e-30)return I(dn(1),up(1));
    I y=pt(x/128.);
    require(y.a*128==x,"exp scaling underflow");
    I s=1;
    for(int k=16;k>0;--k)s=1+s*y/k;
    s=s+I(-1e-19,1e-19);
    for(int k=0;k<7;++k)s=sq(s);
    return s;
}
inline I ex(I x){return {expAt(x.a).a,expAt(x.b).b};}
// 2*atanh(z), z in [0,1/3]. Tail <= 2*z^37/(37*(1-z^2)).
inline I logCore(I z){
    I r=sq(z),s=I(1)/35;
    for(int k=33;k>0;k-=2)s=I(1)/k+s*r;
    return 2*z*s+I(0,2e-19);
}
inline I logAt(double x){
    require(x>0,"log domain");
    int k; double y=frexp(x,&k)*2;
    static const I ln2=logCore(I(1)/3);
    return (k-1)*ln2+logCore((pt(y)-1)/(pt(y)+1));
}
inline I ln(I x){return {logAt(x.a).a,logAt(x.b).b};}
inline I l1at(double x){
    require(x>=0,"log1p domain");
    if(x>1)return ln(1+pt(x));
    // For small x scale the tail with z to retain relative accuracy.
    I z=pt(x)/(2+pt(x)),r=sq(z),s=I(1)/35;
    for(int k=33;k>0;k-=2)s=I(1)/k+s*r;
    return low(2*z*(s+I(0,1e-18)),0);
}
inline I l1(I x){return {l1at(x.a).a,l1at(x.b).b};}
inline I power(I x,I y){return ex(y*ln(x));}
template<class F,class G> I branch(I x,I c,F left,G right){
    if(x.b<c.a)return left(x);
    if(x.a>c.b)return right(x);
    return hull(left(high(x,c.b)),right(low(x,c.a)));
}
inline I pos(I x){return {max(0.,x.a),max(0.,x.b)};}
