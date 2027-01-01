#pragma once
// Independent interval implementation for a second arithmetic replay.
#include <algorithm>
#include <limits>
#include <cmath>
#include <cfenv>
#include <array>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <bit>
#include <cstdint>
using namespace std;
inline void require(bool ok,const char* what){if(!ok)throw runtime_error(what);}
inline double dn(double x){return std::nextafter(x,-INFINITY);}
inline double up(double x){return std::nextafter(x, INFINITY);}
inline void init(){
  volatile double z=0, a=up(z);
  require(fegetround()==FE_TONEAREST && a>0 && 2*a>a && dn(a)==0,"machine");
}
struct I{
 double a,b;
 I(double l,double h):a(l),b(h){require(isfinite(l)&&isfinite(h)&&l<=h,"bad box");}
 I(double x=0):a(x),b(x){
   require(isfinite(x),"not finite");
   if(fabs(x)>=9007199254740992. || x!=floor(x)){a=dn(x);b=up(x);}
 }
 bool has(double y)const{return !(y<a||y>b);}
 double mid()const{return a*.5+b*.5;}
 double width()const{return up(b-a);}
};
inline ostream& operator<<(ostream& o,I x){return o<<'['<<x.a<<','<<x.b<<']';}
inline I pt(double x){return {x,x};}
inline I hull(I x,I y){return {min(y.a,x.a),max(y.b,x.b)};}
inline I meet(I x,I y){return {max(y.a,x.a),min(y.b,x.b)};}
inline I low(I x,double c){return {max(c,x.a),x.b};}
inline I high(I x,double c){return {x.a,min(c,x.b)};}
inline I pos(I x){return hull(pt(max(0.,x.a)),pt(max(0.,x.b)));}
inline I operator-(I x){return {-x.b,-x.a};}
inline I out(double x,double y){return {dn(x),up(y)};}
inline I operator+(I u,I v){return out(v.a+u.a,v.b+u.b);}
inline I operator-(I u,I v){return u+(-v);}
inline I operator*(I u,I v){
 if(u.a>=0){
   if(v.a>=0)return out(u.a*v.a,u.b*v.b);
   if(v.b<=0)return out(u.b*v.a,u.a*v.b);
   return out(u.b*v.a,u.b*v.b);
 }
 if(u.b<=0){
   if(v.a>=0)return out(u.a*v.b,u.b*v.a);
   if(v.b<=0)return out(u.b*v.b,u.a*v.a);
   return out(u.a*v.b,u.a*v.a);
 }
 if(v.a>=0)return out(u.a*v.b,u.b*v.b);
 if(v.b<=0)return out(u.b*v.a,u.a*v.a);
 return out(min(u.a*v.b,u.b*v.a),max(u.b*v.b,u.a*v.a));
}
inline I operator/(I u,I v){
 if(v.b<0){u=-u;v=-v;}
 require(v.a>0,"singular quotient");
 return out(u.a/(u.a<0?v.a:v.b),u.b/(u.b<0?v.b:v.a));
}
inline I absI(I x){return x.has(0)?I(0,max(-x.a,x.b)):hull(pt(fabs(x.a)),pt(fabs(x.b)));}
inline I sq(I x){auto y=absI(x);return low(y*y,0);}
inline I root(I x){
 require(x.a>=0,"sqrt");return low(out(sqrt(x.a),sqrt(x.b)),0);
}
// Proved separately by rational sums in constants.py
constexpr double logtwo=0x1.62e42fefa39efp-1;
inline I exponent(double a){
 require(fabs(a)<=64,"exp input");
 const int k=int(round(a/logtwo));
 const I r=pt(a)-I(k)*I(logtwo,0x1.62e42fefa39f0p-1);
 require(max(abs(r.a),abs(r.b))<=.375,"reduce exp");
 // degree 17. The remaining series is bounded by 2*(3/8)^18 / 18!.
 I y=1;
 for(int n=17;n>0;n--)y=1+(r*y)/n;
 return (y+I(-1e-22,1e-22))*pt(ldexp(1.,k));
}
inline I ex(I x){return {exponent(x.a).a,exponent(x.b).b};}
inline I oddSeries(I z){
 require(max(abs(z.a),abs(z.b))<=.1875,"log reduction");
 I z2=z*z;
 I s=I(1)/29;
 for(int i=27;i>0;i-=2)s=z2*s+I(1)/i;
 return z*2*(s+I(0,1e-22));
}
inline I logval(double x){
 require(x>0,"log input");
 int k;double q=frexp(x,&k);
 if(q<.7071067811865476){q*=2;--k;}
 return I(k)*I(logtwo,0x1.62e42fefa39f0p-1)+oddSeries((pt(q)-1)/(pt(q)+1));
}
inline I ln(I x){return {logval(x.a).a,logval(x.b).b};}
inline I plusval(double a){
 require(a>=0,"log one plus input");
 if(a>=.375)return ln(pt(a)+1);
 return low(oddSeries(pt(a)/(pt(a)+2)),0);
}
inline I l1(I x){return {plusval(x.a).a,plusval(x.b).b};}
inline I power(I x,I y){return ex(ln(x)*y);}
template<class L,class R> I branch(I x,I y,L f,R g){
 if(x.a<=y.b){
   I a=f(high(x,y.b));
   if(x.b>=y.a)return hull(a,g(low(x,y.a)));
   return a;
 }
 return g(x);
}
