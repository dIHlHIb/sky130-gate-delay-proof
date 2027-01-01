// Independent seven-voltage forward enclosure. No project headers or generated cards.
// Only for the two fixed geometries and switches documented in DEVICE.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif

double down(double x){return nextafter(x,-INFINITY);}
double up(double x){return nextafter(x,INFINITY);}
struct A {
    double l,h;
    A(double a,double b):l(a),h(b){assert(isfinite(a)&&isfinite(b)&&a<=b);}
    A(double x=0):A(x,x){if(trunc(x)!=x||abs(x)>=1e15){l=down(x);h=up(x);}}
    bool zero()const{return l<=0&&h>=0;}
};
ostream& operator<<(ostream& o,A a){return o<<'['<<a.l<<','<<a.h<<']';}
A point(double x){return {x,x};}
A both(A x,A y){return {min(x.l,y.l),max(x.h,y.h)};}
A cut(A x,A y){return {max(x.l,y.l),min(x.h,y.h)};}
A above(A x){return {max(0.,x.l),max(0.,x.h)};}
A plusminus(A x){return {-x.h,x.h};}
A operator-(A x){return {-x.h,-x.l};}
A operator+(A x,A y){return {down(x.l+y.l),up(x.h+y.h)};}
A operator-(A x,A y){return x+(-y);}
A operator*(A x,A y){
    auto [a,b]=minmax({x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h});
    return {down(a),up(b)};
}
A operator/(A x,A y){
    assert(!y.zero());
    auto [a,b]=minmax({x.l/y.l,x.l/y.h,x.h/y.l,x.h/y.h});
    return {down(a),up(b)};
}
A rad(A x){assert(x.l>0);return {down(sqrt(x.l)),up(sqrt(x.h))};}
A sqr(A x){A q=x*x;return x.zero()?above(q):q;}
A e1(double x){
    assert(abs(x)<=64);
    A z=point(x)/1024, term=1, sum=1;
    for(int j=1;j<=12;j++){term=term*z/j;sum=sum+term;}
    sum=sum+plusminus(1e-24); // 2 / (16^13 13!)
    for(int j=0;j<10;j++)sum=sum*sum;
    return sum;
}
A exponential(A x){return {e1(x.l).l,e1(x.h).h};}
A series(A z,int last,A tail){
    A s=0;
    for(int j=last;j>=1;j-=2)s=s*z*z+A(1)/j;
    return 2*z*s+plusminus(tail);
}
A log1(double x){
    assert(x>0);
    int k;
    A m=point(frexp(x,&k));
    if(m.l<.707){m=m*2;--k;}
    static A ln2=series(A(1)/3,41,1e-20);
    A z=(m-1)/(m+1);
    assert(z.l>-.18 && z.h<.18);
    return k*ln2+series(z,23,1e-18);
}
A logarithm(A x){return {log1(x.l).l,log1(x.h).h};}
A powr(A x,A p){return exponential(p*logarithm(x));}

// First variations in (rail-referenced gate, output, centre body), local polarity.
struct D {
    A v;
    array<A,3> d;
    D(A x=0):v(x),d{}{}
    D(double x):D(A(x)){}
    D(A x,int k):D(x){d[k]=1;}
};
D lift(A val,A dx,D x){for(A& a:x.d)a=a*dx;x.v=val;return x;}
D operator+(D x,D y){x.v=x.v+y.v;for(int i=0;i<3;i++)x.d[i]=x.d[i]+y.d[i];return x;}
D operator-(D x){return lift(-x.v,-1,x);}
D operator-(D x,D y){return x+(-y);}
D operator*(D x,D y){
    for(int i=0;i<3;i++)x.d[i]=x.d[i]*y.v+x.v*y.d[i];
    x.v=x.v*y.v;return x;
}
D operator/(D x,D y){
    x.v=x.v/y.v;
    for(int i=0;i<3;i++)x.d[i]=(x.d[i]-x.v*y.d[i])/y.v;
    return x;
}
D sqrtD(D x){A v=rad(x.v);return lift(v,A(.5)/v,x);}
D powerD(D x,A p){A v=powr(x.v,p);return lift(v,p*v/x.v,x);}
D expD(D x){A v=exponential(x.v);return lift(v,v,x);}
D logD(D x){return lift(logarithm(x.v),1/x.v,x);}
D square(D x){return lift(sqr(x.v),2*x.v,x);}
D sm(D a,D b,A gap){
    assert(a.v.l>0&&b.v.l>=0);
    A den=rad(sqr(a.v-b.v-gap)+4*a.v*gap);
    D c(2*a.v*b.v/(a.v+b.v+gap+den));
    c.v=cut(c.v,A(0,min(a.v.h,b.v.h)));
    for(int i=0;i<3;i++)c.d[i]=(above(a.v-c.v)*b.d[i]+above(b.v-c.v)*a.d[i])/den;
    return c;
}
const A si=1.03594e-10, kt=8.617087e-5, vt=kt*298.15, litMin=1.713908431e-15, litMax=5.834617425e14;
D screening(D z){
    assert(z.v.h<34);
    D e=expD(z);
    return e/(square(e-1)+2*litMin*e);
}
A clipExp(A x){
    if(x.h< -34)return litMin;
    if(x.l>34)return litMax;
    A e=exponential(cut(x,{-34,34}));
    if(x.l<=-34)e=both(e,litMin);
    if(x.h>=34)e=both(e,litMax);
    return e;
}

using Card=map<string,A>;
// Independent decimal parsing, width inclusion and interval reduction.
// The nominal mismatch terms in braces have zero multiplier in these files.
Card load(const string& file,int sign){
    ifstream in(file);assert(in);
    A length=150e-9,width=sign>0?A(650e-9):A(1e-6);
    vector<Card> cards;
    string line;
    while(getline(in,line)){
        if(line.starts_with(".model "))cards.emplace_back();
        if(cards.empty()||line.empty()||line[0]!='+')continue;
        istringstream fields(line.substr(1));
        string name,equal,value;
        while(fields>>name>>equal>>value){
            assert(equal=="=");
            if(value.front()=='{'){
                auto pos=value.find("+sky130_");
                assert(pos!=string::npos&&value.find("_slope_spectre*")!=string::npos);
                value=value.substr(1,pos-1);
            }
            size_t used;
            double val=stod(value,&used);
            assert(used==value.size());
            assert(cards.back().emplace(name,A(down(val),up(val))).second);
        }
    }
    vector<Card> pair;
    for(auto& c:cards){
        if(c.at("lmin").l>length.h||c.at("lmax").h<length.l||
           c.at("wmin").l>width.h||c.at("wmax").h<width.l)continue;
        A l=length-2*c.at("lint"),w=width-2*c.at("wint");
        Card out;
        for(auto& [k,v]:c){
            auto get=[&](string a){return c.contains(a+k)?c.at(a+k):A(0);};
            out[k]=v+get("l")/l+(get("w")+get("p")/l)/w;
        }
        out["L"]=l;out["W"]=w;out["lc"]=length-2*c.at("dlc");out["wc"]=width-2*c.at("dwc");
        pair.push_back(out);
    }
    assert(pair.size()==2);
    Card merged;
    for(auto& [name,v]:pair[0])if(pair[1].contains(name))merged[name]=both(v,pair[1].at(name));
    return merged;
}

struct Port {
    A ch,inj; // mA outward at output and inward at centre, excluding diode
    array<A,3> q,b; // fF
};
Port join(Port x,Port y){
    for(int j=0;j<3;j++){
        x.q[j]=both(x.q[j],y.q[j]);x.b[j]=both(x.b[j],y.b[j]);
    }
    x.ch=both(x.ch,y.ch);x.inj=both(x.inj,y.inj);return x;
}
struct MOS {
    int s;
    Card c;
    A p(const char* k)const{return c.at(k);}
    A length,width,oxide,cox,cvArea,phi,sp,lim,theta0,thetaR,ld,xd,cd,vbi,
      narrow,ext,kf,flat,offset,vel,mob,ua,ub,uc,ratio,cvScale,polyScale;
    MOS(const string& path,int sign):s(sign),c(load(path,sign)){
        length=p("L");width=p("W");oxide=p("toxe");cox=p("epsrox")*8.85418e-12/oxide;
        cvArea=p("lc")*p("wc")*1e15;
        A nom=p("tnom")+273.15, thermal=kt*nom, den=p("ndep")*1e6*1.60219e-19;
        A ni=1.45e10*powr(nom/300.15,1.5)*exponential(21.5565981-(1.16-.000702*nom*nom/(nom+1108))/(2*thermal));
        phi=thermal*logarithm(p("ndep")/ni)+.4;sp=rad(phi);
        vbi=thermal*logarithm(p("nsd")*p("ndep")/sqr(ni));
        ld=rad(si*thermal/den)/3;xd=rad(2*si*phi/den);cd=rad(si*den/(2*phi));
        ratio=A(298.15)/nom-1;
        vel=p("vsat")-ratio*p("at");mob=p("u0")*powr(1+ratio,p("ute"));
        ua=p("ua")+ratio*p("ua1");ub=p("ub")+ratio*p("ub1");uc=p("uc")+ratio*p("uc1");
        kf=p("k1")*sp;ext=rad(1+p("lpeb")/length);
        lim=.9*(phi-sqr(p("k1")/(2*p("k2"))));
        assert(p("k2").h<0&&lim.l>-30&&lim.h< -3);
        narrow=oxide*phi/width;offset=kf*(rad(1+p("lpe0")/length)-1)+p("kt1")*ratio;
        A k=length/rad(si*xd/cox);
        theta0=screening(k*p("dsub")).v;
        thetaR=p("pdiblc2")+p("pdiblc1")*screening(k*p("drout")).v;
        flat=s*p("vth0")-phi-kf+offset+p("k3")*narrow-
            (vbi-phi)*(p("dvt0")*screening(k*p("dvt1")).v+p("dvt0w")*screening(k*width*p("dvt1w")).v);
        cvScale=1+powr(p("clc")/p("lc"),p("cle"));
        polyScale=1e6*A(1.6021766207e-19,1.6021766341e-19)*si*p("ngate")/sqr(cox);
        assert(thetaR.l>litMin.h && p("pclm").l>litMin.h && flat.h<0);
    }

    // CHARGE is allowed to vary within the same physical-constant bracket.
    D gate(D g)const{
        D z=g-(s*p("vth0")-kf);
        A t=above(z.v), a=rad(1+2*t/polyScale);
        A bend=sqr(2*t/(a+1))/(2*polyScale);
        A v=A(1.07)-bend,r=rad(v*v+.224);
        return lift(g.v-1.12+(v+r)/2,1-(1-1/a)*(1+v/r)/2,g);
    }
    D areaCap(D v)const{
        D distance=1.9e-9/(1+powerD((v+4*kf)/(2e8*oxide),.7));
        return 1/(1/cox+distance/si);
    }
    pair<A,A> current(A d,A body,A rt,A th,A n,A vg,A h,A f,A base)const{
        A nv=n*vt,t=vg/(2*nv);
        assert(t.h<34);
        A eff=nv*logarithm(1+clipExp(t))/(.5+n*cox/cd*clipExp((p("voff")+p("voffl")/length-vg/2)/nv));
        A w=width-2*(p("dwg")*eff+p("dwb")*(rt-sp));
        A r=1/(1+p("prwg")*eff)+p("prwb")*(rt-sp);
        A rd=(r+rad(r*r+.01))*p("rdsw")/(2e6*p("wc"));
        A bulk=base-p("ags")*p("a0")*f*f*f*h*eff;
        A factor=1+p("keta")*body;
        assert(bulk.l>.101&&factor.l>.101&&w.l>2.1e-8&&rd.l>0);
        bulk=bulk/factor;
        A field=(eff+2*th)/oxide, degradation=field*(ua+uc*body+ub*field);
        assert(field.l>0&&degradation.l>-.79);
        A mu=mob/(1+degradation), es=2*vel/mu, el=es*length, wr=w*vel*cox*rd;
        A u=eff+2*vt,lambda=p("a2"),aa=2*bulk*(bulk*wr+1/lambda-1);
        A bb=u*(2/lambda-1+3*bulk*wr)+bulk*el,cc=u*(el+2*u*wr);
        assert(aa.l>0&&bb.l>0);
        A sat=2*cc/(bb+rad(bb*bb-2*aa*cc));
        A dv=sm(sat,d,p("delta")).v, diff=above(d-dv);
        A va=(el+sat+wr*eff*(2-bulk*sat/u))/(2/lambda-1+bulk*wr);
        A g=mu*areaCap(eff).v*w/length*eff*(1-bulk*dv/(2*u))/(1+dv/el);
        assert(g.l>=0&&va.l>0);
        A id0=g/(1+rd*g),lt=rad(3*oxide*p("xj"));
        A cl=(length+sat/es)*(1+rd*id0)/(p("pclm")*lt);
        A mod=logarithm((va+cl*diff)/va)/cl;
        if(diff.l<=A(1e-10).h)mod=both(mod,logarithm((va+litMax)/va)/litMax);
        A dib=1+p("pdiblcb")*body;
        assert(dib.l>.101&&p("beta0").l>0&&p("pscbe1").l>0&&p("pscbe2").l>0);
        A gain=diff*thetaR*dib*(u+bulk*sat)/(u*u);
        A flow=1e3*id0*dv*(1+gain)*(1+diff/litMax)*(1+mod);
        // Include both pieces when diff is near a sentinel threshold.
        auto attenuation=[&](A z,A sentinel){
            A threshold=z/34;
            if(diff.h<threshold.l)return sentinel;
            A k=exponential(-z/cut(diff,{threshold.l,diff.h}));
            return diff.l>threshold.h?k:both(sentinel,k);
        };
        A sub=flow*(p("alpha0")/length+p("alpha1"))*diff*attenuation(p("beta0"),litMin);
        A ch=flow*(1+diff*p("pscbe2")/length*attenuation(p("pscbe1")*lt,1/litMax));
        return {ch,sub};
    }
    Port region(A gv,A dv,A bv,bool swap)const{
        D g(gv,0),d(dv,1),b(bv,2),gd=g-d,gb=g-b;
        if(swap){g=gd;b=b-d;d=-d;}
        D z=b-lim-.001;
        D b1=lim+(z+sqrtD(square(z)-.004*lim))/2;
        z=.95*phi-b1-.001;
        D be=.95*phi-(z+sqrtD(square(z)+.0038*phi))/2;
        D rt=sqrtD(phi-be),xdep=xd*rt/sp,scale=length/sqrtD(si*xdep/cox);
        D a=1+p("dvt2")*be,aw=1+p("dvt2w")*be;
        assert(a.v.l>.5&&aw.v.l>.5);
        D shortL=screening(scale*p("dvt1")/a);
        D shortW=screening(scale*width*p("dvt1w")/aw);
        D eta=p("eta0")+p("etab")*be;
        if(eta.v.l<=A(.0001).h){
            A q=cut(eta.v,{eta.v.l,min(eta.v.h,A(.0001).h)});
            A val=(A(.0002)-q)/(3-20000*q),der=1/sqr(3-20000*q);
            if(eta.v.h>=A(.0001).l){val=both(val,eta.v);der=both(der,1);}
            eta=lift(val,der,eta);
        }
        D th=s*p("vth0")+p("k1")*ext*(rt-sp)-p("k2")*be+
             (p("k3")+p("k3b")*be)*narrow+offset+p("kt2")*ratio*be-
             (p("dvt0")*shortL+p("dvt0w")*shortW)*(vbi-phi)-theta0*eta*d;
        D n=1+(p("nfactor")*si/xdep+p("cdscd")*d*shortL+p("cit"))/cox;
        D ge=gate(g),vg=ge-th,f=length/(length+2*sqrtD(p("xj")*xdep));
        D h=p("k1")*ext/(2*rt)+p("k2")-p("k3b")*narrow,base=1+h*p("a0")*f;
        assert(n.v.l>.5&&base.v.l>.101);
        auto [id,sub]=current(d.v,be.v,rt.v,th.v,n.v,vg.v,h.v,f.v,base.v);
        // Bulk and diffusion charge partials, in fF.
        D nv=vt*p("noff")*n,arg=(vg-p("voffcv"))/nv;
        assert(arg.v.l> -34&&arg.v.h<34);
        D vc=nv*logD(1+expD(arg));
        D r=flat-ge+be-.02,fe=flat-.5*(r+sqrtD(square(r)-.08*flat));
        D raw=p("acde")*powr(p("ndep")/2e16,-.25)*(ge-be-flat)/(1e8*oxide);
        assert(raw.v.l> -34&&raw.v.h<34);
        D tc=sm(ld,ld*expD(raw),oxide/1000);
        D dep=ge-fe-be-vc;
        A k=p("k1")/2;
        assert(k.l>0);
        A val=2*k*(rad(sqr(k)+above(dep.v))-k);
        if(dep.v.l<0)val=both(val,{-abs(dep.v.l),0});
        dep=lift(val,k/rad(sqr(k)+above(dep.v)),dep);
        D fixed=cvArea*(fe-flat+dep)/(1/cox+tc/si);
        D corr=vt*logD(1+vc*(2*kf+vc)/(p("moin")*vt*4*k*k));
        D v=vc-corr-.001,rho=sqrtD(square(v)+.004*vc);
        D over=v.v.h<0?.002*vc/(rho-v):(v+rho)/2;
        D cap=cvArea*areaCap(vc),bulk=cvScale*base/(1+p("keta")*be);
        assert(over.v.l>0);
        D vds=sm(over/bulk,d,.02);
        D x=bulk*vds/over;
        x.v=cut(x.v,{0,1});
        D div=1-x/2+1e-20/over,weight=.5-x/(12*div);
        D qb=cap*(1-bulk)*vds*weight-fixed-1e15*p("cgbo")*p("lc")*gb;
        // Original 40/60 cubic in x, evaluated via Horner.
        D cubic=1+x*(A(-4)/3+x*(A(2)/3-x*(A(2)/15)));
        D qs=-cap*over*cubic/(2*square(div));
        D q=swap?qs:-cap*over*(1-x*weight)-qs;
        D u=gd+.02;
        u=(u-sqrtD(square(u)+.08))/2;
        u.v=cut(u.v,{u.v.l,0});
        A ck=p("ckappas");
        q=q-1e15*p("wc")*((p("cgdo")+p("cf"))*gd+
            p("cgdl")*(gd-u-ck/2*(sqrtD(1-4*u/ck)-1)));
        // Bound either edge by dropping the cubic factor (at most one).
        auto edge=[&](A across){
            assert(p("bgidl").l>0);
            A field=above(across+1.12-p("egidl"))/(3*oxide);
            A e=exponential(-point(min(60.,(p("bgidl")/point(max(1.,field.h))).l)));
            return A(0,(1e3*above(p("agidl"))*p("wc")*field*e).h);
        };
        A ed=edge(dv-gv),es=edge(-gv);
        return {(swap?-id:id+sub)+ed,sub+ed+es,q.d,qb.d};
    }
    Port port(A g,A y,A b)const{
        if(y.l>0)return region(g,y,b,false);
        if(y.h<0)return region(g,y,b,true);
        return join(region(g,{y.l,0},b,true),region(g,{0,y.h},b,false));
    }
    A junction(A v)const{
        assert(v.l>=-2.39&&v.h<.17);
        A c0=1e15*p("wc")*p("cjswgs")*(1-5*p("tcjswg"));
        A phiJ=p("pbswgs")+5*p("tpbswg"),m=p("mjswgs");
        A neg=c0*powr(1+above(-v)/phiJ,-m);
        A pos=c0*(1+m*above(v)/phiJ)-A(0,s>0?.037:.096)*1e6*p("wc")*
            (1+A(0,s>0?.005:.37)*above(v));
        return v.h<0?neg:v.l>0?pos:both(neg,pos);
    }
};

// Components are Y, then B,J,K for N, then B,J,K for P.
// Each fast variable satisfies v' = rate*(target-v). Bound the forcing
// throughout the step before using the decay estimate at its endpoint.
using Box=array<A,7>;
const A V=1.8,C=181.284,H=20+A(1e-9),diode=plusminus(1.01e-8);
struct Field {A dy; Box target,rate;};
Field dynamics(const array<MOS,2>& m,const Box& x,A input,A slope){
    Field out;
    Port f[2];
    A cj[2],ck[2],num=0,den=C;
    bool tie=false;
    for(int i=0;i<2;i++){
        int k=1+3*i,s=m[i].s;
        A y=i?V-x[0]:x[0],g=i?V-input:input,B=x[k],J=x[k+1],K=x[k+2];
        f[i]=m[i].port(g,y,B);
        cj[i]=m[i].junction(J-y);ck[i]=m[i].junction(K);
        auto [ch,inj,q,b]=f[i];
        assert(b[2].l>0&&cj[i].l>0&&ck[i].l>0);
        A r=q[2]/b[2];
        den=den+q[1]-r*b[1];
        num=num+s*(-ch-r*inj+H*((1+3*r)*B-(2+r)*J-r*K))-slope*(q[0]-r*b[0]);
        tie=tie||y.zero()||(J-y).zero();
    }
    assert(den.l>170);
    A speed=num/den;
    A jac=C,flux=0;
    for(int i=0;i<2;i++){
        int k=1+3*i,s=m[i].s;
        auto [ch,inj,q,b]=f[i];
        out.rate[k]=3*H/b[2];out.rate[k+1]=2*H/cj[i];out.rate[k+2]=2*H/ck[i];
        out.target[k]=(x[k+1]+x[k+2])/3+(inj-s*(b[0]*slope+b[1]*speed))/(3*H);
        out.target[k+1]=x[k]/2+(s*speed*cj[i]-diode)/(2*H);
        out.target[k+2]=x[k]/2-diode/(2*H);
        // At coordinate ties, use the hull of body rates and the derivative
        // of the continuous signal charge, with both small correction terms.
        A db=out.rate[k]*(out.target[k]-x[k]);
        A dj=out.rate[k+1]*(out.target[k+1]-x[k+1]);
        assert(db.l> -100&&db.h<100);
        jac=jac+q[1]+cj[i];
        flux=flux+s*(-ch+diode-q[2]*db+cj[i]*dj+plusminus(2.1e-8))-q[0]*slope;
    }
    assert(jac.l>170);
    out.dy=tie?both(speed,flux/jac):speed;
    return out;
}
Box advance(const array<MOS,2>& models,const Box& old,A gate,A rate,A dt,A& allY){
    Box range,last;
    range[0]=old[0]+dt*plusminus(.025);
    for(int j=1;j<=6;j++)range[j]=plusminus(j%3==1?.005:.0035);
    for(int j=0;j<7;j++)assert(range[j].l<old[j].l&&old[j].h<range[j].h);
    for(int pass=0;pass<24;pass++){
        auto f=dynamics(models,range,gate,rate);
        last[0]=old[0]+dt*f.dy;
        A all=both(last[0],old[0]);
        if(pass==0)assert(all.l>range[0].l&&all.h<range[0].h);
        range[0]=cut(range[0],all);
        for(int j=1;j<=6;j++){
            A target=f.target[j];
            assert(f.rate[j].l>0);
            if(pass==0)assert(target.l>range[j].l&&target.h<range[j].h);
            range[j]=cut(range[j],both(old[j],target));
            // e^(-z) <= (1+z/4)^(-4). Max/min over the decay factor
            // occur at endpoints, since the solution bound is affine in it.
            A e=1/sqr(sqr(1+dt*f.rate[j]/4));
            A blend=point(e.h);
            last[j]=cut(range[j],both(target,blend*old[j]+(1-blend)*target));
        }
    }
    // Independently evaluate the slopes along the two extremal
    // voltage walls. A trajectory first touching a wall must be
    // in its strip. Take the full segment duration for each strip.
    // The pointwise attainable interval for a trajectory starting
    // on either face uses the last common rate enclosure.
    A global=dynamics(models,range,gate,rate).dy;
    A displacement=dt*global;
    auto boundary=[&](double initial){
        Box strip=range;
        A origin=point(initial);
        strip[0]=cut(range[0],origin+both(0,displacement));
        return origin+dt*cut(global,dynamics(models,strip,gate,rate).dy);
    };
    last[0]=cut(last[0],A(boundary(old[0].l).l,boundary(old[0].h).h));
    allY=range[0];
    return last;
}
int main(int argc,char** argv){
    static_assert(numeric_limits<double>::is_iec559&&numeric_limits<double>::digits==53);
    assert(argc==2&&fegetround()==FE_TONEAREST);
    volatile double least=up(0);
    assert(least>0&&least*2>least);
    cout<<setprecision(12)<<unitbuf;
    string path=argv[1];
    array<MOS,2> models{MOS(path+"/n.spice",1),MOS(path+"/p.spice",-1)};
    Box x;
    x[0]=both(1.7999,1.8001);
    for(int j=1;j<7;j++)x[j]=plusminus(.001);
    A half1=both(A(25)/3,8.3333333),half2=both(A(25)/3,A(16.666667)-8.3333333);
    A tube;
    constexpr int n=256;
    for(int j=0;j<2*n;j++){
        A dt=(j<n?half1:half2)/n;
        x=advance(models,x,V*A(j,j+1)/(2*n),V/(2*n*dt),dt,tube);
        assert(tube.l>1.7&&tube.h<1.86);
    }
    cout<<"Voltage after ramp "<<x[0]<<" V\n";
    A t=half2, h=A(1)/4;
    double earliest=0;
    for(int i=1;i<=2400;i++){
        x=advance(models,x,V,0,h,tube);
        if(tube.l<=A(.9).h&&earliest==0)earliest=t.l;
        t=t+h;
        if(i%400==0)cout<<"time "<<t<<" ps Y "<<x[0]<<" V\n";
        if(x[0].h<A(.9).l){
            A window(earliest,t.h);
            cout<<"Voltage delay "<<window<<" ps, "<<i<<" post steps\n";
            cout<<"Outward in 0.01 ps units ["<<floor(down(100*earliest))
                <<","<<ceil(up(100*t.h))<<"]\n";
            assert(window.l>A(516.29).h&&window.h<A(529.12).l);
            cout<<"PASS voltage\n";
            return 0;
        }
    }
    return 1;
}
