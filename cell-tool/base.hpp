#pragma once
#include "timing.hpp"
#include "current.hpp"
struct Device{int d,g,s,b,p; Model m;};
// State order: signal pins, body triples, driven pin, ground, supply.
constexpr int NS=6, NM=12, T=NS+3*NM+3;
int S,NV;
long corner;
bool rising,upward;
vector<Device> mos;
I loadFF;
constexpr long scale=3000000;
I when(long t){return pt(double(t))/scale;}
I stimulus(long t){
    if(t>=corner)return rising?rail:I(0);
    return rail*pt(double(rising?t:corner-t))/pt(double(corner));
}
I slew(long t){
    return t>=corner?I(0):(rising?rail:-rail)/when(corner);
}
template<typename V>using Row=array<V,T>;
template<typename V>using Matrix=array<Row<V>,T>;
using Vec=Row<double>;using Box=Row<I>;using Mat=Matrix<double>;using IMat=Matrix<I>;
Mat inverse(Mat a,int n){
    Mat b{};
    for(int i=0;i<n;i++)b[i][i]=1;
    for(int i=0;i<n;i++){
        double p=a[i][i];require(abs(p)>1e-13,"inverse proposal");
        for(int j=0;j<n;j++){a[i][j]/=p;b[i][j]/=p;}
        for(int j=0;j<n;j++)if(i!=j && a[j][i]!=0){
            double w=a[j][i];
            for(int k=0;k<n;k++){a[j][k]-=w*a[i][k];b[j][k]-=w*b[i][k];}
        }
    }
    return b;
}
Mat Hmatrix(){
    Mat h{};
    for(auto &a:mos){
        int p=a.p;
        h[p][p]=3;
        for(int i:{p+1,p+2}){h[i][i]=2;h[p][i]=h[i][p]=-1;}
    }
    return h;
}
Mat H;
Vec seed{};
I nextI(){
    uint64_t a,b;
    require(bool(cin>>a>>b),"field");
    return I(bit_cast<double>(a),bit_cast<double>(b));
}
void configure(){
    int n,rise,out;
    long cap;
    require(bool(cin>>S>>n>>corner>>cap>>rise>>out),"missing problem");
    require(S>=1 && S<=NS && n>=1 && n<=NM && corner>0 && corner<=10000000000L &&
            cap>0 && cap<=2000000000000L && !(corner%2),"problem dimensions");
    rising=rise;upward=out;loadFF=pt(double(cap))/1e9;
    NV=S+3*n;
    for(int i=0;i<S;i++){int v;require(bool(cin>>v),"logic");seed[i]=1.8*v;}
    mos.clear();
    for(int i=0;i<n;i++){
        int d,g,s,b,t,p=S+3*i;
        require(bool(cin>>d>>g>>s>>b>>t),"device");
        for(int u:{d,g,s})require((u>=0&&u<S)||(u>=NV&&u<=NV+2),"node");
        require((t==1&&b==NV+1)||(t==-1&&b==NV+2),"contact");
        Bin bin{};
        for(auto field:{&bin.L,&bin.W,&bin.LC,&bin.WC,&bin.tox,&bin.voffl,&bin.vth0,&bin.k1,&bin.k2,&bin.k3,&bin.k3b,&bin.dvt0,&bin.dvt1,&bin.dvt2,&bin.dvt0w,&bin.dvt1w,&bin.dvt2w,&bin.dsub,&bin.lpe0,&bin.lpeb,&bin.cdscd,&bin.cit,&bin.voff,&bin.nfactor,&bin.eta0,&bin.etab,&bin.u0,&bin.ua,&bin.ub,&bin.uc,&bin.vsat,&bin.a0,&bin.ags,&bin.a2,&bin.keta,&bin.dwg,&bin.dwb,&bin.pclm,&bin.pdiblc1,&bin.pdiblc2,&bin.pdiblcb,&bin.drout,&bin.pscbe1,&bin.pscbe2,&bin.delta,&bin.rdsw,&bin.prwb,&bin.prwg,&bin.alpha0,&bin.alpha1,&bin.beta0,&bin.agidl,&bin.bgidl,&bin.egidl,&bin.cgso,&bin.cgdo,&bin.cgbo,&bin.cgdl,&bin.cgsl,&bin.clc,&bin.cle,&bin.cf,&bin.ckappas,&bin.acde,&bin.moin,&bin.noff,&bin.voffcv,&bin.kt1,&bin.kt2,&bin.at,&bin.ute,&bin.ua1,&bin.ub1,&bin.uc1,&bin.cjswgs,&bin.pbswgs,&bin.mjswgs,&bin.tcjswg,&bin.tpbswg}) *field=nextI();
        bin.s=t;
        mos.push_back({d,g,s,b,p,Model(bin)});
        for(int j=p;j<p+3;j++)seed[j]=t==1?0:1.8;
    }
    H=Hmatrix();
}
const I Rb=resistor;
I cj(const Model&m,I x,int legacy){
    require(x.a>=-3 && x.b<=.75,"junction bias");
    I phi=m.pbswgs+5*m.tpbswg,M=m.mjswgs;
    I C=1e15*m.WC*m.cjswgs*(1-5*m.tcjswg);
    I side=legacy*(m.s>0?I(3.67354204e-11)*(1-5*I(1e-5)):I(9.5078641e-11))*1e15*m.WC;
    I sm=m.s>0?I(.0009)/.2:I(.26859)/(.7418+5*I(.00014242));
    I cn=C*power(1+pos(-x)/phi,-M);
    I cp=C*(1+pos(x)*M/phi)-side*(1+pos(x)*sm);
    I z=x.b<0?cn:x.a>0?cp:hull(cn,cp);
    require(z.a>0,"junction slope");return z;
}
I jq(const Model&m,I x,int legacy){
    I phi=m.pbswgs+5*m.tpbswg,M=m.mjswgs;
    I C=1e15*m.WC*m.cjswgs*(1-5*m.tcjswg);
    I side=legacy*(m.s>0?I(3.67354204e-11)*(1-5*I(1e-5)):I(9.5078641e-11))*1e15*m.WC;
    I sm=m.s>0?I(.0009)/.2:I(.26859)/(.7418+5*I(.00014242));
    I neg=-pos(-x),v=pos(x);
    return phi*C*(1-power(1-neg/phi,1-M))/(1-M)+v*(C*(1+.5*v*M/phi)-side*(1+.5*v*sm));
}
struct Local{
    I c[6][6]{},f[6]{},qv[6]{},jac[6][6]{},err[6]{};
    void jflow(int i,int j,J w,I delta){
        I r[]={w.y,w.g,-(w.g+w.y+w.b),w.b};
        for(int k=0;k<4;k++){jac[i][k]=jac[i][k]-r[k];jac[j][k]=jac[j][k]+r[k];}
        err[i]=err[i]+delta;err[j]=err[j]+delta;
    }
    void addQ(int i,J q){
        c[i][0]=q.y*1e15;c[i][1]=q.g*1e15;c[i][3]=q.b*1e15;
        c[i][2]=-(c[i][0]+c[i][1]+c[i][3]);
    }
    void flow(int i,int j,I w){f[i]=f[i]-w;f[j]=f[j]+w;}
    void extend(const Local& l){
        for(int i=0;i<6;i++){
            f[i]=hull(f[i],l.f[i]);qv[i]=hull(qv[i],l.qv[i]);err[i]=hull(err[i],l.err[i]);
            for(int j=0;j<6;j++)jac[i][j]=hull(jac[i][j],l.jac[i][j]);
            for(int j=0;j<6;j++)c[i][j]=hull(c[i][j],l.c[i][j]);
        }
    }
};
I diode(const Model&m,I v){
    I x=v/((m.s>0?I(1.2928):I(1.2556))*m.vt);
    require(v.a>=-3 && v.b<.75,"diode");
    if(dcCheck)require(!x.has(-34),"diode DC");
    return 1e-11*(branch(x,-34,[](I){return mn;},[](I y){return ex(y);})-1)+1e-9*v;
}
I leakage(const Device&a,const Box&v,int u,int far){
    auto &m=a.m;int s=m.s;
    if(m.agidl.b<=0)return 0;
    require(s<0 && m.bgidl.a>0 && (1e3*m.agidl*m.WC*m.bgidl/100).b<1,"leak card");
    I g=s*(v[a.g]-v[far]),db=pos(s*(v[u]-v[a.p]));
    I field=pos(s*(v[u]-v[far])-poly(g,m.s*m.vth0-m.kphi,m.cox)-m.egidl)/(3*m.tox);
    if(field.b==0 || db.b==0)return 0;
    I lim=m.bgidl/100;
    if(dcCheck)require(!(field-lim).has(0),"leak DC");
    I tiny=3.720075976e-44;
    I factor=field.b<lim.a?tiny:sq(ex(-.5*m.bgidl/low(field,lim.a)));
    if(field.a<=lim.b)factor=hull(factor,tiny);
    I t=sq(db)*db;
    return low(1e3*m.agidl*m.WC*field*factor*t/(300+t),0);
}
Local local(const Device&a,const Box&v,int legacy,Local* both=nullptr,bool deriv=false){
    const Model&m=a.m;
    int s=m.s;
    I D=s*(v[a.d]-v[a.s]);
    auto eval=[&](bool r){
        int src=r?a.d:a.s;
        I d=r?low(-D,0):low(D,0),g=s*(v[a.g]-v[src]),b=s*(v[a.p]-v[src]);
        auto q=charges(m,g,d,b,false);
        auto o=m.run(g,d,b,0);
        Local t;
        t.addQ(0,q.qd);t.addQ(1,q.qg);t.addQ(2,q.qs);t.addQ(3,q.qb);
        t.flow(0,2,s*1e3*o.id);t.flow(0,3,s*1e3*o.isub);
        t.qv[0]=s*1e15*q.qd.v;t.qv[1]=s*1e15*q.qg.v;t.qv[2]=s*1e15*q.qs.v;t.qv[3]=s*1e15*q.qb.v;
        if(deriv){
            auto y=current(m,g,d,b);
            meet(o.id,y.id.v+sym(y.ei));meet(o.isub,y.sub.v+sym(y.es));
            t.jflow(0,2,1e3*y.id,1e3*y.ei);t.jflow(0,3,1e3*y.sub,1e3*y.es);
        }
        if(r){
            for(int i=0;i<4;i++)swap(t.jac[i][0],t.jac[i][2]);
            for(int j=0;j<4;j++)swap(t.jac[0][j],t.jac[2][j]);
            swap(t.err[0],t.err[2]);swap(t.qv[0],t.qv[2]);
            for(int i=0;i<4;i++)swap(t.c[i][0],t.c[i][2]);
            for(int j=0;j<4;j++)swap(t.c[0][j],t.c[2][j]);
            swap(t.f[0],t.f[2]);
        }
        return t;
    };
    Local l=D.b>=0?eval(false):eval(true);
    if(both)both[0]=both[1]=l;
    if(D.a<=0 && D.b>=0){auto y=eval(true);if(both)both[1]=y;l.extend(y);}
    for(int k:{4,5}){
        int j=k==4?0:2,u=j?a.s:a.d;
        I x=s*(v[a.p+k-3]-v[u]);
        I w=cj(m,x,legacy);
        l.c[k][k]=w;l.c[k][j]=-w;l.c[j][k]=-w;
        l.flow(k,j,s*diode(m,x));
        I leak=leakage(a,v,u,j?a.d:a.s);
        l.flow(j,3,s*leak);
        if(!deriv){
            I charge=s*jq(m,x,legacy);l.qv[k]=charge;l.qv[j]=l.qv[j]-charge;
        }else{
            I fac=(s>0?I(1.2928):I(1.2556))*m.vt;
            I cv=1e-9+1e-11*ex(I(max(-34.,(x/fac).a),max(-34.,(x/fac).b)))/fac;
            if((x/fac).a<=-34)cv=hull(cv,1e-9);
            l.jac[k][k]=-cv;l.jac[k][j]=cv;l.jac[j][k]=cv;l.jac[j][j]=l.jac[j][j]-cv;
            l.err[k]=l.err[k]+1e-25;l.err[j]=l.err[j]+pt(leak.width())+1e-25;l.err[3]=l.err[3]+pt(leak.width());
        }
    }
    return l;
}
struct Stamp{
    IMat c{},jac{};Box f{},q{},err{}; IMat bare{}; Local modes[NM][2]{};
    Stamp(const Box&v,int legacy,bool deriv=false){
        c[0][0]=loadFF;q[0]=loadFF*v[0];
        for(auto &a:mos){
            int u[6]={a.d,a.g,a.s,a.p,a.p+1,a.p+2};
            Local l=local(a,v,legacy,modes[&a-mos.data()],deriv);
            for(int i=0;i<6;i++){
                q[u[i]]=q[u[i]]+l.qv[i];err[u[i]]=err[u[i]]+l.err[i];
                if(deriv)for(int j=0;j<6;j++)jac[u[i]][u[j]]=jac[u[i]][u[j]]+l.jac[i][j];
                f[u[i]]=f[u[i]]+l.f[i];
                for(int j=0;j<6;j++)c[u[i]][u[j]]=c[u[i]][u[j]]+l.c[i][j];
            }
        }
        bare=c;
        for(auto &a:mos)for(int j:{0,1}){
            int i=j?a.s:a.d,k=a.p+1+j;
            c[i][i]=c[i][i]+c[k][k];
        }
    }
    Mat center()const{
        Mat A{};
        for(int i=0;i<NV;i++)for(int j=0;j<T;j++)A[i][j]=c[i][j].mid();
        return A;
    }
};
Box startBox(){
    Box v{};
    for(int i=0;i<NV;i++)v[i]=pt(seed[i]);
    v[NV]=stimulus(0);v[NV+2]=rail;
    return v;
}
