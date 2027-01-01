// Strengthen the DC test to a local uniqueness result. Include both
// leakage derivatives. Every inactive sentinel guard must be strict.
#include "base.hpp"
void addLeakages(const Device& a,const Box& v,IMat& J0){
    auto &m=a.m;
    if(m.agidl.b<=0)return;
    int s=m.s;
    require(s==-1,"unexpected leakage mode");
    for(int i:{a.d,a.s}){
        int j=i==a.d?a.s:a.d;
        J g(s*(v[a.g]-v[j]),1,0,0);
        J p=poly(g,s*m.vth0-m.kphi,m.cox);
        I x=pos(s*(v[i]-v[a.p]));
        I e=pos(s*(v[i]-v[j])-p.v-m.egidl)/(3*m.tox);
        if(e.b==0||x.b==0)continue;
        I z=e-m.bgidl/100;
        require(!z.has(0),"leakage sentinel");
        I alpha=3.720075976e-44, de=alpha;
        if(z.a>0){
            I a0=m.bgidl/e;
            alpha=sq(ex(-.5*a0));de=alpha*(1+a0);
        }
        I t=sq(x)*x, scale=1e3*m.agidl*m.WC;
        // Use zero in the two clipping derivatives, even away from zero.
        I field=hull(0,scale*de*t/(300+t)/(3*m.tox));
        I cubic=hull(0,scale*alpha*e*900*sq(x)/sq(300+t));
        // Two polarity factors cancel in the physical Jacobian.
        auto place=[&](int k,I y){
            J0[i][k]=J0[i][k]-y;
            J0[a.p][k]=J0[a.p][k]+y;
        };
        place(i,field+cubic);
        place(a.g,-field*p.g);
        place(j,field*(p.g-1));
        place(a.p,-cubic);
    }
}
// Reject discontinuous DC cubes. On this cube the complete current
// map is a contraction after an independently checked linear correction.
double equilibrium(){
    init();dcCheck=true;
    const I r=pt(0x1p-39);
    Box v=startBox(),x=v;
    for(int i=0;i<NV;i++)x[i]=x[i]+sym(r);
    Stamp seedStamp(v,1),boxStamp(x,1,true);
    IMat J0=boxStamp.jac;
    Box f=seedStamp.f;
    for(const auto &a:mos)addLeakages(a,x,J0);
    Mat M{};
    for(int i=0;i<NV;i++)for(int j=0;j<NV;j++){
        if(H[i][j]){
            J0[i][j]=J0[i][j]-Rb*H[i][j];
            f[i]=f[i]-Rb*H[i][j]*(v[j]-v[mos[(i-S)/3].b]);
        }
        M[i][j]=J0[i][j].mid();
    }
    auto U=inverse(M,NV);
    double alpha=0,beta=0;
    for(int i=0;i<NV;i++){
        I row=0,shift=0;
        for(int j=0;j<NV;j++){
            I u=i==j;
            for(int k=0;k<NV;k++)u=u-pt(U[i][k])*J0[k][j];
            row=row+absI(u);
            shift=shift+pt(U[i][j])*f[j];
        }
        alpha=max(alpha,row.b);
        beta=max(beta,mag(shift));
    }
    dcCheck=false;
    require(alpha<1,"DC contraction");
    I dist=pt(beta)/(1-pt(alpha));
    require(dist.b<r.a,"DC image");
    return dist.b;
}
