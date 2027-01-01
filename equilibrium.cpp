#define STATIC_PROOF
#include "bsim.hpp"
// Voltages in V and currents in A. Variables D=1.8-Y, X and all bodies
// relative to their contacts in the corresponding device polarity.
const Model N(n650),P(p1000);
const I rail=1.8, R=1e-8, B=hull(-R,R), H=I(.02)+I(1e-12);
const I dl=6.67e-9,dh=6.79e-9,xl=9e-11,xh=1.2e-10;
const I D=hull(dl,dh), X=hull(xl,xh);
I diode(const Model&m,I v){
    I n=m.s>0?I(1.2928):I(1.2556);
    I t=v/(m.vt*n);
    require(t.b<1 && (t.b< -34 || t.a> -34),"diode switch");
    return 1e-14*((t.b< -34?mn:ex(t))-1)+1e-12*v;
}
struct Port {I d,s;};
Port dev(const Model&m,I g,I d,I s,bool report){
    require((d-s).a>0,"D/S switch");
    if(m.s>0)require(m.agidl.b<=0,"N edge");
    else{
        I phi=-m.vth0-m.kphi;
        require((d-s-poly(g-s,phi,m.cox)-m.egidl).b<0 &&
                (s-d-poly(g-d,phi,m.cox)-m.egidl).b<0,"P edge");
    }
    auto a=m.run(g-s,d-s,B-s,0);
    I jd=diode(m,B-d),js=diode(m,B-s);
    I mb=H*R-absI(a.isub),mj=H*R-absI(jd),mk=H*R-absI(js);
    require(mb.a>0 && mj.a>0 && mk.a>0,"body face");
    if(report)cout<<(m.s>0?"N":"P")<<" gate "<<g<<" drain "<<d<<" source "<<s
        <<" body margins A >= "<<mb.a<<" "<<mj.a<<" "<<mk.a<<endl;
    return {a.id+a.isub-jd,-a.id-js};
}
struct Flow{I droop,x;};
Flow residual(bool nand,I drop,I x,bool show=false){
    Port upper=dev(N,0,rail-drop,x,show),on=dev(P,rail,drop,0,show);
    I fd=upper.d-on.d;
    if(!nand)return {fd,0};
    Port lower=dev(N,rail,x,0,show),off=dev(P,0,drop,0,show);
    return {fd-off.d,-upper.s-lower.d};
}
int main(){
    init(); cout<<setprecision(11)<<unitbuf;
    require(D.a>0 && D.b<I(.0001).a && X.a>0 && X.b<I(.0001).a &&
            R.b<I(.001).a && dl.b<dh.a && xl.b<xh.a,"initial containment");
    for(bool nand:{false,true}){
        I x=nand?X:I(0);
        cout<<(nand?"NAND2":"Inverter")<<" droop "<<D<<" X "<<x<<" bodies "<<B<<endl;
        residual(nand,D,x,true);
        I l=residual(nand,dl,x).droop,h=residual(nand,dh,x).droop;
        cout<<"droop residual A on low and high faces "<<l<<" "<<h<<endl;
        require(l.a>0 && h.b<0,"droop sign");
        if(nand){
            l=residual(true,D,xl).x;h=residual(true,D,xh).x;
            cout<<"X residual A on low and high faces "<<l<<" "<<h<<endl;
            require(l.a>0 && h.b<0,"X sign");
        }
        cout<<"PASS "<<(nand?"NAND2":"inverter")<<" static existence"<<endl;
    }
    // Negative controls outside the candidate box. Neither residual can
    // have the sign required for the indicated substituted face.
    I wrongD=residual(true,6.60e-9,X).droop,wrongX=residual(true,D,1.10e-10).x;
    require(wrongD.a>0 && wrongX.b<0,"inconclusive false faces");
    cout<<"Rejected fake upper D and lower X faces "<<wrongD<<" "<<wrongX<<endl;
    try { residual(true,hull(I(1e-12),I(1e-7)),X); }
    catch(const runtime_error&e){
        if(string(e.what())!="continuity not established")throw;
        cout<<"Rejected unguarded DC range"<<endl;
        return 0;
    }
    throw runtime_error("expected a switch on the larger box");
}
