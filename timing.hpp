#pragma once
#include "cv.hpp"
#include <vector>
#include <chrono>
const Model N(n650),P(p1000);
const I rail=1.8, halfrail=.9, ramp=hull(I(50)/3,hull(2*I(8.3333333),2*(I(16.666667)-I(8.3333333))));
const I gate_rate=rail/ramp;
const I shunt(-1e-8,1e-8); // mA, 10 pA diode+gmin
// Allow the derivative of a continuous charge observer at orientation exchange.
const I jumpQ(-1e-12,1e-12),jumpI(-1e-8,1e-8); // fC, mA
const I resistor=20+I(1e-9); // mA/V
I sym(I x){return {-x.b,x.b};}
I bound(double a,double b){return hull(I(a),I(b));}
I piece(I range,int i,int n){
    return meet(range,pt(range.a)+(pt(range.b)-pt(range.a))*I(i,i+1)/n);
}
double mag(I x){return max(abs(x.a),abs(x.b));}
struct Range{
    bool empty=true;
    I x;
    void add(I y){x=empty?y:hull(x,y);empty=false;}
    I get()const{require(!empty,"no coverage");return x;}
};
struct Slice{I q,i;};
struct Envelope{
    Range q,i;
    void add(Slice x){q.add(x.q);i.add(x.i);}
    Slice get()const{return {q.get(),i.get()};}
};
Slice operator+(Slice a,Slice b){return {a.q+b.q,a.i+b.i};}
Slice operator*(I a,Slice b){return {a*b.q,a*b.i};}
// Junction voltage (local body minus diffusion), normalized. Gate edge
// survives AD=AS=PD=PS=0. Also cover legacy negative effective perimeter
// in the forward formula. Differential capacitance in fF, charge in fC.
struct Junction{I q,c;};
Junction junction(const Model&m,I v){
    require(v.a>=-2.4 && v.b<=.18,"junction voltage");
    I phi=m.pbswgs+5*m.tpbswg,M=m.mjswgs;
    I C=1e15*m.WC*m.cjswgs*(1-5*m.tcjswg);
    I side=m.s>0?I(0,.037):I(0,.096); // fF/um
    I sm=m.s>0?I(0,.005):I(0,.37); // Msw/Phi_sw
    I neg=high(I(min(0.,v.a),min(0.,v.b)),0),p=pos(v);
    I qn=phi*C*(1-power(1-neg/phi,1-M))/(1-M);
    I cn=C*power(1-neg/phi,-M);
    I cp=C*(1+p*M/phi)-side*(m.WC*1e6)*(1+p*sm);
    I qp=p*(C*(1+.5*p*M/phi)-side*(m.WC*1e6)*(1+.5*p*sm));
    if(v.b<0)return {qn,cn};
    if(v.a>0)return {qp,cp};
    return {hull(qn,qp),hull(cn,cp)};
}
// GIDL/GISL current at one diffusion, mA. Includes cutoff and underflow.
// E <= (Vdiff-gate+1.12)/(3 tox) by poly depletion.
I edge(const Model&m,I dg,I db){
    if(m.agidl.b<=0 || db.b<=0)return 0;
    I E=pos(dg+1.12-m.egidl)/(3*m.tox);
    if(E.b<=0)return 0;
    double emax=ex(-pt(min(60.,(m.bgidl/pt(max(1.,E.b))).a))).b;
    I t=pos(db);t=t*sq(t);
    I hi=1e3*m.agidl*m.WC*E*emax*t/(300+t);
    return {0,hi.b};
}
struct BodyTest{
    Range direct,cbb,cy,cg,ry,rg,db,inj,cd;
    void add(const Caps& c,I bodyin,I cj){
        J qb=c.qb*1e15,qd=c.qd*1e15;
        require(qb.b.a>0 && cj.a>0,"body capacitance");
        I r=qd.b/qb.b;
        direct.add(qd.y+cj);
        cbb.add(qb.b);cy.add(qb.y);cg.add(qb.g);db.add(r);
        ry.add(qd.y-r*qb.y);rg.add(qd.g-r*qb.g);
        inj.add(bodyin);cd.add(cj);
    }
};
struct RailDevice{
    const Model&m;
    I R,Jr;
    BodyTest stats;
    Slice box(I g,I d,I b,bool rev,bool test){
        I vg=rev?g-d:g,vd=rev?-d:d,vb=rev?b-d:b;
        Out o=m.run(vg,vd,vb,0);
        I ig=edge(m,d-g,d-b),il=edge(m,-g,-b),sub=1e3*o.isub;
        I ch=(rev?-o.id:o.id)*1e3+(rev?I(0):sub);
        Junction j=junction(m,sym(Jr)-d);
        I qd=(rev?o.qs:o.qd)-overlap(m,J(g-d)).v;
        if(test){
            Caps c=charges(m,g,d,b,rev);
            meet(qd,c.qd.v);
            meet(c.qb.v,o.qb-m.cgbo*m.LC*(g-b));
            stats.add(c,sub+ig+il,hull(j.c,junction(m,sym(Jr)).c));
        }
        return {1e15*qd-j.q+jumpQ,ch+ig-shunt+jumpI};
    }
    Slice at(I g,I y,bool test=false,int parts=1){
        I d=m.s==1?y:rail-y;
        if(m.s<0)g=rail-g;
        Envelope h;
        for(int k=0;k<parts;k++){
            I b=piece(sym(R),k,parts);
            if(d.b>=0)h.add(box(g,low(d,0),b,false,test));
            if(d.a<=0)h.add(box(g,high(d,0),b,true,test));
        }
        return I(m.s)*h.get();
    }
};
struct ClockProof{
    vector<Slice> tiles; // charge and corresponding current
    void add(I charge,I current){require(current.a>0,"no strict discharge");tiles.push_back({charge,current});}
    I time(I end,I start,int n=256)const{
        require(start.a>end.b,"charge levels reversed");
        // Every trajectory must pass every level from start.a to end.b.
        // A single intersection per integration slice cannot check coverage.
        require(n>0,"integration partition");
        vector<I> cover;
        for(auto t:tiles)cover.push_back(t.q);
        sort(cover.begin(),cover.end(),[](I x,I y){return x.a<y.a;});
        double reach=end.b;
        for(auto x:cover){
            if(x.a>reach)break;
            reach=max(reach,x.b);
        }
        require(reach>=start.a,"charge coverage gap");
        // Integrate 1/I over W. Parameterize by u in [0,1] to cover
        // uncertain integration limits without dropping boundary strips.
        I total=0;
        for(int i=0;i<n;i++){
            I a=I(i)/n,b=I(i+1)/n;
            I q=hull((1-a)*end+a*start,(1-b)*end+b*start);
            Range r;
            for(auto t:tiles)if(t.q.b>=q.a && q.b>=t.q.a)r.add(t.i);
            total=total+1/r.get();
        }
        return (start-end)*total/n;
    }
};
struct Pair{
    I C,R,Jr;
    RailDevice n,p;
    Range dyn;
    Pair(I load,I r,I j):C(load),R(r),Jr(j),n{N,r,j,{}},p{P,r,j,{}}{}
    Slice at(I g,I y,bool test=false,int parts=1){
        auto a=n.at(g,y,test,parts),b=p.at(g,y,test,parts);
        Slice z=a+b;
        dyn.add(z.i);return z;
    }
    void invariance(){
        I jac=C,denom=C,top=dyn.get()+2*shunt; // shunt widens to cover deletion of diode
        for(auto h:{n.stats,p.stats}){
            jac=jac+h.direct.get();
            denom=denom+h.ry.get();
            top=top+h.rg.get()*sym(gate_rate)+sym(resistor*(R+2*Jr))
                     +h.db.get()*(sym(resistor*(3*R+2*Jr))+sym(absI(h.inj.get())));
        }
        cout<<"charge coordinate diagonal >= "<<jac.a<<" fF\n";
        require(jac.a>0,"charge coordinate");
        require(denom.a>0,"Schur pivot");
        I speed=absI(top/denom);
        cout<<"Y slope <= "<<speed.b<<" V/ps pivot "<<denom<<" fF\n";
        for(auto h:{n.stats,p.stats}){
            I mb=resistor*(3*R-2*Jr)-absI(h.inj.get())-absI(h.cy.get())*speed-absI(h.cg.get())*gate_rate;
            I mj=resistor*(2*Jr-R)-absI(shunt)-h.cd.get()*speed;
            cout<<" Cbb "<<h.cbb.get()<<" Cj "<<h.cd.get()<<" fF margins "<<mb.a<<" "<<mj.a<<" mA\n";
            require(mb.a>0 && mj.a>0,"body boundary");
            I maxB=(resistor*(3*R+2*Jr)+absI(h.inj.get())+absI(h.cy.get())*speed+absI(h.cg.get())*gate_rate)/h.cbb.get();
            require(maxB.b<100,"centre slope");
        }
    }
};

// D is total load. On the nominal case work in fC. In the two extra
// tests work in fC/D and use monotonicity only for the explicit factor D.
struct Load {
    string mode;
    I minimum, factor, xi, reference;
    bool nominal()const{return mode=="nominal";}
    Load(int argc,char** argv,I highLoad,I prevLoad,I split,I last,I prev){
        require(argc==2,"need one load case");
        mode=argv[1];
        if(nominal()){
            minimum=highLoad;factor=1;xi=1/minimum;
        }else if(mode=="upper"){
            minimum=highLoad;factor=highLoad+split;reference=last;
            xi=hull(1/factor,1/minimum);
        }else{
            require(mode=="lower","unknown load case");
            minimum=prevLoad+split;factor=minimum;reference=prev;
            xi=hull(0,1/minimum);
        }
    }
    I coord(I v,I q)const{return nominal()?minimum*v+q:v+xi*q;}
    I voltage(I v,I q)const{return nominal()?(minimum*v+q)/minimum:v+xi*q;}
    void check(const char* gate,I t,I lo,I hi)const{
        require(t.a>0 && t.a<t.b,"duration");
        if(nominal()){
            require(t.a>lo.b && t.b<hi.a,"outside claimed interval");
            cout<<gate<<" delay "<<t<<" ps\n";
        }else{
            bool upper=mode=="upper";
            require(upper?t.b<reference.a:t.a>reference.b,"shunt test failed");
            cout<<gate<<" "<<mode<<" bound "<<(upper?t.b:t.a)<<" ps vs "<<reference<<" ps\n";
        }
        cout<<"PASS "<<gate<<" "<<mode<<endl;
    }
};
