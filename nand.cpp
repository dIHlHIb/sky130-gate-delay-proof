#include "stack.hpp"
#include <map>
const I RP=.005,JP=.0035;
const I rampY=bound(1.74,1.83),postY=bound(.9,1.83);
const I initial=bound(1.7999,1.8001);
RailDevice pa{P,RP,JP,{}},pb{P,RP,JP,{}};
Range diagX,diagY,ip,fy,yy,fb,mb,mj,mk,sv,cx,limit;
int countBoxes=0;
I alpha=.42;
Slice pullup(I g,I y,bool test=false){
    Slice p=pa.at(g,y,test)+pb.at(rail,y,test);
    ip.add(p.i);return p;
}
void checkY(I C){
    I jac=C+diagY.get(),denom=C+yy.get(),num=absI(ip.get())+2*absI(shunt)+fy.get();
    for(auto h:{pa.stats,pb.stats}){
        jac=jac+h.direct.get();
        denom=denom+h.ry.get();
        num=num+absI(h.rg.get())*gate_rate+resistor*(RP+2*JP)
               +absI(h.db.get())*(resistor*(3*RP+2*JP)+absI(h.inj.get()));
        I mr=resistor*(3*RP-2*JP)-absI(h.inj.get())-absI(h.cy.get())*YS-absI(h.cg.get())*gate_rate;
        I jr=resistor*(2*JP-RP)-absI(shunt)-h.cd.get()*YS;
        cout<<"P margins "<<mr.a<<" "<<jr.a<<" mA\n";
        require(mr.a>0 && jr.a>0,"P boundary");
        require(((resistor*(3*RP+2*JP)+absI(h.inj.get())+absI(h.cy.get())*YS+absI(h.cg.get())*gate_rate)/h.cbb.get()).b<100,"P slope");
    }
    cout<<"charge coordinate diagonal dominance X >= "<<diagX.get().a<<" Y >= "<<jac.a<<" fF\n";
    require(jac.a>0 && diagX.get().a>0,"charge coordinates");
    cout<<"N margins "<<mb.get().a<<" "<<mj.get().a<<" "<<mk.get().a<<" mA\n";
    cout<<"Cx "<<cx.get()<<" fF Cy "<<denom<<" coupling <= "<<fb.get().b<<" fF |X'| <= "<<sv.get().b<<" |Y'| <= "<<(num/denom).b<<" V/ps\n";
    require(denom.a>fb.get().b && (num/denom).b<YS.a,"Y speed");
}
struct Row{
    I qx,vx; // stack charge, its time derivative
    Slice out; // output diffusion charge and current of upper n
    I x,y,g;
};
struct Slab{
    vector<Row> rows;
    void add(const Stack& u,const Stack& l){
        I vel=u.i-l.i+2*(shunt+jumpI);
        if(l.x.b>=0)vel=vel-hull(0,l.sub);
        rows.push_back({u.qx+l.qx,vel,{u.qy,u.i+u.sub+shunt},u.x,u.y,u.g});
    }
    // Barrier certificates. For v>=0, if Qdot>=v whenever Q<q*,
    // Q(t)>=min(Q(0)+vt,q*). For v<0 use the last crossing of q*.
    I advance(I start,I dt){
        double lo=-1e10,hi=1e10;
        for(int i=-80;i<=80;i++){
            I v=I(i)/400,step=dt*v;
            double floor=1e10,ceil=-1e10;
            for(auto& r:rows){
                if(r.vx.a<=v.b)floor=min(floor,r.qx.a);
                if(r.vx.b>=v.a)ceil=max(ceil,r.qx.b);
            }
            lo=max(lo,min((pt(start.a)+step).a,(pt(floor)+hull(0,step)).a));
            hi=min(hi,max((pt(start.b)+step).b,(pt(ceil)+hull(0,step)).b));
        }
        return {lo,hi};
    }
};
bool intersects(I a,I b){return a.a<=b.b && a.b>=b.a;}
using Key=pair<double,double>;
map<Key,Stack> cacheB;
const Stack& bottom(I x){
    auto k=make_pair(x.a,x.b);
    if(!cacheB.count(k))cacheB.emplace(k,Stack(x,rail,0,false,x.a<0));
    return cacheB.at(k);
}
Slab sample(I g,I y,I x,int nx,int ny){
    Slab sl;
    for(int k=0;k<nx;k++){
        I a=piece(x,k,nx);
        for(int j=0;j<ny;j++){
            I b=piece(y,j,ny);
            if(a.a<0){
                I z=high(a,0);
                sl.add(Stack(z,g,b,true),bottom(z));
            }
            if(a.b>=0){
                I z=low(a,0);
                sl.add(Stack(z,g,b,true),bottom(z));
            }
        }
    }
    return sl;
}
void verify(I x,I g,I y,I slope,int depth=0,I br=sym(RB),I bl=sym(RB)){
    auto u=Stack(x,g,y,true,false,br);
    auto l=depth<3?bottom(x):Stack(x,rail,0,false,x.a<0,bl);
    Margins m(u,l,slope);countBoxes++;
    if(m.worst()<=0 || (u.xdiag+l.xdiag).a<=0){
        if(depth==10){
            cerr<<"failure "<<x<<" "<<g<<" "<<y<<" "<<br<<" "<<bl<<" m "<<m.mb[0]<<" "<<m.mb[1]<<" j "<<m.mj[0]<<" "<<m.mj[1]<<endl;
            throw runtime_error("body face");
        }
        for(int j=0;j<2;j++){
            I X=x,G=g,Y=y,B=br,L=bl;
            switch(depth%5){
                case 0:X=piece(x,j,2);break;
                case 1:Y=piece(y,j,2);break;
                case 2:L=piece(bl,j,2);break;
                case 3:B=piece(br,j,2);break;
                case 4:if(g.width()>1e-5)G=piece(g,j,2);else X=piece(x,j,2);
            }
            verify(X,G,Y,slope,depth+1,B,L);
        }
        return;
    }
    for(int h=0;h<2;h++){mb.add(m.mb[h]);mj.add(m.mj[h]);mk.add(m.mk[h]);}
    require(((resistor*(3*RB+RJ+RK)+absI(l.sub)+absI(l.cx)*m.speed)/l.cb).b<100,"N slope");
    diagX.add(u.xdiag+l.xdiag);diagY.add(u.ydiag);
    sv.add(m.speed);cx.add(m.cap);yy.add(u.yy);fb.add(m.fb);
    fy.add(absI(u.i+u.sub)+absI(u.yg*slope)+absI(u.yx)*m.speed
           +resistor*(RB+2*RK)+absI(u.ry)*(resistor*(3*RB+RJ+RK)+absI(u.sub)));
}
I weighted(I x,I y){
    Range r;
    for(int j=0;j<2;j++){
        I z=piece(x,j,2);
        Range a,b;
        for(int k=0;k<6;k++){
            I v=piece(sym(RB),k,6);
            auto top=N.run(rail-z,y-z,v-z,0),bot=N.run(rail,z,v,0);
            a.add(1e3*((1-alpha)*top.id+top.isub));
            b.add(1e3*alpha*(bot.id+bot.isub));
        }
        r.add(a.get()+b.get()+shunt+2*alpha*(shunt+jumpI));
    }
    return r.get();
}
int main(int argc,char** argv){
    init();cout<<setprecision(11)<<unitbuf;cerr<<setprecision(10);
    Load load(argc,argv,166.636,63.2852,15.5,862.8026,337.9392);
    auto first=sample(0,initial,bound(-.0001,.0001),1,1);
    Range initQ,initY;
    for(auto r:first.rows){initQ.add(r.qx);initY.add(r.out.q);}
    I q=initQ.get(),w=initY.get()+pullup(0,initial).q;
    cout<<"initial X and nonload Y "<<q<<" "<<w<<" fC\n";
    Range parasitic,iramp,xr;
    I dq=0,x=bound(-.06,.13),allx=bound(-.06,.47);
    const int steps=225;
    for(int k=0;k<steps;k++){
        I g=rail*I(k,k+1)/steps,dt=ramp/steps;
        int ny=4;
        Slab s=sample(g,rampY,x,int(ceil(x.width()/.005)),ny);
        I inner=s.advance(q,hull(0,dt));
        q=s.advance(q,dt);
        Range rx;
        Envelope a,p;
        for(int j=0;j<9;j++)p.add(pullup(g,piece(rampY,j,9),true));
        for(auto r:s.rows)if(intersects(inner,r.qx)){
            if(r.x.a==x.a || r.x.b==x.b){
                cerr<<k<<" "<<x<<" Q "<<inner<<" wall "<<r.qx<<" x "<<r.x<<endl;throw runtime_error("X wall");
            }
            rx.add(r.x);a.add(r.out);
            verify(r.x,g,r.y,gate_rate);
        }
        xr.add(rx.get());
        x=meet(allx,rx.get()+sym(.035));
        auto z=a.get()+p.get();
        dq=dq+dt*z.i;iramp.add(z.i);parasitic.add(z.q);
        if(k%50==0 || k==steps-1)cout<<"step "<<k<<" "<<rx.get()<<" "<<q<<" checks "<<countBoxes<<'\n';
    }
    I ycheck=load.voltage(initial,w-hull(0,ramp*iramp.get())-parasitic.get());
    cout<<"ramp X "<<xr.get()<<" Y "<<ycheck<<" transferred "<<dq<<" fC\n";
    require(ycheck.a>rampY.a&&ycheck.b<rampY.b,"ramp Y");
    I after=load.coord(initial,w-dq+alpha*q);
    I xp=bound(.13,.43);
    require(x.a>xp.a&&x.b<xp.b,"X entry");
    Slab s=sample(rail,postY,xp,75,96);
    // Constant post-ramp tube by the sign of Qdot at its boundaries.
    double lo=q.a,hi=q.b;
    for(auto r:s.rows){
        if(r.vx.a<=0)lo=min(lo,r.qx.a);
        if(r.vx.b>=0)hi=max(hi,r.qx.b);
    }
    I tube(lo,hi);Range rx;
    cout<<"post Qx "<<tube<<" fC\n";
    ClockProof clock;
    Range finish,wall,curr;
    for(auto r:s.rows)if(intersects(tube,r.qx)){
        require(r.x.a>xp.a&&r.x.b<xp.b,"X post wall");
        rx.add(r.x);
        verify(r.x,rail,r.y,0);
        Slice p=pullup(rail,r.y,true),out=r.out+p;
        I par=out.q+alpha*meet(r.qx,tube),current=meet(out.i-alpha*r.vx,p.i+weighted(r.x,r.y));
        curr.add(current);
        clock.add(load.coord(r.y,par),current);
        if(intersects(r.y,halfrail))finish.add(load.coord(halfrail,par));
        if(r.y.b==postY.b)wall.add(load.coord(pt(postY.b),par));
    }
    cout<<"post X "<<rx.get()<<" I "<<curr.get()<<" W "<<after<<" end "<<finish.get()<<" wall "<<wall.get()<<'\n';
    require(wall.get().a>after.b,"post Y");
    checkY(load.minimum);
    I time=load.factor*clock.time(finish.get(),after)+ramp/2;
    require(countBoxes>0,"no body checks");
    cout<<"checks "<<countBoxes<<" slabs "<<steps<<endl;
    load.check("nand2",time,736.59,786.33);
}
