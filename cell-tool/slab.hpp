#pragma once
#include "flow.hpp"
Box reference(Vec v,long t){
    Box x=points(v);
    x[NV]=stimulus(t);
    return x;
}
struct State{
    bool guarded=false;
    Mat B{};Flow flow{};
    Box q{}; // charge error, not including exchange at the reference
    double body; // upper bound on sqrt(b^t H b)
};
struct Trial{
    Vec x{}; // voltage radii about the straight path
    double body;
};
I weight(int k){return (k-S)%3==0?I(.708):I(.791);}
I bodyMax(const Box&row,double rho){
    // maximum over b^t H b <= rho^2
    I sum=0;
    for(int p=S;p<NV;p+=3){
        I u=row[p+1],v=row[p+2];
        sum=sum+sq(row[p]+.5*(u+v))+sq(u)+sq(v);
    }
    return pt(rho)*root(low(.5*sum,0));
}
I absDot(Box row,Trial t){
    I w=bodyMax(row,t.body);
    for(int j=0;j<S;j++)w=w+absI(row[j])*pt(t.x[j]);
    return w;
}
State initial(int leg){
    State s{};
    auto x=reference(start(),0);
    for(int j=0;j<NV;j++)x[j]=x[j]+sym(1e-9);
    Stamp a(x,leg);
    s.body=2e-8;
    require((216*sq(I(1e-9))).b<sq(pt(s.body)).a,"initial energy");
    for(int i=0;i<S;i++){
        I q=2e-14;
        for(int j=0;j<NV;j++)q=q+1e-9*absI(a.c[i][j]);
        s.flow.recent[i]=s.q[i]=sym(q);
    }
    return s;
}
struct Step{
    State end;
    Trial need{};
    double margin=0;
    Box speed{},tube{};
    // Enclose all prefixes, then the end. Endpoint stamps use exact
    // rail and input intervals. Only proposals use bare binary slopes.
    Step(long left,long right,Vec v,Vec y, const Stamp& a,const Stamp& b,
         const State& start, Trial z,int leg){
        require(left>=0 && left<right && (left>=corner || right<=corner),"time grid");
        I dt=when(right-left); Box x0=reference(v,left), x1=reference(y,right),p{},vel{},dx{};
        for(int j=0;j<T;j++){
            p[j]=hull(x0[j],x1[j]);
            dx[j]=x1[j]-x0[j];vel[j]=dx[j]/dt;
            I width=j<S?pt(z.x[j]):j<NV?weight(j)*pt(z.body):I(0);
            tube[j]=p[j]+sym(width);
        }
        vel[NV]=slew(left);vel[NV+1]=vel[NV+2]=0;
        Stamp h(tube,leg,true);
        Energy energy(h);margin=energy.margin;
        // r=F(v_actual)-C(v_actual)*p' minus reference resistors.
        Box r{},timevar{},bareForce{},intrinsic{};
        // Multiply before merging forward and reverse branches. Ignore
        // diffusion capacitance here: it cancels in the condensed residual.
        intrinsic[0]=loadFF*vel[0];
        for(auto &a:mos){
            auto &mode=h.modes[&a-mos.data()];
            int node[]={a.d,a.g,a.s,a.p};
            for(int i=0;i<4;i++){
                I x[2]{};
                for(int j=0;j<4;j++)for(int m:{0,1})
                    x[m]=x[m]+mode[m].c[i][j]*vel[node[j]];
                intrinsic[node[i]]=intrinsic[node[i]]+hull(x[0],x[1]);
            }
        }
        Box applied=intrinsic;
        for(auto &a:mos)for(int k:{a.p+1,a.p+2}){
            int u=k==a.p+1?a.d:a.s;
            applied[k]=h.c[k][k]*(vel[k]-vel[u]);
            applied[u]=applied[u]-applied[k];
        }
        for(int i=0;i<NV;i++){
            I drift=0,cap=0;
            for(int j=0;j<=NV;j++){
                drift=drift+h.jac[i][j]*dx[j];
                cap=cap+h.c[i][j]*vel[j];
            }
            I fm=.5*(a.f[i]+b.f[i]);
            I u=absDot(h.jac[i],z);
            I bound=u+.5*absI(drift)+2*h.err[i];
            I f=meet(h.f[i],fm+sym(bound));
            bareForce[i]=f-intrinsic[i];
            r[i]=f-meet(cap,applied[i]);
            if(i>=S){
                int k=mos[(i-S)/3].b;
                I r0=0,r1=0;
                for(int j=S;j<NV;j++)if(H[i][j]){
                    r0=r0+H[i][j]*(x0[j]-x0[k]);
                    r1=r1+H[i][j]*(x1[j]-x1[k]);
                }
                r[i]=r[i]-Rb*hull(r0,r1);
                bareForce[i]=bareForce[i]-Rb*hull(r0,r1);
            }
            I sum=0;
            for(int j=0;j<=NV;j++)sum=sum+absI(h.jac[i][j]-pt(h.jac[i][j].mid()))*absI(dx[j]);
            timevar[i]=.25*sum;
        }
        Box force{};
        for(int i=0;i<NV;i++){
            require(mag(vel[i])<10000,"path slope");
            force[i]=h.f[i]-h.c[i][NV]*vel[NV];
            if(i<S){
                force[i]=force[i]+I(-2e-9,2e-9);
                r[i]=r[i]+I(-2e-9,2e-9);
            }else{
                int k=mos[(i-S)/3].b;
                for(int j=S;j<NV;j++)if(H[i][j])force[i]=force[i]-Rb*H[i][j]*(tube[j]-tube[k]);
            }
        }
        for(int i=0;i<NV;i++)force[i]=hull(0,force[i]);
        require(energy.radius(force,true).b<50000,"velocity check");
        for(int i=0;i<S;i++)bareForce[i]=bareForce[i]+sym(2e-9);
        for(auto &a:mos){
            if(a.d<S)bareForce[a.d]=bareForce[a.d]+bareForce[a.p+1];
            if(a.s<S)bareForce[a.s]=bareForce[a.s]+bareForce[a.p+2];
        }
        I goal=pt(sq(energy.radius(r,false,&bareForce)).b);
        I p0=sq(pt(start.body)),p1=goal+(p0-goal)*ex(-2*dt*Rb*tau);
        end.body=root(low(p1,0)).b;
        need.body=max(start.body,end.body);
        // e(t)-e(0): use |Q'(v)-Q'(p)| local bounds. Corrected
        // observable, evaluated raw at p with a small value budget.
        Mat R=inverse(h.center(),S);
        // Combine a small fraction of body charges with each signal
        // charge, cancelling the leading fast deviations in its rate.
        auto &B=end.B;
        Mat L{};
        for(int i=0;i<S;i++){
            for(int j=0;j<S;j++)for(int k=0;k<S;k++)L[i][j]+=h.jac[i][k].mid()*R[k][j];
            for(int p=S;p<NV;p+=3){
                double u[3];
                for(int k=p;k<p+3;k++){
                    double w=h.jac[i][k].mid();
                    for(int j=0;j<S;j++)w-=L[i][j]*h.c[j][k].mid();
                    u[k-p]=w/Rb.mid();
                }
                B[i][p]=.5*(u[0]+.5*(u[1]+u[2]));
                B[i][p+1]=.5*(u[1]+B[i][p]);B[i][p+2]=.5*(u[2]+B[i][p]);
            }
        }
        // If two strongly conducting nodes have settled to their common
        // rail, a fixed ellipsoid of *physical* charge errors can avoid
        // unbounded growth from repeatedly forgetting orientation at ties.
        bool guard=start.guarded;
        if(!guard && S==3 && left>=corner){
            double rail0=round(v[1]/1.8)*1.8;
            double e=max(abs(v[1]-rail0),abs(v[2]-rail0));
            guard=e<.00002 && mag(start.q[1])+mag(start.q[2])<.00007 &&
                  h.jac[1][2].a>.05 && mag(h.jac[1][2]+h.jac[2][2])<.005;
        }
        end.guarded=guard;
        if(guard)B[1]=B[2]=Vec{};
        Box prefix{},delta{},reset{},balance{},noise{},stepQ{},defect{};
        IMat D{},Jf{};
        for(int i=0;i<NV;i++){
            stepQ[i]=a.q[i]-b.q[i]+dt*.5*(a.f[i]+b.f[i]);
            if(i>=S){
                int m=mos[(i-S)/3].b;
                for(int j=S;j<NV;j++)if(H[i][j])
                    stepQ[i]=stepQ[i]-dt*Rb*H[i][j]*(.5*(x0[j]+x1[j])-x0[m]);
            }
            defect[i]=timevar[i]+2*h.err[i];
        }
        for(int i=0;i<S;i++){
            D[i]=h.c[i];Jf[i]=h.jac[i];balance[i]=stepQ[i];noise[i]=defect[i];
            Box w{},bk{};speed[i]=r[i]+I(-2e-9,2e-9);
            for(int k=S;k<NV;k++){
                I b0=pt(B[i][k]),bd=b0-pt(start.B[i][k]);
                balance[i]=balance[i]+b0*stepQ[k];
                noise[i]=noise[i]+absI(b0)*defect[k];
                speed[i]=speed[i]+b0*r[k];
                auto &dev=mos[(k-S)/3];
                for(int j:{dev.d,dev.g,dev.s,dev.p,dev.p+1,dev.p+2}){
                    if(j<NV){
                        w[j]=w[j]+bd*h.c[k][j];
                        D[i][j]=D[i][j]+b0*h.c[k][j];
                        Jf[i][j]=Jf[i][j]+b0*(h.jac[k][j]-Rb*H[k][j]);
                        if(H[k][j])bk[j]=bk[j]+b0*Rb*H[k][j];
                    }
                }
            }
            speed[i]=speed[i]+sym(bodyMax(bk,z.body));
            reset[i]=sym(absDot(w,z));
            delta[i]=dt*speed[i];
            prefix[i]=start.q[i]+reset[i]+hull(0,delta[i])+I(-2e-14,2e-14);
        }
        const I rad=.00025;
        if(guard){
            I r=pt(-h.jac[2][2].mid());
            I ca=h.c[1][1],cb=h.c[1][2],c=h.c[2][1],d=h.c[2][2];
            I off=(cb+c)/2,det=ca*d-sq(off),minimum=min(ca.a,d.a)-absI(off);
            require(minimum.a>0 && det.a>0 && r.a>0,"guard coercivity");
            I L=(ca+2*d+2*off)*(1+sq((cb-c)/2)/det);
            I e[3],u[3];
            for(int i:{1,2}){
                Box row=h.c[i];row[1]=row[2]=0;
                e[i]=absDot(row,z)+1e-14;
                Box f=h.jac[i];f[1]=f[1]+(i==1?2:-1)*r;f[2]=f[2]+(i==2?1:-1)*r;
                I cap=0;
                for(int j=0;j<=NV;j++)cap=cap+h.c[i][j]*vel[j];
                I v0=.5*(a.f[i]+b.f[i])-cap;
                I jvar=0;
                for(int j=0;j<=NV;j++)jvar=jvar+h.jac[i][j]*dx[j];
                u[i]=absI(v0)+absDot(f,z)+.5*absI(jvar)+2*h.err[i]+2e-9;
            }
            I err=root(low(sq(e[1]+e[2])+sq(e[2]),0));
            I drive=root(low(sq(u[1]+u[2])+sq(u[2]),0));
            I A=(rad-err)/root(L),D=root(low((sq(e[1])+sq(e[2]))/minimum,0));
            if(getenv("HD_TRACE") && (A.a<=D.b || (r*A*(A-D)-rad*drive).a<=0))
                cerr<<"guard "<<A<<" "<<D<<" "<<r*A*(A-D)<<" "<<rad*drive<<" rho "<<z.body<<" x "<<z.x[1]<<" "<<z.x[2]<<endl;
            require(A.a>D.b && (r*A*(A-D)-rad*drive).a>0,"stack guard");
            if(!start.guarded){
                I l=start.q[1]+reset[1],k=start.q[2]+reset[2];
                require((sq(l+k)+sq(k)).b<sq(rad).a,"stack handoff");
            }
            prefix[1]=meet(prefix[1],sym(rad*root(I(2))+1e-14));
            prefix[2]=meet(prefix[2],sym(rad+1e-14));
        }
        Mat mid{};
        for(int i=0;i<S;i++)for(int j=0;j<S;j++)mid[i][j]=D[i][j].mid();
        R=inverse(mid,S);
        for(int i=0;i<S;i++){
            Box w{};w[i]=1;I rhs=0;
            for(int j=0;j<S;j++){
                rhs=rhs+pt(R[i][j])*prefix[j];
                for(int k=0;k<NV;k++)w[k]=w[k]-pt(R[i][j])*D[j][k];
            }
            need.x[i]=(absI(rhs)+absDot(w,z)).b;
        }
        if(!inside(z))return;
        Square M{};Small add{};
        for(int i=0;i<S;i++){
            Box rem=Jf[i];I lin=0;
            for(int j=0;j<S;j++){
                double w=0;
                for(int k=0;k<S;k++)w+=Jf[i][k].mid()*R[k][j];
                I A=pt(w);M[i][j]=(i==j?1:0)+dt*A;
                lin=lin+M[i][j]*reset[j]+dt*A*(.5*delta[j]+I(-2e-14,2e-14));
                for(int k=0;k<NV;k++)rem[k]=rem[k]-A*D[j][k];
            }
            I er=absDot(rem,z)+noise[i]+2e-9;
            add[i]=lin+balance[i]+sym(dt*er)+I(-2e-14,2e-14);
        }
        end.flow=start.flow;
        end.flow.advance(M,add,right,end.q);
        if(guard){
            end.q[1]=meet(end.q[1],sym(rad*root(I(2))));
            end.q[2]=meet(end.q[2],sym(rad));
            end.flow=Flow{};
            for(int j=0;j<S;j++)end.flow.recent[j]=end.q[j];
        }
    }
    bool inside(const Trial& z)const{
        if(need.body>=z.body)return false;
        for(int j=0;j<S;j++)if(need.x[j]>=z.x[j])return false;
        return true;
    }
};
