#pragma once
#include "base.hpp"
// Separately written slab replay. Uses the device and interval library, no
// search, solver, path generator, energy or wrapping routines.
using Ten=array<I,NS>;
using Lin=array<Ten,NS>;
using Map=array<Vec,NS>;
struct Ellipsoid {
    Box pivot{};
    IMat coeff{};
    Mat transform{};
    Ten gap{};
    double least=1,maxlink=1,mind=1;
    static constexpr double a=.85;
    explicit Ellipsoid(const Stamp& t){
        Lin A{};A[0][0]=loadFF;
        for(int n=0;n<int(mos.size());n++){
            auto &m=mos[n];
            int p=m.p;
            for(int k:{p+1,p+2}){
                I d=t.c[k][k];pivot[k]=d*(1-a*d);
            }
            int pos[3]={m.d,m.g,m.s};
            I both[3][3];
            for(int dir=1;dir>=0;dir--){
                const auto &v=t.modes[n][dir].c;
                I diag=v[3][3],dk=diag*(1-a*diag);
                require(dk.a>0,"body pivot");
                pivot[p]=dir?dk:hull(pivot[p],dk);
                I cross[3],bound=0;
                for(int i=0;i<3;i++){
                    I a1=v[i][3],a2=v[3][i];
                    cross[i]=(a1+a2)/2-a*diag*a2;
                    if(pos[i]<S){
                        I g=(a2+(1-2*a*diag)*a1)/2;
                        auto& c=coeff[p][pos[i]];
                        c=dir?g:hull(c,g);
                        bound=bound+absI(cross[i]/dk);
                    }
                }
                maxlink=max(maxlink,bound.b);
                for(int i=0;i<3;i++)if(pos[i]<S)for(int j=0;j<3;j++)if(pos[j]<S){
                    I term=(v[i][j]+v[j][i])/2-a*v[3][i]*v[3][j]-cross[i]*cross[j]/dk;
                    if(dir)both[i][j]=term;
                    else A[pos[i]][pos[j]]=A[pos[i]][pos[j]]+hull(both[i][j],term);
                }
            }
        }
        for(int k=S;k<NV;k++)mind=min(mind,pivot[k].a);
        require(mind>.0001 && maxlink<100,"body inverse");
        Mat lower{};
        for(int j=0;j<S;j++)for(int i=j;i<S;i++){
            double s=A[i][j].mid();
            for(int k=0;k<j;k++)s-=lower[i][k]*lower[j][k];
            if(i==j){require(s>0,"positive proposal");lower[i][j]=sqrt(s);}
            else lower[i][j]=s/lower[j][j];
        }
        for(int i=0;i<S;i++)for(int j=0;j<=i;j++){
            double v=i==j;
            for(int k=j;k<i;k++)v-=lower[i][k]*transform[k][j];
            transform[i][j]=v/lower[i][i];
        }
        Lin U{};
        for(int j=0;j<S;j++)for(int k=0;k<=j;k++)
            for(int i=0;i<S;i++)U[i][j]=U[i][j]+A[i][k]*pt(transform[j][k]);
        for(int i=0;i<S;i++){
            I lo=0;
            for(int j=0;j<S;j++){
                I v=0;
                for(int k=0;k<=i;k++)v=v+pt(transform[i][k])*U[k][j];
                lo=lo+(i==j?v:-absI(v));
            }
            gap[i]=pt(lo.a);least=min(least,lo.a);
        }
        require(least>1e-5,"Schur comparison");
        I nrm=0;
        for(int i=0;i<S;i++)for(int j=0;j<=i;j++)nrm=nrm+sq(pt(transform[i][j]));
        require(nrm.b<200,"inverse scale");
    }
    // Bound the dual quadratic form by separate row margins.
    enum class Use { energy, speed };
    I dual(const Box& w,Use goal,const Stamp&t,const Box *combined=nullptr)const{
        I total=0;
        Ten y{};
        for(int i=0;i<S;i++)y[i]=combined?(*combined)[i]:w[i];
        for(const auto &m:mos){
            int p=m.p;
            for(int i:{m.d,m.s,m.g})if(i<S){
                I u=coeff[p][i];
                // The completed energy square uses coeff. The ordinary
                // velocity inverse uses x.
                if(goal!=Use::energy){
                    auto &pair=t.modes[&m-mos.data()];
                    int j=i==m.g?1:i==m.d?0:2;
                    auto elem=[&](int dir){
                        const auto &v=pair[dir].c;
                        return .5*(v[3][j]+v[j][3])-a*v[3][3]*v[3][j];
                    };
                    u=hull(elem(0),elem(1));
                }
                y[i]=y[i]-w[p]*u/pivot[p];
            }
            if(!combined && m.d<S)y[m.d]=y[m.d]+w[p+1];
            if(!combined && m.s<S)y[m.s]=y[m.s]+w[p+2];
            for(int k=p;k<=p+2;k++)total=total+sq(w[k])/pivot[k];
        }
        I q=0;
        for(int i=0;i<S;i++){
            I v=0;
            for(int j=0;j<=i;j++){
                v=v+pt(transform[i][j])*y[j];
                if(goal==Use::speed)q=q+sq(pt(transform[i][j]))/gap[i];
            }
            total=total+sq(v)/gap[i];
        }
        if(goal==Use::speed)return root(low(total/pt(mind),0))+pt(maxlink)*root(low(q*total,0));
        
        return low(total/(4*a*sq(Rb)),0);
    }
};
// Sum of parallelepipeds. Store columns with half widths folded
// into the entries and enclose the rounding residual separately.
struct Columns{
    using Block=array<Ten,NS>;
    vector<Block> old;
    Ten middle{},fresh{},range{};
    long last=0;
    void move(const Lin& map,const Ten& forcing,long tick){
        Ten c=forcing,w{};
        for(int j=0;j<S;j++)for(int i=0;i<S;i++){
            c[i]=c[i]+map[i][j]*middle[j];
            w[i]=w[i]+map[i][j]*fresh[j];
        }
        for(auto &p:old){
            for(auto &col:p){
                Ten next{};
                for(int i=0;i<S;i++){
                    I v=0;
                    for(int j=0;j<S;j++)v=v+map[i][j]*col[j];
                    next[i]=pt(v.mid());
                    w[i]=w[i]+sym(absI(v-next[i]));
                }
                col=next;
            }
        }
        for(int i=0;i<S;i++){
            middle[i]=pt(c[i].mid());fresh[i]=w[i]+(c[i]-middle[i]);
        }
        if(tick-last>=4500000){
            last=tick;
            if(old.size()>=12){
                Block merged{};
                for(int i=0;i<S;i++){
                    I r=0;
                    for(int j=0;j<S;j++)r=r+absI(old[0][j][i])+absI(old[1][j][i]);
                    merged[i][i]=pt(r.b);
                }
                old.erase(old.begin());old[0]=merged;
            }
            old.emplace_back();
            for(int i=0;i<S;i++){
                old.back()[i][i]=pt(mag(fresh[i]));fresh[i]=0;
            }
        }
        for(int i=0;i<S;i++){
            range[i]=middle[i]+fresh[i];
            for(auto &p:old)for(auto &g:p)range[i]=range[i]+sym(absI(g[i]));
        }
    }
};
struct Record {
    int64_t tick;
    Vec center,radii;
    double rho;
};
Box node(const Record &r){
    Box z{};
    for(int j=0;j<NV;j++)z[j]=pt(r.center[j]);
    z[NV+2]=rail;
    z[NV]=stimulus(r.tick);
    return z;
}
Record first(){
    Record r{};
    r.center=seed;
    for(auto &x:r.radii)x=I(1e-9).b;
    return r;
}
struct Reviewer {
    bool protectedPair=false;
    int leg;
    Record prev=first();
    Stamp before;
    Columns reach;
    Map old{};
    double energy,least=1,fastest=0,bodyPeak=0,signalPeak=0;
    double minVolt=0,maxVolt=1.8;
    explicit Reviewer(int k):leg(k),before(node(prev),leg){
        auto x=node(prev);
        for(int j=0;j<NV;j++)x[j]=x[j]+sym(1e-9);
        Stamp s(x,leg);
        // H has largest eigenvalue 4.
        energy=(216*sq(I(1e-9))).b;
        for(int i=0;i<S;i++){
            I r=1e-14;
            for(int j=0;j<NV;j++)r=r+absI(s.c[i][j])*1e-9;
            reach.range[i]=reach.fresh[i]=sym(r);
        }
    }
    void step(Record to,bool usePair){
        auto t=to.tick;
        require(prev.tick<t && t<=20000*scale && (prev.tick>=corner||t<=corner),"bad times or ramp straddle");
        I h=I(t-prev.tick)/scale;
        require(to.rho>0 && to.rho<.1 && energy<sq(pt(to.rho)).a,"body handoff");
        Box lo=node(prev),hi=node(to),X{},difference{},slope{};
        for(int i=0;i<NV+3;i++){
            I rad=0;
            if(i<S){
                require(to.radii[i]>prev.radii[i] && to.radii[i]<.25,"signal handoff");
                rad=pt(to.radii[i]);signalPeak=max(signalPeak,rad.b);
            }else if(i<NV){
                rad=pt(to.rho)*((i-S)%3?I(.791):I(.708));
                bodyPeak=max(bodyPeak,rad.b);
            }
            X[i]=hull(lo[i],hi[i])+sym(rad);
            if(i<S){minVolt=min(minVolt,X[i].a);maxVolt=max(maxVolt,X[i].b);}
            difference[i]=hi[i]-lo[i];
            slope[i]=difference[i]/h;
            require(mag(slope[i])<10000,"steep path");
        }
        slope[NV]=slew(prev.tick);
        Stamp after(hi,leg),f(X,leg,true);
        Ellipsoid e(f);
        least=min(least,e.least);
        auto support=[&](const Box&v,double r,bool atStart=false){
            I s=0;
            for(int p=S;p<NV;p+=3)
                s=s+sq(v[p]+(v[p+1]+v[p+2])*.5)+sq(v[p+1])+sq(v[p+2]);
            I v0=pt(r)*root(low(.5*s,0));
            for(int j=0;j<S;j++)v0=v0+absI(v[j])*pt(atStart?prev.radii[j]:to.radii[j]);
            return v0;
        };
        // Two enclosures of the path displacement current. In the
        // quadratic comparison, cancel each signal-junction pair exactly.
        Box g{},force{},defect{},uncert{},sum{},cv{},junction{};
        cv[0]=slope[0]*loadFF;
        for(size_t n=0;n<mos.size();++n){
            const auto &m=mos[n];
            int u[4]={m.d,m.g,m.s,m.p};
            for(int j:{3,2,1,0}){
                auto eval=[&](int o){
                    I a=0;
                    for(int k:{3,2,1,0})a=a+slope[u[k]]*f.modes[n][o].c[j][k];
                    return a;
                };
                cv[u[j]]=cv[u[j]]+hull(eval(0),eval(1));
            }
            for(int j:{1,2}){
                int k=m.p+j, q=j==1?m.d:m.s;
                junction[k]=(slope[k]-slope[q])*f.c[k][k];
                junction[q]=junction[q]-junction[k];
            }
        }
        for(int i=0;i<NV;i++){
            I derivative=0,variation=0,current=(before.f[i]+after.f[i])*.5,cap=0;
            for(int j=0;j<=NV;j++){
                I d=f.jac[i][j];
                derivative=derivative+d*difference[j];
                variation=variation+absI((d-pt(d.mid()))*difference[j]);
                cap=cap+f.c[i][j]*slope[j];
            }
            I noise=2*f.err[i];
            I radius=support(f.jac[i],to.rho)+.5*absI(derivative)+noise;
            I driveI=meet(f.f[i],current+sym(radius));
            sum[i]=driveI-cv[i];
            g[i]=driveI-meet(cap,cv[i]+junction[i]);
            uncert[i]=variation*.25+noise;
            force[i]=f.f[i]-slope[NV]*f.c[i][NV];
            if(i<S){
                force[i]=force[i]+sym(2e-9);
                g[i]=g[i]+sym(2e-9);
                sum[i]=sum[i]+sym(2e-9);
            }else{
                auto&m=mos[(i-S)/3];
                auto drive=[&](const Box&x){
                    if(i==m.p)return Rb*((x[i]-x[m.b])+(x[i]-x[i+1])+(x[i]-x[i+2]));
                    return Rb*((x[i]-x[m.b])+(x[i]-x[m.p]));
                };
                I x=drive(lo),y=drive(hi);
                g[i]=g[i]-hull(x,y);
                sum[i]=sum[i]-hull(x,y);
                int q=i==m.p+1?m.d:m.s;
                if(i!=m.p && q<S)sum[q]=sum[q]+sum[i];
                force[i]=force[i]-drive(X);
                current=current-.5*(x+y);
            }
            defect[i]=before.q[i]-after.q[i]+h*current;
        }
        for(int i=0;i<NV;i++)force[i]=hull(0,force[i]);
        I speed=e.dual(force,Ellipsoid::Use::speed,f);
        fastest=max(fastest,speed.b);require(fastest<50000,"speed");
        I eq=pt(e.dual(g,Ellipsoid::Use::energy,f,&sum).b);
        I decay=ex(-2*Ellipsoid::a*Rb*h);
        double initial=energy;
        energy=(eq+(pt(energy)-eq)*decay).b;
        require(energy<sq(pt(to.rho)).a,"body escape");
        // A freely chosen change of coordinates on the left face.
        // Use H inverse in closed form on each body triple.
        auto R=inverse(f.center(),S);
        Map b{};
        for(int i=0;i<S;i++){
            Vec l{};
            for(int j=0;j<S;j++)for(int k=0;k<S;k++)l[j]+=f.jac[i][k].mid()*R[k][j];
            for(int k=S;k<NV;k++){
                double r=f.jac[i][k].mid();
                for(int j=0;j<S;j++)r-=l[j]*f.c[j][k].mid();
                b[i][k]=r/Rb.mid();
            }
            for(int k=S;k<NV;k+=3){
                double p=(2*b[i][k]+b[i][k+1]+b[i][k+2])*.25;
                b[i][k]=p;b[i][k+1]=.5*(p+b[i][k+1]);b[i][k+2]=.5*(p+b[i][k+2]);
            }
        }
        if(usePair){
            require(S==3 && prev.tick>=corner,"pair not applicable");
            b[1]=b[2]=Vec{};
        }
        require(!protectedPair || usePair,"lost pair invariant");
        array<Box,NS> C,F;
        Ten jump{},variation{},cost{};
        Mat mid{};
        for(int i=0;i<S;i++){
            C[i]=f.c[i];F[i]=f.jac[i];
            Box D{},stiff{};
            I v=g[i]+sym(2e-9),w=defect[i],err=uncert[i]+2e-9;
            for(int k=S;k<NV;k++){
                I coeff=pt(b[i][k]),change=coeff-pt(old[i][k]);
                v=v+coeff*g[k];w=w+coeff*defect[k];err=err+absI(coeff)*uncert[k];
                auto&m=mos[(k-S)/3];
                for(int j:{m.d,m.s,m.g,m.p,m.p+2,m.p+1})if(j<NV){
                    I res=Rb*H[k][j];
                    C[i][j]=C[i][j]+coeff*f.c[k][j];
                    F[i][j]=F[i][j]+coeff*(f.jac[k][j]-res);
                    D[j]=D[j]+change*f.c[k][j];
                    stiff[j]=stiff[j]+coeff*res;
                }
            }
            cost[i]=w+sym(h*err)+sym(1e-14);
            jump[i]=sym(support(D,root(pt(initial)).b,true));
            variation[i]=h*(v+sym(support(stiff,to.rho)));
            for(int j=0;j<S;j++)mid[i][j]=C[i][j].mid();
        }
        I radius=I(1)/4000;
        if(usePair){
            if(!protectedPair){
                I p=reach.range[1]+jump[1],q=reach.range[2]+jump[2];
                require((sq(p+q)+sq(q)).b<sq(radius).a,"charge ellipse entry");
            }
            // On the boundary V=(y1+y2)^2+y2^2, write y=Cii u + w,
            // y'=-g [[2,-1],[-1,1]] u + r. All entries enclose averages.
            I g0=pt(-f.jac[2][2].mid());
            I a=f.c[1][1],d=f.c[2][2],s=(f.c[2][1]+f.c[1][2])/2;
            I skew=(f.c[2][1]-f.c[1][2])/2;
            I det=a*d-sq(s),lower=pt(min(a.a,d.a))-absI(s);
            require(g0.a>0 && det.a>0 && lower.a>0,"pair pivots");
            I trace=(a+2*(s+d))*(1+sq(skew)/det);
            I w[3],r[3];
            for(int i:{1,2}){
                Box row=f.c[i];row[1]=row[2]=0;
                w[i]=support(row,to.rho)+1e-14;
                Box j=f.jac[i];
                for(int k:{1,2})j[k]=j[k]+g0*(i!=k?-1:(i==1?2:1));
                I change=0,cp=0;
                for(int k=NV;k>=0;k--){
                    change=change+f.jac[i][k]*difference[k];
                    cp=cp+slope[k]*f.c[i][k];
                }
                I base=(after.f[i]+before.f[i])/2-cp;
                r[i]=absI(base)+absI(change)/2+support(j,to.rho)+2*f.err[i]+2e-9;
            }
            I threshold=(radius-root(sq(w[1]+w[2])+sq(w[2])))/root(trace);
            I perturb=root((sq(w[1])+sq(w[2]))/lower);
            I rhs=radius*root(sq(r[1]+r[2])+sq(r[2]));
            require(threshold.a>perturb.b && (g0*threshold*(threshold-perturb)).a>rhs.b,"charge ellipse outward");
            protectedPair=true;
        }
        auto U=inverse(mid,S);
        Lin M{};auto handoff=to.radii;
        for(int i=0;i<S;i++){
            I value=0;Box row{};row[i]=1;
            Box rem=F[i];
            for(int j=0;j<S;j++){
                I reachable=reach.range[j]+jump[j]+hull(0,variation[j])+sym(1e-14);
                if(usePair && j>0)reachable=meet(reachable,sym(radius*root(I(3-j))+1e-14));
                value=value+pt(U[i][j])*reachable;
                double z=0;
                for(int k=0;k<S;k++)z+=F[i][k].mid()*U[k][j];
                I a=pt(z);
                for(int k=0;k<NV;k++){
                    rem[k]=rem[k]-a*C[j][k];
                    row[k]=row[k]-pt(U[i][j])*C[j][k];
                }
                M[i][j]=(i==j?1:0)+h*a;
                cost[i]=cost[i]+M[i][j]*jump[j]+h*a*(.5*variation[j]+sym(1e-14));
            }
            double bound=(absI(value)+support(row,to.rho)).b;
            require(bound<to.radii[i],"signal escape");
            handoff[i]=bound;
            cost[i]=cost[i]+sym(h*support(rem,to.rho));
        }
        reach.move(M,cost,t);old=b;
        if(usePair){
            Ten box=reach.range;
            for(int j:{1,2})box[j]=meet(box[j],sym(radius*root(I(3-j))));
            reach=Columns{};reach.range=reach.fresh=box;
        }
        prev=to;prev.radii=handoff;before=after;
    }
};
