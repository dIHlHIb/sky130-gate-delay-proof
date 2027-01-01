#pragma once
#include "base.hpp"
constexpr double tau=.85; // in inverse fF
// Upper bound for r' (sym C - tau C_b' C_b)^-1 r.
// Junction rows eliminate exactly. Precondition via midpoint Cholesky
// and bound the remaining Rayleigh quotient by row sums.
struct Energy{
    IMat d{},link{},crossTerm{};
    double margin=0,linkMax=1;
    Mat l{};
    Energy(const Stamp&h){
        auto &c=h.bare;
        d[0][0]=loadFF;
        for(auto &a:mos){
            int p=a.p;
            int u[]={a.d,a.g,a.s};
            I mat[3][3];
            for(int orient:{0,1}){
                auto &m=h.modes[&a-mos.data()][orient].c;
                I v=m[3][3];I t=v*(1-tau*v);require(t.a>0,"energy center");
                d[p][p]=orient?hull(d[p][p],t):t;
                I x[3];
                for(int j=0;j<3;j++){
                    x[j]=.5*(m[j][3]+m[3][j])-tau*v*m[3][j];
                    I u0=.5*(m[3][j]+(1-2*tau*v)*m[j][3]);
                    crossTerm[p][u[j]]=orient?hull(crossTerm[p][u[j]],x[j]):x[j];
                    link[p][u[j]]=orient?hull(link[p][u[j]],u0):u0;
                }
                I size=0;
                for(int j=0;j<3;j++)if(u[j]<S)size=size+absI(x[j]/t);
                linkMax=max(linkMax,size.b);
                for(int i=0;i<3;i++)for(int j=0;j<3;j++){
                    I z=.5*(m[i][j]+m[j][i])-tau*m[3][i]*m[3][j]-x[i]*x[j]/t;
                    mat[i][j]=orient?hull(mat[i][j],z):z;
                    if(orient && u[i]<S && u[j]<S)d[u[i]][u[j]]=d[u[i]][u[j]]+mat[i][j];
                }
            }
            for(int k:{p+1,p+2}){
                I w=c[k][k];d[k][k]=w*(1-tau*w);
                require(d[k][k].a>0,"energy diffusion");
            }
        }
        Mat lower{};
        for(int i=0;i<S;i++)for(int j=0;j<=i;j++){
            double z=d[i][j].mid();for(int k=0;k<j;k++)z-=lower[i][k]*lower[j][k];
            if(i==j){require(z>0,"energy midpoint");lower[i][j]=sqrt(z);}
            else lower[i][j]=z/lower[j][j];
        }
        l=inverse(lower,S);
        IMat tmp{};
        for(int i=0;i<S;i++)for(int j=0;j<S;j++)for(int k=0;k<=i;k++)
            tmp[i][j]=tmp[i][j]+pt(l[i][k])*d[k][j];
        margin=1;
        for(int i=0;i<S;i++){
            I gap=0;
            for(int j=0;j<S;j++){
                I y=0;
                for(int k=0;k<=j;k++)y=y+tmp[i][k]*pt(l[j][k]);
                gap=gap+(i==j?y:-absI(y));
            }
            margin=min(margin,gap.a);
        }
        require(margin>0,"energy not coercive");
    }
    I radius(Box r,bool speed=false,const Box* condensed=nullptr)const{
        I sum=0,body=0,schur=0;
        for(int k=S;k<NV;k++){
            I x=sq(r[k]);sum=sum+x/d[k][k];body=body+x;
        }
        if(condensed)for(int j=0;j<S;j++)r[j]=(*condensed)[j];
        for(auto &a:mos){
            int p=a.p;
            for(int j:{a.d,a.g,a.s})if(j<S)r[j]=r[j]-(speed?crossTerm:link)[p][j]*r[p]/d[p][p];
            if(!condensed && a.d<S)r[a.d]=r[a.d]+r[p+1];
            if(!condensed && a.s<S)r[a.s]=r[a.s]+r[p+2];
        }
        for(int j=0;j<S;j++){
            I x=0;
            for(int i=0;i<=j;i++)x=x+pt(l[j][i])*r[i];
            schur=schur+sq(x);
        }
        I q=low(sum+schur/pt(margin),0);
        if(speed){
            I t=0;
            for(int j=0;j<S;j++)for(int k=0;k<=j;k++)t=t+sq(pt(l[j][k]));
            double lowD=1;
            for(int k=S;k<NV;k++)lowD=min(lowD,d[k][k].a);
            return root(low(q/pt(lowD),0))+pt(linkMax)*root(low(q*t/pt(margin),0));
        }
        return root(low(q/(4*tau)/sq(Rb),0));
    }
};
