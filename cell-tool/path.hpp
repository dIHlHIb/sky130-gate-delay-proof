#pragma once
#include "energy.hpp"
#include <optional>
Vec start(){
    Vec v{};for(int j=0;j<NV;j++)v[j]=seed[j];v[NV]=stimulus(0).mid();v[NV+2]=1.8;return v;
}
Box points(Vec v){
    Box x{};
    for(int j=0;j<T;j++)x[j]=pt(v[j]);
    x[NV+2]=rail;return x;
}
// Proposals only. Linearly implicit resistors with a centered signal
// estimate. The choice of reference has no bearing on soundness.
Vec predict(Vec v,double h,double end,int legacy,int iters=2,const Stamp* first=nullptr){
    Vec y=v;
    for(int it=0;it<iters;it++){
        double z=.5;Vec x{};
        for(int j=0;j<T;j++)x[j]=.5*(v[j]+y[j]);
        x[NV]=.5*(v[NV]+end);
        const Stamp* ptr=it==0?first:nullptr;
        optional<Stamp> obj;
        if(!ptr){obj.emplace(points(x),legacy);ptr=&*obj;}
        const Stamp& a=*ptr;
        Mat M=a.center(); Vec r{};
        for(int i=0;i<NV;i++){
            r[i]=h*a.f[i].mid()-M[i][NV]*(end-v[NV]);
            if(i>=S)for(int j=S;j<NV;j++)if(H[i][j]){
                r[i]-=h*Rb.mid()*H[i][j]*(v[j]-v[mos[(j-S)/3].b]);
                M[i][j]+=h*Rb.mid()*H[i][j]*max(.5,1.-.0005/h);
            }
        }
        Mat A=inverse(M,NV);
        y=v;y[NV]=end;
        for(int i=0;i<NV;i++)for(int j=0;j<NV;j++)y[i]+=A[i][j]*r[j];
    }
    return y;
}
