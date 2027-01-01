#pragma once
#include "path.hpp"
// A group contains a box B in its own coordinates and a linear map P.
// Only the most recent innovations are merged at every step. Older
// groups rotate under the signed part of the dynamics.
using Small=array<I,NS>;
using Square=array<Small,NS>;
struct Group{
    Square P{};
    Small B{};
    Group(){for(int i=0;i<S;i++)P[i][i]=1;}
    Small support()const{
        Small a{};
        for(int i=0;i<S;i++)for(int j=0;j<S;j++)a[i]=a[i]+P[i][j]*B[j];
        return a;
    }
};
struct Flow{
    vector<Group> past;
    Small center{},recent{};
    long last=0;
    void advance(const Square&M,const Small&add,long now,Box&out){
        Small offset=add,y{};
        for(int i=0;i<S;i++)for(int j=0;j<S;j++){
            offset[i]=offset[i]+M[i][j]*center[j];
            y[i]=y[i]+M[i][j]*recent[j];
        }
        for(int i=0;i<S;i++){
            center[i]=pt(offset[i].mid());recent[i]=y[i]+(offset[i]-center[i]);
        }
        for(auto& g:past){
            Square Z{};
            for(int i=0;i<S;i++)for(int k=0;k<S;k++)for(int j=0;j<S;j++)
                Z[i][j]=Z[i][j]+M[i][k]*g.P[k][j];
            for(int i=0;i<S;i++)for(int j=0;j<S;j++){
                I p=pt(Z[i][j].mid());
                recent[i]=recent[i]+(Z[i][j]-p)*g.B[j];g.P[i][j]=p;
            }
        }
        if(now-last>=4500000){
            last=now;
            if(past.size()>=12){
                auto a=past[0].support(),b=past[1].support();
                past.erase(past.begin());past[0]=Group();
                for(int i=0;i<S;i++)past[0].B[i]=a[i]+b[i];
            }
            past.emplace_back();past.back().B=recent;recent={};
        }
        for(int i=0;i<S;i++)out[i]=center[i]+recent[i];
        for(auto&g:past){
            Small z=g.support();
            for(int i=0;i<S;i++)out[i]=out[i]+z[i];
        }
    }
};
