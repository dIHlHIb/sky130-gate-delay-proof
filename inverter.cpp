#include "timing.hpp"
int main(int argc,char** argv){
    init();cout<<setprecision(12)<<unitbuf;
    Load load(argc,argv,181.284,67.8883,23,616.8033,239.6302);
    Pair cell(load.minimum,.005,.0035);
    I yr=bound(1.70,1.86),yp=bound(.90,1.86),y0=bound(1.7999,1.8001);
    I start=cell.at(0,y0).q;
    Range par;
    I transferred=0;
    int ng=180,ny=16;
    for(int k=0;k<ng;k++){
        I g=rail*I(k,k+1)/ng;
        Envelope r;
        for(int j=0;j<ny;j++){
            auto a=cell.at(g,piece(yr,j,ny),true);
            r.add(a);par.add(a.q);
        }
        I dq=(r.get().i*ramp)/ng;
        // g/rail spans (at least) [k/ng,(k+1)/ng] up to endpoints;
        // use outward-decimal guard by evaluating g as rail*[k,k+1]/ng.
        transferred=transferred+dq;
    }
    cout<<"ramp nonload Q0 "<<start<<" transferred "<<transferred<<" parasitic "<<par.get()<<" fC\n";
    I rampV=load.voltage(y0,start-hull(0,ramp*cell.dyn.get())-par.get());
    cout<<"ramp Y "<<rampV<<'\n';
    require(rampV.a>yr.a && rampV.b<yr.b,"ramp boundary");
    I after=load.coord(y0,start-transferred);
    ClockProof proof;
    for(int k=0;k<480;k++){
        I y=piece(yp,k,480);
        auto a=cell.at(rail,y,true,4);
        proof.add(load.coord(y,a.q),a.i);
    }
    I end=load.coord(halfrail,cell.at(rail,halfrail).q);
    I upper=load.coord(pt(yp.b),cell.at(rail,pt(yp.b)).q);
    cout<<"post start "<<after<<" end "<<end<<" upper wall "<<upper<<"\n";
    require(upper.a>after.b,"escape upper");
    cell.invariance();
    I time=load.factor*proof.time(end,after)+ramp/2;
    load.check("inv",time,516.29,529.12);
}
