#include "review.hpp"
#include "dc.hpp"
#include "driver.hpp"

// No path finder, solver energy implementation or trusted numerical log.
void run(const char* path){
    ifstream in(path,ios::binary|ios::ate);
    long size=in.tellg();
    require(size>0 && size<60000000,"missing or oversized certificate");
    in.seekg(0);
    string recorded(header.size()+1,' ');
    require(bool(in.read(recorded.data(),recorded.size())) && recorded==header+"\n","statement mismatch");
    auto read=[&](void* data,int bytes){
        require(bool(in.read((char*)data,bytes)),"short record");
    };
    long claim[2];
    read(seed.data(),8*NV);
    read(claim,16);
    require(claim[0]>0 && claim[0]<=claim[1] && claim[1]<=20000*scale &&
            50*(claim[1]-claim[0])<claim[0],"claim range or 2 percent width");
    for(int i=0;i<NV;i++)require(abs(seed[i])<=3,"DC seed");
    double distance=equilibrium();
    int dir=upward?1:-1;
    auto side=[&](double v){return dir*(pt(v)-halfrail);};
    require((side(seed[0])+I(1e-9)).b<0,"wrong initial side");
    Reviewer review(1);
    bool hit=false;
    long first=-1;
    while(in.tellg()<size){
        require(!hit,"extra bytes");
        Record r{};
        read(&r.tick,8);read(r.center.data(),8*NV);read(r.radii.data(),8*S);read(&r.rho,8);
        for(int i=0;i<NV;i++)require(abs(r.center[i])<=4,"reference range");
        I left=side(review.prev.center[0]),right=side(r.center[0]);
        bool usePair=r.tick>=(1L<<50);
        if(usePair)r.tick-=(1L<<50);
        review.step(r,usePair);
        if(first<0 && (hull(left,right)+pt(r.radii[0])).b>=0)first=where;
        hit=(right-pt(r.radii[0])).a>0;
        where=r.tick;
        counted++;
    }
    require(hit && first>=0 && in.peek()==EOF && in.eof() && !in.bad(),"no complete crossing");
    require(claim[0]<=first-corner/2 && claim[1]>=where-corner/2,"false timing window");
    cout<<"ACCEPT "<<claim[0]<<" "<<claim[1]<<" dc_V="<<distance
        <<" gap="<<review.least<<" vmin="<<review.minVolt<<" vmax="<<review.maxVolt
        <<" speed="<<review.fastest<<" max_rhoV="<<review.bodyPeak<<" max_signalV="<<review.signalPeak;
}
