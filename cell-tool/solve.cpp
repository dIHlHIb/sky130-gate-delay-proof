#include "slab.hpp"
#include "driver.hpp"

// The DC iterate is just a proposal. The reader tests its own contraction.
void initDC(){
    for(int it=0;it<30;it++){
        Box v=startBox();
        Stamp a(v,1,true);
        Mat M{};Vec rhs{},d{};
        for(int i=0;i<NV;i++){
            rhs[i]=a.f[i].mid();
            for(int j=0;j<NV;j++){
                M[i][j]=a.jac[i][j].mid()-Rb.mid()*H[i][j];
                if(H[i][j])rhs[i]-=Rb.mid()*H[i][j]*(seed[j]-v[mos[(i-S)/3].b].mid());
            }
        }
        Mat P=inverse(M,NV);double norm=0;
        for(int i=0;i<NV;i++){
            for(int j=0;j<NV;j++)d[i]+=P[i][j]*rhs[j];
            norm=max(norm,abs(d[i]));
        }
        for(int i=0;i<NV;i++)seed[i]-=d[i]*min(1.,.12/max(norm,1e-20));
        if(norm<5e-15)return;
    }
    throw runtime_error("DC Newton iteration");
}
void run(const char *path){
    initDC();
    Vec v=start();
    State state=initial(1);
    Stamp a(reference(v,0),1);
    bool internalStack=any_of(mos.begin(),mos.end(),[](const Device& m){
        return m.d>0 && m.d<S && m.s>0 && m.s<S;
    });
    long step=200,lower=-1;
    Trial z{};z.body=.00005;for(int j=0;j<S;j++)z.x[j]=.0001;
    ofstream out(path,ios::binary|ios::trunc);
    out.exceptions(ios::failbit|ios::badbit);
    out<<header<<'\n';
    out.write((char*)seed.data(),NV*8);
    auto pos=out.tellp();
    long claim[2]={0,0};
    out.write((char*)claim,16);
    double factor=getenv("HD_STEP")?atof(getenv("HD_STEP")):1;
    require(factor>=.05 && factor<=5,"step factor");
    int retries=0;
    while(where<20000*scale && counted<120000 && elapsed()<600){
        long next=where+step;if(where<corner)next=min(next,corner);
        double h=double(next-where)/scale;
        Trial p=z;
        string reason="growth";
        bool ok=false;
        try{
            Vec y=predict(v,h,stimulus(next).mid(),1,2,&a);
            Stamp b(reference(y,next),1);
            for(int attempt=0;attempt<9;attempt++){
                Step check(where,next,v,y,a,b,state,p,1);
                if(check.inside(p)){
                    double r=p.x[0],sign=upward?1:-1;
                    bool candidate=max(sign*(v[0]-.9),sign*(y[0]-.9))+r>=-1e-15;
                    bool forced=sign*(y[0]-.9)>r+1e-15;
                    long tag=next+(check.end.guarded?(1L<<50):0);
                    out.write((char*)&tag,8);
                    out.write((char*)y.data(),NV*8);
                    out.write((char*)p.x.data(),S*8);
                    out.write((char*)&p.body,8);
                    if(candidate && lower<0)lower=where;
                    if(getenv("HD_TRACE") && (counted%100==0||candidate)){
                        cerr<<counted<<" "<<double(next)/scale<<" "<<h<<" "<<y[0]<<" "<<p.body;
                        for(int j=0;j<S;j++)cerr<<" "<<p.x[j];
                        cerr<<endl;
                    }
                    v=y;a=b;state=check.end;where=next;counted++;retries=0;
                    double inflate=where<scale?1.035:1.12;
                    z.body=check.need.body*inflate+1e-8;
                    for(int j=0;j<S;j++)z.x[j]=check.need.x[j]*inflate+1e-8;
                    double maxh=where<corner ? min(.05,.034*corner/50000000.) :
                                 min(.24,.045+.002*loadFF.mid());
                    if(internalStack){
                        double t=double(where)/scale;
                        if(t<.25)maxh=min(maxh,.001);
                        if(where<corner)maxh=min(maxh,.010);
                        else if(where-corner<20*scale)maxh=min(maxh,.022);
                        else maxh=min(maxh,.095);
                    }
                    step=min(max(1L,long(factor*maxh*scale)),long(step*1.18)+1);
                    ok=true;
                    if(forced){
                        claim[0]=lower-corner/2;claim[1]=where-corner/2;
                        out.seekp(pos);out.write((char*)claim,16);out.close();
                        cout<<"PROPOSAL "<<claim[0]<<" "<<claim[1];
                        return;
                    }
                    break;
                }
                if(check.need.body>=p.body)p.body=check.need.body*(where<scale?1.03:1.12)+1e-9;
                for(int j=0;j<S;j++)if(check.need.x[j]>=p.x[j])p.x[j]=check.need.x[j]*(where<scale?1.03:1.12)+1e-9;
            }
        }catch(const ios_base::failure&){throw;}
         catch(const exception&e){reason=e.what();}
        if(!ok){
            if(getenv("HD_TRACE"))cerr<<"retry "<<double(where)/scale<<" "<<h<<" "<<reason<<endl;
            step/=2;
            if(!step || ++retries>12)throw runtime_error(reason);
        }
    }
    throw runtime_error("time or record limit");
}
