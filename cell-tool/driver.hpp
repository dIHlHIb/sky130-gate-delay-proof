#pragma once
#include "base.hpp"
#include <unistd.h>
#include <sys/resource.h>
#include <sys/statvfs.h>
#ifdef __APPLE__
#include <mach/mach.h>
#endif
using Timer=chrono::steady_clock;
const auto began=Timer::now();
double elapsed(){return chrono::duration<double>(Timer::now()-began).count();}
long where=0,counted=0;
static_assert(sizeof(double)==8 && sizeof(long)==8 && endian::native==endian::little);
string header;
void run(const char*);
long rss(){
    rusage u{};
    require(!getrusage(RUSAGE_SELF,&u),"usage");
#ifdef __APPLE__
    return u.ru_maxrss;
#else
    return u.ru_maxrss*1024;
#endif
}
long footprint(){
#ifdef __APPLE__
    task_vm_info_data_t t{};
    mach_msg_type_number_t n=TASK_VM_INFO_COUNT;
    if(task_info(mach_task_self(),TASK_VM_INFO,(task_info_t)&t,&n)==KERN_SUCCESS)
        return t.ledger_phys_footprint_peak;
#endif
    return 0;
}
int main(int argc,char** argv){
    cout<<setprecision(15);
    bool ok=false;
    if(argc<3||argc%2==0)return 2;
    try{
        init();
        if(string(argv[1])!="-")require(freopen(argv[1],"r",stdin),"input file");
        require(bool(getline(cin,header)) && header.size()<8192,"header");
        configure();
        cin>>ws;
        require(cin.eof(),"unexpected problem data");
        struct statvfs st{};
        require(!statvfs(".",&st)&&st.f_bavail*st.f_frsize>5000000000UL,"low disk");
        run(argv[2]);
        ok=true;
    }catch(exception &e){cout<<"NOT_PROVED "<<e.what();}
    cout<<" at_tick="<<where<<" records="<<counted<<" seconds="<<elapsed()
        <<" rss_B="<<rss()<<" footprint_B="<<footprint()<<" file="<<argv[2]<<endl;
    if(argc>3){
        if(!ok)setenv("HD_ANY_FAILURE","1",1);
        argv[2]=argv[0];execv(argv[0],argv+2);
        return 2;
    }
    return !ok||getenv("HD_ANY_FAILURE");
}
