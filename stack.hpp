#pragma once
#include "timing.hpp"
// Stack central B, near (at X) J, far K body offsets, volts.
const I RB=.006,RJ=.006,RK=.0035,YS=.025;
const I rad[3]={RB,RJ,RK};
struct Stack{
    I x,g,y,b; // electric coordinates
    I i,sub,qx,qy;
    I xdiag,ydiag,cb,cx,cy,cg,rx,ry,xx,xy,xg,yx,yy,yg,cj,ck;
    Stack(I node,I gate,I out,bool top,bool rev=false,I br=sym(RB)):x(node),g(gate),y(out),b(br){
        I G=top?g-x:rail,D=top?y-x:x,B=top?b-x:b;
        auto op=rev?N.run(G-D,-D,B-D,0):N.run(G,D,B,0);
        i=op.id*(rev?-1e3:1e3);sub=1e3*op.isub;
        Caps a=charges(N,G,D,B,rev);
        J bulk=1e15*a.qb,q=1e15*(top?a.qs:a.qd),r=1e15*a.qd;
        auto near=[&](J z){return top?-(z.g+z.y+z.b):z.y;};
        auto far=[&](J z){return top?z.y:I(0);};
        auto gateD=[&](J z){return top?z.g:I(0);};
        Junction j=junction(N,sym(RJ)-x),k=junction(N,sym(RK)-(top?y:I(0)));
        cj=j.c;ck=k.c;cb=bulk.b;cx=near(bulk);cy=far(bulk);cg=gateD(bulk);
        require(cb.a>0 && cj.a>0 && ck.a>0,"Cbb/Cj");
        rx=q.b/cb;ry=top?r.b/cb:I(0);
        xdiag=near(q)+cj-absI(far(q));
        ydiag=top?far(r)+ck-absI(near(r)):I(0);
        xx=near(q)-rx*cx;xy=far(q)-rx*cy;xg=gateD(q)-rx*cg;
        yx=top?near(r)-ry*cx:I(0);
        yy=top?far(r)-ry*cy:I(0);
        yg=top?gateD(r)-ry*cg:I(0);
        qx=q.v-j.q+jumpQ;qy=r.v-k.q;
    }
};
I coeff(int z,I r){
    return z==0?1+3*r:z==1?-2-r:-r;
}
struct Margins{
    I speed,cap,mb[2],mj[2],mk[2],fb;
    Margins(const Stack&u,const Stack&l,I slope){
        I cx=u.xx+l.xx;
        require(cx.a>0,"Cx");
        cap=cx;
        I gy=sym(YS);
        I fx=u.i-l.i-u.xg*slope-u.xy*gy-u.rx*u.sub-l.rx*l.sub;
        // If x<0 the impact current is at ground instead of X.
        if(l.x.b>=0)fx=fx-hull(0,l.sub);
        const Stack* a[]={&u,&l};
        I sum=0;
        for(auto h:a)for(int k=0;k<3;k++)sum=sum+absI(coeff(k,h->rx))*rad[k];
        speed=(absI(fx)+sum*resistor)/cx;
        fb=absI(u.xy*u.yx)/cx;
        for(int j=0;j<2;j++){
            auto& z=*a[j];
            I r=-z.cx/cx,t=z.cj/cx;
            I mb0=absI(z.sub-z.cy*gy-z.cg*slope+r*fx),mj0=absI(shunt)+absI(t*fx);
            for(int h=0;h<2;h++)for(int k=0;k<3;k++){
                I c=coeff(k,a[h]->rx);
                I ab=r*c+(h==j?(k==0?-3:1):0);
                I aj=t*c+(h==j?(k==0?1:k==1?-2:0):0);
                mb0=mb0+resistor*rad[k]*((h==j&&k==0)?ab:absI(ab));
                mj0=mj0+resistor*rad[k]*((h==j&&k==1)?aj:absI(aj));
            }
            mb[j]=-mb0;mj[j]=-mj0;
            mk[j]=resistor*(2*RK-RB)-absI(shunt)-z.ck*YS;
        }
    }
    double worst()const{return min({mb[0].a,mb[1].a,mj[0].a,mj[1].a,mk[0].a,mk[1].a});}
};
