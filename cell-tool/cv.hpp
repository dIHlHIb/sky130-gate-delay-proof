#pragma once
#include "bsim.hpp"
// Forward interval derivatives only for quasi-static terminal charge.
// CV transcription used by both programs. Derivatives indexed by
// normalized gate, output and centre body, all relative to the fixed rail.
struct J{
    I v,g,y,b;
    J(I v=0,I g=0,I y=0,I b=0):v(v),g(g),y(y),b(b){}
    J(double v):v(v){}
};
inline J operator+(J x,J z){return {x.v+z.v,x.g+z.g,x.y+z.y,x.b+z.b};}
inline J operator-(J x){return {-x.v,-x.g,-x.y,-x.b};}
inline J operator-(J x,J z){return x+(-z);}
inline J operator*(J x,J z){return {x.v*z.v,x.g*z.v+x.v*z.g,x.y*z.v+x.v*z.y,x.b*z.v+x.v*z.b};}
inline J apply(I v,I d,J x){return {v,d*x.g,d*x.y,d*x.b};}
inline J operator/(J x,J z){return x*apply(1/z.v,-I(1)/sq(z.v),z);}
inline J sq(J x){return apply(sq(x.v),2*x.v,x);}
inline J root(J x){I r=root(x.v);return apply(r,.5/r,x);}
inline J ex(J x){I v=ex(x.v);return apply(v,v,x);}
inline J l1(J x){return apply(l1(x.v),1/(1+x.v),x);}
inline J power(J x,I p){I v=power(x.v,p);return apply(v,p*v/x.v,x);}
inline J theta(J x){
    require(x.v.b<34,"theta clip");J h=ex(x);
    I v=theta(x.v);
    return apply(v,-v*v*(h.v-1/h.v),x);
}
inline J poly(J g,I p,I cox){
    J t=g-p;
    I a=1e6*I(1.6021766207e-19,1.6021766341e-19)*si*1e23/sq(cox);
    I v=pos(t.v),r=root(1+2*v/a),u=2*v/(r+1);
    I w=1.12-.5*sq(u)/a-.05,h=root(sq(w)+.224);
    I slope=1-.5*(1-1/r)*(1+w/h);
    return apply(poly(g.v,p,cox),slope,g);
}
inline J cubic_smooth(J s,J d,I delta){
    I v=smooth(s.v,d.v,delta);
    auto der=[](I u,I w,I t){
        I x=u-w-t;
        return .5*(1+x/root(sq(x)+4*u*t));
    };
    auto m=[&](I x,I y){
        return meet(hull(der(pt(x.a),pt(y.b),delta),der(pt(x.b),pt(y.a),delta)),I(0,1));
    };
    J q=m(s.v,d.v)*d+m(d.v,s.v)*s;q.v=v;
    return q;
}
inline J radplus(J a,I c){
    I r=root(sq(a.v)+c);
    auto k=[&](I x){return .5*(1+x/root(sq(x)+c));};
    auto v=[&](I x){return .5*(x+root(sq(x)+c));};
    return apply(hull(v(pt(a.v.a)),v(pt(a.v.b))),meet(hull(k(pt(a.v.a)),k(pt(a.v.b))),I(0,1)),a);
}
inline J softCV(J y,J q){
    I z=y.v/q.v;
    require(z.a>-34 && z.b<34,"CV clip");
    I e=ex(z),t=l1(e),s=1/(1+ex(-z));
    I h=meet(t-z*s,I(0,.694));
    if(z.a>0)h=meet(h,l1(ex(-z))+z/(1+e));
    return J(q.v*t)+J(0,s*y.g+h*q.g,s*y.y+h*q.y,s*y.b+h*q.b);
}
struct Caps{J qd,qs,qb,qg;};
inline J overlap(const Model&m,J v){
    I k=m.ckappas;
    require(m.cgso.a==m.cgdo.a && m.cgso.b==m.cgdo.b && m.cgsl.a==m.cgdl.a && m.cgsl.b==m.cgdl.b,"asymmetric overlap");
    J t=v+.02,u=.5*(t-root(sq(t)+.08));
    u.v=high(u.v,0);
    return m.WC*((m.cgdo+m.cf+m.cgdl)*v-m.cgdl*(u+.5*k*(root(1-4*u/k)-1)));
}
Caps charges(const Model&m,I gate,I drain,I bulk,bool rev){
    J g(gate,1,0,0),d(drain,0,1,0),b(bulk,0,0,1);
    J gd=g-d,gb=g-b;
    if(rev){g=g-d;b=b-d;d=-d;}
    I v0=m.s*m.vth0;
    J a=b-m.vbsc-.001;
    J be=m.vbsc+radplus(a,-.004*m.vbsc);
    I top=.95*m.phi;
    a=top-be-.001;
    be=top-radplus(a,.004*top);
    J fs=root(m.phi-be),xd=m.x0*fs/m.f,t=m.fac*root(xd);
    require((m.dvt2*be.v).a>-.5 && (m.dvt2w*be.v).a>-.5,"dvt branch");
    J th=theta(m.dvt1*m.L/(t*(1+m.dvt2*be)));
    J tw=theta(m.dvt1w*m.W*m.L/(t*(1+m.dvt2w*be)));
    J e=m.eta0+m.etab*be;
    I deriv=e.v.a>=I(1e-4).b?I(1):1/sq(3-2e4*high(e.v,I(1e-4).b));
    if(e.v.b>=I(1e-4).a)deriv=hull(deriv,1);
    J eta=apply(branch(e.v,1e-4,[](I u){return (2e-4-u)/(3-2e4*u);},ident),deriv,e);
    J vt=v0+m.k1*(fs-m.f)*m.lepb-m.k2*be-(m.dvt0*th+m.dvt0w*tw)*(m.vbi-m.phi)
         +(m.k3+m.k3b*be)*m.nw+m.tf+m.kt2*be*m.ratio-eta*m.th0*d;
    J n=1+(m.nfactor*si/xd+m.cdscd*d*th+m.cit)/m.cox;
    require(n.v.a>.5,"n branch");
    J ge=poly(g,v0-m.kphi,m.cox),q=n*m.vt*m.noff,z=(ge-vt-m.voffcv)/q;
    require(z.v.a>-34 && z.v.b<34,"CV clip");
    J vc=softCV(ge-vt-m.voffcv,q);
    I fb=m.zb+v0;
    J x=fb-ge+be-.02;
    J fe=fb-radplus(x,.08*absI(fb));
    J raw=m.ac*(ge-be-fb)/(1e8*m.tox);
    require(raw.v.a>-34 && raw.v.b<34,"centroid clip");
    J tc=cubic_smooth(m.ldeb,m.ldeb*ex(raw),1e-3*m.tox);
    J ca=m.WC*m.LC*m.cox*si/(si+m.cox*tc);
    J sub=ge-fe-be-vc;
    // ge - fe - be = smooth positive part of -x minus .02
    J alt=radplus(-x,.08*absI(fb))-.02-vc;
    sub=J(meet(sub.v,alt.v),meet(sub.g,alt.g),meet(sub.y,alt.y),meet(sub.b,alt.b));
    I du=m.k1/(2*root(.25*sq(m.k1)+pos(sub.v)));
    J dep=apply(branch(sub.v,0,ident,[&](I u){return m.k1*u/(root(.25*sq(m.k1)+u)+.5*m.k1);}),du,sub);
    J fixed=ca*(fe-fb+dep);
    // d(fe+dep)=(1-du)dfe+du*d(ge-be-vc)
    J zz=(1-du)*fe+du*(ge-be-vc);
    zz.v=fe.v-fb+dep.v; fixed=ca*zz;
    J dp=m.vt*l1((2*m.kphi+vc)*vc/(m.moin*m.vt*sq(m.k1)));
    J y=vc-dp-.001,r0=root(sq(y)+.004*vc);
    J G=.5*(y+r0);
    if(y.v.b<0)G=.002*vc/(r0-y);
    require(G.v.a>0,"G");
    J fract=m.L/(m.L+2*root(1.5e-7*xd));
    J h=.5*m.k1*m.lepb/fs+m.k2-m.k3b*m.nw,base=1+h*m.a0*fract;
    require(base.v.a>I(.1).b && (m.keta*be.v).a>I(-.9).b,"Abulk branch");
    J A=base*m.cvf/(1+m.keta*be);
    J c=m.WC*m.LC*si*m.cox/(si+m.cox*1.9e-9/(1+power((vc+4*m.kphi)/(2e8*m.tox),I(.7))));
    // Uniform bound for the tiny Vds=0 charge jump and its tangential
    // derivatives. Only needed for terminals which can exchange roles.
    if(d.v.a<=.0011){
        require(G.v.a>1e-10 && c.v.b<3e-15 && absI(G.g).b<100 &&
                absI(G.b).b<100 && absI(G.y).b<100 && absI(c.y).b<1e-13 && absI(c.g).b<1e-13 && absI(c.b).b<1e-13,
                "zero Vds correction");
    }
    J s=G/A;
    I disc=root(sq(s.v-d.v-.02)+.08*s.v);
    auto fracAt=[](I a,I b){
        return 2*b/(a+b+.02+root(sq(a-b-.02)+.08*a));
    };
    I rv=meet(hull(fracAt(pt(s.v.b),pt(d.v.a)),fracAt(pt(s.v.a),pt(d.v.b))),I(0,1));
    // (1-r)(d-s*r)=delta*r gives dr=(1-r)(dd-r*ds)/disc.
    I uv=meet(1-rv,I(0,1));
    I dr=meet(uv/disc,sq(uv)/(.02+s.v*sq(uv)));
    J r=dr*(d-rv*s);r.v=rv;
    J u=1-r;u.v=uv;
    J f=1/(1+u),gain=1/(1+2e-20*f/G);
    J part=.5-r*f*gain/6;
    J rp=r*part;
    J altp=r*(.5-rv*f.v*gain.v*(2+rv*f.v)/6)-gain*(sq(rv)*f.v/6);
    altp.v=rp.v;rp=altp;
    J bulkCV=c*(1-A)/A*G*rp;
    // factored source expression, normalized to c*G
    J zeta=apply(uv/(1+uv),1/sq(1+uv),u);
    J srcRatio=.5*(.8+I(4)/15*sq(zeta)*(1+2*u))*sq(gain);
    J src=-c*G*srcRatio,drn=-c*G*(1-rp-srcRatio);
    J qb=bulkCV-fixed-m.cgbo*m.LC*gb;
    J qd=(rev?src:drn)-overlap(m,gd),qs=(rev?drn:src)-overlap(m,J(gate,1,0,0));
    J qg=fixed+c*G*(1-rp/A)+m.cgbo*m.LC*gb+overlap(m,gd)+overlap(m,J(gate,1,0,0));
    return {qd,qs,qb,qg};
}
