#pragma once
#include "cv.hpp"
// Differentiable pieces of a continuous current. The small deviations
// in the original IV sentinels are budgeted at the output, in amperes.
inline bool dcCheck=false;
struct Drive{J id,sub; I ei,es;};
J smallExp(J diff,I a){
    require(a.a>0,"exp cutoff");
    if((diff.v*34).b<a.a)return J(ex(-I(34)));
    I u=low(diff.v,(a/34).a);
    I e=ex(-a/u),k=e*a/sq(u);
    if((diff.v*34).a<=a.b){e=hull(e,ex(-I(34)));k=hull(k,0);}
    return apply(e,k,diff);
}
Drive current(const Model&m,I gate,I drain,I bulk){
    J g(gate,1,0,0),d(drain,0,1,0),b(bulk,0,0,1);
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
    J vth=v0+m.k1*(fs-m.f)*m.lepb-m.k2*be-(m.dvt0*th+m.dvt0w*tw)*(m.vbi-m.phi)
         +(m.k3+m.k3b*be)*m.nw+m.tf+m.kt2*be*m.ratio-eta*m.th0*d;
    J n=1+(m.nfactor*si/xd+m.cdscd*d*th+m.cit)/m.cox;
    require(n.v.a>.5,"n branch");
    J ge=poly(g,v0-m.kphi,m.cox),vg=ge-vth,nvt=n*m.vt;
    J arg=(m.voffb-.5*vg)/nvt;
    require(arg.v.a>-34 && arg.v.b<34,"IV clip");
    J ov=softCV(.5*vg,nvt);
    I nk=n.v*m.cox/m.cdep*ex(arg.v),den=.5+nk,k=1/(1+.5/nk);
    I ovv=ov.v/den;
    I dv= .5*(1/(1+ex(-.5*vg.v/nvt.v))+ov.v/nvt.v*k)/den;
    I heat=meet(ov.v/nvt.v-.5*vg.v/nvt.v/(1+ex(-.5*vg.v/nvt.v)),I(0,.694));
    I dn0=(m.vt*heat/den-ovv*k/n.v*(1-arg.v));
    J ve=dv*vg+dn0*n;ve.v=ovv;
    J we=m.W-2*(m.dwg*ve+m.dwb*(fs-m.f));
    J z=1/(1+m.prwg*ve)+m.prwb*(fs-m.f);
    J R=m.rd*radplus(z,.01);
    J h=.5*m.k1*m.lepb/fs+m.k2-m.k3b*m.nw, frac=m.L/(m.L+2*root(1.5e-7*xd));
    J base=1+h*m.a0*frac,adj=1/(1+m.keta*be);
    J raw=base-h*m.ags*m.a0*sq(frac)*frac*ve;
    J A=raw*adj;
    J field=(ve+2*vth)/m.tox,M=field*(m.ua+m.uc*be+m.ub*field);
    require(we.v.a>I(2e-8).b && raw.v.a>I(.1).b && M.v.a>I(-.8).b && (m.keta*be.v).a>I(-.9).b,"IV branch");
    J mu=m.u0/(1+M);
    J wvr=we*m.vs*m.cox*R,E=2*m.vs/mu,EL=E*m.L,U=ve+2*m.vt;
    J aa=2*A*(A*wvr-1+1/m.a2),bb=U*(2/m.a2-1)+A*EL+3*U*A*wvr;
    J cc=U*(EL+2*U*wvr);
    I dis=root(sq(bb.v)-2*aa.v*cc.v);
    I ds0=2*cc.v/(bb.v+dis);
    I ud=U.v-A.v*ds0;
    I dU=EL.v+4*U.v*wvr.v-ds0*(2/m.a2-1+3*A.v*wvr.v);
    I dA=ds0*((2*A.v*wvr.v-1+1/m.a2)*ds0-EL.v-3*U.v*wvr.v);
    J ds=(dU*U+ud*EL+dA*A+ud*(U.v+ud)*wvr)/dis;ds.v=ds0;
    J de=cubic_smooth(ds,d,m.delta),diff=d-de;
    diff.v=meet(low(diff.v,0),low(hull(pt(d.v.a)-smooth(pt(ds.v.b),pt(d.v.a),m.delta),
                          pt(d.v.b)-smooth(pt(ds.v.a),pt(d.v.b),m.delta)),0));
    if(dcCheck){
        require(!(diff.v-I(1e-10)).has(0),"cl DC");
        require(!(diff.v-m.pscbe1*m.lit/34).has(0),"sc DC");
        require(!(diff.v-m.beta0/34).has(0),"sub DC");
    }
    J va=(EL+ds+2*wvr*ve*(1-.5*A*ds/U))/(2/m.a2-1+wvr*A);
    J ccen=si*m.cox/(si+m.cox*1.9e-9/(1+power((ve+4*m.kphi)/(2e8*m.tox),I(.7))));
    J gain=(1-de.v*A.v*m.vt/sq(U.v))*ve-(.5*ve.v/U.v)*(de*A);
    gain.v=ve.v*(1-.5*de.v*A.v/U.v);
    J gc=mu*ccen*we/m.L*gain/(1+de/EL);
    require(gc.v.a>=0 && va.v.a>0 && (m.pdiblcb*be.v).a>I(-.9).b,"IV channel");
    J dl=(gc-sq(gc.v)*R)/sq(1+gc.v*R.v);
    dl.v=gc.v/(1+gc.v*R.v);
    J ccl=(1+R*dl)*(m.L+ds/E)/(m.pclm*m.lit);
    J argCl=ccl*diff/va;argCl.v=low(argCl.v,0);J cl=l1(argCl)/ccl;
    // In the auxiliary DC obstruction use the actual active derivative.
    if(dcCheck && diff.v.b<I(1e-10).a)cl=l1(mx/va)/mx;
    J denD=A*ds;
    J ratioD=(1-sq(denD.v/(U.v+denD.v)))*U-sq(U.v/(U.v+denD.v))*denD;
    ratioD.v=sq(U.v)/(U.v+denD.v);
    J dibl=ratioD/m.thr/(1+m.pdiblcb*be);
    J baseI=dl*(1+diff/dibl)*(1+diff/mx)*de;
    J pre=baseI*(1+cl);
    J sc=1+diff*(m.pscbe2/m.L)*smallExp(diff,m.pscbe1*m.lit);
    J sub=(m.alpha0+m.alpha1*m.L)/m.L*diff*smallExp(diff,m.beta0);
    if(dcCheck){
        if(diff.v.b<(m.pscbe1*m.lit/34).a)sc=1+diff*(m.pscbe2/m.L)/mx;
        if(diff.v.b<(m.beta0/34).a)sub=(m.alpha0+m.alpha1*m.L)/m.L*diff*mn;
    }
    I dc=diff.v.a>I(1e-10).b?I(0):absI(baseI.v)*(I(1e-10)/va.v+l1(mx/va.v)/mx);
    I di=absI(diff.v)*m.pscbe2/m.L*absI(ex(-I(34))-1/mx);
    I du=(m.alpha0+m.alpha1*m.L)/m.L*absI(diff.v)*absI(ex(-I(34))-mn);
    return {pre*sc,pre*sub,dc*absI(sc.v)+(absI(pre.v)+dc)*di,dc*absI(sub.v)+(absI(pre.v)+dc)*du};
}
