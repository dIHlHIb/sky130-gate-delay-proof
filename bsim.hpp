#pragma once
#include "interval.hpp"
#include "bins.hpp"
// SKY130 TT BSIM4.5 specialization. Section references use the b4v5ld.c cited in SOURCES.md.
template<class F,class G> I single(I x,I c,F left,G right){
#ifdef STATIC_PROOF
    if(!(x.b<c.a || x.a>c.b)){
        cerr<<"IV switch "<<x<<" cut "<<c<<endl;
        throw runtime_error("continuity not established");
    }
#endif
    return branch(x,c,left,right);
}
const I mn=1.713908431e-15,mx=5.834617425e14,si=1.03594e-10,qe=1.60219e-19;
inline I ident(I x){return x;}
inline I onePlus(I x){return 1+x;}
inline I nfac(I x){return single(x,-.5,[](I u){return (1+3*u)/(3+8*u);},onePlus);}
inline I body(I x){return single(x,-.9,[](I u){return (17+20*u)/(.8+u);},[](I u){return 1/(1+u);});}
inline I scaled(I x,I a){return single(x,a,[=](I u){return a*(2*a-u)/(3*a-2*u);},ident);}
inline I eclip(I x){
    return single(x,-34,[](I){return mn;},[](I y){return single(y,34,ex,[](I){return mx;});});
}
inline I soft(I v,I n){
    I z=v/n;
    return single(z,34,[&](I x){return n*l1(eclip(x));},[&](I){return v;});
}
inline I theta(I x){
    return single(x,34,[](I u){I y=ex(u);return y/(sq(y-1)+2*y*mn);},[](I){return 1/(mx-2);});
}
// Smooth minimum in both IV and CV. Smaller root of
// (s-x)(d-x) = delta*x. Monotone in s,d and antitone in delta.
inline I satRoot(I s,I d,I delta){
    return (2*s*d)/(s+d+delta+root(sq(s-d-delta)+4*delta*s));
}
inline I smooth(I s,I d,I delta){
    require(s.a>0 && d.a>=0 && delta.a>0,"saturation domain");
    return {max(0.,satRoot(pt(s.a),pt(d.a),pt(delta.b)).a),
            min({s.b,d.b,satRoot(pt(s.b),pt(d.b),pt(delta.a)).b})};
}
inline I poly(I g,I phi,I cox){
    // ngate = 1e23. CHARGE in const.h and the updated SI charge both enclosed.
    I a=1e6*I(1.6021766207e-19,1.6021766341e-19)*si*1e23/sq(cox);
    I v=pos(g-phi),t=2*v/(root(1+2*v/a)+1);
    I u=1.12-.5*sq(t)/a-.05;
    return g-(I(1.12)-.5*(u+root(sq(u)+.224)));
}
struct Out{
    I id,qg,qd,qs,qb,vth,vdsat,isub;
    array<I,7> values()const{return {id,qg,qd,qs,qb,vth,vdsat};}
};
struct Model:Bin{
    I vt,vs,cox,phi,f,x0,lit,vbi,cdep,ldeb,ac,fac,cvf,voffb,ratio,vbsc,th0,thr,zb,kphi,lepb,nw,tf,rd;
    Model(const Bin& b):Bin(b){
        I T=298.15,Tn=303.15,tr=T/Tn,V0=8.617087e-5*Tn;
        vt=8.617087e-5*T;ratio=tr-1;
        I eg=1.16-7.02e-4*sq(Tn)/(Tn+1108);
        I ni=1.45e10*(Tn/300.15)*root(Tn/300.15)*ex(21.5565981-eg/(2*V0));
        I nd=1.7e17,ns=1e20;
        cox=I(3.9)*8.85418e-12/tox;
        phi=V0*ln(nd/ni)+.4;f=root(phi);
        x0=root(2*si/(qe*nd*1e6))*f;
        lit=root(I(3)*1.5e-7*tox);
        vbi=V0*ln(ns*nd/sq(ni));
        cdep=root(qe*si*nd*1e6/(2*phi));
        ldeb=root(si*V0/(qe*nd*1e6))/3;
        ac=acde*power(nd/2e16,-.25); fac=root(si/cox);
        cvf=1+power(clc/LC,cle);voffb=voff+voffl/L;
        ua=ua+ua1*ratio;ub=ub+ub1*ratio;uc=uc+uc1*ratio;
        vs=vsat-at*ratio;u0=u0*power(tr,ute);
        rd=rdsw/(WC*1e6);
        require(k1.a>0 && !k2.has(0) && u0.a>0 && u0.b<1 && vs.a>0 && rd.a>0,"parameter range");
        vbsc=-30;
        if(k2.b<0){
            I v=.9*(phi-sq(.5*k1/k2));
            vbsc={clamp(v.a,-30.,-3.),clamp(v.b,-30.,-3.)};
        }
        I t=fac*root(x0);
        th0=theta(dsub*L/t);thr=pdiblc1*theta(drout*L/t)+pdiblc2;
        kphi=k1*f;lepb=root(1+lpeb/L);nw=tox*phi/W;
        tf=kphi*(root(1+lpe0/L)-1)+kt1*ratio;
        zb=-(dvt0w*theta(dvt1w*W*L/t)+dvt0*theta(dvt1*L/t))*(vbi-phi)+k3*nw+tf-phi-kphi;
        require(thr.a>mn.b && pclm.a>mn.b && pscbe2.a>0 && pscbe1.a>0 && beta0.a>0 && (alpha0+alpha1*L).a>0,"inactive output branch");
    }
    I ccen(I v)const{
        I t=1.9e-9/(1+power((v+4*kphi)/(2e8*tox),.7));
        return si*cox/(si+cox*t);
    }
    Out run(I g,I d,I b,I dv)const{
        require(d.a>=0,"forward only");
        // 1014-1241.  Both vbsc branches are the same radical.
        I a=b-vbsc-.001;
        I be=vbsc+.5*(a+root(sq(a)-.004*vbsc));
        I top=.95*phi; a=top-be-.001;
        be=top-.5*(a+root(sq(a)+.004*top));
        I fs=root(phi-be),xd=x0*fs/f,t=fac*root(xd);
        I th=theta(dvt1*L/(t*nfac(dvt2*be)));
        I tw=theta(dvt1w*W*L/(t*nfac(dvt2w*be)));
        I eta=single(eta0+etab*be,1e-4,[](I u){return (2e-4-u)/(3-2e4*u);},ident);
        I v0=s*(vth0+dv);
        I vth=v0+k1*(fs-f)*lepb-k2*be-(dvt0*th+dvt0w*tw)*(vbi-phi)
              +(k3+k3b*be)*nw+tf+kt2*be*ratio-eta*th0*d;
        I n=nfac((nfactor*si/xd+cdscd*d*th+cit)/cox);
        I ge=poly(g,v0-kphi,cox),vg=ge-vth,nvt=n*vt;
        // 1242-1439. mstar=.5, no pocket implant, mobMod=0.
        I ve=soft(.5*vg,nvt)/(.5+n*cox/cdep*eclip((voffb-.5*vg)/nvt));
        I we=scaled(W-2*(dwg*ve+dwb*(fs-f)),2e-8);
        I z=1/(1+prwg*ve)+prwb*(fs-f);
        I R=.5*rd*(z+root(sq(z)+.01));
        I h=.5*k1*lepb/fs+k2-k3b*nw, frac=L/(L+2*root(1.5e-7*xd));
        I base=1+h*a0*frac,adj=body(keta*be);
        I A0=scaled(base,.1)*adj;
        I A=scaled(base-h*ags*a0*sq(frac)*frac*ve,.1)*adj;
        I field=(ve+2*vth)/tox;
        require(field.a>0 && R.a>0 && A.a>0,"mobility domain");
        I mu=u0/single(field*(ua+uc*be+ub*field),-.8,[](I x){return (.6+x)/(7+10*x);},onePlus);
        // 1440-1964. A1=0. Rationalized quadratic root.
        I wvr=we*vs*cox*R,E=2*vs/mu,EL=E*L,U=ve+2*vt;
        I aa=2*A*(A*wvr-1+1/a2),bb=U*(2/a2-1)+A*EL+3*U*A*wvr;
        I cc=U*(EL+2*U*wvr);
        require(aa.a>0,"degenerate quadratic");
        I ds=2*cc/(bb+root(sq(bb)-2*aa*cc));
        I de=smooth(ds,d,delta),diff=low(d-de,0);
        // (ds-de)(d-de)=delta*de. Reduce dependency near zero.
#ifdef STATIC_PROOF
        if(ds.a>de.b)diff=meet(diff,delta*de/(ds-de));
#endif
        I va=(EL+ds+2*wvr*ve*(1-.5*A*ds/U))/(2/a2-1+wvr*A);
        I gc=mu*ccen(ve)*we/L*ve*(1-.5*de*A/U)/(1+de/EL);
        require(gc.a>=0 && va.a>0,"channel branch");
        I dl=gc/(1+gc*R);
        I ccl=(1+R*dl)*(L+ds/E)/(pclm*lit);
        I cl=single(diff,1e-10,[&](I){return l1(mx/va)/mx;},[&](I x){return l1(ccl*x/va)/ccl;});
        I dibl=sq(U)/(U+A*ds)/thr*body(pdiblcb*be);
        I pre=dl*(1+diff/dibl)*(1+diff/mx)*(1+cl)*de;
        I scbe=single(diff,pscbe1*lit/34,[&](I){return mx;},[&](I x){return ex(pscbe1*lit/x);})*L/pscbe2;
        I id=pre*(1+diff/scbe);
        I sub=pre*(alpha0+alpha1*L)/L*diff*single(diff,beta0/34,[](I){return mn;},[&](I x){return ex(-beta0/x);});
        // 3014-3049, 3231-3512. capMod=2, xpart=0. Intrinsic charges.
        I vc=soft(vg-voffcv,nvt*noff),fb=zb+v0;
        I x=fb-ge+be-.02;
        I fe=fb-.5*(x+root(sq(x)+.08*absI(fb)));
        I tcen=ldeb*eclip(ac*(ge-be-fb)/(1e8*tox));
        I link=1e-3*tox;
        tcen=smooth(ldeb,tcen,link);
        I ca=WC*LC*cox*si/(si+cox*tcen);
        I subarg=ge-fe-be-vc;
        I dep=branch(subarg,0,ident,[&](I u){return k1*u/(root(.25*sq(k1)+u)+.5*k1);});
        I qb0=ca*(fe-fb+dep);
        I dp=vt*l1((2*kphi+vc)*vc/(moin*vt*sq(k1)));
        I y=vc-dp-.001;
        I G=branch(y,0,[&](I u){return .002*vc/(root(sq(u)+.004*vc)-u);},
                         [&](I u){return .5*(u+root(sq(u)+.004*vc));});
        I C=ccen(vc)*WC*LC,acv=A0*cvf;
        I dc=smooth(G/acv,d,.02);
        // r=A_cv*Vdseff_cv/G in [0,1]. Rewrite 40/60 source polynomial
        // to avoid cancellation near saturation. Keep the model's 1e-20.
        I r=meet(acv*dc/G,I(0,1)),u=meet(1-r,I(0,1));
        I den=1+u+2e-20/G,part=.5-r/(6*den);
        I inv=C*G*(1-r*part);
        I bulk=C*(1-acv)*dc*part;
        I qs=-.5*C*G*(.8*sq((1+u)/den)+I(4)/15*sq(u/den)*(1+2*u));
        I qd=-inv-qs,qg=inv+qb0-bulk,qb=bulk-qb0;
        return {id,qg,qd,qs,qb,vth,ds,sub};
    }
};
