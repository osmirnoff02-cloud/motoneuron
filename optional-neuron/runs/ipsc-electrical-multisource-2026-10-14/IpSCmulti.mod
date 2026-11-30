TITLE Reduced iPSC multi-source electrical model - Codex 2026-10-14
COMMENT
Effective Na, delayed K and voltage-dependent adaptation K. No Ca or SK claim.
Reversal potentials come from specified solution scenarios; no unmeasured Q10.
ENDCOMMENT
NEURON {
 SUFFIX ipscmulti
 NONSPECIFIC_CURRENT i
 RANGE gna,gk,gl,el,ena0,ek0,vm,km,vn,kn,vh,kh,tm,thmin,threc,tn
 RANGE m,h,n,w,ga,ta,tmfast,tndeact,ina0,ik0,il0
}
UNITS { (mV) = (millivolt) (mA) = (milliamp) (S) = (siemens) }
PARAMETER {
 gna=.0015 (S/cm2) gk=.0008 (S/cm2) gl=.00003 (S/cm2)
 el=-37 (mV) ena0=80 (mV) ek0=-104 (mV)
 vm=-40 (mV) km=5 (mV) vn=0 (mV) kn=15 (mV) vh=-55 (mV) kh=6 (mV)
 tm=.2 (ms) thmin=1 (ms) threc=30 (ms) tn=5 (ms) ga=.00002 (S/cm2) ta=150 (ms)
 tmfast=.03 (ms) tndeact=5 (ms)
}
ASSIGNED { v (mV) i (mA/cm2) ina0 (mA/cm2) ik0 (mA/cm2) il0 (mA/cm2) mi hi ni wi th (ms) tw (ms) tmm (ms) tnn (ms) }
STATE { m h n w }
INITIAL { rates(v) m=mi h=hi n=ni w=wi }
BREAKPOINT {
 SOLVE states METHOD cnexp
 ina0=gna*m*m*m*h*(v-ena0)
 ik0=(gk*n*n*n*n+ga*w)*(v-ek0)
 il0=gl*(v-el)
 i=ina0+ik0+il0
}
DERIVATIVE states { rates(v) m'=(mi-m)/tmm h'=(hi-h)/th n'=(ni-n)/tnn w'=(wi-w)/tw }
PROCEDURE rates(v (mV)) {
 mi=1/(1+exp((vm-v)/km))
 hi=1/(1+exp((v-vh)/kh))
 ni=1/(1+exp((vn-v)/kn))
 th=thmin+threc/(1+exp((v+40)/5))
 wi=1/(1+exp(-(v+20)/5))
 tw=2+(ta-2)*(1-wi)
 tmm=tmfast+(tm-tmfast)/(1+exp((v+30)/10))
 tnn=tndeact+(tn-tndeact)/(1+exp(-(v+20)/10))
}
