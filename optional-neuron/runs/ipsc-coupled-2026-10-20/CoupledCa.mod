TITLE Conditional AMPA/VGCC calcium and SK feedback for frozen iPSC profiles

COMMENT
Codex 2026-10-20. Scenario model, not a human calcium calibration.
Conductances are uS (nA/mV). Calcium is uM; time ms; volume um3.
AMPA is split into mono- and divalent ohmic components at -60mV.
Their sum has Erev=0; Pf is fixed only at the reference voltage.
Basal VGCC current is balanced by a constant source/sink at vref.
Exchange conserves volume-weighted calcium. w_old points to the
existing effective adaptation gate; replacing its dynamic fraction
is an explicit structural uncertainty, not an identification of SK.
ENDCOMMENT

NEURON {
 POINT_PROCESS CoupledCa20261020
 NONSPECIFIC_CURRENT i
 POINTER w_old
 RANGE gmono, gca, emono, eca, gvg, gsk, ek, g_adapt, replace_adapt
 RANGE opening, feedback, c0, kappa, gamma, volume, shell_fraction
 RANGE exchange_ms, sk_half, sk_hill, sk_tau, vg_half, vg_slope, vg_tau
 RANGE vref, cs, cb, z, m, iampa, icaampa, ivg, isk, iadapt
 RANGE qampa, qvg, qout, i, w0
}
PARAMETER {
 gmono=0 gca=0 emono=0 eca=120 gvg=0 gsk=0 ek=-95
 g_adapt=0 replace_adapt=0 opening=0 feedback=1
 c0=0.08 kappa=50 gamma=5.1 volume=1000 shell_fraction=0.05
 exchange_ms=50 sk_half=0.42 sk_hill=5.2 sk_tau=10
 vg_half=-20 vg_slope=6 vg_tau=2 vref=-60 w0=0
}
ASSIGNED {
 v i w_old iampa icaampa ivg isk iadapt minf zinf zbase mbase ivgbase
 flux removed
}
STATE { cs cb z m qampa qvg qout }
INITIAL {
 cs=c0 cb=c0
 zbase=hill(c0) z=zbase
 mbase=1/(1+exp((vg_half-vref)/vg_slope)) m=mbase
 ivgbase=gvg*mbase*mbase*(vref-eca)
 qampa=0 qvg=0 qout=0
}
BREAKPOINT {
 SOLVE states METHOD derivimplicit
 currents()
 i=iampa+ivg+isk+iadapt
}
DERIVATIVE states {
 currents()
 minf=1/(1+exp((vg_half-v)/vg_slope))
 zinf=hill(cs)
 flux=-(icaampa+ivg)*5182.1348283/volume
 cs'=flux/(shell_fraction*(1+kappa))-gamma*(cs-c0)/(1000*(1+kappa))-(cs-cb)/exchange_ms
 cb'=-gamma*(cb-c0)/(1000*(1+kappa))+shell_fraction*(cs-cb)/((1-shell_fraction)*exchange_ms)
 z'=(zinf-z)/sk_tau
 m'=(minf-m)/vg_tau
 qampa'=-icaampa*5182.1348283/volume
 qvg'=-ivg*5182.1348283/volume
 qout'=gamma*(shell_fraction*(cs-c0)+(1-shell_fraction)*(cb-c0))/1000
}
PROCEDURE currents() {
 icaampa=gca*opening*(v-eca)
 iampa=icaampa+gmono*opening*(v-emono)
 ivg=gvg*m*m*(v-eca)-ivgbase
 isk=feedback*gsk*(z-zbase)*(v-ek)
 iadapt=-replace_adapt*g_adapt*(w_old-w0)*(v-ek)
}
FUNCTION hill(c) {
 if (c<=0) { hill=0 } else { hill=1/(1+(sk_half/c)^sk_hill) }
}
