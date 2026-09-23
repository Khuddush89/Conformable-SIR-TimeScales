"""Numerical regression checks for the revised identities and computations.
These finite checks support reproducibility; they do not certify general proofs.
All population-interpretation tests use parameters satisfying (P1)--(P2).
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
import csir as C
report=[]
def check(name,err,tol=1e-10):
 err=float(err);ok=bool(np.isfinite(err) and err<tol)
 report.append(dict(name=name,error=err,tolerance=tol,passed=ok));print(f"{'PASS' if ok else 'FAIL'} {name}: {err:.3e}")
scales={'integer':C.ts_hZ(1,20),'quarter':C.ts_hZ(.25,20),'quantum':C.ts_quantum(1.2,20),'harmonic':C.ts_harmonic(100), 'nonuniform':np.cumsum(np.r_[0,np.random.default_rng(82).uniform(.05,1,60)])}
for name,t in scales.items():
 mu=np.diff(t);n=len(t)
 for variable in [False,True]:
  a=.20+.03*np.sin(t) if variable else np.full(n,.2)
  b=.25+.02*np.cos(t) if variable else np.full(n,.25)
  p0=.8+.02*np.sin(t/3) if variable else np.full(n,.8)
  p1=.025+.005*np.cos(t/2) if variable else np.full(n,.025)
  assert np.all(mu*p1[:-1]<p0[:-1]) and np.all(mu*(a[:-1]-b[:-1])<p0[:-1])
  Y=np.array(C.solve_forward(t,a[:-1],b[:-1],p0[:-1],p1[:-1],.8,.2,0))
  sc,ic,rc,aux=C.solve_closed(t,a,b,p0,p1,.8,.2,0);E=aux['E0'];F=Y/E
  tag=name+(' variable' if variable else ' constant')
  check(tag+' closed vs recurrence',np.max(abs(Y-np.array([sc,ic,rc]))))
  check(tag+' equation residual',C.residual(t,*Y,a[:-1],b[:-1],p0[:-1],p1[:-1]))
  check(tag+' population sum',np.max(abs(Y.sum(axis=0)-E)))
  Fn=np.array(C.solve_normalised(t,a[:-1],b[:-1],p0[:-1],.8,.2,0))
  check(tag+' normalisation',np.max(abs(F-Fn)))
  check(tag+' monotonic s,r',max(0,np.max(np.diff(F[0])),-np.min(np.diff(F[2]))))
  P=a[:-1]/p0[:-1]*F[1,1:]/(F[0,:-1]+F[1,:-1])
  Ksum=np.r_[0,np.cumsum(-np.log1p(-mu*P))]
  check(tag+' corrected final-size identity',np.max(abs(.8*np.exp(-Ksum)-F[0])))
# dense flow against an independently integrated ODE
for a,b in [(.55,.2),(.2,.2),(.1,.3)]:
 p0,p1=.8,.2;t=np.linspace(0,26,300)
 def rhs(_,y):
  S,I,R=y;v=a*S*I/(S+I);return np.array([-v,v-b*I,b*I])/p0-p1/p0*y
 sol=solve_ivp(rhs,(0,26),[.98,.02,0],t_eval=t,method='DOP853',rtol=2e-12,atol=2e-14)
 check(f'continuous flow a={a},b={b} vs DOP853',np.max(abs(sol.y-C.dense_constant(t,a,b,p0,p1,.98,.02,0))),2e-10)
# true hybrid with independent dense integrator and simultaneous gap solve
T,Y,segs=C.solve_week(30)
state=np.array([.98,.02,0.]);worst=0.;a,b,p0,p1=.55,.2,.8,.2
for k,sl in enumerate(segs):
 t=T[sl]
 sol=solve_ivp(rhs if False else lambda _,y:np.array([-a*y[0]*y[1]/(y[0]+y[1]),a*y[0]*y[1]/(y[0]+y[1])-b*y[1],b*y[1]])/p0-p1/p0*y,
               (t[0],t[-1]),state,t_eval=t,method='DOP853',rtol=2e-12,atol=2e-14)
 worst=max(worst,np.max(abs(sol.y-Y[:,sl])))
 state=sol.y[:,-1]
 if k<len(segs)-1:
  h=2;lam=a*state[0]/sum(state[:2])
  mat=np.array([[p0,h*lam,0],[0,p0-h*(lam-b),0],[0,-h*b,p0]])
  state=np.linalg.solve(mat,(p0-h*p1)*state)
check('hybrid exact flow and jumps vs independent solve',worst,2e-10)
# sample density must not affect actual hybrid states
T2,Y2,_=C.solve_week(30,per_day=96)
idx=np.searchsorted(T2,T);check('hybrid sampling invariance',np.max(abs(Y-Y2[:,idx])))
# quantum endpoint and rescaling equivalence
T,Y,a,b=C.quantum_example();Yold=np.array(C.solve_forward(T,a[:-1]/1.25,b[:-1]/1.25,.8,0,.6,.4,0))
check('canonical quantum endpoint preserves trajectories',np.max(abs(Y-Yold)))
check('quantum total population',np.max(abs(Y.sum(axis=0)-1)))
check('quantum peak at node q^3',abs(int(np.argmax(Y[1]))-3))
# Threshold multipliers and dense signs, including pi1=0.
for p1 in [0,.2]:
 for a in [.1,.2,.4,.55]:
  b=.2;p0=.8;mu=.3
  mabs=(p0-mu*p1)/(p0-mu*(a-b));mrel=p0/(p0-mu*(a-b))
  check(f'threshold multipliers a={a},p1={p1}',max(abs((mabs-1)-mu*(a-b-p1)/(p0-mu*(a-b))),abs((mrel-1)-mu*(a-b)/(p0-mu*(a-b)))))
# Explicit counterexamples to removed overclaims.
y=C.dense_constant(np.array([0,500]),.1,.3,1,0,.8,.2,0)
check('constant subcritical transmission leaves susceptible survivors',0 if y[0,-1]>.1 else 1)
y=C.dense_constant(np.array([0,30]),0,0,1,0,.8,.2,0)
check('zero rates permit positive limiting infected fraction',abs(y[1,-1]-.2))
# API accepts n-1 samples as documented.
t=np.array([0.,1.,3.]);check('Hilger exponential left-node input',np.max(abs(C.e_hilger(t,[.1,.2])-[1,1.1,1.54])))
# Nonlinear subcritical bounds: independent of linearised threshold checks.
for name,t in scales.items():
 a,b,p0=.1,.3,.8;ini=np.array([.69,.01,.3]);eq=np.array([.7,0,.3])
 Y=np.array(C.solve_normalised(t,a,b,p0,*ini));ec=C.e_hilger(t,np.full(len(t),(b-a)/p0))
 bound=2*b/(b-a)*np.sum(abs(ini-eq))
 violation=max(0.,np.max(Y[1]-ini[1]/ec),np.max(ini[0]-Y[0]-a/(b-a)*ini[1]),np.max(Y[2]-ini[2]-b/(b-a)*ini[1]),np.max(np.sum(abs(Y-eq[:,None]),axis=0)-bound))
 check(name+' nonlinear subcritical stability bounds',violation)
t=np.linspace(0,100,1001);Y=C.dense_constant(t,a,b,p0,0,*ini)
check('continuous nonlinear subcritical stability bounds',max(0.,np.max(Y[1]-ini[1]*np.exp(-(b-a)*t/p0)),np.max(ini[0]-Y[0]-a/(b-a)*ini[1]),np.max(Y[2]-ini[2]-b/(b-a)*ini[1]),np.max(np.sum(abs(Y-eq[:,None]),axis=0)-bound)))
out=Path(__file__).parent/'output';out.mkdir(exist_ok=True)
(out/'verification_summary.json').write_text(json.dumps(report,indent=2))
nfail=sum(not r['passed'] for r in report);print(f'{len(report)-nfail}/{len(report)} checks passed')
raise SystemExit(bool(nfail))
