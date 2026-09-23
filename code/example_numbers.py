"""Reproduce numerical examples and export machine-readable values.
"""
from pathlib import Path
import sys,json
import numpy as np
from scipy.optimize import minimize_scalar
import csir as C
OUT=Path(__file__).resolve().parent/'output';OUT.mkdir(exist_ok=True)
tables={};summary={}
def sci(x):
 if x==1:return '$1.00$'
 e=int(np.floor(np.log10(abs(x))));return rf'${x/10**e:.2f}\times10^{{{e}}}$'
def table(label,cols,head,rows):
 tables[label]='\\begin{tabular}{@{}'+cols+'@{}}\n\\toprule\n'+head+r'\\'+'\n\\midrule\n'+'\n'.join(rows)+'\n\\bottomrule\n\\end{tabular}'

t=C.ts_hZ(1,16);Y=np.array(C.solve_forward(t,.4,.2,.8,.2,.8,.2,0));N=.75**t;F=Y/N
rows=[]
for k in [0,2,4,5,8,12,16]:
 rows.append(f'${k}$ & '+' & '.join(f'${x:.5f}$' for x in [*Y[:,k],*F[:,k]])+f' & ${N[k]:.6f}$'+r'\\')
table('tab:ex1','rrrrrrrr',r'$t$ & $S(t)$ & $I(t)$ & $R(t)$ & $s(t)$ & $i(t)$ & $r(t)$ & $N(t)$',rows)
summary['discrete']={'peak_i':float(max(F[1])),'peak_time':int(np.argmax(F[1])),'peak_R':float(max(Y[2]))}
# True hybrid, exact dense flow plus one-step jumps.
t,Y,segs=C.solve_week();F=Y/Y.sum(axis=0)
y5=C.dense_constant(5,.55,.2,.8,.2,.98,.02,0)
y7=np.array(C.solve_forward([5,7],.55,.2,.8,.2,*y5))[:,-1]
def fi(u):
 y=C.dense_constant(u,.55,.2,.8,.2,*y7);return y[1]/y.sum()
pk=minimize_scalar(lambda u:-fi(u),bounds=(0,5),method='bounded',options={'xatol':1e-13})
summary['week']={'peak_i':-pk.fun,'peak_time':7+pk.x,'i5':y5[1]/y5.sum(),'i7':y7[1]/y7.sum(),'s5':y5[0]/y5.sum(),'s7':y7[0]/y7.sum()}
t,Y,a,b=C.quantum_example();eff=a*Y[0]/(Y[0]+Y[1]);mu=np.diff(t)
summary['quantum']={'max_mu_a_minus_b':float(max(mu*(a[:-1]-b[:-1]))),'effective_initial':eff[0],'b_initial':b[0],'effective_q3':eff[3],'b_q3':b[3],'S_end':Y[0,-1],'I_end':Y[1,-1],'R_end':Y[2,-1],'peak_I':max(Y[1]),'peak_index':int(np.argmax(Y[1])),'int_a':float(sum(mu*a[:-1])),'Theta':float(sum(np.log1p(mu*(b[:-1]-a[:-1]))))}
rows=[];t=C.ts_hZ(1,30)
for beta in [.55,.65,.75,.85,.95,1.]:
 F=np.array(C.solve_normalised(t,.55,.12,beta,.99,.01,0));N=(1-(1-beta)/beta)**30
 vals=[f'{beta:.2f}',f'{beta:.2f}',f'{1-beta:.2f}',f'{.55/(.12+1-beta):.2f}',f'{.55/.12:.2f}',f'{max(F[1]):.4f}',f'{int(np.argmax(F[1]))}']
 rows.append(' & '.join('$'+v+'$' for v in vals)+' & '+sci(N)+r'\\')
table('tab:beta','cccccccc',r'$\ord$ & $\pz$ & $\po$ & $\Rabs$ & $\Rnum$ & peak $i$ & peak time & $N(30)/N$',rows)
# Same calendar cutoff, explicitly different t0 and last available node.
rows=[];comparison=[]
a,b,p0,p1=.55,.20,.8,.2
for name,kind in [(r'$\R$','real'),(r'$\tfrac14\Z$','quarter'),(r'$\Z$','integer'),(r'$\T_{\mathrm w}$','week'),(r'$1.05^{\N_0}$','quantum')]:
 if kind=='real':
  t=np.linspace(0,30,3001);Y=C.dense_constant(t,a,b,p0,p1,.98,.02,0);maxmu=0
  def fun(x):
   y=C.dense_constant(x,a,b,p0,p1,.98,.02,0);return y[1]/sum(y)
  opt=minimize_scalar(lambda x:-fun(x),bounds=(0,30),method='bounded');peak=-opt.fun;ptime=opt.x
 elif kind=='week':
  t,Y,_=C.solve_week(30);maxmu=2;peak=summary['week']['peak_i'];ptime=summary['week']['peak_time']
 else:
  t=C.ts_hZ(.25 if kind=='quarter' else 1,30) if kind!='quantum' else C.ts_quantum(1.05,int(np.floor(np.log(30)/np.log(1.05))))
  Y=np.array(C.solve_forward(t,a,b,p0,p1,.98,.02,0));maxmu=max(np.diff(t));F=Y/Y.sum(axis=0);k=int(np.argmax(F[1]));peak=F[1,k];ptime=t[k]
 F=Y/Y.sum(axis=0);record={'scale':kind,'t0':t[0],'tend':t[-1],'maxmu':maxmu,'peak':peak,'ptime':ptime,'r_end':F[2,-1],'N_end':Y[:,-1].sum()};comparison.append(record)
 rows.append(name+f' & ${t[0]:.0f}$ & ${t[-1]:.3f}$ & ${maxmu:.4f}$ & ${peak:.4f}$ & ${ptime:.3f}$ & ${F[2,-1]:.5f}$ & '+sci(Y[:,-1].sum())+r'\\')
table('tab:compare','lrrrrrrr',r'$\T$ & $t_0$ & $t_{\rm end}$ & $\max\mu$ & peak $i$ & peak time & $r(t_{\rm end})$ & $N(t_{\rm end})/N$',rows)
summary['comparison']=comparison
(OUT/'example_values.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
