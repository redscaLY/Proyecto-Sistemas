"""Verificación independiente del inciso c (SciPy; NO son tiempos MATLAB)."""
from pathlib import Path
import re, csv, time, platform
import numpy as np
from scipy.integrate import solve_ivp
import scipy
from numba import njit
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent; out=root.parent/'resultados'; out.mkdir(exist_ok=True)
s=(root/'resultados_G18.m').read_text(); p={k:float(v) for k,v in re.findall(r'p\.(\w+)\s*=\s*([\d.eE+-]+)',s)}
R,K,J,b,tc,mp=[p[k] for k in ('R','K','J','b','tc','mp')]; G=(.05+mp)*9.81*.25; L=.002; ws=.01; a=17*K; c=20*K; start=.512; T=5.; duration=T-start; U=2.
A=np.array([[0,1,0],[-G*np.cos(np.pi/4)/J,-b/J,a/J],[0,-c/L,-R/L]])
As=A.copy(); As[1,1]-=tc/(J*ws)
pol=np.linalg.eigvals(A); ps=np.linalg.eigvals(As)
@njit
def f(x):
    th,w,i=x
    return np.array([w,(a*i-b*w-tc*np.tanh(w/ws)-G*np.sin(th))/J,(U-R*i-c*w)/L])
def rhs(t,x):return f(x)
def jac(t,x):
    q=1-np.tanh(x[1]/ws)**2
    return np.array([[0,1,0],[-G*np.cos(x[0])/J,-(b+tc/ws*q)/J,a/J],[0,-c/L,-R/L]])
@njit
def fixed(h,method):
    n=int(np.ceil(duration/h)); t=np.minimum(np.arange(n+1)*h,duration); x=np.zeros((n+1,3))
    for j in range(n):
        d=t[j+1]-t[j]; y=x[j]; k1=f(y)
        if method==0: x[j+1]=y+d*k1
        else:
            k2=f(y+d*k1/2); k3=f(y+d*k2/2); k4=f(y+d*k3); x[j+1]=y+d*(k1+2*k2+2*k3+k4)/6
        if not np.all(np.isfinite(x[j+1])) or np.max(np.abs(x[j+1]))>1e6: return t[:j+2],x[:j+2],False
    return t,x,True

def solve(method,rtol,atol):
    kw={'jac':jac} if method in ('BDF','Radau') else {}
    return solve_ivp(rhs,(0,duration),np.zeros(3),method=method,rtol=rtol,atol=atol,dense_output=True,**kw)
# All methods integrate the same post-switch interval; initial zero segment is exact.
f(np.zeros(3)); fixed(.001,0); fixed(.001,1)
t=np.linspace(0,duration,44881); ref=solve('Radau',1e-11,1e-13); ref2=solve('BDF',1e-12,1e-14); y=ref.sol(t).T
assert ref.success and ref2.success
scale=np.array([180/np.pi,1,1]); delta=np.max(np.abs((ref2.sol(t).T-y)*scale),axis=0)
def errors(x):
    e=(x-y)*scale; return np.array([np.sqrt(np.mean(e[:,0]**2)),np.max(abs(e[:,0])),np.sqrt(np.mean(e[:,2]**2)),np.max(abs(e[:,2]))])
limits=np.array([.1,.2,.02,.05]); rows=[]; sols={}
for method in ['RK45','BDF']:
    solve(method,1e-7,1e-9); times=[]
    for _ in range(7):
        tic=time.perf_counter(); sol=solve(method,1e-7,1e-9); times.append(time.perf_counter()-tic)
        assert sol.success
    er=errors(sol.sol(t).T); rows.append([method,np.median(times),len(sol.t)-1,sol.nfev,*er]); sols[method]=sol
with (out/'comparacion_scipy.csv').open('w') as file:
    w=csv.writer(file); w.writerow(['metodo_scipy','mediana_s','pasos_aceptados','nfev','rmse_theta_deg','max_theta_deg','rmse_i_A','max_i_A']); w.writerows(rows)
fixedrows=[]; best={}
for m,method in enumerate(['Euler','RK4']):
    for hms in np.arange(.025,3.501,.025):
        h=hms/1000; z=h*pol; amp=max(abs(1+z if m==0 else 1+z+z*z/2+z**3/6+z**4/24)); tt,xx,ok=fixed(h,m)
        er=errors(np.column_stack([np.interp(t,tt,xx[:,k]) for k in range(3)])) if ok else np.full(4,np.inf)
        passed=ok and amp<1 and np.all(er<=limits)
        fixedrows.append([method,hms,amp,int(ok),*er,int(passed)])
        if passed: best[method]=(hms,er)
with (out/'barrido_paso_fijo.csv').open('w') as file:
    w=csv.writer(file); w.writerow(['metodo','h_ms','radio_estabilidad','finito','rmse_theta_deg','max_theta_deg','rmse_i_A','max_i_A','cumple']); w.writerows(fixedrows)
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22})
fig,ax=plt.subplots(2,1,figsize=(6.1,4.5),layout='constrained');
for j,k in enumerate([0,2]):
    ax[j].plot(t+start,y[:,k]*scale[k],color='black',lw=1.6,label='Radau (referencia)')
    for meth,sol in sols.items(): ax[j].plot(sol.t+start,sol.y[k]*scale[k],'.',ms=1.8,label=meth)
    ax[j].plot([0,start],[0,0],color='black'); ax[j].set_ylabel(['Ángulo [°]','Corriente [A]'][j]); ax[j].set_xlim(0,5)
ax[0].legend(loc='best',fontsize=8); ax[1].set_xlabel('Tiempo [s]'); fig.savefig(out/'comparacion_scipy.pdf'); plt.close(fig)
fig,ax=plt.subplots(figsize=(5.8,3.2),layout='constrained')
for method in best:
    rr=np.array([r[1:] for r in fixedrows if r[0]==method],float); score=np.max(rr[:,3:7]/limits,axis=1); score[~np.isfinite(score)]=np.nan; ax.semilogy(rr[:,0],score,label=method)
ax.axhline(1,color='black',ls='--',label='Umbral de precisión'); ax.axvline(2/max(abs(pol))*1000,color='C0',ls=':',label='Límite Euler'); ax.axvline(2.785293563/max(abs(pol))*1000,color='C1',ls=':',label='Límite RK4'); ax.set_ylim(.01,1e4); ax.set(xlabel='Paso [ms]',ylabel='Máx. error / umbral'); ax.legend(fontsize=8,ncol=2); fig.savefig(out/'barrido_paso_fijo.pdf'); plt.close(fig)
summary=f'A={A}\nPolos={pol}\nRigidez={max(abs(pol))/min(abs(pol))}\nPolos suaves={ps}\nRigidez suave={max(abs(ps))/min(abs(ps))}\nReferencia Radau vs BDF max [deg,rad/s,A]={delta}\nComparacion SciPy={rows}\nMaximos barridos={best}\nPico theta={max(y[:,0])*180/np.pi}; theta final={y[-1,0]*180/np.pi}\nPython {platform.python_version()}, SciPy {scipy.__version__}, {platform.platform()}\n'
(out/'resumen_scipy.txt').write_text(summary); print(summary)
