"""Empirical comparison of 24 normality statistics with Monte Carlo calibration.

CSV snapshots from Rdatasets. Run: python empirical_analysis.py --reps 1000000 --jobs 4
Dependencies: numpy, pandas, scipy. No R installation needed.
"""
from pathlib import Path
import argparse, functools, json, os, hashlib
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri, log_ndtr
from scipy.stats import shapiro, skew, kurtosis
from scipy.stats._ansari_swilk_statistics import swilk

ROOT=Path(__file__).parent
PAR=[(0,1),(0,0),(1,0),(1,1),(.5,.5),(.375,.375),(.3175,.3175),(.3,.3),(.9,0),(0,.9),(.9,.9),(.1,.1),(.9,.1),(.1,.9),(0,.1),(.1,0)]
NAMES=[f"MTo({a:g},{b:g})" for a,b in PAR]+["SW","SF","JB","KS-LF","AD","CVM","Watson","Kuiper"]
LOWER=np.array([False]*16+[True,True]+[False]*6)
SEED=20261230

@functools.lru_cache(None)
def constants(n):
    i=np.arange(1,n+1,dtype=float)
    p=np.asarray([(i-a)/(n+1-a-b) for a,b in PAR])
    q=ndtri((i-.375)/(n+.25))
    q/=np.linalg.norm(q)
    sw=np.zeros(n//2)
    swilk(q.copy(),sw,0)
    return i,p,q,sw

def stats(x):
    x=np.asarray(x,float); n=x.shape[1]; i,p,q,sw=constants(n)
    xc=np.sort(x,axis=1); xc-=xc.mean(1,keepdims=True)
    ss=np.einsum('ij,ij->i',xc,xc)
    z=xc/np.sqrt(ss[:,None]/(n-1)); u=ndtr(z)
    out=np.empty((x.shape[0],24))
    for j in range(16):
        d=(u-p[j])/(2+u+p[j])
        out[:,j]=np.einsum('ij,ij->i',d,d)/n
    out[:,16]=np.square(xc[:,-(n//2):][:,::-1]@sw-xc[:,:n//2]@sw)/ss
    out[:,17]=(xc@q)**2/ss
    mu2=ss/n
    g1=np.mean(xc**3,axis=1)/mu2**1.5
    g2=np.mean(xc**4,axis=1)/mu2**2-3
    out[:,18]=n*(g1*g1/6+g2*g2/24)
    plus=np.max(i/n-u,axis=1)
    minus=np.max(u-(i-1)/n,axis=1)
    out[:,19]=np.maximum(plus,minus)
    out[:,20]=-n-np.sum((2*i-1)*(log_ndtr(z)+log_ndtr(-z[:,::-1])),axis=1)/n
    w=u-(i-.5)/n
    out[:,21]=1/(12*n)+np.einsum('ij,ij->i',w,w)
    out[:,22]=out[:,21]-n*(u.mean(1)-.5)**2
    out[:,23]=plus+minus
    return out

def load(n): return pd.read_csv(ROOT/'rdata'/f'{n}.csv')
def fit_ar(x):
    h=x[...,:-1]; y=x[...,1:]
    hm=h.mean(-1,keepdims=True); ym=y.mean(-1,keepdims=True)
    hc=h-hm; yc=y-ym
    b=np.sum(hc*yc,axis=-1,keepdims=True)/np.sum(hc*hc,axis=-1,keepdims=True)
    a=ym-b*hm
    return a,b,y-a-b*h
def make_cases():
    cases=[]
    def raw(n,x,description,group):
        x=np.asarray(x,float); cases.append(dict(name=n,mode='iid',x=x,description=description,group=group))
    def ols(n,y,X,description,group):
        y=np.asarray(y,float); X=np.asarray(X,float); X=(X-X.mean(0))/X.std(0)
        X=np.column_stack([np.ones(len(y)),X]); Q,R=np.linalg.qr(X)
        assert np.linalg.matrix_rank(X)==X.shape[1]
        r=y-Q@(Q.T@y)
        cases.append(dict(name=n,mode='ols',x=r,Q=Q,description=description,group=group,rank=X.shape[1]))
    def ar(n,z,description):
        z=np.asarray(z,float); z=(z-z.mean())/z.std(ddof=1)
        a,b,r=fit_ar(z)
        cases.append(dict(name=n,mode='ar1',x=r,a=float(a[0]),b=float(b[0]),init=float(z[0]),sigma=float(np.sqrt((r@r)/(len(r)-2))),description=description,group='time'))
    raw('USArrests',load('USArrests').Assault,'Assault (all states)','regional')
    raw('swiss',load('swiss').Fertility,'Fertility (all districts)','regional')
    d=load('mtcars'); ols('mtcars',d.mpg,d[['wt']], 'mpg ~ wt','cross')
    d=load('longley'); ols('longley',d.Employed,d.drop(columns=['rownames','Employed']),'Employed ~ GNP.deflator + GNP + Unemployed + Armed.Forces + Population + Year','ordered_ols')
    d=load('LifeCycleSavings'); ols('LifeCycleSavings',d.sr,d[['pop15','pop75','dpi','ddpi']],'sr ~ pop15 + pop75 + dpi + ddpi','cross')
    d=load('Grunfeld').query('firm == 1'); ols('Grunfeld',d.inv,d[['value','capital']],'firm 1: inv ~ value + capital','ordered_ols')
    d=load('freeny'); ar('freeny',np.diff(d.y),'AR(1) on first differences of recorded revenue y (all 39 quarters)')
    d=load('airmiles'); ar('airmiles',np.diff(np.log(d.value)),'AR(1) on annual log growth (all 24 years)')
    for n in ('JohnsonJohnson','austres','UKgas'):
        d=load(n); d=d[np.isclose(d.time%1,.75)]; ar(n,np.diff(np.log(d.value)),f'AR(1) on annual log growth of fourth quarter observations ({len(d)} levels)')
    d=load('BJsales').iloc[:22]; ar('BJsales',np.diff(np.log(d.value)),'AR(1) on log growth, first 22 levels')
    d=load('attitude'); ols('attitude',d.rating,d.drop(columns=['rownames','rating']),'rating ~ complaints + privileges + learning + raises + critical + advance','cross')
    d=load('stackloss'); ols('stackloss',d['stack.loss'],d[['Air.Flow','Water.Temp','Acid.Conc.']],'stack.loss ~ Air.Flow + Water.Temp + Acid.Conc.','ordered_ols')
    d=load('trees'); ols('trees',np.log(d.Volume),np.log(d[['Girth','Height']]),'log(Volume) ~ log(Girth) + log(Height)','cross')
    d=load('cars'); ols('cars',d.dist,d[['speed']],'dist ~ speed','cross')
    d=load('PlantGrowth'); raw('PlantGrowth',d.query("group == 'ctrl'").weight,'weight, control group','experiment')
    d=load('ToothGrowth'); raw('ToothGrowth',d.query("supp == 'OJ' and dose == 0.5").len,'len, OJ, dose = 0.5','experiment')
    return cases

def simulate(case,reps,seed):
    n=len(case['x']); rng=np.random.default_rng(seed)
    result=np.empty((24,reps))
    for lo in range(0,reps,8192):
        hi=min(lo+8192,reps); m=hi-lo
        e=rng.normal(size=(m,n))
        if case['mode']=='ols':
            Q=case['Q']; e=e-(e@Q)@Q.T
        elif case['mode']=='ar1':
            y=np.empty((m,n+1)); y[:,0]=case['init']
            for j in range(n): y[:,j+1]=case['a']+case['b']*y[:,j]+case['sigma']*e[:,j]
            _,_,e=fit_ar(y)
        result[:,lo:hi]=stats(e).T
    # empirical order statistics: ceiling(p * B), no interpolation;
    # selection is exact for continuous null statistic up to MC error.
    ixlo=int(np.ceil(.05*reps))-1; ixhi=int(np.ceil(.95*reps))-1
    result.partition((ixlo,ixhi),axis=1)
    return np.where(LOWER,result[:,ixlo],result[:,ixhi])

def worker(arg):
    case,reps,seed=arg
    cv=simulate(case,reps,seed)
    x=case['x']; v=stats(x[None,:])[0]
    assert np.isclose(v[16],shapiro(x).statistic,atol=2e-12)
    rej=np.where(LOWER,v<cv,v>cv)
    rows=[dict(dataset=case['name'],n=len(x),test=k,statistic=t,critical_value=c,tail='lower' if l else 'upper',reject=int(r),calibration=case['mode'],replications=reps,seed=seed) for k,t,c,l,r in zip(NAMES,v,cv,LOWER,rej)]
    summ=dict(dataset=case['name'],n=len(x),mode=case['mode'],group=case['group'],description=case['description'],skewness=float(skew(x,bias=False)),excess=float(kurtosis(x,bias=False)),mto_reject=int(rej[:16].sum()),benchmark_reject=int(rej[16:].sum()),total_reject=int(rej.sum()),ar1_phi=case.get('b'),rank=case.get('rank'),lag1=float(np.corrcoef(x[:-1],x[1:])[0,1]) if case['group'] in ('time','ordered_ols') else None)
    print(case['name'],len(x),int(rej[:16].sum()),int(rej[16:].sum()),flush=True)
    return rows,summ
def main():
    p=argparse.ArgumentParser(); p.add_argument('--reps',type=int,default=1000000);p.add_argument('--jobs',type=int,default=4); args=p.parse_args()
    cases=make_cases()
    # share the seed for independent samples of identical size, so CVs are identical
    seeds=[SEED+(len(c['x']) if c['mode']=='iid' else 100+i) for i,c in enumerate(cases)]
    # verify formulas on random vectors and invariance to positive affine transformations
    rng=np.random.default_rng(42)
    for n in [10,19,20,50]:
        x=rng.normal(size=(4,n)); s=stats(x)
        assert np.allclose(s,stats(2.5+x*4),atol=1e-12)
        assert np.allclose(s[:,16],[shapiro(v).statistic for v in x],atol=1e-12)
    with ProcessPoolExecutor(max_workers=args.jobs) as ex: results=list(ex.map(worker,[(c,args.reps,s) for c,s in zip(cases,seeds)]))
    rows=[r for rr,_ in results for r in rr]; sums=[s for _,s in results]
    pd.DataFrame(rows).to_csv(ROOT/'empirical_test_results.csv',index=False,float_format='%.12g')
    pd.DataFrame(sums).to_csv(ROOT/'empirical_sample_summary.csv',index=False,float_format='%.12g')
    pd.DataFrame([{'dataset':c['name'],'position':i+1,'value':v} for c in cases for i,v in enumerate(c['x'])]).to_csv(ROOT/'empirical_test_vectors.csv',index=False,float_format='%.12g')
    pd.DataFrame([{'dataset':p.stem,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted((ROOT/'rdata').glob('*.csv'))]).to_csv(ROOT/'source_sha256.csv',index=False)
if __name__=='__main__': main()
