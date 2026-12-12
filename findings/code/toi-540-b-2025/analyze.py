"""Offline analysis from the released differential photometry. Positive depth = dimming."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import median_abs_deviation
root=Path(__file__).resolve().parent
grid=np.arange(-45,45.1,.5)
def mad(a):return median_abs_deviation(a,scale='normal')
def template(t,duration=28):return np.clip((duration/2-abs(t))/(duration/7),0.,1.)
def shape(t,exp):
 # Circular orbit with Ment et al. geometry. Uniform stellar disc, integrated exposure.
 k=.0436
 p=1.2391481
 theta=2*np.pi*(t[...,None]+exp[:,None]/60*np.linspace(-.5,.5,9))/(1440*p)
 z=np.hypot(13.90*np.sin(theta),.772*np.cos(theta))
 a=np.clip((z*z+k*k-1)/(2*z*k),-1,1)
 b=np.clip((z*z+1-k*k)/(2*z),-1,1)
 overlap=k*k*np.arccos(a)+np.arccos(b)-.5*np.sqrt(np.maximum(0,(-z+k+1)*(z+k-1)*(z-k+1)*(z+k+1)))
 return np.where(z<=1-k,1,np.where(z>=1+k,0,overlap/(np.pi*k*k))).mean(-1)
def projector(t,A,model):
 b=model@A@np.linalg.pinv(A)-model
 return b/np.sum(b*b,axis=1)[:,None]
def scaled(z):return (z/np.median(z)-1)*1e6
def ground(yr):
 d=pd.read_csv(root/f'flux-{yr}.csv')
 timing=pd.read_csv(root/f'times-{yr}.csv')
 assert np.array_equal(d.id,timing.frame)
 sub=abs(d.minutes.values)<=65
 x=d.minutes.values[sub];a=d[sub]
 exp=timing.exp.values[sub]
 A=np.c_[np.ones(len(x)),x/65]
 S=template(x[None,:]-grid[:,None])
 D=projector(x,A,S);k=len(grid)//2
 flux=scaled(a.star8.values/a.ref8.values)
 values=D@flux
 fixed=values[k]
 sel=values.argmax()
 base=A@np.linalg.lstsq(A,flux+S[k]*fixed,rcond=None)[0]
 curve=flux-base
 fitres=curve+fixed*S[k]
 nullres=fitres if yr==2019 else flux-A@(np.linalg.pinv(A)@flux)
 other=[]
 for name,col,ref in [('primary','star8','ref8'),('small','star6','ref6'),('wide','star10','ref10'),('previous refs','star8','old8'),('uncorrected','raw8','ref8'),('injected','inject','ref8'),('injected early','injectEarly','ref8')]:
  z=scaled(a[col].values/a[ref].values)
  dep=D@z
  other.append(dict(year=yr,model=name,depth=dep[k],early=dep[k-34],maximum=dep.max(),offset=grid[dep.argmax()]))
 for name,Z in [('seeing',np.c_[A,a.seeing]),('quad',np.c_[A,x**2]),('xy',np.c_[A,a.targetX,a.targetY]),('full',np.c_[A,x**2,a.seeing,a.sky,a.targetX,a.targetY]),('disk',A)]+[(str(width)+' min',A) for width in [12,16,20,24,32,36,40]]:
  model=S
  if name=='disk':model=shape(x[None,:]-grid[:,None],exp)
  elif name.endswith(' min'):model=template(x[None,:]-grid[:,None],float(name.split()[0]))
  dep=projector(x,Z,model)@flux
  other.append(dict(year=yr,model=name,depth=dep[k],early=dep[k-34],maximum=dep.max(),offset=grid[dep.argmax()]))
 # Additional independent and old comparison-star tests. Drop each star from its own reference.
 ref=pd.read_csv(root/f'refs-{yr}.csv')
 stars=pd.read_csv(root/'stars.csv').query('year==@yr')
 controls=[];loo=[]
 for rr in stars.itertuples():
  key=f's{rr.star}'
  if key not in ref:continue
  z=ref[key].values[sub]
  den=a.ref8.values
  if rr.role=='new':
   den=den-z
   loo.append(D@scaled(a.star8.values/den))
  y=scaled(z/den)
  scan=D@y
  controls.append(dict(year=yr,role=rr.role,star=rr.star,fixed=scan[k],maxdepth=scan.max(),peak_over_mad=scan.max()/mad(y-A@(np.linalg.pinv(A)@y))))
 r=pd.DataFrame(controls)
 peak=values.max()/mad(flux-A@(np.linalg.pinv(A)@flux))
 placebo=r[r.role!='new']
 print(yr,'count',len(a),'frames, median companion ratio',d.ratio.median(),'depth',fixed,'best',grid[sel],values[sel],'primary peak/scatter',peak,'placebo >=',sum(placebo.peak_over_mad>=peak),'of',len(placebo),'LOO',np.min(np.array(loo)[:,k]),np.max(np.array(loo)[:,k]))
 # Circular blocks of residuals with contiguous target exposures. Repeat with different lengths.
 rng=np.random.default_rng(540+yr);n=len(x);B=12000
 tests=[]
 for minutes in [5,10,15,20]:
  length=round(minutes/np.median(np.diff(x)))
  starts=rng.integers(0,n,(B,int(np.ceil(n/length))))
  idx=(starts[:,:,None]+np.arange(length)[None,None,:]).reshape(B,-1)[:,:n]%n
  fixed_boot=fixed+fitres[idx]@D[k]
  scan=nullres[idx]@D.T
  inj=scan[:,k]+1500
  tests.append(dict(year=yr,block=minutes,frames=length,reps=B,depth=fixed,sigma=fixed_boot.std(),lo=np.quantile(fixed_boot,.025),hi=np.quantile(fixed_boot,.975),early=values[k-34],maxdepth=values[sel],offset=grid[sel],null_peak_ge=int(np.sum(np.max(scan,axis=1)>=values[sel])),null_min_le=int(np.sum(np.min(scan,axis=1)<=-values[sel])),fixed1500_le=int(np.sum(inj<=fixed)),fixed0_ge=int(np.sum(scan[:,k]>=fixed))))
 print(pd.DataFrame(tests)[['block','sigma','lo','hi','null_peak_ge','fixed1500_le']].round(1).to_string(index=False))
 return pd.DataFrame(other),pd.DataFrame(tests),pd.DataFrame(dict(year=yr,frame=a.id,minutes=x,relative_ppm=curve)),r,pd.DataFrame(dict(year=yr,shift=grid,depth=values))
if __name__=='__main__':
 out=[ground(year) for year in [2019,2025]]
 for tag,rows in zip(['variants','uncertainty','curve','controls','profile'],zip(*out)):
  pd.concat(rows).to_csv(tag+'.csv',index=False)
