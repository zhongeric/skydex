"""Independent differential photometry on calibrated frames with empirical two-source fit."""
import numpy as np,pandas as pd
from scipy.ndimage import shift
from concurrent.futures import ThreadPoolExecutor
gy,gx=np.mgrid[-26:27,-26:27]
rr=np.hypot(gx,gy)
def mad(z,axis=None):return 1.4826*np.nanmedian(abs(z-np.nanmedian(z,axis=axis,keepdims=True)),axis=axis)
def template(t):return np.clip((14-abs(t))/4,0,1)
def center(im):
 n=len(im);x=np.zeros(n);y=x.copy()
 for i in range(5):
  r2=(gx-x[:,None,None])**2+(gy-y[:,None,None])**2
  wt=im*np.exp(-r2/30.)*(r2<49)
  x=(wt*gx).sum((1,2))/wt.sum((1,2))
  y=(wt*gy).sum((1,2))/wt.sum((1,2))
 return x,y
def integrate(a,x,y,k):
 r2=(gx-x[:,None,None])**2+(gy-y[:,None,None])**2
 w=(r2<(k-.71)**2).astype(float);ix,j,l=np.where((r2>=(k-.71)**2)&(r2<=(k+.71)**2))
 off=np.arange(-4,5)/9.
 u=(l[:,None]-26-x[ix,None]+off)**2
 v=(j[:,None]-26-y[ix,None]+off)**2
 w[ix,j,l]=(u[:,:,None]+v[:,None,:]<=k*k).mean((1,2))
 return (a*w).sum((1,2))
def move(a,x,y):return shift(a,(y,x),order=3,mode='constant',cval=0.)
def deblend(a,p,dx,dy):
 x,y=center(a[None]);x=x[0];y=y[0]
 r1=np.hypot(gx-x,gy-y);r2=np.hypot(gx-x-dx,gy-y-dy)
 use=(r1<7)|(r2<7)
 main=move(p,x,y);second=move(p,x+dx,y+dy)
 A=np.stack([main,second,np.ones_like(gx),gx,gy],axis=-1)
 c=np.linalg.lstsq(A[use],a[use],rcond=None)[0]
 return a-c[1]*second,c[0],c[1],main
def run(yr):
 t=pd.read_csv(f'times-{yr}.csv')
 stars=pd.read_csv('stars.csv').query('year==@yr').reset_index(drop=True)
 a=np.load(f'stamps-{yr}.npz')
 flags=a['flags'];frames=a['im']
 refs=np.where(stars.role=='new')[0]
 old=np.where(stars.role=='old')[0]
 good=(flags[:,:, (rr<11)]==0).all(axis=(0,2))
 print(yr,'stars with flagged pixels',stars.star[~good].to_list(),flush=True)
 assert good[0]
 refs=refs[good[refs]];old=old[good[old]]
 assert len(refs)>=8
 out=[];controls=[];scenes=[]
 for j,row in enumerate(t.itertuples()):
  im=frames[j].astype(float)
  ok=(flags[j]==0)&(rr>=20)&(rr<25.5)
  ok[0]&=np.hypot(gx-row.dx,gy-row.dy)>9
  sky=np.where(ok,im,np.nan)
  for rep in range(3):
   med=np.nanmedian(sky,axis=(1,2))
   sigma=mad(sky,axis=(1,2))
   sky=np.where(abs(sky-med[:,None,None])<3.5*sigma[:,None,None],sky,np.nan)
  level=np.nanmean(sky,axis=(1,2))
  a0=im-level[:,None,None]
  x,y=center(a0)
  f8=integrate(a0,x,y,8)
  p=np.median([move(a0[k],-x[k],-y[k])/f8[k] for k in refs],axis=0)
  p[rr>14]=0
  p/=integrate(p[None],np.zeros(1),np.zeros(1),8)[0]
  z,f1,f2,m=deblend(a0[0],p,row.dx,row.dy)
  if j==len(t)//2:np.savez(f'pair-{yr}.npz',data=a0[0],model=move(p,x[0],y[0])*f1+move(p,x[0]+row.dx,y[0]+row.dy)*f2,dx=row.dx,dy=row.dy)
  rec=dict(year=yr,id=row.frame,btjd=row.btjd,minutes=row.minutes,seeing=row.seeing,airmass=row.airmass,
    targetX=row.x+x[0],targetY=row.y+y[0],sky=level[0],primary=f1,secondary=f2,ratio=f2/f1,raw8=f8[0])
  # Apply two artificial transits before refitting the binary model and re-centering.
  for name,offset in [('inject',0.),('injectEarly',-17.)]:
   trial=a0[0]-.0015*template(row.minutes-offset)*m*f1
   rec[name]=integrate((free:=deblend(trial,p,row.dx,row.dy)[0][None]),*center(free),8)[0]
  a0[0]=z
  x,y=center(a0)
  ref=dict(year=yr,id=row.frame)
  for k in [6,8,10]:
   f=integrate(a0,x,y,k)
   rec[f'star{k}']=f[0]
   rec[f'ref{k}']=np.sum(f[refs]);rec[f'old{k}']=np.sum(f[old])
   if k==8:
    for i in range(1,len(f)):
     if good[i]:ref['s'+str(stars.star.iloc[i])]=f[i]
  controls.append(ref);out.append(rec)
 d=pd.DataFrame(out);test=pd.DataFrame(controls)
 print(yr,len(refs),'independent refs',len(old),'previous refs','companion ratio',d.ratio.quantile([.16,.5,.84]).round(4).values,'contamination ppm',np.median((d.raw8/d.star8-1)*1e6),flush=True)
 d.to_csv(f'flux-{yr}.csv',index=False);test.to_csv(f'refs-{yr}.csv',index=False)
if __name__=='__main__':
 with ThreadPoolExecutor(2) as ex:list(ex.map(run,[2019,2025]))
