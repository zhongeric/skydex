"""Sector-level TESS checks. Only the target and explicitly pinned two-minute products.
Local TESS clock, event-by-event scans, control schedules and injections. No target selection.
"""
import pandas as pd,numpy as np,hashlib
from pathlib import Path
from astropy.io import fits
from urllib.request import urlopen
from urllib.parse import urlencode
import sys
root=Path(__file__).resolve().parent
P=1.2391481;E=2199.924240
def shape(dt,dur=28):return np.clip((dur/2-abs(dt))/(dur/7.),0.,1.)
def read(row,local):
 f=local/row.file
 assert '-0000000200322593-' in row.file
 if not f.exists():
  local.mkdir(exist_ok=True)
  url='https://mast.stsci.edu/api/v0.1/Download/file?'+urlencode({'uri':'mast:TESS/product/'+row.file})
  with urlopen(url,timeout=150) as fp:data=fp.read()
  assert hashlib.sha256(data).hexdigest()==row.sha256
  f.write_bytes(data)
 assert hashlib.sha256(f.read_bytes()).hexdigest()==row.sha256
 with fits.open(f) as hd:
  assert hd[0].header['TICID']==200322593
  a=hd[1].data
  t,y=a['TIME'].astype(float),a['PDCSAP_FLUX'].astype(float)
  ok=(a['QUALITY']==0)&np.isfinite(t+y)
  return t[ok],y[ok]/np.median(y[ok])
def event_scan(t,y,offset):
 grid=np.arange(-45,46,3)
 n0=int(np.ceil((t[0]-E-offset)/P));n1=int(np.floor((t[-1]-E-offset)/P))
 events=[]
 for n in range(n0,n1+1):
  c=E+P*n+offset
  l,r=np.searchsorted(t,[c-85/1440,c+85/1440])
  if r-l<72:continue
  x=(t[l:r]-c)*1440.
  if max(np.diff(np.r_[-85,x,85]))>5:continue
  v=y[l:r];v=v/np.median(v)
  a=np.c_[np.ones(len(x)),x/85,(x/85)**2]
  z=shape(x[None,:]-grid[:,None])
  b=-z+(z@a)@np.linalg.pinv(a)
  w=b/(b*b).sum(axis=1)[:,None]
  depth=w@((v-1)*1e6)
  inject=(w*(v*1500))@(-z.T)
  events.append((n,depth,inject))
 return events
def main(local):
 rng=np.random.default_rng(200322593)
 comparisons=[];trials=[];measured=[];pre=[]
 for row in pd.read_csv(root/'tess.csv').itertuples():
  t,y=read(row,local)
  q=event_scan(t,y,0)
  if len(q)<2:continue
  Y=np.stack([v[1] for v in q])
  I=np.stack([v[2] for v in q])
  obs=Y[:,15]
  if row.sector<98:pre.extend(obs)
  for (n,depth,inj) in q:
   measured.append(dict(sector=row.sector,cycle=n,center=depth[15],early18=depth[9],maximum=depth.max(),minutes=np.argmax(depth)*3-45))
  rec=dict(sector=row.sector,n=len(q),center=obs.mean(),se=np.std(obs,ddof=1)/len(obs)**.5,positive=sum(obs>0),median=np.median(obs),early18=Y[:,9].mean(),best_coherent=Y.mean(0).max(),best_shift=np.argmax(Y.mean(0))*3-45,mean_max=Y.max(1).mean(),median_max=np.median(Y.max(1)))
  if row.sector in (32,98):
   # Seven disjoint phases avoid all nominal windows by >170 min.
   pools=[]
   for delta in range(1,8):
    qq=event_scan(t,y,P*delta/8)
    if not qq:continue
    YY=np.stack([v[1] for v in qq])
    trials.append(dict(sector=row.sector,phase=delta/8,n=len(qq),center=YY[:,15].mean(),mean_max=YY.max(1).mean(),median_max=np.median(YY.max(1))))
    pools+=qq
   B=np.stack([v[1] for v in pools]);J=np.stack([v[2] for v in pools])
   k=rng.integers(0,len(B),(10000,len(q)))
   chosen=rng.integers(0,31,k.shape)
   baseline=B[k];boost=J.transpose(0,2,1)[k,chosen]
   for amp in (0,750,1000,1500):
    model=(baseline+boost*amp/1500).max(axis=2)
    score=np.median(model,axis=1)
    rec['sim_median_'+str(amp)]=np.median(score)
    rec['sim_le_'+str(amp)]=np.sum(score<=rec['median_max'])
   rec['pool_n']=len(B)
   rec['fixed_inj_le']=np.sum((baseline[:,:,15]+J[k,15,15]).mean(1)<=obs.mean())
   rec['fixed_null_sd']=baseline[:,:,15].mean(1).std()
  comparisons.append(rec)
 d=pd.DataFrame(comparisons)
 print(d.round(2).to_string(index=False))
 print('pre',len(pre),np.mean(pre),np.std(pre,ddof=1)/len(pre)**.5)
 for key,a in [('space-summary',d),('space-controls',pd.DataFrame(trials)),('space-events',pd.DataFrame(measured))]:a.to_csv(key+'.csv',index=False)
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('tess'))
