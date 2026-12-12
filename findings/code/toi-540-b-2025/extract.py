"""Read released LCO reduced frames and cache small stamps. Accept an existing FITS directory or fetch originals."""
import sys,hashlib,os,json
from pathlib import Path
from urllib.request import urlopen
import pandas as pd,numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import EarthLocation,SkyCoord
from astropy.utils import iers
from astropy import units as u
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
import warnings
warnings.filterwarnings('ignore',module='astropy')
iers.conf.auto_download=False
coord=SkyCoord(76.3096812468,-47.9375355429,unit='deg')
def download(row,f):
 url='https://archive-api.lco.global/frames/'+str(row.id)+'/'
 with urlopen(url,timeout=45) as fp:d=json.load(fp)
 assert d['id']==row.id and d['filename']==row.filename
 with urlopen(d['url'],timeout=120) as fp:content=fp.read()
 assert hashlib.sha256(content).hexdigest()==row.sha256
 f.write_bytes(content)
def process(yr):
 frames=pd.read_csv('frames.csv').query('year==@yr')
 stars=pd.read_csv('stars.csv').query('year==@yr')
 positions=stars[['ra','dec']].values
 scale=np.array([np.cos(np.deg2rad(-47.94)),1])*3600.
 out=[];images=[];flags=[]
 for row in frames.itertuples():
  f=local/row.filename
  if not f.exists():download(row,f)
  assert hashlib.sha256(f.read_bytes()).hexdigest()==row.sha256
  with fits.open(f) as hd:
   h=hd['SCI'].header
   assert str(h['REQNUM'])==str(row.request)
   a=hd['CAT'].data
   loc=np.c_[a['ra'],a['dec']]
   ok=np.isfinite(loc).all(axis=1)
   dist,ix=cKDTree(loc[ok]*scale).query(positions*scale)
   assert dist.max()<2,(row.id,dist.max())
   cat=a[ok][ix]
   xx=np.rint(cat['x']-1).astype(int); yy=np.rint(cat['y']-1).astype(int)
   y,x=np.mgrid[-26:27,-26:27]
   idx=yy[:,None,None]+y,xx[:,None,None]+x
   assert min(xx.min(),yy.min())>26 and max(xx.max(),yy.max())<4069
   ims=hd['SCI'].data[idx].astype('f4')
   images.append(ims);flags.append(hd['BPM'].data[idx].astype('u1'))
   # Gaia DR3 relative position and proper motions projected into this image.
   delta=np.array([(76.3121694923-coord.ra.deg)*scale[0],(-47.9374489213-coord.dec.deg)*3600])
   dt=(float(h['MJD-OBS'])-57388.5)/365.25
   delta+=np.array([65.922416,-25.108314])*dt/1000
   cd=np.array([[h['CD1_1'],h['CD1_2']],[h['CD2_1'],h['CD2_2']]])
   dx,dy=np.linalg.solve(cd*3600,delta)
   out.append(dict(frame=row.id,utc=h['DATE-OBS'],stop=h['UTSTOP'],exp=h['EXPTIME'],mjd=h['MJD-OBS'],airmass=h['AIRMASS'],seeing=h['L1FWHM'],x=xx[0],y=yy[0],dx=dx,dy=dy,first=row.btjd_first))
 out=pd.DataFrame(out)
 site=EarthLocation.from_geodetic(h['LONGITUD']*u.deg,h['LATITUDE']*u.deg,h['HEIGHT']*u.m)
 t0=Time(out.utc.values.astype(str),format='isot',scale='utc',location=site)
 # Use the self-consistent UTC shutter times. MJD-OBS is earlier, so retain the discrepancy.
 out['mjd_delay_s']=(t0.mjd-out.mjd.values)*86400
 end=Time((out.utc.str[:11]+out.stop).values.astype(str),format='isot',scale='utc',location=site)
 assert np.max(abs((end-t0).sec-out.exp.values))<.01
 t=t0+out.exp.values*u.s/2
 bt=t.tdb.jd-2457000+t.light_travel_time(coord).to_value(u.d)
 out['btjd']=bt
 out['dt_s']=(bt-out['first'])*86400
 out['minutes']=((bt-2199.924240+1.2391481/2)%1.2391481-1.2391481/2)*1440
 print(yr,len(out),'largest geocentric difference seconds',out.dt_s.abs().max(),'dx,dy',out.dx.mean(),out.dy.mean(),flush=True)
 out.to_csv(f'times-{yr}.csv',index=False)
 np.savez(f'stamps-{yr}.npz',im=np.asarray(images),flags=np.asarray(flags))
if __name__=='__main__':
 local=Path(sys.argv[1]) if len(sys.argv)>1 else Path('lco')
 local.mkdir(exist_ok=True)
 with ThreadPoolExecutor(2) as ex:list(ex.map(process,[2019,2025]))
