"""Scientific plots and a north-up calibrated image, for the review and Skydex."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
from PIL import Image
from astropy.io import fits
from analyze import template
import sys
ink='#132f48';muted='#4c6374';gray='#a6b9c6';light='#dfe8ec';g='#007668';r='#b34014'
def field(local):
 a=pd.read_csv('frames.csv')
 row=a.query('year==2025').iloc[0]
 obj=pd.read_csv('flux-2025.csv').iloc[0]
 with fits.open(local/row.filename) as h:
  im=h[1].data
  hdr=h[1].header
  cd=np.array([[hdr['CD1_1'],hdr['CD1_2']],[hdr['CD2_1'],hdr['CD2_2']]])*3600
  v,u=np.mgrid[-255.5:256,-255.5:256]
  off=np.linalg.solve(cd,np.stack([-u.ravel(),-v.ravel()])*34/512)
  z=map_coordinates(im,[obj.targetY+off[1],obj.targetX+off[0]],order=1).reshape(u.shape)
  p=z-np.median(z)
  val=np.clip((np.arcsinh(p/60)+.8)/(np.arcsinh(p.max()/60)+.8),0,1)
  Image.fromarray(np.uint8(255*val)).convert('RGB').save('field.webp',quality=91,method=6)
def plot():
 d=pd.read_csv('curve.csv')
 stats=pd.read_csv('uncertainty.csv')
 fig=plt.figure(figsize=(11.5,8.7),facecolor='white')
 def txt(x,y,s,c=ink,size=10,w='normal',**kw):fig.text(x,y,s,color=c,fontsize=size,weight=w,**kw)
 txt(.074,.946,'TOI-540 b     /     LAS CUMBRES OBSERVATORY',g,11,'bold')
 txt(.074,.893,'The expected dip was missing in January 2025',ink,20,'bold')
 txt(.074,.854,'The same 28-minute transit model was fitted at the predicted time on both nights.',muted,11.3)
 for i,(year,date,c) in enumerate([(2019,'3 Dec 2019  ·  zs',g),(2025,'15 Jan 2025  ·  R',r)]):
  a=d.query('year==@year')
  q=stats.query('year==@year and block==10').iloc[0]
  yy=.59-.298*i
  ax=fig.add_axes([.094,yy,.615,.215])
  ax.set_xlim(-65,65);ax.set_ylim(-4.9,4.5)
  ax.axvspan(-14,14,color='#e3edf3')
  ax.axhline(0,color='#8fa4b2',lw=.85)
  for pos in ['left','bottom']:ax.spines[pos].set_color(light)
  ax.spines[['right','top']].set_visible(False)
  ax.tick_params(axis='both',colors=muted,length=0,pad=6,labelsize=9.5)
  ax.set_yticks([-4,-2,0,2,4]);ax.set_xticks([-60,-40,-20,0,20,40,60])
  ax.set_ylabel('Flux change (‰)',color=muted,fontsize=10.4)
  ax.scatter(a.minutes,a.relative_ppm/1000,s=12,c='#a8bbc7',edgecolors='none',zorder=2)
  means=a.groupby(np.floor((a.minutes+3)/6))[['minutes','relative_ppm']].mean()
  ax.scatter(means.minutes,means.relative_ppm/1000,s=31,c=c,edgecolors='white',lw=.68,zorder=4)
  xx=np.linspace(-65,65,500)
  ax.plot(xx,-q.depth/1000*template(xx),c=ink,lw=1.9,zorder=3)
  if i:
   # Separate fit includes its own linear trend. Show it in the fixed model's reference frame.
   x=a.minutes.to_numpy()
   z=a.relative_ppm.to_numpy()+q.maxdepth*template(x+17)
   trend=np.polyfit(x,z,1)
   seg=np.linspace(-38,5,250)
   ax.plot(seg,(np.polyval(trend,seg)-q.maxdepth*template(seg+17))/1000,ls='--',lw=1.5,c=r)
   ax.set_xlabel('Minutes from predicted mid-transit',color=muted,fontsize=10.5,labelpad=7)
  txt(.747,yy+.169,date,c,12,'bold')
  txt(.747,yy+.110,f'{q.depth:,.0f} ppm'.replace('-','−'),ink,18,'bold')
  txt(.747,yy+.074,'95% block interval',muted,9.8)
  txt(.747,yy+.042,f'{q.lo:,.0f} to {q.hi:,.0f} ppm'.replace('-','−'),muted,10.4)
  txt(.747,yy+.008,f'{len(a)} exposures used',muted,9.6)
 txt(.073,.184,'What about the dip 17 minutes early?',ink,12.5,'bold')
 txt(.073,.15,'The dashed fit was chosen after scanning the night. Five of 32 other stars showed peaks at least as strong',muted,10.4)
 txt(.073,.125,'relative to their scatter. A shift is possible, but this dip alone is inconclusive.',muted,10.4)
 txt(.073,.075,'Gray dots show exposures, colored dots show six-minute means and the solid line shows the fixed-time fit.',muted,9.2)
 txt(.073,.052,'Shading marks the predicted window. Depth is positive for dimming. Intervals use ten-minute residual blocks.',muted,9.2)
 fig.savefig('comparison.png',dpi=183)
 fig.savefig('small.png',dpi=90)
 im=Image.open('comparison.png').convert('RGB')
 im.thumbnail((1510,1200))
 im.save('comparison.webp',quality=89,method=6)
if __name__=='__main__':
 plot()
 if len(sys.argv)>1:field(Path(sys.argv[1]))
