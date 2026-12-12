"""Post hoc checks. Uses only the two ground reductions and the independent TESS summary."""
from analyze import *
def timings(yr):
 d=pd.read_csv(root/f'flux-{yr}.csv').query('abs(minutes)<=65')
 x=d.minutes.to_numpy();y=scaled(d.star8.values/d.ref8.values)
 center=np.median(d.btjd-x/1440)
 clocks=[('Patel',1.2391481,2199.92424),('Ment',1.2391491,1411.82601),('Zarco',1.23914927,1813.310347),('ExoFOP',1.23915336351,2175.141647)]
 X=np.c_[np.ones(len(x)),x/65]
 records=[]
 for label,p,t in clocks:
  dt=1440*(t+np.rint((center-t)/p)*p-center)
  k=projector(x,X,template(x[None,:]-dt))[0]
  records.append(dict(year=yr,clock=label,shift=dt,depth=k@y))
 print(pd.DataFrame(records).round(1))
 for m in ['motion','weather','controls','flare','single']:
  if m=='motion':x2=np.c_[X,d.targetX,d.targetY,d.targetX*d.targetY]
  if m=='weather':x2=np.c_[X,d.airmass,d.sky,d.seeing]
  if m=='controls':
   z=pd.read_csv(root/f'refs-{yr}.csv').set_index('id').loc[d.id]
   stars=pd.read_csv(root/'stars.csv').query('year==@yr and role=="new"')
   a=z[['s'+str(k) for k in stars.star]].values
   U,_,_=np.linalg.svd(a/np.median(a,axis=0)-1,full_matrices=False)
   x2=np.c_[X,U[:,:2]]
  if m in ['flare','single']:
   # Influence diagnostic only. Leave one exposure or any single contiguous 10 min interval out.
   vals=[]
   for mid in x:
    use=abs(x-mid)>(.1 if m=='single' else 5)
    a=projector(x[use],X[use],template(x[None,use]-np.array([[0],[-17]])))
    vals.append(a@y[use])
   v=np.array(vals)
   name='one' if m=='single' else 'ten'
   if m in ['single','flare']:
    print(name,'omitted ranges',v.min(0),v.max(0))
    for mode,arr in [('min',v.min(0)),('max',v.max(0))]:
     records.append(dict(year=yr,clock='omit-'+name+'-'+mode,shift=0.,depth=arr[0],early=arr[1]))
   continue
  dep=projector(x,x2,template(x[None,:]-np.array([[0],[-17]])))@y
  records.append(dict(year=yr,clock=m,shift=0.,depth=dep[0],early=dep[1]))
 return pd.DataFrame(records)
if __name__=='__main__':
 pd.concat([timings(yr) for yr in (2019,2025)]).to_csv('robust.csv',index=False)
 d=pd.read_csv(root/'space-events.csv')
 for sec,g in d.groupby('sector'):
  x=g.center.to_numpy()
  print('S',sec,len(x),'first/last',np.round([t.mean() for t in np.array_split(x,2)]),'median',np.round(np.median(x)))
