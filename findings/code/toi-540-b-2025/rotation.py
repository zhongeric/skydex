"""Conditional upper bound for rotational-quadrupole nodal motion of TOI-540 b."""
from scipy.integrate import solve_ivp
from pathlib import Path
import pandas as pd,numpy as np
out=Path(__file__).resolve().parent
P=1.2391491;T=.72610;A=13.90
def love(n):
 # Dimensionless stellar density = theta^n. The mass integral gives mean density.
 def ode(x,y):
  theta,m,eta=y
  rho=max(theta,0.)**n
  return [-m/x**2,x*x*rho,(6-eta*(eta-1)-6*(rho*x**3/(3*m))*(eta+1))/x]
 def zero(x,y):return y[0]
 zero.terminal=True
 x=.0001
 sol=solve_ivp(ode,(x,50),[1-x*x/6,x**3/3-n*x**5/30,2*n*x**2/35],events=zero,rtol=1.e-10,atol=1.e-12,max_step=.015)
 assert sol.status==1
 eta=sol.y[2,-1]
 return (3-eta)/(2+eta)
def bound(a,k,t=T):
 q=(P/t)**2/a**3
 j=k*q/3.
 factor=.75*(2*np.pi*365.25/P)/a
 return dict(q=q,J2=j,db_max_per_year=factor*j,db_6_13y=factor*j*6.13,db_7y=factor*j*7,k_needed_099=(.99-.772)/(7*factor*q/3),k_needed_no_jan=(1.0436-.772)/(6.13*factor*q/3))
if __name__=='__main__':
 assert abs(love(0)-1.5)<1.e-7 and abs(love(1)-(15/np.pi**2-1))<1.e-7
 rows=[]
 for n in [0,1,1.5,2,3]:
  k=love(n)
  for a in [12.46,13.18,13.9,14.62,15.34]:
   rows.append(dict(n=n,a=a,love=k,**bound(a,k)))
 d=pd.DataFrame(rows)
 print(d.query('a==13.9 or n==1.5').round(6).to_string(index=False))
 assert abs(bound(A,love(1.5))['db_7y']-.072459)<1e-6
 curves=pd.read_csv(out/'joint-curves.csv')
 for year,u in curves.query("band == 'r10' and abs(minutes)<=65").groupby('year'):
  x=u.minutes.to_numpy()
  loss=np.clip((14-abs(x))/4,0,1)
  X=np.column_stack([np.ones(len(x)),x/65,-loss])
  ppm=np.linalg.lstsq(X,u.ppm.to_numpy(),rcond=None)[0][-1]
  print('After fitting both stars',year,'depth in ppm',ppm)
  assert round(ppm)=={2019:1773,2025:-140}[year]
 controls=pd.read_csv(out/'joint-controls.csv')
 for year,group in controls.groupby('year'):
  target=group[group.role=='r10'].iloc[0]
  stars=group[group.role=='outside ensemble']
  print(year,'shifted controls at least as strong',sum(stars.peak_over_scatter>=target.peak_over_scatter),'of',len(stars))
