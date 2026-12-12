"""Supplementary checks using exposure-integrated transits, local means and correlated noise."""
import numpy as np
import pandas as pd
from pathlib import Path
from numpy.polynomial.legendre import leggauss
from analyze import scaled, template
root = Path(__file__).resolve().parent

def transit(x, seconds, b, u, v):
    # Circular orbit following Ment et al. Integrate occulted stellar annuli
    # in stellar radius units and average 11 quadrature nodes per exposure.
    k, ar, period = 0.0436, 13.90, 1.2391481
    et, ew = leggauss(11)
    theta = 2*np.pi*(x[:, None]+seconds[:, None]*et/120)/(period*1440)
    z = np.hypot(ar*np.sin(theta), b*np.cos(theta))
    node, w = leggauss(120)
    lo = np.clip(z-k,0,1)
    hi = np.clip(z+k,0,1)
    half = (hi-lo)*.5
    r = lo[...,None]+half[...,None]*(1+node)
    mu = np.sqrt(np.maximum(0.,1-r*r))
    angle = 2*np.arccos(np.clip((r*r+z[...,None]**2-k**2)/(2*r*z[...,None]),-1.,1.))
    light = 1-u*(1-mu)-v*(1-mu)**2
    lost = (r*angle*light)@w*half
    return (lost@ew)*.5e6/(np.pi*(1-u/3-v/6))

def check(year):
    d = pd.read_csv(root/f'flux-{year}.csv').query("abs(minutes)<=65")
    seconds = pd.read_csv(root/f'times-{year}.csv').set_index("frame").loc[d.id].exp.to_numpy()
    x = d.minutes.to_numpy()
    y = scaled(d.star8.to_numpy()/d.ref8.to_numpy())
    X = np.c_[np.ones(len(x)),x/65]
    rows = []
    for center in [0,-17]:
        t = x-center
        parts = [(t>-40)&(t<-15),abs(t)<=10,(t>15)&(t<40)]
        means = [y[p].mean() for p in parts]
        tx = [x[p].mean() for p in parts]
        diff = np.interp(tx[1],tx[::2],means[::2])-means[1]
        print(year,"center",center,"local mean difference (ppm)",round(diff,1))
    for b in [.743,.772,.801,.90,.95,.98,1.00]:
        for u,v in [(0.,0.),(.1553,.4742),(.6,.2),(1.,0.)]:
            mid = transit(np.zeros(1),np.zeros(1),b,u,v)[0]
            model = transit(x,seconds,b,u,v)
            sample = np.c_[X,-model/mid]
            depth = np.linalg.lstsq(sample,y,rcond=None)[0][-1]
            response = np.linalg.lstsq(np.c_[X,-template(x)],-model,rcond=None)[0][-1]
            rows.append(dict(year=year,b=b,u=u,v=v,physical_peak=mid,
                predicted_trapezoid=response,measured_peak=depth))
    out = pd.DataFrame(rows)
    print(out.groupby('b')[['predicted_trapezoid','measured_peak']].agg(['min','max']).round(1))
    # Conservative sensitivity grid. Keep total scatter at the observed
    # line-only residual RMS. No claim that residuals follow these laws.
    scatter = np.std(y-X@np.linalg.lstsq(X,y,rcond=None)[0],ddof=2)
    grid = []
    for frac in [0,.25,.5,.75]:
        for tau in [3,8,15,30,60]:
            cov = scatter**2*((1-frac)*np.eye(len(x))+frac*np.exp(-abs(x[:,None]-x)/tau))
            for shift in [-3.3,0,3.3,-17]:
                cols = np.c_[X,-template(x-shift)]
                W = np.linalg.inv(cols.T@np.linalg.solve(cov,cols))
                fit = W@cols.T@np.linalg.solve(cov,y)
                sd = np.sqrt(W[-1,-1])
                grid.append(dict(year=year,frac=frac,tau=tau,minutes=shift,
                    depth=fit[-1],sd=sd,upper=fit[-1]+1.96*sd))
    tests = pd.DataFrame(grid)
    print(tests.groupby('minutes')[['depth','sd','upper']].agg(['min','max']).round(1))
    return out,tests

if __name__=='__main__':
    for name,data in zip(['geometry','correlated'],zip(*(check(year) for year in [2019,2025]))):
        pd.concat(data).to_csv(name+'.csv',index=False)
