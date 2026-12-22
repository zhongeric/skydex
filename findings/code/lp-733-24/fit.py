"""Re-fit LP 733-24 from the published transit and velocity tables, offline."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, brentq
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
REF = 2457936.875  # J2017.5, TCB
MJ = 1047.3486
STAR = 0.459
AU_DAY = 149597870.7 / 86400  # km/s
source = '3587227436617483648'


def table(filename):
    return pd.read_csv(HERE / filename, dtype={'source_id': str, 'transit_id': str},
                       float_precision='round_trip')


d, nss, v = [table(name) for name in ('astrometry.csv', 'astrometry_nss.csv', 'velocities.csv')]
for data, expect in [(d, (70, 617)), (nss, (61, 499))]:
    assert data.source_id.eq(source).all() and data.transit_id.is_unique
    assert (len(data), data.nccd.sum()) == expect
    assert np.allclose(data.raw_al_mas - data.color_bias_mas, data.al_mas)
assert len(v) == 36 and v.transit_id.is_unique
rt, rv, sig = (v[c].to_numpy() for c in ['bjd_tcb', 'rv_kms', 'sigma_kms'])


def design(a, scan=False):
    x = a.filter(regex='^design_').to_numpy()
    assert x.shape == (len(a), 5)
    if scan:
        psi = np.arctan2(a.east, a.north).to_numpy()
        x = np.column_stack([x] + [f(k*psi) for k in (3, 5) for f in (np.sin, np.cos)])
    return x


def anomaly(jd, period, dt, e):
    m = 2*np.pi*((jd-REF-dt)/period + .5) % (2*np.pi) - np.pi
    u = m + .8*e*np.sign(m)
    for _ in range(30):
        step = (m + e*np.sin(u)-u) / (1-e*np.cos(u))
        u += step
        if np.max(abs(step)) < 1.e-11:
            return u
    raise ArithmeticError('Kepler equation failed to converge')


def components(jd, p, dt, e, m, c, w, node):
    """Primary orbit in au (north and east) and km/s relative to gamma."""
    mass = m/MJ
    a = ((p/365.25)**2 * (STAR+mass))**(1/3)
    s = a*mass/(STAR+mass)
    u = anomaly(jd, p, dt, e)
    co, si, b = np.cos(u), np.sin(u), np.sqrt(1-e*e)
    xx = s*((co-e)*np.cos(w)-b*si*np.sin(w))
    yy = s*c*((co-e)*np.sin(w)+b*si*np.cos(w))
    k = 2*np.pi*AU_DAY/p*s*np.sqrt(1-c*c)/b
    vz = k*b*(-si*np.sin(w)+b*co*np.cos(w))/(1-e*co)
    return (xx*np.cos(node)-yy*np.sin(node), xx*np.sin(node)+yy*np.cos(node),
            vz, a, s, k)


def fit(correlated=False, fixed=None):
    """Local multistart profile for a single dark body, with a free AL jitter."""
    n = len(d)
    field, visit = d.field.to_numpy(), d.visit.to_numpy()
    cov = np.diag(d.sigma_mas.to_numpy()**2)
    if correlated:
        cov += (visit[:, None] == visit)*.035**2 + (field[:, None] == field)*.040**2
    diag, rot = np.linalg.eigh(cov)
    east, north = d.east.to_numpy(), d.north.to_numpy()
    times = np.r_[d.bjd_tcb, rt]
    x = design(d)
    y = d.al_mas.to_numpy()
    # Centre the large proper motion. The first four coefficients are refitted.
    y = y - x[:, :4] @ np.linalg.lstsq(x, y, rcond=None)[0][:4]
    centred = rot.T @ y
    basis = rot.T @ x

    def evaluate(u, sign, details=False):
        p, dt, w, node, c, z, j = u[:7]
        e, m = 1-np.exp(-z), fixed if fixed is not None else u[7]
        sky_n, sky_e, vel, a, s, k = components(times, p, dt, e, m, c, w, node)
        al = north*sky_n[:n] + east*sky_e[:n]
        h = basis.copy()
        h[:, 4] += rot.T @ al
        var = diag+j*j
        wt = 1/np.sqrt(var)
        theta = np.linalg.lstsq(h*wt[:, None], centred*wt, rcond=None)[0]
        da = (centred-h@theta)*wt
        dr = rv-sign*vel[n:]
        gamma = np.average(dr, weights=sig**-2)
        dr = (dr-gamma)/sig
        if not details:
            # The additive constant makes the log determinant a sum of squares.
            return np.r_[da, dr, np.sqrt(np.log(var/1.e-5))]
        return dict(p=p, e=e, dt=dt, w=w, node=node, cosi=c, sign=sign,
                    j=j, m=m, plx=theta[4], alpha=s*theta[4], K=k, gamma=gamma,
                    chiRV=dr@dr, dev=da@da+dr@dr+np.log(var).sum(),
                    orbit=theta[4]*al, measured=y-x@theta, q=a*(1-e))

    starts = [(1230,27,.8,.1,.35,.85), (1215,12,1.45,-.32,.15,4.8),
              (1300,-80,1.4,-.2,.18,5), (1280,90,1.45,-.3,.18,5),
              (1130,150,1.45,-.3,.18,5), (1050,20,1.4,-.35,.15,5),
              (1200,10,.25,.1,.3,.25)]
    fits = []
    for start in starts:
        lo, hi = [850,-300,-10,-10,-.999,.00001,.0001], [1700,300,10,10,.999,14,.25]
        u = [*start, .052]
        if fixed is None:
            u += [2.4 if u[2]<1 else 13.]
            lo += [.1]
            hi += [80.]
        elif fixed >= 5:
            u[2] = np.pi/2-1.5/fixed
        else:
            u[2:6] = [.8,.1,.35,.85]
        for sign in (1,-1):
            sol = least_squares(evaluate, u, args=(sign,), bounds=(lo,hi),
                                max_nfev=200, x_scale='jac', ftol=1.e-10)
            if sol.success:
                fits.append(evaluate(sol.x, sign, True))
    return min(fits, key=lambda x:x['dev'])


def alias_check():
    """Re-evaluate stored local solutions from both period windows."""
    tests = table('aliases.csv')
    for r in tests.itertuples():
        obs = d if r.data == 'AGIS' else nss
        sky_n, sky_e, vel, a, _, _ = components(
            np.r_[obs.bjd_tcb, rt], r.period, r.phase*r.period, r.e, r.m,
            np.cos(np.deg2rad(r.incl)), r.omega, r.node)
        assert a*(1-r.e) >= r.floor-1.e-6
        h = design(obs, True)
        h[:, 4] += obs.north*sky_n[:len(obs)] + obs.east*sky_e[:len(obs)]
        y = obs.al_mas.to_numpy()
        var = obs.sigma_mas.to_numpy()**2 + r.jitter**2
        w = 1/np.sqrt(var)
        t = np.linalg.lstsq(w[:,None]*h,w*y,rcond=None)[0]
        residual = rv-vel[len(obs):]
        dev = np.sum((y-h@t)**2/var + np.log(var))
        dev += np.sum(((residual-np.average(residual,weights=sig**-2))/sig)**2)
        assert abs(dev-r.nll2)<1.e-5
    alt = tests.pivot(index=['data','floor'], columns='short', values='nll2')
    print('Short minus long deviance with scan terms')
    print((alt[True]-alt[False]).round(3).to_string())


def controls():
    """Target-only visit sign flips on weighted five-parameter residuals."""
    s = np.hypot(d.sigma_mas.to_numpy(), .129)
    x = design(d)/s[:, None]
    q = np.linalg.qr(x)[0]
    y = d.al_mas.to_numpy()/s
    y -= q@(q.T@y)
    rng = np.random.default_rng(73324)
    vindex = d.visit.to_numpy()-1
    flips = rng.choice([-1,1], size=(vindex.max()+1,2000))
    z = np.column_stack([y,y[:,None]*flips[vindex]])
    z -= q@(q.T@z)
    z /= np.linalg.norm(z, axis=0)
    # Every 1/20 resolution element from 150 to 1900 days, including endpoints.
    t = d.bjd_tcb.to_numpy()-REF
    fs = np.linspace(1/1900,1/150,int(np.ceil(20*np.ptp(t)*(1/150-1/1900)))+1)
    angle = (2*np.pi*fs[:,None])*t
    xy = d[['north','east']].to_numpy()/s[:,None]
    h = np.concatenate([f(angle)[:,:,None]*xy for f in (np.sin,np.cos)],axis=2)
    h = np.linalg.qr(h-q@(q.T@h))[0].transpose(0,2,1)
    power = ((h@z)**2).sum(axis=1)
    peaks = power.max(axis=0)
    print('Circular grid peak (days, fractional gain), visit flips at least as strong / 2000:',
          round(1/fs[power[:,0].argmax()],2), round(peaks[0],5), sum(peaks[1:]>=peaks[0]))


def main():
    ext = json.loads((HERE/'openorbit.json').read_text())['record']
    assert ext['source_id'] == source
    mf = float(ext['mass_function_msun'])
    m = brentq(lambda m:m**3/(STAR+m)**2 - mf, .00001, .1)
    print('OpenOrbit period, equivalent dark mass (days, Jupiter masses):',
          ext['period_days'], round(m*MJ,3))
    # Reconstruct the published Section 6 selection, not a per-star planet flag.
    threshold = 13/MJ
    required = (threshold**3/mf)**0.5 - threshold
    distance = 1000/float(ext['parallax_corrected_mas'])
    print("OpenOrbit quality bits, pc, primary mass in solar masses required for 13 MJ:",
          ext['flag_bits'], round(distance,3), round(required,3))
    avg = np.average(rv,weights=sig**-2)
    chisq = np.sum(((rv-avg)/sig)**2)
    print('Constant velocity, chi2, df, p:',avg,chisq,len(rv)-1,chi2.sf(chisq,len(rv)-1))
    controls()
    alias_check()
    for correlated in (False,True):
        base = fit(correlated)
        for fixed in (None,2.38,13,20):
            o = base if fixed is None else fit(correlated,fixed)
            print('groups' if correlated else 'independent', 'fixed' if fixed else 'free',
                  'P %.3f m %.4f e %.5f a0 %.4f K %.2f m/s q %.4f RV chi2 %.3f delta %.4f'%(
                  o['p'],o['m'],o['e'],o['alpha'],1000*o['K'],o['q'],o['chiRV'],o['dev']-base['dev']))
            if fixed==13:
                gap = abs((rt-REF-o['dt']+.5*o['p'])%o['p']-.5*o['p']).min()
                print('Closest RV to periastron in days:',gap)


if __name__ == '__main__':
    main()
