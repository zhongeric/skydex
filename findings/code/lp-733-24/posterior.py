"""Replay the independent-error posterior for one dark companion at 850–1700 d."""
import numpy as np
from scipy.special import ndtri, ndtr, logsumexp
from scipy.stats import qmc
from fit import d, design, rt, rv, sig, REF, STAR, MJ, table

x = design(d)
north, east = d.north.to_numpy(), d.east.to_numpy()
y = d.al_mas.to_numpy()
init = np.linalg.lstsq(x, y, rcond=None)[0]
z = y - x @ init


def sample_mix(u, lo, hi, center, sd, share):
    """Return samples and densities for a truncated normal plus uniform proposal."""
    cdf0 = ndtr((lo-center)/sd)
    dcdf = ndtr((hi-center)/sd)-cdf0
    choose = u < share
    out = lo+(hi-lo)*(u-share)/(1-share)
    out[choose] = center+sd*ndtri(cdf0+dcdf*u[choose]/share)
    prop = (1-share)/(hi-lo)+share*np.exp(-.5*((out-center)/sd)**2)/(np.sqrt(2*np.pi)*sd*dcdf)
    return out, prop


def kepler(ts, p, e, phase):
    M = ((ts[None, :]-REF)/p[:, None]-phase[:, None]+.5)%1*2*np.pi-np.pi
    E = M+.85*np.sign(M)*e[:, None]
    for _ in range(12):
        step = (E-e[:, None]*np.sin(E)-M)/(1-e[:, None]*np.cos(E))
        E -= step
        if np.max(abs(step))<1.e-10:
            break
    assert np.max(np.abs(E-e[:, None]*np.sin(E)-M))<1.e-8
    return E


def draw(u):
    n = u.shape[1]
    lp, qp = sample_mix(u[0], np.log(850), np.log(1700), np.log(1230), .045, .8)
    p = np.exp(lp)
    le, qe = sample_mix(u[1], -7.2, 0, -.93, .65, .47)
    e = 1-np.exp(le)
    root = np.sqrt(1-e*e)
    ph, qph = sample_mix(u[2], -.5, .5, .033, .071, .8)
    lj, qj = sample_mix(u[3], np.log(.004), np.log(.2), np.log(.055), .24, .7)
    j = np.exp(lj)
    E = kepler(d.bjd_tcb.to_numpy(), p, e, ph)
    a = np.cos(E)-e[:, None]
    b = np.sin(E)*root[:, None]

    # Integrate the nine linear coefficients and draw from their conditional normal.
    W = 1/(d.sigma_mas.to_numpy()**2+j[:, None]**2)
    D = np.concatenate([np.broadcast_to(x, (n, *x.shape)), np.stack([north*a, east*a, north*b, east*b], axis=-1)], axis=2)
    A = D.transpose((0, 2, 1))*W[:, None, :]
    L = np.linalg.cholesky(A@D)
    B = np.linalg.solve(L.transpose(0, 2, 1), np.broadcast_to(np.eye(L.shape[-1]), L.shape))
    h = (B.transpose(0, 2, 1)@(A@z)[:, :, None])[:, :, 0]
    loglike = .5*(np.log(W).sum(axis=1)-(z*z*W).sum(axis=1)+(h*h).sum(axis=1))-np.log(L.diagonal(axis1=1, axis2=2)).sum(axis=1)
    beta = (B@(h+ndtri(u[4:4+D.shape[-1]]).T)[:, :, None])[:, :, 0]
    plx = init[4]+beta[:, 4]
    R = beta[:, -4:].reshape(n, 2, 2).transpose(0, 2, 1)
    vals, V = np.linalg.eigh(R.transpose(0, 2, 1)@R)
    alpha = np.sqrt(vals[:, 1])
    ci = np.clip(np.linalg.det(R)/alpha**2, -1, 1)
    si = np.sqrt(1-ci**2)
    star = STAR+.020*ndtri(u[-1])
    scale = (alpha/plx)/(p/365.25)**(2/3)
    m = scale*star**(2/3)
    for _ in range(8):
        m = scale*(star+m)**(2/3)
    M = MJ*m

    # Uniform e and phase, log-flat period, jitter and mass, isotropic orientation.
    # Change variables from the Thiele–Innes coefficients to orbital parameters.
    # |J| = alpha^3*(1-cos^2 i), d log M / d log alpha = (star+m)/(star+m/3).
    logw = loglike-np.log(qp*qph*qe*qj)+le-4*np.log(alpha)-np.log(si**2)+np.log((star+m)/(star+m/3))
    valid = (M >= .1) & (M < 80)
    logw[~valid] = -np.inf

    # Marginalize the two possible ascending nodes with equal prior weight.
    E = kepler(rt, p, e, ph)
    Z = V[:, :, 0]*alpha[:, None]*si[:, None]
    vel = (-Z[:, 0, None]*np.sin(E)+Z[:, 1, None]*root[:, None]*np.cos(E))/(1-e[:, None]*np.cos(E))
    vel *= (2*np.pi*149597870.7/(86400*p*plx))[:, None]

    def chi(q):
        Y = rv-q
        return np.sum(((Y-np.average(Y, axis=1, weights=sig**-2)[:, None])/sig)**2, axis=1)

    chp, chn = chi(vel), chi(-vel)
    delta = np.logaddexp(-chp/2, -chn/2)-np.log(2)

    return np.column_stack([p, M, logw, logw+delta])


def replicate(seed):
    g = qmc.Sobol(18, scramble=True, seed=seed)
    samples = np.vstack([draw(g.random(1024).T) for _ in range(256)])
    # Retain samples within 35 log units of either peak, as in the archived run.
    logs = samples[:, 2:]
    return samples[(logs > logs.max(axis=0)-35).any(axis=1)]


def main():
    p, mass, _, logw = np.vstack([replicate(s) for s in (334677, 334678)]).T
    weights = np.exp(logw-logsumexp(logw))
    ref = table('orbit_quantiles.csv')
    print('Effective sample size', round(1/(weights @ weights)))
    print('Quantiles', ref['quantile'].to_numpy())
    for name, label, values in [('p', 'Period (days)', p), ('m', 'Mass (Jupiter masses)', mass)]:
        order = np.argsort(values)
        w = weights[order]
        result = np.interp(ref['quantile'], np.cumsum(w)-.5*w, values[order])
        print(label, result)
        np.testing.assert_allclose(result, ref[name], rtol=1e-7)


if __name__ == '__main__':
    main()
