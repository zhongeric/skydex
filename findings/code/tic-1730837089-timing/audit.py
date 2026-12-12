"""Fit the selected frequency peak, read the original paired date draws and score the predictions."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

root = Path(__file__).resolve().parent
phot = pd.read_csv(root / 'photometry.csv')
periods = {}
for name, data in phot.groupby('survey'):
    days = data.bjd.to_numpy() - 2458500
    err = data.sigma.to_numpy()
    mag = data.m.to_numpy()

    def score(offset):
        ph = 2 * np.pi * (days / .134007 + days * offset * .001)
        design = np.column_stack([np.ones(len(days)), np.sin(ph), np.cos(ph)])
        coefs = np.linalg.lstsq(design / err[:, None], mag / err, rcond=None)[0]
        return np.sum(((design @ coefs - mag) / err)**2)

    grid = np.arange(-1.5, 1.501, .025)
    best = grid[np.argmin([score(a) for a in grid])]
    result = minimize_scalar(score, bounds=(best - .03, best + .03),
                             method='bounded', options={'xatol': 1e-10})
    periods[name] = 1 / (1 / .134007 + .001 * result.x)
    print(name, len(data), 'period in days', periods[name])

change = (periods['ZTF'] - periods['Gaia']) * 86400
assert abs(change - .3745353) < .0001
print('Difference per light cycle in seconds', change)
draws = pd.read_csv(root / 'draws.csv')
for gap, subset in draws.groupby('gap'):
    assert len(subset) == 2000
    interval = np.percentile(86400 * (subset.ZTF - subset.Gaia), [2.5, 97.5])
    print('Date group gap', gap, '95 percent interval in seconds', interval)

forecast = pd.read_csv(root / 'forecast.csv')
prior = forecast[forecast.hjd < 2458256.9163328297]
assert len(prior) == 27
for col in ['constant', 'curved']:
    residual = prior[col] - prior.G
    rms = np.std(residual)
    print(col, 'earlier Gaia RMS after a magnitude offset', rms, 'correlation', prior.G.corr(prior[col]))
    assert round(rms, 3) == {'constant': .163, 'curved': .064}[col]
