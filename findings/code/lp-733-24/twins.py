"""LP 733-24 (Gaia DR4 3587227436617483648) near-equal pair diagnostics.

Run python twins.py with NumPy, pandas and SciPy installed. All inputs are read
relative to this file. The model takes the shape, orientation and phase of the
astrometry-only template and scales them to the relative orbit for a total mass
of 0.688 solar masses. Equal brightness and identical spectra are approximations
for predicting shapes. Equal mass and light fractions would cancel the
photocentre signal completely. Both checks use the same assumed geometry.

Data reduction before this replay (ESA Gaia / DPAC)
* af_target.csv gives h3 = abs(rfft(p)[3]) per AF2-9 CCD, where p is the
  unit-sum along-scan profile of a finite 18 by 12 window summed across scan.
  Require positive total flux and a peak at zero-based index 6 through 12.
  fov = (transit_id >> 15) & 1. The instrument key also includes focal-plane
  row, AF CCD number and exposure gate. af_controls.csv gives the number and
  median h3 of comparison CCDs for every key, including sparse groups. The
  24 comparison sources are listed below. Raw images, individual comparison
  profiles and the separate numerical image injection experiment are omitted.
* rvs_windows.csv retains the normalized flux and quoted pixel errors from
  Gaia epoch_spectrum_rvs at indices 779-867 inclusive. The wavelength grid
  is 846 + 0.025 * index nm. Pixel 823 (866.575 nm on this grid) samples the
  red Ca II triplet feature. median_error is the median finite error over
  all 961 pixels. scan_deg is the mean of finite epoch_astrometry scan angles
  after dropping the first entry, blank if unavailable. Join on transit_id.
* astrometry.csv and velocities.csv supply the crossing times in BJD TCB.
  astrometry_template.json supplies the photocentre coefficients in mas.
  These diagnostics use RVS times and line profiles, not the catalogue RVs.
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.fft import irfft, rfft, rfftfreq

HERE = Path(__file__).resolve().parent
MASS_SOLAR = 0.688
PIXEL_MAS = 58.925
DISPERSION = 0.145  # km/s per mas, both signs tested
CONTROL_IDS = (
    576218726601829376, 1016640817918422272, 1071851527289746176,
    2066768499405895296, 2296825055360848512, 2875557677861519744,
    2893677457691363584, 4142017673735064448, 4483986573318668928,
    4485035198170569856, 4624829103685457024, 4663226523630904064,
    4789443208593313280, 4796804060982392064, 4807816494568583680,
    4989114210959175808, 5079067147013772288, 5150342983988467968,
    5278882357204698624, 5550682078265062528, 5588141992752796800,
    6345136988052055552, 6371660537113102976, 6548405867341984000,
)


def read(name):
    return pd.read_csv(HERE / name, float_precision="round_trip")


def template(use_catalogue=False):
    if use_catalogue:
        # El-Badry et al. (2026), §2.5. Phase is 2*pi*Tp/P relative to J2017.5.
        r = json.loads((HERE / "openorbit.json").read_text())["record"]
        period, alpha = float(r["period_days"]), float(r["a0_mas"])
        coeff = [float(r[key+"_mas"]) for key in "ABFG"]
        tilt = np.deg2rad(float(r["inclination_deg"]))
        w = np.deg2rad(float(r["arg_periastron_deg"]))
        z = alpha*np.sin(tilt)*np.array([np.sin(w), np.cos(w)])
        matrix = np.array(coeff).reshape(2,2).T
        assert np.allclose(matrix.T@matrix + np.outer(z,z), alpha**2*np.eye(2), atol=1e-7)
        return dict(period_d=period, alpha_mas=alpha, plx_mas=float(r["parallax_corrected_mas"]),
                    tp=2457936.875+period*float(r["phi_peri_rad"])/(2*np.pi),
                    e=float(r["eccentricity"]), coeff=coeff, z_mas=z)
    return json.loads((HERE / "astrometry_template.json").read_text())


def semimajor(orbit):
    """Relative semimajor axis in mas from Kepler's third law."""
    return (MASS_SOLAR * (orbit["period_d"] / 365.25)**2)**(1/3) * orbit["plx_mas"]


def relative(t, catalogue=False):
    """Relative north and east coordinates (mas), one signed RV split (km/s)."""
    orbit = template(catalogue)
    p, e = orbit["period_d"], orbit["e"]
    scale = semimajor(orbit) / orbit["alpha_mas"]
    mean = ((t - orbit["tp"]) * (2*np.pi/p) + np.pi) % (2*np.pi) - np.pi
    u = mean + 0.85*e*np.sign(np.sin(mean))
    for _ in range(25):
        delta = (u - e*np.sin(u) - mean) / (1 - e*np.cos(u))
        u -= delta
        if np.max(np.abs(delta)) < 1e-12:
            break
    else:
        raise ArithmeticError("Kepler solver did not converge")
    rotation = np.array(orbit["coeff"][-4:]).reshape(2, 2).T
    beta = np.sqrt(1 - e**2)
    north, east = rotation @ np.array([np.cos(u)-e, beta*np.sin(u)])
    c, h = orbit["z_mas"]
    speed = 2*np.pi*149597870.7 / (p * 86400 * orbit["plx_mas"])
    dv = speed * (-c*np.sin(u) + h*beta*np.cos(u)) / (1-e*np.cos(u))
    return north*scale, east*scale, dv*scale


def ratios():
    """One mode-three ratio per CCD, NaN if the control group is too small."""
    target = read("af_target.csv")
    control = read("af_controls.csv")
    keys = ["fov", "row", "ccd", "gate"]
    ref = control[control["size"] >= 5]
    joined = target.merge(ref, on=keys, how="left", validate="many_to_one")
    return (joined.h3 / joined["median"]).set_axis(joined.transit_id)


def crossings(catalogue=False):
    """Return model separations in mas and observed ratios in astrometry order."""
    a = read("astrometry.csv")
    north, east, _ = relative(a.bjd_tcb.to_numpy(), catalogue)
    x = np.abs(north*a.north.to_numpy() + east*a.east.to_numpy())
    y = ratios().groupby(level=0).median().reindex(a.transit_id).to_numpy()
    ok = np.isfinite(y)
    return x[ok], y[ok]


def attenuation(x):
    """Third-mode response to two equal point sources with separation x in mas."""
    return np.abs(np.cos(3*np.pi*np.asarray(x) / (18*PIXEL_MAS)))


def splits(catalogue=False):
    """Predict both signed slitless splits. Missing directions remain NaN."""
    times = read("velocities.csv").set_index("transit_id", verify_integrity=True)
    spectra = read("rvs_windows.csv").set_index("transit_id", verify_integrity=True)
    spectra = spectra.loc[times.index]
    north, east, dv = relative(times.bjd_tcb.to_numpy(), catalogue)
    angle = np.radians(spectra.scan_deg.to_numpy())
    along = north*np.cos(angle) + east*np.sin(angle)
    return spectra.assign(along_mas=along, dv_kms=dv,
                          plus=dv+DISPERSION*along, minus=dv-DISPERSION*along)


def calcium(branch="plus", catalogue=False):
    """Predict the high-split stack from the low-split stack for one sign."""
    if branch not in ("plus", "minus"):
        raise ValueError("Use 'plus' or 'minus'")
    s = splits(catalogue)
    dist = np.abs(s[branch].to_numpy())
    low, high = dist < 5, dist >= 20  # NaNs fail both comparisons
    weights = s.median_error.to_numpy()**-2
    center = 823
    slots = np.arange(center-44, center+45)
    flux = s[[f"flux{i}" for i in slots]].to_numpy()
    error = s[[f"flux_error{i}" for i in slots]].to_numpy()
    step = 299792.458 * 0.025 / (846 + 0.025*center)
    n = len(slots)
    frequency = np.pi*rfftfreq(n) / step

    def stack(mask):
        w = weights[mask] / weights[mask].sum()
        response = w @ np.cos(dist[mask, None]*frequency)
        return w @ flux[mask], np.sqrt(w**2 @ error[mask]**2), response

    lo, lo_err, lo_response = stack(low)
    hi, hi_err, hi_response = stack(high)
    # Shifting identical components by +/- half the split multiplies each
    # Fourier mode by a cosine. Their ratio maps the low stack to the high one.
    # Propagate independent formal errors through that linear map. The finite
    # FFT window is periodic, so interpret the central line, not its edges.
    transfer = (hi_response / lo_response)[:, None]
    kernel = irfft(rfft(np.eye(n), axis=0)*transfer, n=n, axis=0)
    expected = kernel @ lo
    expected_err = np.sqrt(kernel**2 @ lo_err**2)
    # A parabolic estimate sets the displayed velocity zero only.
    left, mid, right = flux[:, 43:46].mean(axis=0)
    velocity = (slots-center-0.5*(left-right)/(left-2*mid+right))*step
    table = pd.DataFrame(dict(velocity_kms=velocity, low=lo, low_err=lo_err,
                              high=hi, high_err=hi_err, twin=expected,
                              twin_err=expected_err))
    table.attrs.update(usable=int(np.isfinite(dist).sum()),
                       n_low=int(low.sum()), n_high=int(high.sum()))
    return table


def main(catalogue=False):
    orbit = template(catalogue)
    a = semimajor(orbit)
    print("Relative semimajor axis (mas)", a, "Required |B-beta|", orbit["alpha_mas"]/a)
    ratio = ratios()
    print("Control stars", len(CONTROL_IDS), "control CCDs", read("af_controls.csv")["size"].sum())
    print("Target CCDs", len(ratio), "matched", ratio.count())
    x, y = crossings(catalogue)
    cut = x > 70
    print("Crossings", len(x), "above 70 mas", cut.sum())
    print("Median amplitude above 70 mas, observed", np.median(y[cut]),
          "equal-light prediction", np.median(attenuation(x[cut])))
    for branch in ("plus", "minus"):
        table = calcium(branch, catalogue)
        print("RVS sign", branch, table.attrs)
        for key in ("low", "high", "twin"):
            print(" ", key, "pixel 823", table[key].iloc[44], "+/-", table[key+"_err"].iloc[44])


if __name__ == "__main__":
    for name in ("Local", "OpenOrbit"):
        print(name)
        main(name == "OpenOrbit")
