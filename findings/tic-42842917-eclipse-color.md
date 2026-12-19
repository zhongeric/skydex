---
id: tic-42842917-eclipse-color
name: "TIC 42842917"
short_description: "A faint second eclipse grows four times stronger relative to the first in infrared light"
claim: "Recovery of the known 2.09851-day eclipsing binary ASASSN-V J201034.80+361732.7. The secondary-to-primary flux-depth ratio rises from 0.128 ± 0.010 in ZTF g to 0.528 ± 0.051 in paired NEOWISE W1 and W2."
claim_type: recovery
kind: "Wavelength dependence of binary eclipse depths"
uat: ["Eclipsing binary stars", "Infrared photometry"]
moving: false
discoverer: "Eric Zhong (@zhongeric)"
discovered_date: "2026-12-17"
coords:
  ra_deg: 302.645004
  dec_deg: 36.292397
identifiers: ["TIC 42842917", "ASASSN-V J201034.80+361732.7", "ZTF J201034.80+361732.7", "Gaia DR3 2059173077407654656", "2MASS J20103480+3617326", "AllWISE J201034.78+361732.7", "KIC 438501"]
images:
  cutout: findings/assets/tic-42842917-eclipse-color/cutout.webp
  cutout_label: "Pan-STARRS1 r stack · north up, east left"
  fov_arcsec: 64
  scale_label: "64″ across"
summary_rows:
  - {label: "ZTF g", value: "0.128 ± 0.010", dim: "Depth ratio"}
  - {label: "TESS", value: "0.285 ± 0.003", dim: "Depth ratio"}
  - {label: "NEOWISE", value: "0.528 ± 0.051", dim: "249 paired exposures"}
viewer: data-plot
viewer_data:
  plot:
    mode: scatter
    x_label: "Approximate band wavelength (µm)"
    y_label: "Secondary / primary eclipse depth"
    x_log: true
    y_ref: 0
    series:
      - {label: "ZTF g, r", color: "#008682", points: [[0.48, 0.12812, 0.00997], [0.63, 0.24363, 0.01280]]}
      - {label: "TESS", color: "#4166bd", points: [[0.79, 0.28469, 0.00287]]}
      - {label: "PGIR J", color: "#a054a1", points: [[1.25, 0.47951, 0.08255]]}
      - {label: "NEOWISE W1, W2", color: "#db602f", points: [[3.4, 0.53245, 0.05382], [4.6, 0.52402, 0.08134]]}
reproduce:
  command: "python3 findings/code/tic-42842917-eclipse-color/analyze.py"
  data_inputs: "Derived light curves, TESS block sums, fixed templates and independent controls. See README.md for public archive identifiers and selections."
  files:
    - {path: findings/code/tic-42842917-eclipse-color/README.md, label: "Sources, selection, prior work and limits"}
    - {path: findings/code/tic-42842917-eclipse-color/analyze.py, label: "Offline fit and control tests"}
    - {path: findings/code/tic-42842917-eclipse-color/measurements.csv, label: "Six measured depth ratios and errors"}
    - {path: findings/code/tic-42842917-eclipse-color/profile.csv, label: "Two fixed eclipse profiles"}
    - {path: findings/code/tic-42842917-eclipse-color/photometry.csv, label: "ZTF and PGIR relative flux losses"}
    - {path: findings/code/tic-42842917-eclipse-color/tess.csv, label: "TESS sufficient statistics by time block"}
    - {path: findings/code/tic-42842917-eclipse-color/neowise.csv, label: "NEOWISE target and field photometry"}
    - {path: findings/code/tic-42842917-eclipse-color/stars.csv, label: "Comparison star identifiers"}
    - {path: findings/code/tic-42842917-eclipse-color/checks.csv, label: "Fixed-phase and shifted fits"}
    - {path: findings/code/tic-42842917-eclipse-color/events.csv, label: "SPHEREx wavelength-matched event depths"}
    - {path: findings/code/tic-42842917-eclipse-color/allphase.csv, label: "SPHEREx initial all-phase fits"}
    - {path: findings/code/tic-42842917-eclipse-color/injections.csv, label: "SPHEREx comparison star injections"}
credit:
  observed_by: "ZTF and IPAC, NASA TESS and MIT QLP, Palomar Gattini-IR, WISE and NEOWISE, SPHEREx, 2MASS, Pan-STARRS1 and STScI, ASAS-SN, ESA Gaia and DPAC."
  measured_by: "Survey teams for archival photometry. Eric Zhong for the cross-band reanalysis with Sophon, Droplet and OpenAI Codex."
  found_by: "ASAS-SN and AAVSO VSX already list the binary. Prior ZTF work by Chen et al. and Chan et al., Gaia DR3 eclipsing-binary catalog and Andrew Roberts' timing study. Eric Zhong reports the depth comparison."
data:
  survey: "ZTF, TESS, PGIR, NEOWISE, SPHEREx, Pan-STARRS1"
  release: "IRSA ZTF DR24 light curves, MAST QLP, PGIR DR1, NEOWISE Reactivation single exposures, SPHEREx public images, PS1 r stack"
  usage_rules: "Derived measurements and a display cutout from public releases. Retain survey and archive acknowledgments."
known_check:
  date: "2026-12-19"
  sources: ["ASAS-SN", "VSX 729933", "SIMBAD", "ZTF", "Gaia DR3 and DR4", "ALeRCE", "NED", "ExoFOP", "Zenodo", "DataCite", "arXiv", "OpenAlex", "SkyDex"]
  result: "Known EA binary with Gaia DR4 eclipse and orbital solutions. Roberts reported eight TESS timings in his parent sample. No corresponding SkyDex entry found by position or tested aliases. The SIMBAD identification and bibliography are from December 18. No discovery priority claimed."
reported_to: "not yet"
---

## Plain-language summary

Every 2.1 days the two stars in this system take turns blocking each other's light. In green light the shallower eclipse is only 13% as deep as the main eclipse, but in the mid-infrared it is about half as deep.

## Introduction

[ASAS-SN and VSX](https://www.aavso.org/vsx/index.php?view=detail.top&oid=729933), [ZTF](https://doi.org/10.3847/1538-4365/ab9cae) and [Gaia](https://ui.adsabs.harvard.edu/abs/2023A%26A...674A..16M/abstract) already identify this eclipsing binary. [Andrew Roberts](https://doi.org/10.5281/zenodo.25149326) tabulated eight eclipse timings, which motivated this comparison of the light lost in each eclipse.

## Methods

I fitted two fixed TESS eclipse profiles to the brightness measurements in each band, allowing separate depths, observing offsets and smooth changes with orbital phase. I estimated sampling errors by leaving out one time block or infrared observing season at a time. At the predicted phases the eclipses explained 66% and 49% of the remaining variance in W1 and W2, compared with at most 29% and 19% for nearby stars even after searching 200 phase shifts.

## Results

The primary eclipse removes roughly a quarter of the light across all six bands, while the secondary loss grows from 3.6% in green to 13% in the mid-infrared. The plot shows fits to each band’s full accepted sample. Restricting both NEOWISE bands to 249 shared exposures over 21 seasons gives a mean ratio of 0.528 ± 0.051 and a W2 minus W1 difference of −0.012 ± 0.076.

| Band | Secondary / primary depth |
|---|---:|
| ZTF g | 0.128 ± 0.010 |
| ZTF r | 0.244 ± 0.013 |
| TESS | 0.285 ± 0.003 |
| Palomar Gattini-IR J | 0.480 ± 0.083 |
| NEOWISE W1 | 0.532 ± 0.054 |
| NEOWISE W2 | 0.524 ± 0.081 |

## Discussion

A cooler star contributing more infrared light could explain this pattern, although blending and wavelength-dependent eclipse shapes limit the interpretation. SPHEREx sampled eight eclipse dates, but calibration choices changed the ratios substantially and one of twelve comparison stars reproduced the apparent excess in an injection test. Repeated simultaneous optical and infrared eclipse profiles with the nearby stars resolved would test the color contrast before inferring temperatures or interpreting apparent timing shifts.
