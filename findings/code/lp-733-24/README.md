# LP 733-24 • Can two similar stars explain the OpenOrbit signal?

[Research note (PDF)](research-note.pdf) · Eric Zhong · 22 December 2026

## Prior work and scope

[El-Badry et al. (2026)](https://arxiv.org/abs/2612.30798v1) published the 1,287-day orbit, the 56.14-day competing period and the mass function. Their [Section 6](https://arxiv.org/pdf/2612.30798v1#page=20) assumes negligible companion light and estimates each host mass from a 3 Gyr solar-metallicity MIST main sequence. [Figure 14](https://arxiv.org/pdf/2612.30798v1#page=22) shows 2,125 systems with implied masses below 13 Jupiter masses. It estimates how often nearly equal stars may mimic low masses across a population.

LP 733-24 very likely falls in that group. It passes the published distance and quality cuts (28.6 pc and zero quality bits). For the catalog mass function, reaching 13 Jupiter masses would require a primary of 6.74 solar masses, inconsistent with this dwarf. The public row gives neither an individual planet label nor the stellar mass assigned in that population analysis. Our conversion using a TIC primary mass of 0.459 solar masses gives 2.17 Jupiter masses. Our joint reanalysis yields 2.36 under the same assumptions. An orbit with a different mass function can fit a heavier companion.

**The contribution here is testing a specific false positive for this star.** A luminous pair could keep the photocenter near the center of mass, but it should broaden images and spectra at predictable times. We project both the published orbit and a separate fit to the same Gaia release onto the actual scans. Related work includes [Bashi et al. on orbit-guided Gaia spectroscopy](https://arxiv.org/abs/2612.02782). The tests do not establish a planet or priority for a technique.

## Reading the profile measurements

For the published geometry, the median relative amplitude is 0.993 where the twin prediction is 0.685. At the central calcium pixel (866.575 nm), a larger normalized flux indicates a shallower absorption line. The predicted high-separation line profile comes from the low-separation stack. We select both groups by predicted splitting, without reference to measured line depth.

| OpenOrbit sign | Spectra below 5 km/s | Spectra at least 20 km/s | Core flux at low split | Measured at high split | Predicted at high split |
|---|---:|---:|---:|---:|---:|
| Plus | 10 | 10 | 0.521 | 0.516 ± 0.017 | 0.634 ± 0.012 |
| Minus | 12 | 9 | 0.520 | 0.535 ± 0.018 | 0.634 ± 0.013 |

Three spectra appear in both high-separation groups. For each sign the two geometries pick identical high-separation spectra. These comparisons share data, and the flux uncertainties cover formal pixel noise only. The predictions assume identical spectra and near-equal light. A result for this pair cannot exclude every possible blend.

## Offline replay

From this directory, use Python 3 with NumPy, SciPy, pandas and Matplotlib. The analysis was checked with NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 and Matplotlib 3.10.8. A single BLAS thread reduces overhead on these small matrices.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -B fit.py
python3 -B twins.py
python3 -B profile_audit.py
python3 -B posterior.py
python3 -B plate.py test.png
python3 -B plate.py profiles.pdf
```

The first two scripts reproduce the main measurements from compact tables without network access. The third checks which spectra overlap and recomputes the measured line cores. The fourth checks conditional period and mass quantiles. The last two commands redraw the Skydex and research note figures. Raw detector windows, the survey selection, numerical image injections, drift comparisons, two-companion integrations and observing simulations are outside this compact replay. The PDF documents these additional tests.

## Source and timing

* Search [ESA Gaia DR4](https://gea.esac.esa.int/archive/) and [DataLink](https://www.cosmos.esa.int/web/gaia-users/archive/datalink-products) for source **3587227436617483648**, epoch astrometry, NSS acceleration selection, epoch images, RVS single-source velocities and epoch spectra. Treat all IDs as 64-bit integers or strings. The reference epoch is J2017.5 (JD 2457936.875). All orbital times are BJD in TCB. The star moves 0.73 arcsec per year. The 2MASS field at J2000 and Gaia’s catalog coordinates refer to different epochs.
* [OpenOrbit v2.4](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3), complete flagged table, first extension, row 1,760,942 counting from one. The record in `openorbit.json` includes the source ID, adjacent IDs, row checksum, mass function and fitted elements. Gaia BH1 serves as an identification control. The catalog reports a 56.14-day runner-up. Its fit uses 67 epochs and a scan template. Its ranking statistic is specific to that procedure.
* [TIC v8.2](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=IV/39/tic82) 144167994 gives 0.459 ± 0.020 solar masses assuming one visible star. The two conditional mass estimates use the same primary mass. For the [catalog](https://arxiv.org/abs/2612.30798v1) mass function, solve M₂³/(M₁ + M₂)² = 4.19656 × 10⁻⁸ solar masses. The result, 2.17 Jupiter masses, is our conversion.

## Tests and limits

| Test | Inputs and checks |
|---|---|
| Joint orbit | `astrometry.csv` averages 617 AGIS-accepted CCD samples within each of 70 crossings with inverse variance weights. Subtract the [Ghavami correction](https://doi.org/10.5281/zenodo.25138179) (Eq. 1 and Table 2) from the raw coordinate. The last five columns include the perspective correction. `velocities.csv` has 36 Gaia velocities in km/s with times JD 2455197.5 + obs_time_rv. The fit compares both nodes. |
| Time structure | A target-only circular search over 150–1,900 days, with 0.129 mas extra noise, reduces weighted χ² by 73%. None of 2,000 whole-visit residual sign flips did as well. Gaps longer than one day separate 30 visits. This post-selection check assumes symmetric errors and cannot estimate a survey-wide false alarm rate. The initial screen examined 120 stars. |
| Short alias | `astrometry_nss.csv` averages 499 samples in 61 crossings. The nine absent crossings cluster in three early visits. The code recomputes likelihoods at stored optima in `aliases.csv`, including third and fifth scan harmonics. At minimum periastron 0.003 au the short minus long deviance changes from +25.08 to −3.04 when using this mask. See [Ramirez Delgado et al.](https://arxiv.org/abs/2612.27324). |
| Heavy alternative | The 13-Jupiter-mass fit reaches e = 0.9928. The nearest measured velocity lies 26.74 days from periastron. The likelihood penalty falls from 2.97 to 0.05 with imposed 0.035 mas visit and 0.040 mas field offsets. The latter covariance gives a worse overall fit. Neither penalty is a probability. |
| Posterior | `orbit_quantiles.csv` records the fit conditional on the long period, one dark object, free jitter and independent Gaussian measurement errors. Table 2 specifies the priors. The 95% mass interval of 1.85–3.89 Jupiter masses excludes uncertainty over alternative models. |
| Image test | `af_target.csv` and `af_controls.csv` give detector amplitudes and control group medians. See `twins.py` for all 24 source IDs and filters. For projected spacing s in mas, an equal-light pair attenuates mode three by the absolute cosine of 3πs/(18 × 58.925). We use medians per crossing. |
| Calcium test | `rvs_windows.csv` retains normalized flux and formal errors for 89 pixels per spectrum. For 32 scans with directions, shift a stack with predicted separation below 5 km/s to predict one with separation at least 20 km/s. The two signs allow for slitless dispersion. The figure shows the plus sign with the OpenOrbit geometry. Both tests also run on `astrometry_template.json`, the local astrometry-only fit. |

The two profile tests share assumptions. They cannot be multiplied as independent probabilities. The total binary mass of 0.688 solar masses describes an illustrative pair of similar stars. An exactly equal mass fraction and light fraction would erase the astrometric orbit. Neither test rules out an arbitrary blend or hierarchical system. A spectroscopic test should check line shape, activity and velocity coherence on both candidate timescales.

## Credits

This work has made use of data from the [European Space Agency mission Gaia](https://www.cosmos.esa.int/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium) (DPAC). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

[Field image via CDS HiPS](https://alasky.cds.unistra.fr/hips-image-services/hips2fits?hips=CDS%2FP%2F2MASS%2Fcolor&width=512&height=512&fov=0.075&projection=TAN&coordsys=icrs&ra=177.08084461606&dec=-11.28731106536&format=jpg). This publication makes use of data products from the Two Micron All Sky Survey, which is a joint project of the University of Massachusetts and the Infrared Processing and Analysis Center/California Institute of Technology, funded by the National Aeronautics and Space Administration and the National Science Foundation.
