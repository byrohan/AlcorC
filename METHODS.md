# Measurements and provenance

## What I used

I verified the local study against the [Wonder dev snapshot](https://github.com/byrohan/wonder/tree/a62a0602c06d2ab8a146c044bb69edf25cd93756/make-a-genuinely-novel-astronomical-discovery). All 60 tracked files in that folder matched their Git blob hashes. The larger survey cache was available locally and is excluded from Wonder’s Git history. The [source manifest](sources.json) records SHA-256 digests for the files used to build this snapshot. The [input manifest](inputs.json) covers the portable files shipped here. These checks establish which local files were used. They do not independently authenticate the survey archives.

[pack.py](pack.py) documents the extraction and the constants transcribed from Wonder. It is only needed to rebuild the input snapshot from a fully populated Wonder study directory. Ordinary reproduction starts at [reproduce.py](reproduce.py). It requires no Wonder checkout, network queries, live catalog credentials or original analysis outputs beyond the measurements included here.

| Data in this repository | Origin and treatment |
| --- | --- |
| dr4, links, dr3, simbad and bright CSV files | Wonder’s cached nearby census, DR3 neighbors and sources, SIMBAD cone results and bright-star sample. Source IDs remain exact integers or strings. Unused columns are dropped. Position and photometry columns are blank for census rows that fail the reliability cut. |
| astrometry.ecsv and photometry.ecsv | Gaia DataLink epoch products, unchanged except for filenames. |
| target.parquet, templates.parquet, types.csv, spectra.npz | Gaia DR4 XP coefficients and optical reference labels from the UltracoolSheet. Calibrated arrays were regenerated with GaiaXPy. |
| Three 2MASS FITS files, ps1_y.fits.gz | Original FITS data with lossless gzip compression. The y-band stack is used as a finder image. |
| Detections and 2MASS reject CSVs | Individual Pan-STARRS1 and UKIRT detections and the 2MASS reject cone from Wonder. |
| ancillary.json | Saved 2MASS zero points and calibrated centroids, SDSS position, Gaia temperature and pair metadata, reference-star motion, system assumptions and the previous field count. |
| photometric_sequence.csv.gz and model text files | Selected UltracoolSheet columns, BHAC15 2MASS, DUSTY00 and COND03 isochrones from Wonder. |

## How closely the results agree

| Measurement | Wonder | This run |
| --- | ---: | ---: |
| New DR4 parallaxes in the reliable sample | 111 | 111 identical IDs |
| Unmatched in SIMBAD | 3 | 3 identical IDs |
| Projected separation, au | 807.35 | 807.41 |
| Fitted parallax, mas | 40.6081 | 40.6081 |
| Scatter across transit bootstraps, mas | 0.2182 | 0.2182 |
| Ground motion east / north, mas per year | 115.10 / −15.16 | 115.10 / −15.16 |
| J / H / Ks, 2MASS | 13.944 / 13.199 / 12.790 | 13.944 / 13.199 / 12.790 |
| Interpolated spectral type | L1.76 | L1.76 |
| Model mass interval at 414 Myr, solar units | 0.049–0.063 | 0.049–0.063 |
| Thermal / uniform median transverse speed, km/s | 0.846 / 0.945 | 0.849 / 0.943 |

I used unrounded catalog coordinates and the candidate’s parallax for the projected separation. Using Alcor’s distance instead gives about 809 au. The random orbit samples differ because the new simulation draws in smaller batches and uses the recomputed separation. All 72 spectral reference IDs, optical types and predictions in the leave-one-out check agree with Wonder to numerical precision.

## Search

[search.py](alcor/search.py) reapplies parallax > 40 mas and parallax signal-to-noise > 8 to the already limited census. Only an explicit false value of the unreliable-astrometry flag passes. For every surviving DR4 source, any DR3 neighbor with a measured parallax rules it out. The saved DR3 source lookup covers every linked ID. The saved SIMBAD results use a 20″ cone at the position propagated to J2000. Equal-distance matches are kept together, including ν Oct and ν Oct b.

The **new ranking step** finds each remaining source’s nearest star with Gaia G < 7 and parallax > 8 mas using spherical coordinates. It never consults the pair table, known coordinates or target ID. The script then checks whether the selected IDs match the follow-up data. Gaia’s automated pairing is a cross-check on the same catalog. The source was known to the analysis author in advance, so this is a targeted reproduction. No new all-sky query, comprehensive literature review or priority search was performed.

## Astrometry

[astrometry.py](alcor/astrometry.py) fits the along-scan coordinate in milliarcseconds using the scan angle θ, years t since J2017.5, and along-scan parallax factor f.

```text
w = (Δα* + μα* t) sin θ + (Δδ + μδ t) cos θ + ϖ f
```

The asterisk denotes the factor cos δ in the east direction. Time includes the barycentric correction. I used a singular-value decomposition with per-measurement uncertainties, added 0.9675 mas of scatter in quadrature to reach unit reduced χ², and iterated a four-sigma cut to convergence. Of the 596 flagged usable CCD samples from 68 transits, one was clipped. The [scan table](results/scans.csv) retains that row and its flag. As in Wonder, 400 bootstrap draws resample entire transits from the pre-clipping sample at fixed jitter, with seed 1. They estimate sensitivity to within-transit correlations.

| Subset | Parallax in mas | Retained measurements |
| --- | ---: | ---: |
| Early half | 40.53 ± 0.26 | 297 |
| Late half | 40.81 ± 0.27 | 298 |
| Positive sine of scan angle | 40.63 ± 0.26 | 271 |
| Negative sine of scan angle | 40.61 ± 0.25 | 324 |

The catalog parallax and this fit use the same Gaia observations. Their agreement checks the fit. The G-band time series has 72 points with a robust scatter of 0.019 mag and a standard deviation of 0.039 mag.

## Archival images and positions

[infrared.py](alcor/infrared.py) predicts the April 1999 position and measures the original images. In J and H I mask the source and fit a cubic to each nearby detector column. For Ks I subtract the opposite side of Alcor’s halo after optimizing the rotation center, scale and offset. I use a three-pixel aperture and a sky annulus from six to ten pixels. As the field-star calibration catalog was absent, I reuse Wonder’s fitted zero points. The mirror-center starting coordinate is preserved under the name `wonder_mirror_seed_deg`. The [epoch check](orbit/README.md#coordinate-check) reports the effect of using the original Hipparcos position. The source location was guided by Gaia, so the image recovery is conditional on a predicted position.

[ground.py](alcor/ground.py) uses Wonder’s calibrated J/H centroids, the SDSS position and 20 of 23 Pan-STARRS1 detections after a three-sigma cut. A straight-line fit uses 350 mas for J/H, 150 mas for SDSS and the empirical Pan-STARRS1 scatter per axis. Gaia defines the coordinate origin but supplies no slope or parallax to this early fit. The two 2MASS centroids share a night, so formal errors may understate correlated systematics.

| Input | East in mas/yr | North in mas/yr |
| --- | ---: | ---: |
| Gaia epoch fit | 114.54 ± 0.10 | −11.59 ± 0.10 |
| 2MASS J/H, SDSS and Pan-STARRS1 | 115.10 ± 9.03 | −15.16 ± 8.97 |
| Same plus three 2MASS Ks reject positions | 119.72 ± 7.68 | −13.81 ± 7.64 |
| Early fit plus UKIRT | 118.23 ± 5.74 | +0.10 ± 5.73 |
| UKIRT without parallax correction | 113.34 ± 10.19 | −7.26 ± 10.19 |
| UKIRT corrected for Gaia parallax | 120.32 ± 10.19 | −11.95 ± 10.19 |

The UKIRT-only errors assume 60 mas per date. The combined fit uses 100 mas for UKIRT, and the reject-table sensitivity test uses 300 mas per position. All three UKIRT observations sit about 90–97 mas north of the fitted Gaia track, which includes the Earth’s barycentric motion. This shared offset may explain why the combined northward slope differs from Gaia by about two formal standard errors. The [positions file](results/positions.csv) reports both coordinates and residuals. The [local calibration test](confirmation/README.md) measures the offset from reference stars and recovers C’s motion independently of the Gaia fit for C.

## Classification and mass

[calibration.py](alcor/calibration.py) samples the red spectrum every 4 nm from 640 to 1040 nm. GaiaXPy may warn that the solution ID is missing. The call explicitly requests DR4. The target retains coefficient correlations. The light template cache omits them, so the calibration uses zero off-diagonal correlations for the templates. This affects their estimated noise and the validation weights.

[spectra.py](alcor/spectra.py) keeps 72 of 75 templates with median signal-to-noise ≥ 15 over 800–950 nm. I solve for a scale factor using target errors over 700–1000 nm. The best L2 and M templates score 71.76 and 401.17 across 76 sampled wavelengths. Allowing extinction up to 8 mag gives the M templates a best score of 398.90. A separate fit with a smooth additive background still favors L2. Adjacent wavelengths are correlated. Use the scores for ranking only. The interpolated subtype comes from a parabola through the best integer bin and both neighbors. The numeric convention in the CSVs assigns 10 to L0 and 12 to L2. Forty-two reference objects between M9 and L4 supply the local validation scatter.

[models.py](alcor/models.py) uses the Gaia ultracool-dwarf temperature of 2011 ± 87 K and absolute infrared magnitudes. It interpolates at fixed mass in log age, then inverts each observable separately. The reference age is 414 ± 23 Myr from Jones et al. (2015). The older grids use CIT magnitudes. Following Wonder, I compare MKO and 2MASS measurements directly against those grids, so filter differences add systematic uncertainty. The indicators have shared inputs. I report the envelope of their point estimates, without treating it as a confidence interval. The 0.072 solar-mass reference depends on composition and model assumptions.

## Association and binding

The [follow-up orbit check](orbit/README.md) adds measurements for A and B to examine the primary’s acceleration. The numbers below describe the initial reproduction using the Wonder cache alone.

[dynamics.py](alcor/dynamics.py) assumes 2.16 solar masses. I ran four million draws per eccentricity distribution, using a thermal distribution and a uniform distribution on [0, 0.95]. Semimajor axes were log-uniform between 100 and 100,000 au, mean anomalies uniform and orientations isotropic. I retained projected separations within 3% of the measurement. The median periods of 16,073 and 18,413 years are conditional model predictions. A simulation restricted to bound orbits cannot estimate the probability of binding.

The primary’s motion depends on the baseline. Relative to Tycho-2, Hipparcos and the Hipparcos-to-Gaia displacement, the candidate’s tangential speeds are 0.94, 0.84 and 1.35 km/s. The Gaia-only value of 2.29 km/s exceeds the projected escape ceiling. Motion within Alcor AB could affect the primary’s short-baseline measurement. A reliable systemic velocity and an independent radial velocity are needed.

Wonder counted nine nearby co-movers inside 10°. Reusing that count and excluding the primary gives about 6.65 × 10⁻⁶ expected neighbors at this radius under uniform surface density. The original cache lacked the full 38–43.5 mas control sample. A [follow-up query](confirmation/results/nearby_matches.csv) recovered the nine individual matches. The figure is a local area scaling, with no search-wide correction or posterior probability attached.

## Credits and environment

Original study and measurements by Rohan, [byrohan/wonder](https://github.com/byrohan/wonder/tree/a62a0602c06d2ab8a146c044bb69edf25cd93756/make-a-genuinely-novel-astronomical-discovery). This work uses data from the European Space Agency mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC). Funding for DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

Additional credits go to GaiaXPy, SIMBAD at CDS via the Harvard mirror, the UltracoolSheet team, 2MASS (University of Massachusetts and IPAC/Caltech, funded by NASA and NSF), SDSS DR17, Pan-STARRS1 DR2 via MAST, and the UKIRT Hemisphere Survey via the WFCAM Science Archive. Evolutionary models are from Chabrier et al. (2000), Baraffe et al. (2003) and Baraffe et al. (2015). Survey and model data retain their original terms.

Tested with Python 3.13.15, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, Astropy 8.0.3, Matplotlib 3.11.2, GaiaXPy 3.0.0 and PyArrow 26.0.1. The default test suite builds a fresh set of results in a temporary directory with Python socket connections blocked.
