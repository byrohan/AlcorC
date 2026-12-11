# Follow-up data and computation

Run `python confirmation_check.py` from the repository root with the [existing dependencies](../requirements.txt). Use `--out PATH` for a separate run. The program checks input hashes, refits the two Gaia sources and the seven inner orbits, and writes its own tables and figure. It never reads the original results directories. The tests use temporary output folders with Python socket connections blocked.

The [six additional extracts](inputs.json) total about 0.5 MB. They were retrieved on December 11, 2026. The [original survey and model credits](../METHODS.md#credits-and-environment) and [Alcor A inputs](../orbit/README.md) apply as well. Measurements retain their archives’ terms. File hashes provide a record of the snapshot used here.

## Reference frames and field sample

I used [ESA Gaia Archive](https://gea.esac.esa.int/archive/) TAP for [reference stars](inputs/gaia_field.csv) and the larger [neighborhood](inputs/gaia_nearby.csv). Neither query reached its row cap.

```sql
SELECT TOP 900 source_id,ra,dec,parallax,parallax_error,pmra,pmdec,
       phot_g_mean_mag,ruwe,unreliable_astrometry
FROM gaiadr4.gaia_source
WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',201.3074,54.9878,0.15))
  AND phot_g_mean_mag<19.5

SELECT TOP 1600 source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,
       phot_g_mean_mag,radial_velocity,radial_velocity_error,visibility_periods_used
FROM gaiadr4.gaia_source
WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',201.3074,54.9878,12.0))
  AND parallax BETWEEN 33 AND 50 AND parallax_over_error>10
  AND unreliable_astrometry='false'
```

For the original field count I restricted the second table to parallax 38–43.5 mas and proper motion within a radius of 20 mas/yr of (+117, −20) mas/yr. I used spherical-cap area ratios. For the image calibration I used the first table with G > 10, RUWE < 1.4, reliable astrometry, complete motion and parallax, and both Alcor IDs removed.

The [UKIRT field](inputs/ukirt_field.csv) comes from UHSDR3 at the [WFCAM Science Archive](https://wsa.roe.ac.uk/). I removed the comment header and normalized CSV formatting. Every matching row is on detector extension 3. The archive returned 697 rows. I restricted calibration stars to class −1, aperture magnitude > 11.5 and ppErrBits = 0. These restrictions apply to reference stars only.

```sql
SELECT d.objID,d.multiframeID,d.filterID,d.extNum,d.ra,d.dec,d.aperMag3,
       d.aperMag3Err,d.class,d.ppErrBits
FROM uhsDetection AS d
WHERE d.multiframeID IN (13251488,11107736,8360775)
  AND d.ra BETWEEN 201.095 AND 201.52 AND d.dec BETWEEN 54.88 AND 55.115
  AND d.aperMag3 BETWEEN 10 AND 17.8
```

For [Pan-STARRS1](inputs/ps1_field.csv) I used the [MAST DR2 detection service](https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv). A 0.0008° search for object 173992013075297044 supplied 23 image IDs. I queried a 0.087° cone at (201.30792°, 54.996947°) with psfFlux.gt = 0.000055 and filterID.gte = 3. I retained the five stored columns on the 23 matching images, removed duplicate rows and matched C to the original detections by object ID and coordinates. The file contains 2,058 detections.

[Registration code](../alcor/registration.py) requires mutual nearest matches within 400 mas after linear propagation and annual parallax using Astropy’s built-in Earth ephemeris. The model is an unweighted affine fit in the local tangent plane, with one intercept and two slopes per coordinate. The comparison residual for each star is its residual divided by one minus its leverage, equivalent to an individual leave-one-out fit. I explicitly refit without each of the 38 repeated stars to evaluate errors in motion, parallax and displacement. All bands share the same motion in this approximation. Color terms, detector distortion beyond a plane and filter-dependent centroid shifts remain possible.

## Epoch measurements

I requested ECSV with release Gaia DR4 and data structure DATAMODEL_STANDARD from [Gaia DataLink](https://gea.esac.esa.int/data-server/). The two additional files are unchanged. The files’ headers contain units, data descriptions and release identifiers.

| ID | Product | Purpose |
| --- | --- | --- |
| 1565090003967879424 | [EPOCH_PARAMETERS_RVS_SINGLE](inputs/EPOCH_PARAMETERS_RVS_SINGLE.ecsv) | Test for a velocity slope in A |
| 1565090038328509696 | [EPOCH_SPECTRUM_XP](inputs/EPOCH_SPECTRUM_XP.ecsv) | Check consistency of C’s red spectra |

[Paired analysis](../alcor/paired.py) uses the two previously archived astrometric files. The seven fitted parameters in order are east and north offsets, east and north motions, parallax difference, then east and north accelerations. The linear model omits the final two. Per-sample errors are added in quadrature before the existing scatter and clipping fit. The bootstrap uses whole retained transits, seed 90 and fixed final weights. For the velocity comparison I fit an unweighted slope with its ordinary regression error and evaluated each A–B model at the velocity observation times. The two possible reflections through the sky plane reverse the predicted sign. The fixed-offset test uses the annual parallax factors at C’s direction for both objects across 33″ and the modeled position of A around the inner center of mass.

[Epoch spectrum and model checks](../alcor/crosschecks.py) omit two empty red spectra and one with masked samples. I interpolate the remaining complete spectra on pseudo-wavelength indices 4 through 53. For each group I subtract the median of indices 4–9 from the median spectrum and scale the result to unit median at 37–44. I compare these shapes by Pearson correlation and RMS difference. Sixty-five epochs have a matching astrometric scan angle, split by the sign of its sine. These spectra are in instrument coordinates. Classification uses [the original calibrated mean spectrum](../data/spectra.npz), the same S/N ≥ 15 template cut and 700–1000 nm span, with no mask or one 60 nm block omitted in each trial. The final block includes 1000 nm. The age test preserves the [original photometric approximations](../METHODS.md#classification-and-mass), including the use of MKO photometry with the older model passbands.
