# Does Alcor C move as a separate source?

**Yes, the infrared observations strongly favor a separate moving source.** Between January 2015 and May 2023, UKIRT measured a shift of **0.919 arcseconds**. The difference from the shift predicted by Gaia for C was **0.022″**. A feature at a fixed sky offset from Alcor A would have missed by **0.170–0.182″**. The data still allow both a bound companion and an unbound object moving with the same stellar group.

![UKIRT position errors before and after local calibration and comparison of the eight-year displacement to C, control stars and a feature fixed to A](results/ukirt.png)

*The left panel compares individual positions to a fit from Gaia alone. The right panel compares the change between the first and last visits, which removes any constant offset. The gray points show how well the same procedure predicts other stars. A milliarcsecond (mas) is 0.001″.*

[Run the analysis](../confirmation_check.py) · [Numerical results](results/checks.json) · [Data sources](SOURCES.md) · [Earlier orbit analysis](../orbit/README.md)

## A test with C left out of the calibration

The three UKIRT detections were already in Rohan’s Wonder analysis. All three were about 0.1″ north of the track derived from C’s Gaia measurements. To test whether that discrepancy was specific to C, I retrieved neighboring detections on **the same exposures and detector** and matched them to stars in Gaia DR4. I excluded Alcor A and C from the reference stars and excluded the candidate detections from the matching.

For each exposure I predicted where the reference stars would appear using their own positions, proper motions and annual parallaxes. I fit an offset and two spatial gradients in each coordinate to the differences between UKIRT and those predictions. This gives a local correction at C without fitting C’s residual. I also predicted each reference star in turn after removing it from the fit.

| UKIRT date and band | Reference stars | Original error | Corrected error | Median error for held-out stars |
| --- | ---: | ---: | ---: | ---: |
| Jan 18, 2015 · J | 44 | 92.6 mas | **12.9 mas** | 21.6 mas |
| Jun 16, 2019 · K | 41 | 102.4 mas | **17.0 mas** | 36.0 mas |
| May 15, 2023 · H | 44 | 100.4 mas | **13.0 mas** | 26.2 mas |

The 2023 position falls more than three years beyond the Gaia observations used in the fit. Restricting the reference stars to 200″ or 300″ around C kept all six resulting errors below 15 mas. When I ranked all 157, 294 and 246 returned detections on the respective frames, the original candidate was closest every time. The next closest detections were 10.09″, 6.74″ and 3.87″ away within the queried magnitude range. This was a targeted recovery of a known candidate.

**C’s proper motion can be recovered from UKIRT.** With C’s own Gaia motion and distance left free, the three corrected positions give **+115.0 east and −11.1 north** in mas/yr. Gaia’s catalog gives +114.6 and −11.6. UKIRT recorded a displacement of +916.9 mas east and −64.7 mas north in 8.32 years. Fitting a straight line while omitting annual parallax gives +110.1 and −7.8 mas/yr.

Six coordinates constrain five parameters, leaving only one degree of freedom. The UKIRT-only parallax is 28.8 mas. Among 38 field stars observed at all three dates, the central 68% of errors spanned −29 to +20 mas in parallax and roughly −3 to +4 mas/yr in each component of motion. These are empirical comparison scales. The stars differ in brightness and proximity to glare. UKIRT supplies independent images but shares Gaia’s reference frame. **It does not resolve the line-of-sight separation.**

[Positions and corrections](results/registration.csv) · [Reference matches](results/controls.csv) · [Repeatability](results/ukirt_repeatability.csv)

## Could the source be an artifact of Alcor A?

I anchored both proposed tracks to the corrected January 2015 detection and compared only subsequent displacements. One prediction follows C’s Gaia fit. The other follows A’s motion, annual parallax and motion around the inner A–B center of mass. I used all seven [inner-orbit fits](../orbit/README.md), which were estimated without C.

| Error in predicted shift from 2015 | June 2019 | May 2023 |
| --- | ---: | ---: |
| C’s Gaia track | 24 mas | **22 mas** |
| Feature fixed relative to A | 81 mas | **170–182 mas** |

The median eight-year displacement error of the 38 held-out stars was 17.5 mas. The largest was 60.4 mas. A stationary background source would miss by 919 mas. The test disfavors a feature fixed to A in sky coordinates. Filter-dependent glare and detector artifacts can change position and are harder to exclude. The 2015 detection has a nonstellar morphology flag and all three have a nonzero archive warning. I kept them visible in the [input table](../data/uhs_detections.csv).

I repeated the calibration on 23 Pan-STARRS1 images. C’s median residual was **123 mas**. Median northward errors were −151 mas in i, −23 mas in z and −89 mas in y. Those offsets depend on filter, observation date or both. I kept the Pan-STARRS points out of the UKIRT precision test.

## What this changes about the orbit

**C appears to be moving outward on the sky relative to the A–B center of mass.** Across the seven fits, the projected separation is increasing by **7.1–9.7 mas/yr** (0.83–1.13 km/s). This direction constrains the orbit in addition to the earlier speed test. A bound eccentric orbit can have increasing projected separation. The direction alone cannot tell us whether the true three-dimensional separation is increasing.

I tested circular motion at every possible depth. For projected separation R, projected speed V, outward sky component U and depth z, circular motion requires position perpendicular to velocity. The line-of-sight velocity must therefore equal −RU/z. Writing q = (z/R)², the required total mass is

```text
M(q) = R sqrt(1 + q) (V² + U²/q) / G
q at minimum = [U² + sqrt(U⁴ + 8 V² U²)] / (2 V²)
```

The minimum ranges from **2.21 to 3.49 solar masses** at the central fitted velocities. The reference mass is 2.16 solar masses. These fits lean toward an eccentric orbit if bound. The lowest result is only about 3% above the assumed mass, the historical images of B disagree, and these calculations omit a full uncertainty distribution. A circular orbit remains possible within uncertainties.

**Gaia observations taken seconds apart.** I matched 511 pairs of measurements across 59 transits using the same detector strip and a four-second window. The largest time difference was 2.78 seconds. After correcting the small difference in scan projections (at most 0.0044 mas), I fit C minus A, allowing acceleration. Resampling whole transits 1,000 times gives a parallax difference of **+0.265 ± 0.254 mas**, about one standard error from zero. Without acceleration the result is +0.058 ± 0.329 mas. The relative acceleration of (+0.45 ± 0.21, +1.45 ± 0.23) mas/yr² is consistent with A’s previously measured acceleration in the opposite direction. This is a different analysis of the same Gaia data. C’s own orbital curvature remains undetected.

**Radial velocities.** For A, 49 valid Gaia velocities span 2014–2019. A linear fit gives +0.059 ± 0.121 km/s per year. Restricting the fit to 45 measurements with zero outlier status gives −0.008 ± 0.124. The models predict absolute slopes of 0.096–0.167 over those dates. Scatter in A’s velocities leaves the orientation of the inner orbit unresolved. C still lacks a measured radial velocity. An accurate velocity relative to the center of mass of A and B could rule out binding if it exceeds the [escape limit](../orbit/results/rv_limits.csv). Even a small difference would leave the depth unknown.

[Orbit geometry and fixed-offset residuals](results/geometry.csv) · [Paired measurements](results/paired_scans.csv)

## Is this an unusual neighbor?

I retrieved individual Gaia rows for a wider patch of sky and reapplied [Wonder’s selection](https://github.com/byrohan/wonder/blob/a62a0602c06d2ab8a146c044bb69edf25cd93756/make-a-genuinely-novel-astronomical-discovery/src/characterise_alcor_c.py#L136-L144). Of 85 stars in the initial extract, **nine** pass the original cuts inside 10°. Four are Alcor A, C and the two bright Mizar entries. The nearest of the other five is **2.855° away**, about 313 times C’s angular separation from A.

The [nine rows](results/nearby_matches.csv) reproduce the original count. A uniform-density calculation excluding A gives 6.67 × 10⁻⁶ expected matches inside 32.83″. Excluding all four related entries gives 4.17 × 10⁻⁶. Varying the counting radius from 5° to 12° gives 2.90–4.17 × 10⁻⁶ when excluding all four. These are expected counts around one specified position. They ignore clustering, survey completeness near bright stars, selection of this particular pair after a search, and the possibility of unbound members of the same moving group. They cannot give the probability that C is bound.

## Does the brown-dwarf classification hold up?

- **Repeated Gaia spectra.** Of 72 epoch records, 69 have complete, unmasked red spectra. The brightest has about 81 times the median integrated signal, so individual observations are vulnerable to contamination. Median spectra grouped by early versus late observation, opposite scan directions or lower versus higher total signal have shape correlations of 0.998, 0.998 and 0.998 after rounding. The differences are 2.2–2.8% of the normalized plateau in RMS. This tests the persistence of the broad shape. A common contaminant could persist across groups. [Epoch statistics](results/rp_epochs.csv) · [Stacked spectra](results/rp_stacks.csv)
- **Template sensitivity.** I refit the calibrated mean spectrum after removing the best 0, 1, 3 or 5 reference matches and masking each of five wavelength intervals in turn. [Of 24 fits](results/spectrum_tests.csv), 22 favored **L2** and two favored **L1.5**. These fits reuse the same spectrum. The best M-dwarf mismatch score was at least 2.87 times the winning score in every fit. These ratios are descriptive because adjacent samples are correlated.
- **Age sensitivity.** [Sheffler et al. (2026)](https://arxiv.org/abs/2601.08985) estimate 418 +32/−34 million years for the dominant Ursa Major population using lithium, rotation and variability. Applying that age gives **51.3–66.2 Jupiter masses** across the [three model grids and measurements](results/age_test.csv). At 384 and 450 million years the combined envelope expands to **49.8–67.9 Jupiter masses**. This assumes a single object that shares the group age. C has no direct age or dynamical mass here. The numerical envelope covers the choices tested, without a full treatment of model, photometry or membership uncertainty.

The strongest additional evidence is the infrared motion. The source is a credible early-L companion candidate. Its status as a gravitationally bound member of the system remains open.
