# Is Alcor C bound to Alcor?

**The motion is consistent with a bound companion. Two missing measurements prevent a verdict.** I find a relative speed across the sky of **1.04–1.26 km/s** after accounting for the motion of Alcor A around its inner companion B. The maximum escape speed at the observed separation is **2.18 km/s**. C could still be moving too quickly along the line of sight or lying too far in front of or behind the inner pair.

![Direct and corrected transverse speeds, with the radial velocity differences and distances that would permit binding](results/binding.png)

*The seven fits test different ways of using the measurements of A and B. Colors show which combinations of depth and speed permit negative two-body energy at the assumed mass. Neither axis on the right is measured for C. The area of a region conveys no probability.*

[Run the analysis](../orbit_check.py) · [Fit results](results/binding.json) · [Sensitivity table](results/sensitivity.csv) · [Radial speed limits](results/rv_limits.csv)

## Why the direct comparison gave 2.29 km/s

A moves around the A–B center of mass. Comparing C to A alone includes this extra velocity. That matters because even a small shift in the reference motion can move the result across the escape threshold.

I checked the new Gaia measurements of A for curvature. I also fit C with the same method as a control. Each fit uses the actual times, scan directions and parallax factors. The seven-parameter model adds accelerations east and north to the original position, proper motion and parallax fit. Errors below are the scatter from 1,000 bootstrap samples of whole transits after clipping.

| Quantity | Alcor A | Candidate C |
| --- | ---: | ---: |
| Input CCD measurements | 720 | 596 |
| Retained measurements / transits | 716 / 82 | 595 / 68 |
| East acceleration, mas/yr² | −0.506 ± 0.041 | +0.003 ± 0.179 |
| North acceleration, mas/yr² | −1.153 ± 0.045 | +0.150 ± 0.185 |
| Held-out median absolute error, straight motion with parallax | 0.669 mas | 1.807 mas |
| Held-out median absolute error, adding acceleration | 0.376 mas | 1.770 mas |

Holding out complete transits in five folds reduces the median prediction error for A by **44%**. Both scan directions show the acceleration. Adding a cubic term gives (−0.520, −1.167) mas/yr² for A. The [Hipparcos–Gaia Catalog of Accelerations](https://arxiv.org/abs/2105.11662) also flags a large change in A’s motion. The [row for HIP 65477](inputs/hgca.txt) gives χ² = 1,366 for two degrees of freedom under a constant-motion model. The catalog shares Gaia observations with this fit.

The acceleration of A is much too large to attribute to C. Even the maximum **relative** acceleration of a 2.16-solar-mass pair 807 au apart is about 0.0053 mas/yr². That is also below the sensitivity of the C data. **No curvature of C’s own orbit has been detected here.**

## How I estimated the motion of the inner pair

I fit A and B before comparing their center of mass to C. The fit has no constraint on whether C is bound.

1. I integrated the relative two-body motion of B around A forward and backward from 2009.2047. The eight free parameters are the three position and three velocity components at that date, and the two masses. I used mass constraints of 1.82 ± 0.08 and 0.30 ± 0.05 solar masses, centered on the estimates in Wonder’s saved Multiple Star Catalog. The widths are modeling assumptions.
2. For each trial I projected A’s reflex displacement onto Gaia’s actual scan directions and applied the same weighted fit as for the measured data. Subtracting this predicted contribution from the fitted position and velocity gives the A–B center of mass. I approximated the optical center of light as A and treated the center-of-mass motion as linear over this interval.
3. I compared the model with the Hipparcos position at 1991.25, the cross-calibrated Hipparcos proper motions at their individual effective epochs, the fitted Gaia acceleration, and three direct imaging measurements of B relative to A. The baseline position error scale is 0.06 mas/yr times 26.25 years. The acceleration error scale is 0.05 mas/yr² per coordinate. These allowances approximate calibration and modeling errors. Hipparcos motion is treated as instantaneous at its effective epochs. A full joint covariance and a fit to the individual Hipparcos scans would refine this approximation.
4. I used four initial conditions for the unknown depth and speed of B in each case and retained the lowest-scoring converged bound **inner** orbit. I used Gaia’s catalog parallax for A to scale the inner dynamics. For the outer comparison I used C’s catalog proper motion and distance, the modeled A–B center position, and the same 2.16 solar masses as the original reproduction. The center shift moves the projected separation from about 807 to 809 au. Replacing the fixed outer mass with each fitted A+B mass plus 0.057 solar masses for C leaves the qualitative result unchanged.

### The imaging data disagree

I used the 2007 MMT separation and position angle from [Mamajek et al., Table 2](https://arxiv.org/pdf/0911.5028#page=3) and both 2009 Project 1640 positions from [Zimmerman et al., Table 3](https://iopscience.iop.org/article/10.1088/0004-637X/709/2/733/pdf#page=7). The combined fit with the quoted imaging errors is poor. Its sum of squared standardized residuals is 94.5 across 14 constraints and eight fitted parameters. It misses the March 2009 east offset by 18 mas against a quoted 3.1 mas uncertainty. The reason for the disagreement is unresolved. Alternative calibrations and orbital solutions remain possible.

I repeated the fit with each imaging program separately and with several extra error allowances. This tests sensitivity to the discrepancy. It does not establish a unique A–B orbit. The reported speed range is the spread of best fits. A confidence interval would require additional assumptions about these errors. Ratios of fit scores across different error assumptions have no probabilistic interpretation.

| Imaging and uncertainty assumption | A–B motion east / north, mas/yr | C relative sky speed, km/s | Largest possible absolute radial difference, km/s |
| --- | ---: | ---: | ---: |
| Published imaging errors | 118.88 / −21.47 | 1.26 | 1.78 |
| MMT only | 119.60 / −18.93 | 1.04 | 1.91 |
| Project 1640 only | 117.96 / −20.07 | 1.06 | 1.90 |
| Both, extra 5 mas | 118.36 / −20.98 | 1.18 | 1.83 |
| Both, extra 10 mas | 118.32 / −20.81 | 1.16 | 1.84 |
| Both, extra 20 mas | 118.49 / −20.70 | 1.16 | 1.84 |
| Extra 20 mas and wider constraints | 118.40 / −20.88 | 1.17 | 1.84 |

Extra imaging errors are added in quadrature per axis. The last fit widens the baseline, acceleration and Hipparcos-motion errors to 0.2 mas/yr, 0.1 mas/yr² and 0.6 mas/yr. It broadens the two mass constraints to 0.15 and 0.10 solar masses. Results assume small angles and a common distance for converting proper motion to speed. They omit small perspective terms, external tides, other bodies and possible unresolved multiplicity in C.

## What observation could change the answer?

For projected separation *s*, absolute line-of-sight separation *z*, total mass *M* and relative sky speed *vₜ*, a bound two-body orbit requires

```text
vₜ² + Δvᵣ² < 2 G M / √(s² + z²)
```

Both speeds must be relative to the **A–B center of mass**. The escape speed is largest at zero depth. At larger depths the allowed radial velocity difference gets smaller.

| Assumed absolute depth | Maximum absolute radial difference across the seven fits |
| ---: | ---: |
| 0 au | 1.78–1.91 km/s |
| 1,000 au | 1.18–1.38 km/s |
| 2,000 au | 0.45–0.84 km/s |

At zero radial difference the fits allow a depth of at most 2,294–3,475 au. Propagating the two catalog parallax errors independently gives a depth uncertainty near **22,200 au**. This is a resolution estimate, with no prior on physical association. A small measured parallax difference cannot settle binding.

**The most useful next observation is a precise near-infrared radial velocity of C**, paired with a systemic velocity for A–B that accounts for the inner orbit. A difference securely above approximately 2 km/s would disfavor binding in every scenario tested. A small difference would support association while leaving depth unresolved. A new high-resolution image measuring B relative to A would also help discriminate between the inner fits. Gaia’s [radial velocity rows](inputs/rv.txt) give −6.235 ± 0.274 km/s for A and no value for C. The measurement of A includes its inner orbital motion. Using it directly as the systemic velocity would repeat the original reference-motion problem.

## Data and reproduction

The follow-up adds less than 200 kB of targeted material. It reuses Wonder’s epoch astrometry for C and the two catalog rows in the existing census. No additional bulk catalogs were downloaded.

- [A’s Gaia DR4 epoch astrometry](inputs/primary.ecsv) from [ESA Gaia DataLink](https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+1565090003967879424&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=ecsv), source 1565090003967879424.
- [Hipparcos new reduction](inputs/hip.txt) for HIP 65477 and [Gaia DR4 radial velocities](inputs/rv.txt) for both source IDs from the [ESA Gaia archive](https://gea.esac.esa.int/archive/), using public.hipparcos_newreduction and gaiadr4.gaia_source.
- [HIP 65477 in the HGCA](inputs/hgca.txt) from [Brandt 2021 via VizieR](https://doi.org/10.26093/cds/vizier.22540042). The Gaia EDR3 motion is included as a check and excluded from the orbit objective because the scans overlap DR4.
- [Imaging measurements](inputs/imaging.csv) transcribed from the two papers above. The input checksums are in [inputs.json](inputs.json).

From the repository root, after installing the base requirements, run

```sh
python orbit_check.py
python -m unittest -v
```

### Coordinate check

The original mirror-subtraction code labeled its starting coordinate for A as epoch 1991.25. That coordinate is close to the year-2000 position. I preserved the original seed under a clearer name so the reproduction still matches Wonder. The orbit fit uses the actual Hipparcos 1991.25 position. Repeating the image extraction with that starting point changes Ks from 12.790 to 12.768 mag, within the adopted 0.10 mag uncertainty. The Hipparcos-to-DR4 position difference gives (+117.17, −22.82) mas/yr. This is an average over an arc of A’s orbit.
