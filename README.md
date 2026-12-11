# Alcor C

**A candidate brown dwarf in the glare of Alcor**

I searched 301,151 nearby Gaia sources and recovered a faint object **32.83 arcseconds north of Alcor**. Its distance agrees with Alcor’s, its motion is visible across 24 years of ground-based observations, and its spectrum most closely matches an **L2 dwarf**. At the age of the Ursa Major moving group, I estimate **51–66 Jupiter masses**. That puts it in the [brown-dwarf mass range](https://science.nasa.gov/universe/glossary/).

![A Pan-STARRS1 image locating Alcor C, archival measurements of its eastward motion, and a comparison of its Gaia spectrum with L and M dwarfs](results/Alcor-C.png)

*The circle marks the source in a Pan-STARRS1 y-band stack. Gray pixels in Alcor’s saturated core are masked. The upper plot shows the eastward component of motion relative to epoch 2017.5. The straight line omits annual parallax. The lower plot compares spectra on the same flux scale.*

**Original identification** by [Rohan (@byrohan)](https://github.com/byrohan) in [Wonder](https://github.com/byrohan/wonder/commit/16432b4390a609b10f656921f6021323cbcdf5cc). **Astra** is this new analysis by OpenAI Codex using Rohan’s archived data. I knew the reported result going in. The selection code runs before it reads any target-specific measurements.

[Measurements](results/summary.json) · [Three finalists](results/shortlist.csv) · [Methods and inputs](METHODS.md) · [Original study](https://github.com/byrohan/wonder/tree/a62a0602c06d2ab8a146c044bb69edf25cd93756/make-a-genuinely-novel-astronomical-discovery)

## How the source stood out

I started with Wonder’s saved Gaia DR4 census and required a reliable astrometric solution. That left 4,662 sources. Of those, [111 lacked a parallax in DR3](results/new_parallaxes.csv). Three had no object within 20″ in the saved SIMBAD search.

I ranked those three by distance on the sky to the closest of 6,311 bright stars. One pair stood out before I looked at the spectrum.

| Gaia DR4 source | Nearest bright star | Parallax discrepancy |
| --- | ---: | ---: |
| **1565090038328509696** | **32.83″ · Alcor** | **0.43σ** |
| 1836137830906034944 | 40.32′ | 10.80σ |
| 2942552433170763776 | 57.66′ | 8.85σ |

The closest pair is also the only one with consistent parallaxes. At 24.59 parsecs, the angular gap corresponds to **807 au in projection**. The known stellar companion [Alcor B](https://doi.org/10.1088/0004-6256/139/3/919) lies much closer, at about 1.1″.

## Three checks on the identification

**Distance.** I fit position, motion and parallax to 596 Gaia measurements, retaining 595 after clipping. I get **40.608 ± 0.177 mas**. Resampling entire transits gives a slightly larger uncertainty of 0.218 mas. Alcor’s catalog parallax is 40.587 ± 0.058 mas. Splitting the measurements by date and scan direction recovers the same distance.

**Motion.** From 2MASS, SDSS and Pan-STARRS1 positions alone I get an eastward motion of **115.1 ± 9.0 mas/yr**. The Gaia fit gives 114.54 ± 0.10. I projected that fit beyond the last Gaia observation, including annual parallax. The [May 2023 UKIRT position](results/positions.csv) lies **0.100″** from the prediction. In a [new test with nearby stars](confirmation/README.md), calibrating the same UKIRT exposure with 44 other stars reduces that distance to **0.013″**. Over 8.32 years, the measured shift agrees with C’s predicted motion to **0.022″**. A feature fixed relative to A would miss by 0.170–0.182″.

**Spectrum.** I compared the calibrated Gaia red spectrum with [72 known dwarfs](results/templates.csv). The closest match was **2MASSW J1155395−372735**, an L2 dwarf. All [ten fits](results/windows.csv) across different wavelength ranges and signal-to-noise cuts favored L2. The interpolated minimum is L1.76. Withholding each reference spectrum in turn gives an RMS error of 0.65 subtype near the target, so I report **L2 ± 1**. UKIRT infrared magnitudes independently suggest L1.5–L1.7.

![Parallax from Gaia scan measurements, and the change in inferred mass with assumed age for three sets of models](results/checks.png)

*Left, each dot is one retained Gaia measurement after removing fitted position and motion. Right, lines show temperature-based masses. The colored bands span the different indicators in each model. The vertical strip marks the adopted age of 414 ± 23 million years.*

## What the evidence supports

The [mass estimates](results/masses.csv) assume the object shares the [Ursa Major group’s age](https://openresearch-repository.anu.edu.au/bitstreams/9ecb9108-2ff7-4379-9362-a6121b482709/download#page=14). The 51–66 Jupiter-mass range describes the spread among models and measurements at 414 million years. At 625 million years the highest estimate reaches the hydrogen-burning boundary. There is no direct mass measurement.

**A bound orbit is plausible but unconfirmed.** The direct Gaia comparison with Alcor A gives 2.29 km/s on the sky. In a [follow-up analysis](orbit/README.md) I found measurable curvature in Alcor A’s own motion. Modeling A and its known companion B without using C gives a relative speed for C of **1.04–1.26 km/s** across seven fits. This falls below the 2.18 km/s escape ceiling. The interval shows sensitivity to modeling choices. The radial velocity of C and its separation along the line of sight remain unknown.

Alcor C is a working name. Gaia already lists the source and includes the pair in its automated multiples table. This reproduction tests the identification and physical interpretation. It cannot establish publication priority or confirm a new planet.

## Run it offline

The repository includes the survey extracts, image data, spectra and model grids used here. After installing the Python dependencies, the analysis runs without network access.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
python orbit_check.py
python confirmation_check.py
python -m unittest -v
```

To repeat the calibration from the original XP coefficients as well, install the optional dependencies and run the full check.

```sh
python -m pip install -r calibration.txt
python reproduce.py --recalibrate --out replay
```

The default run verifies the [input checksums](inputs.json) and rebuilds [results](results/) from the included files. The optional run checks the newly calibrated fluxes against the portable cache and uses the new fluxes in the analysis. See [Methods](METHODS.md) for the exact inputs, uncertainties and differences from Wonder.

The separate [orbit check](orbit/README.md) uses the same environment. It adds a small set of measurements for Alcor A and B and writes its own [outputs](orbit/results/).

The [additional checks](confirmation/README.md) use about 0.5 MB of [small archive extracts](confirmation/SOURCES.md) to test the infrared motion, field density, spectra and orbital geometry. They rerun the inner-orbit fit and write [separate results](confirmation/results/).
