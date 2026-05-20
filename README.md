# TESS exoplanet transit detection

A reproducible walk-through, in pure Wolfram Language, of detecting a
planetary transit in a real **TESS** light curve — from raw SPOC FITS
to a Mandel–Agol transit model fit.

## What the project does

1. **Pulls a real TESS light curve** from the
   [MAST archive](https://archive.stsci.edu/) for a known small
   planet. The primary target is **Pi Mensae c** (TIC 261136679,
   V ≈ 5.65), the very first planet TESS discovered — a ~2 R⊕,
   ~6.27-day mini-Neptune around a bright Sun-like star.
2. **Detrends** the PDCSAP_FLUX time series with a
   **Savitzky–Golay** filter to suppress stellar variability and
   slow instrumental drift without destroying the in-transit dip.
3. **Searches for the period** with two complementary periodograms:
   - **Box-Least-Squares** (BLS): the textbook transit detector.
   - **Lomb–Scargle**: optimal for *sinusoidal* signals, included
     to show how it misses the right answer for a box-shaped dip.
4. **Phase-folds** the detrended light curve at the BLS period and
   fits a **Mandel–Agol** transit model (uniform & quadratic limb
   darkening) to recover the planet-to-star radius ratio, transit
   duration, and central time.
5. **Bonus**: runs the exact same pipeline on an unconfirmed **TESS
   Object of Interest** and walks through the vetting questions a
   reader would have to answer themselves (eclipsing binary?
   centroid offset? odd/even depth difference?).

Output is a self-contained **Wolfram Community notebook** in
`community/`.

## Repository layout

The analysis pipeline is **pure Wolfram Language**. A small Python
prototype lives in `src/` for cross-checking; it is *not* required
to rebuild any figure or the notebook.

| path                          | what lives there                                                   |
| ---                           | ---                                                                |
| `wolfram/fetch_lightcurve.wls`| MAST light-curve fetcher (caches FITS in `data/raw/`)              |
| `wolfram/detrend.wls`         | Savitzky–Golay detrending + diagnostic plots                       |
| `wolfram/periodogram.wls`     | BLS and Lomb–Scargle period search                                 |
| `wolfram/transit_fit.wls`     | Mandel–Agol transit model fit                                      |
| `wolfram/candidate.wls`       | bonus TOI vetting run                                              |
| `wolfram/transit_lib.wl`      | BLS / LS / Mandel–Agol implementations (shared package)            |
| `wolfram/run_all.wls`         | one-shot driver — produces every figure in `docs/images/`          |
| `data/`                       | tidy CSV outputs of the pipeline (committed)                       |
| `data/raw/`                   | bulk FITS downloads (git-ignored)                                  |
| `community/`                  | buildable Wolfram Community notebook + its `.wls` source           |
| `docs/images/`                | rendered figures referenced from the notebook and the README       |
| `src/`                        | optional Python prototype (cross-check only)                       |

## Reproducing

```sh
# 1. Pull the light-curve FITS files from MAST
wolframscript -file wolfram/fetch_lightcurve.wls

# 2. Run the full analysis + render every figure
wolframscript -file wolfram/run_all.wls

# 3. Build the community notebook
wolframscript -file community/build_notebook.wls
```

## Status

In active development.

## Related projects

* [ENSO-emergence](https://github.com/mthiel74/ENSO-emergence)
* [Smartphone as Wolfram Sensor](https://github.com/mthiel74/SmartphoneasWolframSensor)
