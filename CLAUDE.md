# Repo notes for Claude

## Purpose

Produce a Wolfram Community post — `community/tess_transit.nb` — that
walks a reader through detecting a planetary transit in a real TESS
light curve. Pipeline: pull SPOC light-curve FITS from MAST,
Savitzky–Golay detrend, Box-Least-Squares + Lomb–Scargle to find the
period, phase-fold, and fit a Mandel–Agol transit model. The bonus
section runs the same pipeline on a TESS Object of Interest that is
*not* a confirmed planet and discusses how a reader would vet the
detection themselves.

## Target

Primary: **Pi Mensae c** (TIC 261136679, V ≈ 5.65, P ≈ 6.27 d, ~2 R⊕).
The first planet ever discovered by TESS — bright, clean, in
multiple sectors. Sector 1 alone (2018) is sufficient for the
educational story; additional sectors can sharpen the period.

Bonus candidate: pick a recent TOI still classified PC (planet
candidate) so the post shows the *real* vetting decision a reader
would have to make.

## Pipeline (pure Wolfram Language — Python only as a prototype)

```
wolfram/fetch_lightcurve.wls   ─> data/raw/*.fits  + data/lc_<TIC>_s<sec>.csv
wolfram/detrend.wls            ─> docs/images/detrend_*.png
wolfram/periodogram.wls        ─> docs/images/{bls,lombscargle}_*.png
wolfram/transit_fit.wls        ─> docs/images/{phasefold,model}_*.png
wolfram/candidate.wls          ─> docs/images/candidate_*.png
wolfram/run_all.wls            one-shot driver

wolfram/fetcher_common.wl      HTTP + caching helper (reused from ENSO repo)
wolfram/load_lc.wl             shared light-curve loader
wolfram/transit_lib.wl         BLS, Lomb–Scargle, Mandel–Agol in WL

community/build_notebook.wls   assembles tess_transit.nb + .pdf
community/tess_transit_helpers.wl   notebook helpers
```

## Conventions

* Plain-text `.wls` is the source of truth; the `.nb` and `.pdf` in
  `community/` are committed *outputs*.
* All HTTP fetches use `URLRead[HTTPRequest[...]]` and check the
  status code. `URLDownload` silently writes server error pages.
* `data/raw/` (bulk FITS) is git-ignored. Tidy CSVs used by the
  pipeline live at `data/*.csv` and are committed.
* WL has `Periodogram` (FFT-based) but **no** native `LombScargle`,
  `BoxLeastSquares`, or Mandel–Agol model in 15.0 — we implement
  these ourselves in `wolfram/transit_lib.wl` and the post is
  educational about exactly what they compute.
* Figures live in `docs/images/` only — referenced from both the
  README and the notebook.

## Commit cadence

Commit + push after each meaningful step (skeleton, fetch verified,
detrend, BLS, LS, transit fit, candidate, notebook). Short factual
messages.
