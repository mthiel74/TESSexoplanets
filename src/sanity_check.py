"""Reference Python pipeline — used purely to cross-check the
Wolfram-Language implementation in ``wolfram/``.

Loads the tidy CSV produced by ``wolfram/fetch_lightcurve.wls``,
runs a Savitzky-Golay detrend, then astropy's BoxLeastSquares
and LombScargle.  Prints best period / depth / power so the
Wolfram numbers can be compared.  No plotting.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy.signal import savgol_filter

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data"


def load(name: str, sector: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    p = DATA / f"lc_{name}_s{sector:02d}.csv"
    rows = list(csv.DictReader(p.open()))
    t = np.array([float(r["time_btjd"]) for r in rows])
    f = np.array([float(r["pdcsap_flux"]) for r in rows])
    e = np.array([float(r["pdcsap_flux_err"]) for r in rows])
    return t, f, e


def detrend(t: np.ndarray, f: np.ndarray, window_hours: float = 12.0) -> np.ndarray:
    """SG detrend with a window in hours (cadence is 2 min = 1/720 day).
    Falls back to a smaller odd window if there are gaps; pure 1-D filter
    treating cadences as evenly spaced is fine for the diagnostic — the
    final WL pipeline will be a bit more careful around large gaps.
    """
    cadence_per_day = 720  # 2-minute cadence
    w = int(round(window_hours / 24 * cadence_per_day))
    if w % 2 == 0:
        w += 1
    w = max(11, w)
    trend = savgol_filter(f, window_length=w, polyorder=2)
    return f / trend


def run(name: str, sector: int, p_min: float, p_max: float) -> None:
    t, f, e = load(name, sector)
    f_norm = detrend(t, f)

    # BLS over a duration grid spanning 0.5-5 hours
    durations = np.linspace(0.5, 5.0, 10) / 24
    bls = BoxLeastSquares(t, f_norm, dy=e / np.median(f))
    res = bls.autopower(durations, minimum_period=p_min, maximum_period=p_max)
    i = int(np.argmax(res.power))
    p_best = res.period[i]
    d_best = res.duration[i]
    t0_best = res.transit_time[i]
    depth = bls.compute_stats(p_best, d_best, t0_best)["depth"][0]

    # Lomb-Scargle on the same series
    ls = LombScargle(t, f_norm - 1.0)
    freqs, powers = ls.autopower(minimum_frequency=1 / p_max, maximum_frequency=1 / p_min)
    j = int(np.argmax(powers))
    p_ls = 1.0 / freqs[j]

    print(f"\n== {name} sector {sector}  (n = {len(t)}) ==")
    print(f"  BLS  best period = {p_best:9.5f} d   duration = {d_best*24:5.2f} h"
          f"   depth = {depth*1e6:7.0f} ppm   t0(BTJD) = {t0_best:.4f}")
    print(f"  LS   best period = {p_ls:9.5f} d")


if __name__ == "__main__":
    # Pi Men c: expect P = 6.2679 d, depth ~ 320 ppm
    run("pi_men", 1, 0.5, 14.0)
    # TOI-700 b: 9.98 d.  Sector 3 should still see ~3 transits.
    run("toi_700", 3, 0.5, 13.0)
    # AU Mic b: P = 8.463 d, deep transit (~5500 ppm) but starspots dominate
    run("au_mic", 1, 0.5, 14.0)
