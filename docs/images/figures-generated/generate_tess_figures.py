"""
Generate six conceptual TESS-exoplanet illustration PNGs using
OpenAI gpt-image-2. Run: python generate_tess_figures.py
Requires: OPENAI_API_KEY in environment, openai Python SDK.

The PNGs land next to this script (docs/images/figures-generated/)
and are committed to the repository.  The notebook builder loads
them as static images; OPENAI_API_KEY is only needed if you want
to regenerate them.

Convention: these are *educational illustrations* (intuition diagrams,
geometry, instrument cartoons), NOT scientific plots.  Every
scientific result (light curve, periodogram, phase fold, fit residuals)
is rendered in Wolfram Language from the actual data.
"""

import base64
import os
import sys
import time
from pathlib import Path

from openai import OpenAI

OUTPUT_DIR = Path(os.environ.get("OUT_DIR", Path(__file__).resolve().parent))
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

client = OpenAI()

FIGURES = [
    (
        "transit_geometry.png",
        (
            "Educational scientific illustration for an astronomy article, "
            "showing the geometry of a planetary transit. Side-on view: "
            "a yellow-orange Sun-like star on the left, an Earth-sized "
            "rocky exoplanet (small, blue-gray) on a horizontal orbital "
            "track in front of the star. Three planet positions are "
            "shown along the track to indicate motion left-to-right: "
            "ingress (entering the stellar disk), mid-transit (centred), "
            "egress (leaving). A dashed orbital line. A small Earth-bound "
            "observer icon on the right with a dashed line of sight "
            "passing through the planet's positions. Below the geometry: "
            "a stylised light curve plot, axis labelled 'time' (x) and "
            "'flux' (y), showing a slight box-shaped dip aligned with the "
            "mid-transit position. Clean technical drawing, white "
            "background, light pastel colours, sharp serif labels for "
            "ingress / mid-transit / egress / observer / orbit / light "
            "curve / depth. Educational physics textbook style. 1536x1024."
        ),
    ),
    (
        "tess_spacecraft.png",
        (
            "Educational cutaway illustration of NASA's TESS spacecraft "
            "(Transiting Exoplanet Survey Satellite) viewing a patch of "
            "sky. Spacecraft body shown in pale grey-silver with four "
            "wide-field cameras pointing roughly anti-Sun, deployed solar "
            "panels. Surrounding view of a 24x96 degree 'sector' of the "
            "night sky shown as a faint trapezoid containing many "
            "scattered stars (white dots on dark navy background). A "
            "highlighted bright star labelled 'monitored target' has a "
            "small loop annotation showing 'observed every 2 minutes for "
            "27 days'. A second small inset shows the four cameras' "
            "fields of view stacked vertically along an ecliptic-pole "
            "line, schematically labelled 'sector strip 24 deg wide, 96 "
            "deg tall'. Clean astronomical infographic style, technical "
            "labels in legible serif font. 1536x1024."
        ),
    ),
    (
        "bls_vs_ls_concept.png",
        (
            "Educational two-panel diagram explaining why Box-Least-"
            "Squares is the right transit detector and Lomb-Scargle is "
            "not. LEFT PANEL titled 'Lomb-Scargle: fit a sinusoid'. "
            "Shows an x-axis (time) with a stylised box-shaped transit "
            "dip in dark blue, and a fitted dashed sinusoidal curve in "
            "red trying to match it -- clearly missing the shape. Caption "
            "'A sinusoid cannot capture a sharp-edged dip'. RIGHT PANEL "
            "titled 'Box-Least-Squares: fit a step'. Shows the same "
            "transit dip in dark blue, with an orange box-shaped model "
            "perfectly outlining the dip (vertical sides, flat bottom). "
            "Caption 'A box matches the shape; BLS slides the box "
            "across phase and reports the period that maximises the fit'. "
            "Two small icons at the bottom: a Fourier-series harmonics "
            "stack for the box function on the left, with the note 'a "
            "box needs many harmonics'. Clean infographic style, white "
            "background, large legible serif labels. 1536x1024."
        ),
    ),
    (
        "mandel_agol_geometry.png",
        (
            "Educational diagram showing the Mandel-Agol transit-model "
            "geometry: a planet (small dark disc, radius p, in units of "
            "stellar radius) crossing a limb-darkened stellar disc "
            "(large brighter-in-the-middle disc, radius 1 = stellar "
            "radius). Three vertical chords across the star labelled "
            "with the impact parameter b for three cases: central "
            "(b=0), middle (b=0.5), grazing (b=0.95) where the planet "
            "only clips the edge. Show the sky-projected separation "
            "z(t) as the horizontal distance between disc centres "
            "during a transit, with a dashed line and label 'z'. Beside "
            "the geometry, an inset of the resulting transit light "
            "curves: deep flat-bottomed U shape for b=0, intermediate "
            "shape for b=0.5, V shape with no flat bottom for b=0.95. "
            "Labels: stellar disc, planet disc, p = R_p / R_star, z, b. "
            "Limb darkening shown as a radial brightness gradient on "
            "the star (bright centre, darker limb). Clean astronomy "
            "textbook style, white background. 1536x1024."
        ),
    ),
    (
        "vetting_oddeven_concept.png",
        (
            "Educational three-panel cartoon showing the odd-vs-even "
            "transit consistency check, on a black starfield background "
            "with a stylised stellar disc and orbiting body. PANEL 1 "
            "labelled 'Real planet: every transit identical'. Shows a "
            "phase-folded light curve with two overlaid U-shaped dips "
            "(blue 'odd transits' and orange 'even transits') that "
            "match exactly. PANEL 2 labelled 'Eclipsing binary: depths "
            "alternate'. Shows two dips of clearly different depths "
            "(deep blue and shallow orange), labelled 'primary' and "
            "'secondary'. PANEL 3 labelled 'Starspot fake: depths "
            "random'. Shows a chaotic mess of dips of widely different "
            "depths in blue and orange, with a starspot icon in the "
            "corner of the star. Below all three panels a small text "
            "callout: 'A real planet must pass this test'. Clean "
            "infographic style, large clear labels, light pastel "
            "background. 1536x1024."
        ),
    ),
    (
        "centroid_vetting_concept.png",
        (
            "Educational diagram showing the photometric-centroid vetting "
            "test for transit candidates. Two side-by-side panels. LEFT "
            "PANEL labelled 'Real transit: centroid does not move'. A "
            "small TESS aperture (orange grid of pixels) centred on a "
            "bright star, with a thin red cross marking the centre of "
            "light. The planet (tiny black dot) is crossing in front of "
            "the star but the red cross stays fixed inside the aperture. "
            "Below the panel a small plot 'centroid offset vs phase' "
            "showing a flat line at zero. RIGHT PANEL labelled 'Blended "
            "eclipsing binary: centroid jumps'. Same aperture, but with "
            "TWO stars inside it -- a bright target on the left and a "
            "fainter blend on the right. When the blend eclipses, the "
            "centre of light shifts toward the target. A red arrow "
            "shows the centroid shift. The accompanying plot 'centroid "
            "offset vs phase' now shows a clear dip at phase zero. "
            "Clean astronomical infographic style, legible serif labels, "
            "white background. 1536x1024."
        ),
    ),
]


def generate_and_save(filename: str, prompt: str) -> dict:
    out_path = OUTPUT_DIR / filename
    print(f"\n[{filename}] Requesting image from gpt-image-2 ...", flush=True)
    t0 = time.time()
    try:
        response = client.images.generate(
            model="gpt-image-2",
            prompt=prompt,
            size="1536x1024",
            n=1,
        )
        elapsed = time.time() - t0
        b64_data = response.data[0].b64_json
        if b64_data is None:
            raise ValueError("API returned no b64_json data")
        image_bytes = base64.b64decode(b64_data)
        out_path.write_bytes(image_bytes)
        size_kb = len(image_bytes) / 1024
        print(f"[{filename}] Saved {size_kb:.1f} KB in {elapsed:.1f}s", flush=True)
        return {"file": filename, "status": "ok", "size_kb": round(size_kb, 1),
                "elapsed_s": round(elapsed, 1)}
    except Exception as exc:
        elapsed = time.time() - t0
        print(f"[{filename}] FAILED after {elapsed:.1f}s: {exc}", flush=True)
        return {"file": filename, "status": "error", "error": str(exc),
                "elapsed_s": round(elapsed, 1)}


def main():
    if not os.environ.get("OPENAI_API_KEY"):
        print("ERROR: OPENAI_API_KEY is not set.", file=sys.stderr)
        sys.exit(1)
    results = []
    for filename, prompt in FIGURES:
        results.append(generate_and_save(filename, prompt))
    print("\n=== Summary ===")
    for r in results:
        print(f"  {r['file']:35s}  {r['status']:6s}  "
              f"{r.get('size_kb', 0):>6.1f} KB  {r.get('elapsed_s', 0):>5.1f} s")
    n_ok = sum(1 for r in results if r["status"] == "ok")
    print(f"\nGenerated {n_ok}/{len(results)} figures OK.")


if __name__ == "__main__":
    main()
