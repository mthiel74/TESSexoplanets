#!/usr/bin/env wolframscript
(* ::Package:: *)

(*  Savitzky--Golay detrending of the TESS light curve.

    Step 1 \[LongDash] split the time series at gaps > 0.5 d (TESS data-downlink
            gaps in the middle of each sector + sector boundaries).
    Step 2 \[LongDash] for each contiguous segment, apply an SG smoother with a
            window comfortably wider than the longest transit we
            expect (~1 day for TESS short-period planets) but short
            enough that stellar variability is followed (~ a third of
            the rotation period for active stars).
    Step 3 \[LongDash] divide the original flux by the smoothed trend; the
            residual ~= 1 outside transits, < 1 inside.

    Writes
       data/lc_<name>_s..._detrended.csv
       docs/images/detrend_<name>.png         (top: raw + trend, bottom: residual)
*)

Get[FileNameJoin[{DirectoryName[$InputFileName], "fetcher_common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "load_lc.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "transit_lib.wl"}]];

(* ---- per-segment SG detrend with NaN-safe edges ----- *)

splitAtGaps[time_, gapThresh_:0.5] := Module[
  {dt = Differences[time], breaks},
  breaks = Flatten @ Position[dt, _?(# > gapThresh &)];
  Module[{starts = Prepend[breaks + 1, 1],
          ends = Append[breaks, Length[time]]},
    Transpose[{starts, ends}]]];

detrendSegment[seg_, halfWin_, polyOrd_] := Module[
  {t, f, w, smooth, residual},
  {t, f} = seg;
  w = Min[halfWin, Floor[(Length[t] - 1)/2]];
  (* SG kernel only makes sense if the segment is at least 2 w + 1
     samples long; otherwise just normalise by the segment's median. *)
  If[w < 3,
    smooth = ConstantArray[Median[f], Length[f]];,
    smooth = TransitLib`SGFilter[f, w, polyOrd]];
  residual = f / smooth;
  <|"time" -> t, "flux" -> f, "trend" -> smooth, "residual" -> residual|>
];

detrendLightCurve[lc_Association,
   OptionsPattern[{"WindowHours" -> 6.0, "Order" -> 2}]] := Module[
  {hw, p, segs, parts},
  hw = Round[OptionValue["WindowHours"] / 24. * 720];   (* 2-min cadence *)
  p  = OptionValue["Order"];
  segs = splitAtGaps[lc["time"]];
  parts = detrendSegment[{lc["time"][[#[[1]] ;; #[[2]]]],
                          lc["flux"][[#[[1]] ;; #[[2]]]]},
                          hw, p] & /@ segs;
  <|"target" -> lc["target"], "sectors" -> lc["sectors"],
    "time" -> Join @@ (#["time"] & /@ parts),
    "flux" -> Join @@ (#["flux"] & /@ parts),
    "trend" -> Join @@ (#["trend"] & /@ parts),
    "residual" -> Join @@ (#["residual"] & /@ parts),
    "windowHours" -> OptionValue["WindowHours"],
    "polyOrder" -> p|>
];

(* ---- plotting ---- *)

palette = <|"raw" -> RGBColor[0.4, 0.4, 0.4],
            "trend" -> RGBColor[0.85, 0.45, 0.0],
            "residual" -> RGBColor[0.15, 0.4, 0.85]|>;

detrendFigure[dt_Association] := Module[{tMin, tMax, gridTicks, p1, p2},
  tMin = Min[dt["time"]]; tMax = Max[dt["time"]];
  p1 = ListLinePlot[{
       Transpose[{dt["time"], dt["flux"]}],
       Transpose[{dt["time"], dt["trend"]}]},
     PlotStyle -> {Directive[palette["raw"], Thickness[0.0015]],
                   Directive[palette["trend"], Thickness[0.003]]},
     PlotRange -> {{tMin, tMax}, Automatic},
     Frame -> True, ImageSize -> {720, 240},
     FrameLabel -> {None, "PDCSAP / median"},
     PlotLegends -> Placed[{"raw", "SG trend"}, {Right, Top}],
     PlotLabel -> Style[dt["target"] <> "  \[LongDash]  raw light curve + "
       <> ToString[NumberForm[dt["windowHours"], {3, 1}]] <> " h SG trend",
       FontFamily -> "Helvetica", FontSize -> 12]];
  p2 = ListLinePlot[Transpose[{dt["time"], dt["residual"]}],
     PlotStyle -> Directive[palette["residual"], Thickness[0.0015]],
     PlotRange -> {{tMin, tMax}, Automatic},
     Frame -> True, ImageSize -> {720, 200},
     FrameLabel -> {"BTJD - 2457000  [d]", "residual"},
     PlotLabel -> Style["detrended residual = raw / trend",
       FontFamily -> "Helvetica", FontSize -> 12],
     Epilog -> {Lighter[Gray, 0.5], Dashed,
       Line[{{tMin, 1.}, {tMax, 1.}}]}];
  Column[{p1, p2}, Spacings -> 0]];

(* ---- driver ---- *)

(* Iterative refinement: the first-pass SG trend partly absorbs the
   transit signal, diluting the depth.  We fix this by running a
   coarse BLS on the first-pass residual to locate the transit,
   masking in-transit cadences (replacing flux with the local trend
   so the smoother does not see a dip), and re-fitting the trend. *)

quickBLS[time_, residual_, pMin_, pMax_] := Module[
  {periods, durs, wts, res},
  periods = N@Range[pMin, pMax, 0.003];
  durs    = N@Range[1., 4., 0.5] / 24.;
  wts     = ConstantArray[1., Length[time]];
  res = TransitLib`BLSPeriodogram[time, residual, wts, periods, durs, 200];
  res["best"]];

inTransitMask[time_, period_, t0_, duration_, padFactor_:1.5] := Module[
  {phi, halfWidth},
  halfWidth = padFactor * duration / period / 2.;
  phi = Abs[Mod[(time - t0)/period + 0.5, 1] - 0.5];
  Boole /@ Map[# < halfWidth &, phi]];

refineDetrend[lc_, windowHours_, pRange_] := Module[
  {dt1, best, mask, ootIdx, ootInterp, fluxMasked, dt2},
  Print["    iter 1: SG (", windowHours, " h) ..."];
  dt1 = detrendLightCurve[lc, "WindowHours" -> windowHours];
  Print["    iter 1: quick BLS in P = ", pRange, " d ..."];
  best = quickBLS[dt1["time"], dt1["residual"],
                  First@pRange, Last@pRange];
  Print["      found P = ", best["period"],
        "  t0 = ", best["t0"],
        "  duration = ", best["duration"]*24., " h"];
  mask = inTransitMask[lc["time"], best["period"], best["t0"],
                       best["duration"], 1.5];
  Print["    iter 2: masking ", Total[mask], " in-transit cadences ..."];
  (* Build a linear interpolator on the out-of-transit cadences and
     fill in the masked positions.  This way the second-pass SG sees
     a *flat* profile across the transit and stops chasing the dip. *)
  ootIdx = Flatten @ Position[mask, 0];
  ootInterp = Interpolation[
    Transpose[{lc["time"][[ootIdx]], lc["flux"][[ootIdx]]}],
    InterpolationOrder -> 1];
  fluxMasked = MapThread[
    If[#2 == 1, ootInterp[#3], #1] &,
    {lc["flux"], mask, lc["time"]}];
  dt2 = detrendLightCurve[
          <|"target" -> lc["target"], "sectors" -> lc["sectors"],
            "time" -> lc["time"], "flux" -> fluxMasked,
            "fluxErr" -> lc["fluxErr"], "weights" -> lc["weights"],
            "nCadences" -> lc["nCadences"]|>,
          "WindowHours" -> windowHours];
  <|"target" -> lc["target"], "sectors" -> lc["sectors"],
    "time" -> lc["time"], "flux" -> lc["flux"],
    "trend" -> dt2["trend"],
    "residual" -> lc["flux"] / dt2["trend"],
    "windowHours" -> windowHours,
    "polyOrder" -> 2,
    "iterBest" -> best,
    "iterMaskCount" -> Total[mask]|>];

targets = {<|"name" -> "pi_men", "sectors" -> {1, 12, 13},
             "windowHours" -> 6.0, "pRange" -> {3., 10.}|>,
           <|"name" -> "au_mic", "sectors" -> {1},
             "windowHours" -> 12.0, "pRange" -> {5., 12.}|>};
(* AU Mic's rotation is ~4.86 d so a longer SG window keeps spots
   in the trend without flattening the planet transit. *)

TESSFetch`Banner["Savitzky--Golay detrending  (iterative, transit-masked)"];

Do[
  Module[{lc, dt, csv, png},
    lc = LoadLC`LoadLightCurve[t["name"], t["sectors"]];
    Print["  ", t["name"], " sectors=", t["sectors"],
      "  N=", lc["nCadences"]];
    dt = refineDetrend[lc, t["windowHours"], t["pRange"]];
    csv = FileNameJoin[{TESSFetch`DataDir[],
            "lc_" <> t["name"] <> "_detrended.csv"}];
    Export[csv,
      Prepend[Transpose[{dt["time"], dt["flux"], dt["trend"], dt["residual"]}],
              {"time_btjd", "flux", "trend", "residual"}], "CSV"];
    Print["    wrote ", FileNameTake[csv]];
    png = FileNameJoin[{TESSFetch`ImageDir[],
            "detrend_" <> t["name"] <> ".png"}];
    Export[png, detrendFigure[dt], "PNG", ImageResolution -> 144];
    Print["    wrote ", FileNameTake[png]];
  ],
  {t, targets}];

Print["\nDone."];
