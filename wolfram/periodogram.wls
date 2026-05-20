#!/usr/bin/env wolframscript
(* ::Package:: *)

(*  Period search: Box-Least-Squares + Lomb--Scargle on the
    detrended residuals produced by detrend.wls.

    Writes
       data/bls_<name>.csv      (period, SR)
       data/ls_<name>.csv       (frequency, power, period)
       docs/images/bls_<name>.png
       docs/images/ls_<name>.png
       docs/images/bls_zoom_<name>.png   (close-up around BLS peak)
*)

Get[FileNameJoin[{DirectoryName[$InputFileName], "fetcher_common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "transit_lib.wl"}]];

loadDetrended[name_String] := Module[
  {csv, data},
  csv = FileNameJoin[{TESSFetch`DataDir[],
          "lc_" <> name <> "_detrended.csv"}];
  data = Rest @ Import[csv, "CSV"];
  <|"target" -> name,
    "time"     -> N@data[[All, 1]],
    "flux"     -> N@data[[All, 2]],
    "trend"    -> N@data[[All, 3]],
    "residual" -> N@data[[All, 4]]|>
];

palette = <|"bls" -> RGBColor[0.85, 0.45, 0.0],
            "ls"  -> RGBColor[0.0, 0.55, 0.30],
            "best" -> RGBColor[0.85, 0.10, 0.10]|>;

(* ---- BLS ---- *)

runBLS[dt_Association, opts_Association] := Module[
  {pmin, pmax, dp, periods, durations, weights, res},
  pmin = opts["pMin"]; pmax = opts["pMax"]; dp = opts["dP"];
  periods   = N@Range[pmin, pmax, dp];
  durations = N[Range[opts["durMinH"], opts["durMaxH"], opts["durStepH"]] / 24.];
  weights   = ConstantArray[1., Length[dt["time"]]];
  res = TransitLib`BLSPeriodogram[dt["time"], dt["residual"], weights,
          periods, durations, opts["nBins"]];
  res];

blsFigure[dt_, res_, opts_] := Module[
  {best = res["best"], peak},
  peak = best["period"];
  GraphicsColumn[{
    ListLinePlot[Transpose[{res["periods"], res["sr"]}],
      PlotStyle -> Directive[palette["bls"], Thickness[0.0015]],
      Frame -> True, FrameLabel -> {"trial period [d]", "SR"},
      PlotRange -> {{Min[res["periods"]], Max[res["periods"]]}, Automatic},
      ImageSize -> {720, 220},
      PlotLabel -> Style[
        dt["target"] <> "  \[LongDash]  BLS periodogram     best P = " <>
          ToString[NumberForm[peak, {6, 5}]] <> " d   depth \[TildeTilde] " <>
          ToString[NumberForm[best["depth"] 1.*^6, {3, 0}]] <> " ppm",
        FontFamily -> "Helvetica", FontSize -> 12],
      GridLines -> {{{peak, Directive[palette["best"], Dashed]}}, None}],
    ListLinePlot[
      Select[Transpose[{res["periods"], res["sr"]}],
        Abs[#[[1]] - peak] < 0.5 &],
      PlotStyle -> Directive[palette["bls"], Thickness[0.002]],
      Frame -> True, FrameLabel -> {"trial period [d]", "SR"},
      ImageSize -> {720, 220},
      PlotLabel -> Style["zoom \[PlusMinus]0.5 d around best period",
        FontFamily -> "Helvetica", FontSize -> 12],
      GridLines -> {{{peak, Directive[palette["best"], Dashed]}}, None}]},
   Spacings -> 4]];

(* ---- LS ---- *)

runLS[dt_, opts_] := Module[
  {fmin, fmax, df, freqs, pwrs},
  fmin = 1. / opts["pMax"]; fmax = 1. / opts["pMin"];
  freqs = N@Range[fmin, fmax, opts["dF"]];
  pwrs  = TransitLib`LombScarglePeriodogram[dt["time"], dt["residual"], freqs];
  <|"freqs" -> freqs, "periods" -> 1./freqs, "power" -> pwrs,
    "best" -> <|"freq" -> freqs[[First @ Ordering[pwrs, -1]]],
                "period" -> 1./freqs[[First @ Ordering[pwrs, -1]]],
                "power" -> Max[pwrs]|>|>];

lsFigure[dt_, ls_] := Module[{peakF = ls["best", "freq"]},
  ListLinePlot[Transpose[{ls["freqs"], ls["power"]}],
    PlotStyle -> Directive[palette["ls"], Thickness[0.0015]],
    Frame -> True, ImageSize -> {720, 260},
    FrameLabel -> {"frequency [1/d]", "LS power"},
    PlotLabel -> Style[
      dt["target"] <> "  \[LongDash]  Lomb-Scargle periodogram     best P = " <>
        ToString[NumberForm[ls["best", "period"], {6, 4}]] <> " d",
      FontFamily -> "Helvetica", FontSize -> 12],
    GridLines -> {{{peakF, Directive[palette["best"], Dashed]}}, None}]];

(* ---- driver ---- *)

cases = {<|"name" -> "pi_men",
            "pMin" -> 0.5, "pMax" -> 14., "dP" -> 0.0008,
            "durMinH" -> 0.5, "durMaxH" -> 4.0, "durStepH" -> 0.5,
            "nBins" -> 400, "dF" -> 0.001|>,
         <|"name" -> "au_mic",
            "pMin" -> 0.5, "pMax" -> 14., "dP" -> 0.001,
            "durMinH" -> 0.5, "durMaxH" -> 6.0, "durStepH" -> 0.5,
            "nBins" -> 400, "dF" -> 0.001|>};

TESSFetch`Banner["BLS + Lomb--Scargle periodograms"];

Do[
  Module[{dt, res, ls, t0},
    dt = loadDetrended[c["name"]];
    Print["  ", c["name"], "  N=", Length[dt["time"]]];
    t0 = AbsoluteTime[];
    res = runBLS[dt, c];
    Print["    BLS (", IntegerPart[(c["pMax"] - c["pMin"])/c["dP"]],
          " trial periods) in ", Round[AbsoluteTime[] - t0, 0.01], " s"];
    Print["      best P = ", res["best", "period"], " d"];
    Print["      best duration = ", res["best", "duration"] 24., " h"];
    Print["      depth \[TildeTilde] ", res["best", "depth"] 1.*^6, " ppm"];
    Print["      SR = ", res["best", "sr"]];

    Export[FileNameJoin[{TESSFetch`DataDir[], "bls_" <> c["name"] <> ".csv"}],
       Prepend[Transpose[{res["periods"], res["sr"]}], {"period_d", "SR"}],
       "CSV"];
    Export[FileNameJoin[{TESSFetch`ImageDir[], "bls_" <> c["name"] <> ".png"}],
       blsFigure[dt, res, c], "PNG", ImageResolution -> 144];

    t0 = AbsoluteTime[];
    ls = runLS[dt, c];
    Print["    LS in ", Round[AbsoluteTime[] - t0, 0.01], " s",
          "    best P = ", ls["best", "period"], " d"];
    Export[FileNameJoin[{TESSFetch`DataDir[], "ls_" <> c["name"] <> ".csv"}],
       Prepend[Transpose[{ls["freqs"], ls["power"], ls["periods"]}],
               {"freq_per_d", "power", "period_d"}], "CSV"];
    Export[FileNameJoin[{TESSFetch`ImageDir[], "ls_" <> c["name"] <> ".png"}],
       lsFigure[dt, ls], "PNG", ImageResolution -> 144];

    (* dump a compact JSON of best-fit headlines for downstream scripts *)
    Export[
       FileNameJoin[{TESSFetch`DataDir[], "best_" <> c["name"] <> ".json"}],
       <|"target" -> c["name"],
         "blsPeriod" -> res["best", "period"],
         "blsT0" -> res["best", "t0"],
         "blsDuration" -> res["best", "duration"],
         "blsDepth" -> res["best", "depth"],
         "blsSr" -> res["best", "sr"],
         "lsPeriod" -> ls["best", "period"],
         "lsPower" -> ls["best", "power"]|>,
       "JSON"];
  ],
  {c, cases}];

Print["\nDone."];
