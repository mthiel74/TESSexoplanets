#!/usr/bin/env wolframscript
(* ::Package:: *)

(*  candidate.wls \[LongDash] vetting walkthrough for the bonus section.

    Target: AU Mic (TIC 441420236, sector 1).  A pre-main-sequence
    M dwarf with strong starspot rotation (P_rot ~ 4.86 d) and
    frequent flares.  It also hosts a confirmed transiting planet,
    AU Mic b (P = 8.46 d, R_p ~ 4.2 R_earth), but the signal is
    largely hidden under the rotation modulation, so naive BLS /
    LS gives an ambiguous answer.

    This script reproduces the messy-real-data story:
      1. naive Lomb--Scargle: dominated by the 4.86 d rotation,
         not the 8.46 d planet.
      2. Aggressive SG detrend + BLS: planet emerges.
      3. Odd / even transit check + flare flagging.

    Writes
       docs/images/au_mic_raw.png
       docs/images/au_mic_ls_rotation.png
       docs/images/au_mic_bls_planet.png
       docs/images/au_mic_oddeven.png
       data/au_mic_vetting.json
*)

Get[FileNameJoin[{DirectoryName[$InputFileName], "fetcher_common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "load_lc.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "transit_lib.wl"}]];

palette = <|"raw"   -> RGBColor[0.4, 0.4, 0.4],
            "ls"    -> RGBColor[0.0, 0.55, 0.30],
            "bls"   -> RGBColor[0.85, 0.45, 0.0],
            "rot"   -> RGBColor[0.7, 0.0, 0.7],
            "plan"  -> RGBColor[0.85, 0.1, 0.1],
            "odd"   -> RGBColor[0.2, 0.4, 0.85],
            "even"  -> RGBColor[0.85, 0.4, 0.2]|>;

TESSFetch`Banner["AU Mic vetting"];

lc = LoadLC`LoadLightCurve["au_mic", {1}];
Print["  N = ", lc["nCadences"]];

(* ---- 1. Raw curve overview ---- *)

Export[FileNameJoin[{TESSFetch`ImageDir[], "au_mic_raw.png"}],
  ListLinePlot[Transpose[{lc["time"], lc["flux"]}],
    PlotStyle -> Directive[palette["raw"], Thickness[0.0012]],
    Frame -> True, ImageSize -> {720, 280},
    FrameLabel -> {"BTJD - 2457000  [d]", "PDCSAP / median"},
    PlotLabel -> Style[
      "AU Mic \[LongDash] raw TESS sector 1  (rotation + flares dominate)",
      FontFamily -> "Helvetica", FontSize -> 12]],
  "PNG", ImageResolution -> 144];
Print["    wrote au_mic_raw.png"];

(* ---- 2. Naive Lomb--Scargle on the raw data ---- *)

freqs = N@Range[1./20., 1./0.5, 0.0008];
lsPwr = TransitLib`LombScarglePeriodogram[lc["time"], lc["flux"], freqs];
lsBestF = freqs[[First @ Ordering[lsPwr, -1]]];
Print["  LS best on RAW: P = ", 1./lsBestF, " d   (rotation, not the planet)"];

Export[FileNameJoin[{TESSFetch`ImageDir[], "au_mic_ls_rotation.png"}],
  ListLinePlot[Transpose[{1./freqs, lsPwr}],
    PlotStyle -> Directive[palette["ls"], Thickness[0.0015]],
    Frame -> True, ImageSize -> {720, 240},
    FrameLabel -> {"trial period [d]", "Lomb-Scargle power"},
    PlotLabel -> Style[
       "AU Mic \[LongDash] Lomb-Scargle of the raw light curve.  Peak at " <>
       ToString[NumberForm[1./lsBestF, {4, 3}]] <>
       " d is the stellar rotation, not AU Mic b.",
       FontFamily -> "Helvetica", FontSize -> 12],
    GridLines -> {{{4.863, Directive[palette["rot"], Dashed]},
                   {8.463, Directive[palette["plan"], Dashed]}}, None},
    Epilog -> {
      Text[Style["P_rot", palette["rot"], 11], {4.6, Max[lsPwr]*0.95}],
      Text[Style["AU Mic b", palette["plan"], 11], {8.7, Max[lsPwr]*0.50}]}],
  "PNG", ImageResolution -> 144];
Print["    wrote au_mic_ls_rotation.png"];

(* ---- 3. SG detrend with shorter window + flare mask ---- *)

halfWin = Round[3.0 / 24. * 720];      (* 3 h half-width = 6h FWHM *)
trend = TransitLib`SGFilter[lc["flux"], halfWin, 2];
residual = lc["flux"] / trend;

(* Flag positive flares (>5 sigma above 1) so they don't poison BLS. *)
sigma = StandardDeviation[residual];
flareMask = Boole /@ Map[# < 1. + 5. sigma &, residual];
nFlare = Length[residual] - Total[flareMask];
Print["  flare-flagged cadences: ", nFlare,
      " / ", Length[residual]];

cleanTime = Pick[lc["time"], flareMask, 1];
cleanResi = Pick[residual,  flareMask, 1];

(* ---- 4. BLS on cleaned residuals (narrow period grid).
   Sector 1 alone covers 27 d.  A real planet at P ~ 8.5 d gives
   3 transits.  Limiting the search to 5--12 d avoids the long-period
   aliases of starspot rotation. *)

periods = N@Range[5.0, 12.0, 0.0008];
durs    = N@Range[1.0, 5.0, 0.5]/24.;
weights = ConstantArray[1., Length[cleanTime]];
res = TransitLib`BLSPeriodogram[cleanTime, cleanResi, weights,
        periods, durs, 400];
Print["  BLS best: P = ", res["best", "period"], " d,  depth = ",
        res["best", "depth"]*1.*^6, " ppm,  duration = ",
        res["best", "duration"] * 24., " h"];

Export[FileNameJoin[{TESSFetch`ImageDir[], "au_mic_bls_planet.png"}],
  ListLinePlot[Transpose[{res["periods"], res["sr"]}],
    PlotStyle -> Directive[palette["bls"], Thickness[0.0015]],
    Frame -> True, ImageSize -> {720, 240},
    FrameLabel -> {"trial period [d]", "BLS SR"},
    PlotLabel -> Style[
      "AU Mic \[LongDash] BLS on the SG-detrended, flare-cleaned residuals.  "
      <> "Peak at " <> ToString[NumberForm[res["best", "period"], {5, 4}]]
      <> " d.",
      FontFamily -> "Helvetica", FontSize -> 12],
    GridLines -> {{{4.863, Directive[palette["rot"], Dashed]},
                   {8.463, Directive[palette["plan"], Dashed]}}, None}],
  "PNG", ImageResolution -> 144];
Print["    wrote au_mic_bls_planet.png"];

(* ---- 5. Odd / even transit consistency ---- *)

P = res["best", "period"];
t0 = res["best", "t0"];
dur = res["best", "duration"];

(* For each transit in the timespan, find which transit number it is
   and tag it odd or even. *)
nMin = Floor[(Min[cleanTime] - t0) / P];
nMax = Ceiling[(Max[cleanTime] - t0) / P];

phaseFrac[t_] := Mod[(t - t0)/P + 0.5, 1] - 0.5;
inTransit[t_] := Abs[phaseFrac[t]] < 0.6 dur/P;
transitN[t_] := Round[(t - t0)/P];

mask = inTransit /@ cleanTime;
trIdx = Pick[transitN /@ cleanTime, mask];
trFlux = Pick[cleanResi, mask];
trPhase = Pick[phaseFrac /@ cleanTime, mask];

odd = Pick[Transpose[{trPhase, trFlux}], Mod[trIdx, 2], 1];
even = Pick[Transpose[{trPhase, trFlux}], Mod[trIdx, 2], 0];

oddDepth  = If[Length[odd]  >= 5, 1. - Mean[odd[[All, 2]]], Missing[]];
evenDepth = If[Length[even] >= 5, 1. - Mean[even[[All, 2]]], Missing[]];
deltaOE   = If[NumberQ[oddDepth] && NumberQ[evenDepth],
               (oddDepth - evenDepth) 1.*^6, Missing[]];
Print["  odd transits N=", Length[odd], "   even transits N=", Length[even]];
Print["  odd / even depth (ppm): ",
       If[NumberQ[oddDepth], oddDepth 1.*^6, oddDepth], " / ",
       If[NumberQ[evenDepth], evenDepth 1.*^6, evenDepth]];

Export[FileNameJoin[{TESSFetch`ImageDir[], "au_mic_oddeven.png"}],
  ListPlot[Select[{odd, even}, Length[#] > 0 &],
    PlotStyle -> Take[{Directive[palette["odd"],  PointSize[0.005]],
                       Directive[palette["even"], PointSize[0.005]]},
                       Count[{odd, even}, _?(Length[#] > 0 &)]],
    PlotRange -> {{-2 dur/P, 2 dur/P}, Automatic},
    Frame -> True, ImageSize -> {720, 320},
    FrameLabel -> {"orbital phase", "normalised flux"},
    PlotLegends -> Placed[
       Take[{"odd transits", "even transits"},
            Count[{odd, even}, _?(Length[#] > 0 &)]],
       {Right, Top}],
    PlotLabel -> Style[
      "AU Mic \[LongDash] odd vs even transit depths"
      <> If[NumberQ[deltaOE],
            "  (\[CapitalDelta]_OE = " <>
            ToString[NumberForm[deltaOE, {4, 0}]] <> " ppm)", ""],
      FontFamily -> "Helvetica", FontSize -> 12]],
  "PNG", ImageResolution -> 144];
Print["    wrote au_mic_oddeven.png"];

Export[FileNameJoin[{TESSFetch`DataDir[], "au_mic_vetting.json"}],
  <|"name" -> "au_mic",
    "lsRawBestPeriod"      -> 1./lsBestF,
    "literatureRotationP"  -> 4.863,
    "literaturePlanetP"    -> 8.463,
    "blsCleanedBestPeriod" -> N @ res["best", "period"],
    "blsCleanedDepthPpm"   -> N[res["best", "depth"] 1.*^6],
    "blsCleanedDurationH"  -> N[res["best", "duration"] 24.],
    "flareMaskedCadences"  -> nFlare,
    "oddDepthPpm"          -> If[NumberQ[oddDepth], oddDepth 1.*^6, Null],
    "evenDepthPpm"         -> If[NumberQ[evenDepth], evenDepth 1.*^6, Null],
    "deltaOEppm"           -> If[NumberQ[deltaOE], deltaOE, Null]|>,
  "JSON"];

Print["\nDone."];
