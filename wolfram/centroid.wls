#!/usr/bin/env wolframscript
(* ::Package:: *)

(*  centroid.wls

    Phase-fold the photometric centroid (MOM_CENTR1, MOM_CENTR2) at
    the BLS-recovered period for each target.

    *Real planet*: the planet is much smaller than the photometric
        aperture, so the centroid of the aperture-integrated PSF
        stays put.  The phase-folded centroid trace should be flat
        (zero shift) within the per-cadence centroid noise.

    *Blended eclipsing binary*: a fainter EB inside the aperture
        contributes a fraction of the total flux.  When the EB
        eclipses, the *centre of light* of the aperture jumps by an
        amount

            \[Delta]x \[Approximate] (\[Delta]F / F_target) \[Times] d_blend

        where \[Delta]F/F is the eclipse depth and d_blend is the
        target-blend separation.  Even a 0.5-arcsecond unresolved
        companion produces a detectable cadence-level centroid shift
        when the EB is the dominant variability source.

    *Starspot fake*: rotating spots do shift the photometric
        centroid (the bright hemisphere wobbles around as the spot
        rotates in and out of view) but the shift is *quasi-
        sinusoidal* in time, not correlated with any particular
        \"transit\" phase.  Phase-folding at the BLS \"period\"
        therefore gives a roughly flat trace, sometimes with a
        random offset.

    Writes
       docs/images/centroid_<name>.png         (flux + centroid_col + centroid_row
                                                phase-folded panels)
       data/centroid_<name>.json               (mean in-transit shifts and
                                                significance) *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "fetcher_common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "load_lc.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "transit_lib.wl"}]];

palette = <|"flux" -> RGBColor[0.0, 0.45, 0.85],
            "col"  -> RGBColor[0.85, 0.45, 0.0],
            "row"  -> RGBColor[0.7, 0.0, 0.7]|>;

phaseWrap[t_, P_, t0_] := Mod[(t - t0)/P + 0.5, 1] - 0.5;

binBy[phi_, y_, nbins_] := Module[{idx, gr, edges, mids, ys, es},
  edges = Subdivide[Min[phi], Max[phi], nbins];
  idx = Clip[Floor[(phi - Min[phi])/(Max[phi]-Min[phi]) nbins] + 1, {1, nbins}];
  gr = GroupBy[Range[Length[phi]], idx[[#]] &];
  mids = (Most[edges] + Rest[edges])/2.;
  ys = Table[Module[{ix = Lookup[gr, b, {}]},
    If[Length[ix] >= 2, Mean[y[[ix]]], $Failed]], {b, nbins}];
  es = Table[Module[{ix = Lookup[gr, b, {}]},
    If[Length[ix] >= 2,
       StandardDeviation[y[[ix]]] / Sqrt[Length[ix]], $Failed]],
    {b, nbins}];
  Select[Transpose[{mids, ys, es}], FreeQ[#, $Failed] &]];

centroidPanel[label_, mids_, vals_, errs_, color_, refLine_] :=
  Show[
    ListLinePlot[Transpose[{mids, vals}],
      PlotStyle -> Directive[GrayLevel[0.6], Thickness[0.001]],
      InterpolationOrder -> 0],
    ListPlot[Transpose[{mids, vals}],
      PlotStyle -> Directive[color, PointSize[0.005]]],
    Frame -> True, FrameLabel -> {"orbital phase", label},
    PlotRange -> {{-0.05, 0.05}, All}, ImageSize -> {720, 200},
    GridLines -> {{0.}, {0.}}, GridLinesStyle -> Directive[Gray, Dashed]];

runCentroid[name_, sectors_, period_, t0_, durHours_, nbins_:120] :=
  Module[{lc, phi, ord, bF, bC, bR, depthRow, depthCol, sigC, sigR,
          inMask, outMask, png},
  lc = LoadLC`LoadLightCurve[name, sectors];
  phi = phaseWrap[lc["time"], period, t0];
  bF = binBy[phi, lc["flux"], nbins];
  bC = binBy[phi, lc["centroidCol"], nbins];
  bR = binBy[phi, lc["centroidRow"], nbins];
  (* In-transit shift: mean centroid within \[PlusMinus](duration/2P) of phase 0,
     minus mean centroid in the out-of-transit baseline. *)
  inMask  = Map[Abs[#] < 0.6 durHours/24./period &, phi];
  outMask = Map[Abs[#] > 1.2 durHours/24./period &, phi];
  depthCol = Mean @ Pick[lc["centroidCol"], inMask, True]
           - Mean @ Pick[lc["centroidCol"], outMask, True];
  depthRow = Mean @ Pick[lc["centroidRow"], inMask, True]
           - Mean @ Pick[lc["centroidRow"], outMask, True];
  sigC = StandardDeviation @ Pick[lc["centroidCol"], outMask, True];
  sigR = StandardDeviation @ Pick[lc["centroidRow"], outMask, True];
  png = FileNameJoin[{TESSFetch`ImageDir[], "centroid_" <> name <> ".png"}];
  Module[{fluxPanel, colPanel, rowPanel},
    fluxPanel = Show[
      centroidPanel["flux", bF[[All, 1]], bF[[All, 2]],
                    bF[[All, 3]], palette["flux"], 1.],
      PlotLabel -> Style[
        name <> "  \[LongDash]  flux + centroid, phase-folded at P = " <>
        ToString[NumberForm[period, {6, 4}]] <> " d",
        FontFamily -> "Helvetica", FontSize -> 12, FontWeight -> Bold]];
    colPanel = centroidPanel["centroid col [px]", bC[[All, 1]],
                    bC[[All, 2]], bC[[All, 3]], palette["col"], 0.];
    rowPanel = centroidPanel["centroid row [px]", bR[[All, 1]],
                    bR[[All, 2]], bR[[All, 3]], palette["row"], 0.];
    Export[png,
      GraphicsColumn[{fluxPanel, colPanel, rowPanel},
        ImageSize -> {720, 660}, Spacings -> 4],
      "PNG", ImageResolution -> 144]];
  Print["  ", name, "   P = ", period, "  dur = ", durHours, " h"];
  Print["    centroid col shift = ", N@depthCol, " px  (\[Sigma]_oot = ", N@sigC,
        ", S/N = ", N[Abs[depthCol] / Max[sigC, 1.*^-9]], ")"];
  Print["    centroid row shift = ", N@depthRow, " px  (\[Sigma]_oot = ", N@sigR,
        ", S/N = ", N[Abs[depthRow] / Max[sigR, 1.*^-9]], ")"];
  Export[FileNameJoin[{TESSFetch`DataDir[], "centroid_" <> name <> ".json"}],
    <|"name" -> name, "period" -> period, "t0" -> t0,
      "centroidColShiftPx" -> N@depthCol,
      "centroidRowShiftPx" -> N@depthRow,
      "sigmaColPx" -> N@sigC, "sigmaRowPx" -> N@sigR,
      "snrCol" -> N[Abs[depthCol] / Max[sigC, 1.*^-9]],
      "snrRow" -> N[Abs[depthRow] / Max[sigR, 1.*^-9]]|>,
    "JSON"];
  Print["    wrote ", FileNameTake[png]]];

TESSFetch`Banner["Centroid-offset vetting"];

(* Pi Men: 7 sectors, BLS period from best_pi_men.json, duration from fit. *)
Module[{best},
  best = Import[FileNameJoin[{TESSFetch`DataDir[], "best_pi_men.json"}], "JSON"];
  runCentroid["pi_men", {1, 4, 12, 13, 27, 28, 34},
    "blsPeriod" /. best, "blsT0" /. best,
    ("blsDuration" /. best) * 24.]];

(* AU Mic: feed the BLS-best period found in candidate.wls (9.59 d,
   the suspect peak the vetting checklist rejects).  A real planet
   would show centroid SNR ~ 0; if this peak is from a blended EB
   we should see > 3sigma centroid shift. *)
Module[{best},
  best = Import[FileNameJoin[{TESSFetch`DataDir[], "au_mic_vetting.json"}], "JSON"];
  runCentroid["au_mic", {1},
    "blsCleanedBestPeriod" /. best,
    Mod[3.190, "blsCleanedBestPeriod" /. best],
    "blsCleanedDurationH" /. best]];

Print["\nDone."];
