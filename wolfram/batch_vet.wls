#!/usr/bin/env wolframscript
(* ::Package:: *)

(*  batch_vet.wls

    Run the full transit-detection + vetting pipeline on a list of
    TESS targets and assign each one a *confidence score* in [0, 1].
    The score is the product of four component scores that range
    from 0 (definitively rules out a planet) to 1 (passes the check
    cleanly):

       blsScore       = how strong the BLS peak is relative to the
                        SR-vs-period noise floor.
                        score = clip( (peakSR - medianSR) / (3 stdSR), 0, 1 )

       oddEvenScore   = 1 - |D_odd - D_even| / (D_odd + D_even).
                        A real planet has identical odd / even depths.

       shapeScore     = chi-square improvement of the Mandel-Agol
                        fit (with the impact parameter b bounded to
                        [0, 0.7], so a V-shaped grazing geometry
                        cannot be fit) over a flat-line null.  If a
                        V-shape (EB) dominates the data, the b<=0.7
                        model fails to reproduce it and chi-square
                        improvement is small; a real flat-bottomed
                        U-shape fits and improves chi-square a lot.
                        score = 1 - chi2_MA / chi2_flat

       centroidScore  = clip( 1 - max(S/N_col, S/N_row) / 5, 0, 1 ).
                        A real planet does not shift the photometric
                        centroid; a blended EB does.

       confidence = blsScore * oddEvenScore * shapeScore * centroidScore

    Writes
       data/candidates_report.csv
       docs/images/batch_vetting.png
*)

Get[FileNameJoin[{DirectoryName[$InputFileName], "fetcher_common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "load_lc.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "transit_lib.wl"}]];

(* ---------------------------------------------------------------- *)
(*  Per-target pipeline                                              *)
(* ---------------------------------------------------------------- *)

phaseWrap[t_, P_, t0_] := Mod[(t - t0)/P + 0.5, 1] - 0.5;

quickDetrend[lc_, hours_] := Module[{hw, trend},
  hw = Round[hours / 24. * 720];
  trend = TransitLib`SGFilter[lc["flux"], hw, 2];
  <|"trend" -> trend, "residual" -> lc["flux"] / trend|>];

vetOne[entry_Association] := Module[
  {name, sectors, pRange, sgHours, ldc, Mstar, Rstar, aRsPrior,
   aMin, aMax,
   lc, dt, res, P, t0, dur,
   depth, mask, ootMask, fluxInTr, cleanTime, cleanFlux,
   srArr, srMed, srStd, srPeak, blsScore,
   phi, trNum, odd, even, oddD, evenD, oeScore,
   bFit, shapeScore, rprs, aRs, b, fitRes,
   col, row, inCol, outCol, inRow, outRow,
   centColShift, centRowShift, sigCol, sigRow, snrCol, snrRow,
   centScore, confidence, durHours},

  name    = entry["name"];
  sectors = entry["sectors"];
  pRange  = entry["pRange"];
  sgHours = entry["sgHours"];
  ldc     = entry["ldc"];
  (* Mstar, Rstar in solar units; Kepler a/Rs prior computed once
     BLS gives us the period. *)
  Mstar = entry["Mstar"];
  Rstar = entry["Rstar"];

  Print["\n--- ", name, "  sectors=", sectors, " ---"];

  lc = LoadLC`LoadLightCurve[name, sectors];
  Print["  N cadences: ", lc["nCadences"]];

  (* SG detrend *)
  dt = quickDetrend[lc, sgHours];
  (* sigma-clip flares before BLS *)
  Module[{sig = StandardDeviation[dt["residual"]]},
    mask = Boole /@ Map[# < 1. + 5. sig &, dt["residual"]]];
  cleanTime = Pick[lc["time"], mask, 1];
  cleanFlux = Pick[dt["residual"], mask, 1];

  res = TransitLib`BLSPeriodogram[cleanTime, cleanFlux,
    ConstantArray[1., Length[cleanTime]],
    N@Range[First@pRange, Last@pRange, 0.001],
    N@Range[0.5, 5., 0.5] / 24., 300];

  P    = res["best", "period"];
  t0   = res["best", "t0"];
  dur  = res["best", "duration"];
  depth= res["best", "depth"];
  durHours = dur * 24.;

  Print["  BLS: P=", P, " d   dur=", durHours, " h   depth=", depth*1.*^6, " ppm"];

  (* Kepler-third-law a/Rs prior: pins down the transit geometry so
     b is uniquely determined, breaking the a/Rs <-> b degeneracy. *)
  aRsPrior = aOverRsKepler[P, Mstar, Rstar];
  aMin = 0.9 aRsPrior; aMax = 1.1 aRsPrior;
  Print["  Kepler a/Rs prior = ", aRsPrior, " (constrained to [",
        aMin, ", ", aMax, "])"];

  (* --- bls significance score --- *)
  srArr  = res["sr"];
  srMed  = Median[srArr];
  srStd  = StandardDeviation[srArr];
  srPeak = res["best", "sr"];
  blsScore = Clip[(srPeak - srMed) / (3. srStd + 1.*^-12), {0., 1.}];

  (* --- odd / even score --- *)
  phi = phaseWrap[lc["time"], P, t0];
  trNum = Round[(lc["time"] - t0)/P];
  Module[{inTr = Map[Abs[#] < 0.6 dur/P &, phi]},
    odd  = Pick[dt["residual"], Boole /@ MapThread[
            #1 && OddQ[#2] &, {inTr, trNum}], 1];
    even = Pick[dt["residual"], Boole /@ MapThread[
            #1 && EvenQ[#2] &, {inTr, trNum}], 1]];
  oddD  = If[Length[odd]  >= 5, 1. - Mean[odd],  Missing[]];
  evenD = If[Length[even] >= 5, 1. - Mean[even], Missing[]];
  oeScore = If[NumberQ[oddD] && NumberQ[evenD] && (oddD + evenD) > 0,
                1. - Abs[oddD - evenD] / (oddD + evenD), 0.5];
  oeScore = Clip[oeScore, {0., 1.}];
  Print["  odd N=", Length[odd], " D=", If[NumberQ[oddD], oddD*1.*^6, oddD],
        " ppm,  even N=", Length[even], " D=",
        If[NumberQ[evenD], evenD*1.*^6, evenD], " ppm   -> score=", oeScore];

  (* --- transit-shape: chi-square improvement of MA fit over flat
     line, evaluated only on cadences inside one transit duration
     of mid-transit (so the score is dominated by signal, not noisy
     baseline). --- *)
  Module[{phaseWin = 0.03, ix, tFit, yFit, rpInit, inIx, tIn, yIn,
          modelIn, chi2MA, chi2Flat},
    ix = Flatten @ Position[Abs[phi], _?(# < phaseWin &)];
    If[Length[ix] >= 50,
      tFit = lc["time"][[ix]]; yFit = dt["residual"][[ix]];
      rpInit = Sqrt[Max[Abs[depth], 1.*^-5]];
      (* Unconstrained LM fit (Mathematica's LM ignores box
         constraints in NonlinearModelFit), then post-filter: if
         the fit lands at b > 0.7, the data are V-shaped and the
         shape score is 0.  Same effect as bounding b in the
         optimizer but compatible with LM's speed. *)
      fitRes = TimeConstrained[
        NonlinearModelFit[
          Transpose[{tFit, yFit}],
          TransitLib`TransitModel[t, P, t0, r, a, bb, ldc[[1]], ldc[[2]]],
          {{r, rpInit, 0.005, 0.1},
           {a, aRsPrior, aMin, aMax},
           {bb, 0.3, 0., 0.95}},
          t, Method -> "LevenbergMarquardt", MaxIterations -> 150],
        60, $Failed];
      If[fitRes =!= $Failed,
        rprs = r /. fitRes["BestFitParameters"];
        aRs  = a /. fitRes["BestFitParameters"];
        b    = bb /. fitRes["BestFitParameters"];
        Which[
          (* fit failed numerically *)
          !NumberQ[rprs] || !NumberQ[aRs] || !NumberQ[b] ||
            aRs < 2. || aRs > 60. || rprs <= 0. || rprs > 0.3,
            Print["    fit diverged (rprs=", rprs, " aRs=", aRs,
                  " b=", b, ") -> shape=0"];
            rprs = Null; aRs = Null; b = Null; shapeScore = 0.,
          (* fit landed in V-shape regime *)
          b > 0.7,
            Print["    fit landed at b = ", b,
                  " (grazing / V-shaped) -> shape=0"];
            shapeScore = 0.,
          (* fit is in U-shape regime; evaluate chi-square *)
          True,
            inIx = Flatten @ Position[Abs[phi[[ix]]],
                                       _?(# < dur/P/2. &)];
            If[Length[inIx] >= 5,
              tIn = tFit[[inIx]]; yIn = yFit[[inIx]];
              modelIn = TransitLib`TransitModel[tIn, P, t0, rprs, aRs, b,
                                                 ldc[[1]], ldc[[2]]];
              chi2MA   = Total[(yIn - modelIn)^2];
              chi2Flat = Total[(yIn - 1.)^2];
              shapeScore = Clip[1. - chi2MA / chi2Flat, {0., 1.}],
              shapeScore = 0.]],
        rprs = rpInit; aRs = Null; b = Null; shapeScore = 0.],
      rprs = Sqrt[Max[Abs[depth], 1.*^-5]]; aRs = Null; b = Null;
      shapeScore = 0.]];
  Print["  fit: Rp/Rs=", rprs, "  a/Rs=", aRs, "  b=", b,
        "   in-transit chi2 improvement=", shapeScore];

  (* --- centroid offset --- *)
  col = lc["centroidCol"]; row = lc["centroidRow"];
  Module[{inTr = Map[Abs[#] < 0.6 dur/P &, phi],
          oot  = Map[Abs[#] > 1.2 dur/P &, phi]},
    inCol  = Pick[col, inTr, True];  outCol = Pick[col, oot, True];
    inRow  = Pick[row, inTr, True];  outRow = Pick[row, oot, True]];
  centColShift = Mean[inCol] - Mean[outCol];
  centRowShift = Mean[inRow] - Mean[outRow];
  sigCol = StandardDeviation[outCol]; sigRow = StandardDeviation[outRow];
  snrCol = Abs[centColShift] / Max[sigCol, 1.*^-9];
  snrRow = Abs[centRowShift] / Max[sigRow, 1.*^-9];
  centScore = Clip[1. - Max[snrCol, snrRow] / 5., {0., 1.}];
  Print["  centroid: col_shift=", centColShift, " px (S/N ", snrCol,
        ");  row_shift=", centRowShift, " px (S/N ", snrRow,
        ")   -> score=", centScore];

  confidence = blsScore * oeScore * shapeScore * centScore;
  Print["  >>> CONFIDENCE = ", confidence,
    "   (BLS=", blsScore, "  O/E=", oeScore,
    "  shape=", shapeScore, "  cent=", centScore, ")"];

  <|"name"          -> name,
    "sectors"       -> sectors,
    "nCadences"     -> lc["nCadences"],
    "blsPeriod"     -> P,
    "blsT0"         -> t0,
    "blsDurationH"  -> durHours,
    "blsDepthPpm"   -> depth*1.*^6,
    "blsSrPeak"     -> srPeak,
    "blsSrMedian"   -> srMed,
    "blsSrStd"      -> srStd,
    "blsScore"      -> blsScore,
    "oddDepthPpm"   -> If[NumberQ[oddD],  oddD*1.*^6,  Null],
    "evenDepthPpm"  -> If[NumberQ[evenD], evenD*1.*^6, Null],
    "oeScore"       -> oeScore,
    "fitRprs"       -> rprs, "fitARs" -> aRs, "fitB" -> b,
    "shapeScore"    -> shapeScore,
    "centColShiftPx"-> centColShift, "centColSnr" -> snrCol,
    "centRowShiftPx"-> centRowShift, "centRowSnr" -> snrRow,
    "centroidScore" -> centScore,
    "confidence"    -> confidence|>
];

(* ---------------------------------------------------------------- *)
(*  Targets                                                          *)
(*
   ldc = {u1, u2} quadratic limb-darkening coefficients for a TESS
   bandpass, looked up from Claret tables for the host's spectral
   type (G2 V uses ~0.39, 0.28; M dwarfs ~0.27, 0.46).
   pRange in days; sgHours = SG window in hours.                    *)
(* ---------------------------------------------------------------- *)

(* Per-target stellar mass and radius (in solar units), used to
   compute the Kepler-third-law a/Rs prior.  This pins down the
   transit geometry and breaks the a/Rs <-> b degeneracy that
   would otherwise send small-planet fits to b ~ 0.85.
   Sources: Pi Men (Huang+18); WASP-126 (Maxted+16); TOI-540
   (Ment+21); TOI-561 (Brinkman+23); TOI-700 (Gilbert+20);
   AU Mic (Plavchan+20). *)
targets = {
  <|"name" -> "pi_men",   "sectors" -> {1, 4, 12, 13, 27, 28, 34},
    "pRange" -> {1., 14.}, "sgHours" -> 6.0,
    "Mstar" -> 1.094, "Rstar" -> 1.149, "ldc" -> {0.39, 0.28}|>,
  <|"name" -> "wasp_126", "sectors" -> {1},
    "pRange" -> {1., 8.}, "sgHours" -> 4.0,
    "Mstar" -> 1.122, "Rstar" -> 1.245, "ldc" -> {0.45, 0.20}|>,
  <|"name" -> "toi_540",  "sectors" -> {4},
    "pRange" -> {0.5, 5.}, "sgHours" -> 3.0,
    "Mstar" -> 0.159, "Rstar" -> 0.190, "ldc" -> {0.30, 0.40}|>,
  <|"name" -> "toi_561",  "sectors" -> {8},
    "pRange" -> {0.4, 14.}, "sgHours" -> 6.0,
    "Mstar" -> 0.806, "Rstar" -> 0.832, "ldc" -> {0.50, 0.20}|>,
  <|"name" -> "toi_700",  "sectors" -> {3},
    "pRange" -> {0.5, 13.}, "sgHours" -> 3.0,
    "Mstar" -> 0.416, "Rstar" -> 0.420, "ldc" -> {0.30, 0.40}|>,
  <|"name" -> "au_mic",   "sectors" -> {1},
    "pRange" -> {5., 12.}, "sgHours" -> 12.0,
    "Mstar" -> 0.50,  "Rstar" -> 0.75,  "ldc" -> {0.27, 0.46}|>
};

aOverRsKepler[Pdays_, MstarSolar_, RstarSolar_] := Module[
  {aAU, yr = 365.25, rSunAU = 4.65*^-3},
  aAU = (MstarSolar (Pdays/yr)^2)^(1./3.);
  aAU / (rSunAU RstarSolar)];

TESSFetch`Banner["Batch TOI vetting"];

results = vetOne /@ targets;

(* CSV report *)
csvHeader = {"name", "sectors", "P_d", "t0", "dur_h", "depth_ppm",
             "bls_score", "oe_score", "shape_score", "centroid_score",
             "confidence", "fit_Rp/Rs", "fit_a/Rs", "fit_b",
             "odd_ppm", "even_ppm", "cent_col_snr", "cent_row_snr"};
(* CSV-safe numeric formatter: NumberForm[...] passed straight to
   Export["...", "CSV"] serialises as the literal string
   "-NumberForm-" because Export does not unwrap the head.  Wrap in
   ToString so the formatted string lands in the CSV cell. *)
fmt[x_, p_:{4, 3}] := If[NumberQ[x], ToString @ NumberForm[x, p], "NA"];

csvRow[r_] := {r["name"],
   StringRiffle[ToString /@ r["sectors"], "-"],
   fmt[r["blsPeriod"], {6, 4}],
   fmt[r["blsT0"], {6, 4}],
   fmt[r["blsDurationH"], {4, 2}],
   fmt[r["blsDepthPpm"], {5, 0}],
   fmt[r["blsScore"], {3, 2}],
   fmt[r["oeScore"], {3, 2}],
   fmt[r["shapeScore"], {3, 2}],
   fmt[r["centroidScore"], {3, 2}],
   fmt[r["confidence"], {4, 3}],
   fmt[r["fitRprs"], {4, 3}],
   fmt[r["fitARs"], {4, 2}],
   fmt[r["fitB"], {3, 2}],
   fmt[r["oddDepthPpm"], {5, 0}],
   fmt[r["evenDepthPpm"], {5, 0}],
   fmt[r["centColSnr"], {3, 2}],
   fmt[r["centRowSnr"], {3, 2}]};

Export[FileNameJoin[{TESSFetch`DataDir[], "candidates_report.csv"}],
  Prepend[csvRow /@ results, csvHeader], "CSV"];
Print["\nwrote candidates_report.csv"];

(* ---------- Figure: top = total confidence bars, bottom = score heatmap ---------- *)

sorted = SortBy[results, -#["confidence"] &];
namesOrd = #["name"]       & /@ sorted;
confOrd  = #["confidence"] & /@ sorted;
testNames = {"BLS sig.", "odd/even", "shape", "centroid"};
testKeys  = {"blsScore", "oeScore", "shapeScore", "centroidScore"};
scoreGrid = Table[r[k], {r, sorted}, {k, testKeys}];
                                              (* rows = target, cols = test *)

(* Heat-map cell: colour from red (0) -> yellow (0.5) -> green (1),
   with the score number printed inside in white or black depending
   on luminance. *)
heatColor[x_] := Blend[{
    {0., RGBColor[0.80, 0.20, 0.20]},
    {0.5, RGBColor[0.95, 0.85, 0.30]},
    {1., RGBColor[0.20, 0.65, 0.30]}}, Clip[x, {0., 1.}]];

cellLabelColor[x_] := If[0.25 < x < 0.75, Black, White];

heatCell[x_, y_, score_] := {
  EdgeForm[Directive[White, Thickness[0.003]]],
  heatColor[score],
  Rectangle[{x, y}, {x + 1, y + 1}],
  Black,
  Text[Style[NumberForm[N@score, {3, 2}], FontSize -> 16,
        FontFamily -> "Helvetica", FontWeight -> Bold,
        FontColor -> cellLabelColor[score]],
       {x + 0.5, y + 0.5}]};

ntar = Length[sorted];
ntest = Length[testNames];

heatGrid = Graphics[{
   (* Cells *)
   Table[heatCell[c - 1, ntar - r, scoreGrid[[r, c]]],
     {r, ntar}, {c, ntest}],
   (* Column headers along the top *)
   Black,
   Table[Text[Style[testNames[[c]], FontSize -> 12, FontFamily -> "Helvetica",
                    FontWeight -> Bold],
              {c - 0.5, ntar + 0.5}],
     {c, ntest}],
   (* Row headers along the left, with composite confidence in parentheses *)
   Table[Text[Style[
       sorted[[r, "name"]] <> "  (conf = " <>
         ToString[NumberForm[sorted[[r, "confidence"]], {3, 2}]] <> ")",
       FontSize -> 12, FontFamily -> "Helvetica"],
     {-0.1, ntar - r + 0.5}, {1, 0}],
     {r, ntar}]},
   ImageSize -> {720, 60 ntar + 60},
   PlotRange -> {{-3.5, ntest + 0.2}, {-0.4, ntar + 1.1}},
   AspectRatio -> Automatic,
   PlotLabel -> Style[
     "Component breakdown  (cell colour: red = fails, yellow = "
     <> "marginal, green = passes)",
     FontFamily -> "Helvetica", FontSize -> 12,
     FontColor -> GrayLevel[0.3]]];

confBars = BarChart[confOrd,
   ChartLabels -> namesOrd, ChartStyle -> ColorData[97],
   Frame -> {True, True, False, False},
   FrameLabel -> {None, "confidence  =  s_BLS \[Times] s_OE \[Times] s_shape \[Times] s_cent"},
   PlotRange -> {0, 1.05}, ImageSize -> {720, 280},
   PlotLabel -> Style["Candidate confidence scores",
      FontFamily -> "Helvetica", FontSize -> 14, FontWeight -> Bold],
   LabelingFunction -> Function[Placed[
      Style[NumberForm[#, {3, 2}], 11], Above]]];

Export[FileNameJoin[{TESSFetch`ImageDir[], "batch_vetting.png"}],
  GraphicsColumn[{confBars, heatGrid},
    ImageSize -> {720, 280 + 60 ntar + 100},
    Spacings -> 12],
  "PNG", ImageResolution -> 144];
Print["wrote batch_vetting.png"];

(* JSON for the notebook to pick up *)
Export[FileNameJoin[{TESSFetch`DataDir[], "candidates_report.json"}],
   results, "JSON"];

Print["\nDone."];
