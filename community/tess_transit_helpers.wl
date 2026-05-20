(* ::Package:: *)

(*  tess_transit_helpers.wl

    Companion package for community/tess_transit.nb.  Drop this file
    in the same directory as the notebook and load with

        SetDirectory[NotebookDirectory[]];
        Get["tess_transit_helpers.wl"];

    Self-contained: no other .wl files required.  Implements
    everything the notebook calls:

       SGKernel              Savitzky-Golay smoothing kernel
       SGFilter              1-D SG smoothing (length-preserving)
       BLSPeriodogram        Box-Least-Squares period search (compiled)
       LombScarglePeriodogram   Press-Rybicki normalised LS
       MandelAgolUniform     uniform-LD analytic transit model
       MandelAgolQuadratic   quadratic-LD small-planet limit
       ProjectedSeparation   z(t) for a circular orbit
       TransitModel          full LD + orbit composition
       PhaseFold             wrap times onto [-0.5, 0.5] phase
       DetrendSG             SG detrend + iterative transit-masked refit
       FetchTESSLightCurve   pull a SPOC light-curve FITS from MAST
       LoadLightCurveCSV     read the tidy CSV used by the pipeline
       KeplerAOverRs         a/Rs from Kepler's third law
       OddEvenDepths         odd vs even mean depths at the BLS period
       CentroidShift         in-transit photometric centroid offset
       BatchVet              full batch-vetting pipeline -> confidence
*)

BeginPackage["TESSTransit`"];

(* Capture the directory containing this file at load time so that
   LoadLightCurveCSV can find data/*.csv relative to the package
   location.  $InputFileName is only valid while the file is being
   read, so we save it as a package-private value. *)
$pkgDir = If[StringQ[$InputFileName] && $InputFileName =!= "",
   DirectoryName[$InputFileName],
   Quiet @ DirectoryName @ NotebookFileName[]];

SGKernel::usage = "SGKernel[r, p] returns the 1D Savitzky-Golay smoothing kernel of half-width r, polynomial degree p.";
SGFilter::usage = "SGFilter[data, r, p] applies a Savitzky-Golay smoother of half-width r, polynomial degree p, preserving length.";
BLSPeriodogram::usage = "BLSPeriodogram[t, y, w, periods, durations, nbins] runs Box-Least-Squares (Kovacs+ 2002).";
LombScarglePeriodogram::usage = "LombScarglePeriodogram[t, y, freqs] computes the Press-Rybicki normalised LS power.";
MandelAgolUniform::usage = "MandelAgolUniform[z, p] returns the uniform-LD transit flux at separation z, ratio p.";
MandelAgolQuadratic::usage = "MandelAgolQuadratic[z, p, u1, u2] returns the small-planet quadratic-LD transit flux.";
ProjectedSeparation::usage = "ProjectedSeparation[t, P, t0, aRs, b] returns z(t) for a circular orbit.";
TransitModel::usage = "TransitModel[t, P, t0, rprs, aRs, b, u1, u2] returns the normalised Mandel-Agol transit flux.";
PhaseFold::usage = "PhaseFold[t, P, t0] wraps t onto orbital phase in [-0.5, 0.5] centred at mid-transit.";
DetrendSG::usage = "DetrendSG[time, flux, windowHours] returns <|trend, residual|> using SG-degree-2 smoothing.";
FetchTESSLightCurve::usage = "FetchTESSLightCurve[uri, dest] pulls a SPOC light-curve FITS from MAST.";
LoadLightCurveCSV::usage = "LoadLightCurveCSV[name, sectors] reads the project's tidy CSV(s).";
KeplerAOverRs::usage = "KeplerAOverRs[Pdays, Mstar, Rstar] returns a/Rs from Kepler's third law (solar units).";
OddEvenDepths::usage = "OddEvenDepths[t, y, P, t0, durationDays] returns {Dodd, Deven} mean depths.";
CentroidShift::usage = "CentroidShift[t, centroid, P, t0, durationDays] returns the in-transit centroid shift and S/N.";
BatchVet::usage = "BatchVet[targets] runs the full vetting pipeline (BLS + odd/even + shape + centroid) and returns Associations with a confidence score in [0, 1].";

LoadLightCurveCSV::nofile = "Could not find tidy CSV `1` (run wolfram/fetch_lightcurve.wls to generate it).";

Begin["`Private`"];

(* ============================================================== *)
(*  1. Savitzky-Golay smoother                                      *)
(* ============================================================== *)

SGKernel[r_Integer, p_Integer] := SGKernel[r, p] = Module[{xs, X},
  xs = N[Range[-r, r]] / r;
  X  = Table[If[k == 0, 1., xs[[#]]^k] & /@ Range[Length[xs]],
             {k, 0, p}] // Transpose;
  First @ (Inverse[Transpose[X] . X] . Transpose[X])];

SGFilter[data_List, r_Integer, p_Integer] := Module[{k, padded},
  k = SGKernel[r, p];
  padded = Join[Reverse[data[[2 ;; r + 1]]], data,
                Reverse[data[[-r - 1 ;; -2]]]];
  ListConvolve[k, padded]];

DetrendSG[time_List, flux_List, windowHours_, polyOrder_:2] := Module[
  {hw, trend},
  hw = Round[windowHours / 24. * 720];     (* 2-min TESS cadence *)
  trend = SGFilter[N@flux, hw, polyOrder];
  <|"trend" -> trend, "residual" -> N[flux] / trend,
    "windowHours" -> windowHours, "halfWidth" -> hw|>];

(* ============================================================== *)
(*  2. Box-Least-Squares (compiled inner loop)                      *)
(* ============================================================== *)

blsCompiled = Compile[
  {{t, _Real, 1}, {ynorm, _Real, 1}, {w, _Real, 1},
   {periods, _Real, 1}, {durations, _Real, 1}, {nbins, _Integer}},
  Module[{nT = Length[t], nP = Length[periods], nD = Length[durations],
          out, sBin, rBin, sCum, rCum, P, idx, phaseI,
          srMax, bestStart, bestWidth, bestDur, wTrans, ss, rr, sr},
    out = Table[0., {nP}, {4}];
    Do[
      P = periods[[ip]];
      sBin = Table[0., {nbins}];
      rBin = Table[0., {nbins}];
      Do[
        phaseI = t[[i]] - Floor[t[[i]]/P] P;
        idx = Floor[phaseI / P * nbins] + 1;
        If[idx > nbins, idx = nbins];
        If[idx < 1, idx = 1];
        sBin[[idx]] += w[[i]];
        rBin[[idx]] += w[[i]] ynorm[[i]],
        {i, 1, nT}];
      srMax = -1.; bestStart = 1; bestWidth = 1; bestDur = 0.;
      Do[
        wTrans = Round[durations[[id]] / P * nbins];
        If[wTrans < 1, wTrans = 1];
        If[wTrans > nbins, wTrans = nbins];
        sCum = Table[0., {nbins + 1}];
        rCum = Table[0., {nbins + 1}];
        Do[sCum[[j + 1]] = sCum[[j]] + sBin[[j]];
           rCum[[j + 1]] = rCum[[j]] + rBin[[j]],
          {j, 1, nbins}];
        Do[
          If[j + wTrans - 1 <= nbins,
            ss = sCum[[j + wTrans]] - sCum[[j]];
            rr = rCum[[j + wTrans]] - rCum[[j]],
            ss = sCum[[nbins + 1]] - sCum[[j]] +
                 sCum[[j + wTrans - nbins]];
            rr = rCum[[nbins + 1]] - rCum[[j]] +
                 rCum[[j + wTrans - nbins]]];
          (* Restrict to flux deficits (transit dips, not bumps). *)
          If[ss > 0. && ss < 1. && rr < 0.,
            sr = rr*rr / (ss (1. - ss));
            If[sr > srMax,
              srMax = sr; bestStart = j;
              bestWidth = wTrans; bestDur = durations[[id]]]],
          {j, 1, nbins}],
        {id, 1, nD}];
      out[[ip, 1]] = Sqrt[If[srMax > 0., srMax, 0.]];
      out[[ip, 2]] = N@bestStart;
      out[[ip, 3]] = N@bestWidth;
      out[[ip, 4]] = bestDur,
      {ip, 1, nP}];
    out],
  CompilationTarget -> "C", RuntimeOptions -> "Speed"];

BLSPeriodogram[t_List, y_List, w_List,
   periods_List, durations_List, nbins_Integer:200] := Module[
  {wn, yMean, yNorm, raw, srArr, idx, P, bestStart, bestWidth, bestDur,
   bestPhi, bestT0, bestDepth},
  wn = N[w / Total[w]];
  yMean = Total[wn * y];
  yNorm = N[y - yMean];
  raw = blsCompiled[N[t], yNorm, wn, N[periods], N[durations], nbins];
  srArr = raw[[All, 1]];
  idx = First @ Ordering[srArr, -1];
  P = periods[[idx]];
  bestStart = Round[raw[[idx, 2]]];
  bestWidth = Round[raw[[idx, 3]]];
  bestDur   = raw[[idx, 4]];
  bestPhi = (bestStart - 1 + bestWidth/2.) / nbins;
  bestT0 = Mod[bestPhi * P, P];
  Module[{phi, idx2, mask, ss, rr},
    phi  = Mod[N[t], P] / P;
    idx2 = Floor[phi nbins] + 1;
    mask = Table[Mod[bestStart + k - 2, nbins] + 1, {k, bestWidth}];
    ss = Total[wn[[Flatten@Position[idx2, Alternatives @@ mask]]]];
    rr = Total[(wn yNorm)[[Flatten@Position[idx2, Alternatives @@ mask]]]];
    bestDepth = If[ss > 0., -rr / ss / yMean, 0.]];
  <|"periods" -> N[periods], "sr" -> srArr,
    "best" -> <|"period" -> P, "t0" -> bestT0,
                "duration" -> bestDur,
                "depth" -> bestDepth, "sr" -> srArr[[idx]]|>|>];

(* ============================================================== *)
(*  3. Lomb-Scargle (Press-Rybicki normalised)                      *)
(* ============================================================== *)

LombScarglePeriodogram[t_List, y_List, freqs_List] := Module[
  {ybar, dy, var, norm, omega, tau, ct, st, c, s, num1, den1, num2, den2},
  ybar = Mean[N@y];
  dy = N[y] - ybar;
  var = Variance[dy];
  norm = If[var > 0., 1./(2. var), 0.];
  Table[
    omega = 2 Pi f;
    ct = Cos[2 omega t]; st = Sin[2 omega t];
    tau = ArcTan[Total[ct], Total[st]] / (2 omega);
    c = Cos[omega (t - tau)]; s = Sin[omega (t - tau)];
    num1 = (Total[dy c])^2; den1 = Total[c^2];
    num2 = (Total[dy s])^2; den2 = Total[s^2];
    norm (num1/den1 + num2/den2),
    {f, N@freqs}]];

(* ============================================================== *)
(*  4. Mandel-Agol transit model                                    *)
(* ============================================================== *)

(* Uniform-disc occultation overlap area (Mandel & Agol 2002 eq. 1). *)
overlapArea[z_?NumericQ, p_?NumericQ] := Which[
  z >= 1 + p, 0.,
  z <= p - 1, Pi,
  z <= 1 - p, Pi p^2,
  True, Module[{kp, kz, k1},
    kp = ArcCos[(1 - p^2 + z^2) / (2 z)];
    kz = ArcCos[(p^2 + z^2 - 1) / (2 p z)];
    k1 = Sqrt[Max[0., (4 z^2 - (1 + z^2 - p^2)^2)/4.]];
    p^2 kz + kp - k1]];

MandelAgolUniform[z_?NumericQ, p_?NumericQ] :=
  1. - overlapArea[N@z, N@p] / Pi;
MandelAgolUniform[zs_List, p_?NumericQ] :=
  MandelAgolUniform[#, p] & /@ zs;

(* Quadratic-LD small-planet expansion (Mandel-Agol 2002 section 4). *)
mu0[z_?NumericQ] := If[z < 1, Sqrt[1 - z^2], 0.];
omegaQuad[u1_, u2_] := 1. - u1/3. - u2/6.;

MandelAgolQuadratic[z_?NumericQ, p_?NumericQ, u1_, u2_] :=
  Which[
    N@z >= 1 + p, 1.,
    N@z <= 1 - p,
      1. - p^2 (1. - u1 (1. - mu0[N@z]) - u2 (1. - mu0[N@z])^2)
              / omegaQuad[u1, u2],
    True,
    Module[{xi, fIn},
      xi = (N@z - (1 - p)) / (2 p);
      fIn = 1. - p^2 (1. - u1 (1. - mu0[1. - p])
                           - u2 (1. - mu0[1. - p])^2)
                      / omegaQuad[u1, u2];
      fIn (1. - xi) + 1. xi]];
MandelAgolQuadratic[zs_List, p_, u1_, u2_] :=
  MandelAgolQuadratic[#, p, u1, u2] & /@ zs;

ProjectedSeparation[t_, period_, t0_, aRs_, b_] := Module[
  {phase = 2 Pi (t - t0) / period},
  Sqrt[(aRs Sin[phase])^2 + (b Cos[phase])^2]];

TransitModel[t_, period_, t0_, rprs_, aRs_, b_, u1_, u2_] := Module[
  {z = ProjectedSeparation[t, period, t0, aRs, b]},
  If[u1 == 0. && u2 == 0.,
    MandelAgolUniform[z, rprs],
    MandelAgolQuadratic[z, rprs, u1, u2]]];

PhaseFold[t_, P_, t0_] := Mod[(t - t0)/P + 0.5, 1] - 0.5;

KeplerAOverRs[Pdays_, MstarSolar_, RstarSolar_] := Module[
  {aAU, yr = 365.25, rSunAU = 4.65*^-3},
  aAU = (MstarSolar (Pdays/yr)^2)^(1./3.);
  aAU / (rSunAU RstarSolar)];

(* ============================================================== *)
(*  5. Data I/O                                                     *)
(* ============================================================== *)

FetchTESSLightCurve[uri_String, dest_String] := Module[{resp},
  resp = URLRead @ HTTPRequest[
    "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/"
      <> uri];
  If[FailureQ[resp] || resp["StatusCode"] != 200, Return[$Failed]];
  BinaryWrite[dest, resp["BodyBytes"]]; Close[dest];
  <|"savedTo" -> dest, "bytes" -> FileByteCount[dest]|>];

LoadLightCurveCSV[name_String, sector_Integer] := Module[
  {repoRoot, csv, rows, t, f, e, c1, c2, med, mc1, mc2},
  (* The package lives in community/, so data/ is one directory up.
     We tried that first; if it isn't there we look next to the
     package itself (community/data/) as a fallback for readers who
     downloaded only the community/ folder. *)
  repoRoot = ParentDirectory @ TESSTransit`$pkgDir;
  csv = FileNameJoin[{repoRoot, "data", "lc_" <> name <> "_s" <>
        StringPadLeft[ToString[sector], 2, "0"] <> ".csv"}];
  If[!FileExistsQ[csv],
    csv = FileNameJoin[{TESSTransit`$pkgDir, "data",
      "lc_" <> name <> "_s" <>
      StringPadLeft[ToString[sector], 2, "0"] <> ".csv"}]];
  If[!FileExistsQ[csv],
    Message[LoadLightCurveCSV::nofile, csv]; Return[$Failed]];
  rows = Rest @ Import[csv, "CSV"];
  t = rows[[All, 1]]; f = rows[[All, 2]]; e = rows[[All, 3]];
  c1 = rows[[All, 5]]; c2 = rows[[All, 6]];
  med = Median[f]; mc1 = Median[c1]; mc2 = Median[c2];
  <|"time" -> N@t, "flux" -> N[f/med], "fluxErr" -> N[e/med],
    "centroidCol" -> N[c1 - mc1], "centroidRow" -> N[c2 - mc2],
    "sector" -> sector|>];

LoadLightCurveCSV[name_String, sectors_List] := Module[
  {parts, sorted},
  parts = LoadLightCurveCSV[name, #] & /@ sectors;
  sorted = SortBy[parts, First @* Lookup["time"]];
  <|"target"   -> name,
    "sectors"  -> sectors,
    "time"     -> Join @@ (#["time"] & /@ sorted),
    "flux"     -> Join @@ (#["flux"] & /@ sorted),
    "fluxErr"  -> Join @@ (#["fluxErr"] & /@ sorted),
    "centroidCol" -> Join @@ (#["centroidCol"] & /@ sorted),
    "centroidRow" -> Join @@ (#["centroidRow"] & /@ sorted),
    "nCadences" -> Length[Join @@ (#["time"] & /@ sorted)]|>];

(* ============================================================== *)
(*  6. Vetting components                                           *)
(* ============================================================== *)

OddEvenDepths[t_List, y_List, P_, t0_, durationDays_] := Module[
  {phi, trIdx, inTr, odd, even},
  phi = PhaseFold[t, P, t0];
  trIdx = Round[(t - t0)/P];
  inTr = Map[Abs[#] < 0.6 durationDays/P &, phi];
  odd  = Pick[y, MapThread[#1 && OddQ[#2]  &, {inTr, trIdx}], True];
  even = Pick[y, MapThread[#1 && EvenQ[#2] &, {inTr, trIdx}], True];
  <|"nOdd"  -> Length[odd], "nEven" -> Length[even],
    "Dodd"  -> If[Length[odd]  >= 5, 1. - Mean[odd],  Missing[]],
    "Deven" -> If[Length[even] >= 5, 1. - Mean[even], Missing[]]|>];

CentroidShift[t_List, centroid_List, P_, t0_, durationDays_] := Module[
  {phi, inMask, outMask, inVals, outVals, shift, sigma},
  phi = PhaseFold[t, P, t0];
  inMask  = Map[Abs[#] < 0.6 durationDays/P &, phi];
  outMask = Map[Abs[#] > 1.2 durationDays/P &, phi];
  inVals  = Pick[centroid, inMask, True];
  outVals = Pick[centroid, outMask, True];
  shift = Mean[inVals] - Mean[outVals];
  sigma = StandardDeviation[outVals];
  <|"shift" -> shift, "sigma" -> sigma,
    "snr" -> Abs[shift] / Max[sigma, 1.*^-9]|>];

(* ============================================================== *)
(*  7. Batch vetter -- end-to-end pipeline + confidence score       *)
(* ============================================================== *)

(* Each entry must have name, sectors, pRange, sgHours, ldc,
   Mstar, Rstar.  See community/build_notebook.wls for an example
   list of six targets the notebook uses. *)

BatchVet[targets_List] := Map[vetOne, targets];

vetOne[entry_Association] := Module[
  {name, sectors, pRange, sgHours, ldc, Mstar, Rstar,
   lc, dt, sig, mask, cleanTime, cleanFlux, res, P, t0, dur, depth,
   srArr, srMed, srStd, srPeak, blsScore,
   phi, oe, oddD, evenD, oeScore,
   aRsPrior, aMin, aMax, phaseWin, ix, tFit, yFit, rpInit,
   fitRes, rprs, aRs, b, inIx, modelIn, chi2MA, chi2Flat, shapeScore,
   ct, snrMax, centScore, confidence, durH},
  name = entry["name"]; sectors = entry["sectors"];
  pRange = entry["pRange"]; sgHours = entry["sgHours"];
  ldc = entry["ldc"]; Mstar = entry["Mstar"]; Rstar = entry["Rstar"];
  lc = LoadLightCurveCSV[name, sectors];
  dt = DetrendSG[lc["time"], lc["flux"], sgHours];
  sig = StandardDeviation[dt["residual"]];
  mask = Boole /@ Map[# < 1. + 5. sig &, dt["residual"]];
  cleanTime = Pick[lc["time"], mask, 1];
  cleanFlux = Pick[dt["residual"], mask, 1];
  res = BLSPeriodogram[cleanTime, cleanFlux,
    ConstantArray[1., Length[cleanTime]],
    N@Range[First@pRange, Last@pRange, 0.001],
    N@Range[0.5, 5., 0.5]/24., 300];
  P = res["best", "period"];  t0 = res["best", "t0"];
  dur = res["best", "duration"]; depth = res["best", "depth"];
  durH = dur * 24.;
  srArr = res["sr"]; srMed = Median[srArr]; srStd = StandardDeviation[srArr];
  srPeak = res["best", "sr"];
  blsScore = Clip[(srPeak - srMed) / (3. srStd + 1.*^-12), {0., 1.}];

  (* odd/even *)
  oe = OddEvenDepths[lc["time"], dt["residual"], P, t0, dur];
  oddD = oe["Dodd"]; evenD = oe["Deven"];
  oeScore = If[NumberQ[oddD] && NumberQ[evenD] && (oddD + evenD) > 0,
              Clip[1. - Abs[oddD - evenD] / (oddD + evenD), {0., 1.}],
              0.5];

  (* shape: Kepler-prior MA fit, b <= 0.7 cutoff *)
  aRsPrior = KeplerAOverRs[P, Mstar, Rstar];
  aMin = 0.9 aRsPrior; aMax = 1.1 aRsPrior;
  phaseWin = 0.03;
  phi = PhaseFold[lc["time"], P, t0];
  ix = Flatten @ Position[Abs[phi], _?(# < phaseWin &)];
  shapeScore = 0.; rprs = Null; aRs = Null; b = Null;
  If[Length[ix] >= 50,
    tFit = lc["time"][[ix]]; yFit = dt["residual"][[ix]];
    rpInit = Sqrt[Max[Abs[depth], 1.*^-5]];
    fitRes = TimeConstrained[
      NonlinearModelFit[Transpose[{tFit, yFit}],
        TransitModel[t, P, t0, r, a, bb, ldc[[1]], ldc[[2]]],
        {{r, rpInit, 0.005, 0.1}, {a, aRsPrior, aMin, aMax},
         {bb, 0.3, 0., 0.95}},
        t, Method -> "LevenbergMarquardt", MaxIterations -> 150],
      60, $Failed];
    If[fitRes =!= $Failed,
      rprs = r /. fitRes["BestFitParameters"];
      aRs  = a /. fitRes["BestFitParameters"];
      b    = bb /. fitRes["BestFitParameters"];
      Which[
        !NumberQ[rprs] || !NumberQ[aRs] || !NumberQ[b] ||
          aRs < 2. || aRs > 60. || rprs <= 0. || rprs > 0.3,
          rprs = Null; aRs = Null; b = Null; shapeScore = 0.,
        b > 0.7, shapeScore = 0.,
        True,
          inIx = Flatten @ Position[Abs[phi[[ix]]],
                                     _?(# < dur/P/2. &)];
          If[Length[inIx] >= 5,
            modelIn = TransitModel[tFit[[inIx]], P, t0, rprs, aRs, b,
                                   ldc[[1]], ldc[[2]]];
            chi2MA   = Total[(yFit[[inIx]] - modelIn)^2];
            chi2Flat = Total[(yFit[[inIx]] - 1.)^2];
            shapeScore = Clip[1. - chi2MA / chi2Flat, {0., 1.}]]]]];

  (* centroid *)
  ct = {CentroidShift[lc["time"], lc["centroidCol"], P, t0, dur],
        CentroidShift[lc["time"], lc["centroidRow"], P, t0, dur]};
  snrMax = Max[ct[[1]]["snr"], ct[[2]]["snr"]];
  centScore = Clip[1. - snrMax / 5., {0., 1.}];

  confidence = blsScore * oeScore * shapeScore * centScore;

  <|"name" -> name, "sectors" -> sectors,
    "blsPeriod" -> P, "blsT0" -> t0,
    "blsDurationH" -> durH, "blsDepthPpm" -> depth*1.*^6,
    "blsScore" -> blsScore,
    "oddDepthPpm" -> If[NumberQ[oddD], oddD*1.*^6, Null],
    "evenDepthPpm" -> If[NumberQ[evenD], evenD*1.*^6, Null],
    "oeScore" -> oeScore,
    "fitRprs" -> rprs, "fitARs" -> aRs, "fitB" -> b,
    "aRsPrior" -> aRsPrior, "shapeScore" -> shapeScore,
    "centColShiftPx" -> ct[[1]]["shift"],
    "centColSnr"     -> ct[[1]]["snr"],
    "centRowShiftPx" -> ct[[2]]["shift"],
    "centRowSnr"     -> ct[[2]]["snr"],
    "centroidScore" -> centScore,
    "confidence" -> confidence|>];

End[];
EndPackage[];
