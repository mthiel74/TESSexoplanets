#!/usr/bin/env wolframscript
(* ::Package:: *)

(*  Phase-fold the detrended residuals at the BLS period, then fit a
    Mandel--Agol transit model.

    Free parameters in the fit:
       Rp / Rs      (planet-to-star radius ratio)
       a  / Rs      (scaled semi-major axis)
       b            (impact parameter)
       t0           (mid-transit time, BTJD; refined from BLS guess)
    Fixed:
       P            (BLS period \[LongDash] refined later with the fit)
       u1, u2       (quadratic limb-darkening coefficients from
                     literature values for the stellar type)

    Writes
       docs/images/phasefold_<name>.png
       docs/images/transit_model_<name>.png
       data/fit_<name>.json
*)

Get[FileNameJoin[{DirectoryName[$InputFileName], "fetcher_common.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "transit_lib.wl"}]];

palette = <|"data"   -> RGBColor[0.55, 0.55, 0.55],
            "binned" -> RGBColor[0.0,  0.0,  0.0],
            "model"  -> RGBColor[0.85, 0.10, 0.10]|>;

(* Bin the phase-folded residuals into nbins equal-width bins.
   Returns {phase_centre, mean_flux, mean_error}. *)

binPhase[phi_, y_, nbins_] := Module[
  {edges, idx, groups, centres, means, errs},
  edges = Subdivide[0., 1., nbins];
  idx = Clip[Floor[phi * nbins] + 1, {1, nbins}];
  groups = GroupBy[Range[Length[phi]], idx[[#]] &];
  centres = (Most[edges] + Rest[edges]) / 2.;
  means = Table[
    Module[{ix = Lookup[groups, b, {}]},
      If[Length[ix] == 0, $Failed, Mean[y[[ix]]]]],
    {b, nbins}];
  errs = Table[
    Module[{ix = Lookup[groups, b, {}]},
      If[Length[ix] < 2, $Failed,
        StandardDeviation[y[[ix]]] / Sqrt[Length[ix]]]],
    {b, nbins}];
  Transpose[{centres, means, errs}] // Select[#, FreeQ[#, $Failed] &] &];

(* Wrap phase to be centred on the transit (phase = 0 at mid-transit). *)
wrapPhase[t_, P_, t0_] := Mod[(t - t0)/P + 0.5, 1] - 0.5;

(*  Kepler-third-law value of a/Rs from the host's stellar mass,
    stellar radius, and the orbital period.  M and R in solar units,
    P in days, result dimensionless.

       a^3   G M       a       a [AU]      a [AU]
       --- = ---  =>   --  =  ------ ;   ------- =
       P^2   4 pi^2    Rs     Rs[AU]      0.00465 Rs[Rsun]                       *)

aOverRsKepler[Pdays_, MstarSolar_, RstarSolar_] := Module[
  {aAU, yr, rSunAU},
  yr     = 365.25;       (* days per year *)
  rSunAU = 4.65*^-3;     (* solar radii per AU (WL scientific notation) *)
  aAU = (MstarSolar (Pdays/yr)^2)^(1./3.);
  aAU / (rSunAU RstarSolar)];

(* ---- the fit ---- *)

fitTransit[time_, residual_, P_, t0Init_, depthInit_,
   u1_, u2_, aRsPrior_] := Module[
  {rpInit, aInit, bInit, aMin, aMax, model, fitRes, params, phaseWin,
   ix, tFit, yFit, m, aSigma},

  rpInit = Sqrt[Max[Abs@depthInit, 1.*^-5]];
  aInit  = aRsPrior;
  (* Tight box around the Kepler-third-law value.  Allow \[PlusMinus]10%
     to absorb stellar-mass / stellar-radius uncertainty.  This breaks
     the b / a/Rs degeneracy that would otherwise let the fit wander
     into a grazing-transit solution. *)
  aMin = 0.9 aRsPrior; aMax = 1.1 aRsPrior;
  bInit  = 0.3;
  phaseWin = 0.025;
  ix = Flatten @ Position[
        Abs[Mod[(time - t0Init)/P + 0.5, 1] - 0.5], _?(# < phaseWin &)];
  If[Length[ix] < 50,
    phaseWin = 0.05;
    ix = Flatten @ Position[
          Abs[Mod[(time - t0Init)/P + 0.5, 1] - 0.5], _?(# < phaseWin &)]];
  tFit = time[[ix]];
  yFit = residual[[ix]];
  Print["    fit window kept ", Length[ix], " / ", Length[time],
        " cadences  (\[PlusMinus]", phaseWin, " of phase)"];
  Print["    a/Rs constrained to [", aMin, ", ", aMax,
        "] from Kepler's third law"];

  model[r_?NumericQ, a_?NumericQ, b_?NumericQ, dt0_?NumericQ][tt_] :=
    TransitLib`TransitModel[tt, P, t0Init + dt0, r, a, b, u1, u2];

  (* LevenbergMarquardt with bracketed initial values is fast and
     reliable when the initial guess is near truth.  The Kepler
     a/Rs prior gives us that.  Fall back to NMinimize only if LM
     diverges. *)
  fitRes = TimeConstrained[
    NonlinearModelFit[
      Transpose[{tFit, yFit}],
      model[r, a, b, dt0][t],
      {{r, rpInit, 0.005, 0.1},
       {a, aInit, aMin, aMax},
       {b, bInit, 0., 0.95},
       {dt0, 0., -0.03, 0.03}},
      t,
      Method -> "LevenbergMarquardt",
      MaxIterations -> 200],
    60, $Failed];
  If[fitRes === $Failed,
    Print["    LM failed; falling back to NMinimize"];
    fitRes = NonlinearModelFit[
      Transpose[{tFit, yFit}],
      {model[r, a, b, dt0][t],
       0.005 <= r <= 0.1, aMin <= a <= aMax, 0. <= b <= 0.95,
       -0.03 <= dt0 <= 0.03},
      {{r, rpInit}, {a, aInit}, {b, bInit}, {dt0, 0.}},
      t,
      Method -> "NMinimize",
      MaxIterations -> 100]];

  params = fitRes["BestFitParameters"];
  m = fitRes["FitResiduals"];
  <|"period" -> P,
    "t0" -> t0Init + (dt0 /. params),
    "rprs" -> (r /. params),
    "aRs" -> (a /. params),
    "aRsPrior" -> aRsPrior,
    "b" -> (b /. params),
    "u1" -> u1, "u2" -> u2,
    "depthPpm" -> ((r /. params))^2 * 1.*^6,
    "rmsResid" -> StandardDeviation[m],
    "fit" -> fitRes|>];

(* ---- per-target driver ---- *)

(* Only Pi Men gets a Mandel--Agol fit.  AU Mic's BLS peak is not a
   real planet (see candidate.wls), so fitting a transit model to it
   is pointless.  Host stellar mass / radius from the literature
   (Huang+ 2018, NASA Exoplanet Archive): used to compute the
   Kepler-third-law a/Rs prior. *)
cases = {<|"name" -> "pi_men",
            "u1" -> 0.39, "u2" -> 0.28,
            "Mstar" -> 1.094, "Rstar" -> 1.149,    (* solar units *)
            "phaseHalfWidth" -> 0.08,
            "nbins" -> 200|>};

loadDetrended[name_] := Module[
  {csv = FileNameJoin[{TESSFetch`DataDir[],
    "lc_" <> name <> "_detrended.csv"}], rows},
  rows = Rest @ Import[csv, "CSV"];
  <|"time" -> N@rows[[All, 1]],
    "residual" -> N@rows[[All, 4]]|>];

loadBest[name_] := Import[
  FileNameJoin[{TESSFetch`DataDir[], "best_" <> name <> ".json"}], "JSON"];

phaseFigure[name_, dt_, fit_, c_] := Module[
  {phi, ord, modelT, modelF, binned, hw = c["phaseHalfWidth"]},
  phi = wrapPhase[dt["time"], fit["period"], fit["t0"]];
  ord = Ordering[phi];
  modelT = Subdivide[fit["t0"] - hw fit["period"],
                     fit["t0"] + hw fit["period"], 600];
  modelF = TransitLib`TransitModel[modelT, fit["period"], fit["t0"],
             fit["rprs"], fit["aRs"], fit["b"], fit["u1"], fit["u2"]];
  binned = binPhase[(phi + hw)/(2 hw), dt["residual"], c["nbins"]];
  binned = {2 hw #[[1]] - hw, #[[2]]} & /@ binned;
  Show[
    ListPlot[Transpose[{phi[[ord]], dt["residual"][[ord]]}],
      PlotStyle -> Directive[palette["data"], Opacity[0.25],
                              PointSize[0.0035]],
      PlotRange -> {{-hw, hw}, Automatic},
      Frame -> True, ImageSize -> {720, 380},
      FrameLabel -> {"orbital phase (mid-transit at 0)",
                     "normalised flux"},
      PlotLabel -> Style[
        name <> "  \[LongDash]  phase-folded at P = " <>
          ToString[NumberForm[fit["period"], {7, 5}]] <> " d,  R_p/R_s = " <>
          ToString[NumberForm[fit["rprs"], {4, 3}]] <> ",  depth = " <>
          ToString[NumberForm[fit["depthPpm"], {4, 0}]] <> " ppm",
        FontFamily -> "Helvetica", FontSize -> 12]],
    ListPlot[binned,
      PlotStyle -> Directive[palette["binned"], PointSize[0.006]]],
    ListLinePlot[Transpose[{
      Mod[(modelT - fit["t0"])/fit["period"] + 0.5, 1] - 0.5,
      modelF}],
      PlotStyle -> Directive[palette["model"], Thickness[0.0025]]]
  ]];

TESSFetch`Banner["Phase-fold + Mandel--Agol fit"];

results = Reap[Do[
  Module[{name, dt, best, P, t0, depth, fit, png, json, aRsPrior},
    name = c["name"];
    dt = loadDetrended[name];
    best = loadBest[name];
    P = "blsPeriod" /. best; t0 = "blsT0" /. best;
    depth = "blsDepth" /. best;
    aRsPrior = aOverRsKepler[P, c["Mstar"], c["Rstar"]];
    Print["  ", name, "  P = ", P, " d  t0 = ", t0,
          "  depth_BLS = ", depth*1.*^6, " ppm"];
    Print["  Kepler a/Rs prior = ", aRsPrior,
          "   (M_star=", c["Mstar"], " M_sol, R_star=", c["Rstar"], " R_sol)"];

    fit = fitTransit[dt["time"], dt["residual"], P, t0,
            Abs[depth], c["u1"], c["u2"], aRsPrior];
    Print["    fit:  Rp/Rs = ", fit["rprs"],
          "   a/Rs = ", fit["aRs"],
          "   b = ", fit["b"]];
    Print["    depth = ", fit["depthPpm"], " ppm    rms residual = ",
           fit["rmsResid"]];

    png = FileNameJoin[{TESSFetch`ImageDir[], "phasefold_" <> name <> ".png"}];
    Export[png, phaseFigure[name, dt, fit, c], "PNG", ImageResolution -> 144];
    Print["    wrote ", FileNameTake[png]];

    json = FileNameJoin[{TESSFetch`DataDir[], "fit_" <> name <> ".json"}];
    Export[json,
      KeyDrop[fit, "fit"], "JSON"];
    Sow[<|"target" -> name, "fit" -> KeyDrop[fit, "fit"]|>];
  ],
  {c, cases}]][[2, 1]];

Print["\nDone."];
