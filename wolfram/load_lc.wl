(* ::Package:: *)

(*  load_lc.wl \[LongDash] shared light-curve loader.

    Reads the tidy CSVs produced by fetch_lightcurve.wls and returns
    a flat Association with {time, flux, fluxErr, weights} packed
    into Real-arrays.  Flux is normalised by its median (so out-of-
    transit flux is ~1).  Multi-sector loads concatenate sectors in
    time order and apply per-sector median normalisation so chip
    biases don't introduce step discontinuities. *)

BeginPackage["LoadLC`"];

LoadLightCurve::usage = "LoadLightCurve[name, sectors] returns the normalised TESS light curve for the given target across the given list of sector numbers. Returns an Association with keys time, flux, fluxErr, weights, target, sectors, nCadences.";

(* Capture the package directory at load time \[LongDash] $InputFileName is
   only meaningful while the file is being read. *)
$pkgDir = If[StringQ[$InputFileName] && $InputFileName =!= "",
   DirectoryName[$InputFileName],
   Quiet @ DirectoryName @ NotebookFileName[]];

Begin["`Private`"];

dataDir[] := FileNameJoin[{ParentDirectory @ LoadLC`$pkgDir, "data"}];

readSector[name_String, sector_Integer] := Module[
  {csv = FileNameJoin[{dataDir[],
    "lc_" <> name <> "_s" <> StringPadLeft[ToString[sector], 2, "0"] <>
    ".csv"}], data, t, f, e, c1, c2, med, mc1, mc2},
  If[!FileExistsQ[csv],
    Message[LoadLightCurve::nofile, csv]; Return[$Failed]];
  data = Rest @ Import[csv, "CSV"];
  t  = data[[All, 1]];                     (* BTJD days *)
  f  = data[[All, 2]];                     (* PDCSAP_FLUX (e-/s) *)
  e  = data[[All, 3]];                     (* 1\[Sigma] flux error *)
  c1 = data[[All, 5]];                     (* centroid col (px) *)
  c2 = data[[All, 6]];                     (* centroid row (px) *)
  med = Median[f]; mc1 = Median[c1]; mc2 = Median[c2];
  <|"time" -> N@t, "flux" -> N[f/med],
    "fluxErr" -> N[e/med],
    "centroidCol" -> N[c1 - mc1],          (* per-sector mean-subtracted *)
    "centroidRow" -> N[c2 - mc2],
    "sector" -> sector|>
];

LoadLightCurve::nofile =
  "Could not find tidy CSV `1`; run fetch_lightcurve.wls first.";

LoadLightCurve[name_String, sectors_List] := Module[
  {parts, sorted, t, f, e, w, c1, c2},
  parts = readSector[name, #] & /@ sectors;
  If[MemberQ[parts, $Failed], Return[$Failed]];
  sorted = SortBy[parts, First @* Lookup["time"]];
  t  = Join @@ (#["time"]        & /@ sorted);
  f  = Join @@ (#["flux"]        & /@ sorted);
  e  = Join @@ (#["fluxErr"]     & /@ sorted);
  c1 = Join @@ (#["centroidCol"] & /@ sorted);
  c2 = Join @@ (#["centroidRow"] & /@ sorted);
  w = 1. / e^2;
  <|"target" -> name, "sectors" -> sectors,
    "time" -> t, "flux" -> f, "fluxErr" -> e, "weights" -> w,
    "centroidCol" -> c1, "centroidRow" -> c2,
    "nCadences" -> Length[t]|>
];

LoadLightCurve[name_String, sector_Integer] :=
  LoadLightCurve[name, {sector}];

End[];
EndPackage[];
