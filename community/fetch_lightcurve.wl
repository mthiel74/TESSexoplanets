#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Fetch TESS SPOC light-curve FITS files from the MAST archive.

   The MAST "Download/file" endpoint takes a `uri=mast:TESS/product/...`
   query parameter and 307-redirects to a public S3 bucket. URLRead
   transparently follows the redirect. We download the raw FITS into
   data/raw/, then re-export a tidy CSV (TIME, PDCSAP_FLUX) into data/
   so downstream scripts don't need a FITS reader.

   Targets (TIC ID, sector, MAST product URI fragment) are listed
   below.  The URI fragments are taken verbatim from MAST's bulk
   "SPOC LC" curl scripts; the timestamp is the per-sector data
   downlink \[LongDash] there is no rule you can compute it from. *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "fetcher_common.wl"}]];

(* ---------------------------------------------------------------- *)
(* Targets *)

targets = {
  (* Pi Mensae (HD 39091) - TESS's first planet discovery (Pi Men c).
     V=5.65, P~6.27d, R_p ~ 2 R_earth.  We use sectors 1, 4, 12, 13,
     27, 28, 34 (a mix of primary + extended-mission visits) so the
     multi-sector demo in section 9 has enough baseline to tighten
     the period below 1 ppm. *)
  <|"name" -> "pi_men", "tic" -> 261136679, "sector" -> 1,
    "uri" -> "tess2018206045859-s0001-0000000261136679-0120-s_lc.fits"|>,
  <|"name" -> "pi_men", "tic" -> 261136679, "sector" -> 4,
    "uri" -> "tess2018292075959-s0004-0000000261136679-0124-s_lc.fits"|>,
  <|"name" -> "pi_men", "tic" -> 261136679, "sector" -> 12,
    "uri" -> "tess2019140104343-s0012-0000000261136679-0144-s_lc.fits"|>,
  <|"name" -> "pi_men", "tic" -> 261136679, "sector" -> 13,
    "uri" -> "tess2019169103026-s0013-0000000261136679-0146-s_lc.fits"|>,
  <|"name" -> "pi_men", "tic" -> 261136679, "sector" -> 27,
    "uri" -> "tess2020186164531-s0027-0000000261136679-0189-s_lc.fits"|>,
  <|"name" -> "pi_men", "tic" -> 261136679, "sector" -> 28,
    "uri" -> "tess2020212050318-s0028-0000000261136679-0190-s_lc.fits"|>,
  <|"name" -> "pi_men", "tic" -> 261136679, "sector" -> 34,
    "uri" -> "tess2021014023720-s0034-0000000261136679-0204-s_lc.fits"|>,

  (* TOI-700 - Earth-sized habitable-zone M-dwarf planet system. *)
  <|"name" -> "toi_700", "tic" -> 150428135, "sector" -> 3,
    "uri" -> "tess2018263035959-s0003-0000000150428135-0123-s_lc.fits"|>,

  (* AU Mic - young M dwarf, strong starspots + flares. *)
  <|"name" -> "au_mic", "tic" -> 441420236, "sector" -> 1,
    "uri" -> "tess2018206045859-s0001-0000000441420236-0120-s_lc.fits"|>,

  (* WASP-126 - confirmed hot Jupiter, P=3.29 d, depth ~7000 ppm.
     Acts as the gold-standard high-confidence case for the
     batch-vetting demo. *)
  <|"name" -> "wasp_126", "tic" -> 25155310, "sector" -> 1,
    "uri" -> "tess2018206045859-s0001-0000000025155310-0120-s_lc.fits"|>,

  (* TOI-540 - small planet around an M dwarf, P=1.24 d. *)
  <|"name" -> "toi_540", "tic" -> 200322593, "sector" -> 4,
    "uri" -> "tess2018292075959-s0004-0000000200322593-0124-s_lc.fits"|>,

  (* TOI-561 - confirmed multi-planet system, small terrestrial planets. *)
  <|"name" -> "toi_561", "tic" -> 377064495, "sector" -> 8,
    "uri" -> "tess2019032160000-s0008-0000000377064495-0136-s_lc.fits"|>
};

(* ---------------------------------------------------------------- *)
(* Fetcher *)

mastUrl[uri_String] :=
  "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/" <> uri;

localPath[uri_String, name_String, sector_Integer] :=
  FileNameJoin[{TESSFetch`RawDir[],
    name <> "_s" <> StringPadLeft[ToString[sector], 2, "0"] <> "_lc.fits"}];

fetchOne[t_Association] := Module[
  {url, dest, res},
  url  = mastUrl[t["uri"]];
  dest = localPath[t["uri"], t["name"], t["sector"]];
  res = TESSFetch`FetchBytes[url, dest, Infinity];
  Print["  ", t["name"], "  s", t["sector"],
    "  ", If[res["ok"], "OK", "FAIL"],
    "  ", res["bytes"], " B",
    "  cached=", res["cached"],
    If[res["error"] =!= "", "  err=" <> res["error"], ""]];
  res
];

(* ---------------------------------------------------------------- *)
(* Tidy CSV exporter \[LongDash] pulls TIME + PDCSAP_FLUX + QUALITY from HDU 2
   and writes one CSV per (target, sector) so downstream scripts can
   skip the FITS parser. *)

tidyCsv[fitsPath_String, csvPath_String] := Module[
  {td, headers, idxTime, idxFlux, idxFluxErr, idxQual, idxC1, idxC2,
   rows, clean, nIn, nOut},
  td      = Import[fitsPath, "TableData"][2];
  headers = Import[fitsPath, "TableHeaders"][2];
  idxTime    = First @ Flatten @ Position[headers, "TIME"];
  idxFlux    = First @ Flatten @ Position[headers, "PDCSAP_FLUX"];
  idxFluxErr = First @ Flatten @ Position[headers, "PDCSAP_FLUX_ERR"];
  idxQual    = First @ Flatten @ Position[headers, "QUALITY"];
  idxC1      = First @ Flatten @ Position[headers, "MOM_CENTR1"];
  idxC2      = First @ Flatten @ Position[headers, "MOM_CENTR2"];
  rows = td[[All, {idxTime, idxFlux, idxFluxErr, idxQual, idxC1, idxC2}]];
  nIn  = Length[rows];
  (* Keep rows with finite time + flux + flux_err + centroids and quality==0. *)
  clean = Select[rows, And[
    NumericQ[#[[1]]], NumericQ[#[[2]]], NumericQ[#[[3]]],
    IntegerQ[#[[4]]], #[[4]] == 0, #[[2]] > 0,
    NumericQ[#[[5]]], NumericQ[#[[6]]]] &];
  nOut = Length[clean];
  Export[csvPath,
    Prepend[clean,
      {"time_btjd", "pdcsap_flux", "pdcsap_flux_err", "quality",
       "centroid_col", "centroid_row"}],
    "CSV"];
  <|"in" -> nIn, "out" -> nOut, "kept_frac" -> N[nOut/nIn]|>
];

(* ---------------------------------------------------------------- *)
(* Driver *)

TESSFetch`Banner["TESS light-curve fetcher"];
results = fetchOne /@ targets;

If[AllTrue[results, #["ok"] &],
  Print["\nAll downloads OK.  Building tidy CSVs:"],
  Print["\nSome downloads failed; CSVs only for successful ones."]];

Do[
  Module[{r = results[[i]], t = targets[[i]], csv, info},
    If[!r["ok"], Continue[]];
    csv = FileNameJoin[{TESSFetch`DataDir[],
      "lc_" <> t["name"] <> "_s" <>
      StringPadLeft[ToString[t["sector"]], 2, "0"] <> ".csv"}];
    info = tidyCsv[r["savedTo"], csv];
    Print["  ", FileNameTake[csv], "  ", info["out"], "/", info["in"],
      " cadences kept (", PercentForm[info["kept_frac"], 3], ")"];
  ],
  {i, Length[targets]}];

Print["\nDone."];
