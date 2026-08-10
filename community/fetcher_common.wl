(* ::Package:: *)

(* Shared helpers for the Wolfram-Language data fetchers in this repo.
   Pure WL \[LongDash] no Python dependency. Adapted from the ENSO-emergence
   project: HTTP via URLRead, status-code checked, on-disk cache with
   a configurable max age. *)

BeginPackage["TESSFetch`"];

RepoRoot::usage   = "RepoRoot[] returns the absolute path of the repo root.";
DataDir::usage    = "DataDir[] returns <repo>/data.";
RawDir::usage     = "RawDir[]  returns <repo>/data/raw (bulk FITS).";
ImageDir::usage   = "ImageDir[] returns <repo>/docs/images.";
Banner::usage     = "Banner[msg] prints a section banner.";
FetchBytes::usage = "FetchBytes[url, dest, maxAgeHours] downloads URL bytes with on-disk caching.";
FetchText::usage  = "FetchText[url, dest, maxAgeHours] downloads URL as text with on-disk caching.";

Begin["`Private`"];

RepoRoot[] := ParentDirectory @ DirectoryName[$InputFileName];
DataDir[]  := FileNameJoin[{RepoRoot[], "data"}];
RawDir[]   := FileNameJoin[{DataDir[], "raw"}];
ImageDir[] := FileNameJoin[{RepoRoot[], "docs", "images"}];

ensureDir[p_] := If[!DirectoryQ[p],
  CreateDirectory[p, CreateIntermediateDirectories -> True]];

ensureDir /@ {DataDir[], RawDir[], ImageDir[]};

Banner[msg_] := Print["\n=== ", msg, " ==="];

fileAgeHours[path_] := If[FileExistsQ[path],
  QuantityMagnitude @ DateDifference[
    FileDate[path, "Modification"], Now, "Hour"],
  Infinity];

fetchWith[url_, dest_, mode_, maxAgeHours_] := Module[
  {age, resp, status, body, n},
  ensureDir[DirectoryName[dest]];
  age = fileAgeHours[dest];
  If[NumericQ[maxAgeHours] && age < maxAgeHours && FileExistsQ[dest],
    Return[<|"ok" -> True, "url" -> url, "savedTo" -> dest,
             "bytes" -> FileByteCount[dest], "cached" -> True,
             "error" -> ""|>]];
  resp = Quiet @ URLRead @ HTTPRequest[url,
           <|"Headers" -> {"User-Agent" -> "TESSexoplanets/0.1 (WL fetcher)"}|>];
  If[FailureQ[resp],
    Return[<|"ok" -> False, "url" -> url, "savedTo" -> dest,
             "bytes" -> 0, "cached" -> False,
             "error" -> ToString[resp]|>]];
  status = resp["StatusCode"];
  If[!IntegerQ[status] || status < 200 || status >= 300,
    Return[<|"ok" -> False, "url" -> url, "savedTo" -> dest,
             "bytes" -> 0, "cached" -> False,
             "error" -> "HTTP " <> ToString[status]|>]];
  body = Switch[mode,
    "Text",  resp["Body"],
    "Bytes", resp["BodyBytes"]];
  Switch[mode,
    "Text",  Export[dest, body, "Text"],
    "Bytes", BinaryWrite[dest, body]; Close[dest]];
  n = FileByteCount[dest];
  <|"ok" -> True, "url" -> url, "savedTo" -> dest,
    "bytes" -> n, "cached" -> False, "error" -> ""|>
];

FetchBytes[url_, dest_, maxAge_:Infinity] := fetchWith[url, dest, "Bytes", maxAge];
FetchText[url_, dest_, maxAge_:6]         := fetchWith[url, dest, "Text",  maxAge];

End[];
EndPackage[];
