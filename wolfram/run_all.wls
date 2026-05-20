#!/usr/bin/env wolframscript
(* ::Package:: *)

(*  One-shot driver: assumes the FITS files have been fetched into
    data/raw/ already (run fetch_lightcurve.wls first).  Runs every
    analysis stage in order and prints a short status line for each. *)

dir = DirectoryName[$InputFileName];
banner[msg_] := Print["\n=== ", msg, " ==="];

steps = {
   {"Detrend (iterative Savitzky--Golay)", "detrend.wls"},
   {"BLS + Lomb--Scargle periodograms",    "periodogram.wls"},
   {"Phase-fold + Mandel--Agol fit",       "transit_fit.wls"},
   {"Centroid-offset vetting",             "centroid.wls"},
   {"Candidate vetting (AU Mic)",          "candidate.wls"},
   {"Batch TOI vetter + confidence",       "batch_vet.wls"}};

Do[
  banner[step[[1]]];
  Print["  ", FileNameJoin[{dir, step[[2]]}]];
  Module[{t0 = AbsoluteTime[], rc},
    rc = RunProcess[{"wolframscript", "-file",
                      FileNameJoin[{dir, step[[2]]}]},
                     "ExitCode"];
    Print["  -> exit ", rc, "   (", Round[AbsoluteTime[] - t0, 0.1], " s)"]],
  {step, steps}];

banner["All stages complete"];
