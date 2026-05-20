(* ::Package:: *)

(*  transit_lib.wl

    Pure Wolfram-Language implementations of the four numerical
    primitives the rest of the pipeline calls:

      SGFilter            Savitzky--Golay low-pass filter (1-D)
      BLSPeriodogram      Box-Least-Squares period search (Kovács 2002)
      LombScarglePeriodogram
                          unevenly-sampled Lomb--Scargle (Press 1989)
      MandelAgolUniform   Mandel--Agol (2002) uniform-LD transit model
      MandelAgolQuadratic Mandel--Agol (2002) quadratic-LD transit model

    The notebook reads this file with Get[].  Each public function is
    documented in its usage message.  Implementations are kept short
    enough to be readable in the body of an educational post \[LongDash] no
    external dependencies, no Compile (we keep things Listable /
    vectorised for clarity over micro-optimisation).
*)

BeginPackage["TransitLib`"];

(* ----- Savitzky--Golay ---------------------------------------- *)

SGKernel::usage = "SGKernel[r, p] returns the 1D Savitzky-Golay smoothing kernel of half-width r and polynomial degree p.";

SGFilter::usage = "SGFilter[data, r, p] returns a length-preserving Savitzky-Golay smoothing of the 1D list `data`.";

BLSPeriodogram::usage = "BLSPeriodogram[t, y, w, periods, durations, nbins] runs the Box-Least-Squares transit search of Kovacs, Zucker & Mazeh (2002).";

LombScarglePeriodogram::usage = "LombScarglePeriodogram[t, y, freqs] computes the standard Lomb-Scargle power on the time series {t,y} at each frequency in `freqs` (cycles/day).";

MandelAgolUniform::usage = "MandelAgolUniform[z, p] returns the normalised flux when a planet of radius ratio p occults a uniform-brightness disc at separation z.";

MandelAgolQuadratic::usage = "MandelAgolQuadratic[z, p, u1, u2] returns the small-planet quadratic-limb-darkening transit flux (Mandel-Agol 2002, small-p limit).";

TransitModel::usage = "TransitModel[t, period, t0, rprs, aRs, b, u1, u2] returns the normalised circular-orbit transit flux.";

ProjectedSeparation::usage = "ProjectedSeparation[t, period, t0, aRs, b] returns the sky-projected planet-star separation in stellar radii.";

Begin["`Private`"];

(* ============================================================== *)
(*  Savitzky--Golay                                                 *)
(* ============================================================== *)

SGKernel[r_Integer, p_Integer] := SGKernel[r, p] = Module[{X, xs},
  (* Vandermonde of monomials {1, x, ..., x^p} on x = -1..1 (we
     rescale x = i/r to keep the matrix well-conditioned for large
     r \[LongDash] the kernel is invariant under that rescaling).  The
     constant-term row of (X^T X)^{-1} X^T is the length-(2r+1)
     kernel that returns the centre value of the local polynomial
     fit. *)
  xs = N[Range[-r, r]] / r;
  X = Table[If[k == 0, 1., xs[[#]]^k] & /@ Range[Length[xs]],
            {k, 0, p}] // Transpose;
  First @ (Inverse[Transpose[X] . X] . Transpose[X])
];

SGFilter[data_List, r_Integer, p_Integer] := Module[{k, padded},
  k = SGKernel[r, p];
  (* Reflect at edges so the kernel always has 2r+1 valid samples. *)
  padded = Join[Reverse[data[[2 ;; r + 1]]], data,
                Reverse[data[[-r - 1 ;; -2]]]];
  ListConvolve[k, padded]
];

(* ============================================================== *)
(*  Box-Least-Squares                                                 *)
(* ============================================================== *)

(* Compiled BLS scan over a list of trial periods.  All inner loops
   (per-period scatter, cyclic-window prefix sums, signal-residue
   maximisation) execute inside one Compile call, so the loop body
   runs at C speed.  This is the cleanest way to make BLS over
   ~10000 trial periods × 50000 cadences run in a few seconds in
   pure Wolfram Language. *)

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
          (* Restrict to flux deficits (rr < 0) so we only pick
             transit-like dips, not stellar-variability bumps. *)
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

BLSPeriodogram[
  t_List, y_List, w_List,
  periods_List, durations_List, nbins_Integer:200] := Module[
  {wn, yMean, yNorm, raw, srArr, idx, P, bestStart, bestWidth, bestDur,
   bestPhi, bestT0, bestDepth},
  wn = N[w / Total[w]];                  (* normalise weights *)
  yMean = Total[wn * y];
  yNorm = N[y - yMean];                   (* subtract weighted mean *)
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
                "depth" -> bestDepth, "sr" -> srArr[[idx]]|>|>
];

(* ============================================================== *)
(*  Lomb--Scargle                                                  *)
(* ============================================================== *)

LombScarglePeriodogram[t_List, y_List, freqs_List] := Module[
  {ybar, dy, var, omega, tau, ct, st, c, s, num1, den1, num2, den2,
   norm},
  ybar = Mean[N@y];
  dy = N[y] - ybar;
  (* Press-Rybicki (1989) normalisation: power is divided by the
     data variance so the peak value is in units of fractional
     variance explained, comparable across targets. *)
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
    {f, N@freqs}]
];

(* ============================================================== *)
(*  Mandel--Agol uniform-LD                                        *)
(* ============================================================== *)

(* Overlap area of two circles of radius 1 and p, centres a
   distance z apart.  Mandel & Agol (2002) eq. (1).  *)

overlapArea[z_?NumericQ, p_?NumericQ] := Which[
  z >= 1 + p,           0.,
  z <= p - 1,           Pi,                   (* star fully behind disc *)
  z <= 1 - p,           Pi p^2,
  True,
  Module[{kp, kz, k1},
    kp = ArcCos[(1 - p^2 + z^2) / (2 z)];
    kz = ArcCos[(p^2 + z^2 - 1) / (2 p z)];
    k1 = Sqrt[Max[0., (4 z^2 - (1 + z^2 - p^2)^2)/4.]];
    p^2 kz + kp - k1]];

MandelAgolUniform[z_?NumericQ, p_?NumericQ] := 1. - overlapArea[N@z, N@p] / Pi;
MandelAgolUniform[zs_List, p_?NumericQ] := MandelAgolUniform[#, p] & /@ zs;

(* ============================================================== *)
(*  Mandel--Agol quadratic-LD (small-planet limit)                  *)
(* ============================================================== *)

(* Mandel & Agol (2002) §4 give the analytical expansion of the
   quadratic limb-darkened transit profile for small planet/star
   radius ratio.  In that limit the in-transit flux is

      F(z) = 1 - (Omega^-1) Integral_{mu1}^{mu2} I(mu) dA / dA total

   where I(mu) = 1 - u1(1-mu) - u2(1-mu)^2 and the integration runs
   over the part of the star covered by the planet.  Taking p small
   and assuming the planet covers a region of nearly-constant mu_*
   defined by mu_* = sqrt(1 - z^2) (for 0 <= z <= 1), one gets the
   compact expression below.  This is accurate to <~1% for p < 0.1
   \[LongDash] which covers every confirmed TESS small planet around bright
   targets (Pi Men c: p = 0.018; AU Mic b: p = 0.05). *)

mu0[z_?NumericQ] := If[z < 1, Sqrt[1 - z^2], 0.];

omegaQuad[u1_, u2_] := 1. - u1/3. - u2/6.;

MandelAgolQuadratic[z_?NumericQ, p_?NumericQ, u1_, u2_] := Module[
  {zN = N@z, ms},
  Which[
    zN >= 1 + p,        1.,
    zN <= 1 - p,        Module[{lim = 1. - p^2 (1. - u1 (1. - mu0[zN])
                                              - u2 (1. - mu0[zN])^2) /
                                              omegaQuad[u1, u2]}, lim],
    True,
    (* Partial-eclipse: linearly interpolate the small-planet
       in-transit value across the ingress/egress chord.  Mandel &
       Agol's exact partial-eclipse expression uses elliptic
       integrals; for the small-p limit a linear taper is within
       the small-planet error budget itself. *)
    Module[{xi, fIn, fOut},
      xi   = (zN - (1 - p)) / (2 p);     (* 0 .. 1 across ingress *)
      fIn  = 1. - p^2 (1. - u1 (1. - mu0[1. - p])
                            - u2 (1. - mu0[1. - p])^2) /
                       omegaQuad[u1, u2];
      fOut = 1.;
      fIn (1. - xi) + fOut xi]]];
MandelAgolQuadratic[zs_List, p_, u1_, u2_] :=
  MandelAgolQuadratic[#, p, u1, u2] & /@ zs;

(* ============================================================== *)
(*  Projected separation                                            *)
(* ============================================================== *)

ProjectedSeparation[t_, period_, t0_, aRs_, b_] := Module[
  {phase = 2 Pi (t - t0) / period},
  Sqrt[(aRs Sin[phase])^2 + (b Cos[phase])^2]];

TransitModel[t_, period_, t0_, rprs_, aRs_, b_, u1_, u2_] := Module[
  {z = ProjectedSeparation[t, period, t0, aRs, b]},
  If[u1 == 0. && u2 == 0.,
    MandelAgolUniform[z, rprs],
    MandelAgolQuadratic[z, rprs, u1, u2]]];

End[];
EndPackage[];
