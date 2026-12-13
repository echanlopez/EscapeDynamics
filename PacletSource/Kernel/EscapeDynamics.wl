(* ::Package:: *)

(* EscapeDynamics: escape dynamics of Rydberg atoms in dielectric and topological-insulator cavities.
   Authors: E. Chan-L\[OAcute]pez and A. Mart\[IAcute]n-Ruiz. License: MIT.
   Reference: A. Martin-Ruiz and E. Chan-Lopez, "Rydberg hydrogenlike atom in a planar dielectric cavity"
   (RydbergCavity.pdf). All quantities are in the rescaled units of that manuscript: lengths in units of the
   slab width d, energies in units of e^2/d, unit electron mass. *)

BeginPackage["EChanLopez`EscapeDynamics`"];

(* reloading the package replaces every definition (a definition with a more specific pattern from an earlier version
   would otherwise survive), but keeps the caches of compiled integrators *)
ClearAll @@ Names["EChanLopez`EscapeDynamics`*"];
ClearAll @@ Select[Names["EChanLopez`EscapeDynamics`Private`*"], ! MemberQ[{"$integratorCache", "$slabLoopFunction"}, Last[StringSplit[#, "`"]]] &];


SemiparabolicRegularization::usage =
  "SemiparabolicRegularization[h, {\[Rho], z}, {p\[Rho], pz}, e, {u, v}, {pu, pv}] transforms the planar Hamiltonian h \
of an axially symmetric problem to semiparabolic coordinates \[Rho] = u v, z = (u^2 - v^2)/2 with dt = (u^2 + v^2) d\[Tau], \
and returns an association with the regularized Hamiltonian on the energy shell h = e.";
SemiparabolicToCylindrical::usage =
  "SemiparabolicToCylindrical[{u, v, pu, pv}] gives {\[Rho], z, p\[Rho], pz}.";
CylindricalToSemiparabolic::usage =
  "CylindricalToSemiparabolic[{\[Rho], z, p\[Rho], pz}] gives {u, v, pu, pv} with u, v \[GreaterEqual] 0.";
RydbergCavityModel::usage =
  "RydbergCavityModel[{\[Epsilon]1, \[Epsilon]2, \[Epsilon]3}, \[Zeta], Z] gives the model of a hydrogenlike atom with nuclear \
charge Z fixed at z0 = \[Zeta] d inside a slab of permittivity \[Epsilon]2 between media \[Epsilon]1 (below) and \[Epsilon]3 (above).";
AxialCriticalPoints::usage =
  "AxialCriticalPoints[model] gives the critical points of the potential on the symmetry axis, between the nucleus and \
each wall, with their energies and Hessian signature.";
ChannelStructure::usage =
  "ChannelStructure[model, E] gives, for each wall, whether it is an ionization channel and whether it is energetically \
open at the rescaled energy E.";

EscapeChannels::usage =
  "EscapeChannels[model, \[Delta], R] gives the escape channels of a cavity model: an attractive wall becomes an ionization \
channel crossed when the electron comes within \[Delta] of it, a neutral wall a domain boundary, and \[Rho] = R a lateral boundary.";
HillRegion::usage =
  "HillRegion[model, E] tells which boundaries the allowed region V \[LessEqual] E connected to the nucleus reaches, on a grid in (\[Rho], z).";
CavityInitialConditions::usage =
  "CavityInitialConditions[model, E, n, seed] gives n reproducible states {\[Rho], z, p\[Rho], pz} on the energy shell E that \
start on the plane z = 0.";
EscapeDynamics::usage =
  "EscapeDynamics[model, states] integrates each state {\[Rho], z, p\[Rho], pz} in semiparabolic coordinates and gives one \
association per state with its energy, status, escape channel, escape time, section crossings and energy error.";

SectionGeometry::usage =
  "SectionGeometry[model, E, section] gives the range and the boundary of the Poincar\[EAcute] section \"Equatorial\" (u = v, \
the plane z = 0, crossed with pz > 0) or \"Axial\" (v = 0, the upper half of the axis, crossed with pv > 0) at the energy E.";
SectionState::usage =
  "SectionState[model, E, section, {q, s}] gives the state {\[Rho], z, p\[Rho], pz} of the point {q, s} of the section, \
or Missing[] outside the energy region.";
EscapeMap::usage =
  "EscapeMap[model, E, section, n] integrates an n \[Times] n grid of the section and gives the status, channel and escape \
time of every point.";
EscapeMapPlot::usage =
  "EscapeMapPlot[map] draws the escape-time map and the channel map of an EscapeMap result.";
SectionOrbits::usage =
  "SectionOrbits[model, E, section, seeds, tmax] gives the crossings of the section of the orbits started at the points seeds.";
EscapeStatistics::usage =
  "EscapeStatistics[model, E, n, times] samples n points uniformly in the equatorial section and gives, for each observation \
time T, the escaped fraction, the channel probabilities P\[PlusMinus] = N\[PlusMinus]/(N+ + N-) and the asymmetry A = P+ - P-.";

FiniteTimeLyapunov::usage =
  "FiniteTimeLyapunov[model, states] integrates each state together with its tangent vector and gives the finite-time \
maximal Lyapunov exponent per unit of physical time at T and at T/2, the escape outcome and a regular or chaotic \
classification.";
LyapunovMap::usage =
  "LyapunovMap[model, E, section, n] computes the finite-time Lyapunov exponent and the classification on an n \[Times] n \
grid of a section.";
LyapunovMapPlot::usage = "LyapunovMapPlot[map] draws the Lyapunov map and the classification map of a LyapunovMap result.";
ChaoticFraction::usage =
  "ChaoticFraction[model, E, n] samples n points uniformly in the equatorial section and gives the fractions of escaped, \
regular and chaotic orbits.";
EscapeSurvival::usage =
  "EscapeSurvival[rows, times] gives the fraction of the rows that have not escaped by each time.";

RydbergSurfaceModel::usage =
  "RydbergSurfaceModel[{\[Epsilon], \[Mu], \[Theta]}, b] gives the model of a Rydberg atom at a distance b (in Bohr radii) from \
the planar surface of a medium with permittivity \[Epsilon], permeability \[Mu] and magnetoelectric angle \[Theta] (Martin-Ruiz and \
Chan-Lopez, EPL 119 (2017) 53001), in the sector of zero angular momentum, regularized in semiparabolic coordinates.";
HenonHeilesModel::usage =
  "HenonHeilesModel[] gives the H\[EAcute]non-Heiles system with its three exits as a model for the escape engine.";

SlabReflection::usage =
  "SlabReflection[m1, m2] gives the reflection and transmission matrices that act on a dyon {q, g} in the medium m1 at a \
planar interface with the medium m2, where each medium is {\[Epsilon], \[Mu], \[Theta]}.";
SlabImageDyons::usage =
  "SlabImageDyons[{mL, mC, mU}, {zL, zU}, zs, n] gives the image dyons of a unit point charge at height zs inside the slab \
mC between the planes zL and zU, with mL below and mU above, up to n reflections in each chain.";
SlabFields::usage =
  "SlabFields[dyons, {\[Rho], z}] gives the scalar potentials V and U and the fields E, B, D and H at a point of any of the \
three regions.";
SlabBoundaryResidual::usage =
  "SlabBoundaryResidual[dyons, pts] gives the relative jumps of E\[DoubleVerticalBar], H\[DoubleVerticalBar], D\[UpTee] and B\[UpTee] at the given \
radial distances on both interfaces.";
SlabAtomPotential::usage =
  "SlabAtomPotential[{mL, mC, mU}, {zL, zU}, Z, n] gives the potential energy of the atomic electron and the azimuthal \
vector potential of the image monopoles of the nucleus for a nucleus of charge Z at the origin of the slab.";
RydbergSlabModel::usage =
  "RydbergSlabModel[{mL, mC, mU}, \[Zeta], Z] gives the model of a Rydberg atom in a slab bounded by dielectric or \
topological-insulator media, with the complete series of image dyons, the conserved angular momentum p\[CurlyPhi] and the \
magnetic coupling of the image monopoles; all slabs share one compiled integrator.";

Begin["`Private`"];

(* ---------- semiparabolic regularization ---------- *)

(* simplify the radicands of half-integer powers, so that the Coulomb distance Sqrt[\[Rho]^2 + z^2] becomes (u^2 + v^2)/2 *)
halfPowerRule[u_, v_] := Power[x_, p : (1/2 | -1/2 | 3/2 | -3/2)] :>
   With[{s = Simplify[Sqrt[Factor[x]], Assumptions -> Element[{u, v}, Reals]]},
    If[FreeQ[s, Power[_, 1/2 | -1/2]], s^(2 p), Power[x, p]]];

topTerms[e_] := If[Head[e] === Plus, List @@ e, {e}];

Options[SemiparabolicRegularization] = {"TimeVariable" -> Automatic};

SemiparabolicRegularization[h_, {rho_Symbol, z_Symbol}, {prho_Symbol, pz_Symbol}, en_, {u_Symbol, v_Symbol},
   {pu_Symbol, pv_Symbol}, OptionsPattern[]] :=
  Module[{sub, terms, kin, pot, kreg, preg, k, kterms, const, heff, tau, eqs, w = u^2 + v^2},
   sub = {rho -> u v, z -> (u^2 - v^2)/2, prho -> (u pv + v pu)/w, pz -> (u pu - v pv)/w};
   terms = topTerms[Expand[h, prho | pz]];
   kin = Select[terms, ! FreeQ[#, prho | pz] &];
   (* products such as -Z/\[Epsilon]2 (1/r + ...) are distributed, so that each image term is regularized on its own
      and the Coulomb term becomes a constant *)
   pot = Flatten[topTerms[Distribute[#, Plus, Times]] & /@ Select[terms, FreeQ[#, prho | pz] &]];
   kreg = Cancel[Together[w Total[kin /. sub]]];
   preg = Total[(w*((# /. sub) /. halfPowerRule[u, v])) & /@ pot];
   k = kreg + preg - w en;
   (* constant terms of k (such as -2 Z/\[Epsilon]2 from the Coulomb term) are moved to the shell value *)
   kterms = topTerms[k];
   const = Total[Select[kterms, FreeQ[#, u | v | pu | pv] &]];
   heff = k - const;
   tau = Replace[OptionValue["TimeVariable"], Automatic -> \[FormalS]];
   eqs = {D[u[tau], tau] == (D[heff, pu] /. Thread[{u, v, pu, pv} -> Through[{u, v, pu, pv}[tau]]]),
     D[v[tau], tau] == (D[heff, pv] /. Thread[{u, v, pu, pv} -> Through[{u, v, pu, pv}[tau]]]),
     D[pu[tau], tau] == (-D[heff, u] /. Thread[{u, v, pu, pv} -> Through[{u, v, pu, pv}[tau]]]),
     D[pv[tau], tau] == (-D[heff, v] /. Thread[{u, v, pu, pv} -> Through[{u, v, pu, pv}[tau]]])};
   <|"Hamiltonian" -> heff, "ShellValue" -> -const, "NullHamiltonian" -> k,
     "Coordinates" -> {u, v}, "Momenta" -> {pu, pv}, "TimeVariable" -> tau, "TimeRate" -> w,
     "Equations" -> eqs,
     "Substitution" -> sub|>
   ];

SemiparabolicToCylindrical[{u_, v_, pu_, pv_}] :=
  With[{w = u^2 + v^2}, {u v, (u^2 - v^2)/2, (u pv + v pu)/w, (u pu - v pv)/w}];

CylindricalToSemiparabolic[{rho_, z_, prho_, pz_}] :=
  With[{r = Sqrt[rho^2 + z^2]},
   With[{u = Sqrt[r + z], v = Sqrt[r - z]}, {u, v, v prho + u pz, u prho - v pz}]];

(* ---------- planar dielectric cavity ---------- *)

wallType[c_] := Which[c < 0, "Attractive", c > 0, "Repulsive", True, "Neutral"];

Options[RydbergCavityModel] = {"Form" -> "Smooth"};

RydbergCavityModel[{e1_, e2_, e3_}, zeta_, zz_, OptionsPattern[]] :=
  Module[{a, b, c, v1, v2, vpot, ham, form = OptionValue["Form"], rho, z, prho, pz, reg, u, v, pu, pv, en},
   a = (e2 - e1)/(e2 + e1); b = (e2 - e3)/(e2 + e3); c = a b;
   v1 = Switch[form,
     (* Eq. (24) of the manuscript, with the absolute values of the image terms *)
     "Manuscript", -zz/e2 (1/Sqrt[rho^2 + z^2] + a/Sqrt[rho^2 + (2 zeta + z)^2] + b/Sqrt[rho^2 + (2 - 2 zeta - z)^2] +
        c/Sqrt[rho^2 + (2 + Abs[z])^2] + c/Sqrt[rho^2 + (2 - Abs[z])^2]),
     (* the two c terms form an even function of |z|, so |z| can be replaced by z: the potential is smooth at z = 0 *)
     "Smooth", -zz/e2 (1/Sqrt[rho^2 + z^2] + a/Sqrt[rho^2 + (2 zeta + z)^2] + b/Sqrt[rho^2 + (2 - 2 zeta - z)^2] +
        c/Sqrt[rho^2 + (2 + z)^2] + c/Sqrt[rho^2 + (2 - z)^2])];
   (* Eq. (25); inside the slab, -\[Zeta] < z < 1 - \[Zeta], both distances to the walls are positive *)
   v2 = Switch[form,
     "Manuscript", 1/(4 e2) (a/Abs[zeta + z] + b/Abs[1 - zeta - z]),
     "Smooth", 1/(4 e2) (a/(zeta + z) + b/(1 - zeta - z))];
   vpot = v1 + v2;
   ham = (prho^2 + pz^2)/2 + vpot;
   reg = SemiparabolicRegularization[ham, {rho, z}, {prho, pz}, en, {u, v}, {pu, pv}];
   <|"Name" -> "Rydberg atom in a planar dielectric cavity",
     "Parameters" -> <|"\[Epsilon]1" -> e1, "\[Epsilon]2" -> e2, "\[Epsilon]3" -> e3, "\[Zeta]" -> zeta, "Z" -> zz|>,
     "ReflectionCoefficients" -> <|"a" -> a, "b" -> b, "c" -> c|>,
     "Domain" -> {-zeta, 1 - zeta},
     "Walls" -> <|
       "Lower" -> <|"Position" -> -zeta, "Coefficient" -> a, "Type" -> wallType[a]|>,
       "Upper" -> <|"Position" -> 1 - zeta, "Coefficient" -> b, "Type" -> wallType[b]|>|>,
     "Potential" -> Function @@ {{rho, z}, vpot},
     "Hamiltonian" -> Function @@ {{rho, z, prho, pz}, ham},
     "RegularizedHamiltonian" -> Function @@ {{u, v, pu, pv, en}, reg["Hamiltonian"]},
     "ShellValue" -> reg["ShellValue"],
     "Form" -> form,
     "Family" -> "PlanarDielectricCavity", "ParameterVector" -> {e1, e2, e3, zeta, zz}|>
   ];

(* ---------- static analysis on the axis ---------- *)

(* Brent's method at 30 digits when the potential is exact; models built from machine numbers (image series,
   surfaces) are refined at machine precision, which is all their coefficients carry *)
axialRoots[f_, {lo_, hi_}, n_ : 4000] := Module[{zs, vals, idx, exact},
   zs = Subdivide[N[lo], N[hi], n][[2 ;; -2]];
   vals = f /@ zs;
   idx = Flatten[Position[Sign[Most[vals]] Sign[Rest[vals]], -1]];
   exact = Precision[f[SetPrecision[zs[[1]], 40]]] > 30;
   (z /. If[exact,
        FindRoot[f[z], {z, zs[[#]], zs[[# + 1]]}, Method -> "Brent", WorkingPrecision -> 30, AccuracyGoal -> 20, PrecisionGoal -> 20],
        FindRoot[f[z], {z, zs[[#]], zs[[# + 1]]}, Method -> "Brent"]]) & /@ idx];

AxialCriticalPoints[model_Association] :=
  Module[{vp = model["Potential"], lo, hi, dz, zz, hess, classify, eps = 10^-8},
   {lo, hi} = model["Domain"];
   dz = Function[{z0}, Evaluate[D[vp[0, zz], zz] /. zz -> z0]];
   hess[z0_] := {D[vp[r, z0], {r, 2}] /. r -> 0, D[vp[0, zt], {zt, 2}] /. zt -> z0};
   classify[z0_] := Module[{h = N[hess[z0]]}, <|"z" -> N[z0, 12], "Energy" -> N[vp[0, z0], 12],
       "Hessian" -> h, "Kind" -> Which[h[[1]] > 0 && h[[2]] < 0, "Saddle", h[[1]] > 0 && h[[2]] > 0, "Minimum",
         h[[1]] < 0 && h[[2]] < 0, "Maximum", True, "Degenerate"]|>];
   <|"Lower" -> (classify /@ axialRoots[dz, {lo + eps, -eps}]),
     "Upper" -> (classify /@ axialRoots[dz, {eps, hi - eps}])|>
   ];

ChannelStructure[model_Association, en_?NumericQ] :=
  Module[{cps = AxialCriticalPoints[model], walls = model["Walls"]},
   Association[KeyValueMap[Function[{side, w},
       side -> <|"Type" -> w["Type"], "Channel" -> (w["Type"] === "Attractive"),
         "Saddle" -> If[cps[side] === {}, Missing["NoCriticalPoint"], First[cps[side]]],
         "Open" -> And[w["Type"] === "Attractive", cps[side] =!= {} && en > First[cps[side]]["Energy"]]|>],
      walls]]];


(* ---------- stage 2: escape channels, Hill region and the escape engine ---------- *)

(* each channel is a function g(u, v) of the configuration; the orbit has crossed it when g > 0 *)
EscapeChannels[model_Association, delta_ : 1/100, rlat_ : 3] /; KeyExistsQ[model, "ChannelFunction"] :=
  model["ChannelFunction"][delta, rlat];

EscapeChannels[model_Association, delta_ : 1/100, rlat_ : 3] :=
  Module[{u, v, zt, walls = model["Walls"], wall},
   zt = (u^2 - v^2)/2;
   wall[name_, sign_] := With[{w = walls[name]},
     Switch[w["Type"],
      "Repulsive", Nothing,
      "Attractive", <|"Name" -> name, "Kind" -> "Ionization",
        "Function" -> Function @@ {{u, v}, sign*(zt - w["Position"]) + delta}|>,
      "Neutral", <|"Name" -> name, "Kind" -> "DomainBoundary",
        "Function" -> Function @@ {{u, v}, sign*(zt - w["Position"])}|>]];
   (* sign -1 for the lower wall (crossed when z < -\[Zeta] + \[Delta]), +1 for the upper wall (z > 1 - \[Zeta] - \[Delta]) *)
   {wall["Lower", -1], wall["Upper", 1],
    <|"Name" -> "Lateral", "Kind" -> "Lateral", "Function" -> Function @@ {{u, v}, u^2 v^2 - rlat^2}|>}];

HillRegion[model_Association, en_?NumericQ, n_Integer : 300, rhomax_ : 2] :=
  Module[{vp = model["Potential"], lo, hi, rs, zs, mask, lab, iz, seed},
   {lo, hi} = N[model["Domain"]];
   rs = Subdivide[0., N[rhomax], n - 1] + N[rhomax]/(2 (n - 1));
   zs = Subdivide[lo, hi, n + 1][[2 ;; -2]];
   mask = Table[If[vp[r, z] <= en, 1, 0], {z, zs}, {r, rs}];
   lab = MorphologicalComponents[mask, CornerNeighbors -> False];
   iz = First[Ordering[Abs[zs], 1]];
   seed = lab[[iz, 1]];
   If[seed == 0, Return[<|"Lower" -> False, "Upper" -> False, "Lateral" -> False, "Bounded" -> True|>]];
   With[{lw = MemberQ[lab[[1]], seed], up = MemberQ[lab[[-1]], seed], lat = MemberQ[lab[[All, -1]], seed]},
    <|"Lower" -> lw, "Upper" -> up, "Lateral" -> lat, "Bounded" -> ! (lw || up || lat)|>]];

CavityInitialConditions[model_Association, en_?NumericQ, n_Integer, seed_Integer] :=
  Module[{vp = model["Potential"], rs, allowed, rmax},
   rs = Subdivide[0.001, 3., 3000];
   allowed = Select[rs, vp[#, 0.] < en &];
   If[allowed === {}, Return[{}]];
   rmax = Max[allowed];
   BlockRandom[SeedRandom[seed];
    Table[Module[{r, pm, pr, pz},
      r = RandomReal[{0.001, rmax}];
      While[vp[r, 0.] >= en, r = RandomReal[{0.001, rmax}]];
      pm = Sqrt[2 (en - vp[r, 0.])];
      pr = RandomReal[{-pm, pm}];
      pz = RandomChoice[{-1, 1}] Sqrt[Max[0., pm^2 - pr^2]];
      {r, 0., pr, pz}], {n}]]];

(* scalar code that evaluates a list of expressions at the point ins and stores them in outs *)
scalarCode[exprs_List, xs_List, ins_List, outs_List] :=
  Module[{held, vars, asg, vals},
   held = Replace[Experimental`OptimizeExpression[exprs /. Thread[xs -> ins]],
     {Experimental`OptimizedExpression[Block[v_, CompoundExpression[a___, l_List]]] :> Hold[v, {a}, l],
      Experimental`OptimizedExpression[Block[v_, l_List]] :> Hold[v, {}, l],
      Experimental`OptimizedExpression[l_List] :> Hold[{}, {}, l],
      l_List :> Hold[{}, {}, l]}];
   vars = Extract[held, {1}, inputString];
   asg = Extract[held, {2}, Function[x, Map[inputString, Unevaluated[x]], HoldAll]];
   asg = If[ListQ[asg], asg, {}];
   vals = Table[Extract[held, {3, i}, inputString], {i, Length[outs]}];
   "Module[" <> vars <> ", " <> StringRiffle[Join[asg, MapThread[#1 <> " = " <> #2 &, {outs, vals}]], "; "] <> "]"];
inputString[e_] := ToString[Unevaluated[e], InputForm, NumberMarks -> False];
SetAttributes[inputString, HoldAll];

loopName[s_String] := "EscapeDynamicsLoop`" <> s;

(* compiled integrator: fixed-step RK4 in the fictitious time, physical clock dt = (u^2 + v^2) d\[Tau], channel tests,
   linear interpolation of the crossing, counting of upward crossings of the section and monitoring of K.
   A spec holds the regularized Hamiltonian K(x, E, p) in the state symbols x, the energy symbol E and the parameter
   symbols p, the channel functions g_k (crossed when g_k > 0), the section function and the step factor.
   Each row of the input is {u, v, pu, pv, E, p1, ..., pn}, so one compiled function serves a whole family of models. *)
integratorCode[spec_Association] :=
  Module[{xs = spec["xs"], en = spec["en"], ps = spec["ps"], kexpr = spec["K"], rhs, gs, which, sect, X, XO, Y, KV, A, EN,
    PS, all, toX, toY, toXO, code, nc, pick, fac},
   rhs = N[{D[kexpr, xs[[3]]], D[kexpr, xs[[4]]], -D[kexpr, xs[[1]]], -D[kexpr, xs[[2]]]}];
   gs = N[spec["G"]]; sect = N[spec["Section"]]; fac = N[spec["Factor"]];
   nc = Length[gs];
   X = loopName /@ {"x1", "x2", "x3", "x4"}; XO = loopName /@ {"o1", "o2", "o3", "o4"};
   Y = loopName /@ {"y1", "y2", "y3", "y4"}; KV = loopName /@ {"k1", "k2", "k3", "k4"};
   A = loopName /@ {"a1", "a2", "a3", "a4"}; EN = loopName["en"];
   PS = Table[loopName["p" <> ToString[j]], {j, Length[ps]}];
   all = Join[xs, {en}, ps];
   toX = Thread[all -> ToExpression /@ Join[X, {EN}, PS]];
   toY = Thread[all -> ToExpression /@ Join[Y, {EN}, PS]];
   toXO = Thread[all -> ToExpression /@ Join[XO, {EN}, PS]];
   which = Fold[With[{c = #2[[1]], j = #2[[2]]}, If[c > 0., j, #1]] &, 0, Reverse@Transpose[{gs /. toX, Range[nc]}]];
   (* the channel function of the channel k that was crossed; kSlot is written as the loop variable k *)
   pick[gl_] := StringReplace[inputString @@ {Fold[With[{g = #2[[1]], j = #2[[2]]}, If[kSlot == j, g, #1]] &, 0.,
        Reverse@Transpose[{gl, Range[nc]}]]}, "EChanLopez`EscapeDynamics`Private`kSlot" | "kSlot" -> "k"];
   code = StringJoin[
     "Function[{Typed[init, \"PackedArray\"::[\"Real64\", 2]], Typed[dt, \"Real64\"], Typed[nmax, \"MachineInteger\"], ",
     "Typed[tmax, \"Real64\"], Typed[tol, \"Real64\"]}, ",
     "Module[{npts = Length[init], out = Table[0., {Length[init]}, {5}], tt = 0., told = 0., j = 0, k = 0, w = 0., h = 0., ",
     "c = 0., ca = 0., kk = 0., k0 = 0., err = 0., errmax = 0., sold = 0., snew = 0., ncross = 0, gold = 0., gnew = 0., hs = 0., ",
     StringRiffle[# <> " = 0." & /@ Join[{EN}, PS, X, XO, Y, KV, A], ", "], "}, ",
     "Do[", StringRiffle[MapIndexed[#1 <> " = init[[i, " <> ToString[First[#2]] <> "]]" &, Join[X, {EN}, PS]], "; "], "; ",
     "tt = 0.; j = 0; k = 0; ncross = 0; errmax = 0.; ",
     scalarCode[{kexpr}, all, ToExpression /@ Join[X, {EN}, PS], {"kk"}], "; k0 = kk; ",
     "sold = ", inputString @@ {sect /. toX}, "; ",
     "While[j < nmax && k == 0 && tt < tmax, ",
     StringRiffle[Join[MapThread[#1 <> " = " <> #2 &, {XO, X}], MapThread[#1 <> " = " <> #2 &, {Y, X}],
       (# <> " = 0." &) /@ A], "; "], "; told = tt; ca = 0.; ",
     (* the step shrinks near a wall, where the image force grows like the inverse square of the distance *)
     "hs = dt * (", inputString @@ {fac /. toX}, "); ",
     "Do[w = If[m == 1 || m == 4, 1., 2.]; h = If[m == 3, hs, hs/2]; ",
     scalarCode[rhs, all, ToExpression /@ Join[Y, {EN}, PS], KV], "; ",
     "c = 1. * (", inputString @@ {Lookup[spec, "Rate", xs[[1]]^2 + xs[[2]]^2] /. toY}, "); ca = ca + w c; ",
     StringRiffle[MapThread[#1 <> " = " <> #1 <> " + w " <> #2 &, {A, KV}], "; "], "; ",
     StringRiffle[MapThread[#1 <> " = " <> #2 <> " + h " <> #3 &, {Y, X, KV}], "; "], ", {m, 4}]; ",
     "tt = tt + hs/6 ca; ",
     StringRiffle[MapThread[#1 <> " = " <> #1 <> " + hs/6 " <> #2 &, {X, A}], "; "], "; j = j + 1; ",
     "snew = ", inputString @@ {sect /. toX}, "; If[sold < 0. && snew >= 0., ncross = ncross + 1]; sold = snew; ",
     scalarCode[{kexpr}, all, ToExpression /@ Join[X, {EN}, PS], {"kk"}], "; ",
     "err = Abs[kk - k0]; If[err > errmax, errmax = err]; ",
     (* a crossed channel takes precedence; an energy error above the tolerance stops the orbit as a failure *)
     "k = ", inputString @@ {which}, "; If[k == 0 && ! (err <= tol), k = -1]]; ",
     "If[k > 0, ",
     "gold = ", pick[gs /. toXO], "; ",
     "gnew = ", pick[gs /. toX], "; ",
     "If[gnew > gold, tt = told + (tt - told) (-gold)/(gnew - gold)]]; ",
     "out[[i, 1]] = tt; out[[i, 2]] = 1. k; out[[i, 3]] = 1. ncross; out[[i, 4]] = errmax; out[[i, 5]] = 1. j, ",
     "{i, npts}]; out]]"];
   code];

If[! AssociationQ[$integratorCache], $integratorCache = <||>];

(* step factor of a cavity: 1 away from the walls and (d/\[Lambda])^(3/2) at a distance d < \[Lambda] from the nearer wall,
   the scaling of the fall time in a 1/d potential *)
stepFactor[model_Association, lambda_] /; KeyExistsQ[model, "StepFactor"] := model["StepFactor"][lambda];

stepFactor[model_Association, lambda_] := Module[{u, v, zt, lo, hi},
   {lo, hi} = model["Domain"]; zt = (u^2 - v^2)/2;
   If[lambda === None, Function @@ {{u, v}, 1}, Function @@ {{u, v}, Min[1, (Max[Min[zt - lo, hi - zt], 10^-6]/lambda)^(3/2)]}]];

(* spec of one numeric model, without parameters *)
modelSpec[model_Association, delta_, rlat_, section_, lambda_] :=
  Module[{xs = Table[Unique["edx"], {4}], en = Unique["eden"]},
   <|"K" -> model["RegularizedHamiltonian"] @@ Append[xs, en], "xs" -> xs, "en" -> en, "ps" -> {},
     "G" -> ((#["Function"] @@ xs[[1 ;; 2]]) & /@ EscapeChannels[model, delta, rlat]),
     "Section" -> section @@ xs, "Factor" -> stepFactor[model, lambda] @@ xs[[1 ;; 2]],
     "Rate" -> If[KeyExistsQ[model, "TimeRate"], model["TimeRate"] @@ xs[[1 ;; 2]], xs[[1]]^2 + xs[[2]]^2]|>];

(* spec of the whole family of planar dielectric cavities, with parameters {\[Epsilon]1, \[Epsilon]2, \[Epsilon]3, \[Zeta], Z}:
   each wall is an ionization channel when it attracts (\[Epsilon] outside larger than \[Epsilon]2), a domain boundary when it is
   neutral, and is never crossed when it repels; the channels are always {Lower, Upper, Lateral} *)
cavitySpec[delta_, rlat_, section_, lambda_] :=
  Module[{xs = Table[Unique["edx"], {4}], en = Unique["eden"], ps = Table[Unique["edp"], {5}], m, zt, gl, gu, fac},
   m = RydbergCavityModel[ps[[1 ;; 3]], ps[[4]], ps[[5]]];
   zt = (xs[[1]]^2 - xs[[2]]^2)/2;
   (* If holds its branches, so the expressions are inserted with With *)
   {gl, gu} = With[{z = zt, e1 = ps[[1]], e2 = ps[[2]], e3 = ps[[3]], zeta = ps[[4]], d = delta},
     {If[e1 > e2, -(z + zeta) + d, If[e1 == e2, -(z + zeta), -1.]],
      If[e3 > e2, z - (1 - zeta) + d, If[e3 == e2, z - (1 - zeta), -1.]]}];
   fac = If[lambda === None, 1, Min[1, (Max[Min[zt + ps[[4]], 1 - ps[[4]] - zt], 10^-6]/lambda)^(3/2)]];
   <|"K" -> m["RegularizedHamiltonian"] @@ Append[xs, en], "xs" -> xs, "en" -> en, "ps" -> ps,
     "G" -> {gl, gu, xs[[1]]^2 xs[[2]]^2 - rlat^2}, "Section" -> section @@ xs, "Factor" -> fac|>];

familyQ[model_Association] := MemberQ[{"PlanarDielectricCavity", "PlanarSlab"}, model["Family"]];
familyKey[model_Association] := Switch[model["Family"], "PlanarDielectricCavity", "PlanarDielectricCavity",
   "PlanarSlab", {"PlanarSlab", model["Slots"]}];
familySpec[model_Association, delta_, rlat_, section_, lambda_] := Switch[model["Family"],
   "PlanarDielectricCavity", cavitySpec[delta, rlat, section, lambda],
   "PlanarSlab", slabSpec[model["Slots"], delta, rlat, section, lambda]];
(* the step starts to shrink at a distance \[Lambda] from a wall; by default \[Lambda] = Max[1/10, 5 \[Delta]], so that the step is already
   reduced when an orbit grazes the ionization threshold at distance \[Delta] *)
wallScale[Automatic, delta_] := Max[1/10, 5 delta];
wallScale[lambda_, _] := lambda;
regularizedQ[model_Association] := Lookup[model, "Regularization", "Semiparabolic"] =!= None;

(* one compiled integrator per family (or per model), threshold, lateral radius, section and wall scale *)
compiledIntegrator[model_Association, delta_, rlat_, section_, lambda_] /; model["Family"] === "PlanarSlab" :=
  With[{g = $slabLoopFunction, nI = model["Slots"][[1]], nS = model["Slots"][[2]], d = N[delta], r = N[rlat],
    l = If[lambda === None, 0., N[lambda]]},
   If[Head[g] =!= CompiledCodeFunction, $Failed,
    Function[{init, ds, nm, tm, tol}, g[init, nI, nS, ds, nm, tm, tol, d, r, l, 0][[All, 1 ;; 5]]]]];

compiledIntegrator[model_Association, delta_, rlat_, section_, lambda_] :=
  With[{key = Hash[If[familyQ[model], {familyKey[model], delta, rlat, section, lambda},
       {model["Name"], model["Parameters"], model["Form"], delta, rlat, section, lambda}]]},
   Lookup[$integratorCache, key,
    Module[{cf = Quiet[FunctionCompile[ToExpression[integratorCode[
           If[familyQ[model], familySpec[model, delta, rlat, section, lambda], modelSpec[model, delta, rlat, section, lambda]]],
           InputForm]]]},
     If[Head[cf] === CompiledCodeFunction, $integratorCache[key] = cf, $Failed]]]];

(* names and kinds of the channels in the order the integrator tests them *)
channelTable[model_Association, delta_, rlat_] :=
  If[familyQ[model],
   With[{kind = Switch[#, "Attractive", "Ionization", "Neutral", "DomainBoundary", _, "Closed"] &},
    {{"Lower", "Upper", "Lateral"}, {kind[model["Walls"]["Lower"]["Type"]], kind[model["Walls"]["Upper"]["Type"]], "Lateral"}}],
   With[{ch = EscapeChannels[model, delta, rlat]}, {Lookup[ch, "Name"], Lookup[ch, "Kind"]}]];

EscapeDynamics::comp = "The integrator for this model could not be compiled.";
EscapeDynamics::states = "The states must be a list of numeric {\[Rho], z, p\[Rho], pz}.";

Options[EscapeDynamics] = {"StepSize" -> 0.01, "MaxTime" -> 100., "MaxSteps" -> 10^7, "Threshold" -> 1/100,
   "LateralRadius" -> 3, "WallScale" -> Automatic, "Section" -> Automatic, "EnergyTolerance" -> 10^-4, "HillCheck" -> True, "HillResolution" -> 300,
   "Parallel" -> False, "Energy" -> Automatic, "Coordinates" -> "Cylindrical"};

EscapeDynamics[model_Association, states_List, OptionsPattern[]] :=
  Module[{st = N[states], ham = model["Hamiltonian"], ens, channels, section, cf, hill, bounded, idx, init, res, row,
    kinds, names, nmax = OptionValue["MaxSteps"], tmax = N[OptionValue["MaxTime"]], semi, en = OptionValue["Energy"]},
   If[! MatrixQ[st, NumericQ] || Last[Dimensions[st]] =!= 4, Message[EscapeDynamics::states]; Return[$Failed]];
   (* states may be given in semiparabolic coordinates; near the nucleus this avoids the loss of precision of the
      cylindrical momenta, which grow like 1/Sqrt[r] *)
   semi = If[OptionValue["Coordinates"] === "Semiparabolic" || ! regularizedQ[model], st, CylindricalToSemiparabolic /@ st];
   ens = If[NumericQ[en], ConstantArray[N[en], Length[st]],
     If[OptionValue["Coordinates"] === "Semiparabolic" && regularizedQ[model], ham @@@ (SemiparabolicToCylindrical /@ st), ham @@@ st]];
   {names, kinds} = channelTable[model, OptionValue["Threshold"], OptionValue["LateralRadius"]];
   (* default section: the plane z = 0 (u = \[PlusMinus]v), crossed upward when u^2 - v^2 changes from negative to positive *)
   section = Replace[OptionValue["Section"], Automatic -> Function[{u, v, pu, pv}, u^2 - v^2]];
   (* states whose energy closes every boundary of the Hill region are bounded for all times; they are not integrated *)
   hill = If[TrueQ[OptionValue["HillCheck"]] && model["Family"] === "PlanarDielectricCavity",
     AssociationMap[HillRegion[model, #, OptionValue["HillResolution"]] &, Union[Round[ens, 10.^-10]]], <||>];
   bounded = If[hill === <||>, ConstantArray[False, Length[st]], TrueQ[hill[Round[#, 10.^-10]]["Bounded"]] & /@ ens];
   idx = Flatten[Position[bounded, False]];
   res = ConstantArray[{0., 0., 0., 0., 0.}, Length[st]];
   If[idx =!= {},
    cf = compiledIntegrator[model, OptionValue["Threshold"], OptionValue["LateralRadius"], section, wallScale[OptionValue["WallScale"], OptionValue["Threshold"]]];
    If[cf === $Failed, Message[EscapeDynamics::comp]; Return[$Failed]];
    init = Developer`ToPackedArray[N[MapThread[Join[#1, {#2}, If[familyQ[model], model["ParameterVector"], {}]] &,
         {semi[[idx]], ens[[idx]]}]]];
    res[[idx]] = With[{f = cf, ds = N[OptionValue["StepSize"]], tol = N[OptionValue["EnergyTolerance"]], nm = nmax, tm = tmax},
      If[TrueQ[OptionValue["Parallel"]] && Length[idx] > 50,
       (* chunks of states on the subkernels; the compiled integrator travels inside the closure *)
       If[$KernelCount == 0, LaunchKernels[]];
       Join @@ ParallelMap[f[#, ds, nm, tm, tol] &, Partition[init, UpTo[Ceiling[Length[init]/(4 Max[1, $KernelCount])]]],
         Method -> "FinestGrained"],
       f[init, ds, nm, tm, tol]]]];
   row[i_] := Module[{r = res[[i]], k},
     k = Round[r[[2]]];
     <|"ID" -> i, "InitialState" -> states[[i]], "Energy" -> ens[[i]],
      "Status" -> Which[bounded[[i]], "EnergyBounded", k == -1, "IntegrationFailure",
        k > 0, Switch[kinds[[k]], "Ionization", "Escaped", "DomainBoundary", "LeftDomain", "Lateral", "ReachedLateralRadius"],
        r[[1]] >= tmax, "NotEscapedByTMax", True, "NotEscapedByMaxSteps"],
      "Channel" -> If[k > 0, names[[k]], None],
      "EscapeTime" -> If[k > 0, r[[1]], Missing["NotEscaped"]],
      "Crossings" -> Round[r[[3]]], "EnergyError" -> r[[4]], "Steps" -> Round[r[[5]]],
      "IntegrationStatus" -> Which[bounded[[i]], "NotIntegrated", k == -1, "Failed", True, "Completed"]|>];
   Table[row[i], {i, Length[st]}]];

(* ---------- stage 3: sections, escape maps and channel statistics ---------- *)

(* section coordinates {q, s} in the regularized variables, which stay finite at the nucleus:
   Equatorial: u = v = q, s = (pu + pv)/Sqrt[2], d = (pu - pv)/Sqrt[2] > 0 (pz > 0); canonical pair (Sqrt[2] q, s);
   Axial: v = 0, u = q, s = pu, pv > 0 *)
sectionPotential[model_Association, en_, name_String] /; KeyExistsQ[Lookup[model, "Sections", <||>], name] :=
  With[{f = model["Sections"][name]["Potential"]}, Function[q, f[q, en]]];
sectionPotential[model_Association, en_, "Equatorial"] := Function[q, model["RegularizedHamiltonian"][q, q, 0, 0, en]];
sectionPotential[model_Association, en_, "Axial"] := Function[q, model["RegularizedHamiltonian"][q, 0, 0, 0, en]];

SectionGeometry[model_Association, en_?NumericQ, section_String, npts_Integer : 2000] :=
  Module[{w = sectionPotential[model, en, section], shell = N[model["ShellValue"]], qcap, qs, room, ok, qmax, smax},
   (* the axial section must stay inside the slab: z = q^2/2 < 1 - \[Zeta] *)
   qcap = Which[KeyExistsQ[Lookup[model, "Sections", <||>], section], N[model["Sections"][section]["Cap"]],
     section === "Axial", Sqrt[2 (Last[N[model["Domain"]]])] 0.999, True, 3.];
   qs = Rest[Subdivide[0., qcap, npts]];
   room = (2 (shell - w[#]) &) /@ qs;
   ok = Pick[qs, Positive[room]];
   qmax = If[ok === {}, 0., Max[ok]];
   (* near the upper wall the axial section opens without bound; its momentum range is taken from q < 0.9 qmax *)
   smax = Sqrt[Max[Select[If[section === "Axial", Pick[room, Thread[qs < 0.9 qmax]], room], # > 0 &]]];
   <|"Section" -> section, "Energy" -> en, "QRange" -> {-qmax, qmax}, "SRange" -> {-smax, smax},
     "Boundary" -> Join[Select[Transpose[{qs, Sqrt[Clip[room, {0, Infinity}]]}], #[[1]] <= qmax &],
       Reverse[Select[Transpose[{qs, -Sqrt[Clip[room, {0, Infinity}]]}], #[[1]] <= qmax &]]]|>];

sectionPoint[model_Association, en_?NumericQ, section_String, {q_?NumericQ, s_?NumericQ}] :=
  Module[{d2 = 2 (N[model["ShellValue"]] - sectionPotential[model, en, section][N[q]]) - s^2, d},
   If[! (d2 > 0), Return[Missing["OutsideEnergyRegion"]]];
   d = Sqrt[d2];
   Switch[section,
    _?(KeyExistsQ[Lookup[model, "Sections", <||>], #] &), N[model["Sections"][section]["Embed"][q, s, d]],
    "Equatorial", N[{q, q, (s + d)/Sqrt[2], (s - d)/Sqrt[2]}],
    "Axial", N[{q, 0, s, d}]]];

SectionState[model_Association, en_?NumericQ, section_String, {q_?NumericQ, s_?NumericQ}] :=
  Replace[sectionPoint[model, en, section, {q, s}], p_List :> If[regularizedQ[model], SemiparabolicToCylindrical[p], p]];

Options[EscapeMap] = Join[{"QRange" -> Automatic, "SRange" -> Automatic}, Options[EscapeDynamics] /. ("Parallel" -> False) -> ("Parallel" -> True)];

EscapeMap[model_Association, en_?NumericQ, section_String, n_Integer, opts : OptionsPattern[]] :=
  Module[{geo = SectionGeometry[model, en, section], qr, sr, qs, ss, pts, states, valid, rows, grid, edOpts},
   qr = Replace[OptionValue["QRange"], Automatic -> geo["QRange"]];
   sr = Replace[OptionValue["SRange"], Automatic -> geo["SRange"]];
   (* cell centres, so that the grid never sits on the nucleus or on the boundary *)
   qs = Subdivide[qr[[1]], qr[[2]], n] // MovingAverage[#, 2] &;
   ss = Subdivide[sr[[1]], sr[[2]], n] // MovingAverage[#, 2] &;
   pts = Flatten[Table[{q, s}, {s, ss}, {q, qs}], 1];
   states = sectionPoint[model, en, section, #] & /@ pts;
   valid = Flatten[Position[states, _List, {1}, Heads -> False]];
   edOpts = FilterRules[{opts, Options[EscapeMap]}, Options[EscapeDynamics]];
   rows = EscapeDynamics[model, states[[valid]], "Coordinates" -> "Semiparabolic", "Energy" -> en, Sequence @@ edOpts];
   grid[key_, default_] := Partition[ReplacePart[ConstantArray[default, Length[pts]],
       Thread[valid -> Lookup[rows, key]]], n];
   <|"Model" -> model["Parameters"], "Section" -> section, "Energy" -> en, "Q" -> qs, "S" -> ss,
     "QRange" -> qr, "SRange" -> sr, "Boundary" -> geo["Boundary"],
     "Labels" -> Lookup[Lookup[Lookup[model, "Sections", <||>], section, <||>], "Labels", Automatic],
     "Status" -> grid["Status", "Forbidden"], "Channel" -> grid["Channel", None],
     "EscapeTime" -> grid["EscapeTime", Missing["Forbidden"]],
     "MaxTime" -> OptionValue["MaxTime"],
     "Counts" -> <|"Status" -> Counts[Lookup[rows, "Status"]], "Channel" -> Counts[Lookup[rows, "Channel"]]|>,
     "MaxEnergyError" -> Max[Lookup[Select[rows, #["IntegrationStatus"] == "Completed" &], "EnergyError", {0}]]|>];

$channelColors = <|"Lower" -> RGBColor[0.24, 0.47, 0.76], "Upper" -> RGBColor[0.89, 0.47, 0.16],
   "Lateral" -> RGBColor[0.35, 0.65, 0.35]|>;
channelColor[name_] := Lookup[$channelColors, name,
   ColorData[97][1 + Mod[Hash[name], 9]]];

sectionLabels[map_Association] := Which[
   KeyExistsQ[map, "Labels"] && ListQ[map["Labels"]], map["Labels"],
   map["Section"] === "Equatorial", {"q = u = v", "s = (\!\(\*SubscriptBox[\(p\), \(u\)]\) + \!\(\*SubscriptBox[\(p\), \(v\)]\))/\!\(\*SqrtBox[\(2\)]\)"},
   map["Section"] === "Axial", {"u (v = 0)", "\!\(\*SubscriptBox[\(p\), \(u\)]\)"},
   True, {"q", "s"}];

$statusColors = <|"NotEscapedByTMax" -> GrayLevel[0.62], "NotEscapedByMaxSteps" -> GrayLevel[0.62],
   "EnergyBounded" -> GrayLevel[0.4], "IntegrationFailure" -> RGBColor[0.85, 0.1, 0.1], "Forbidden" -> White|>;

Options[EscapeMapPlot] = {"Orbits" -> {}, ImageSize -> 360};

EscapeMapPlot[map_Association, OptionsPattern[]] :=
  Module[{tmax = N[map["MaxTime"]], tcol, ccol, img, frame, orbits = OptionValue["Orbits"], labels, panels,
    used, tLegend, cLegend},
   (* escape time on a logarithmic scale, 0 to tmax *)
   tcol[t_] := ColorData["SunsetColors"][0.9 Log[1 + t]/Log[1 + tmax]];
   (* row 1 of a Raster is drawn at the bottom, which is where the smallest s sits *)
   img[f_] := Raster[Map[List @@ ColorConvert[f[#], "RGB"] &, Transpose[{map["Status"], map["Channel"], map["EscapeTime"]}, {3, 1, 2}], {2}],
     {{map["QRange"][[1]], map["SRange"][[1]]}, {map["QRange"][[2]], map["SRange"][[2]]}}];
   labels = sectionLabels[map];
   frame[r_, title_] := Graphics[{r, {GrayLevel[0.1], AbsoluteThickness[1], Line[map["Boundary"]], Line[{-1, 1} # & /@ map["Boundary"]]},
      {Black, AbsolutePointSize[1.2], Point /@ orbits}},
     Frame -> True, FrameLabel -> labels, PlotLabel -> title, AspectRatio -> 1, ImageSize -> OptionValue[ImageSize],
     PlotRange -> {map["QRange"], map["SRange"]}, Background -> White];
   panels = {
     frame[img[Function[x, Which[x[[1]] === "Escaped" || x[[1]] === "LeftDomain" || x[[1]] === "ReachedLateralRadius",
          tcol[x[[3]]], True, $statusColors[x[[1]]]]]], "escape time"],
     frame[img[Function[x, Which[x[[2]] =!= None, If[x[[1]] === "LeftDomain", RGBColor[0.55, 0.3, 0.7], channelColor[x[[2]]]],
          True, $statusColors[x[[1]]]]]], "escape channel"]};
   used = DeleteCases[Union[Flatten[map["Channel"]]], None];
   (* the legend must not refer to local symbols, so that a saved notebook still draws it *)
   tLegend = With[{tm = tmax}, BarLegend[{ColorData["SunsetColors"][0.9 Log[1 + #]/Log[1 + tm]] &, {0, tm}}, LegendLabel -> "time", LegendMarkerSize -> 200]];
   cLegend = SwatchLegend[Join[channelColor /@ used, {GrayLevel[0.62], GrayLevel[0.4]}],
     Join[used, {"not escaped by \!\(\*SubscriptBox[\(t\), \(max\)]\)", "bounded"}]];
   Row[{Legended[panels[[1]], tLegend], Spacer[10], Legended[panels[[2]], cLegend]}]];

SectionOrbits[model_Association, en_?NumericQ, section_String, seeds_List, tmax_?NumericQ,
   delta_ : 1/100] :=
  Module[{k, u, v, pu, pv, tt, s, sub, chans = EscapeChannels[model, delta, 3], one, rate, sec},
   k = model["RegularizedHamiltonian"][u, v, pu, pv, en];
   rate = If[KeyExistsQ[model, "TimeRate"], model["TimeRate"][u, v], u^2 + v^2];
   sec = Lookup[Lookup[model, "Sections", <||>], section, None];
   sub = {u -> u[s], v -> v[s], pu -> pu[s], pv -> pv[s]};
   one[seed_] := Module[{y0 = sectionPoint[model, en, section, seed]},
     If[MissingQ[y0], Return[{}, Module]];
     Flatten[Reap[NDSolve[Join[{u'[s] == (D[k, pu] /. sub), v'[s] == (D[k, pv] /. sub), pu'[s] == (-D[k, u] /. sub),
           pv'[s] == (-D[k, v] /. sub), tt'[s] == (rate /. sub), u[0] == y0[[1]], v[0] == y0[[2]], pu[0] == y0[[3]],
           pv[0] == y0[[4]], tt[0] == 0, WhenEvent[tt[s] > tmax, "StopIntegration"],
           Switch[section,
            _?(sec =!= None &), With[{g = sec["Crossing"] @@ Through[{u, v, pu, pv}[s]],
               c = sec["Direction"] @@ Through[{u, v, pu, pv}[s]], r = sec["Record"] @@ Through[{u, v, pu, pv}[s]]},
              WhenEvent[g == 0, If[c, Sow[r]]]],
            "Equatorial", WhenEvent[u[s] - v[s] == 0, If[pu[s] > pv[s], Sow[{u[s], (pu[s] + pv[s])/Sqrt[2]}]]],
            "Axial", WhenEvent[v[s] == 0, If[pv[s] > 0, Sow[{u[s], pu[s]}]]]]},
          WhenEvent[#["Function"][u[s], v[s]] > 0, "StopIntegration"] & /@ chans], {u, v, pu, pv, tt}, {s, 0, 10^5},
         MaxSteps -> Infinity, PrecisionGoal -> 10, AccuracyGoal -> 10]][[2]], 1]];
   one /@ seeds];

Options[EscapeStatistics] = Join[{"Seed" -> 2026, "Section" -> Automatic}, Options[EscapeDynamics] /. ("Parallel" -> False) -> ("Parallel" -> True)];

EscapeStatistics[model_Association, en_?NumericQ, n_Integer, times_List, opts : OptionsPattern[]] :=
  Module[{sname = Replace[OptionValue["Section"], Automatic -> Lookup[model, "DefaultSection", "Equatorial"]], geo, pts,
    states, rows, stats, edOpts},
   geo = SectionGeometry[model, en, sname];
   (* uniform in the canonical section coordinates (Sqrt[2] q, s), the invariant measure of the section *)
   states = BlockRandom[SeedRandom[OptionValue["Seed"]];
     Module[{acc = {}, p, st},
      While[Length[acc] < n,
       p = {RandomReal[geo["QRange"]], RandomReal[geo["SRange"]]};
       st = sectionPoint[model, en, sname, p];
       If[ListQ[st], AppendTo[acc, st]]];
      acc]];
   edOpts = FilterRules[{opts, "MaxTime" -> Max[times], Options[EscapeStatistics]}, Options[EscapeDynamics]];
   edOpts = DeleteCases[edOpts, "Section" -> _];
   rows = EscapeDynamics[model, states, "Coordinates" -> "Semiparabolic", "Energy" -> en, Sequence @@ edOpts];
   stats = Table[Module[{esc = Select[rows, NumberQ[#["EscapeTime"]] && #["EscapeTime"] <= T &], nl, nu, nlat},
      nl = Count[(#["Channel"] & /@ esc), "Lower"]; nu = Count[(#["Channel"] & /@ esc), "Upper"];
      nlat = Count[(#["Channel"] & /@ esc), "Lateral"];
      T -> <|"EscapedFraction" -> N[Length[esc]/n], "Lower" -> nl, "Upper" -> nu, "Lateral" -> nlat,
        "PLower" -> If[nl + nu > 0, N[nl/(nl + nu)], Missing["NoEscapes"]],
        "PUpper" -> If[nl + nu > 0, N[nu/(nl + nu)], Missing["NoEscapes"]],
        "Asymmetry" -> If[nl + nu > 0, N[(nu - nl)/(nl + nu)], Missing["NoEscapes"]],
        "Channels" -> Counts[(#["Channel"] & /@ esc)]|>], {T, Sort[times]}];
   <|"Model" -> model["Parameters"], "Energy" -> en, "Samples" -> n, "ByTime" -> Association[stats],
     "Status" -> Counts[Lookup[rows, "Status"]],
     "MaxEnergyError" -> Max[Lookup[Select[rows, #["IntegrationStatus"] == "Completed" &], "EnergyError", {0}]]|>];

(* ---------- stage 4: finite-time Lyapunov exponents, classification and transient trapping ---------- *)

(* the same RK4 loop as integratorCode, carrying a tangent vector \[Delta] with \[Delta]' = J \[Delta], J the Jacobian of the regularized
   flow; after every step \[Delta] is renormalized and Log|\[Delta]| is accumulated in S. The exponent per unit of physical time is
   S/t. Output row: {t, k, S, S at the first t >= tmax/2, that time, max |K - K0|, steps} *)
lyapunovIntegratorCode[spec_Association] :=
  Module[{xs = spec["xs"], en = spec["en"], ps = spec["ps"], kexpr = spec["K"], rhs, jd, ds, gs, which, sect, X, XO, Y, KV,
    A, DV, YD, L, B, EN, PS, all, allT, toX, toXO, code, nc, pick, fac, d0},
   rhs = N[{D[kexpr, xs[[3]]], D[kexpr, xs[[4]]], -D[kexpr, xs[[1]]], -D[kexpr, xs[[2]]]}];
   ds = Table[Unique["edd"], {4}];
   jd = N[D[rhs, {xs}] . ds];
   gs = N[spec["G"]]; fac = N[spec["Factor"]];
   nc = Length[gs];
   X = loopName /@ {"x1", "x2", "x3", "x4"}; XO = loopName /@ {"o1", "o2", "o3", "o4"};
   Y = loopName /@ {"y1", "y2", "y3", "y4"}; KV = loopName /@ {"k1", "k2", "k3", "k4"};
   A = loopName /@ {"a1", "a2", "a3", "a4"}; DV = loopName /@ {"d1", "d2", "d3", "d4"};
   YD = loopName /@ {"e1", "e2", "e3", "e4"}; L = loopName /@ {"l1", "l2", "l3", "l4"}; B = loopName /@ {"b1", "b2", "b3", "b4"};
   EN = loopName["en"];
   PS = Table[loopName["p" <> ToString[j]], {j, Length[ps]}];
   all = Join[xs, {en}, ps]; allT = Join[xs, {en}, ps, ds];
   toX = Thread[all -> ToExpression /@ Join[X, {EN}, PS]];
   toXO = Thread[all -> ToExpression /@ Join[XO, {EN}, PS]];
   which = Fold[With[{c = #2[[1]], j = #2[[2]]}, If[c > 0., j, #1]] &, 0, Reverse@Transpose[{gs /. toX, Range[nc]}]];
   pick[gl_] := StringReplace[inputString @@ {Fold[With[{g = #2[[1]], j = #2[[2]]}, If[kSlot == j, g, #1]] &, 0.,
        Reverse@Transpose[{gl, Range[nc]}]]}, "EChanLopez`EscapeDynamics`Private`kSlot" | "kSlot" -> "k"];
   (* a fixed initial tangent direction, not aligned with any coordinate axis *)
   d0 = N[Normalize[{0.5, -0.3, 0.7, 0.4}]];
   code = StringJoin[
     "Function[{Typed[init, \"PackedArray\"::[\"Real64\", 2]], Typed[dt, \"Real64\"], Typed[nmax, \"MachineInteger\"], ",
     "Typed[tmax, \"Real64\"], Typed[tol, \"Real64\"]}, ",
     "Module[{npts = Length[init], out = Table[0., {Length[init]}, {7}], tt = 0., told = 0., j = 0, k = 0, w = 0., h = 0., ",
     "c = 0., ca = 0., kk = 0., k0 = 0., err = 0., errmax = 0., gold = 0., gnew = 0., hs = 0., ",
     "lsum = 0., lhalf = 0., thalf = 0., half = 0, nrm = 0., ",
     StringRiffle[# <> " = 0." & /@ Join[{EN}, PS, X, XO, Y, KV, A, DV, YD, L, B], ", "], "}, ",
     "Do[", StringRiffle[MapIndexed[#1 <> " = init[[i, " <> ToString[First[#2]] <> "]]" &, Join[X, {EN}, PS]], "; "], "; ",
     StringRiffle[MapThread[#1 <> " = " <> ToString[#2, InputForm] &, {DV, d0}], "; "], "; ",
     "tt = 0.; j = 0; k = 0; errmax = 0.; lsum = 0.; lhalf = 0.; thalf = 0.; half = 0; ",
     scalarCode[{kexpr}, all, ToExpression /@ Join[X, {EN}, PS], {"kk"}], "; k0 = kk; ",
     "While[j < nmax && k == 0 && tt < tmax, ",
     StringRiffle[Join[MapThread[#1 <> " = " <> #2 &, {XO, X}], MapThread[#1 <> " = " <> #2 &, {Y, X}],
       MapThread[#1 <> " = " <> #2 &, {YD, DV}], (# <> " = 0." &) /@ Join[A, B]], "; "], "; told = tt; ca = 0.; ",
     "hs = dt * (", inputString @@ {fac /. toX}, "); ",
     "Do[w = If[m == 1 || m == 4, 1., 2.]; h = If[m == 3, hs, hs/2]; ",
     scalarCode[Join[rhs, jd], allT, ToExpression /@ Join[Y, {EN}, PS, YD], Join[KV, L]], "; ",
     "c = 1. * (", inputString @@ {Lookup[spec, "Rate", xs[[1]]^2 + xs[[2]]^2] /. Thread[xs -> ToExpression /@ Y]}, "); ca = ca + w c; ",
     StringRiffle[MapThread[#1 <> " = " <> #1 <> " + w " <> #2 &, {Join[A, B], Join[KV, L]}], "; "], "; ",
     StringRiffle[MapThread[#1 <> " = " <> #2 <> " + h " <> #3 &, {Join[Y, YD], Join[X, DV], Join[KV, L]}], "; "], ", {m, 4}]; ",
     "tt = tt + hs/6 ca; ",
     StringRiffle[MapThread[#1 <> " = " <> #1 <> " + hs/6 " <> #2 &, {Join[X, DV], Join[A, B]}], "; "], "; j = j + 1; ",
     "nrm = Sqrt[", StringRiffle[# <> "^2" & /@ DV, " + "], "]; lsum = lsum + Log[nrm]; ",
     StringRiffle[# <> " = " <> # <> "/nrm" & /@ DV, "; "], "; ",
     "If[half == 0 && tt >= tmax/2, lhalf = lsum; thalf = tt; half = 1]; ",
     scalarCode[{kexpr}, all, ToExpression /@ Join[X, {EN}, PS], {"kk"}], "; ",
     "err = Abs[kk - k0]; If[err > errmax, errmax = err]; ",
     "k = ", inputString @@ {which}, "; If[k == 0 && ! (err <= tol), k = -1]]; ",
     "If[k > 0, ",
     "gold = ", pick[gs /. toXO], "; ",
     "gnew = ", pick[gs /. toX], "; ",
     "If[gnew > gold, tt = told + (tt - told) (-gold)/(gnew - gold)]]; ",
     "out[[i, 1]] = tt; out[[i, 2]] = 1. k; out[[i, 3]] = lsum; out[[i, 4]] = lhalf; out[[i, 5]] = thalf; ",
     "out[[i, 6]] = errmax; out[[i, 7]] = 1. j, ",
     "{i, npts}]; out]]"];
   code];

compiledLyapunovIntegrator[model_Association, delta_, rlat_, lambda_] /; model["Family"] === "PlanarSlab" :=
  With[{g = $slabLoopFunction, nI = model["Slots"][[1]], nS = model["Slots"][[2]], d = N[delta], r = N[rlat],
    l = If[lambda === None, 0., N[lambda]]},
   If[Head[g] =!= CompiledCodeFunction, $Failed,
    Function[{init, ds, nm, tm, tol}, g[init, nI, nS, ds, nm, tm, tol, d, r, l, 1][[All, {1, 2, 6, 7, 8, 4, 5}]]]]];

compiledLyapunovIntegrator[model_Association, delta_, rlat_, lambda_] :=
  With[{key = Hash[{"Lyapunov", If[familyQ[model], familyKey[model], {model["Name"], model["Parameters"], model["Form"]}], delta, rlat, lambda}]},
   Lookup[$integratorCache, key,
    Module[{sec = Function[{u, v, pu, pv}, u^2 - v^2], cf},
     cf = Quiet[FunctionCompile[ToExpression[lyapunovIntegratorCode[
          If[familyQ[model], familySpec[model, delta, rlat, sec, lambda], modelSpec[model, delta, rlat, sec, lambda]]], InputForm]]];
     If[Head[cf] === CompiledCodeFunction, $integratorCache[key] = cf, $Failed]]]];

FiniteTimeLyapunov::comp = "The tangent integrator for this model could not be compiled.";

Options[FiniteTimeLyapunov] = {"StepSize" -> 0.01, "MaxTime" -> 200., "MaxSteps" -> 10^8, "Threshold" -> 1/100,
   "LateralRadius" -> 3, "WallScale" -> Automatic, "EnergyTolerance" -> 10^-4, "Parallel" -> False, "Energy" -> Automatic,
   "Coordinates" -> "Cylindrical", "RatioThreshold" -> 0.75, "ExponentFloor" -> 0.02};

(* classification of an orbit that stays to tmax: chaotic when its exponent has converged to a positive value, that is
   \[Lambda](T) > floor and \[Lambda](T)/\[Lambda](T/2) > ratio; for a regular orbit \[Lambda](t) decays like Log[t]/t and the ratio is near 1/2 *)
FiniteTimeLyapunov[model_Association, states_List, OptionsPattern[]] :=
  Module[{st = N[states], ham = model["Hamiltonian"], ens, semi, en = OptionValue["Energy"], names, kinds, cf, init, res,
    nmax = OptionValue["MaxSteps"], tmax = N[OptionValue["MaxTime"]], ratio = OptionValue["RatioThreshold"],
    floor = OptionValue["ExponentFloor"], row},
   If[! MatrixQ[st, NumericQ] || Last[Dimensions[st]] =!= 4, Message[EscapeDynamics::states]; Return[$Failed]];
   semi = If[OptionValue["Coordinates"] === "Semiparabolic" || ! regularizedQ[model], st, CylindricalToSemiparabolic /@ st];
   ens = If[NumericQ[en], ConstantArray[N[en], Length[st]],
     If[OptionValue["Coordinates"] === "Semiparabolic" && regularizedQ[model], ham @@@ (SemiparabolicToCylindrical /@ st), ham @@@ st]];
   {names, kinds} = channelTable[model, OptionValue["Threshold"], OptionValue["LateralRadius"]];
   cf = compiledLyapunovIntegrator[model, OptionValue["Threshold"], OptionValue["LateralRadius"], wallScale[OptionValue["WallScale"], OptionValue["Threshold"]]];
   If[cf === $Failed, Message[FiniteTimeLyapunov::comp]; Return[$Failed]];
   init = Developer`ToPackedArray[N[MapThread[Join[#1, {#2}, If[familyQ[model], model["ParameterVector"], {}]] &, {semi, ens}]]];
   res = With[{f = cf, ds = N[OptionValue["StepSize"]], tol = N[OptionValue["EnergyTolerance"]], nm = nmax, tm = tmax},
     If[TrueQ[OptionValue["Parallel"]] && Length[init] > 50,
      If[$KernelCount == 0, LaunchKernels[]];
      Join @@ ParallelMap[f[#, ds, nm, tm, tol] &, Partition[init, UpTo[Ceiling[Length[init]/(4 Max[1, $KernelCount])]]],
        Method -> "FinestGrained"],
      f[init, ds, nm, tm, tol]]];
   row[i_] := Module[{r = res[[i]], k, lam, lamh, status},
     k = Round[r[[2]]];
     lam = If[r[[1]] > 0, r[[3]]/r[[1]], 0.];
     lamh = If[r[[5]] > 0, r[[4]]/r[[5]], Missing["NotReached"]];
     status = Which[k == -1, "IntegrationFailure",
       k > 0, Switch[kinds[[k]], "Ionization", "Escaped", "DomainBoundary", "LeftDomain", "Lateral", "ReachedLateralRadius"],
       r[[1]] >= tmax, "NotEscapedByTMax", True, "NotEscapedByMaxSteps"];
     <|"ID" -> i, "InitialState" -> states[[i]], "Energy" -> ens[[i]], "Status" -> status,
      "Channel" -> If[k > 0, names[[k]], None], "EscapeTime" -> If[k > 0, r[[1]], Missing["NotEscaped"]],
      "Lyapunov" -> lam, "LyapunovHalf" -> lamh, "Time" -> r[[1]],
      "Classification" -> Which[k > 0, "Escaped", k == -1, "Failure",
        NumberQ[lamh] && lam > floor && lam > ratio lamh, "Chaotic", True, "Regular"],
      "EnergyError" -> r[[6]], "Steps" -> Round[r[[7]]]|>];
   Table[row[i], {i, Length[st]}]];

Options[LyapunovMap] = Join[{"QRange" -> Automatic, "SRange" -> Automatic},
   Options[FiniteTimeLyapunov] /. ("Parallel" -> False) -> ("Parallel" -> True)];

LyapunovMap[model_Association, en_?NumericQ, section_String, n_Integer, opts : OptionsPattern[]] :=
  Module[{geo = SectionGeometry[model, en, section], qr, sr, qs, ss, pts, states, valid, rows, grid, lOpts},
   qr = Replace[OptionValue["QRange"], Automatic -> geo["QRange"]];
   sr = Replace[OptionValue["SRange"], Automatic -> geo["SRange"]];
   qs = MovingAverage[Subdivide[qr[[1]], qr[[2]], n], 2];
   ss = MovingAverage[Subdivide[sr[[1]], sr[[2]], n], 2];
   pts = Flatten[Table[{q, s}, {s, ss}, {q, qs}], 1];
   states = sectionPoint[model, en, section, #] & /@ pts;
   valid = Flatten[Position[states, _List, {1}, Heads -> False]];
   lOpts = FilterRules[{opts, Options[LyapunovMap]}, Options[FiniteTimeLyapunov]];
   rows = FiniteTimeLyapunov[model, states[[valid]], "Coordinates" -> "Semiparabolic", "Energy" -> en, Sequence @@ lOpts];
   grid[key_, default_] := Partition[ReplacePart[ConstantArray[default, Length[pts]], Thread[valid -> Lookup[rows, key]]], n];
   <|"Model" -> model["Parameters"], "Section" -> section, "Energy" -> en, "Q" -> qs, "S" -> ss, "QRange" -> qr,
     "SRange" -> sr, "Boundary" -> geo["Boundary"],
     "Labels" -> Lookup[Lookup[Lookup[model, "Sections", <||>], section, <||>], "Labels", Automatic], "Lyapunov" -> grid["Lyapunov", Missing["Forbidden"]],
     "Classification" -> grid["Classification", "Forbidden"], "Channel" -> grid["Channel", None],
     "MaxTime" -> OptionValue["MaxTime"], "Counts" -> Counts[Lookup[rows, "Classification"]],
     "MaxEnergyError" -> Max[Lookup[rows, "EnergyError"]]|>];

Options[LyapunovMapPlot] = {"Orbits" -> {}, ImageSize -> 360, "ExponentRange" -> Automatic};

LyapunovMapPlot[map_Association, OptionsPattern[]] :=
  Module[{lams, lr, lcol, img, frame, labels, panels, orbits = OptionValue["Orbits"], classCol},
   lams = Cases[Flatten[MapThread[If[#2 === "Escaped" || #2 === "Forbidden", Nothing, #1] &, {map["Lyapunov"], map["Classification"]}, 2]], _Real?Positive];
   lr = Replace[OptionValue["ExponentRange"], Automatic -> If[lams === {}, {-3, 0}, Log10[Quantile[lams, {0.01, 0.99}]]]];
   lcol[l_] := ColorData["ThermometerColors"][Rescale[Log10[Max[l, 10.^-6]], lr]];
   classCol = <|"Regular" -> RGBColor[0.3, 0.55, 0.85], "Chaotic" -> RGBColor[0.85, 0.3, 0.25], "Failure" -> Black,
     "Forbidden" -> White|>;
   img[f_] := Raster[Map[List @@ ColorConvert[f[#], "RGB"] &, Transpose[{map["Classification"], map["Channel"], map["Lyapunov"]}, {3, 1, 2}], {2}],
     {{map["QRange"][[1]], map["SRange"][[1]]}, {map["QRange"][[2]], map["SRange"][[2]]}}];
   labels = sectionLabels[map];
   frame[r_, title_] := Graphics[{r, {GrayLevel[0.1], AbsoluteThickness[1], Line[map["Boundary"]], Line[{-1, 1} # & /@ map["Boundary"]]},
      {Black, AbsolutePointSize[1.2], Point /@ orbits}}, Frame -> True, FrameLabel -> labels, PlotLabel -> title, AspectRatio -> 1,
     ImageSize -> OptionValue[ImageSize], PlotRange -> {map["QRange"], map["SRange"]}, Background -> White];
   panels = {
     frame[img[Function[x, Which[x[[1]] === "Escaped", Lighter[channelColor[x[[2]]], 0.6], x[[1]] === "Forbidden", White,
          NumberQ[x[[3]]], lcol[x[[3]]], True, Black]]], "finite-time Lyapunov exponent (trapped orbits)"],
     frame[img[Function[x, If[x[[1]] === "Escaped", Lighter[channelColor[x[[2]]], 0.6], classCol[x[[1]]]]]], "classification"]};
   Row[{Legended[panels[[1]], With[{lr0 = lr}, BarLegend[{ColorData["ThermometerColors"][Rescale[#, lr0]] &, lr0},
       LegendLabel -> "\!\(\*SubscriptBox[\(log\), \(10\)]\) \[Lambda]", LegendMarkerSize -> 200]]], Spacer[10],
     Legended[panels[[2]], With[{used = DeleteCases[Union[Flatten[map["Channel"]]], None]},
        SwatchLegend[Join[{classCol["Regular"], classCol["Chaotic"]}, Lighter[channelColor[#], 0.6] & /@ used],
         Join[{"regular", "chaotic"}, ("escaped (" <> ToLowerCase[#] <> ")") & /@ used]]]]}]];

Options[ChaoticFraction] = Join[{"Seed" -> 2026, "Section" -> Automatic}, Options[FiniteTimeLyapunov] /. ("Parallel" -> False) -> ("Parallel" -> True)];

ChaoticFraction[model_Association, en_?NumericQ, n_Integer, opts : OptionsPattern[]] :=
  Module[{sname = Replace[OptionValue["Section"], Automatic -> Lookup[model, "DefaultSection", "Equatorial"]], geo, states,
    rows, c, lOpts, chaotic},
   geo = SectionGeometry[model, en, sname];
   states = BlockRandom[SeedRandom[OptionValue["Seed"]];
     Module[{acc = {}, p, st},
      While[Length[acc] < n, p = {RandomReal[geo["QRange"]], RandomReal[geo["SRange"]]};
       st = sectionPoint[model, en, sname, p]; If[ListQ[st], AppendTo[acc, st]]];
      acc]];
   lOpts = FilterRules[{opts, Options[ChaoticFraction]}, Options[FiniteTimeLyapunov]];
   rows = FiniteTimeLyapunov[model, states, "Coordinates" -> "Semiparabolic", "Energy" -> en, Sequence @@ lOpts];
   c = Counts[Lookup[rows, "Classification"]];
   chaotic = Select[rows, #["Classification"] == "Chaotic" &];
   <|"Model" -> model["Parameters"], "Energy" -> en, "Samples" -> n,
     "Escaped" -> N[Lookup[c, "Escaped", 0]/n], "Regular" -> N[Lookup[c, "Regular", 0]/n],
     "Chaotic" -> N[Lookup[c, "Chaotic", 0]/n], "Failure" -> N[Lookup[c, "Failure", 0]/n],
     "MeanChaoticExponent" -> If[chaotic === {}, Missing["NoChaoticOrbits"], Mean[Lookup[chaotic, "Lyapunov"]]],
     "EscapeChannels" -> Counts[#["Channel"] & /@ Select[rows, #["Classification"] == "Escaped" &]],
     "Rows" -> rows|>];

EscapeSurvival[rows_List, times_List] :=
  With[{t = Lookup[rows, "EscapeTime"]}, Table[T -> N[Count[t, x_ /; ! NumberQ[x] || x > T]/Length[t]], {T, times}]];

(* ---------- stage 5: other systems through the same engine ---------- *)

(* Rydberg atom near the surface of a topological insulator, EPL 119 (2017) 53001. Lengths in units of the distance b of the
   nucleus to the surface (the surface is the plane z = -1), energies in units of e^2/b; \[Kappa] is the image charge and
   g = 2 \[Alpha]~/(...)/Sqrt[b] the scaled image magnetic monopole. In the sector p\[CurlyPhi] = 0 the monopole enters through
   A\[CurlyPhi]^2/2 = g^2 \[Rho]^2/(2 S^2 (S + A)^2), with A = z + 2 and S = Sqrt[\[Rho]^2 + A^2], a form that is smooth on the axis *)
surfaceKappa[eps_, mu_, th_] := With[{at = th/137.035999/Pi}, ((eps - 1) (1 + 1/mu) + at^2)/((eps + 1) (1 + 1/mu) + at^2)];
surfaceG[eps_, mu_, th_] := With[{at = th/137.035999/Pi}, 2 at/((eps + 1) (1 + 1/mu) + at^2)];

(* units of the magnetic term. The letter is written in Gaussian units (Lagrangian with 1/(8\[Pi]), constitutive relations
   D = \[Epsilon] E + \[Alpha](\[Theta]/\[Pi]) B, image monopole g of the dimension of a charge, B = g r/R^3); in Gaussian atomic units the
   minimal coupling of the electron is p + (e/c) A = p + \[Alpha] A, so the running coupling of the monopole term is \[Alpha] g/Sqrt[b].
   The letter writes (p + e A)^2, which drops the factor \[Alpha]; "MagneticCoupling" -> 1 reproduces that convention.
   With either choice the term is below 10^-11 of the Coulomb potential. *)
Options[RydbergSurfaceModel] = {"MagneticCoupling" -> Automatic};

RydbergSurfaceModel[{eps_, mu_, th_}, b_, OptionsPattern[]] :=
  Module[{k = surfaceKappa[eps, mu, th], g = Replace[OptionValue["MagneticCoupling"], Automatic -> $fineStructure] surfaceG[eps, mu, th]/Sqrt[b], rho, z, prho, pz, u, v, pu, pv, en, upot, vmon,
    wreg},
   upot = -1/Sqrt[rho^2 + z^2] + k/Sqrt[rho^2 + (z + 2)^2] - k/(4 (z + 1));
   vmon = With[{A = z + 2, S = Sqrt[rho^2 + (z + 2)^2]}, g^2 rho^2/(2 S^2 (S + A)^2)];
   (* (u^2 + v^2)(H - E) + 2, written so that it is smooth at the nucleus and on the axis *)
   wreg = With[{A = u^2 - v^2 + 4, S = Sqrt[4 u^2 v^2 + (u^2 - v^2 + 4)^2]},
     -en (u^2 + v^2) + 2 k (u^2 + v^2)/S - k (u^2 + v^2)/(2 (u^2 - v^2 + 2)) + 8 g^2 (u^2 + v^2) u^2 v^2/(S^2 (S + A)^2)];
   <|"Name" -> "Rydberg atom near a topological-insulator surface",
     "Parameters" -> <|"\[Epsilon]" -> eps, "\[Mu]" -> mu, "\[Theta]" -> th, "b" -> b|>,
     "Strengths" -> <|"\[Kappa]" -> N[k], "g" -> N[surfaceG[eps, mu, th]/Sqrt[b]], "Coupling" -> N[g]|>,
     "Domain" -> {-1, 3},
     "Walls" -> <|"Lower" -> <|"Position" -> -1, "Coefficient" -> -k, "Type" -> wallType[-k]|>,
       "Upper" -> <|"Position" -> Infinity, "Type" -> "Absent"|>|>,
     "Potential" -> Function @@ {{rho, z}, upot + vmon},
     "Hamiltonian" -> Function @@ {{rho, z, prho, pz}, (prho^2 + pz^2)/2 + upot + vmon},
     "RegularizedHamiltonian" -> Function @@ {{u, v, pu, pv, en}, (pu^2 + pv^2)/2 + wreg},
     "ShellValue" -> 2,
     "Form" -> "Smooth", "Regularization" -> "Semiparabolic",
     (* ionization at z < -1 + \[Delta] and the lateral channel \[Rho] > R *)
     "ChannelFunction" -> Function[{delta, rlat}, {
        <|"Name" -> "Lower", "Kind" -> "Ionization", "Function" -> Function @@ {{u, v}, -((u^2 - v^2)/2 + 1) + delta}|>,
        <|"Name" -> "Lateral", "Kind" -> "Lateral", "Function" -> Function @@ {{u, v}, u^2 v^2 - rlat^2}|>}],
     "StepFactor" -> Function[lambda, If[lambda === None, Function @@ {{u, v}, 1},
        Function @@ {{u, v}, Min[1, (Max[(u^2 - v^2)/2 + 1, 10^-6]/lambda)^(3/2)]}]],
     (* the section of the notebook of the Example Repository: the negative z axis u = 0, crossed with pu > 0 *)
     "Sections" -> <|"LowerAxis" -> <|
        "Potential" -> Function @@ {{u, en}, wreg /. {u -> 0, v -> u}},
        "Embed" -> Function[{q, s, d}, {0, q, d, s}], "Cap" -> Sqrt[9/5],
        "Crossing" -> Function[{u, v, pu, pv}, u], "Direction" -> Function[{u, v, pu, pv}, pu > 0],
        "Record" -> Function[{u, v, pu, pv}, {v, pv}],
        "Labels" -> {"v (u = 0)", "\!\(\*SubscriptBox[\(p\), \(v\)]\)"}|>|>,
     "DefaultSection" -> "Equatorial"|>];

(* H\[EAcute]non-Heiles, H = (px^2 + py^2)/2 + (x^2 + y^2)/2 + x^2 y - y^3/3. The saddles sit at distance 1 from the origin in the
   directions n_k at 90, 210 and 330 degrees, with energy 1/6; exit k is crossed when n_k . (x, y) > d *)
Options[HenonHeilesModel] = {"ExitDistance" -> 2};

HenonHeilesModel[OptionsPattern[]] :=
  Module[{x, y, px, py, en, vpot, d = OptionValue["ExitDistance"], ns},
   vpot = (x^2 + y^2)/2 + x^2 y - y^3/3;
   ns = {{0, 1}, {-Sqrt[3]/2, -1/2}, {Sqrt[3]/2, -1/2}};
   <|"Name" -> "H\[EAcute]non-Heiles", "Parameters" -> <|"ExitDistance" -> d|>,
     "Potential" -> Function @@ {{x, y}, vpot},
     "Hamiltonian" -> Function @@ {{x, y, px, py}, (px^2 + py^2)/2 + vpot},
     "RegularizedHamiltonian" -> Function @@ {{x, y, px, py, en}, (px^2 + py^2)/2 + vpot - en},
     "ShellValue" -> 0, "Form" -> "Polynomial", "Regularization" -> None,
     "TimeRate" -> Function[{x, y}, 1], "EscapeEnergy" -> 1/6,
     (* \[Delta] and R are not used: the exits are fixed by the model *)
     "ChannelFunction" -> Function[{delta, rlat}, MapThread[
        <|"Name" -> #1, "Kind" -> "Ionization", "Function" -> Function @@ {{x, y}, #2 . {x, y} - d}|> &,
        {{"Upper", "LowerLeft", "LowerRight"}, ns}]],
     "StepFactor" -> Function[lambda, Function @@ {{x, y}, 1}],
     "Sections" -> <|"Y0" -> <|
        "Potential" -> Function @@ {{x, en}, (vpot /. y -> 0) - en},
        "Embed" -> Function[{q, s, dd}, {q, 0, s, dd}], "Cap" -> 3.,
        "Crossing" -> Function[{x, y, px, py}, y], "Direction" -> Function[{x, y, px, py}, py > 0],
        "Record" -> Function[{x, y, px, py}, {x, px}],
        "Labels" -> {"x (y = 0)", "\!\(\*SubscriptBox[\(p\), \(x\)]\)"}|>|>,
     "DefaultSection" -> "Y0"|>];

(* ---------- stage 6: electromagnetics of a slab with dielectric and topological interfaces ---------- *)

(* Gaussian units. Each medium is {\[Epsilon], \[Mu], \[Theta]}; the constitutive relations are D = \[Epsilon] E + \[Theta]~ B and H = B/\[Mu] - \[Theta]~ E with
   \[Theta]~ = \[Alpha] \[Theta]/\[Pi] (Martin-Ruiz and Chan-Lopez 2017, Eq. (1)); the sign of \[Theta] encodes the orientation of the magnetization that
   gaps the surface states. In the source medium m1 the potentials of a dyon {q, g} are V = q/(\[Epsilon]1 R), U = \[Mu]1 g/R, with
   E = -grad V and B = -grad U. Imposing the continuity of E\[DoubleVerticalBar], H\[DoubleVerticalBar], D\[UpTee] and B\[UpTee] on the plane gives a reflected dyon at
   the mirror point (field in m1) and a transmitted dyon at the source point (field in m2), both linear in {q, g}. The
   matrices depend only on the jump \[CapitalDelta]\[Theta]~ = \[Theta]~1 - \[Theta]~2, not on the orientation of the interface. *)
$fineStructure = 1/137.035999084;

SlabReflection[{e1_, m1_, th1_}, {e2_, m2_, th2_}] :=
  Module[{dt = $fineStructure (th1 - th2)/Pi, den},
   den = (e1 + e2) (m1 + m2) + m1 m2 dt^2;
   <|"Reflection" -> {{(e1 - e2) (m1 + m2) - m1 m2 dt^2, 2 e1 m1 m2 dt}, {2 m2 dt, (e1 + e2) (m1 - m2) + m1 m2 dt^2}}/den,
     "Transmission" -> {{2 e1 (m1 + m2), 2 e1 m1 m2 dt}, {-2 m2 dt, 2 (e1 + e2) m2}}/den|>];

(* Two chains of images: the source is reflected first at the upper or at the lower interface, and each image is then
   reflected alternately at the other interface. Every reflected dyon lies outside the slab and acts inside it; the dyons
   that hit an interface (the source and the images produced at the opposite interface) also transmit a dyon into the
   outer medium at their own position. *)
SlabImageDyons[{mL_, mC_, mU_}, {zL_, zU_}, zs_, n_Integer] :=
  Module[{rl = SlabReflection[mC, mL], ru = SlabReflection[mC, mU], chain, images, trL = {}, trU = {}},
   chain[first_] := Module[{v = {1, 0}, z = zs, side = first, out = {}},
     Do[
      If[side === "Upper",
       AppendTo[trU, <|"Position" -> z, "Dyon" -> ru["Transmission"] . v|>];
       v = ru["Reflection"] . v; z = 2 zU - z,
       AppendTo[trL, <|"Position" -> z, "Dyon" -> rl["Transmission"] . v|>];
       v = rl["Reflection"] . v; z = 2 zL - z];
      AppendTo[out, <|"Position" -> z, "Charge" -> v[[1]], "Monopole" -> v[[2]], "Chain" -> first, "Order" -> k,
        "Interface" -> side|>];
      side = If[side === "Upper", "Lower", "Upper"], {k, n}];
     out];
   images = Join[chain["Upper"], chain["Lower"]];
   (* the source itself is transmitted twice (once per chain); keep it once per interface *)
   trU = DeleteDuplicatesBy[trU, #["Position"] &]; trL = DeleteDuplicatesBy[trL, #["Position"] &];
   <|"Media" -> <|"Lower" -> mL, "Slab" -> mC, "Upper" -> mU|>, "Interfaces" -> {zL, zU}, "Source" -> zs,
     "Images" -> images, "TransmittedLower" -> trL, "TransmittedUpper" -> trU,
     "RoundTripFactor" -> Max[Abs[Eigenvalues[N[ru["Reflection"] . rl["Reflection"]]]]]|>];

(* potentials and fields at {\[Rho], z} (\[Rho] >= 0) in whichever region the point lies *)
SlabFields[dy_Association, {rho_?NumericQ, z_?NumericQ}] :=
  Module[{zL, zU, e, m, th, terms, src, V, U, grad, ef, bf, tt},
   {zL, zU} = dy["Interfaces"];
   {e, m, th} = dy["Media"]["Slab"];
   (* terms: {position, q, g}; the potentials always use \[Epsilon] and \[Mu] of the source medium *)
   terms = Which[
     zL < z < zU, Join[{{dy["Source"], 1, 0}}, {#["Position"], #["Charge"], #["Monopole"]} & /@ dy["Images"]],
     z >= zU, {#["Position"], #["Dyon"][[1]], #["Dyon"][[2]]} & /@ dy["TransmittedUpper"],
     True, {#["Position"], #["Dyon"][[1]], #["Dyon"][[2]]} & /@ dy["TransmittedLower"]];
   tt = $fineStructure Which[zL < z < zU, th, z >= zU, dy["Media"]["Upper"][[3]], True, dy["Media"]["Lower"][[3]]]/Pi;
   grad[c_, z0_] := With[{r3 = (rho^2 + (z - z0)^2)^(3/2)}, -c {rho, z - z0}/r3];
   ef = -Total[(grad[#[[2]], #[[1]]] &) /@ terms]/e;
   bf = -m Total[(grad[#[[3]], #[[1]]] &) /@ terms];
   V = Total[#[[2]]/Sqrt[rho^2 + (z - #[[1]])^2] & /@ terms]/e;
   U = m Total[#[[3]]/Sqrt[rho^2 + (z - #[[1]])^2] & /@ terms];
   With[{mm = Which[zL < z < zU, dy["Media"]["Slab"], z >= zU, dy["Media"]["Upper"], True, dy["Media"]["Lower"]]},
    <|"V" -> V, "U" -> U, "E" -> ef, "B" -> bf, "D" -> mm[[1]] ef + tt bf, "H" -> bf/mm[[2]] - tt ef|>]];

(* relative jumps of the four interface conditions at the radial distances rhos, just above and below each plane *)
SlabBoundaryResidual[dy_Association, rhos_List, eps_ : 10^-9] :=
  Module[{zL, zU, jump},
   {zL, zU} = dy["Interfaces"];
   jump[z0_, r_] := Module[{a = SlabFields[dy, {r, z0 + eps}], b = SlabFields[dy, {r, z0 - eps}], sc},
     sc = Max[Norm /@ {a["E"], b["E"]}, Norm /@ {a["B"], b["B"]}, 10^-300];
     {Abs[a["E"][[1]] - b["E"][[1]]]/sc, Abs[a["H"][[1]] - b["H"][[1]]]/sc, Abs[a["D"][[2]] - b["D"][[2]]]/sc,
      Abs[a["B"][[2]] - b["B"][[2]]]/sc}];
   <|"Upper" -> Max /@ Transpose[jump[zU, #] & /@ rhos], "Lower" -> Max /@ Transpose[jump[zL, #] & /@ rhos],
     "Order" -> {"E\[DoubleVerticalBar]", "H\[DoubleVerticalBar]", "D\[UpTee]", "B\[UpTee]"}|>];

(* potential energy of the electron (charge -1) at {\[Rho], z} for a nucleus of charge Z at the origin of the slab:
   -Z/\[Epsilon]C (1/r + sum of the image charges of the nucleus) plus the self-energy with its own images,
   (1/(2 \[Epsilon]C)) sum q_k/|z - z_k(z)|. The self-images after an even number of reflections sit at a fixed distance
   2 j (zU - zL) and only add a constant, which is dropped. The image monopoles of the nucleus give the vector potential
   A\[CurlyPhi] = \[Rho] sum s_k \[Mu]C Z g_k/(R_k (R_k + |z - z_k|)), with the Dirac string of each monopole pointing away from the slab
   (s_k = +1 below, -1 above); this form is smooth on the axis. The magnetic fields of the electron's own images are
   neglected, as in the quasi-static treatment of the 2017 letter. *)
SlabAtomPotential[media : {mL_, mC_, mU_}, {zL_, zU_}, zz_, n_Integer] :=
  Module[{nuc = SlabImageDyons[media, {zL, zU}, 0, n], eC = mC[[1]], muC = mC[[2]], self, rho, z, w, ws, aphi},
   (* self images of a unit charge at z: the image after k reflections in a chain sits at \[PlusMinus] z + c *)
   self = Module[{img = SlabImageDyons[media, {zL, zU}, z, n]["Images"]},
     Select[{#["Charge"], Expand[#["Position"]]} & /@ img, Coefficient[#[[2]], z] == -1 &]];
   w = -zz/eC (1/Sqrt[rho^2 + z^2] + Total[#["Charge"]/Sqrt[rho^2 + (z - #["Position"])^2] & /@ nuc["Images"]]);
   (* inside the slab z - z_k(z) = 2 z - c has a fixed sign for each odd image *)
   ws = 1/(2 eC) Total[#[[1]]/Abs[z - #[[2]]] & /@ self];
   ws = ws /. Abs[x_] :> Sign[x /. z -> (zL + zU)/2] x;
   aphi = rho Total[With[{zk = #["Position"], g = #["Monopole"]},
        With[{R = Sqrt[rho^2 + (z - zk)^2]}, If[zk < zL, 1, -1]*muC zz g/(R*(R + If[zk < zL, z - zk, zk - z]))]] & /@
      nuc["Images"]];
   <|"Potential" -> Function @@ {{rho, z}, w + ws}, "Interaction" -> Function @@ {{rho, z}, w},
     "SelfEnergy" -> Function @@ {{rho, z}, ws}, "VectorPotential" -> Function @@ {{rho, z}, aphi},
     "NucleusImages" -> nuc["Images"], "RoundTripFactor" -> nuc["RoundTripFactor"]|>];


(* ---------- stage 7: hand-written integrator of the slab family ---------- *)

(* The unrolled scalar code of the slab family is large (16 image slots with symbolic positions) and its compilation is
   slow. The slab family has a fixed structure, so its vector field is written by hand with loops over the slots:
   K = (pu^2 + pv^2)/2 + w \[CapitalPhi](\[Rho], z) + (p\[CurlyPhi]^2/2)(1/u^2 + 1/v^2), w = u^2 + v^2, \[Rho] = u v, z = (u^2 - v^2)/2, with
   \[CapitalPhi] = -E - zc sum q_k/R_k + sum A_j/(2 z - c_j) + c p\[CurlyPhi] F + c^2 \[Rho]^2 F^2/2, and the chain rule
   dK/du = 2 u \[CapitalPhi] + w (v \[CapitalPhi]_\[Rho] + u \[CapitalPhi]_z) - p\[CurlyPhi]^2/u^3, dK/dv = 2 v \[CapitalPhi] + w (u \[CapitalPhi]_\[Rho] - v \[CapitalPhi]_z) - p\[CurlyPhi]^2/v^3.
   For F = sum s G/D with D = R (R + s \[CapitalDelta]), \[CapitalDelta] = z - z_k: D_\[Rho] = \[Rho] ((R + s \[CapitalDelta])/R + 1), D_z = \[CapitalDelta] (R + s \[CapitalDelta])/R + \[CapitalDelta] + s R.
   The same compiled function integrates the plain flow (lyap = 0) or the flow with a shadow orbit at distance 10^-8,
   renormalized after every step, for the finite-time Lyapunov exponent (lyap = 1, two-trajectory method). *)
slabFieldBlock[st_List, out_List, phiVar_String] := StringTemplate["
     uu = `u`; vv = `v`; rr = uu vv; zz = (uu^2 - vv^2)/2; ww = uu^2 + vv^2;
     ff = 0.; frr = 0.; fzz = 0.; t1 = 0.; t1r = 0.; t1z = 0.; t2 = 0.; t2z = 0.;
     Do[zk = par[[7 + 4 (j - 1)]]; qk = par[[8 + 4 (j - 1)]]; gk = par[[9 + 4 (j - 1)]]; sk = par[[10 + 4 (j - 1)]];
      dz = zz - zk; rk = Sqrt[rr^2 + dz^2]; r3 = rk^3;
      t1 = t1 - zc qk/rk; t1r = t1r + zc qk rr/r3; t1z = t1z + zc qk dz/r3;
      ap = rk + sk dz; dd = rk ap;
      ddr = rr (ap/rk + 1.); ddz = dz ap/rk + dz + sk rk;
      ff = ff + sk gk/dd; frr = frr - sk gk ddr/dd^2; fzz = fzz - sk gk ddz/dd^2, {j, nI}];
     Do[aj = par[[7 + 4 nI + 2 (j - 1)]]; cj = par[[8 + 4 nI + 2 (j - 1)]]; den = 2 zz - cj;
      t2 = t2 + aj/den; t2z = t2z - 2 aj/den^2, {j, nS}];
     `phi` = -en + t1 + t2 + cc pphi ff + cc^2 rr^2 ff^2/2;
     phr = t1r + cc pphi frr + cc^2 (rr ff^2 + rr^2 ff frr);
     phz = t1z + t2z + cc pphi fzz + cc^2 rr^2 ff fzz;
     `o1` = `pu`; `o2` = `pv`;
     `o3` = -(2 uu `phi` + ww (vv phr + uu phz) - pphi^2/uu^3);
     `o4` = -(2 vv `phi` + ww (uu phr - vv phz) - pphi^2/vv^3);"][
   <|"u" -> st[[1]], "v" -> st[[2]], "pu" -> st[[3]], "pv" -> st[[4]], "o1" -> out[[1]], "o2" -> out[[2]], "o3" -> out[[3]],
    "o4" -> out[[4]], "phi" -> phiVar|>];

slabKBlock[st_List, kv_String] := StringTemplate["
     uu = `u`; vv = `v`; rr = uu vv; zz = (uu^2 - vv^2)/2; ww = uu^2 + vv^2; ff = 0.; t1 = 0.; t2 = 0.;
     Do[zk = par[[7 + 4 (j - 1)]]; qk = par[[8 + 4 (j - 1)]]; gk = par[[9 + 4 (j - 1)]]; sk = par[[10 + 4 (j - 1)]];
      dz = zz - zk; rk = Sqrt[rr^2 + dz^2]; t1 = t1 - zc qk/rk; ff = ff + sk gk/(rk (rk + sk dz)), {j, nI}];
     Do[t2 = t2 + par[[7 + 4 nI + 2 (j - 1)]]/(2 zz - par[[8 + 4 nI + 2 (j - 1)]]), {j, nS}];
     `k` = (`pu`^2 + `pv`^2)/2 + ww (-en + t1 + t2 + cc pphi ff + cc^2 rr^2 ff^2/2) + pphi^2/2 (1/uu^2 + 1/vv^2);"][
   <|"u" -> st[[1]], "v" -> st[[2]], "pu" -> st[[3]], "pv" -> st[[4]], "k" -> kv|>];

slabLoopCode[] := Module[{vars, step, shadowStep},
   vars = StringRiffle[# <> " = 0." & /@ {"uu", "vv", "rr", "zz", "ww", "ff", "frr", "fzz", "t1", "t1r", "t1z", "t2", "t2z",
       "zk", "qk", "gk", "sk", "dz", "rk", "r3", "ap", "dd", "ddr", "ddz", "aj", "cj", "den", "phi", "phr", "phz",
       "x1", "x2", "x3", "x4", "y1", "y2", "y3", "y4", "o1", "o2", "o3", "o4", "k1", "k2", "k3", "k4", "a1", "a2", "a3", "a4",
       "s1", "s2", "s3", "s4", "sy1", "sy2", "sy3", "sy4", "sk1", "sk2", "sk3", "sk4", "sa1", "sa2", "sa3", "sa4",
       "en", "zeta", "tl", "tu", "zc", "pphi", "cc", "tt", "told", "w", "h", "c", "ca", "kk", "k0", "err", "errmax",
       "gold", "gnew", "hs", "dmin", "sold", "snew", "lsum", "lhalf", "thalf", "dist", "gl", "gu", "glat", "glo", "guo", "glato"}, ", "];
   StringJoin[
    "Function[{Typed[init, \"PackedArray\"::[\"Real64\", 2]], Typed[nI, \"MachineInteger\"], Typed[nS, \"MachineInteger\"], ",
    "Typed[dt, \"Real64\"], Typed[nmax, \"MachineInteger\"], Typed[tmax, \"Real64\"], Typed[tol, \"Real64\"], ",
    "Typed[delta, \"Real64\"], Typed[rlat, \"Real64\"], Typed[lambda, \"Real64\"], Typed[lyap, \"MachineInteger\"]}, ",
    "Module[{npts = Length[init], out = Table[0., {Length[init]}, {8}], par = Table[0., {Length[init[[1]]] - 5}], k = 0, ncross = 0, half = 0, nstep = 0, ",
    vars, "}, ",
    "Do[par = init[[i, 6 ;; -1]]; x1 = init[[i, 1]]; x2 = init[[i, 2]]; x3 = init[[i, 3]]; x4 = init[[i, 4]]; en = init[[i, 5]]; ",
    "zeta = par[[1]]; tl = par[[2]]; tu = par[[3]]; zc = par[[4]]; pphi = par[[5]]; cc = par[[6]]; ",
    "s1 = x1 + 0.5*^-8; s2 = x2 - 0.3*^-8; s3 = x3 + 0.7*^-8; s4 = x4 + 0.4*^-8; ",
    "tt = 0.; nstep = 0; k = 0; ncross = 0; errmax = 0.; lsum = 0.; lhalf = 0.; thalf = 0.; half = 0; ",
    slabKBlock[{"x1", "x2", "x3", "x4"}, "kk"], " k0 = kk; sold = x1^2 - x2^2; ",
    "zz = (x1^2 - x2^2)/2; rr = x1 x2; ",
    "glo = If[tl < 0., -(zz + zeta) + delta, If[tl == 0., -(zz + zeta), -1.]]; guo = If[tu < 0., zz - (1. - zeta) + delta, If[tu == 0., zz - (1. - zeta), -1.]]; glato = rr^2 - rlat^2; ",
    "While[nstep < nmax && k == 0 && tt < tmax, ",
    "told = tt; ca = 0.; zz = (x1^2 - x2^2)/2; dmin = Max[Min[zz + zeta, 1. - zeta - zz], 1.*^-6]; ",
    "hs = If[lambda > 0., dt Min[1., (dmin/lambda)^1.5], dt]; ",
    "y1 = x1; y2 = x2; y3 = x3; y4 = x4; a1 = 0.; a2 = 0.; a3 = 0.; a4 = 0.; ",
    "sy1 = s1; sy2 = s2; sy3 = s3; sy4 = s4; sa1 = 0.; sa2 = 0.; sa3 = 0.; sa4 = 0.; ",
    "Do[w = If[m == 1 || m == 4, 1., 2.]; h = If[m == 3, hs, hs/2]; ",
    slabFieldBlock[{"y1", "y2", "y3", "y4"}, {"k1", "k2", "k3", "k4"}, "phi"],
    " c = y1^2 + y2^2; ca = ca + w c; a1 = a1 + w k1; a2 = a2 + w k2; a3 = a3 + w k3; a4 = a4 + w k4; ",
    "y1 = x1 + h k1; y2 = x2 + h k2; y3 = x3 + h k3; y4 = x4 + h k4; ",
    "If[lyap == 1, ",
    slabFieldBlock[{"sy1", "sy2", "sy3", "sy4"}, {"sk1", "sk2", "sk3", "sk4"}, "phi"],
    " sa1 = sa1 + w sk1; sa2 = sa2 + w sk2; sa3 = sa3 + w sk3; sa4 = sa4 + w sk4; ",
    "sy1 = s1 + h sk1; sy2 = s2 + h sk2; sy3 = s3 + h sk3; sy4 = s4 + h sk4], {m, 4}]; ",
    "tt = tt + hs/6 ca; x1 = x1 + hs/6 a1; x2 = x2 + hs/6 a2; x3 = x3 + hs/6 a3; x4 = x4 + hs/6 a4; nstep = nstep + 1; ",
    "If[lyap == 1, s1 = s1 + hs/6 sa1; s2 = s2 + hs/6 sa2; s3 = s3 + hs/6 sa3; s4 = s4 + hs/6 sa4; ",
    " dist = Sqrt[(s1 - x1)^2 + (s2 - x2)^2 + (s3 - x3)^2 + (s4 - x4)^2]; lsum = lsum + Log[dist/1.*^-8]; ",
    " s1 = x1 + (s1 - x1) 1.*^-8/dist; s2 = x2 + (s2 - x2) 1.*^-8/dist; s3 = x3 + (s3 - x3) 1.*^-8/dist; s4 = x4 + (s4 - x4) 1.*^-8/dist; ",
    " If[half == 0 && tt >= tmax/2, lhalf = lsum; thalf = tt; half = 1]]; ",
    "snew = x1^2 - x2^2; If[sold < 0. && snew >= 0., ncross = ncross + 1]; sold = snew; ",
    slabKBlock[{"x1", "x2", "x3", "x4"}, "kk"], " err = Abs[kk - k0]; If[err > errmax, errmax = err]; ",
    "zz = (x1^2 - x2^2)/2; rr = x1 x2; ",
    "gl = If[tl < 0., -(zz + zeta) + delta, If[tl == 0., -(zz + zeta), -1.]]; gu = If[tu < 0., zz - (1. - zeta) + delta, If[tu == 0., zz - (1. - zeta), -1.]]; glat = rr^2 - rlat^2; ",
    "k = If[gl > 0., 1, If[gu > 0., 2, If[glat > 0., 3, 0]]]; ",
    "If[k > 0, gold = If[k == 1, glo, If[k == 2, guo, glato]]; gnew = If[k == 1, gl, If[k == 2, gu, glat]]; ",
    " If[gnew > gold, tt = told + (tt - told) (-gold)/(gnew - gold)]]; ",
    "If[k == 0 && ! (err <= tol), k = -1]; glo = gl; guo = gu; glato = glat]; ",
    "out[[i, 1]] = tt; out[[i, 2]] = 1. k; out[[i, 3]] = 1. ncross; out[[i, 4]] = errmax; out[[i, 5]] = 1. nstep; ",
    "out[[i, 6]] = lsum; out[[i, 7]] = lhalf; out[[i, 8]] = thalf, {i, npts}]; out]]"]];

If[! MatchQ[OwnValues[$slabLoopFunction], {_ :> _CompiledCodeFunction}],
  $slabLoopFunction := $slabLoopFunction = Quiet[FunctionCompile[ToExpression[slabLoopCode[], InputForm]]]];

(* ---------- stage 7: the slab family with angular momentum and magnetic coupling ---------- *)

(* Rydberg atom in a slab, units of the slab width d, nucleus at the origin, interfaces at -\[Zeta] and 1 - \[Zeta]. With the conserved
   canonical angular momentum p\[CurlyPhi] and the vector potential A\[CurlyPhi] = \[Rho] F(\[Rho], z) of the image monopoles of the nucleus, the
   Hamiltonian of the electron (charge -e, minimal coupling p + (e/c) A) is
     H = (p\[Rho]^2 + pz^2)/2 + W(\[Rho], z) + p\[CurlyPhi]^2/(2 \[Rho]^2) + c p\[CurlyPhi] F + c^2 \[Rho]^2 F^2/2,
   F = sum_k s_k G_k/(R_k (R_k + s_k (z - z_k))), G_k = \[Mu]C Z g_k, s_k = +1 for an image below the slab and -1 above,
   so that every Dirac string points away from the slab and A is regular in it. The canonical p\[CurlyPhi] is then fixed by the
   regularity of A on the axis. c = \[Alpha]/Sqrt[d] in Gaussian atomic units (the running coupling of the 2017 letter);
   "EffectiveCoupling" sets c directly for the study of the mechanism.
   Everything that depends on the media enters through numbers: the image positions and strengths, the self-image
   terms and the wall types. They are passed to the compiled integrator as parameter columns, so one compiled function
   serves every slab, every p\[CurlyPhi] and every coupling. Regularized with dt = (u^2 + v^2) d\[Tau]:
     K = (pu^2 + pv^2)/2 + (u^2 + v^2) [-E - (Z/\[Epsilon]C) sum q_k/R_k + sum A_j/(2 z - c_j) + c p\[CurlyPhi] F + c^2 u^2 v^2 F^2/2]
         + (p\[CurlyPhi]^2/2) (1/u^2 + 1/v^2),
   with shell value 2 Z/\[Epsilon]C. *)
slabFamilyK[{u_, v_, pu_, pv_, en_}, pars_List, {nI_Integer, nS_Integer}] :=
  Module[{zeta, tl, tu, zc, pphi, cc, img, slf, rho = u v, z = (u^2 - v^2)/2, w = u^2 + v^2, rk, f},
   {zeta, tl, tu, zc, pphi, cc} = pars[[1 ;; 6]];
   img = Partition[pars[[7 ;; 6 + 4 nI]], 4];
   slf = Partition[pars[[7 + 4 nI ;; 6 + 4 nI + 2 nS]], 2];
   rk = Sqrt[rho^2 + (z - #[[1]])^2] & /@ img;
   f = Total[MapThread[#2[[4]] #2[[3]]/(#1 (#1 + #2[[4]] (z - #2[[1]]))) &, {rk, img}]];
   (pu^2 + pv^2)/2 + w*(-en - zc Total[MapThread[#2[[2]]/#1 &, {rk, img}]] + Total[#[[1]]/(2 z - #[[2]]) & /@ slf] +
       cc pphi f + cc^2 u^2 v^2 f^2/2) + pphi^2/2 (1/u^2 + 1/v^2)];

slabSpec[{nI_Integer, nS_Integer}, delta_, rlat_, section_, lambda_] :=
  Module[{xs = Table[Unique["edx"], {4}], en = Unique["eden"], ps = Table[Unique["edp"], {6 + 4 nI + 2 nS}], zt, gl, gu, fac},
   zt = (xs[[1]]^2 - xs[[2]]^2)/2;
   (* wall types as numbers: -1 attractive (ionization channel), 0 neutral (domain boundary), 1 repulsive (closed) *)
   {gl, gu} = With[{z = zt, zeta = ps[[1]], tl = ps[[2]], tu = ps[[3]], d = delta},
     {If[tl < 0, -(z + zeta) + d, If[tl == 0, -(z + zeta), -1.]], If[tu < 0, z - (1 - zeta) + d, If[tu == 0, z - (1 - zeta), -1.]]}];
   fac = If[lambda === None, 1, Min[1, (Max[Min[zt + ps[[1]], 1 - ps[[1]] - zt], 10^-6]/lambda)^(3/2)]];
   <|"K" -> slabFamilyK[Join[xs, {en}], ps, {nI, nS}], "xs" -> xs, "en" -> en, "ps" -> ps,
     "G" -> {gl, gu, xs[[1]]^2 xs[[2]]^2 - rlat^2}, "Section" -> section @@ xs, "Factor" -> fac|>];

Options[RydbergSlabModel] = {"Images" -> 8, "MagneticCoupling" -> Automatic, "Width" -> 10^4, "AngularMomentum" -> 0,
   "EffectiveCoupling" -> Automatic};

RydbergSlabModel[media : {mL_, mC_, mU_}, zeta_, zz_, OptionsPattern[]] :=
  Module[{n = OptionValue["Images"], nmed = N[media], zl = -N[zeta], zu = 1 - N[zeta], nuc, selfImg, eC, muC, cc, pphi,
    img, slf, rl, ru, wall, tnum, pars, rho, z, prho, pz, u, v, pu, pv, en, kreg, w, ham, fphys, nI, nS},
   {eC, muC} = nmed[[2, 1 ;; 2]];
   nuc = SlabImageDyons[nmed, {zl, zu}, 0, n]["Images"];
   selfImg = Module[{img0 = SlabImageDyons[nmed, {zl, zu}, z, n]["Images"]},
     Select[{#["Charge"], Expand[#["Position"]]} & /@ img0, Coefficient[#[[2]], z] == -1 &]];
   nI = 2 n; nS = Length[selfImg];
   cc = Replace[OptionValue["EffectiveCoupling"], Automatic :>
       Replace[OptionValue["MagneticCoupling"], Automatic -> $fineStructure]/Sqrt[N[OptionValue["Width"]]]];
   pphi = N[OptionValue["AngularMomentum"]];
   (* image slots {z_k, q_k, \[Mu]C Z g_k, s_k}; the string of an image above the slab points up, of one below points down *)
   img = {#["Position"], #["Charge"], muC zz #["Monopole"], If[#["Position"] < zl, 1., -1.]} & /@ nuc;
   (* self slots {A_j, c_j}: the term (1/(2 \[Epsilon]C)) q_j/|z - z_j(z)| with z_j = c_j - z, written as A_j/(2 z - c_j) *)
   slf = With[{c = #[[2]] /. z -> 0}, With[{sg = Sign[2 (zl + zu)/2 - c]}, {sg #[[1]]/(2 eC), c}]] & /@ selfImg;
   rl = SlabReflection[nmed[[2]], nmed[[1]]]["Reflection"][[1, 1]]; ru = SlabReflection[nmed[[2]], nmed[[3]]]["Reflection"][[1, 1]];
   wall[c_] := Which[c < -10^-12, "Attractive", c > 10^-12, "Repulsive", True, "Neutral"];
   tnum[c_] := Which[c < -10^-12, -1., c > 10^-12, 1., True, 0.];
   pars = N[Join[{N[zeta], tnum[rl], tnum[ru], zz/eC, pphi, cc}, Flatten[img], Flatten[slf]]];
   kreg = slabFamilyK[{u, v, pu, pv, en}, pars, {nI, nS}];
   (* the same Hamiltonian in cylindrical coordinates; W and F written with the same slots *)
   fphys = Total[#[[4]] #[[3]]/(Sqrt[rho^2 + (z - #[[1]])^2] (Sqrt[rho^2 + (z - #[[1]])^2] + #[[4]] (z - #[[1]]))) & /@ img];
   w = -zz/eC (1/Sqrt[rho^2 + z^2] + Total[#[[2]]/Sqrt[rho^2 + (z - #[[1]])^2] & /@ img]) + Total[#[[1]]/(2 z - #[[2]]) & /@ slf];
   ham = (prho^2 + pz^2)/2 + w + pphi^2/(2 rho^2) + cc pphi fphys + cc^2 rho^2 fphys^2/2;
   <|"Name" -> "Rydberg atom in a dielectric or topological slab",
     "Parameters" -> <|"Media" -> media, "\[Zeta]" -> zeta, "Z" -> zz, "Images" -> n, "Coupling" -> cc, "p\[CurlyPhi]" -> pphi,
       "Width" -> OptionValue["Width"]|>,
     "Domain" -> {-zeta, 1 - zeta},
     "Walls" -> <|"Lower" -> <|"Position" -> -zeta, "Coefficient" -> rl, "Type" -> wall[rl]|>,
       "Upper" -> <|"Position" -> 1 - zeta, "Coefficient" -> ru, "Type" -> wall[ru]|>|>,
     "Potential" -> Function @@ {{rho, z}, w + If[pphi == 0, 0, pphi^2/(2 rho^2)] + cc pphi fphys + cc^2 rho^2 fphys^2/2},
     "Hamiltonian" -> Function @@ {{rho, z, prho, pz}, ham},
     "RegularizedHamiltonian" -> Function @@ {{u, v, pu, pv, en}, kreg},
     "ShellValue" -> 2 zz/eC, "Form" -> "ImageSeries", "Regularization" -> "Semiparabolic",
     "Family" -> "PlanarSlab", "Slots" -> {nI, nS}, "ParameterVector" -> pars,
     "VectorPotentialFactor" -> Function @@ {{rho, z}, fphys}, "Coupling" -> cc, "AngularMomentum" -> pphi,
     "RoundTripFactor" -> SlabImageDyons[nmed, {zl, zu}, 0, 2]["RoundTripFactor"]|>];

End[];
EndPackage[];
