(* ::Package:: *)

(* Tests of the paclet EChanLopez/EscapeDynamics. Run with TestReport["EscapeDynamics.wlt"] in a fresh kernel.
   The dynamical tests compile the integrator of the dielectric cavity once (about two minutes on a laptop). *)

If[PacletFind["EChanLopez/EscapeDynamics"] === {}, PacletDirectoryLoad[ParentDirectory[DirectoryName[$TestFileName]]]];

(* Loading the package. This checks that the paclet is found and that its 29 public functions are defined. *)
VerificationTest[
  Needs["EChanLopez`EscapeDynamics`"]; Length[Names["EChanLopez`EscapeDynamics`*"]],
  29,
  TestID -> "Load-PublicSymbols"
]

(* Coordinates. The semiparabolic map rho = u v, z = (u^2 - v^2)/2 sends {1, 2} to rho = 2, z = -3/2,
   and the momenta transform covariantly; the inverse map must return the original point. *)
VerificationTest[
  SemiparabolicToCylindrical[{1., 2., 0.3, 0.4}],
  {2., -1.5, 0.2, -0.1},
  SameTest -> (Max[Abs[#1 - #2]] < 10^-12 &),
  TestID -> "Coordinates-Forward"
]

(* The inverse map recovers {u, v, pu, pv} with u, v >= 0. *)
VerificationTest[
  CylindricalToSemiparabolic[SemiparabolicToCylindrical[{1., 2., 0.3, 0.4}]],
  {1., 2., 0.3, 0.4},
  SameTest -> (Max[Abs[#1 - #2]] < 10^-12 &),
  TestID -> "Coordinates-RoundTrip"
]

(* Reflection coefficients. For permittivities {10, 4, 5}, a = (4 - 10)/(4 + 10) = -3/7, b = (4 - 5)/(4 + 5) = -1/9
   and c = a b = 1/21, exactly. *)
VerificationTest[
  RydbergCavityModel[{10, 4, 5}, 1/2, 1]["ReflectionCoefficients"],
  <|"a" -> -3/7, "b" -> -1/9, "c" -> 1/21|>,
  TestID -> "Cavity-ReflectionCoefficients"
]

(* Both walls are attractive (a, b < 0), so both are ionization channels. *)
VerificationTest[
  With[{m = RydbergCavityModel[{10, 4, 5}, 1/2, 1]}, {m["Walls"]["Lower"]["Type"], m["Walls"]["Upper"]["Type"]}],
  {"Attractive", "Attractive"},
  TestID -> "Cavity-WallTypes"
]

(* Axial saddles. The lower saddle of the centered cavity {10, 4, 5} lies at z = -0.38350 with energy -0.70816,
   which reproduces the tables of the cavity manuscript (rescaled energy, Z/2 convention). *)
VerificationTest[
  With[{s = AxialCriticalPoints[RydbergCavityModel[{10, 4, 5}, 1/2, 1]]["Lower"][[1]]}, {s["z"], s["Energy"], s["Kind"]}],
  {-0.383503, -0.708160, "Saddle"},
  SameTest -> (Max[Abs[Most[#1] - Most[#2]]] < 10^-5 && Last[#1] === Last[#2] &),
  TestID -> "Cavity-LowerSaddle"
]

(* Channels. Above both saddle energies (E = -0.2) both channels are open. *)
VerificationTest[
  Lookup[Values[ChannelStructure[RydbergCavityModel[{10, 4, 5}, 1/2, 1], -0.2]], "Open"],
  {True, True},
  TestID -> "Cavity-OpenChannels"
]

(* Surface of a topological insulator. In Gaussian atomic units the monopole term carries the factor alpha, so the
   coupling equals alpha times the scaled image monopole g/Sqrt[b]. *)
VerificationTest[
  With[{s = RydbergSurfaceModel[{1, 1, 11 Pi}, 10^4]["Strengths"]}, s["Coupling"]/s["g"]],
  1/137.035999084,
  SameTest -> (Abs[#1 - #2] < 10^-12 &),
  TestID -> "Surface-GaussianCoupling"
]

(* The option "MagneticCoupling" -> 1 reproduces the convention of the 2017 letter, in which the coupling is g/Sqrt[b]. *)
VerificationTest[
  With[{s = RydbergSurfaceModel[{1, 1, 11 Pi}, 10^4, "MagneticCoupling" -> 1]["Strengths"]}, s["Coupling"] - s["g"]],
  0.,
  TestID -> "Surface-LetterCoupling"
]

(* Dielectric interface. Without magnetoelectric response the reflection matrix acts on the charge as the
   electrostatic coefficient (4 - 10)/(4 + 10) = -3/7 and leaves the magnetic charge untouched. *)
VerificationTest[
  SlabReflection[{4, 1, 0}, {10, 1, 0}]["Reflection"],
  {{-3/7, 0}, {0, 0}},
  SameTest -> (Max[Abs[N[#1 - #2]]] < 10^-12 &),
  TestID -> "Slab-DielectricReflection"
]

(* Image dyons. A truncated series with six reflections in each chain satisfies the interface conditions of a
   topological-insulator slab to better than 10^-3 at radial distances of order one. *)
VerificationTest[
  Max[Cases[SlabBoundaryResidual[
    SlabImageDyons[{{10, 1, 11 Pi}, {4, 1, 0}, {5, 1, 11 Pi}}, {-1/2, 1/2}, 0, 6], {0.3, 1., 2.}], _Real, Infinity]] < 10^-3,
  True,
  TestID -> "Slab-BoundaryResidual"
]

(* Henon-Heiles. The model returns the potential (x^2 + y^2)/2 + x^2 y - y^3/3, whose escape energy is 1/6. *)
VerificationTest[
  With[{h = HenonHeilesModel[]}, {Simplify[h["Potential"][x, y] - ((x^2 + y^2)/2 + x^2 y - y^3/3)], h["EscapeEnergy"]}],
  {0, 1/6},
  TestID -> "HenonHeiles-Potential"
]

(* Initial conditions. The generator is reproducible: the same seed gives the same states, and every state lies on
   the energy shell E = -0.5 in the plane z = 0. *)
VerificationTest[
  With[{m = RydbergCavityModel[{10, 4, 5}, 1/2, 1]},
    With[{st = CavityInitialConditions[m, -0.5, 20, 7]},
      {st === CavityInitialConditions[m, -0.5, 20, 7], Max[Abs[st[[All, 2]]]] == 0.}]],
  {True, True},
  TestID -> "InitialConditions-Reproducible"
]

(* Escape dynamics. Of twenty reproducible orbits at E = -0.5 in the cavity {10, 4, 5}, four escape through the lower
   wall before t = 50 and sixteen remain bound; the relative energy error of the RK4 integrator stays below 10^-4. *)
VerificationTest[
  With[{m = RydbergCavityModel[{10, 4, 5}, 1/2, 1]},
    With[{r = EscapeDynamics[m, CavityInitialConditions[m, -0.5, 20, 7], "MaxTime" -> 50.]},
      {Counts[Lookup[r, "Channel"]], Max[Lookup[r, "EnergyError"]] < 10^-4}]],
  {<|None -> 16, "Lower" -> 4|>, True},
  TimeConstraint -> 900,
  TestID -> "Dynamics-CavityEscape"
]

(* Survival. EscapeSurvival counts the rows not escaped by each time; with the escape times 0.63, 0.83, 0.86 and 0.99 of
   the previous test, three of the twenty orbits have escaped by t = 0.9. The result is a list of rules time -> survival fraction. *)
VerificationTest[
  With[{m = RydbergCavityModel[{10, 4, 5}, 1/2, 1]},
    EscapeSurvival[EscapeDynamics[m, CavityInitialConditions[m, -0.5, 20, 7], "MaxTime" -> 50.], {0.9, 2.}]],
  {0.9 -> 17/20, 2. -> 4/5},
  SameTest -> (Keys[#1] == Keys[#2] && Max[Abs[N[Values[#1]] - N[Values[#2]]]] < 10^-12 &),
  TimeConstraint -> 600,
  TestID -> "Dynamics-Survival"
]

(* Companion material. The codes and the data of the article on the ionization channel of a Rydberg atom near a topological
   insulator travel with the paclet as the asset "RydbergTIIonization"; the test locates it and finds the integrator in C. *)
VerificationTest[
  With[{dir = PacletObject["EChanLopez/EscapeDynamics"]["AssetLocation", "RydbergTIIonization"]},
    FileExistsQ[FileNameJoin[{dir, "src", "escape_map.c"}]]],
  True,
  TestID -> "Asset-RydbergTIIonization"
]
