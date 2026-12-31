![License](https://img.shields.io/badge/license-MIT-blue.svg)
![Release](https://img.shields.io/github/v/release/echanlopez/EscapeDynamics)
![Wolfram Language](https://img.shields.io/badge/Wolfram%20Language-14.0%2B-red.svg)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25162767.svg)](https://doi.org/10.5281/zenodo.25162767)
[![Wolfram Paclet Repository](https://img.shields.io/badge/Wolfram%20Paclet%20Repository-EChanLopez%2FEscapeDynamics-dd1100.svg?logo=data%3Aimage%2Fsvg%2Bxml%3Bbase64%2CPHN2ZyB2aWV3Qm94PSIwIDAgMTYgMTYiIHhtbG5zPSJodHRwOi8vd3d3LnczLm9yZy8yMDAwL3N2ZyI%2BPHBhdGggZD0iTTguMiAxNS40N1Y4LjExbDEuNTktLjkyIDQuNzgtMi43NnY3LjM2Wk0xLjQyIDQuNDMgNi4yMSA3LjJsMS42LjkydjcuMzZMMS40MyAxMS44Wk04IC40Mmw2LjM3IDMuNjhMOS42IDYuODYgOCA3Ljc4bC0xLjYtLjkyTDEuNjQgNC4xWm02Ljg2IDMuNUw4LjEuMDNhLjIuMiAwIDAgMC0uMiAwbC02Ljc2IDMuOWEuMi4yIDAgMCAwLS4xLjE4djcuOGMwIC4wNy4wNC4xNC4xLjE3bDYuNzYgMy45YS4yLjIgMCAwIDAgLjIgMGw2Ljc2LTMuOWEuMi4yIDAgMCAwIC4xLS4xN1Y0LjFhLjIuMiAwIDAgMC0uMS0uMTciIGZpbGw9IiNmNTgxMzQiLz48cGF0aCBkPSJtMS45OCA1LjM4IDUuMjggMy4wNXY2LjFsLTUuMjgtMy4wNVoiIGZpbGw9IiM4ZWFjY2YiLz48cGF0aCBkPSJNMTQuMDIgNS4zOHY2LjFsLTUuMjggMy4wNXYtNi4xWiIgZmlsbD0iI2E5Y2Q5MiIvPjxwYXRoIGQ9Im04IDEuMDUgNS4yOCAzLjA1TDggNy4xNSAyLjcyIDQuMVoiIGZpbGw9IiNiMDk3Y2YiLz48L3N2Zz4%3D)](https://resources.wolframcloud.com/PacletRepository/resources/EChanLopez/EscapeDynamics/)

# EscapeDynamics
Escape dynamics of Rydberg atoms in dielectric and topological-insulator cavities: regularized integration, Poincaré escape maps, finite-time Lyapunov maps and image dyons.

<p align="center">
  <a href="https://resources.wolframcloud.com/PacletRepository/resources/EChanLopez/EscapeDynamics/"><img src="https://www.wolframcloud.com/obj/resourcesystem/webresources/PacletRepository/5.0.0/favicon/apple-touch-icon.png" alt="Wolfram Language Paclet Repository" width="64"></a><br>
  <b>Published in the <a href="https://resources.wolframcloud.com/PacletRepository/resources/EChanLopez/EscapeDynamics/">Wolfram Language Paclet Repository</a></b>
</p>

> **EscapeDynamics** is a Wolfram Language paclet that computes how the electron of a Rydberg atom leaves a planar cavity. It builds the cavity models with their image charges and **image dyons**, removes the Coulomb singularity of the nucleus with the **Levi-Civita (semiparabolic) regularization**, integrates many orbits with a **compiled fourth-order Runge–Kutta engine** that tracks the physical time and interpolates the crossing of each ionization channel, and turns the results into **Poincaré escape maps**, **finite-time Lyapunov maps** and **channel statistics**.
>
> The same engine accepts any model that supplies its Hamiltonian, its channels and its sections. The Hénon–Heiles system ships with the paclet as a test model, and the magnetoelectric response of topological insulators enters through the reflection and transmission matrices of axion electrodynamics.
>
> **Project status:** *Version 1.1.0, research software archived on Zenodo, [doi:10.5281/zenodo.25162767](https://doi.org/10.5281/zenodo.25162767).* The physical models follow A. Martín-Ruiz and E. Chan-López, *Dynamics of a Rydberg hydrogen atom near a topologically insulating surface*, EPL **119**, 53001 (2017), [doi:10.1209/0295-5075/119/53001](https://doi.org/10.1209/0295-5075/119/53001), and the manuscript *Rydberg hydrogenlike atom in a planar dielectric cavity* (A. Martín-Ruiz and E. Chan-López, in preparation). The paclet has 29 documented functions, a reference guide, an executable article notebook and a test suite.

___

## 📦 EscapeDynamics
<p align="center"> <img src="assets/escapedynamics_logo.png" alt="EscapeDynamics logo" width="760"/> </p> <p align="left"> <b>Exit basins of the Hénon–Heiles system at E = 0.2 on the section y = 0, computed with <code>EscapeMap</code> on a 400 × 400 grid of orbits. Each color is one of the three exits of the potential.</b> </p>

___

## 🔍 Overview

A Rydberg electron bound to a nucleus placed inside a slab feels the Coulomb attraction of the nucleus, the field of the image charges that the walls create, and its own images. When a wall attracts the electron, the saddle of the potential between the nucleus and that wall opens an **ionization channel** above a threshold energy. Above the thresholds the motion is a problem of **chaotic scattering**: some orbits leave at once, others wander near regular islands, and the boundaries between the sets of initial conditions that leave through each wall can be fractal.

EscapeDynamics turns that physical picture into a reproducible computation:

* **Models** carry their potential, their Hamiltonian in cylindrical and in regularized coordinates, their channels and their Poincaré sections.
* **The engine** integrates whole families of orbits with a single compiled function per family, so a map of tens of thousands of orbits costs seconds once the integrator is compiled.
* **Diagnostics** classify every orbit as escaped (and through which channel), regular or chaotic, and aggregate the results over sections, samples and times.

### Mathematical Foundation

**Cavity model.** The nucleus of charge $Z$ sits at height $\zeta d$ inside a slab of permittivity $\varepsilon_2$ between the media $\varepsilon_1$ (below) and $\varepsilon_3$ (above). Lengths are measured in units of the slab width $d$, and the electron moves in the meridian plane with

$$
H = \frac{1}{2}\left(p_\rho^{2} + p_z^{2}\right) + V(\rho, z),
\qquad a = \frac{\varepsilon_2 - \varepsilon_1}{\varepsilon_2 + \varepsilon_1},\quad
b = \frac{\varepsilon_2 - \varepsilon_3}{\varepsilon_2 + \varepsilon_3},\quad c = a\mkern3mu b ,
$$

where $V$ collects the screened Coulomb term, the image charges of the nucleus and the self-image energy of the electron. A wall with a negative reflection coefficient attracts the electron and becomes an ionization channel.

**Semiparabolic regularization.** With

$$
\rho = u\mkern3mu v,\qquad z = \tfrac{1}{2}\left(u^{2} - v^{2}\right),\qquad
p_u = v\mkern3mu p_\rho + u\mkern3mu p_z,\qquad p_v = u\mkern3mu p_\rho - v\mkern3mu p_z,\qquad
dt = \left(u^{2} + v^{2}\right) d\tau ,
$$

the product $K = (u^{2} + v^{2})(H - E)$ turns the Coulomb term $-Z/r$ into the constant $-2Z$. The regular function $K + 2Z$ takes the value $2Z$ on the energy shell, its flow in $\tau$ reproduces the physical flow, and orbits pass through the nucleus without any singularity. All Coulomb models are integrated in these variables; the physical time is carried as an extra variable and the crossing of a channel is interpolated inside the last step.

**Axion electrodynamics and image dyons.** A topological insulator obeys the constitutive relations

$$
𝐃 = \varepsilon\mkern3mu 𝐄 + \tilde{\theta}\mkern3mu 𝐁,\qquad
𝐇 = \frac{𝐁}{\mu} - \tilde{\theta}\mkern3mu 𝐄,\qquad
\tilde{\theta} = \frac{\alpha\mkern3mu \theta}{\pi} .
$$

At a planar interface a dyon $(q, g)$ is reflected into the dyon $R\mkern3mu (q, g)^{\top}$ at the mirror point. With $m_i = 1/\mu_i$, $\delta = \tilde\theta_1 - \tilde\theta_2$ and $\Delta = (\varepsilon_1 + \varepsilon_2)(m_1 + m_2) + m_1 m_2 \delta^{2}$, the entries of the reflection matrix $R = (R_{ij})$ are

$$
R_{11} = \frac{(\varepsilon_1 - \varepsilon_2)(m_1 + m_2) - m_1 m_2 \delta^{2}}{\Delta},\qquad
R_{12} = \frac{2\mkern3mu \varepsilon_1 m_1 m_2\mkern3mu \delta}{\Delta},
$$

$$
R_{21} = \frac{2\mkern3mu m_2\mkern3mu \delta}{\Delta},\qquad
R_{22} = \frac{(\varepsilon_1 + \varepsilon_2)(m_1 - m_2) + m_1 m_2 \delta^{2}}{\Delta}.
$$

Inside a slab the reflections alternate between the two interfaces and generate two geometric chains of image dyons. The image monopoles add a vector potential $A_\varphi = \rho\mkern3mu F(\rho, z)$, and with a conserved angular momentum $p_\varphi$ the Hamiltonian of `RydbergSlabModel` reads

$$
H = \frac{1}{2}\left(p_\rho^{2} + p_z^{2}\right) + W(\rho, z) + \frac{p_\varphi^{2}}{2\rho^{2}} + c\mkern3mu p_\varphi F + \frac{1}{2}\mkern3mu c^{2}\rho^{2}F^{2},
\qquad c = \frac{\alpha}{\sqrt{d}} ,
$$

in Gaussian atomic units, with $d$ the width of the slab in Bohr radii.

**Chaos and escape indicators.** The finite-time maximal Lyapunov exponent is $\lambda(T) = S(T)/T$, where $S$ accumulates the logarithmic growth of a tangent vector that obeys $\dot{\delta} = J\mkern3mu \delta$. A trapped orbit is classified as chaotic when

$$
\lambda(T) > 0.02 \qquad\text{and}\qquad \frac{\lambda(T)}{\lambda(T/2)} > 0.75 ,
$$

since for a regular orbit $\lambda(T)$ decays like $\log T / T$ and the ratio stays near $1/2$. With $N_{\pm}$ escapes through the upper and lower walls, the channel probabilities and the asymmetry are $P_{\pm} = N_{\pm}/(N_- + N_+)$ and $A = P_+ - P_-$.

-----

## ✨ Key Features

- Four model families: dielectric cavity (`RydbergCavityModel`), slab between dielectrics or topological insulators with the complete series of image dyons (`RydbergSlabModel`), Rydberg atom near a topological-insulator surface (`RydbergSurfaceModel`) and the Hénon–Heiles system (`HenonHeilesModel`)
- **Levi-Civita regularization** of axially symmetric Hamiltonians, symbolic and numeric
- **Compiled fourth-order Runge–Kutta engine** built with `FunctionCompile`: one compiled function per model family, physical time tracking, interpolated channel crossings, step reduction near attractive walls and energy monitoring
- Exact **channel structure**: axial saddles, open channels and connectivity of the Hill region
- **Poincaré sections** written in regularized variables, finite at the nucleus; models can define their own sections
- **Escape maps**, **finite-time Lyapunov maps**, chaotic fractions, channel statistics and survival probabilities
- **Image dyons** of magnetoelectric slabs, with their fields, the residuals of the interface conditions and the atomic potential
- Gaussian atomic units by default, and the convention of the 2017 letter through the option `"MagneticCoupling" -> 1`
- Reference documentation for all 29 functions with Basic Examples, Scope, Applications, Properties & Relations, Possible Issues and Neat Examples, plus a guide page
- Test suite with 16 verification tests
- **Companion codes and data** of the study of the ionization channel near a topological insulator, with a standalone symplectic integrator in C for long escape-time maps

___

## 📐 Conceptual Architecture

The paclet separates **what is integrated** from **how it is integrated**:

```
model (potential, Hamiltonian, channels, sections)
   │
   ├── static structure ── AxialCriticalPoints, ChannelStructure, HillRegion
   │
   └── compiled engine ── EscapeDynamics, FiniteTimeLyapunov
             │
             ├── sections and maps ── SectionGeometry, SectionState, EscapeMap, LyapunovMap
             └── statistics ── EscapeStatistics, ChaoticFraction, EscapeSurvival
```

A model is an `Association`. The engine reads from it the channel functions, the step factor, the time rate and the regularization, so a new physical system only needs a new model; the compiled integrator of its family is built at the first call and cached for the rest of the session.

___

## 📑 Table of Contents

- [🔧 Minimum Requirements](#-minimum-requirements)
- [🚀 Installation](#-installation)
- [🧪 Basic Usage](#-basic-usage)
- [🖼️ Gallery](#️-gallery)
- [🧩 API Summary](#-api-summary)
- [⚠️ Possible Issues](#️-possible-issues)
- [📚 Scientific Context and Related Work](#-scientific-context-and-related-work)
- [📖 Publication](#-publication)
- [👥 Authors' Contributions Statement](#-authors-contributions-statement)
- [🔮 Future Directions](#-future-directions)
- [📄 License](#-license)
- [📌 Citation](#-citation)
- [📋 Development](#-development)

## 🔧 Minimum Requirements

- Wolfram Language / Mathematica **14.0 or later** (developed and tested with **15.0**)
- A C compiler is **not** required: the integrators are compiled with `FunctionCompile`. It is needed only to build the companion program `escape_map.c`
- Tested on Windows

## 🚀 Installation
### Option 1: Wolfram Language Paclet Repository (recommended)

EscapeDynamics is published in the [Wolfram Language Paclet Repository](https://resources.wolframcloud.com/PacletRepository/resources/EChanLopez/EscapeDynamics/), where its documentation can also be browsed online:

```mathematica
PacletInstall["EChanLopez/EscapeDynamics"]
```

### Option 2: Install directly from GitHub

```mathematica
PacletInstall[
  "https://github.com/echanlopez/EscapeDynamics/releases/download/v1.1.0/EChanLopez__EscapeDynamics-1.1.0.paclet",
  ForceVersionInstall -> True
]
```
Then load the package:

```mathematica
Needs["EChanLopez`EscapeDynamics`"]
```

### Option 3: Local installation (development)

```mathematica
PacletDirectoryLoad["/path/to/EscapeDynamics/PacletSource"];
Needs["EChanLopez`EscapeDynamics`"]
```

The documentation is then available in the Documentation Center under **EChanLopez/EscapeDynamics**, starting from the guide page *Escape Dynamics*.

## 🧪 Basic Usage

Build a hydrogenlike atom at the centre of a dielectric slab and find the energies at which its two walls open as ionization channels:

```mathematica
m = RydbergCavityModel[{10, 4, 5}, 1/2, 1];
Map[First[#]["Energy"] &, AxialCriticalPoints[m]]
(* <|"Lower" -> -0.708160, "Upper" -> -0.598227|> *)
```

Integrate reproducible orbits above both thresholds and count the escapes through each wall (the first call compiles the integrator of the family, which takes about two minutes):

```mathematica
res = EscapeDynamics[m, CavityInitialConditions[m, -0.4, 300, 1], "MaxTime" -> 50.];
Counts[Lookup[res, "Channel"]]
(* <|None -> 155, "Lower" -> 92, "Upper" -> 53|> *)
```

Map the escape time and the escape channel over the equatorial Poincaré section:

```mathematica
EscapeMapPlot[EscapeMap[m, -0.4, "Equatorial", 120, "MaxTime" -> 50.]]
```

The same engine works for any model. The Lyapunov map of the Hénon–Heiles system shows its mixed phase space:

```mathematica
h = HenonHeilesModel[];
LyapunovMapPlot[LyapunovMap[h, 1/8, "Y0", 120, "MaxTime" -> 300.]]
```

A topological insulator gives a point charge an image magnetic monopole. The reflection matrix acting on a dyon $(q, g)$ at an interface between vacuum and TlBiSe₂:

```mathematica
SlabReflection[{1, 1, 0}, {4, 1, Pi}]["Reflection"]
(* {{-0.6000021, -0.0014595}, {-0.0014595, 5.33*10^-6}} *)
```

An atom between two topological insulators, with the complete series of image dyons (the step resolves the narrow vacuum gap):

```mathematica
sm = RydbergSlabModel[{{10, 1, 11 Pi}, {4, 1, 0}, {5, 1, 11 Pi}}, 1/2, 1];
EscapeMapPlot[EscapeMap[sm, -0.4, "Equatorial", 60, "MaxTime" -> 50., "StepSize" -> 0.0025]]
```

The executable article `Examples/EscapeDynamics_Article.nb` develops the physics, the mathematics and every computation of the project in a single notebook.

### Companion codes: ionization near a topological insulator

The folder `PacletSource/Assets/RydbergTIIonization` holds the codes and the data of *Ionization channel of a Rydberg hydrogen atom near a topologically insulating surface* (E. Chan-López and A. Martín-Ruiz, manuscript in preparation). It travels with the paclet:

```mathematica
PacletObject["EChanLopez/EscapeDynamics"]["AssetLocation", "RydbergTIIonization"]
```

It contains an integrator in C with a fourth-order symplectic scheme for long escape-time maps, the script that draws the figures and the checks of the saddle point, the phase-space flux and the vibrational island. Its [README](PacletSource/Assets/RydbergTIIonization/README.md) explains how to build and run each part.

## 🖼️ Gallery

<p align="center">
  <img src="docs/cavity_escape_map.png" alt="Escape map of a dielectric cavity" width="380">
  <img src="docs/henon_heiles_lyapunov.png" alt="Lyapunov map of the Hénon–Heiles system" width="330">
</p>
<p align="left"><b>Left:</b> escape time and escape channel over the equatorial section of a centered dielectric cavity. <b>Right:</b> finite-time Lyapunov exponent and regular/chaotic classification of the Hénon–Heiles system.</p>

<p align="center">
  <img src="docs/slab_escape_maps.png" alt="Escape maps of a slab between topological insulators" width="430">
  <img src="docs/slab_induced_B.png" alt="Magnetic field induced by the image monopoles" width="380">
</p>
<p align="left"><b>Left:</b> escape-time and escape-channel maps over the equatorial section of an atom in a slab between topological insulators, as computed in the article notebook. <b>Right:</b> magnetic field induced by the image monopoles of the slab, for parallel and antiparallel magnetizations of the two walls.</p>

<p align="center">
  <img src="docs/guide_page.png" alt="Guide page of the paclet" width="520">
</p>
<p align="left"><b>The guide page</b> of the paclet in the Documentation Center.</p>

## 🧩 API Summary

| Area | Functions |
|---|---|
| Models | `RydbergCavityModel`, `RydbergSlabModel`, `RydbergSurfaceModel`, `HenonHeilesModel` |
| Regularization and coordinates | `SemiparabolicRegularization`, `SemiparabolicToCylindrical`, `CylindricalToSemiparabolic` |
| Energy landscape and channels | `AxialCriticalPoints`, `ChannelStructure`, `EscapeChannels`, `HillRegion` |
| Escape dynamics | `CavityInitialConditions`, `EscapeDynamics`, `EscapeStatistics`, `EscapeSurvival` |
| Poincaré sections and maps | `SectionGeometry`, `SectionState`, `SectionOrbits`, `EscapeMap`, `EscapeMapPlot` |
| Chaos indicators | `FiniteTimeLyapunov`, `LyapunovMap`, `LyapunovMapPlot`, `ChaoticFraction` |
| Image dyons of a slab | `SlabReflection`, `SlabImageDyons`, `SlabFields`, `SlabBoundaryResidual`, `SlabAtomPotential` |

Every result is an `Association` whose keys are listed in the reference page of the function. `EscapeDynamics` reports, for each orbit, its `"Status"` (`"Escaped"`, `"NotEscapedByTMax"`, `"EnergyBounded"`, `"IntegrationFailure"`, …), its `"Channel"`, `"EscapeTime"`, section `"Crossings"` and relative `"EnergyError"`.

## ⚠️ Possible Issues

| Situation | What happens | What to do |
|---|---|---|
| First call for a model family | the integrator is compiled, which takes from seconds (Hénon–Heiles) to about two minutes (cavities, slabs) | later calls in the same session reuse it |
| Topological-insulator slab with the default step | the narrow vacuum gap is under-resolved and some orbits fail the energy test | use `"StepSize" -> 0.0025` |
| Finite-time classification | sticky orbits can change class when the time grows | compare two values of `"MaxTime"` |
| Magnetic coupling of the image monopoles | with realistic values of θ the term is many orders of magnitude below the Coulomb potential | `"EffectiveCoupling"` explores it at exaggerated strength |
| Energies just above a saddle | the neck of the Hill region is narrow and coarse grids miss it | raise the resolution of `HillRegion` |

___

## 📚 Scientific Context and Related Work

Rydberg atoms near interfaces combine a long-range Coulomb problem with the electrostatics of images. Their classical dynamics is the natural setting for chaotic scattering: the saddles that open the ionization channels act as exits, and the sets of initial conditions that leave through each exit form basins with fractal boundaries, as in the classical Hénon–Heiles problem.

Topological insulators add a magnetoelectric response described by axion electrodynamics. A point charge in front of a topological insulator induces an image magnetic monopole, and inside a slab the images organize into chains of dyons. The paclet makes these structures computable and couples them to the escape engine.

The implementation rests on:

- Levi-Civita regularization of the Coulomb singularity;
- the method of image dyons for slabs with ordinary–topological insulator interfaces;
- finite-time Lyapunov exponents computed from the tangent dynamics;
- escape basins and survival probabilities as diagnostics of chaotic scattering.

**References**

- A. Martín-Ruiz and E. Chan-López, *Dynamics of a Rydberg hydrogen atom near a topologically insulating surface*, EPL **119**, 53001 (2017). [doi:10.1209/0295-5075/119/53001](https://doi.org/10.1209/0295-5075/119/53001)
- A. Martín-Ruiz, M. Cambiaso and L. F. Urrutia, *Electro- and magnetostatics of topological insulators as modeled by planar, spherical, and cylindrical θ boundaries: Green's function approach*, Phys. Rev. D **93**, 045022 (2016). [doi:10.1103/PhysRevD.93.045022](https://doi.org/10.1103/PhysRevD.93.045022)
- J. L. Movilla, J. I. Climente and J. Planelles, *Generalized method of image dyons for quasi-two dimensional slabs with ordinary–topological insulator interfaces*, [arXiv:2302.05180](https://arxiv.org/abs/2302.05180) (2023)
- X.-L. Qi, R. Li, J. Zang and S.-C. Zhang, *Inducing a magnetic monopole with topological surface states*, Science **323**, 1184–1187 (2009). [doi:10.1126/science.1167747](https://doi.org/10.1126/science.1167747)
- T. Levi-Civita, *Sur la régularisation du problème des trois corps*, Acta Math. **42**, 99–144 (1920). [doi:10.1007/BF02404404](https://doi.org/10.1007/BF02404404)
- M. Hénon and C. Heiles, *The applicability of the third integral of motion: some numerical experiments*, Astron. J. **69**, 73 (1964). [doi:10.1086/109234](https://doi.org/10.1086/109234)
- G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, *Lyapunov characteristic exponents for smooth dynamical systems and for Hamiltonian systems; a method for computing all of them. Part 1: Theory*, Meccanica **15**, 9–20 (1980). [doi:10.1007/BF02128236](https://doi.org/10.1007/BF02128236)
- J. Aguirre, J. C. Vallejo and M. A. F. Sanjuán, *Wada basins and chaotic invariant sets in the Hénon–Heiles system*, Phys. Rev. E **64**, 066208 (2001). [doi:10.1103/PhysRevE.64.066208](https://doi.org/10.1103/PhysRevE.64.066208)

> **This software is a research tool for classical escape dynamics; it does not replace a quantum treatment of the Rydberg atom.**

___

## 📖 Publication

The physical models of this paclet follow:

> **Dynamics of a Rydberg hydrogen atom near a topologically insulating surface**  
> A. Martín-Ruiz and E. Chan-López,  
> *EPL* **119**, 53001 (2017).  
> [doi:10.1209/0295-5075/119/53001](https://doi.org/10.1209/0295-5075/119/53001)

and the manuscript *Rydberg hydrogenlike atom in a planar dielectric cavity* (A. Martín-Ruiz and E. Chan-López, in preparation).

The executable counterpart of the theory, the validation of every function and the computations behind each figure are collected in the notebook `Examples/EscapeDynamics_Article.nb`.
___

## 👥 Authors' Contributions Statement

- **Ramón Eduardo Chan López** ([ORCID 0009-0003-7712-7907](https://orcid.org/0009-0003-7712-7907)): *Original Idea, Conceptualization, Methodology, Software (Lead Architect & Developer), Formal Analysis, Investigation, Writing – Original Draft, Validation, Package Maintenance.*
- **José Alberto Martín Ruiz** ([ORCID 0000-0001-5308-5448](https://orcid.org/0000-0001-5308-5448)): *Conceptualization, Formal Analysis, Software (Package Contributor), Writing – Review & Editing.*

The affiliations of the authors at the time of each release are recorded in [`AFFILIATIONS.md`](AFFILIATIONS.md).

___

## 🔮 Future Directions

- Cavities without axial symmetry (atoms off the symmetry axis of curved interfaces)
- Wada property and uncertainty exponents of the exit basins
- Parallel evaluation of maps across kernels with the cached compiled integrators
- Semiclassical observables built on the escape statistics

Work on these directions is already under way in a joint project with **José Alberto Martín Ruiz** at the Instituto de Ciencias Nucleares (ICN), UNAM. Its first results will shape a coming release of EscapeDynamics, which will build on the versions archived on Zenodo.

___

## 📄 License

This project is released under the MIT License.

The software is intended for academic and research use, providing a transparent and reproducible implementation of the methods described above.

___
## 📌 Citation

If you use this software in academic work, please cite the article that defines the physical model and the software release.

### Article

```bibtex
@article{MartinRuizChanLopez2017,
  title   = {Dynamics of a Rydberg hydrogen atom near a topologically insulating surface},
  author  = {Mart{\'\i}n-Ruiz, A. and Chan-L{\'o}pez, E.},
  journal = {EPL},
  volume  = {119},
  pages   = {53001},
  year    = {2017},
  doi     = {10.1209/0295-5075/119/53001}
}
```

### Software

```bibtex
@software{ChanLopez_EscapeDynamics_2026,
  author    = {Chan-L{\'o}pez, Ram{\'o}n Eduardo and Mart{\'\i}n-Ruiz, Jos{\'e} Alberto},
  title     = {EscapeDynamics: Escape Dynamics of Rydberg Atoms in Dielectric and Topological-Insulator Cavities},
  version   = {1.1.0},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25162767},
  url       = {https://doi.org/10.5281/zenodo.25162767}
}
```

This is the concept DOI, which always resolves to the latest release. Each release also has its own DOI, listed on the Zenodo page.

## 📋 Development

For maintainers and contributors:

- [Release checklist](docs/RELEASE_CHECKLIST.md)
- [Changelog](CHANGELOG.md)
- [Contributing](CONTRIBUTING.md)
