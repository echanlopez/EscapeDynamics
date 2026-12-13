# Changelog

All notable changes to this project are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and the project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html)
as far as applicable to research software.

---

## [1.0.1] - 2026-12-13
**GitHub Release:** v1.0.1 | **Paclet Version:** 1.0.0

### Changed
- Article notebook `Examples/EscapeDynamics_Article.nb` restyled, with every formula of the text as inline mathematics, and its wording updated for the manuscript in preparation
- README: ongoing joint project at the Instituto de Ciencias Nucleares (ICN), UNAM
- Zenodo metadata (`.zenodo.json`) for archival and DOI registration

### Notes
- **No functional changes relative to v1.0.0**; the attached `.paclet` is the same 1.0.0 build
- This release exists to archive the software on Zenodo and register its DOI

---

## [1.0.0] - 2026-12-13
**GitHub Release:** v1.0.0 | **Paclet Version:** 1.0.0

### Added
- **Initial public release**
- Model constructors: `RydbergCavityModel`, `RydbergSlabModel`, `RydbergSurfaceModel`, `HenonHeilesModel`
- Levi-Civita (semiparabolic) regularization of axially symmetric Hamiltonians and coordinate maps
- Compiled fourth-order Runge–Kutta escape engine (`FunctionCompile`) with physical-time tracking, interpolated channel crossings, step reduction near attractive walls and energy monitoring
- Channel structure: axial critical points, open channels and Hill regions
- Poincaré sections in regularized variables, escape maps, finite-time Lyapunov maps, chaotic fractions, channel statistics and survival probabilities
- Image dyons of slabs between dielectrics and topological insulators: reflection matrices, image series, fields, boundary residuals and atomic potential
- Reference pages for all 29 functions (Basic Examples, Scope, Applications, Properties & Relations, Possible Issues, Neat Examples) and a guide page
- Test suite with 15 verification tests
- Executable article notebook `Examples/EscapeDynamics_Article.nb`

### Notes
- Gaussian atomic units by default; the convention of the 2017 EPL letter is available through `"MagneticCoupling" -> 1`
- Requires Wolfram Language 14.0 or later; developed and tested with 15.0

[1.0.1]: https://github.com/echanlopez/EscapeDynamics/releases/tag/v1.0.1
[1.0.0]: https://github.com/echanlopez/EscapeDynamics/releases/tag/v1.0.0
