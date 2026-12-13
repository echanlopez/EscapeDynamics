# Contributing to EscapeDynamics

Thank you for your interest in contributing to **EscapeDynamics**.

This repository hosts research-oriented scientific software for the classical
escape dynamics of Rydberg atoms in dielectric and topological-insulator cavities.
Contributions are welcome, provided they respect the physical, mathematical
and architectural principles of the project.

---

## Scope of contributions

We welcome contributions that:

- Fix bugs with clear physical or mathematical justification
- Improve the accuracy, robustness or speed of the compiled integrators
- Add new cavity models that follow the model interface of the paclet
- Add well-motivated examples or test cases
- Improve documentation without altering meaning

We generally do **not** accept:

- Purely stylistic refactors without technical motivation
- Numerical shortcuts that hide errors (for instance, removing the energy monitor)
- Features unrelated to escape dynamics, regularization or image-charge electrostatics

---

## Code principles

All contributions should adhere to the following principles:

- **One-to-one correspondence between models and the underlying physics**
- **Regularized integration of every Coulomb singularity**
- **Explicit units and conventions** (Gaussian atomic units unless stated)
- **Reproducibility**: seeds, step sizes and tolerances are visible options
- **No hidden heuristics**: every classification threshold is documented

---

## Workflow

1. Fork the repository
2. Create a feature branch
3. Make your changes with clear intent
4. Run the test suite in `PacletSource/Tests` and make sure every test passes
5. Commit using descriptive messages
6. Open a pull request explaining *why* the change is correct

---

## Licensing

By contributing to this repository, you agree that your contributions
will be released under the **MIT License**.
