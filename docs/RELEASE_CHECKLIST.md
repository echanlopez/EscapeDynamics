# Release checklist

This checklist must be completed before creating a new release or tag.

---

## Versioning

- [ ] Version number updated in `PacletSource/PacletInfo.wl`
- [ ] Version number matches the intended release tag
- [ ] `CHANGELOG.md` and `CITATION.cff` updated
- [ ] `AFFILIATIONS.md`: a row for the new release; no affiliations in `README.md`, `CITATION.cff`, `.zenodo.json` or the release notes

---

## Build and installation

- [ ] `CheckPaclet` reports no issues on `PacletSource/ResourceDefinition.nb`
- [ ] `BuildPaclet` builds every documentation page without failures
- [ ] Local installation via `PacletInstall` succeeds
- [ ] ``Needs["EChanLopez`EscapeDynamics`"]`` loads without messages

---

## Code quality

- [ ] All public symbols have `::usage` and a reference page
- [ ] No temporary or debug code remains
- [ ] No absolute local paths remain in notebooks or sources

---

## Examples and tests

- [ ] `PacletSource/Tests/EscapeDynamics.wlt` passes in a fresh kernel
- [ ] `Examples/EscapeDynamics_Article.nb` evaluates cleanly
- [ ] Every reference page evaluates without messages

---

## Repository state

- [ ] Working tree is clean (`git status`)
- [ ] Commit history is clear and descriptive
- [ ] No untracked or generated files are included

---

## Release

- [ ] Release tag created
- [ ] `.paclet` file attached to GitHub Release
- [ ] Release notes written
