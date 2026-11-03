# Repository and release procedure

## Repository identity

- Repository: [PedramKhakbaz/lbte-mobility-solver](https://github.com/PedramKhakbaz/lbte-mobility-solver)
- SSH remote: `git@github.com:PedramKhakbaz/lbte-mobility-solver.git`
- Software title: **MRT-LBTE Mobility Solver**
- Python distribution and command: `mos2-mrt`
- Python import: `mrt`

The source-package directory is the repository root. Keep the enclosing research
workspace, local execution records, generated outputs and built distributions
outside the tracked source set. Preserve the numeric band datasets and benchmark
inputs included under `src/mrt/data`.

Suggested repository description:

> Python solver for low-field electron mobility using the multivalley linearized Boltzmann transport equation (LBTE), with phonon, impurity and remote-mode scattering. Current parameterization: monolayer MoS2.

Suggested topics: `boltzmann-transport-equation`, `linearized-boltzmann`,
`carrier-mobility`, `semiconductor-physics`, `2d-materials`, `mos2`, `python`,
`carrier-scattering`.

## Initial baseline and repository settings

Record the complete tested Python baseline in one initial commit. Do not invent
a sequence of earlier commits. A suitable title is
`chore: initialize MRT-LBTE Python solver with regression benchmarks`.
Create a version tag only after the corresponding commit passes the checks below.

Keep the repository private and without an open-source license until the
maintainer explicitly chooses otherwise and code/data distribution permissions
have been reviewed. Do not publish automatically from the CI workflow.

After the first push, use `main` as the default branch, enable Issues, and prevent
force pushes and deletion of `main`. Require the `checks` job from the `Tests` workflow for
merges once that status exists. Mandatory pull-request approval is optional for
a solo-maintainer repository. These are settings to apply in GitHub; merely
adding this document does not configure them. Protection availability for a
private repository depends on the account plan; see
[GitHub's protected-branch documentation](https://docs.github.com/en/repositories/configuring-branches-and-merges-in-your-repository/managing-protected-branches/about-protected-branches).

## Continuous integration

The `Tests` workflow runs unit tests and the nine-case baseline regression on
Linux, macOS and Windows with Python 3.10 and 3.12. A separate Linux job runs all
40 numerical cases, builds a source distribution, rebuilds a wheel from that
source archive and runs an installed-wheel smoke check outside the checkout.
Regression reports and distribution artifacts are retained as workflow artifacts.

The stable `checks` job requires both the platform matrix and package job to
succeed. It can be used as the branch-protection status. The workflow has no
publishing credentials or automatic repository/release mutation. Retaining
artifacts and passing local checks do not imply that remote CI has run.

## Release checks

1. Run unit tests and the full fixed numerical regression suite. Record the exact
   commit, Python/dependency versions and results. Investigate any changed
   observable before changing reference values or tolerances.
2. Check parameter units, model limits, examples, dataset hashes and author
   metadata. Update the changelog for actual changes and keep versions aligned
   in `pyproject.toml`, `mrt.__version__`, result provenance and `CITATION.cff`.
3. Build the wheel and source distribution. Test installation and an example
   outside the checkout. Check that datasets are included and local paths,
   execution logs and unrelated workspace files are excluded.
4. Ensure remote CI is green for the commit to be tagged. A local pass does not
   replace the platform checks.
5. With maintainer approval, tag the tested commit, for example `v0.2.0`, and
   create a release containing the source archive, wheel and validation summary.
   Preserve existing release tags and artifacts; corrections receive a new
   version.
6. Decide separately whether to publish publicly, select a software/data license,
   or archive a release with a DOI service. Add a DOI to citation metadata only
   after it has actually been assigned.

A change in packaging or repository organization does not justify calling the
physical model validated for a new material or parameter regime.
