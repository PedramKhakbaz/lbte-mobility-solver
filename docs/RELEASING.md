# Branches and releases

## Review workflow

Keep `main` installable. Start each change from an up-to-date `main` and
use a short-lived branch for a material, model or fix. Keep material files
in the tree so a single revision can run all examples.

```bash
git switch main
git pull --ff-only
git switch -c feature/valley-inputs
```

Commit the physical change with its tests and cite the parameter source.
Separate refactors that should preserve benchmark values from changes
to equations or numerical approximations. Before pushing, inspect
`git diff --cached` and run the [checks](VALIDATION.md). Open a pull
request with the affected quantities, scope, new assumptions and evidence.

The recommended GitHub rules for `main` require a pull request and the
`checks` status from [Tests](../.github/workflows/tests.yml), and block
deletion and force pushes. Configure these in the repository settings
where available. A solo maintainer can use the checks without requiring
a second approver.

## Continuous integration

The workflow runs the test suite and nine baseline records on Linux, macOS
and Windows for Python 3.10 and 3.12. A Linux packaging job runs all 40
reference cases, creates the source archive, builds a wheel from that archive,
installs it and runs a smoke test outside the checkout. The final `checks`
job requires the matrix and packaging jobs to succeed.

For changes to the explicit inputs, run `python examples/replay_mos2.py`
separately. For updates to the examples, run `python examples/tmdc_sensitivity.py`
and review the [comparison table](TMDC_EXAMPLES.md).

## Preparing a release

1. Review the code lineage, prior implementations, numerical archives and
   third-party parameter sources. Record distribution permissions and any
   required acknowledgements for each component. Agree on code and data
   licenses with the relevant rights holders. Update [the notice](../NOTICE.md)
   and package metadata to match.
2. Review reachable commits, branches, tags, issues, pull requests, workflow
   logs, artifacts and release files before changing visibility. Check author
   contact details, third-party notices, credentials, local paths and
   unpublished data. A change to the working tree leaves earlier commits
   intact. See [GitHub visibility changes](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/managing-repository-settings/setting-repository-visibility).
3. Choose a version, remove the development suffix for a release, and align
   `pyproject.toml`, `mrt.__version__`, `CITATION.cff` and the changelog.
   State which materials have numerical benchmarks and which are examples.
4. Run `python -m build`, inspect both archives and check installation in a
   fresh environment. Confirm both commands, source and dataset hashes,
   documentation links and the full reference replay. Record software versions.
5. After review and merge, verify the checks on the exact commit on `main`.
   With maintainer approval, create an annotated `vX.Y.Z` tag on that commit,
   attach the tested archives, checksums and test summary, and publish the
   release. Keep tags immutable and issue a new version for corrections.

Changing repository visibility, publishing a package and registering a DOI
are separate maintainer decisions. Add a DOI to the citation once assigned.
