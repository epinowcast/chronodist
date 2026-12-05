## Test environments

- local macOS, R 4.6, `R CMD check --as-cran` with the remote incoming checks
- GitHub Actions: ubuntu-latest (devel, release, oldrel-1), macOS-latest (release), windows-latest (release)
- GitHub Actions: `R CMD check --as-cran` on ubuntu-latest (release)

## R CMD check results

0 errors | 0 warnings | 1 note

```
* checking CRAN incoming feasibility ... NOTE
Maintainer: 'Sam Abbott <contact@samabbott.co.uk>'

New submission

Suggests or Enhances not in mainstream repositories:
  cmdstanr
Availability using Additional_repositories specification:
  cmdstanr   yes   https://stan-dev.r-universe.dev
```

This is a new submission.
'cmdstanr' is suggested for an optional backend and is only used by tests that are skipped on CRAN.

The examples that fit a model are wrapped in `\dontrun{}` because they compile a Stan model.

## Before submitting

These items still block a submission and are not yet resolved.

- 'chronodist' needs an 'epidist' release with epinowcast/epidist#826 and epinowcast/epidist#827.
  Raise the 'epidist' lower bound in Imports to that release.
- Remove the `Remotes` field, which CRAN does not accept.
  'chronofix' is not a dependency of the package code.
  It is only listed for building the website articles.
- Set a release version; the development version `0.0.0.9000` is flagged.
