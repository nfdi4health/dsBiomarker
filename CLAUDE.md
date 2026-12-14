# Project: dsIntestinalMicrobiomics (to become dsBiomarker)

## What this repo is

A DataSHIELD server-side package: functions for biomarker analysis, starting with microbiome data (taxa from stool samples count as biomarkers). Its counterpart is
`nfdi4health/dsIntestinalMicrobiomicsClient`. Moved to `nfdi4health` on 2026-12-14.

**Rename (decided 2026-12):** the package becomes `dsBiomarker` with
release 2.0.0, a breaking release; the GitHub repository is renamed after
it. New biomarker functions (indices, further microbiome methods) are
proposed through `nfdi4health/datashield-function-ideas`, not planned here.

## How to work here

- **Branches:** work goes into `dev` through pull requests from feature
  branches; `main` only gets releases, through a `dev` -> `main` pull
  request (`release-trigger.yml` checks, merges and starts
  `release-publish.yml`). Commits follow Conventional Commits
  (`commitlint.yml`): they decide the version.
- **Claude Code sessions** name every branch `agent-suggest/<type>/<topic>`
  (type as in the commit messages: `fix`, `feat`, `ci`, `docs`, ...) and
  open one pull request per branch into `dev`, never stacked on another
  branch. `cleanup-suggestion-branch.yml` deletes these branches once
  their pull request is closed.
- **Breaking changes:** before any commit that marks a breaking change
  (`type!:` or a `BREAKING CHANGE:` footer), and before any change that
  would break callers or users without such a marker, ask the maintainer
  first: what breaks (inputs, arguments, file formats, behaviour), for
  whom, and whether a non-breaking way exists.
- **Workflows** in `.github/workflows/` are short callers of
  `nfdi4health/datashield-workflows@v1`; read the workflow there instead
  of guessing what an input does. Issue triage runs on the API (the
  repository's Anthropic service account); the implementer runs in a
  private runner repository; the roxygen and test bots are not set up
  yet (decided 2026-12-14: later).
- **Releases** are dry runs (`release-publish.yml`: `dry-run: true`) until
  the first real one, 2.0.0.

## To do

Cross items out when done instead of deleting them.

### 1. R CMD check green on `dev`

- `DESCRIPTION`: `Authors@R` with names and roles instead of the
  e-mail-only `Author` / `Maintainer`.
- `DESCRIPTION`: remove the `DescTools(<= 0.99.50)` pin and the `Remotes`
  line (dsBase is on CRAN).
- The package does not install with MatrixExtra 0.1.15: `crossprod` and
  `tcrossprod` are no longer exported there (use `Matrix::`).
- `R/int.bootResuHDCI.R`: `parallel::makeCluster()` is never stopped, so
  each call leaves worker processes behind.
- SummarizedExperiment comes from Bioconductor: make sure the check
  installs it.
- **Objects by name** (`eval(parse(text = x))`, 4 uses in 3 files): replace with a small
  internal helper that does what dsBase 7.0's `.loadServersideObject()`
  does (`get()` in the calling environment, a clear error when the object
  is missing or NULL, `"D$var"` split on `$` and the column taken with
  `[[`). That helper is internal to dsBase, so the package needs its own
  copy. Background: dsBase's `v7.0-dev` went from 225 to 65 uses this way
  (scan of 2026-12-14); a bare `get()` fails on `"D$var"`.
- Only one test file: the test bot or new tests should cover the
  disclosure checks.

### 2. Release 2.0.0

- The breaking pull request: rename the package to `dsBiomarker`
  (`DESCRIPTION`, `NAMESPACE`, `.Rproj`, README, tests), and decide about
  the IFAA function (see below), and set `dry-run: false` in
  `release-publish.yml`. Ask the maintainer before it (breaking).
- **IFAA (proposed, not confirmed by the maintainer):** drop `microbiomeIFAAPooledDS`.
  The DataSHIELD copy lacks IFAA's phase 1 (the automatic choice of
  reference taxa), which is what set it apart from MZILN. MZILN stays: in
  a simulation of 2026-12 it matched `IFAA::MZILN` and had a lower error than a
  per-taxon `lm()` on log-ratios once many taxa are zero.
- The server package is released before the client package.
- Afterwards the repository is renamed to `dsBiomarker` (maintainer), and
  the README (badges, install lines) and the `server:` / owner references
  follow. The entry in the DataSHIELD package catalogue is the
  maintainer's.
