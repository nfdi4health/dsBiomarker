# Project: dsBiomarker (until 2.0.0: dsIntestinalMicrobiomics)

## What this repo is

A DataSHIELD server-side package: functions for biomarker analysis, starting with microbiome data (taxa from stool samples count as biomarkers). Its counterpart is
`nfdi4health/dsBiomarkerClient`. Moved to `nfdi4health` on 2026-12-14.

**Renamed (2026-12-15):** the package is `dsBiomarker` since release 2.0.0, a
breaking release (until then `dsIntestinalMicrobiomics`). The GitHub repository
was renamed the same day (formerly `nfdi4health/dsIntestinalMicrobiomics`); GitHub redirects the former addresses. New biomarker functions (indices, further microbiome methods) are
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
- **Releases** are real since 2.0.0 (`release-publish.yml`: `dry-run: false`):
  a `dev` -> `main` pull request tags and publishes the next version, and
  `dev` is then moved forward to `main` (job `update-dev`; a pull request
  into `dev` instead when `dev` got commits meanwhile: merge that one with
  a merge commit). The
  CRAN step after it stays a dry run (see 3.). **The 1.x versions are not
  maintained** (maintainer, 2026-12-15): no fixes or releases for them.
- **No authors in the function help** (maintainer, 2026-12-15): functions
  carry no `@author` line. People are credited in `DESCRIPTION`
  (`Authors@R`), and who changed what is in the commit history; the
  lines only went out of date. Don't add them back, in new functions
  either.

## To do

Cross items out when done instead of deleting them.

### 1. ~~R CMD check green on `dev`~~ (done 2026-12-14)

- ~~`DESCRIPTION`: `Authors@R`~~: the maintainer only (`aut`, `cre`;
  decided 2026-12-14). The authors of the IFAA package, from which the
  `int.*` functions are adapted, are credited in the documentation of
  those functions and in the README, not in `Authors@R` (maintainer's
  decision).
- ~~`DESCRIPTION`: the `DescTools` pin and `Remotes` removed~~; `dplyr`
  and `tidyr` too (no longer used).
- ~~MatrixExtra 0.1.15~~: `crossprod` / `tcrossprod` come from `Matrix`,
  as in the current IFAA package.
- ~~`R/int.bootResuHDCI.R`: worker processes~~: a cluster is only started
  for a parallel run and always stopped (the functions always run
  sequentially, so none is started; a test counts the connections).
- ~~SummarizedExperiment from Bioconductor~~: the check installs it (and
  IFAA, in `Suggests` for the tests).
- ~~**Objects by name**~~: every `eval(parse(text = x))` is replaced by
  `int.loadServersideObject()` (`R/int.loadServersideObject.R`), which
  does what dsBase 7.0's internal `.loadServersideObject()` does, plus a
  check of the permitted classes. **Use it for every object a function
  receives by name; never `eval(parse())`.** Internal functions are named
  `int....()`, one function per file.
- ~~Tests~~: all four exported functions, the disclosure checks and the
  loader. `microbiomeMZILNDS` is compared with `IFAA::MZILN`; the pooled
  cross products of two studies with the estimates on the combined data.
  IFAA can't be installed for R before 4.6 (its release there imports
  HDCI, which left CRAN in May 2026): the check callers leave it out on
  those versions (`extra-r-packages: 'IFAA=?ignore-before-r=4.6.0'`), and
  the two tests are skipped there (`skip_if_not_installed()`). Drop the
  line once the previous R version is 4.6.
- **`microbiomeMZILNDS` built** (maintainer's decision, 2026-12-14): the
  server-side function of `ds.microbiomeMZILN(type = "split")`, which the
  client called but which did not exist. `microbiomeMZILNPooledDS` and it
  share `int.mzilnRun()`; `int.mzilnEstimates()` turns the cross products
  into estimates; `int.disclosureCheckModel()` holds the checks of the
  model size (`nfilter.glm`) and of binary covariates.

### Open questions (maintainer's decision, found 2026-12-14)

- **Licence:** the IFAA package (1.16.0) states `License: GPL-2`, this
  package `GPL-3`, and the `int.*` functions are adapted from IFAA. Code
  under GPL-2 only cannot simply be passed on under GPL-3. To clarify
  before the release: this package under GPL-2 as well, or the IFAA
  authors' agreement.
- ~~**The pooled functions made only the first disclosure check**~~
  (`nfilter.tab` values per variable). Since 2026-12-14 (maintainer's
  decision) `microbiomeMZILNPooledDS` and `microbiomeIFAAPooledDS` also
  check the model size and binary covariates
  (`int.disclosureCheckModel()`), like `microbiomeMZILNDS`: their cross
  products give the estimates on the client. **Every analysis function
  makes both checks; a new one must too.** Analyses with (nearly) as many
  parameters as samples in a study no longer run.
- **The pooled result carries more than the client needs:** the number of
  samples (`nSub`, `qualifyData`) and the random number seeds (attribute
  `rng`).
- ~~**Many taxa:**~~ the regressions are split into partitions of taxa
  (above about 200 / (covariates + 1) taxa). `microbiomeMZILNDS` puts them
  together; the client's pooled calculation read only the first partition
  (fixed in the client package, 2026-12-14: it combines partitions and
  runs).
- **`paraJobs` has no effect:** `sequentialRun` is fixed to `TRUE` in the
  server functions.

### 2. ~~Release 2.0.0~~ (released 2026-12-15)

- ~~The breaking pull request~~ (2026-12-15; the rename was the maintainer's decision): the
  package renamed to `dsBiomarker` (`DESCRIPTION`, `.Rproj`, README, tests;
  the function names kept) and `dry-run: false` in `release-publish.yml`.
  Its commit carries the `BREAKING CHANGE:` footer, which lists what
  changed for users since 1.0.1.
- **IFAA stays** (maintainer's decision, 2026-12-14; dropping
  `microbiomeIFAAPooledDS` had been proposed). The DataSHIELD copy lacks
  IFAA's phase 1 (the automatic choice of reference taxa): the reference
  taxa must be given.
- The server package is released before the client package.
- ~~Afterwards the repository is renamed to `dsBiomarker`~~ (maintainer, 2026-12-15), and
  the README (badges, install lines) follows. The entry in the DataSHIELD package catalogue is the
  maintainer's.

### After 2.0.0

- **Tests without IFAA installed** (maintainer, 2026-12-15: keep as a note
  for after 2.0.0). The two tests that compare `microbiomeMZILNDS` with
  `IFAA::MZILN` need IFAA installed and are skipped where it isn't (R
  before 4.6, see 1.). Idea: compare with stored results of IFAA instead,
  so the comparison runs everywhere and IFAA can leave `Suggests`. A first
  version (closed pull request #5: the results in an `.rds` file, a script
  that makes them, the tests' data function in a helper file) was declined
  for its layout: **no `data-raw` folder and no `fixtures` folder**
  (maintainer). Where the stored results live instead is to be agreed
  first, and the maintainer wants to go through the idea before anything
  is built: how it works and what follows from it (who refreshes the
  stored results and when, what the tests still prove without IFAA).

### 3. CRAN (a candidate, maintainer 2026-12-14; no date)

In place since 2026-12-14, so they have run many times before a first
submission:

- `release-trigger.yml`: the job `cran-waiting-time` (`cran-wait-check.yml`).
  It passes while the package isn't on CRAN; afterwards a release needs 60
  days since the last submission, or the label `cran-hotfix` on the pull
  request. On `main` it is a required check (repo-governance's
  `protect-main-cran`): keep the job's name.
- `release-publish.yml`: the job `cran` (`cran-submit.yml`) after each
  release, as a dry run: it builds the package and shows what would be
  sent, sends nothing and sets no tag.

Before a real submission:

- ~~**Checked on ubuntu only**~~ (changed 2026-12-15, user: as dsAnalysis
  and dsSupportClient). `r-cmd-check.yml` and the check in
  `release-trigger.yml` now check the way CRAN does: `as-cran: true` on
  ubuntu, macOS and windows, with the released R and R-devel (R-devel
  only weekly, by hand and in the release check; macOS with R-devel left
  out: no binaries there). The older R (`oldrel-1`) is no longer checked.
  macOS only by hand and in the release check (user, 2026-12-15: about
  a quarter of the macOS jobs got no runner from GitHub, which fails the
  run); pull requests into `dev` and the weekly run check ubuntu and
  windows.
- **Licence:** the open question above (IFAA's code is `GPL-2`, this
  package `GPL-3`) must be settled before a submission.
- **`cran-comments.md`** has placeholders for the check results and test
  environments: fill them in from the release check, and check Windows
  with win-builder (`devtools::check_win_devel()`).
- Then `dry-run: false` for the `cran` job in `release-publish.yml`, and
  the maintainer confirms CRAN's email after each submission.
