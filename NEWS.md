## [2.0.0](https://github.com/nfdi4health/dsIntestinalMicrobiomics/compare/1.0.1...2.0.0) (2026-12-15)

### ⚠ BREAKING CHANGES

* the package is renamed from dsIntestinalMicrobiomics to dsBiomarker. Server administrators install it under the new name; the function names (summarizedExperimentDS, microbiomeMZILNPooledDS, microbiomeIFAAPooledDS) are unchanged. Also changed since 1.0.1: microbiomeMZILNDS is new (the estimates of one study, for ds.microbiomeMZILN(type = "split")); all analysis functions stop when the model is too large for a study's data (parameters per taxon above the share nfilter.glm of the samples, or a value of a binary covariate with fewer samples than nfilter.tab), so pooled analyses with too many covariates for a study no longer run; every object a function receives by name is looked up instead of being run as code; the pinned version of DescTools is gone.

### Features

* MZILN per study, objects looked up by name and a green check ([e0a78d7](https://github.com/nfdi4health/dsIntestinalMicrobiomics/commit/e0a78d7c6d647ff5b07e1288c4b84752f3e50d72))
* rename the package to dsBiomarker ([b36a002](https://github.com/nfdi4health/dsIntestinalMicrobiomics/commit/b36a00204957e2173cabf04d23f7058ab05a29b7))

### Bug Fixes

* check the model size in the pooled functions too ([5db0388](https://github.com/nfdi4health/dsIntestinalMicrobiomics/commit/5db0388e3e2a109ff8e777543844f4358d7f890c))
