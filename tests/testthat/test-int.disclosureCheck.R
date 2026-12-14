test_that("int.disclosureCheck passes data with enough usable values", {

  experiment <- make_experiment(make_microbiome_data(1))

  expect_null(int.disclosureCheck(experiment))

})

test_that("int.disclosureCheck names taxa with too few non-zero values and covariates with too few values", {

  data <- make_microbiome_data(1, n = 30)

  # two values that are not zero: fewer than nfilter.tab (3)
  data$taxon2 <- c(5, 8, rep(0, 28))
  # a missing value counts as zero
  data$taxon4 <- c(5, 8, NA, rep(0, 27))
  # two values that are not missing
  data$bmi <- c(22.5, 31, rep(NA, 28))

  experiment <- make_experiment(data)

  expect_error(int.disclosureCheck(experiment),
               "Not all variables of interest pass the disclosure check: taxon2, taxon4, bmi", fixed = TRUE)

  # exactly nfilter.tab values pass
  data$taxon2 <- c(5, 8, 3, rep(0, 27))
  data$taxon4 <- c(5, 8, 3, rep(0, 27))
  data$bmi <- c(22.5, 31, 26, rep(NA, 27))

  expect_null(int.disclosureCheck(make_experiment(data)))

})

test_that("the analysis functions stop on the disclosure check", {

  data <- make_microbiome_data(1, n = 30)
  data$taxon2 <- c(5, 8, rep(0, 28))
  experiment <- make_experiment(data)

  expected <- "Not all variables of interest pass the disclosure check: taxon2"

  expect_error(do.call(microbiomeMZILNDS, c(list("experiment", "all", "taxon1", "age"), mziln_defaults)), expected, fixed = TRUE)
  expect_error(do.call(microbiomeMZILNPooledDS, c(list("experiment", "all", "taxon1", "age"), mziln_defaults)), expected, fixed = TRUE)
  expect_error(microbiomeIFAAPooledDS("experiment", "all", "age", NULL, NULL, TRUE, FALSE, "taxon1", "BY", 0.05, NULL, FALSE, 0, FALSE),
               expected, fixed = TRUE)

})
