run_mziln <- function(fun, ...){
  do.call(fun, c(list(...), mziln_defaults), envir = parent.frame())
}

# The cross products of the regression for one reference taxon in a pooled result.
cross_products <- function(pooled, refTaxon){
  pooled$analysisResults$estiList[[refTaxon]][[1]][[1]]
}

test_that("microbiomeMZILNPooledDS returns the cross products of the regression per reference taxon", {

  experiment <- make_experiment(make_microbiome_data(1))

  res <- run_mziln(microbiomeMZILNPooledDS, "experiment", "all", "taxon1,taxon2", "age,sex")

  expect_named(res, "analysisResults")
  expect_named(res$analysisResults$estiList, c("taxon1", "taxon2"))
  expect_equal(res$analysisResults$nTaxa, 6)

  products <- cross_products(res, "taxon1")

  # 5 taxa other than the reference taxon, each with an intercept and two covariates
  expect_length(products, 18)
  expect_equal(dim(products[[1]]), c(15, 15))
  expect_equal(dim(products[[2]]), c(15, 1))
  expect_true(Matrix::isSymmetric(products[[1]]))
  expect_equal(products[[4]], 15)
  expect_equal(products[[9]], "taxon1")
  expect_equal(products[[10]], c("age", "sex"))

})

test_that("the summed cross products of two studies give the estimates of the combined data", {

  study1 <- make_microbiome_data(1, n = 120)
  study2 <- make_microbiome_data(2, n = 90)

  experiment1 <- make_experiment(study1)
  experiment2 <- make_experiment(study2)
  experiment_both <- make_experiment(rbind(study1, study2))

  products1 <- cross_products(run_mziln(microbiomeMZILNPooledDS, "experiment1", "all", "taxon1", "age,sex"), "taxon1")
  products2 <- cross_products(run_mziln(microbiomeMZILNPooledDS, "experiment2", "all", "taxon1", "age,sex"), "taxon1")

  # what the client-side function does with the results of the studies
  XTX <- products1[[1]] + products2[[1]]
  Xy <- products1[[2]] + products2[[2]]
  pooled_coefficients <- as.vector(Matrix::solve(XTX, Xy))

  # per taxon: intercept, age, sex
  pooled_age <- pooled_coefficients[seq(2, 15, by = 3)]
  pooled_sex <- pooled_coefficients[seq(3, 15, by = 3)]

  combined <- run_mziln(microbiomeMZILNDS, "experiment_both", "all", "taxon1", "age,sex")

  expect_equal(pooled_age, combined$Estimate[combined$Covariate == "age"])
  expect_equal(pooled_sex, combined$Estimate[combined$Covariate == "sex"])

})

test_that("the analysis functions leave no worker processes behind", {

  experiment <- make_experiment(make_microbiome_data(1))

  connections_before <- nrow(showConnections())

  run_mziln(microbiomeMZILNPooledDS, "experiment", "all", "taxon1", "age")
  run_mziln(microbiomeMZILNDS, "experiment", "all", "taxon1", "age")
  microbiomeIFAAPooledDS("experiment", "all", "age", "sex", NULL, TRUE, FALSE, "taxon1", "BY", 0.05, NULL, FALSE, 0, FALSE)

  expect_equal(nrow(showConnections()), connections_before)

})
