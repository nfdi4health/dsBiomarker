test_that("microbiomeIFAAPooledDS returns the cross products of the regression per reference taxon", {

  experiment <- make_experiment(make_microbiome_data(1))

  res <- microbiomeIFAAPooledDS(SumExp = "experiment", microbVar_ds = "all", testCov_ds = "age", ctrlCov_ds = "sex,bmi",
                                sampleIDname = NULL, testMany = TRUE, ctrlMany = FALSE, refTaxa_ds = "taxon1,taxon4",
                                adjust_method = "BY", fdrRate = 0.05, paraJobs = NULL, standardize = FALSE,
                                taxDropThresh = 0, verbose = FALSE)

  expect_named(res, "analysisResults")
  expect_named(res$analysisResults$estiList, c("taxon1", "taxon4"))
  expect_equal(res$analysisResults$nTaxa, 6)

  products <- res$analysisResults$estiList[["taxon4"]][[1]][[1]]

  # 5 taxa other than the reference taxon, each with an intercept and three covariates
  expect_length(products, 18)
  expect_equal(dim(products[[1]]), c(20, 20))
  expect_true(Matrix::isSymmetric(products[[1]]))
  expect_equal(products[[9]], "taxon4")
  # only the covariate of interest is reported, the others are adjusted for
  expect_equal(products[[10]], "age")

})

test_that("microbiomeIFAAPooledDS refuses what is no SummarizedExperiment object or no taxon of it", {

  experiment <- make_experiment(make_microbiome_data(1))
  not_an_experiment <- make_microbiome_data(1)

  expect_error(microbiomeIFAAPooledDS("not_there", "all", "age", "sex", NULL, TRUE, FALSE, "taxon1", "BY", 0.05, NULL, FALSE, 0, FALSE),
               "The server-side object 'not_there' does not exist.", fixed = TRUE)
  expect_error(microbiomeIFAAPooledDS("not_an_experiment", "all", "age", "sex", NULL, TRUE, FALSE, "taxon1", "BY", 0.05, NULL, FALSE, 0, FALSE),
               "must be of type SummarizedExperiment", fixed = TRUE)
  expect_error(microbiomeIFAAPooledDS("experiment", "taxon9", "age", "sex", NULL, TRUE, FALSE, "taxon1", "BY", 0.05, NULL, FALSE, 0, FALSE),
               "One or more taxon in microbVar is not available.", fixed = TRUE)

})
