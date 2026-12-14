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

# microbiomeIFAAPooledDS with the arguments the client passes by default
run_ifaa <- function(SumExp, testCov, ctrlCov, refTaxa = "taxon1"){
  do.call(microbiomeIFAAPooledDS,
          list(SumExp, "all", testCov, ctrlCov, NULL, TRUE, FALSE, refTaxa, "BY", 0.05, NULL, FALSE, 0, FALSE),
          envir = parent.frame())
}

test_that("microbiomeIFAAPooledDS stops when the model is too large for the samples", {

  # 4 parameters per taxon (a covariate of interest, two to adjust for and the intercept), 12 samples
  small <- make_experiment(make_microbiome_data(1, n = 12, zero_share = 0))

  expect_error(run_ifaa("small", "age", "sex,bmi"),
               "The model has too many parameters for the number of samples (4 parameters per taxon, 12 samples)", fixed = TRUE)

  # the covariates that are adjusted for count as well as those of interest
  expect_error(run_ifaa("small", "age,sex,bmi", NULL),
               "The model has too many parameters for the number of samples (4 parameters per taxon, 12 samples)", fixed = TRUE)

  expect_type(run_ifaa("small", "age", NULL), "list")

})

test_that("microbiomeIFAAPooledDS stops when a taxon has too few non-zero values for the model", {

  data <- make_microbiome_data(1, n = 60)
  # 8 values that are not zero: enough for the general check (3), too few for 3 parameters (9 needed)
  data$taxon3[-(1:8)] <- 0
  sparse <- make_experiment(data)

  expect_error(run_ifaa("sparse", "age", "sex"),
               "The following microbiome variables have too few non-zero values for a model with 3 parameters per taxon, leading to a possible risk of disclosure: taxon3.", fixed = TRUE)

  expect_type(run_ifaa("sparse", "age", NULL), "list")

})

test_that("microbiomeIFAAPooledDS stops when a value of a binary covariate has too few samples", {

  data <- make_microbiome_data(1, n = 60)
  data$sex <- c(1, 1, rep(0, 58))
  unbalanced <- make_experiment(data)

  # as a covariate of interest and as one that is adjusted for
  expect_error(run_ifaa("unbalanced", "sex", "age"),
               "The following binary covariates have a value with fewer samples than the disclosure threshold allows: sex", fixed = TRUE)
  expect_error(run_ifaa("unbalanced", "age", "sex"),
               "The following binary covariates have a value with fewer samples than the disclosure threshold allows: sex", fixed = TRUE)

})
