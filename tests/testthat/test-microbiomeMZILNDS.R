run_mziln <- function(fun, ...){
  do.call(fun, c(list(...), mziln_defaults), envir = parent.frame())
}

test_that("microbiomeMZILNDS returns one row per taxon and covariate", {

  experiment <- make_experiment(make_microbiome_data(1))

  res <- run_mziln(microbiomeMZILNDS, "experiment", "all", "taxon1", "age,sex")

  expect_s3_class(res, "data.frame")
  expect_named(res, c("Taxa", "RefTaxa", "Covariate", "Estimate", "Std.Error", "CI_lower", "CI_upper",
                      "p.value_unadj", "p.value_adj", "FDR", "Significance", "Adjustment_Method"))
  expect_equal(res$Taxa, rep(paste0("taxon", 2:6), each = 2))
  expect_equal(res$Covariate, rep(c("age", "sex"), 5))
  expect_true(all(res$RefTaxa == "taxon1"))
  expect_equal(res$CI_lower, res$Estimate - 1.96 * res$Std.Error)
  expect_equal(res$CI_upper, res$Estimate + 1.96 * res$Std.Error)
  expect_equal(res$p.value_unadj, 2 * (1 - stats::pnorm(abs(res$Estimate / res$Std.Error))))
  # adjusted per covariate over the taxa
  expect_equal(res$p.value_adj[res$Covariate == "age"], stats::p.adjust(res$p.value_unadj[res$Covariate == "age"], "BY"))
  expect_equal(res$Significance, res$p.value_adj < 0.05)

  # the data was made with reads of the later taxa rising with age relative to taxon1
  expect_true(all(res$Estimate[res$Covariate == "age" & res$Taxa %in% c("taxon4", "taxon5", "taxon6")] > 0))
  expect_true(all(res$Significance[res$Covariate == "age" & res$Taxa %in% c("taxon4", "taxon5", "taxon6")]))

})

test_that("microbiomeMZILNDS returns the estimates of IFAA::MZILN", {
  skip_if_not_installed("IFAA")

  data <- make_microbiome_data(2)
  experiment <- make_experiment(data)

  res <- run_mziln(microbiomeMZILNDS, "experiment", "all", "taxon1,taxon3", "age,sex,bmi")

  experiment_ifaa <- SummarizedExperiment::SummarizedExperiment(
    assays = list(MicrobData = t(data[, paste0("taxon", 1:6)])),
    colData = data[, c("age", "sex", "bmi")])

  expected <- suppressMessages(IFAA::MZILN(experiment_dat = experiment_ifaa,
                                           microbVar = "all",
                                           refTaxa = c("taxon1", "taxon3"),
                                           allCov = c("age", "sex", "bmi"),
                                           sequentialRun = TRUE,
                                           verbose = FALSE))
  expected <- as.data.frame(expected$full_results)

  expect_equal(res$RefTaxa, expected$ref_tax)
  expect_equal(res$Taxa, expected$taxon)
  expect_equal(res$Covariate, expected$cov)
  expect_equal(res$Estimate, expected$estimate)
  expect_equal(res$Std.Error, expected$SE.est)
  expect_equal(res$CI_lower, expected$CI.low)
  expect_equal(res$CI_upper, expected$CI.up)
  expect_equal(res$p.value_unadj, expected$unadj.p.value)
  expect_equal(res$p.value_adj, expected$adj.p.value)
  expect_equal(res$Significance, expected$sig_ind)

})

test_that("microbiomeMZILNDS keeps only the taxa of interest and adjusts over them", {

  experiment <- make_experiment(make_microbiome_data(1))

  all_taxa <- run_mziln(microbiomeMZILNDS, "experiment", "all", "taxon1", "age")
  two_taxa <- run_mziln(microbiomeMZILNDS, "experiment", "taxon2,taxon5", "taxon1", "age")

  expect_equal(two_taxa$Taxa, c("taxon2", "taxon5"))
  # the estimates do not depend on the selection, the adjustment does
  expect_equal(two_taxa$Estimate, all_taxa$Estimate[all_taxa$Taxa %in% c("taxon2", "taxon5")])
  expect_equal(two_taxa$p.value_adj, stats::p.adjust(two_taxa$p.value_unadj, "BY"))

  bonferroni <- do.call(microbiomeMZILNDS, c(list("experiment", "all", "taxon1", "age"),
                                             utils::modifyList(mziln_defaults, list(adjust_method = "bonferroni", fdrRate = 0.01))))

  expect_equal(bonferroni$p.value_adj, pmin(1, bonferroni$p.value_unadj * 5))
  expect_true(all(bonferroni$Adjustment_Method == "bonferroni"))
  expect_true(all(bonferroni$FDR == 0.01))

})

test_that("microbiomeMZILNDS uses all covariates when none is named", {

  experiment <- make_experiment(make_microbiome_data(1))

  res <- run_mziln(microbiomeMZILNDS, "experiment", "taxon2", "taxon1", NULL)

  expect_equal(res$Covariate, c("age", "sex", "bmi"))

})

test_that("the MZILN functions stop when the model is too large for the samples", {

  # 4 parameters per taxon (3 covariates and the intercept), 12 samples: more than a third
  small <- make_experiment(make_microbiome_data(1, n = 12, zero_share = 0))

  expect_error(run_mziln(microbiomeMZILNDS, "small", "all", "taxon1", "age,sex,bmi"),
               "The model has too many parameters for the number of samples (4 parameters per taxon, 12 samples)", fixed = TRUE)

  # the pooled function too: its cross products would give the same estimates
  expect_error(run_mziln(microbiomeMZILNPooledDS, "small", "all", "taxon1", "age,sex,bmi"),
               "The model has too many parameters for the number of samples (4 parameters per taxon, 12 samples)", fixed = TRUE)

  # two parameters per taxon are few enough for 12 samples
  expect_s3_class(run_mziln(microbiomeMZILNDS, "small", "all", "taxon1", "age"), "data.frame")
  expect_type(run_mziln(microbiomeMZILNPooledDS, "small", "all", "taxon1", "age"), "list")

})

test_that("the MZILN functions stop when a taxon has too few non-zero values for the model", {

  data <- make_microbiome_data(1, n = 60)
  # 8 values that are not zero: enough for the general check (3), too few for 3 parameters (9 needed)
  data$taxon3[-(1:8)] <- 0
  sparse <- make_experiment(data)

  expect_error(run_mziln(microbiomeMZILNDS, "sparse", "all", "taxon1", "age,sex"),
               "The following microbiome variables have too few non-zero values for a model with 3 parameters per taxon, leading to a possible risk of disclosure: taxon3.", fixed = TRUE)

  expect_error(run_mziln(microbiomeMZILNPooledDS, "sparse", "all", "taxon1", "age,sex"),
               "The following microbiome variables have too few non-zero values for a model with 3 parameters per taxon, leading to a possible risk of disclosure: taxon3.", fixed = TRUE)

  # with one covariate (2 parameters) 8 values are enough
  expect_s3_class(run_mziln(microbiomeMZILNDS, "sparse", "all", "taxon1", "age"), "data.frame")
  expect_type(run_mziln(microbiomeMZILNPooledDS, "sparse", "all", "taxon1", "age"), "list")

})

test_that("the MZILN functions stop when a value of a binary covariate has too few samples", {

  data <- make_microbiome_data(1, n = 60)
  data$sex <- c(1, 1, rep(0, 58))
  unbalanced <- make_experiment(data)

  expect_error(run_mziln(microbiomeMZILNDS, "unbalanced", "all", "taxon1", "age,sex"),
               "The following binary covariates have a value with fewer samples than the disclosure threshold allows: sex", fixed = TRUE)

  expect_error(run_mziln(microbiomeMZILNPooledDS, "unbalanced", "all", "taxon1", "age,sex"),
               "The following binary covariates have a value with fewer samples than the disclosure threshold allows: sex", fixed = TRUE)

  # not a problem when the covariate is not part of the model
  expect_s3_class(run_mziln(microbiomeMZILNDS, "unbalanced", "all", "taxon1", "age"), "data.frame")
  expect_type(run_mziln(microbiomeMZILNPooledDS, "unbalanced", "all", "taxon1", "age"), "list")

})

test_that("microbiomeMZILNDS refuses what is no SummarizedExperiment object or no taxon of it", {

  experiment <- make_experiment(make_microbiome_data(1))
  not_an_experiment <- make_microbiome_data(1)

  expect_error(run_mziln(microbiomeMZILNDS, "not_there", "all", "taxon1", "age"),
               "The server-side object 'not_there' does not exist.", fixed = TRUE)
  expect_error(run_mziln(microbiomeMZILNDS, "not_an_experiment", "all", "taxon1", "age"),
               "must be of type SummarizedExperiment", fixed = TRUE)
  expect_error(run_mziln(microbiomeMZILNDS, "experiment", "all", "taxon9", "age"),
               "One or more of the specified reference taxa have no sequencing reads", fixed = TRUE)
  expect_error(run_mziln(microbiomeMZILNDS, "experiment", "taxon9", "taxon1", "age"),
               "One or more taxon in microbVar is not available.", fixed = TRUE)
  expect_error(run_mziln(microbiomeMZILNDS, "experiment", "all", "taxon1", "height"),
               "some covariates are not available in the data.", fixed = TRUE)

})

test_that("microbiomeMZILNDS puts the partitions of many taxa together as IFAA::MZILN does", {
  skip_if_not_installed("IFAA")

  # with 140 taxa and two covariates the regression is split into two partitions of taxa
  data <- make_microbiome_data(3, n = 150, n_taxa = 140, zero_share = 0.3)
  taxa <- paste0("taxon", 1:140)
  experiment <- make_experiment(data, covariates = c("age", "sex"))

  pooled <- run_mziln(microbiomeMZILNPooledDS, "experiment", "all", "taxon1", "age,sex")
  expect_length(pooled$analysisResults$estiList$taxon1, 2)

  res <- run_mziln(microbiomeMZILNDS, "experiment", "all", "taxon1", "age,sex")

  experiment_ifaa <- SummarizedExperiment::SummarizedExperiment(
    assays = list(MicrobData = t(data[, taxa])),
    colData = data[, c("age", "sex")])

  expected <- suppressMessages(IFAA::MZILN(experiment_dat = experiment_ifaa,
                                           microbVar = "all",
                                           refTaxa = "taxon1",
                                           allCov = c("age", "sex"),
                                           sequentialRun = TRUE,
                                           verbose = FALSE))
  expected <- as.data.frame(expected$full_results)

  expect_equal(nrow(res), 2 * 139)
  expect_equal(res$Taxa, expected$taxon)
  expect_equal(res$Covariate, expected$cov)
  expect_equal(res$Estimate, expected$estimate)
  expect_equal(res$Std.Error, expected$SE.est)
  expect_equal(res$p.value_adj, expected$adj.p.value)

})
