# The disclosure settings the server-side functions read, as a DataSHIELD
# server provides them.
withr::local_options(list(nfilter.tab = 3, nfilter.glm = 0.33), .local_envir = testthat::teardown_env())

# The SummarizedExperiment object of such data, as summarizedExperimentDS builds it.
make_experiment <- function(data, covariates = c("age", "sex", "bmi")){
  microbiomeData <- data[, grep("^taxon", colnames(data)), drop = FALSE]
  covariateData <- data[, covariates, drop = FALSE]
  summarizedExperimentDS(microbiomeData = "microbiomeData", covariateData = "covariateData")
}

# The arguments ds.microbiomeMZILN passes on by default.
mziln_defaults <- list(sampleIDname = NULL, adjust_method = "BY", fdrRate = 0.05, paraJobs = NULL,
                       taxDropThresh = 0, standardize = FALSE, verbose = FALSE)
