# The disclosure settings the server-side functions read, as a DataSHIELD
# server provides them.
withr::local_options(list(nfilter.tab = 3, nfilter.glm = 0.33), .local_envir = testthat::teardown_env())

# Made-up microbiome data: reads of `n_taxa` taxa, of which a share is zero,
# and three covariates. The reads depend on age and, for every second taxon,
# on sex.
make_microbiome_data <- function(seed, n = 150, n_taxa = 6, zero_share = 0.2){
  set.seed(seed)
  age <- round(stats::rnorm(n, 50, 10))
  sex <- stats::rbinom(n, 1, 0.5)
  bmi <- round(stats::rnorm(n, 26, 4), 1)
  taxa <- sapply(seq_len(n_taxa), function(k){
    counts <- round(exp(stats::rnorm(n, 4 + 0.02 * k * (age - 50) + 0.3 * (k %% 2) * sex, 1)))
    counts[stats::runif(n) < zero_share] <- 0
    counts
  })
  colnames(taxa) <- paste0("taxon", seq_len(n_taxa))
  data.frame(taxa, age = age, sex = sex, bmi = bmi)
}

# The SummarizedExperiment object of such data, as summarizedExperimentDS builds it.
make_experiment <- function(data, covariates = c("age", "sex", "bmi")){
  microbiomeData <- data[, grep("^taxon", colnames(data)), drop = FALSE]
  covariateData <- data[, covariates, drop = FALSE]
  summarizedExperimentDS(microbiomeData = "microbiomeData", covariateData = "covariateData")
}

# The arguments ds.microbiomeMZILN passes on by default.
mziln_defaults <- list(sampleIDname = NULL, adjust_method = "BY", fdrRate = 0.05, paraJobs = NULL,
                       taxDropThresh = 0, standardize = FALSE, verbose = FALSE)
