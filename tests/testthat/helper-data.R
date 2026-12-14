# Also read by data-raw/ifaa_mziln_reference.R, which makes the reference
# results of the IFAA package from the same data.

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
