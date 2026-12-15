
test_that("summarizedExperimentDS builds the object from the two data frames given by name", {

  # Creating differing test data.frames -  preparation
  Sex <- as.factor(c(0,1,1,1,0,0,0,0,0,1,1,1,0,1,0))
  Weight <- c(56,67,65,45,78,87,88,66,65,77,61,49,52,56,54)
  Height <- c(168,176,164,189,201,167,172,184,178,192,174,176,182,183,157)
  Microb1 <- c(0.87,0.83,0.19,0.34,0.56,0.44,0.89,0.87,0.92,0.56,0.22,0.45,0.68,0.91,0.14)
  Microb2 <- c(0.13,0.17,0.81,0.66,0.44,0.56,0.11,0.13,0.08,0.44,0.78,0.55,0.32,0.09,0.86)

  test_df1 <- data.frame(Sex,
                         Weight,
                         Height,
                         Microb1,
                         Microb2)


  microbiomeData <- subset(test_df1, select = c(4,5))
  covariateData <- subset(test_df1, select = c(1,2,3))

  res1 <- summarizedExperimentDS(microbiomeData = "microbiomeData",
                                 covariateData = "covariateData")

  # Actual Test Start

  expect_s4_class(res1, "SummarizedExperiment")
  expect_equal(dim(res1), c(2, 15))
  expect_equal(rownames(res1), c("Microb1", "Microb2"))
  expect_equal(names(SummarizedExperiment::colData(res1)), c("Sex", "Weight", "Height"))
  # the microbiome data is the assay 'MicrobiomeData', one column per sample
  expect_equal(unname(SummarizedExperiment::assays(res1)[["MicrobiomeData"]]["Microb2", ]), Microb2)
  expect_equal(SummarizedExperiment::colData(res1)$Weight, Weight)

})

test_that("summarizedExperimentDS refuses what is no data set", {

  microbiomeData <- data.frame(Microb1 = c(0.87, 0.83, 0.19), Microb2 = c(0.13, 0.17, 0.81))
  covariateData <- data.frame(Weight = c(56, 67, 65))
  not_a_table <- "text"

  expect_error(summarizedExperimentDS(microbiomeData = "not_there", covariateData = "covariateData"),
               "The server-side object 'not_there' does not exist.", fixed = TRUE)
  expect_error(summarizedExperimentDS(microbiomeData = "microbiomeData", covariateData = "not_a_table"),
               "The server-side object 'not_a_table' must be of type data.frame or matrix, but is of type character.", fixed = TRUE)
  # the data sets themselves are not accepted, only their names
  expect_error(summarizedExperimentDS(microbiomeData = microbiomeData, covariateData = covariateData),
               "single character string", fixed = TRUE)

})
