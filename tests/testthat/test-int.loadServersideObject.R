# A stand-in for a server-side function: the helper looks the object up in the
# environment this function is called from, as it does on a DataSHIELD server.
load_like_a_server_function <- function(x, ...){
  int.loadServersideObject(x, ...)
}

test_that("an object is found by its name", {

  D <- data.frame(a = 1:3, b = c(2.5, 3.5, 4.5))

  expect_identical(load_like_a_server_function("D"), D)
  expect_identical(load_like_a_server_function("D$b"), c(2.5, 3.5, 4.5))

})

test_that("anything but a name is refused", {

  D <- data.frame(a = 1:3)

  expect_error(load_like_a_server_function(D), "single character string", fixed = TRUE)
  expect_error(load_like_a_server_function(c("D", "D")), "single character string", fixed = TRUE)
  expect_error(load_like_a_server_function(NA_character_), "single character string", fixed = TRUE)
  expect_error(load_like_a_server_function(""), "is not the name of a server-side object", fixed = TRUE)
  expect_error(load_like_a_server_function("D$a$b"), "is not the name of a server-side object", fixed = TRUE)

})

test_that("missing objects and columns give a clear error", {

  D <- data.frame(a = 1:3)

  expect_error(load_like_a_server_function("not_there"), "The server-side object 'not_there' does not exist.", fixed = TRUE)
  expect_error(load_like_a_server_function("D$not_there"), "The column 'not_there' was not found in 'D'.", fixed = TRUE)

})

test_that("text is looked up, never evaluated", {

  touched <- FALSE

  expect_error(load_like_a_server_function("touched <- TRUE"), "does not exist", fixed = TRUE)
  expect_error(load_like_a_server_function("stop('evaluated')"), "does not exist", fixed = TRUE)
  expect_false(touched)

})

test_that("the class of the object is checked when classes are given", {

  D <- data.frame(a = 1:3)
  M <- matrix(1:4, nrow = 2)

  expect_identical(load_like_a_server_function("D", permitted.classes = c("data.frame", "matrix")), D)
  expect_identical(load_like_a_server_function("M", permitted.classes = c("data.frame", "matrix")), M)
  expect_error(load_like_a_server_function("D$a", permitted.classes = c("data.frame", "matrix")),
               "The server-side object 'D$a' must be of type data.frame or matrix, but is of type integer.", fixed = TRUE)

})
