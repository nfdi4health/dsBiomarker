#'
#' @title Loads a server-side object by its name
#' @description Internal helper of the server-side functions: finds the object
#' a client-side function named, in the environment the server-side function
#' was called from.
#' @details Replaces \code{eval(parse(text = x), envir = parent.frame())}, which
#' evaluates whatever text it is given. Follows \code{.loadServersideObject()}
#' of dsBase 7.0: the object is looked up with \code{get()}; a name of the form
#' \code{"D$column"} is split at the \code{$} and the column taken with
#' \code{[[}. Anything else in the text is never evaluated.
#' @param x a single character string: the name of the object, or
#' \code{"object$column"}
#' @param permitted.classes a character vector of class names. If given, the
#' function stops with a message naming them when the object has none of them.
#' @param env the environment in which the object is looked up. By default the
#' environment the calling server-side function was called from.
#' @return the object, or the column of it
#' @author Florian Schwarz for the German Institute of Human Nutrition
#' @noRd
#'

int.loadServersideObject <- function(x, permitted.classes = NULL, env = parent.frame(2)){

  if(!is.character(x) || length(x) != 1 || is.na(x)){
    stop("The name of the server-side object must be a single character string.", call. = FALSE)
  }

  parts <- strsplit(x, "$", fixed = TRUE)[[1]]

  if(length(parts) < 1 || length(parts) > 2 || any(!nzchar(parts))){
    stop("'", x, "' is not the name of a server-side object ('object' or 'object$column').", call. = FALSE)
  }

  obj <- tryCatch(
    get(parts[1], envir = env),
    error = function(e){
      stop("The server-side object '", parts[1], "' does not exist.", call. = FALSE)
    }
  )

  if(is.null(obj)){
    stop("The server-side object '", parts[1], "' is NULL.", call. = FALSE)
  }

  if(length(parts) == 2){
    obj <- obj[[parts[2]]]
    if(is.null(obj)){
      stop("The column '", parts[2], "' was not found in '", parts[1], "'.", call. = FALSE)
    }
  }

  if(!is.null(permitted.classes) && !inherits(obj, permitted.classes)){
    stop("The server-side object '", x, "' must be of type ",
         paste(permitted.classes, collapse = " or "), ", but is of type ",
         paste(class(obj), collapse = ", "), ".", call. = FALSE)
  }

  return(obj)

}
