
#' Format an XML file in place using js-beautify
#'
#' @param x is the filepath
#'
beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}


#' Turn a numeric vector into a space separated string of values.
numeric_as_ssv <- function(xs) {
  if (is.numeric(xs)) {
    stringr::str_flatten(
               string = as.character(xs),
               collapse = " "
             )
  } else {
    stop("non-numeric value given to numeric_as_ssv.")
  }
}


run_beast <- function(beast_xml, ...) {
  exe <- "./lib/beast/bin/beast"
  args <- c(..., beast_xml)
  processx::run(command = exe, args = args)
}


run_beast_xml <- function(beast_xml, log_file, ...) {
  run_beast(beast_xml, ...)
  read.table(log_file, header = TRUE)
}
