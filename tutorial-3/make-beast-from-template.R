library(ape)
suppressPackageStartupMessages(library(purrr))
library(stringr)
library(xml2)
set.seed(1)

## _____________________________________________________________________________

#' Find the first matching node and return the named attribute
#'
#' @param x the XML document
#' @param xp the xpath
#' @param the attribute
#' @param as_numeric boolean for casting to numeric (default is FALSE)
#'
xml_find_attr <- function(x, xp, attr, as_numeric=FALSE) {
  a <- xml_attr(xml_find_first(x, xpath = xp), attr)
  if (!as_numeric) {
    a
  } else {
    as.numeric(a)
  }
}

#' Find the first matching node and set the named attribute
#'
#' @param x the XML document
#' @param xp the xpath
#' @param attr the attribute
#' @param v the value for the attribute
#'
xml_find_set_attr <- function(x, xp, attr, v) {
  n <- xml_find_first(x, xpath = xp)
  xml_set_attr(n, attr, v)
}

#' Find the first matching node and set the text to the given value
#'
#' @param x the XML document
#' @param xp the xpath
#' @param t the text to use
#'
xml_find_set_text <- function(x, xp, t) {
  n <- xml_find_first(x, xpath = xp)
  xml_set_text(n, value = t)
}

#' Format an XML file in place using js-beautify
#'
#' @param x is the filepath
#'
beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}

## _____________________________________________________________________________

## All the configuration is stored in \code{config.xml} but this is more
## convenient.
config <- read_xml("config.xml")
input_files <- list(
  master_config = xml_find_attr(config, "//files/epidemic", "masterXml"),
  time_series = xml_find_attr(config, "//files/epidemic", "timeSeries"),
  sequences = xml_find_attr(config, "//files/genetic", "sequences"),
  template = xml_find_attr(config, "//files", "timtamTemplate")
)
output_files <- list(
  beast_config = xml_find_attr(config, "//files", "timtamXml")
)

## _____________________________________________________________________________

master_node <- read_xml(input_files$master_config)

seqs <- read.dna(input_files$sequences, format = "fasta")
taxon_strings <- labels(seqs)
id_strings <- sprintf("seq_%s", taxon_strings)
trait_value_string <- paste0(
  sprintf(
    "%s=%s",
    taxon_strings,
    str_match(taxon_strings, pattern = "[0-9.]+$")
  ),
  sep = "",
  collapse = ","
)

## Extract the time of the last sequence because this acts as our zero. This is
## useful to have when we are looking at occurrence and scheduled observations.
## We can also use the time of the last sample as the origin time.
last_sample_time <- taxon_strings |>
  str_match(pattern = "[0-9.]+$") |>
  as.numeric() |>
  max()

## Read the template and fill in the values. We use xml2 rather than a
## templating engine because this way we do not need to manage the syntax of the
## XML which can get a bit messy. The occurrence data is included as disasters.
beast_xml <- read_xml(input_files$template)
data_node <- xml_find_first(x = beast_xml, xpath = "//data")

for (ix in seq_len(nrow(seqs))) {
  tmp_node <- read_xml("<sequence spec=\"Sequence\" totalcount=\"4\" />")
  xml_set_attrs(
    x = tmp_node,
    value = c(
      "id" = id_strings[ix],
      "taxon" = taxon_strings[ix],
      "value" = paste(as.character(seqs[ix, ]), collapse = "")
    )
  )
  xml_add_child(.x = data_node, .value = tmp_node)
  rm(tmp_node)
}
rm(ix)

trait_node <- xml_find_first(x = beast_xml, xpath = "//trait")
xml_set_attr(x = trait_node, attr = "value", value = trait_value_string)

agg_occ_df <- read.csv(input_files$time_series)
disaster_times <- str_flatten(
  string = last_sample_time - agg_occ_df$time,
  collapse = " "
)
disaster_sizes <- str_flatten(
  string = agg_occ_df$size,
  collapse = " "
)

tree_prior_node <- xml_find_first(
  x = beast_xml,
  xpath = "//distribution[@id='treePrior.t:sequences']"
)
xml_set_attr(tree_prior_node, "disasterTimes", disaster_times)
xml_set_attr(tree_prior_node, "disasterSizes", disaster_sizes)

xml_find_set_text(
  beast_xml,
  "//parameter[@id='clockRate.c:sequences']",
  xml_find_attr(config, "//parameters/genetic", "substitutionRate")
)

change_times_string <- xml_find_attr(
  config,
  "//parameters/inference/lambda",
  "changeTimes"
)
xml_find_set_text(
  beast_xml,
  "//parameter[@name='lambdaChangeTimes']",
  change_times_string
)
xml_find_set_attr(
  beast_xml,
  "//parameter[@id='birthRate.t']",
  "dimension",
  as.character(
    length(str_split(change_times_string, pattern = " ", simplify = TRUE)) + 1
  )
)
xml_find_set_text(
  beast_xml,
  "//parameter[@id='birthRate.t']",
  xml_find_attr(config, "//parameters/inference/lambda", "initValue")
)

xml_find_set_text(
  beast_xml,
  "//parameter[@id='samplingRate.t']",
  xml_find_attr(config, "//parameters/epidemic/rate", "sampling")
)
xml_find_set_text(
  beast_xml,
  "//parameter[@id='nuProb.t']",
  xml_find_attr(config, "//parameters/epidemic/rate", "occurrence")
)
xml_find_set_text(
  beast_xml,
  "//parameter[@name='mu']",
  xml_find_attr(config, "//parameters/epidemic/rate", "recovery")
)
xml_find_set_text(
  beast_xml,
  "//parameter[@name='originTime']",
  as.character(last_sample_time)
)

## Set the root height to be ever so slightly after the origin because computing
## a more plausible value is tricky.
xml_find_set_attr(
  beast_xml,
  "//init[@id='RandomTree.t:sequences']",
  "rootHeight",
  as.character(last_sample_time - 1e-3)
)

write_xml(beast_xml, output_files$beast_config)
beautify_xml(output_files$beast_config)
