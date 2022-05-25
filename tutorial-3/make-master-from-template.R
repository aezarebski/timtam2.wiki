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

sim_duration <- xml_find_attr(config, "//parameters/epidemic", "duration")
sim_seed <- as.numeric(as_list(config)$properties$seed)
rate <- list(
  lambda = xml_find_attr(config, "//epidemic/rate", "infection"),
  mu = xml_find_attr(config, "//epidemic/rate", "recovery"),
  psi = xml_find_attr(config, "//epidemic/rate", "sampling"),
  omega = xml_find_attr(config, "//epidemic/rate", "occurrence")
)
pop_size <- xml_find_attr(config, "//parameters/epidemic", "populationSize")
sus_pop_size <- as.character(as.numeric(pop_size) - 1)
nexus_output <- xml_find_attr(config, "//files/epidemic", "nexusOutput")
json_output <- xml_find_attr(config, "//files/epidemic", "jsonOutput")
master_template <- xml_find_attr(config, "//files/epidemic", "masterTemplate")
master_output <- xml_find_attr(config, "//files/epidemic", "masterXml")

## _____________________________________________________________________________

master_node <- read_xml(master_template)

xml_find_set_attr(master_node, "//run", "simulationTime", sim_duration)
xml_find_set_attr(master_node, "//run", "seed", as.character(sim_seed))
xml_find_set_attr(master_node, "//reaction[@reactionName='Infection']", "rate", rate$lambda)
xml_find_set_attr(master_node, "//reaction[@reactionName='Recovery']", "rate", rate$mu)
xml_find_set_attr(master_node, "//reaction[@reactionName='Sampling']", "rate", rate$psi)
xml_find_set_attr(master_node, "//reaction[@reactionName='Occurrence']", "rate", rate$omega)
xml_find_set_attr(master_node, "//initialState/populationSize", "size", sus_pop_size)
xml_find_set_attr(master_node, "//output[@spec='NexusOutput']", "fileName", nexus_output)
xml_find_set_attr(master_node, "//output[@spec='JsonOutput']", "fileName", json_output)

write_xml(master_node, master_output)
beautify_xml(master_output)
