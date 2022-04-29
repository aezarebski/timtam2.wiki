library(ape)
library(purrr)
library(stringr)
library(xml2)

beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}

## We use a template so that the same basic set up is used for both the BDSKY
## and the TimTam analyses.
template_file <- "bdsky-rates-template.xml"
rates_output_file <- "bdsky-rates-with-data.xml"
timtam_output_file <- "timtam-with-data.xml"
input_fasta <- "sample-sequences.fasta"

fasta_seqs <- read.dna(input_fasta, format = "fasta")
taxon_strings <- labels(fasta_seqs)
id_strings <- sprintf("seq_%s", taxon_strings)
trait_value_string <- paste0(
  sprintf(
    "%s=%s",
    taxon_strings,
    str_match(taxon_strings, pattern = "[0-9.]+$")),
  sep = "",
  collapse = ","
)

## Read the template and fill in the values. We use xml2 rather than a
## templating engine because this way we do not need to manage the syntax of the
## XML which can get a bit messy.
rates_beast_xml <- read_xml(template_file)
rates_data_node <- xml_find_first(x = rates_beast_xml, xpath = "//data")

for (ix in seq.int(nrow(fasta_seqs))) {
  tmp_seq_node <- read_xml("<sequence spec=\"Sequence\" totalcount=\"4\" />")
  xml_set_attr(
    x = tmp_seq_node,
    attr = "id",
    value = id_strings[ix]
  )
  xml_set_attr(
    x = tmp_seq_node,
    attr = "taxon",
    value = taxon_strings[ix]
  )
  xml_set_attr(
    x = tmp_seq_node,
    attr = "value",
    value = paste(as.character(fasta_seqs[ix, ]), collapse = ""))
  xml_add_child(.x = rates_data_node, .value = tmp_seq_node)
}

trait_node <- xml_find_first(
  x = rates_beast_xml,
  xpath = "//trait[@id='dateTrait.t:t0-sequences']"
)
xml_set_attr(x = trait_node, attr = "value", value = trait_value_string)

tree_prior_node <- xml_find_first(
  x = rates_beast_xml,
  xpath = "//distribution[@id='treePrior.t:t0-sequences']"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "spec",
  value = "beast.evolution.speciation.BirthDeathSkylineModel"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "birthRate",
  value = "@birthRate.t"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "deathRate",
  value = "@deathRate.t"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "samplingRate",
  value = "@samplingRate.t"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "origin",
  value = "@origin.t"
)

write_xml(rates_beast_xml, rates_output_file)
beautify_xml(rates_output_file)

## The process with the TimTam data is pretty much the same although some of the
## input names are slightly different so these need to be different.

timtam_beast_xml <- read_xml(template_file)
timtam_data_node <- xml_find_first(x = timtam_beast_xml, xpath = "//data")

for (ix in seq.int(nrow(fasta_seqs))) {
  tmp_seq_node <- read_xml("<sequence spec=\"Sequence\" totalcount=\"4\" />")
  xml_set_attr(
    x = tmp_seq_node,
    attr = "id",
    value = id_strings[ix]
  )
  xml_set_attr(
    x = tmp_seq_node,
    attr = "taxon",
    value = taxon_strings[ix]
  )
  xml_set_attr(
    x = tmp_seq_node,
    attr = "value",
    value = paste(as.character(fasta_seqs[ix, ]), collapse = ""))
  xml_add_child(.x = timtam_data_node, .value = tmp_seq_node)
}

trait_node <- xml_find_first(
  x = timtam_beast_xml,
  xpath = "//trait[@id='dateTrait.t:t0-sequences']"
)
xml_set_attr(x = trait_node, attr = "value", value = trait_value_string)

tree_prior_node <- xml_find_first(
  x = timtam_beast_xml,
  xpath = "//distribution[@id='treePrior.t:t0-sequences']"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "spec",
  value = "timtam.TimTam"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "lambda",
  value = "@birthRate.t"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "mu",
  value = "@deathRate.t"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "psi",
  value = "@samplingRate.t"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "originTime",
  value = "@origin.t"
)

write_xml(timtam_beast_xml, timtam_output_file)
beautify_xml(timtam_output_file)
