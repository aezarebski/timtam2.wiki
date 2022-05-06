library(ape)
library(purrr)
library(stringr)
library(xml2)

beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}

## Look up the true death rate because we assume that this is available via
## other means and we need to provide this to avoid an identifiability issue.
master_xml <- "simulation.xml"
true_death_rate_string <- master_xml |>
  read_xml() |>
  xml_find_first(xpath = "//reaction[@reactionName='death']") |>
  xml_attr("rate")
true_occ_rate_string <- master_xml |>
  read_xml() |>
  xml_find_first(xpath = "//reaction[@reactionName='occurrence']") |>
  xml_attr("rate")

time_series_csv <- "tutorial-2-aggregated-occurrences.csv"
## We use a template so that the same basic set up is used for both the BDSKY
## and the TimTam analyses.
template_file <- "timtam-template.xml"
output_xml <- "timtam-analysis.xml"
input_fasta <- "tutorial-2-sample-sequences.fasta"

fasta_seqs <- read.dna(input_fasta, format = "fasta")
taxon_strings <- labels(fasta_seqs)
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
last_sample_time <- taxon_strings |>
  str_match(pattern = "[0-9.]+$") |>
  as.numeric() |>
  max()

## Read the template and fill in the values. We use xml2 rather than a
## templating engine because this way we do not need to manage the syntax of the
## XML which can get a bit messy. The occurrence data is included as disasters.
beast_xml <- read_xml(template_file)
data_node <- xml_find_first(x = beast_xml, xpath = "//data")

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
  xml_add_child(.x = data_node, .value = tmp_seq_node)
}

trait_node <- xml_find_first(
  x = beast_xml,
  xpath = "//trait[@id='dateTrait.t:t0-sequences']"
)
xml_set_attr(x = trait_node, attr = "value", value = trait_value_string)

agg_occ_df <- read.csv(time_series_csv)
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
  xpath = "//distribution[@id='treePrior.t:t0-sequences']"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "nu",
  value = "@nuProb.t"
)
xml_set_attr(
  x = tree_prior_node,
  attr = "disasterTimes",
  value = disaster_times
)
xml_set_attr(
  x = tree_prior_node,
  attr = "disasterSizes",
  value = disaster_sizes
)

write_xml(beast_xml, output_xml)
beautify_xml(output_xml)
