library(ape)
library(purrr)
library(stringr)
library(xml2)

beautify_xml <- function(x) {
  system2(command = "html-beautify", args = c("-f", x, "-r"))
}

## Look up the true death rate because we assume that this is available via
## other means and we need to provide this to avoid an identifiability issue.
master_xml <- "birth-death-sampling.xml"
true_death_rate_string <- master_xml |>
  read_xml() |>
  xml_find_first(xpath = "//reaction[@reactionName='death']") |>
  xml_attr("rate")
true_occ_rate <- master_xml |>
  read_xml() |>
  xml_find_first(xpath = "//reaction[@reactionName='occurrence']") |>
  xml_attr("rate") |>
  as.numeric()
bdsky_death_rate_string <-
  as.character(true_occ_rate + as.numeric(true_death_rate_string))

time_series_csv <- "aggregated-occurrences.csv"
## We use a template so that the same basic set up is used for both the BDSKY
## and the TimTam analyses.
template_file <- "bdsky-rates-template.xml"
rates_output_file <- "bdsky-rates-with-data.xml"
timtam_output_file <- "timtam-with-data.xml"
timtam_with_ts_output_file <- "timtam-with-data-and-time-series.xml"
input_fasta <- "sample-sequences.fasta"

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
  value = bdsky_death_rate_string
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
  value = true_death_rate_string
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

## And then we will make another instance of this but with the occurrence data
## included as disasters. This is a little bit more involved because it requires
## adding a few nodes to the graph.

agg_occ_df <- read.csv(time_series_csv)
disaster_times <- str_flatten(
  string = last_sample_time - agg_occ_df$time,
  collapse = " "
)
disaster_sizes <- str_flatten(
  string = agg_occ_df$size,
  collapse = " "
)


nu_param_xml <- "<parameter id=\"nuProb.t\" spec=\"parameter.RealParameter\" lower=\"0.0\" upper=\"1.0\" name=\"stateNode\">0.75</parameter>"
nu_log_xml <- "<log idref=\"nuProb.t\" />"
nu_scalar_xml <- "<operator id=\"nuScalar.t:t0-sequences\" spec=\"ScaleOperator\" scaleFactor=\"0.9\" parameter=\"@nuProb.t\" weight=\"1.0\" />"
nu_walk_xml <- "<operator id=\"nuWalk.t:t0-sequences\" spec=\"RealRandomWalkOperator\" windowSize=\"0.01\" parameter=\"@nuProb.t\" weight=\"1.0\" />"
prev_log_xml <- "<log id=\"TimTamLogger.t:sequences\" spec=\"timtam.TimTamLogger\" timtam=\"@treePrior.t:t0-sequences\" />"

state_node <- xml_find_first(
  x = timtam_beast_xml,
  xpath = "//state[@id='state']"
)
nu_param_node <- read_xml(nu_param_xml)
xml_add_child(state_node, nu_param_node)

tree_prior_node <- xml_find_first(
  x = timtam_beast_xml,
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

logger_node <- xml_find_first(
  timtam_beast_xml,
  xpath = "//logger[@id='tracelog']"
)
nu_scalar_node <- read_xml(nu_scalar_xml)
nu_walk_node <- read_xml(nu_walk_xml)
xml_add_sibling(logger_node, nu_scalar_node, .where = "before")
xml_add_sibling(logger_node, nu_walk_node, .where = "before")

logger_node <- xml_find_first(
  x = timtam_beast_xml,
  xpath = "//logger[@id='tracelog']"
)
nu_log_node <- read_xml(nu_log_xml)
xml_add_child(logger_node, nu_log_node)
prev_log_node <- read_xml(prev_log_xml)
xml_add_child(logger_node, prev_log_node)

write_xml(timtam_beast_xml, timtam_with_ts_output_file)
beautify_xml(timtam_with_ts_output_file)
