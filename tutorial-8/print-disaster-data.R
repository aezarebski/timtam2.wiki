library(ape)
library(stringr)
library(magrittr)

time_series_csv <- "aggregated-occurrences.csv"
input_fasta <- "sample-sequences.fasta"

fasta_seqs <- read.dna(input_fasta, format = "fasta")
taxon_strings <- labels(fasta_seqs)
last_sample_time <- taxon_strings %>%
  str_match(pattern = "[0-9.]+$") %>%
  as.numeric() %>%
  max()

agg_occ_df <- read.csv(time_series_csv)
disaster_times <- str_flatten(
  string = last_sample_time - agg_occ_df$time,
  collapse = " "
)
disaster_sizes <- str_flatten(
  string = agg_occ_df$size,
  collapse = " "
)

print("Here are the DISASTER TIMES")
print(disaster_times)
print("Here are the DISASTER SIZES")
print(disaster_sizes)
