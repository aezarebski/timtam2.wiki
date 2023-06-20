seqs <- read.FASTA("sample-sequences.fasta")
times <- seqs |> names() |> str_extract("[0-9.]+$") |> as.numeric()
days <- times |> floor()
present_day <- max(days)
curr_day_mask <- days == present_day
present_hours <- (max(times[curr_day_mask]) - present_day) * 24
present_val <-
  list(
    date = as.Date("2023-04-05"),
    day_number = present_day,
    hours = present_hours
  )
time_series <- read.csv("aggregated-occurrences.csv")
time_series$bwd_times <-
  (present_val$day_number + (present_val$hours / 24)) - time_series$time
write.table(x = time_series,
            file = "aggregated-occurrences-new-times.csv",
            sep = ",",
            row.names = FALSE)

sink("disaster-strings.txt")
print("Here are the disaster sizes:\n")
paste(time_series$size, sep = "", collapse = " ")
print("Here are the backward-times of the disasters:\n")
paste(time_series$bwd_times, sep = "", collapse = " ")
print("Here are the history times:\n")
days_pre_present <- 10
check_time <- 9 / 24
print((present_val$day_number + (present_val$hours / 24)) - (present_val$day_number - days_pre_present + check_time))
sink()
