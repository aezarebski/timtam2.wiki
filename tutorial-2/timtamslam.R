#'
#' Timtam Slam
#' ===========
#'
#' This script provides some functions that assist with setting up a
#' timtam analysis.
#'
#' Author: Alexander E. Zarebski
#'
#' Date Created: 2023-05-31
#'
#' Copyright (c) Alexander E. Zarebski, 2023
#' Email: aezarebski@gmail.com
#'
#' Provides
#' --------
#'
#' - read_fasta
#' - write_fasta
#' - rename_dates_to_times_a
#' - get_present
#' - rename_time_series
#' - plot_dates
#' - plot_times
#'
#' Details
#' -------
#'
#' Method A for distributing time puts them uniformly across the 24
#' hour period (excluding midnight) and ensures that there is not
#' point at midday either (by adding a ghost sequence if there are an
#' odd number).
#'
#' Dependencies
#' ------------
#'
#' - `ape` for reading and writing FASTA
#'
#' Examples
#' --------
#'
#' > x <- read_fasta("input.fasta")
#' > plot_dates(x)
#' > y <- rename_dates_to_times_a(x)
#' > plot_times(y)
#' > write_fasta(y, "output.fasta")
#'

YYYY_MM_DD_REGEX <- "[0-9]{4}-[0-9]{2}-[0-9]{2}"
TIMES_REGEX <- "[0-9]+\\.[0-9]*"

#' Extract the dates from the names of sequences in a DNAbin object
#'
#' @param seqs A DNAbin object
#'
extract_dates <- function(seqs) {
  stopifnot(class(seqs) == "DNAbin")
  strs <- names(seqs)
  r_obj <- regexpr(YYYY_MM_DD_REGEX, strs)
  return(regmatches(strs, r_obj))
}

#' Extract the times from the names of sequences in a DNAbin object
#'
#' @param seqs A DNAbin object
#'
extract_times <- function(seqs) {
  stopifnot(class(seqs) == "DNAbin")
  strs <- names(seqs)
  r_obj <- regexpr(TIMES_REGEX, strs)
  return(regmatches(strs, r_obj))
}

#' Compute the forward times within a day to assign with sequences
#' under method A.
#'
#' @param num The number of sequences to assign times to
#'
day_times_a <- function(num) {
  method_a <- function(n, h, t) {
    tail(head(seq(from = 0, to = 1, length = n), h), t)
  }
  if (num %% 2 == 0) {
    return(method_a(num + 2, -1, -1))
  } else {
    return(method_a(num + 3, -2, -1))
  }
}

#' Compute the forward times within a day to be assigned to the
#' sequences.
#'
#' @param all_date_strs A character of sampling dates in the format
#'   "YYYY-MM-DD"
#'
fwd_day_times_a <- function(all_date_strs) {
  all_date_Date <- as.Date(all_date_strs)
  date_counts <- table(all_date_strs)
  ds_Date <- as.Date(names(date_counts))
  max_Date <- max(ds_Date)

  tmp <- round(all_date_Date - max_Date)
  tmp <- as.numeric(tmp - min(tmp))
  for (ix in seq_along(ds_Date)) {
    mask <- all_date_strs == ds_Date[ix]
    tmp[mask] <- tmp[mask] + rev(day_times_a(date_counts[ix]))
  }
  return(tmp)
}

#' Read a FASTA file into a DNAbin object.
#'
#' @param fasta_file The path to the FASTA file
#' @param ... Additional arguments to pass to `ape::read.FASTA`
#'
read_fasta <- function(fasta_file, ...) {
  ape::read.FASTA(fasta_file, ...)
}

#' Write a DNAbin object to a FASTA file.
#'
#' @param seqs A DNAbin object
#' @param fasta_file The path to the FASTA file
#' @param ... Additional arguments to pass to `ape::write.FASTA`
#'
write_fasta <- function(seqs, fasta_file, ...) {
  ape::write.FASTA(seqs, fasta_file, ...)
}

#' Return a new DNAbin object with the sequences relabelled with times
#' instead of dates using method A.
#'
#' @param seqs A DNAbin object
#'
#' @details This uses a uniform distribution of the sequences across a
#'   day such that midday and midnight are kept free.
#'
rename_dates_to_times_a <- function(seqs) {
  stopifnot(class(seqs) == "DNAbin")
  all_date_strs <- extract_dates(seqs)
  new_times <- fwd_day_times_a(all_date_strs)
  original_names <- names(seqs)
  new_names <- paste(
    gsub(pattern = YYYY_MM_DD_REGEX,
         replacement = "",
         x = original_names),
    format(new_times, digits = 6),
    sep = ""
  )
  names(seqs) <- new_names
  return(seqs)
}

#' Plot the number of sequences sampled on each date.
#'
#' @param seqs A DNAbin object
#' @param ... Additional arguments to pass to `plot`
#'
plot_dates <- function(seqs, ...) {
  date_table <- table(extract_dates(x))
  dates <- as.Date(names(date_table))
  counts <- as.numeric(date_table)
  plot(dates, counts, type = "b",
       xlab = "Date", ylab = "Number of sequences",
       main = "Daily sequence counts", ...)
}

#' Plot the time series of sequences.
#'
#' @param seqs A DNAbin object
#' @param ... Additional arguments to pass to `plot`
#'
plot_times <- function(seqs, ...) {
  times <- rev(as.numeric(extract_times(seqs)))
  plot(times, mod(times, 1), type = "p",
       xlab = "Time (day)", ylab = "Time of day (fractional)",
       main = "Uniformly distributed sequence times", ...)
}

#' Extract the date and time of the most recent sequence.
#'
#' @param seqs_dated A DNAbin object with dates.
#' @param seqs_timed A DNAbin object with times.
#'
get_present <- function(seqs_dated, seqs_timed) {
  last_date <- max(as.Date(extract_dates(seqs_dated)))
  last_time <- max(as.numeric(extract_times(seqs_timed)))
  return(
    list(
      date = last_date,
      hours = 24 * mod(last_time, 1)
    )
  )
}

#' Annotate the time series with the backward times of the count data
#' assuming counts are attributed to midday on the day of sampling.
#'
#' @param present a result from `get_present`
#' @param time_series A data frame with columns `date` and `count`
#'
rename_time_series <- function(present, time_series) {
  offset <- present$hours / 24 - 1 / 2
  bwd_days <- as.numeric(as.Date(present$date) - as.Date(time_series$date))
  time_series$bwd_times <- bwd_days + offset
  return(time_series)
}

## ===================================================================
## TESTS
## ===================================================================

RUN_TESTS <- TRUE

## Define a little tester function that evaluates an expression and
## stops with a suitable error message if it evaluates to false
tts_test <- function(expr) {
  if (RUN_TESTS) {
    if (!expr) {
      cat("Test expression: ", deparse(substitute(expr)), "\n")
      stop("Test failed")
    } else {
      message("Test passed")
    }
  } else {
    return(invisible())
  }
}

tts_test(day_times_a(1) == 1/3)
tts_test(all(day_times_a(2) == c(1/3, 2/3)))
tts_test(sum(abs(day_times_a(3) - c(1/5, 2/5, 3/5))) < 1e-15)
tts_test(sum(abs(day_times_a(4) - c(1/5, 2/5, 3/5, 4/5))) < 1e-15)

tts_test({
  tmp1 <- fwd_day_times_a(as.Date("2023-04-02") + c(4,3,3,0,0));
  tmp2 <- c(4 + 1/3, 3 + 2/3, 3 + 1/3, 2/3, 1/3);
  sum(abs(tmp1 - tmp2)) < 1e-15
})
