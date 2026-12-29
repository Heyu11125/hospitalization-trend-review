#!/usr/bin/env Rscript
# Rscript --vanilla R/v51_rules_second.R input.csv outdir
# Independent implementation for the fixed 10% decline threshold. Base R only.
# Identifiers are opaque strings. Supply dates in lexically sortable form (ISO).

# Check integrality on the decimal text, so a rounded binary value cannot turn
# an invalid fractional input into a valid count. All counts have <=14 digits.
parse_counts <- function(x, column) {
  x <- trimws(x)
  fail <- function(bad) {
    if (any(bad)) stop(sprintf(
      "%s: invalid count at record %d (expected integer 0..99999999999999)",
      column, which(bad)[1L]), call. = FALSE)
  }
  pattern <- "^\\+?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?$"
  fail(is.na(x) | !grepl(pattern, x, perl = TRUE))
  mantissa <- sub("[eE].*$", "", sub("^\\+", "", x))
  exponent <- numeric(length(x))
  scientific <- grepl("[eE]", x)
  exponent[scientific] <- as.numeric(sub("^.*[eE]", "", x[scientific]))
  dot <- regexpr(".", mantissa, fixed = TRUE)
  decimals <- ifelse(dot < 0L, 0L, nchar(mantissa) - dot)
  digits <- sub("^0+", "", sub(".", "", mantissa, fixed = TRUE))
  core <- sub("0+$", "", digits)
  zeros <- exponent - decimals + nchar(digits) - nchar(core)
  zeros[core == ""] <- 0
  fail(!is.finite(zeros) | zeros < 0 | nchar(core) + zeros > 14)
  core[core == ""] <- "0"
  as.numeric(paste0(core, strrep("0", as.integer(zeros))))
}

read_reports <- function(input) {
  ids <- c("sample", "week_end", "first_release", "region")
  counts <- c("X0", "Z0", "X3", "Z3", "XR", "ZR")
  d <- read.csv(input, colClasses = "character", check.names = FALSE,
                row.names = NULL, na.strings = NULL, fileEncoding = "UTF-8-BOM",
                fill = FALSE, comment.char = "", quote = '"')
  if (anyDuplicated(names(d)) || !setequal(names(d), c(ids, counts)))
    stop("Expected exactly these columns: ", paste(c(ids, counts), collapse = ", "))
  if (!nrow(d)) stop("No reports")
  for (name in ids) {
    if (anyNA(d[[name]]) || any(!nzchar(trimws(d[[name]]))))
      stop("Missing identifier in ", name)
  }
  if (anyDuplicated(d[ids])) stop("Duplicate sample/week_end/first_release/region")
  for (name in counts) d[[name]] <- parse_counts(d[[name]], name)
  d[order(d$sample, d$week_end, d$first_release, d$region, method = "radix"), ]
}

# Each 10*X + 9*Z is an exact integer below 2^51. Split it into up to
# four signed-int-safe base-2^14 digits before doing any cross products.
int_digits <- function(v) {
  out <- list()
  repeat {
    out[[length(out) + 1L]] <- as.integer(v %% 16384L)
    v <- floor(v / 16384L)
    if (!any(v != 0)) return(out)
  }
}

# Compare num[i]*den[j] to num[j]*den[i] using integer convolution,
# least significant digit first. At most four products plus the carry
# enter a digit, below 4*16384^2 + 4*16384 < .Machine$integer.max.
# Each differing higher digit overrides the lower-digit comparison.
cross_compare <- function(num, den, i, j) {
  left <- right <- comparison <- integer(length(i))
  for (k in seq_len(length(num) + length(den) - 1L)) {
    for (a in seq.int(max(1L, k + 1L - length(den)), min(k, length(num)))) {
      b <- k + 1L - a
      left  <- left  + num[[a]][i] * den[[b]][j]
      right <- right + num[[a]][j] * den[[b]][i]
    }
    delta <- (left %% 16384L) - (right %% 16384L)
    comparison[delta < 0L] <- -1L
    comparison[delta > 0L] <- 1L
    left <- left %/% 16384L
    right <- right %/% 16384L
  }
  comparison[left < right] <- -1L
  comparison[left > right] <- 1L
  comparison
}

# For each report, count the reports strictly ahead and those sharing its
# priority (including itself). Reuse these counts for every possible quota.
batch_bands <- function(x, z, decline) {
  m <- length(x)
  n_down <- sum(decline)
  numerator <- abs(10 * x - 9 * z)
  denominator <- 10 * x + 9 * z
  zero <- denominator == 0
  numerator[zero] <- denominator[zero] <- 1
  num <- int_digits(numerator)
  den <- int_digits(denominator)
  ahead <- tied <- matrix(0L, m, 4L, dimnames = list(NULL, c("R", "D", "P", "C")))
  tied[, "R"] <- m
  ahead[, "D"] <- ifelse(decline, 0L, n_down)
  tied[, "D"] <- ifelse(decline, n_down, m - n_down)
  # Block the pair comparisons to bound working memory on larger batches.
  chunk <- max(1L, 65536L %/% m)
  for (start in seq.int(1L, m, by = chunk)) {
    rows <- seq.int(start, min(m, start - 1 + chunk))
    i <- rep(rows, times = m)
    j <- rep(seq_len(m), each = length(rows))
    cmp <- matrix(cross_compare(num, den, i, j), nrow = length(rows))
    same <- matrix(decline[i] == decline[j], nrow = length(rows))
    ahead[rows, "C"] <- rowSums(cmp > 0L)
    tied[rows, "C"] <- rowSums(cmp == 0L)
    ahead[rows, "P"] <- ahead[rows, "D"] + rowSums(same & cmp > 0L)
    tied[rows, "P"] <- rowSums(same & cmp == 0L)
  }
  list(ahead = ahead, tied = tied)
}

# Split off complete hundreds so m*q never overflows a signed R integer.
cumulative_slots <- function(m, q) {
  (m %/% 100L) * q + ((m %% 100L) * q + 50L) %/% 100L
}

evaluate_sample <- function(d, probabilities, errors) {
  n <- nrow(d)
  decline <- function(x, z) z > 0 & 10 * x <= 9 * z
  down <- decline(d$X0, d$Z0)
  ref <- decline(d$XR, d$ZR)
  e0 <- as.integer(down != ref)
  e3 <- as.integer(decline(d$X3, d$Z3) != ref)
  new_batch <- c(TRUE, d$week_end[-1L] != d$week_end[-n] |
                       d$first_release[-1L] != d$first_release[-n])
  batch <- cumsum(new_batch)
  groups <- split(seq_len(n), batch)
  q <- seq.int(0L, 100L, by = 5L)
  budgets <- c("observed", as.character(q))
  rules <- c("R", "D", "P", "C")
  slots <- matrix(0L, length(groups), length(budgets))
  ahead <- tied <- matrix(0L, n, length(rules))
  for (b in seq_along(groups)) {
    rows <- groups[[b]]
    bands <- batch_bands(d$X0[rows], d$Z0[rows], down[rows])
    ahead[rows, ] <- bands$ahead
    tied[rows, ] <- bands$tied
    slots[b, ] <- c(sum(down[rows]), cumulative_slots(max(rows), q) -
                                        cumulative_slots(min(rows) - 1L, q))
  }
  reports <- d[c("sample", "week_end", "first_release", "region")]
  for (k in seq_along(budgets)) {
    available <- slots[batch, k]
    for (r in seq_along(rules)) {
      p <- pmin(1, pmax(0, (available - ahead[, r]) / tied[, r]))
      expected <- sum((1 - p) * e0 + p * e3)
      records <- data.frame(reports, budget = budgets[k], rule = rules[r],
                            pi = sprintf("%.17g", p))
      summary_row <- data.frame(sample = d$sample[1L], budget = budgets[k],
                                rule = rules[r], expected_errors = sprintf("%.17g", expected))
      write.table(records, probabilities, sep = ",", row.names = FALSE,
                  col.names = FALSE, quote = 1:4, qmethod = "double")
      write.table(summary_row, errors, sep = ",", row.names = FALSE,
                  col.names = FALSE, quote = 1L, qmethod = "double")
    }
  }
}

write_results <- function(d, probabilities, errors) {
  writeLines("sample,week_end,first_release,region,budget,rule,pi", probabilities)
  writeLines("sample,budget,rule,expected_errors", errors)
  n <- nrow(d)
  sample_group <- cumsum(c(TRUE, d$sample[-1L] != d$sample[-n]))
  for (rows in split(seq_len(n), sample_group))
    evaluate_sample(d[rows, , drop = FALSE], probabilities, errors)
}

main <- function(args) {
  if (length(args) != 2L)
    stop("Usage: Rscript --vanilla R/v51_rules_second.R input.csv outdir", call. = FALSE)
  options(warn = 2, OutDec = ".")
  d <- read_reports(args[1L])
  out <- args[2L]
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create ", out)
  paths <- file.path(out, c("r_pi.csv", "r_errors.csv"))
  if (normalizePath(args[1L]) %in% normalizePath(paths, mustWork = FALSE))
    stop("Output path would overwrite input")
  probabilities <- file(paths[1L], open = "wt", encoding = "UTF-8")
  on.exit(close(probabilities), add = TRUE)
  errors <- file(paths[2L], open = "wt", encoding = "UTF-8")
  on.exit(close(errors), add = TRUE)
  write_results(d, probabilities, errors)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
