#!/usr/bin/env Rscript

# Clean, standardize, and export tabular data (CSV/TSV).
#
# Quick start:
#   Rscript scripts/clean_data.R \
#     --input=data/raw.csv --output=data/clean.csv \
#     --id_cols=id --date_cols=signup_date,last_seen \
#     --drop_cols=temp,notes --winsorize_cols=age,income
#
# Notes:
# - Uses readr/dplyr/tidyr/janitor/lubridate/stringr.
# - Edit the CONFIG section below to set project-wide defaults.
# - CLI flags override CONFIG where applicable.

suppressPackageStartupMessages({
  req <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required. Install with: install.packages('%s')", pkg, pkg), call. = FALSE)
    }
    library(pkg, character.only = TRUE)
  }
  req("readr"); req("dplyr"); req("tidyr"); req("janitor"); req("lubridate"); req("stringr")
})

# --------------------------- CONFIG (defaults) ---------------------------
CONFIG <- list(
  # Treat these tokens as missing values
  na_tokens = c("", "NA", "N/A", "n/a", "NULL", "null", "-", "--", "?", "None", "none", "TBD", "tbd"),

  # Rename columns: old = new
  rename_map = c(),

  # Columns to drop entirely
  drop_cols = character(),

  # Identifier columns for de-duplication; if empty, dedupe on all columns
  id_cols = character(),

  # Columns that should be parsed as dates (leave empty to auto-detect)
  date_cols = character(),

  # Columns to treat as booleans/yes-no
  bool_cols = character(),

  # Columns to winsorize (cap outliers via IQR); if empty, auto-pick numeric with heavy tails
  winsorize_cols = character(),

  # Row missingness threshold: drop rows with > threshold fraction missing
  row_missing_threshold = 0.9,

  # If TRUE, imputes remaining missing values (median for numeric, mode for categorical)
  impute_missing = TRUE
)

# --------------------------- helpers ---------------------------
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) return(list())
  kv <- strsplit(args, "=", fixed = TRUE)
  out <- list()
  for (pair in kv) {
    key <- gsub("^--", "", pair[[1]])
    val <- if (length(pair) > 1) pair[[2]] else TRUE
    out[[key]] <- val
  }
  out
}

csv_like <- function(path) {
  grepl("\\.(csv|CSV)$", path)
}

tsv_like <- function(path) {
  grepl("\\.(tsv|TSV|txt|TXT)$", path)
}

str_to_vec <- function(x) {
  if (is.null(x) || identical(x, TRUE) || identical(x, FALSE) || nchar(x) == 0) return(character())
  x %>% strsplit(",", fixed = TRUE) %>% unlist() %>% trimws() %>% unique()
}

mode_value <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA)
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}

winsorize_iqr <- function(x, k = 1.5) {
  if (!is.numeric(x)) return(x)
  q <- stats::quantile(x, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  iqr <- q[2] - q[1]
  if (!is.finite(iqr) || iqr == 0) return(x)
  lo <- q[1] - k * iqr
  hi <- q[2] + k * iqr
  pmin(pmax(x, lo), hi)
}

auto_detect_date_cols <- function(df) {
  cand <- names(df)[grepl("date|time|timestamp|dob|dt|at$", names(df), ignore.case = TRUE)]
  # Add columns that look like ISO date strings
  looks_like_date <- names(df)[sapply(df, function(col) {
    if (!is.character(col)) return(FALSE)
    head <- utils::head(col[!is.na(col)], 100)
    any(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}", head)) || any(grepl("^[0-9]{1,2}/[0-9]{1,2}/[0-9]{2,4}", head))
  })]
  unique(c(cand, looks_like_date))
}

auto_pick_winsor_cols <- function(df) {
  num_cols <- names(df)[sapply(df, is.numeric)]
  if (!length(num_cols)) return(character())
  # Pick columns with high kurtosis proxy via tail proportion
  pick <- vapply(num_cols, function(nm) {
    x <- df[[nm]]
    x <- x[is.finite(x)]
    if (length(x) < 30) return(FALSE)
    qs <- stats::quantile(x, c(0.01, 0.99), na.rm = TRUE)
    mean(x < qs[1] | x > qs[2], na.rm = TRUE) > 0.02
  }, logical(1))
  num_cols[pick]
}

parse_dates_safely <- function(x) {
  # Try common orders; keep original if parsing fails
  orders <- c("ymd HMS", "ymd HM", "ymd", "mdy HMS", "mdy HM", "mdy", "dmy HMS", "dmy HM", "dmy")
  out <- suppressWarnings(lubridate::parse_date_time(x, orders = orders, quiet = TRUE))
  out
}

print_usage <- function() {
  cat(
    "\nUsage:\n",
    "  Rscript scripts/clean_data.R --input=path/in.csv --output=path/out.csv [options]\n\n",
    "Options:\n",
    "  --id_cols=col1,col2            Columns used to drop duplicates.\n",
    "  --date_cols=colA,colB          Columns parsed as dates.\n",
    "  --drop_cols=colX,colY          Columns removed from dataset.\n",
    "  --winsorize_cols=col1,col2     Numeric columns to cap outliers.\n",
    "  --no_impute                    Disable missing-value imputation.\n",
    "  --na_tokens=a,b,c              Extra strings treated as NA.\n",
    "  --bool_cols=flag1,flag2        Columns coerced to logical.\n",
    "\n",
    sep = ""
  )
}

# --------------------------- pipeline ---------------------------
run <- function() {
  args <- parse_args()
  if (is.null(args$input) || is.null(args$output)) {
    print_usage();
    if (interactive()) stop("Missing --input/--output") else quit(save = "no", status = 1)
  }

  cfg <- CONFIG
  # CLI overrides
  if (!is.null(args$id_cols)) cfg$id_cols <- str_to_vec(args$id_cols)
  if (!is.null(args$date_cols)) cfg$date_cols <- str_to_vec(args$date_cols)
  if (!is.null(args$drop_cols)) cfg$drop_cols <- str_to_vec(args$drop_cols)
  if (!is.null(args$winsorize_cols)) cfg$winsorize_cols <- str_to_vec(args$winsorize_cols)
  if (!is.null(args$bool_cols)) cfg$bool_cols <- str_to_vec(args$bool_cols)
  if (!is.null(args$na_tokens)) cfg$na_tokens <- unique(c(cfg$na_tokens, str_to_vec(args$na_tokens)))
  if (!is.null(args$no_impute)) cfg$impute_missing <- FALSE

  message("[1/8] Reading raw data: ", args$input)
  reader <- if (csv_like(args$input)) readr::read_csv else if (tsv_like(args$input)) readr::read_tsv else readr::read_csv
  raw <- reader(args$input, na = cfg$na_tokens, show_col_types = FALSE, progress = FALSE)

  message("[2/8] Standardizing column names and trimming text")
  df <- raw %>%
    janitor::clean_names() %>%
    mutate(across(where(is.character), ~ .x %>% stringr::str_trim() %>% stringr::str_squish()))

  if (length(cfg$rename_map)) {
    message("[3/8] Renaming columns")
    df <- df %>% rename(!!!as.list(cfg$rename_map))
  } else {
    message("[3/8] No renames configured; skipping")
  }

  if (length(cfg$drop_cols)) {
    message("[4/8] Dropping columns: ", paste(cfg$drop_cols, collapse = ", "))
    df <- df %>% select(-any_of(cfg$drop_cols))
  } else {
    message("[4/8] No columns to drop; skipping")
  }

  message("[5/8] Parsing dates and booleans")
  # Determine date columns
  date_cols <- cfg$date_cols
  if (!length(date_cols)) date_cols <- intersect(auto_detect_date_cols(df), names(df))
  if (length(date_cols)) {
    df <- df %>% mutate(across(all_of(date_cols), ~ parse_dates_safely(as.character(.x))))
  }
  if (length(cfg$bool_cols)) {
    truthy <- c("true","t","yes","y","1","ok","on")
    falsy  <- c("false","f","no","n","0","off")
    df <- df %>% mutate(across(all_of(cfg$bool_cols), ~ {
      x <- tolower(as.character(.x))
      dplyr::case_when(
        x %in% truthy ~ TRUE,
        x %in% falsy  ~ FALSE,
        is.na(.x) ~ NA,
        TRUE ~ NA
      )
    }))
  }

  message("[6/8] Dropping sparse rows, imputing, and de-duplicating")
  # Drop rows that are almost entirely missing
  miss_frac <- df %>% mutate(`__na__` = rowMeans(across(everything(), ~ is.na(.x)))) %>% pull(`__na__`)
  df <- df[miss_frac <= cfg$row_missing_threshold | is.na(miss_frac), , drop = FALSE]

  # Impute missing values if enabled
  if (cfg$impute_missing) {
    num_cols <- names(df)[sapply(df, is.numeric)]
    chr_cols <- names(df)[sapply(df, function(x) is.character(x) || is.factor(x))]
    for (nm in num_cols) {
      if (all(is.na(df[[nm]]))) next
      med <- stats::median(df[[nm]], na.rm = TRUE)
      df[[nm]][is.na(df[[nm]])] <- med
    }
    for (nm in chr_cols) {
      if (all(is.na(df[[nm]]))) next
      mv <- mode_value(df[[nm]])
      df[[nm]][is.na(df[[nm]])] <- mv
    }
  }

  # De-duplicate rows
  if (length(CONFIG$id_cols)) {
    df <- df %>% distinct(across(all_of(cfg$id_cols)), .keep_all = TRUE)
  } else {
    df <- df %>% distinct()
  }

  message("[7/8] Handling outliers (winsorizing)")
  wins_cols <- cfg$winsorize_cols
  if (!length(wins_cols)) wins_cols <- auto_pick_winsor_cols(df)
  if (length(wins_cols)) {
    df <- df %>% mutate(across(all_of(intersect(wins_cols, names(df))), winsorize_iqr))
  }

  message("[8/8] Final tidy-ups and write output: ", args$output)
  df <- df %>% relocate(any_of(cfg$id_cols))
  readr::write_csv(df, args$output, na = "")

  # Also write a minimal data profile alongside output
  profile_path <- sub("\\.csv$", "_profile.csv", args$output, ignore.case = TRUE)
  prof <- tibble::tibble(
    column = names(df),
    type = vapply(df, function(x) class(x)[1], character(1)),
    n = nrow(df),
    n_distinct = vapply(df, dplyr::n_distinct, integer(1)),
    n_missing = vapply(df, function(x) sum(is.na(x)), integer(1))
  )
  readr::write_csv(prof, profile_path)
  message("Wrote profile: ", profile_path)
}

if (identical(environment(), globalenv())) {
  run()
}

