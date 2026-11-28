#!/usr/bin/env Rscript
# Convert old indexed exports (export_index.csv + 001/000001.rds) into one compact CSV per config; never alter source files.

args <- commandArgs(TRUE)
opts <- list(
  sources = character(),
  destination = NULL,
  gzip = FALSE,
  refresh = FALSE,
  verify_md5 = FALSE
)

if (!length(args) || any(args %in% c('--help', '-h'))) {
  cat(
    'Usage: Rscript scripts/result_transfer/convert_indexed_export.R --source PATH [--source PATH ...] --destination DIR [--gzip] [--refresh] [--verify-md5]\n',
    'Converts old indexed result exports (folders containing export_index.csv and shortened .rds files\n',
    'such as 001/000001.rds) into one compact CSV per config (e.g. config-001-NBPSeq.csv, or .csv.gz with --gzip).\n',
    'Each --source may be an indexed export folder or a parent directory containing multiple indexed export folders.\n',
    'For a single config or legacy shard/batch export, --destination may also be an explicit .csv or .csv.gz file path.\n',
    'Pass --verify-md5 to verify each .rds file checksum against export_index.csv before reading.\n',
    'Rerunning skips already-converted files unless --refresh is set.\n',
    sep=''
  )
  quit(status=0L)
}

i <- 1L
while (i <= length(args)) {
  if (args[i] == '--gzip') {
    opts$gzip <- TRUE
    i <- i + 1L
    next
  }
  if (args[i] == '--refresh') {
    opts$refresh <- TRUE
    i <- i + 1L
    next
  }
  if (args[i] == '--verify-md5') {
    opts$verify_md5 <- TRUE
    i <- i + 1L
    next
  }
  key <- sub('^--', '', args[i])
  if (!key %in% c('source', 'destination') || i == length(args) ||
      !nzchar(args[i + 1L]) || startsWith(args[i + 1L], '--')) {
    stop('Unknown option or missing value: ', args[i])
  }
  if (key == 'source') {
    opts$sources <- c(opts$sources, args[i + 1L])
  } else {
    opts$destination <- args[i + 1L]
  }
  i <- i + 2L
}

if (!length(opts$sources)) {
  stop('--source is required (an old export folder containing export_index.csv, or a parent directory of export folders).')
}
if (is.null(opts$destination)) {
  stop('--destination is required, for example exports or E:/RNA-results-csv')
}

discover_bundles <- function(path) {
  norm <- normalizePath(path.expand(path), winslash='/', mustWork=TRUE)
  if (!dir.exists(norm)) stop('Source must be a directory: ', path)
  if (file.exists(file.path(norm, 'export_index.csv'))) return(norm)
  children <- sort(list.dirs(norm, recursive=FALSE, full.names=TRUE))
  bundles <- children[file.exists(file.path(children, 'export_index.csv'))]
  if (!length(bundles)) {
    stop('No export_index.csv found in ', path, ' or its immediate subdirectories.')
  }
  vapply(bundles, normalizePath, character(1), winslash='/', mustWork=TRUE)
}

bundles <- unique(unlist(lapply(opts$sources, discover_bundles), use.names=FALSE))
source_roots <- unique(c(
  vapply(opts$sources, function(s) normalizePath(path.expand(s), winslash='/', mustWork=TRUE), character(1)),
  bundles
))

dest_arg <- path.expand(opts$destination)
is_csv_gz <- grepl('[.]csv[.]gz$', dest_arg, ignore.case=TRUE)
is_csv <- grepl('[.]csv$', dest_arg, ignore.case=TRUE)
if (is_csv && opts$gzip) {
  stop('Use a .csv.gz filename or pass a directory with --gzip.')
}
use_gzip <- isTRUE(opts$gzip) || is_csv_gz
explicit_file <- is_csv || is_csv_gz

if (explicit_file) {
  if (dir.exists(dest_arg)) stop('Destination path is an existing directory: ', dest_arg)
  dest_dir <- dirname(dest_arg)
} else {
  if (file.exists(dest_arg) && !dir.exists(dest_arg)) {
    stop('Destination exists and is not a directory or .csv/.csv.gz file: ', dest_arg)
  }
  dest_dir <- dest_arg
}

dir.create(dest_dir, recursive=TRUE, showWarnings=FALSE)
if (!dir.exists(dest_dir)) stop('Cannot create destination directory: ', dest_dir)
dest_dir_norm <- normalizePath(dest_dir, winslash='/', mustWork=TRUE)

canonical <- function(x) if (.Platform$OS.type == 'windows') tolower(x) else x
inside <- function(path, parent) startsWith(canonical(path), paste0(sub('/$', '', canonical(parent)), '/'))
check_outside_sources <- function(target_path) {
  for (r in source_roots) {
    if (canonical(target_path) == canonical(r) || inside(target_path, r)) {
      stop('Choose a destination outside the source directory tree: ', target_path)
    }
  }
}

safe_relative <- function(x) {
  x <- gsub('\\\\', '/', x)
  !grepl('^(~|/|[A-Za-z]:|//)', x) && !any(strsplit(x, '/', fixed=TRUE)[[1]] %in% c('', '.', '..'))
}

# Read all export_index.csv files in bundle order (later bundle wins on duplicate source_relative).
config_pattern <- '^config-([0-9]+)(-.*)?$'
entries <- list()
for (b_idx in seq_along(bundles)) {
  bundle <- bundles[b_idx]
  index_path <- file.path(bundle, 'export_index.csv')
  idx <- read.csv(index_path, stringsAsFactors=FALSE, check.names=FALSE, colClasses='character')
  required <- c('source_relative', 'export_relative', 'type')
  if (opts$verify_md5) required <- c(required, 'md5')
  if (!all(required %in% names(idx))) {
    stop('Incomplete export_index.csv (missing ',
         paste(setdiff(required, names(idx)), collapse=', '), '): ', index_path)
  }
  idx <- idx[tolower(idx$type) == 'result', , drop=FALSE]
  if (!nrow(idx)) next
  if (anyNA(idx[, required, drop=FALSE]) ||
      any(!nzchar(idx$source_relative)) ||
      any(!nzchar(idx$export_relative))) {
    stop('export_index.csv contains empty or missing required values: ', index_path)
  }
  src_rel <- chartr('\\', '/', idx$source_relative)
  exp_rel <- chartr('\\', '/', idx$export_relative)
  if (!all(vapply(src_rel, safe_relative, logical(1))) ||
      !all(vapply(exp_rel, safe_relative, logical(1)))) {
    stop('export_index.csv contains an unsafe or absolute path: ', index_path)
  }
  if (anyDuplicated(src_rel)) {
    stop('export_index.csv contains duplicate source_relative entries: ', index_path)
  }
  file_paths <- file.path(bundle, exp_rel)
  missing_files <- !file.exists(file_paths) | dir.exists(file_paths)
  if (any(missing_files)) {
    stop('Indexed result file is missing in ', bundle, ': ', exp_rel[which(missing_files)[1L]])
  }
  md5_vals <- if ('md5' %in% names(idx)) tolower(idx$md5) else rep(NA_character_, nrow(idx))
  if (opts$verify_md5 && any(!grepl('^[[:xdigit:]]{32}$', md5_vals))) {
    stop('export_index.csv contains an invalid MD5 hash: ', index_path)
  }

  top <- sub('/.*$', '', src_rel)
  is_cfg <- grepl(config_pattern, top)
  entries[[length(entries) + 1L]] <- data.frame(
    bundle_idx = rep(b_idx, nrow(idx)),
    file = file_paths,
    source_relative = src_rel,
    md5 = md5_vals,
    is_config = is_cfg,
    config_name = ifelse(is_cfg, top, 'results'),
    config_id = ifelse(is_cfg, suppressWarnings(as.integer(sub(config_pattern, '\\1', top))), NA_integer_),
    stringsAsFactors = FALSE
  )
}

if (!length(entries)) {
  stop('No result rows found in export_index.csv.')
}
all_rows <- do.call(rbind, entries)
if (any(all_rows$is_config) && any(!all_rows$is_config)) {
  stop('Cannot mix numbered config exports and legacy shard/batch exports in one run.')
}

# Build per-config export jobs (or one job for legacy shard/batch exports).
export_jobs <- list()
if (all(all_rows$is_config)) {
  ids_all <- sort(unique(all_rows$config_id))
  for (id in ids_all) {
    sub_df <- all_rows[all_rows$config_id == id, , drop=FALSE]
    names_for_id <- unique(sub_df$config_name)
    suffixes <- unique(sub('^config-[0-9]+', '', names_for_id))
    non_empty_suffixes <- suffixes[nzchar(suffixes)]
    if (length(non_empty_suffixes) > 1L) {
      stop('Conflicting config names for ID ', id, ': ', paste(names_for_id, collapse=', '))
    }
    config_name <- if (length(non_empty_suffixes) == 1L) {
      names_for_id[endsWith(names_for_id, non_empty_suffixes)][1L]
    } else {
      names_for_id[1L]
    }
    # Keep later bundle on duplicate source_relative, then preserve bundle priority order.
    sub_df <- sub_df[order(sub_df$bundle_idx, sub_df$source_relative), , drop=FALSE]
    sub_df <- sub_df[!duplicated(sub_df$source_relative, fromLast=TRUE), , drop=FALSE]
    export_jobs[[length(export_jobs) + 1L]] <- list(
      name = config_name,
      files = sub_df$file,
      relative = sub_df$source_relative,
      md5 = sub_df$md5
    )
  }
  if (explicit_file && length(export_jobs) > 1L) {
    stop('Multiple configs found (', length(export_jobs),
         '). Pass a directory to --destination to write one CSV per config.')
  }
  for (j in seq_along(export_jobs)) {
    out_file <- if (explicit_file) {
      file.path(dest_dir_norm, basename(dest_arg))
    } else {
      file.path(dest_dir_norm, paste0(export_jobs[[j]]$name, if (use_gzip) '.csv.gz' else '.csv'))
    }
    check_outside_sources(out_file)
    export_jobs[[j]]$output_path <- out_file
  }
} else {
  sub_df <- all_rows[order(all_rows$bundle_idx, all_rows$source_relative), , drop=FALSE]
  sub_df <- sub_df[!duplicated(sub_df$source_relative, fromLast=TRUE), , drop=FALSE]
  out_file <- if (explicit_file) {
    file.path(dest_dir_norm, basename(dest_arg))
  } else {
    file.path(dest_dir_norm, if (use_gzip) 'results.csv.gz' else 'results.csv')
  }
  check_outside_sources(out_file)
  export_jobs[[1L]] <- list(
    name = tools::file_path_sans_ext(basename(out_file)),
    files = sub_df$file,
    relative = sub_df$source_relative,
    md5 = sub_df$md5,
    output_path = out_file
  )
}

scalar_or_na <- function(value) {
  if (is.null(value) || !length(value)) return(NA)
  if (is.factor(value)) value <- as.character(value)
  value[[1L]]
}

flatten_frame <- function(x, prefix) {
  if (is.null(x) || !length(x)) return(list())
  if (is.data.frame(x)) x <- as.list(x[1, , drop=FALSE])
  if (!is.list(x) || is.null(names(x))) return(list())
  out <- list()
  for (name in names(x)) {
    value <- x[[name]]
    key <- paste0(prefix, name)
    if (is.factor(value)) value <- as.character(value)
    if (is.null(value) || !length(value)) {
      out[[key]] <- NA
    } else if (is.atomic(value) && length(value) == 1L) {
      out[[key]] <- value
    } else {
      out[[key]] <- paste(as.character(unlist(value, use.names=FALSE)), collapse='|')
    }
  }
  out
}

extra_metrics <- function(result) {
  g <- result$gene_results
  if (is.null(g) || !all(c('p_value', 'is_de', 'adjusted_p_value') %in% names(g))) {
    return(list(gene_metrics_available=FALSE))
  }
  g <- g[is.finite(g$p_value) & !is.na(g$is_de), , drop=FALSE]
  positive <- as.logical(g$is_de)
  alpha <- if (!is.null(result$metrics) && 'alpha' %in% names(result$metrics) && length(result$metrics$alpha)) {
    result$metrics$alpha[1]
  } else {
    0.05
  }
  called <- !is.na(g$adjusted_p_value) & !is.na(alpha) & g$adjusted_p_value <= alpha
  tp <- sum(called & positive); fp <- sum(called & !positive)
  fn <- sum(!called & positive); tn <- sum(!called & !positive)
  precision <- if (tp + fp) tp / (tp + fp) else NA_real_
  f1 <- if (2 * tp + fp + fn) 2 * tp / (2 * tp + fp + fn) else NA_real_
  # Average precision with score ties handled at a common threshold.
  n_pos <- sum(positive)
  ap <- if (nrow(g) && n_pos) {
    ord <- order(g$p_value); y <- positive[ord]; scores <- g$p_value[ord]
    ends <- c(which(diff(scores) != 0), length(scores))
    cum_tp <- cumsum(y)[ends]
    sum(diff(c(0, cum_tp)) / n_pos * cum_tp / ends)
  } else {
    NA_real_
  }
  list(
    gene_metrics_available = TRUE,
    metric_precision = precision,
    metric_f1 = f1,
    metric_false_positive_rate = if (fp + tn) fp / (fp + tn) else NA_real_,
    metric_specificity = if (fp + tn) tn / (fp + tn) else NA_real_,
    metric_average_precision = ap,
    metric_tp = tp,
    metric_fp = fp,
    metric_fn = fn,
    metric_tn = tn
  )
}

rows_to_df <- function(rows) {
  columns <- unique(unlist(lapply(rows, names), use.names=FALSE))
  as.data.frame(setNames(lapply(columns, function(column) {
    values <- lapply(rows, function(row) {
      value <- row[[column]]
      if (is.null(value) || !length(value)) NA else value
    })
    unlist(values, use.names=FALSE)
  }), columns), stringsAsFactors=FALSE, check.names=FALSE)
}

bind_aligned <- function(first, second) {
  columns <- union(names(first), names(second))
  combine_col <- function(a, b) {
    if (all(is.na(a))) return(c(rep(b[NA_integer_], length(a)), b))
    if (all(is.na(b))) return(c(a, rep(a[NA_integer_], length(b))))
    if (identical(typeof(a), typeof(b)) || (is.numeric(a) && is.numeric(b))) return(c(a, b))
    c(as.character(a), as.character(b))
  }
  out <- setNames(lapply(columns, function(col) {
    a <- if (col %in% names(first)) first[[col]] else rep(NA, nrow(first))
    b <- if (col %in% names(second)) second[[col]] else rep(NA, nrow(second))
    combine_col(a, b)
  }), columns)
  as.data.frame(out, stringsAsFactors=FALSE, check.names=FALSE)
}

dedupe_keep_last <- function(df) {
  if (!nrow(df)) return(df)
  keys <- paste(df$dataset_id, df$method, df$setting_id, sep='\r')
  keep <- !duplicated(keys, fromLast=TRUE)
  df[keep, , drop=FALSE]
}

write_csv_atomic <- function(tabular, output_path, gzip) {
  tmp <- tempfile('convert-export-', tmpdir=dirname(output_path),
                  fileext=if (gzip) '.csv.gz.tmp' else '.csv.tmp')
  on.exit(unlink(tmp), add=TRUE)
  if (gzip) {
    con <- gzfile(tmp, open='wb')
    tryCatch(
      write.csv(tabular, con, row.names=FALSE, na=''),
      finally=close(con)
    )
  } else {
    write.csv(tabular, tmp, row.names=FALSE, na='')
  }
  backup <- paste0(output_path, '.previous')
  if (file.exists(backup)) stop('Previous interrupted replacement found: ', backup)
  had <- file.exists(output_path)
  if (had && !file.rename(output_path, backup)) stop('Cannot replace destination: ', output_path)
  if (!file.rename(tmp, output_path)) {
    if (had) file.rename(backup, output_path)
    stop('Cannot finalize export: ', output_path)
  }
  if (had) unlink(backup)
}

total_new <- 0L
total_reused <- 0L
total_rows <- 0L

for (job in export_jobs) {
  output_path <- job$output_path
  files <- job$files
  relative <- job$relative
  expected_md5 <- job$md5

  previous <- NULL
  if (file.exists(output_path)) {
    previous <- read.csv(output_path, stringsAsFactors=FALSE, check.names=FALSE, na.strings='')
    required <- c('result_file', 'dataset_id', 'method', 'setting_id')
    if (!all(required %in% names(previous))) {
      stop('Existing destination CSV is missing required columns: ',
           paste(setdiff(required, names(previous)), collapse=', '))
    }
    previous$result_file <- as.character(previous$result_file)
  }

  already_exported <- if (!is.null(previous) && !opts$refresh) {
    relative %in% previous$result_file
  } else {
    rep(FALSE, length(relative))
  }

  to_read <- which(!already_exported)
  if (!length(to_read)) {
    total_reused <- total_reused + sum(already_exported)
    total_rows <- total_rows + nrow(previous)
    cat(sprintf(
      '[%s] Up to date: 0 new, %d already present (%d total rows in %s)\n',
      job$name, sum(already_exported), nrow(previous), output_path
    ))
    next
  }

  rows <- vector('list', length(to_read))
  for (k in seq_along(to_read)) {
    idx <- to_read[k]
    file <- files[idx]
    if (opts$verify_md5) {
      actual <- tolower(unname(tools::md5sum(file)))
      if (is.na(actual) || !identical(actual, expected_md5[idx])) {
        stop('MD5 mismatch for ', file, ' (expected ', expected_md5[idx], ', got ', actual, ')')
      }
    }
    result <- readRDS(file)
    rows[[k]] <- c(
      list(
        result_file = relative[idx],
        dataset_id = scalar_or_na(result$dataset_id),
        input_file = scalar_or_na(result$input_file),
        method = scalar_or_na(result$method),
        setting_id = scalar_or_na(result$setting_id),
        score_type = scalar_or_na(result$score_type),
        simulation_seed = scalar_or_na(result$simulation_seed),
        analysis_seed = scalar_or_na(result$analysis_seed)
      ),
      flatten_frame(result$simulation_scenario, 'sim_'),
      flatten_frame(result$setting_args, 'setting_'),
      flatten_frame(result$metrics, 'metric_'),
      extra_metrics(result)
    )
    if (k %% 100L == 0L) {
      cat(sprintf('[%s] Converted %d of %d files\n', job$name, k, length(to_read)))
      flush.console()
    }
  }

  extracted <- dedupe_keep_last(rows_to_df(rows))
  if (!is.null(previous)) {
    retained <- previous[!previous$result_file %in% extracted$result_file, , drop=FALSE]
    if (nrow(retained)) {
      combined <- bind_aligned(retained, extracted)
      rank <- match(combined$result_file, relative, nomatch=0L)
      combined <- combined[order(rank), , drop=FALSE]
      tabular <- dedupe_keep_last(combined)
    } else {
      tabular <- extracted
    }
  } else {
    tabular <- extracted
  }

  write_csv_atomic(tabular, output_path, use_gzip)
  total_new <- total_new + nrow(extracted)
  total_reused <- total_reused + sum(already_exported)
  total_rows <- total_rows + nrow(tabular)
  cat(sprintf(
    '[%s] Wrote %d rows (%d new, %d reused) and %d columns to %s (%.2f MB)\n',
    job$name, nrow(tabular), nrow(extracted), sum(already_exported), ncol(tabular),
    output_path, file.info(output_path)$size / (1024 * 1024)
  ))
}

cat(sprintf(
  'Conversion complete: %d config file(s) in %s (%d new, %d reused, %d total rows).\n',
  length(export_jobs), dest_dir_norm, total_new, total_reused, total_rows
))
