#!/usr/bin/env Rscript
# Export finalized analysis RDS outputs as one compact CSV per config; never alter source files.
a <- commandArgs(FALSE)
p <- normalizePath(sub('^--file=', '', grep('^--file=', a, value=TRUE)[1]))
setwd(normalizePath(file.path(dirname(p), '../..')))
source('scripts/shared/version.R')

args <- commandArgs(TRUE)
opts <- list(
  sources = character(),
  destination = NULL,
  gzip = FALSE,
  refresh = FALSE,
  verbose = FALSE
)

if (!length(args) || any(args %in% c('--help', '-h'))) {
  cat(
    'Usage: Rscript scripts/result_transfer/export_results.R --destination DIR [--source PATH ...] [--gzip] [--refresh] [--verbose]\n',
    'Writes one compact CSV per config (e.g. config-001-NBPSeq.csv, or .csv.gz with --gzip),\n',
    'combining results from both results/assignments_100_v5 and results/assignments_100_v5_gamma_count\n',
    'while ignoring *_generalized_poisson_backup folders.\n',
    'Pass --source once or multiple times to override (passing the parent results/ folder also combines\n',
    'assignments_100_v5 and assignments_100_v5_gamma_count). For a single config or legacy shard/batch\n',
    'source, --destination may also be an explicit .csv or .csv.gz file path.\n',
    'Rerunning skips already-exported files unless --refresh is set.\n',
    'Pass --verbose to print each file path before reading it.\n',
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
  if (args[i] == '--verbose') {
    opts$verbose <- TRUE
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

if (is.null(opts$destination)) {
  stop('--destination is required, for example results_export or E:/RNA-results')
}

# Resolve source roots. Earlier roots are lower priority; later roots win on duplicate results.
default_assignment_names <- c('assignments_100_v5', 'assignments_100_v5_gamma_count')
expand_source <- function(path) {
  norm <- normalizePath(path, winslash='/', mustWork=TRUE)
  if (!dir.exists(norm)) stop('Source must be a directory: ', path)
  children <- file.path(norm, default_assignment_names)
  present <- children[dir.exists(children)]
  if (length(present)) {
    return(vapply(present, normalizePath, character(1), winslash='/', mustWork=TRUE))
  }
  norm
}

if (!length(opts$sources)) {
  assignment_defaults <- file.path('results', default_assignment_names)
  present_assignments <- assignment_defaults[dir.exists(assignment_defaults)]
  if (length(present_assignments)) {
    source_roots <- vapply(present_assignments, normalizePath, character(1), winslash='/', mustWork=TRUE)
  } else {
    legacy_defaults <- paste0('results/custom_simulation_pipeline_v', simulation_version, c('', '_gamma_count'))
    present_legacy <- legacy_defaults[dir.exists(legacy_defaults)]
    if (!length(present_legacy)) {
      stop('No default results folders found. Pass --source PATH.')
    }
    source_roots <- vapply(present_legacy, normalizePath, character(1), winslash='/', mustWork=TRUE)
  }
} else {
  source_roots <- unique(unlist(lapply(opts$sources, expand_source), use.names=FALSE))
}

# Drop any backup folder if someone somehow points at a parent containing one.
source_roots <- source_roots[!grepl('_generalized_poisson_backup$', basename(source_roots))]
if (!length(source_roots)) stop('No non-backup source directories available.')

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

config_pattern <- '^config-([0-9]+)(-.*)?$'
collect_config_files <- function(config_dir) {
  workers <- list.dirs(config_dir, recursive=FALSE)
  workers <- workers[grepl('^worker-[0-9]+$', basename(workers))]
  batches <- unlist(lapply(workers, list.dirs, recursive=FALSE), use.names=FALSE)
  batches <- batches[grepl('^jobs-[0-9]+-[0-9]+$', basename(batches))]
  if (!length(batches)) return(character())
  paths <- list.files(file.path(batches, 'analysis', 'results'), pattern='[.]rds$',
                      recursive=TRUE, full.names=TRUE)
  sort(paths[!grepl('[.]tmp([.]|$)', basename(paths))])
}

# Discover configs across all source roots (in priority order: earlier -> later).
config_entries <- list()
for (r in source_roots) {
  single_config <- grepl(config_pattern, basename(r))
  cfgs <- if (single_config) r else list.dirs(r, recursive=FALSE)
  cfgs <- cfgs[grepl(config_pattern, basename(cfgs))]
  if (!length(cfgs)) next
  ids <- as.integer(sub(config_pattern, '\\1', basename(cfgs)))
  if (anyNA(ids) || anyDuplicated(ids)) {
    stop('Expected unique numeric config indexes in source: ', r)
  }
  root_label <- if (single_config) basename(dirname(r)) else basename(r)
  rel_base <- if (single_config) dirname(r) else r
  for (j in seq_along(cfgs)) {
    config_entries[[length(config_entries) + 1L]] <- list(
      id = ids[j],
      name = basename(cfgs[j]),
      dir = cfgs[j],
      root = r,
      rel_base = rel_base,
      root_label = root_label
    )
  }
}

assignment <- length(config_entries) > 0L

# Build export jobs: list of list(name, output_path, files, relative)
export_jobs <- list()
if (assignment) {
  ids_all <- sort(unique(vapply(config_entries, `[[`, integer(1), 'id')))
  for (id in ids_all) {
    matches <- Filter(function(e) e$id == id, config_entries)
    names_for_id <- unique(vapply(matches, `[[`, character(1), 'name'))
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

    # Combine files across matching roots; later source roots override identical config-relative paths.
    all_files <- character()
    all_rel <- character()
    all_key <- character()
    all_priority <- integer()
    for (entry_idx in seq_along(matches)) {
      entry <- matches[[entry_idx]]
      found <- collect_config_files(entry$dir)
      if (!length(found)) next
      rel_base_clean <- sub('/$', '', chartr('\\', '/', entry$rel_base))
      cfg_rel <- substring(chartr('\\', '/', found), nchar(rel_base_clean) + 2L)
      # Prefix with root folder name when multiple roots are combined so incremental exports detect newer roots.
      full_rel <- if (length(source_roots) > 1L) paste0(entry$root_label, '/', cfg_rel) else cfg_rel
      all_files <- c(all_files, found)
      all_rel <- c(all_rel, full_rel)
      all_key <- c(all_key, cfg_rel)
      all_priority <- c(all_priority, rep.int(entry_idx, length(found)))
    }
    if (!length(all_files)) next
    keep <- !duplicated(all_key, fromLast=TRUE)
    chosen_files <- all_files[keep]
    chosen_rel <- all_rel[keep]
    chosen_key <- all_key[keep]
    chosen_priority <- all_priority[keep]
    ord <- order(chosen_priority, chosen_key)
    export_jobs[[length(export_jobs) + 1L]] <- list(
      name = config_name,
      files = chosen_files[ord],
      relative = chosen_rel[ord]
    )
  }
  if (!length(export_jobs)) {
    stop('No finalized analysis files found. Check --source and the analysis/results folders.')
  }
  if (explicit_file && length(export_jobs) > 1L) {
    stop('Multiple configs found (', length(export_jobs),
         '). Pass a directory to --destination to write one CSV per config (e.g. --destination results_export).')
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
  # Legacy shard/batch layout.
  all_files <- character()
  all_rel <- character()
  all_key <- character()
  all_priority <- integer()
  for (r_idx in seq_along(source_roots)) {
    r <- source_roots[r_idx]
    found_all <- sort(list.files(r, pattern='[.]rds$', recursive=TRUE, full.names=TRUE))
    found_all <- found_all[!grepl('[.]tmp([.]|$)', basename(found_all))]
    r_clean <- sub('/$', '', chartr('\\', '/', r))
    rel_all <- substring(chartr('\\', '/', found_all), nchar(r_clean) + 2L)
    keep_rel <- grepl('^shard-[0-9]+-of-[0-9]+/batch-[0-9]+/analysis/results/.+[.]rds$', rel_all)
    found <- found_all[keep_rel]
    cfg_rel <- rel_all[keep_rel]
    if (!length(found)) next
    full_rel <- if (length(source_roots) > 1L) paste0(basename(r), '/', cfg_rel) else cfg_rel
    all_files <- c(all_files, found)
    all_rel <- c(all_rel, full_rel)
    all_key <- c(all_key, cfg_rel)
    all_priority <- c(all_priority, rep.int(r_idx, length(found)))
  }
  if (!length(all_files)) {
    stop('No finalized analysis files found. Check --source and the analysis/results folders.')
  }
  keep <- !duplicated(all_key, fromLast=TRUE)
  chosen_files <- all_files[keep]
  chosen_rel <- all_rel[keep]
  chosen_key <- all_key[keep]
  chosen_priority <- all_priority[keep]
  out_file <- if (explicit_file) {
    file.path(dest_dir_norm, basename(dest_arg))
  } else {
    file.path(dest_dir_norm, if (use_gzip) 'results.csv.gz' else 'results.csv')
  }
  check_outside_sources(out_file)
  ord <- order(chosen_priority, chosen_key)
  export_jobs[[1L]] <- list(
    name = tools::file_path_sans_ext(basename(out_file)),
    files = chosen_files[ord],
    relative = chosen_rel[ord],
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
  tmp <- tempfile('results-export-', tmpdir=dirname(output_path),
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

  cat(sprintf('[%s] Reading %d new files (%d reused)...\n', job$name, length(to_read), sum(already_exported)))
  flush.console()
  rows <- vector('list', length(to_read))
  for (k in seq_along(to_read)) {
    idx <- to_read[k]
    file <- files[idx]
    if (opts$verbose) {
      cat(sprintf('[%s] [%d/%d] %s\n', job$name, k, length(to_read), file))
      flush.console()
    }
    result <- tryCatch(readRDS(file), error=function(e) {
      stop('Failed to read RDS file: ', file, ' | ', conditionMessage(e), call.=FALSE)
    })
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
      cat(sprintf('[%s] Processed %d of %d files\n', job$name, k, length(to_read)))
      flush.console()
    }
  }

  extracted <- dedupe_keep_last(rows_to_df(rows))
  if (!is.null(previous)) {
    retained <- previous[!previous$result_file %in% extracted$result_file, , drop=FALSE]
    if (nrow(retained)) {
      combined <- bind_aligned(retained, extracted)
      # Preserve source-root priority so an earlier root never overwrites a newer root on rerun.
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
  'Export complete: %d config file(s) in %s (%d new, %d reused, %d total rows).\n',
  length(export_jobs), dest_dir_norm, total_new, total_reused, total_rows
))
