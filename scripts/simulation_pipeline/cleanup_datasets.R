#!/usr/bin/env Rscript
# Release generated inputs from completed machine-run batches.
args <- commandArgs(TRUE)
usage <- 'Usage: Rscript scripts/simulation_pipeline/cleanup_datasets.R OUTPUT [--apply]'
if (identical(args, '--help') || identical(args, '-h')) {
  cat(usage, '\n')
  quit(status = 0L)
}
if (!length(args) || startsWith(args[1], '-') ||
    (length(args) > 1L && !identical(args[-1], '--apply'))) stop(usage)
apply_cleanup <- length(args) == 2L
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), 'resume.R'))

cleanup_datasets <- function(root, apply_cleanup) {
  if (!dir.exists(root)) stop('Output directory does not exist: ', root)
  root <- normalizePath(root, winslash = '/')
  lock <- file.path(root, '.machine-running')
  if (!dir.create(lock, showWarnings = FALSE)) stop('Cannot acquire assignment lock: ', lock)
  on.exit(unlink(lock, recursive = TRUE, expand = FALSE), add = TRUE)
  if (file.exists(file.path(root, '.gamma-count-migration.rds')))
    stop('Finish the gamma-count migration before cleaning this assignment.')
  state <- readRDS(file.path(root, 'machine_options.rds'))
  if (!identical(state$config$Stage, 'both'))
    stop('Cleanup requires a Stage: both machine assignment.')

  local_paths <- function(paths) {
    links <- Sys.readlink(paths)
    paths[(is.na(links) | !nzchar(links)) &
            normalizePath(paths, winslash = '/', mustWork = TRUE) == paths]
  }
  workers <- list.dirs(root, recursive = FALSE)
  workers <- local_paths(workers[grepl('^worker-[0-9]+$', basename(workers))])
  batches <- as.character(unlist(lapply(workers, list.dirs, recursive = FALSE), use.names = FALSE))
  batches <- local_paths(batches[grepl('^jobs-[0-9]+-[0-9]+$', basename(batches))])
  batches <- batches[file.exists(file.path(batches, 'complete.rds'))]

  candidates <- lapply(batches, function(batch) {
    input <- file.path(batch, 'datasets')
    if (!dir.exists(input) || !length(local_paths(input))) return(character())
    dirs <- c(input, local_paths(list.dirs(input, recursive = FALSE)))
    files <- local_paths(list.files(dirs, recursive = FALSE, full.names = TRUE,
      pattern = '-rep[0-9]+-n[0-9]+-seed[0-9]+-ref[[:xdigit:]]{8}[.]rds$'))
    files <- files[file_test('-f', files)]
    if (!length(files)) return(files)

    bounds <- as.numeric(strsplit(sub('^jobs-', '', basename(batch)), '-', fixed = TRUE)[[1]])
    if (!assignment_batch_complete(batch, bounds[1], bounds[2], 'both')) return(character())
    manifests <- list.files(file.path(batch, 'analysis'), pattern = '^manifest[.]csv$',
                            recursive = TRUE, full.names = TRUE)
    ids <- unique(unlist(lapply(manifests, function(path) {
      read.csv(path, colClasses = 'character')$dataset_id
    }), use.names = FALSE))
    if (anyNA(ids) || any(!nzchar(ids)) || length(ids) != bounds[2] - bounds[1] + 1 ||
        !all(sub('[.]rds$', '', basename(files)) %in% ids))
      stop('Analysis manifests do not account for the generated datasets: ', batch)
    files
  })

  files <- as.character(unlist(candidates, use.names = FALSE))
  cat('Assignment:', root, '\n')
  cat(sprintf('%s %d dataset files across %d completed batches (%.2f MiB).\n',
              if (apply_cleanup) 'Removing' else 'Found', length(files),
              sum(lengths(candidates) > 0L), sum(file.size(files)) / 1024^2))
  if (apply_cleanup && length(files)) {
    if (unlink(files, expand = FALSE) != 0L || any(file.exists(files)))
      stop('Some datasets could not be removed. Rerun cleanup to retry.')
    cat('Cleanup complete.\n')
  }
}

cleanup_datasets(args[1], apply_cleanup)
