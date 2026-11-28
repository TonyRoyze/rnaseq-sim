# End-to-end tests for converting old indexed exports in scripts/result_transfer/convert_indexed_export.R.
make_result <- function(dataset_id, method, setting_id, setting_args, auc, tpr, fdr,
                        include_genes = TRUE) {
  gene_results <- if (include_genes) {
    data.frame(
      gene = c('g1', 'g2', 'g3', 'g4'),
      p_value = c(0.001, 0.01, 0.2, 0.8),
      is_de = c(TRUE, TRUE, FALSE, FALSE),
      adjusted_p_value = c(0.004, 0.02, 0.266, 0.8),
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }
  list(
    dataset_id = dataset_id,
    input_file = paste0('datasets/', dataset_id, '.rds'),
    simulation_scenario = data.frame(
      fold_change_min = 2,
      upregulated_fraction = 0.5,
      n_group1 = 3L,
      n_group2 = 3L,
      count_model = 'negative_binomial',
      scenario_id = 'nb_fc2_up0.5',
      replicate = 1L,
      reference_id = 'DGElist_BRCA',
      stringsAsFactors = FALSE
    ),
    simulation_seed = 101L,
    analysis_seed = 118L,
    method = method,
    setting_id = setting_id,
    setting_args = setting_args,
    score_type = 'p-value',
    gene_results = gene_results,
    metrics = data.frame(
      auc = auc,
      true_positive_rate = tpr,
      observed_fdr = fdr,
      discoveries = 2L,
      alpha = 0.05
    )
  )
}

run_convert <- function(args) {
  out <- system2(file.path(R.home('bin'), 'Rscript'),
                 c('--vanilla', 'scripts/result_transfer/convert_indexed_export.R', args),
                 stdout = TRUE, stderr = TRUE)
  status <- attr(out, 'status')
  list(status = if (is.null(status)) 0L else status, output = paste(out, collapse = '\n'))
}

write_indexed_bundle <- function(bundle_dir, items) {
  rows <- vector('list', length(items))
  for (k in seq_along(items)) {
    item <- items[[k]]
    dst_file <- file.path(bundle_dir, item$export_relative)
    dir.create(dirname(dst_file), recursive = TRUE, showWarnings = FALSE)
    if (!is.null(item$obj)) {
      saveRDS(item$obj, dst_file, compress = 'xz')
    } else {
      writeLines('placeholder', dst_file)
    }
    hash <- unname(tools::md5sum(dst_file))
    rows[[k]] <- data.frame(
      source_relative = item$source_relative,
      export_relative = item$export_relative,
      md5 = hash,
      type = item$type,
      already_there = FALSE,
      action = 'copied',
      stringsAsFactors = FALSE
    )
  }
  write.csv(do.call(rbind, rows), file.path(bundle_dir, 'export_index.csv'), row.names = FALSE)
}

root <- tempfile('convert-indexed-test-')
bundles_parent <- file.path(root, 'bundles')
b1 <- file.path(bundles_parent, 'bundle_1')
b2 <- file.path(bundles_parent, 'bundle_2')
dst <- file.path(root, 'converted')
dir.create(bundles_parent, recursive = TRUE)
on.exit(unlink(root, recursive = TRUE), add = TRUE)

write_indexed_bundle(b1, list(
  list(
    source_relative = 'config-001-NBPSeq/worker-01/jobs-1-20/analysis/results/d1/d1--NBPSeq--default.rds',
    export_relative = '001/000001.rds',
    type = 'result',
    obj = make_result('d1', 'NBPSeq', 'default', list(norm_method = 'TMM'), 0.91, 0.80, 0.05)
  ),
  list(
    source_relative = 'config-028-DESeq2/worker-01/jobs-1-20/analysis/results/d_shared/d_shared--DESeq2--default.rds',
    export_relative = '028/000001.rds',
    type = 'result',
    obj = make_result('d_shared', 'DESeq2', 'default', list(fit_type = 'parametric'), 0.55, 0.45, 0.20)
  )
))

write_indexed_bundle(b2, list(
  list(
    source_relative = 'config-028-DESeq2/worker-01/jobs-1-20/analysis/results/d_shared/d_shared--DESeq2--default.rds',
    export_relative = '028/000001.rds',
    type = 'result',
    obj = make_result('d_shared', 'DESeq2', 'default', list(fit_type = 'local'), 0.94, 0.88, 0.02)
  ),
  list(
    source_relative = 'config-028-DESeq2/worker-01/jobs-1-20/analysis/results/d2/d2--DESeq2--default.rds',
    export_relative = '028/000002.rds',
    type = 'result',
    obj = make_result('d2', 'DESeq2', 'default', list(fit_type = 'mean'), 0.86, 0.72, 0.04, include_genes = FALSE)
  )
))

# 1. Parent directory containing multiple indexed bundles -> combines into one CSV per config with MD5 check.
r1 <- run_convert(c('--source', bundles_parent, '--destination', dst, '--verify-md5'))
if (r1$status != 0L) stop(r1$output)
stopifnot(identical(sort(list.files(dst)), c('config-001-NBPSeq.csv', 'config-028-DESeq2.csv')))

df1 <- read.csv(file.path(dst, 'config-001-NBPSeq.csv'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(
  nrow(df1) == 1L,
  identical(df1$method, 'NBPSeq'),
  identical(df1$setting_norm_method, 'TMM'),
  identical(df1$result_file, 'config-001-NBPSeq/worker-01/jobs-1-20/analysis/results/d1/d1--NBPSeq--default.rds'),
  isTRUE(df1$gene_metrics_available),
  abs(df1$metric_f1 - 1) < 1e-12
)

df28 <- read.csv(file.path(dst, 'config-028-DESeq2.csv'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(
  nrow(df28) == 2L,
  setequal(df28$dataset_id, c('d_shared', 'd2')),
  identical(df28$setting_fit_type[df28$dataset_id == 'd_shared'], 'local'),
  abs(df28$metric_auc[df28$dataset_id == 'd_shared'] - 0.94) < 1e-12,
  isFALSE(df28$gene_metrics_available[df28$dataset_id == 'd2'])
)

# 2. Idempotent rerun skips already-converted files.
r2 <- run_convert(c('--source', bundles_parent, '--destination', dst))
if (r2$status != 0L) stop(r2$output)
stopifnot(grepl('0 new, 3 reused, 3 total rows', r2$output, fixed = TRUE))

# 3. --gzip writes .csv.gz files.
gz_dst <- file.path(root, 'converted_gz')
r3 <- run_convert(c('--source', b1, '--source', b2, '--destination', gz_dst, '--gzip'))
if (r3$status != 0L) stop(r3$output)
stopifnot(identical(sort(list.files(gz_dst)), c('config-001-NBPSeq.csv.gz', 'config-028-DESeq2.csv.gz')))
raw_magic <- readBin(file.path(gz_dst, 'config-001-NBPSeq.csv.gz'), what = 'raw', n = 2L)
stopifnot(identical(raw_magic, as.raw(c(0x1f, 0x8b))))

# 4. Legacy shard/batch indexed export ignores non-result rows (log/metadata).
legacy_bundle <- file.path(root, 'legacy_bundle')
write_indexed_bundle(legacy_bundle, list(
  list(
    source_relative = 'shard-001-of-001/batch-001/analysis/results/d_leg/r.rds',
    export_relative = 'shard-001-of-001/batch-001/analysis/results/abcdef.rds',
    type = 'result',
    obj = make_result('d_leg', 'edgeR.lrt', 'default', list(norm_method = 'TMM', robust = FALSE), 0.88, 0.70, 0.04)
  ),
  list(
    source_relative = 'shard-001-of-001/logs/pipeline-1.log',
    export_relative = 'shard-001-of-001/logs/pipeline-1.log',
    type = 'log',
    obj = NULL
  )
))
legacy_out <- file.path(root, 'legacy_out.csv.gz')
r4 <- run_convert(c('--source', legacy_bundle, '--destination', legacy_out, '--verify-md5'))
if (r4$status != 0L) stop(r4$output)
df_leg <- read.csv(legacy_out, stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(nrow(df_leg) == 1L, identical(df_leg$method, 'edgeR.lrt'))

# 5. --verify-md5 catches corrupted RDS files.
saveRDS(make_result('d1', 'NBPSeq', 'default', list(norm_method = 'RLE'), 0.11, 0.10, 0.90),
        file.path(b1, '001', '000001.rds'), compress = 'xz')
r5 <- run_convert(c('--source', b1, '--destination', file.path(root, 'bad_md5'), '--verify-md5'))
stopifnot(r5$status != 0L, grepl('MD5 mismatch', r5$output, fixed = TRUE))

# 6. Rejects destination inside source tree.
r6 <- run_convert(c('--source', b2, '--destination', file.path(b2, 'nested')))
stopifnot(r6$status != 0L, grepl('outside the source', r6$output, fixed = TRUE))

cat('PASS: old indexed export conversion, multi-bundle merge, gzip, MD5 verification, legacy layout, incremental skip, path safety\n')
