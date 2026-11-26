# End-to-end tests for per-config compact CSV export in scripts/result_transfer/export_results.R.
make_result <- function(dataset_id, method, setting_id, setting_args, auc, tpr, fdr,
                        include_genes = TRUE, count_model = 'negative_binomial') {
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
      count_model = count_model,
      scenario_id = paste0(count_model, '_fc2_up0.5'),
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

run_export <- function(args) {
  out <- system2(file.path(R.home('bin'), 'Rscript'),
                 c('--vanilla', 'scripts/result_transfer/export_results.R', args),
                 stdout = TRUE, stderr = TRUE)
  status <- attr(out, 'status')
  list(status = if (is.null(status)) 0L else status, output = paste(out, collapse = '\n'))
}

root <- tempfile('export-results-test-')
results_dir <- file.path(root, 'results')
v5 <- file.path(results_dir, 'assignments_100_v5')
gc <- file.path(results_dir, 'assignments_100_v5_gamma_count')
bak <- file.path(results_dir, 'assignments_100_v5_generalized_poisson_backup')
dst <- file.path(root, 'out')
dir.create(results_dir, recursive = TRUE)
on.exit(unlink(root, recursive = TRUE), add = TRUE)

# Config 001: only in assignments_100_v5 (plus an obsolete backup that must be ignored)
c1_v5 <- file.path(v5, 'config-001-NBPSeq', 'worker-01', 'jobs-1-2', 'analysis', 'results', 'd1')
c1_bak <- file.path(bak, 'config-001-NBPSeq', 'worker-01', 'jobs-1-2', 'analysis', 'results', 'd_old')
# Config 028: split across BOTH assignments_100_v5 and assignments_100_v5_gamma_count,
# with one overlapping dataset (d_shared) where gamma_count must win.
c28_v5 <- file.path(v5, 'config-028-DESeq2', 'worker-01', 'jobs-1-2', 'analysis', 'results', 'd_v5')
c28_gc <- file.path(gc, 'config-028-DESeq2', 'worker-01', 'jobs-1-2', 'analysis', 'results', 'd_gc')
# Config 065: only in assignments_100_v5_gamma_count
c65_gc <- file.path(gc, 'config-065-edgeR.lrt', 'worker-01', 'jobs-1-2', 'analysis', 'results', 'd_65')

for (d in c(c1_v5, c1_bak, c28_v5, c28_gc, c65_gc)) dir.create(d, recursive = TRUE)

f1 <- file.path(c1_v5, 'd1--NBPSeq--default.rds')
saveRDS(make_result('d1', 'NBPSeq', 'default', list(norm_method = 'TMM'), 0.91, 0.80, 0.05), f1, compress = 'xz')
saveRDS(make_result('d1', 'NBPSeq', 'tmp', list(norm_method = 'TMM'), 0.1, 0.1, 0.9),
        file.path(c1_v5, 'd1--NBPSeq--default.rds.123.tmp'))
saveRDS(make_result('d_old', 'NBPSeq', 'default', list(norm_method = 'TMM'), 0.12, 0.10, 0.90,
                    count_model = 'generalized_poisson'),
        file.path(c1_bak, 'd_old--NBPSeq--default.rds'))

saveRDS(make_result('d_v5', 'DESeq2', 'default', list(fit_type = 'parametric', cooks_cutoff = FALSE), 0.84, 0.70, 0.04),
        file.path(c28_v5, 'd_v5--DESeq2--default.rds'), compress = 'xz')
saveRDS(make_result('d_shared', 'DESeq2', 'default', list(fit_type = 'parametric', cooks_cutoff = FALSE), 0.50, 0.40, 0.20),
        file.path(c28_v5, 'd_shared--DESeq2--default.rds'), compress = 'xz')
saveRDS(make_result('d_shared', 'DESeq2', 'default', list(fit_type = 'local', cooks_cutoff = TRUE), 0.96, 0.90, 0.01),
        file.path(c28_gc, 'd_shared--DESeq2--default.rds'), compress = 'xz')
saveRDS(make_result('d_gc', 'DESeq2', 'default', list(fit_type = 'parametric', cooks_cutoff = FALSE), 0.95, 0.85, 0.02,
                    include_genes = FALSE, count_model = 'gamma_count'),
        file.path(c28_gc, 'd_gc--DESeq2--default.rds'), compress = 'xz')

saveRDS(make_result('d_65', 'edgeR.lrt', 'default', list(norm_method = 'TMM', robust = FALSE), 0.89, 0.78, 0.03),
        file.path(c65_gc, 'd_65--edgeR.lrt--default.rds'), compress = 'xz')

# 1. Passing parent results/ folder combines assignments_100_v5 + assignments_100_v5_gamma_count,
#    ignores *_generalized_poisson_backup, and writes one CSV per config.
r1 <- run_export(c('--source', results_dir, '--destination', dst))
if (r1$status != 0L) stop(r1$output)

out_files <- sort(list.files(dst))
stopifnot(identical(out_files, c('config-001-NBPSeq.csv', 'config-028-DESeq2.csv', 'config-065-edgeR.lrt.csv')))

df1 <- read.csv(file.path(dst, 'config-001-NBPSeq.csv'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(
  nrow(df1) == 1L,
  identical(df1$dataset_id, 'd1'),
  identical(df1$method, 'NBPSeq'),
  identical(df1$setting_norm_method, 'TMM'),
  isTRUE(df1$gene_metrics_available),
  abs(df1$metric_precision - 1) < 1e-12,
  abs(df1$metric_f1 - 1) < 1e-12,
  abs(df1$metric_average_precision - 1) < 1e-12,
  df1$metric_tp == 2L, df1$metric_fp == 0L, df1$metric_fn == 0L, df1$metric_tn == 2L
)

df28 <- read.csv(file.path(dst, 'config-028-DESeq2.csv'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(
  nrow(df28) == 3L,
  setequal(df28$dataset_id, c('d_v5', 'd_shared', 'd_gc')),
  # gamma_count wins over v5 for overlapping d_shared
  identical(df28$setting_fit_type[df28$dataset_id == 'd_shared'], 'local'),
  abs(df28$metric_auc[df28$dataset_id == 'd_shared'] - 0.96) < 1e-12,
  isFALSE(df28$gene_metrics_available[df28$dataset_id == 'd_gc'])
)

df65 <- read.csv(file.path(dst, 'config-065-edgeR.lrt.csv'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(nrow(df65) == 1L, identical(df65$method, 'edgeR.lrt'))

# 2. Idempotent rerun skips already-exported files and never lets v5 overwrite gamma_count.
r2 <- run_export(c('--source', results_dir, '--destination', dst))
if (r2$status != 0L) stop(r2$output)
df28_rerun <- read.csv(file.path(dst, 'config-028-DESeq2.csv'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(
  nrow(df28_rerun) == 3L,
  identical(df28_rerun$setting_fit_type[df28_rerun$dataset_id == 'd_shared'], 'local'),
  abs(df28_rerun$metric_auc[df28_rerun$dataset_id == 'd_shared'] - 0.96) < 1e-12,
  grepl('[config-001-NBPSeq] Up to date', r2$output, fixed = TRUE),
  grepl('[config-065-edgeR.lrt] Up to date', r2$output, fixed = TRUE)
)

# 3. --refresh updates changed values in place.
saveRDS(make_result('d1', 'NBPSeq', 'default', list(norm_method = 'RLE'), 0.77, 0.60, 0.10), f1, compress = 'xz')
r3 <- run_export(c('--source', results_dir, '--destination', dst, '--refresh'))
if (r3$status != 0L) stop(r3$output)
df1_refreshed <- read.csv(file.path(dst, 'config-001-NBPSeq.csv'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(
  nrow(df1_refreshed) == 1L,
  identical(df1_refreshed$setting_norm_method, 'RLE'),
  abs(df1_refreshed$metric_auc - 0.77) < 1e-12
)

# 4. --gzip writes one .csv.gz per config; multiple explicit --source flags also work.
gz_dir <- file.path(root, 'out_gz')
r4 <- run_export(c('--source', v5, '--source', gc, '--destination', gz_dir, '--gzip'))
if (r4$status != 0L) stop(r4$output)
gz_files <- sort(list.files(gz_dir))
stopifnot(identical(gz_files, c('config-001-NBPSeq.csv.gz', 'config-028-DESeq2.csv.gz', 'config-065-edgeR.lrt.csv.gz')))
raw_magic <- readBin(file.path(gz_dir, 'config-028-DESeq2.csv.gz'), what = 'raw', n = 2L)
stopifnot(identical(raw_magic, as.raw(c(0x1f, 0x8b))))
df28_gz <- read.csv(file.path(gz_dir, 'config-028-DESeq2.csv.gz'), stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(nrow(df28_gz) == 3L, setequal(df28_gz$dataset_id, c('d_v5', 'd_shared', 'd_gc')))

# 5. Multiple configs reject an explicit .csv/.csv.gz file destination; single config allows it.
r5_bad <- run_export(c('--source', results_dir, '--destination', file.path(root, 'all.csv.gz')))
stopifnot(r5_bad$status != 0L, grepl('Multiple configs found', r5_bad$output, fixed = TRUE))

single_gz <- file.path(root, 'only_65.csv.gz')
r5_ok <- run_export(c('--source', file.path(gc, 'config-065-edgeR.lrt'), '--destination', single_gz))
if (r5_ok$status != 0L) stop(r5_ok$output)
stopifnot(file.exists(single_gz), nrow(read.csv(single_gz, stringsAsFactors = FALSE)) == 1L)

# 6. Legacy shard/batch layout works.
legacy_src <- file.path(root, 'legacy')
legacy_dir <- file.path(legacy_src, 'shard-001-of-001', 'batch-001', 'analysis', 'results')
dir.create(legacy_dir, recursive = TRUE)
saveRDS(make_result('d_leg', 'edgeR.lrt', 'default', list(norm_method = 'TMM', robust = FALSE), 0.88, 0.70, 0.04),
        file.path(legacy_dir, 'd_leg--edgeR.lrt--default.rds'))
legacy_out <- file.path(root, 'legacy_results.csv')
r6 <- run_export(c('--source', legacy_src, '--destination', legacy_out))
if (r6$status != 0L) stop(r6$output)
df_leg <- read.csv(legacy_out, stringsAsFactors = FALSE, check.names = FALSE, na.strings = '')
stopifnot(nrow(df_leg) == 1L, identical(df_leg$method, 'edgeR.lrt'))

# 7. Rejects destination inside source tree.
r7 <- run_export(c('--source', results_dir, '--destination', file.path(gc, 'nested_out')))
stopifnot(r7$status != 0L, grepl('outside the source', r7$output, fixed = TRUE))

cat('PASS: per-config CSV/gzip export, v5 + gamma_count merge, backup excluded, precedence, incremental skip/refresh, legacy layout, path safety\n')
