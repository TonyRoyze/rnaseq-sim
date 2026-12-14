source("scripts/de_analysis/method_settings.R")
source("scripts/simulation_pipeline/resume.R")

settings <- make_method_settings("core")
get_setting <- function(method, setting_id) {
  matches <- Filter(function(s) identical(s$method, method) && identical(s$setting_id, setting_id), settings)
  stopifnot(length(matches) == 1L)
  matches[[1L]]
}

deseq_default <- get_setting("DESeq", "default")
deseq2_default <- get_setting("DESeq2", "default")
deseq2_poscounts <- get_setting("DESeq2", "size_factor-poscounts")
deseq2_iterate <- get_setting("DESeq2", "size_factor-iterate")
absseq_default <- get_setting("ABSSeq", "package-default")
absseq_total <- get_setting("ABSSeq", "norm_method-total")
nbpseq_default <- get_setting("NBPSeq", "default")
ttest_rle <- get_setting("T.test", "norm_method-RLE")
ttest_default <- get_setting("T.test", "default")

# DESeq dispersion estimation failures
r1 <- unsupported_analysis_reason(
  simpleError("DESeq dispersion estimation: Parametric dispersion fit failed. Try a local fit and/or a pooled estimation. (See '?estimateDispersions')"),
  deseq_default
)
r2 <- unsupported_analysis_reason(
  simpleError("DESeq dispersion estimation: object 'fit' not found"),
  deseq_default
)
r3 <- unsupported_analysis_reason(
  simpleError("DESeq dispersion estimation: missing value where TRUE/FALSE needed"),
  deseq_default
)
stopifnot(
  startsWith(r1, "Dispersion model unsupported: "),
  startsWith(r2, "Dispersion model unsupported: "),
  startsWith(r3, "Dispersion model unsupported: "),
  # Non-dispersion DESeq stages stay retryable failed errors
  is.null(unsupported_analysis_reason(simpleError("DESeq size factors: missing value where TRUE/FALSE needed"), deseq_default)),
  is.null(unsupported_analysis_reason(simpleError("DESeq negative binomial test: object 'fit' not found"), deseq_default)),
  is.null(unsupported_analysis_reason(simpleError("cannot open the connection"), deseq_default))
)

# DESeq2 dispersion collapse (including multi-line message normalization) and iterate non-convergence
deseq2_multiline <- paste(
  "all gene-wise dispersion estimates are within 2 orders of magnitude",
  "  from the minimum value, and so the standard curve fitting techniques will not work.",
  sep = "\n"
)
r4 <- unsupported_analysis_reason(simpleError(deseq2_multiline), deseq2_default)
r5 <- unsupported_analysis_reason(simpleError(deseq2_multiline), deseq2_poscounts)
r6 <- unsupported_analysis_reason(simpleError("iterative size factor normalization did not converge"), deseq2_iterate)
r7 <- unsupported_analysis_reason(simpleError("iterative size factor normalization did not converge within an iteration"), deseq2_iterate)
stopifnot(
  startsWith(r4, "Dispersion model unsupported: "),
  !grepl("\n", r4, fixed = TRUE),
  startsWith(r5, "Dispersion model unsupported: "),
  startsWith(r6, "Size-factor estimation did not converge: "),
  startsWith(r7, "Size-factor estimation did not converge: "),
  # Iterate convergence message should not match non-iterate settings
  is.null(unsupported_analysis_reason(simpleError("iterative size factor normalization did not converge"), deseq2_default)),
  is.null(unsupported_analysis_reason(simpleError("cannot allocate vector of size 10 Gb"), deseq2_iterate))
)

# ABSSeq dispersion failures
r8 <- unsupported_analysis_reason(simpleError("All dispersions is <= 0! The program stops!"), absseq_default)
r9 <- unsupported_analysis_reason(simpleError("newsplit: out of vertex space"), absseq_default)
r10 <- unsupported_analysis_reason(simpleError("missing value where TRUE/FALSE needed"), absseq_total)
stopifnot(
  startsWith(r8, "Dispersion model unsupported: "),
  startsWith(r9, "Dispersion model unsupported: "),
  startsWith(r10, "Dispersion model unsupported: "),
  is.null(unsupported_analysis_reason(simpleError("cannot open the connection"), absseq_default))
)

# NBPSeq pi0 estimation failure
r11 <- unsupported_analysis_reason(
  simpleError("ERROR: The estimated pi0 <= 0. Check that you have valid p-values or use a different range of lambda."),
  nbpseq_default
)
r11b <- unsupported_analysis_reason(
  simpleError("missing or infinite values in inputs are not allowed"),
  nbpseq_default
)
stopifnot(
  startsWith(r11, "P-value/q-value estimation unsupported: "),
  startsWith(r11b, "P-value/q-value estimation unsupported: "),
  is.null(unsupported_analysis_reason(simpleError("ERROR: The estimated pi0 <= 0"), deseq2_default)),
  is.null(unsupported_analysis_reason(simpleError("missing or infinite values in inputs are not allowed"), deseq2_default))
)

# T.test constant-variance failure (e.g. RLE single-gene cancellation with 1-ULP jitter)
r12 <- unsupported_analysis_reason(simpleError("data are essentially constant"), ttest_rle)
r13 <- unsupported_analysis_reason(simpleError("data are essentially constant"), ttest_default)
stopifnot(
  startsWith(r12, "Test unsupported: "),
  startsWith(r13, "Test unsupported: "),
  is.null(unsupported_analysis_reason(simpleError("data are essentially constant"), deseq2_default)),
  is.null(unsupported_analysis_reason(simpleError("cannot open the connection"), ttest_rle))
)

# Manifest with mixed complete + unsupported rows completes batch cleanly
batch <- tempfile()
dir.create(file.path(batch, "analysis"), recursive = TRUE)
saveRDS(list(start = 1, end = 2, stage = "both"), file.path(batch, "complete.rds"))
ok_rds <- file.path(batch, "analysis", "ok.rds")
saveRDS(list(ok = TRUE), ok_rds)
manifest <- data.frame(
  status = c("complete", "unsupported", "unsupported"),
  output_file = c(ok_rds, "never-written-1.rds", "never-written-2.rds"),
  error = c("", r1, r6),
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(batch, "analysis", "manifest.csv"), row.names = FALSE)
stopifnot(assignment_batch_complete(batch, 1, 2, "both"))
unlink(batch, recursive = TRUE)

cat("PASS: deterministic analysis breakdown classification as unsupported\n")
