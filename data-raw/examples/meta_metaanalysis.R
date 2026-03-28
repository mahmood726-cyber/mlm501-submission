## Full meta-metaanalysis pipeline
## - Summarizes each analysis_id via random-effects meta-analysis
## - Pools analysis-level summaries across analyses (meta-metaanalysis)
## - Outputs CSVs under inst/extdata for each coherent cohort (outcome_type x measure)

suppressWarnings(suppressMessages({
  ok_pkg <- requireNamespace("MLM501", quietly = TRUE)
  if (ok_pkg) {
    library(MLM501)
  } else {
    # Fallback: source local R/ files so functions are available without installing the package
    rdir <- file.path("R")
    if (!dir.exists(rdir)) stop("Cannot find R/ directory for sourcing package functions.")
    rfiles <- list.files(rdir, pattern = "\\.R$", full.names = TRUE)
    for (rf in rfiles) {
      txt <- readLines(rf, encoding = "UTF-8", warn = FALSE)
      if (length(txt)) txt[1] <- sub("^\ufeff", "", txt[1])
      expr <- try(parse(text = txt), silent = TRUE)
      if (inherits(expr, "try-error")) stop(sprintf("Failed to parse %s", rf))
      eval(expr, envir = .GlobalEnv)
    }
  }
  library(metafor)
  library(stats)
  has_club <- requireNamespace("clubSandwich", quietly = TRUE)
}))

# Ensure read_mlm_effects works when not installed as a package
read_mlm_effects <- (function(orig) {
  function() {
    # Try package path if available, else fallback to inst/extdata
    p <- tryCatch(system.file("extdata", "mlm_effects.csv", package = "MLM501"), error = function(e) "")
    if (!nzchar(p)) p <- file.path("inst","extdata","mlm_effects.csv")
    if (!file.exists(p)) stop("mlm_effects.csv not found. Run data-raw/import_cochrane501.R.")
    utils::read.csv(p, stringsAsFactors = FALSE)
  }
})(read_mlm_effects)

# Optional but helpful if available
.has_dplyr <- requireNamespace("dplyr", quietly = TRUE)
if (.has_dplyr) {
  dplyr <- asNamespace("dplyr")
}

out_dir <- file.path("inst","extdata")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df <- read_mlm_effects()

# Keep only valid effects
df <- df[is.finite(df$TE) & is.finite(df$seTE) & df$seTE > 0, , drop = FALSE]

# Identify coherent cohorts (pairs of outcome_type and measure)
cohorts <- unique(df[, c("outcome_type","measure")])
cohorts <- cohorts[stats::complete.cases(cohorts), , drop = FALSE]

summarize_analysis <- function(d) {
  # d: data.frame for a single analysis_id with columns TE, seTE
  yi <- d$TE
  vi <- d$seTE^2
  if (!all(is.finite(yi)) || !all(is.finite(vi))) return(NULL)
  if (length(yi) < 2) {
    # With 1 study, treat as fixed-effect summary
    est <- yi[1]
    sei <- sqrt(vi[1])
    tau2 <- NA_real_
  } else {
    fit <- try(metafor::rma.uni(yi = yi, vi = vi, method = "REML"), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
    est <- as.numeric(fit$b[1,1])
    sei <- as.numeric(fit$se)
    tau2 <- as.numeric(fit$tau2)
  }
  data.frame(
    k = length(yi),
    yi = est,
    sei = sei,
    tau2_within = tau2,
    stringsAsFactors = FALSE
  )
}

for (i in seq_len(nrow(cohorts))) {
  oc <- cohorts$outcome_type[i]
  ms <- cohorts$measure[i]
  message("Processing cohort ", oc, " / ", ms)

  dcoh <- df[df$outcome_type == oc & df$measure == ms, , drop = FALSE]
  if (!nrow(dcoh)) next

  # Group by analysis_id and compute per-analysis summaries
  anal_file <- file.path(out_dir, sprintf("meta_meta_summaries_%s_%s.csv", oc, ms))
  if (file.exists(anal_file)) {
    anal_sum <- utils::read.csv(anal_file, stringsAsFactors = FALSE)
    message("Reusing ", anal_file)
  } else {
    if (.has_dplyr) {
      by_analysis <- dplyr$group_by(dcoh, .data$review_id, .data$analysis_id)
      summ_list <- dplyr$group_split(by_analysis)
    } else {
      # Fallback split
      summ_list <- split(dcoh, list(dcoh$review_id, dcoh$analysis_id), drop = TRUE)
    }
    res_list <- list()
    for (j in seq_along(summ_list)) {
      d <- summ_list[[j]]
      if (!nrow(d)) next
      sa <- summarize_analysis(d)
      if (is.null(sa)) next
      sa$review_id <- as.character(d$review_id[1])
      sa$analysis_id <- as.character(d$analysis_id[1])
      res_list[[length(res_list)+1]] <- sa
    }
    if (!length(res_list)) {
      warning("No analysis-level summaries for ", oc, " / ", ms)
      next
    }
    anal_sum <- do.call(rbind, res_list)
    utils::write.csv(anal_sum, anal_file, row.names = FALSE)
    message("Wrote ", anal_file)
  }

  # Meta-metaanalysis across analyses; random intercept by review
  yiA <- anal_sum$yi
  viA <- anal_sum$sei^2
  rid <- factor(anal_sum$review_id)
  # Primary model: multilevel REML (random intercept by review)
  mm_mv_reml <- try(metafor::rma.mv(yi = yiA, V = viA, random = ~ 1 | rid, method = "REML"), silent = TRUE)
  # Unilevel REML & DL for sensitivity
  mm_uni_reml <- try(metafor::rma.uni(yi = yiA, vi = viA, method = "REML"), silent = TRUE)
  mm_uni_dl   <- try(metafor::rma.uni(yi = yiA, vi = viA, method = "DL"),   silent = TRUE)

  # Helper to extract summary row from a fitted model
  .row_from_fit <- function(fit, label) {
    if (inherits(fit, "try-error")) return(NULL)
    est <- as.numeric(fit$b[1,1])
    se  <- as.numeric(fit$se)
    z   <- est / se
    p   <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
    ci_lo <- est - 1.96 * se
    ci_hi <- est + 1.96 * se
    tau2 <- suppressWarnings(if (!is.null(fit$tau2)) as.numeric(fit$tau2) else NA_real_)
    QE <- suppressWarnings(if (!is.null(fit$QE)) as.numeric(fit$QE) else NA_real_)
    QEp <- suppressWarnings(if (!is.null(fit$QEp)) as.numeric(fit$QEp) else NA_real_)
    data.frame(method = label, estimate = est, SE = se, z = z, p = p,
               ci_lower = ci_lo, ci_upper = ci_hi, tau2_between = tau2, QE = QE, QEp = QEp,
               stringsAsFactors = FALSE)
  }

  sens_rows <- list(
    .row_from_fit(mm_mv_reml,  "mv_REML"),
    .row_from_fit(mm_uni_reml, "uni_REML"),
    .row_from_fit(mm_uni_dl,   "uni_DL")
  )
  sens_rows <- sens_rows[!vapply(sens_rows, is.null, logical(1))]
  if (!length(sens_rows)) {
    warning("Meta-metaanalysis failed for ", oc, " / ", ms)
    next
  }
  sens <- do.call(rbind, sens_rows)

  # Robust variance (cluster-robust SEs) on the multilevel model if available
  if (exists("has_club") && isTRUE(has_club) && !inherits(mm_mv_reml, "try-error")) {
    rid_vec <- as.factor(anal_sum$review_id)
    rob <- try(clubSandwich::coef_test(mm_mv_reml, vcov = "CR2", cluster = rid_vec), silent = TRUE)
    if (!inherits(rob, "try-error")) {
      rob_se <- as.numeric(rob$SE[1])
      rob_t  <- as.numeric(rob$tstat[1])
      rob_p  <- as.numeric(rob$p_Satt[1])
      sens$robust_SE <- NA_real_
      sens$robust_t <- NA_real_
      sens$robust_p <- NA_real_
      sens$robust_SE[sens$method == "mv_REML"] <- rob_se
      sens$robust_t[sens$method == "mv_REML"] <- rob_t
      sens$robust_p[sens$method == "mv_REML"] <- rob_p
    }
  }

  # Save primary result (mv_REML) in the original results file for backward compatibility
  primary <- sens[sens$method == "mv_REML", , drop = FALSE]
  if (!nrow(primary)) primary <- sens[1, , drop = FALSE]
  res <- data.frame(
    outcome_type = oc,
    measure = ms,
    n_analyses = nrow(anal_sum),
    k_total = sum(anal_sum$k),
    estimate = primary$estimate[1],
    SE = primary$SE[1],
    z = primary$z[1],
    p = primary$p[1],
    ci_lower = primary$ci_lower[1],
    ci_upper = primary$ci_upper[1],
    tau2_between = primary$tau2_between[1],
    QE = primary$QE[1],
    QEp = primary$QEp[1],
    stringsAsFactors = FALSE
  )
  res_file <- file.path(out_dir, sprintf("meta_meta_results_%s_%s.csv", oc, ms))
  utils::write.csv(res, res_file, row.names = FALSE)
  message("Wrote ", res_file)

  # Save sensitivity table
  sens_file <- file.path(out_dir, sprintf("meta_meta_sensitivity_%s_%s.csv", oc, ms))
  utils::write.csv(sens, sens_file, row.names = FALSE)
  message("Wrote ", sens_file)

  # Egger's regression for small-study effects (use unilevel REML fit if available)
  egger_file <- file.path(out_dir, sprintf("meta_meta_egger_%s_%s.csv", oc, ms))
  egger_out <- NULL
  if (!inherits(mm_uni_reml, "try-error")) {
    eg <- try(metafor::regtest(mm_uni_reml, model = "rma"), silent = TRUE)
    if (!inherits(eg, "try-error")) {
      egger_out <- data.frame(
        outcome_type = oc, measure = ms,
        z = as.numeric(eg$zval), p = as.numeric(eg$pval),
        stringsAsFactors = FALSE
      )
      utils::write.csv(egger_out, egger_file, row.names = FALSE)
      message("Wrote ", egger_file)
    }
    # Funnel plot
    png(file.path(out_dir, sprintf("funnel_%s_%s.png", oc, ms)), width = 900, height = 700, res = 120)
    try(metafor::funnel(mm_uni_reml, xlab = sprintf("Effect (%s)", ms), main = sprintf("Funnel: %s / %s", oc, ms)), silent = TRUE)
    grDevices::dev.off()
  }

  # Minimal markdown report per cohort
  rep_file <- file.path(out_dir, sprintf("meta_meta_report_%s_%s.md", oc, ms))
  lines <- c(
    sprintf("# Meta–Metaanalysis Report: %s / %s", oc, ms),
    "",
    sprintf("- Analyses: %d", nrow(anal_sum)),
    sprintf("- Total effects (k): %d", sum(anal_sum$k)),
    sprintf("- Primary (mv_REML): est = %.6f, SE = %.6f, 95%% CI [%.6f, %.6f], p = %.3g",
            res$estimate, res$SE, res$ci_lower, res$ci_upper, res$p),
    if ("robust_p" %in% names(sens) && any(sens$method == "mv_REML")) {
      rp <- sens$robust_p[sens$method == "mv_REML"][1]
      if (!is.na(rp)) sprintf("- Robust (CR2) p (cluster=review_id): %.3g", rp) else NULL
    } else NULL,
    "- Sensitivity methods included: ",
    paste0("  ", paste(sens$method, collapse = ", ")),
    if (!is.null(egger_out)) sprintf("- Egger's test: z = %.3f, p = %.3g", egger_out$z, egger_out$p) else "- Egger's test: not available",
    sprintf("- Funnel plot: funnel_%s_%s.png", oc, ms)
  )
  writeLines(lines[!is.na(lines)], rep_file)
}

message("Meta-metaanalysis complete. Check inst/extdata for outputs.")
