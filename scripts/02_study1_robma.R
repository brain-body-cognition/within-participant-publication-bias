#!/usr/bin/env Rscript
# Study 1 RoBMA simulations (main ensemble, Supplement S3 bridge-sampling check,
# and Supplement S3 five-variant SE check).
# Requires JAGS >= 4.3.1 and the modified RoBMA 4.0 fork (https://github.com/shanelindsay/RoBMA).
#
# Run from the release root:
#   Rscript scripts/02_study1_robma.R --mode ensemble [--cores 8] [--reps 100]
#   Rscript scripts/02_study1_robma.R --mode bridge   [--cores 8] [--reps 20]
#   Rscript scripts/02_study1_robma.R --mode variants [--cores 8] [--reps 30]

suppressPackageStartupMessages(library(parallel))
source("R/methods.R")
require_release_root()

parse_args <- function(args) {
  opts <- list(mode = "ensemble", cores = max(1L, detectCores() - 1L), reps = NA_integer_)
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--mode") {
      opts$mode <- args[i + 1L]; i <- i + 2L
    } else if (args[i] == "--cores") {
      opts$cores <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (args[i] == "--reps") {
      opts$reps <- as.integer(args[i + 1L]); i <- i + 2L
    } else {
      stop("Unknown argument: ", args[i])
    }
  }
  stopifnot(opts$mode %in% c("ensemble", "bridge", "variants"))
  if (is.na(opts$reps)) {
    opts$reps <- c(ensemble = 100L, bridge = 20L, variants = 30L)[[opts$mode]]
  }
  stopifnot(is.finite(opts$cores), opts$cores >= 1L, is.finite(opts$reps), opts$reps >= 1L)
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
out_dir <- "outputs/simulation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# One-sample literature generator shared across all three RoBMA modes.
robma_grid <- expand.grid(mu = c(0, 0.4, 0.8, 1.2), retain = c(1, 0.1))

one_sample_batch <- function(m, mu, tau) {
  n <- sample(10:40, m, replace = TRUE)
  delta <- rnorm(m, mu, tau)
  s2 <- rchisq(m, n - 1) / (n - 1)
  md <- rnorm(m, delta, sqrt(1 / n))
  g <- hedges_J(n - 1) * md / sqrt(s2)
  data.frame(
    n = n, yi = g,
    sei = sqrt(1 / n + g^2 / (2 * n)),
    design_precision = sqrt(1 / n),
    p = pt(md / sqrt(s2 / n), n - 1, lower.tail = FALSE)
  )
}

generate_robma_lit <- function(cond, rep_id) {
  seed <- 20261116L + 1000L * cond + rep_id
  set.seed(seed)
  d <- NULL
  while (is.null(d) || nrow(d) < 40L) {
    batch <- one_sample_batch(400L, robma_grid$mu[cond], 0.3)
    keep <- runif(nrow(batch)) < ifelse(batch$p < 0.05, 1, robma_grid$retain[cond])
    d <- rbind(d, batch[keep, ])
  }
  list(data = d[seq_len(40L), ], seed = seed)
}

# ---------------------------------------------------------------------------
# Mode 1: Main ensemble simulation (Figure 5)
# ---------------------------------------------------------------------------

if (opts$mode == "ensemble") {
  tasks <- expand.grid(cond = seq_len(nrow(robma_grid)), rep = seq_len(opts$reps))
  run_task <- function(idx) {
    cond <- tasks$cond[idx]; rep_id <- tasks$rep[idx]
    lit <- generate_robma_lit(cond, rep_id)
    res <- rbind(
      fit_robma(lit$data, "conventional", lit$seed, "positive", robma_default_sampling),
      fit_robma(lit$data, "design", lit$seed, "positive", robma_default_sampling)
    )
    res$mu_true <- robma_grid$mu[cond]
    res$retain <- robma_grid$retain[cond]
    res$rep <- rep_id
    res
  }
  raw <- do.call(rbind, mclapply(seq_len(nrow(tasks)), run_task, mc.cores = opts$cores, mc.preschedule = FALSE))
  raw$P_PET_PEESE <- raw$P_PET + raw$P_PEESE
  key <- c("mu_true", "retain", "precision")
  summ <- do.call(rbind, lapply(split(raw, raw[key], drop = TRUE), function(x) {
    data.frame(
      mu_true = x$mu_true[1], retain = x$retain[1], precision = x$precision[1], reps = nrow(x),
      mean_estimate = mean(x$mu_mean),
      bias = mean(x$mu_mean) - x$mu_true[1],
      rmse = sqrt(mean((x$mu_mean - x$mu_true[1])^2)),
      coverage = mean(x$mu_lower <= x$mu_true[1] & x$mu_upper >= x$mu_true[1]),
      mean_conditional = mean(x$mu_conditional_mean, na.rm = TRUE),
      mean_P_PET_PEESE = mean(x$P_PET_PEESE),
      mean_P_selection = mean(x$P_selection),
      mean_P_none = mean(x$P_no_adjustment),
      median_BF_bias = median(x$BF_bias),
      share_BF_bias_over_3 = mean(x$BF_bias > 3),
      share_BF_bias_over_10 = mean(x$BF_bias > 10),
      median_BF10_effect = median(x$BF10_effect),
      share_BF10_over_3 = mean(x$BF10_effect > 3),
      convergence_warnings = mean(x$convergence_warning),
      stringsAsFactors = FALSE
    )
  }))
  summ <- summ[order(summ$retain, summ$precision, summ$mu_true), ]
  write.csv(summ, file.path(out_dir, "robma_summary.csv"), row.names = FALSE)
  message("Wrote ", file.path(out_dir, "robma_summary.csv"))
}

# ---------------------------------------------------------------------------
# Mode 2: Separately fitted bridge-sampled models vs ensemble (Table S2)
# ---------------------------------------------------------------------------

if (opts$mode == "bridge") {
  suppressPackageStartupMessages(library(RoBMA))
  conds <- which(robma_grid$retain == 1 & robma_grid$mu %in% c(0.8, 1.2))
  tasks <- expand.grid(cond = conds, rep = seq_len(opts$reps))

  run_bridge <- function(idx) {
    cond <- tasks$cond[idx]; rep_id <- tasks$rep[idx]
    lit <- generate_robma_lit(cond, rep_id)
    d <- lit$data; seed <- lit$seed

    ens_ref <- RoBMA(yi = d$yi, sei = d$sei, measure = "SMD", effect_direction = "positive",
                     sample = 100, burnin = 50, adapt = 50, chains = 2, silent = TRUE, seed = seed)
    pm <- ens_ref$priors$outcome$mu
    pt_ <- ens_ref$priors$outcome$tau
    pb <- ens_ref$priors$outcome$bias
    bias_w <- attr(pb, "prior_weights")
    bias_w <- ifelse(seq_along(bias_w) == 1, 0.5, 0.5 * bias_w / sum(bias_w[-1]))
    bias_lab <- c("none", paste0("selection", 1:6), "PET", "PEESE")
    sp <- list(sample = 5000, burnin = 2000, adapt = 500, chains = 4, silent = TRUE, seed = seed)

    bridge_rows <- list()
    for (prec in c("conventional", "design")) {
      for (e in 1:2) for (h in 1:2) for (b in seq_along(pb)) {
        if (e == 1 && h == 1 && b == 1) {
          logml <- sum(dnorm(d$yi, 0, d$sei, log = TRUE))
          mu_m <- 0
        } else {
          fun <- if (b == 1) brma else if (b <= 7) bselmodel else if (b == 8) bPET else bPEESE
          args <- c(list(yi = d$yi, sei = d$sei, measure = "SMD",
                         prior_effect = pm[[e]], prior_heterogeneity = pt_[[h]]), sp)
          if (b > 1) { args$prior_bias <- pb[[b]]; args$effect_direction <- "positive" }
          if (prec == "design") args$sei_bias <- d$design_precision
          fit_b <- add_marglik(do.call(fun, args))
          draws <- do.call(rbind, lapply(fit_b$fit$mcmc, as.matrix))
          logml <- fit_b$marglik$logml
          mu_m <- if ("mu" %in% colnames(draws)) mean(draws[, "mu"]) else 0
        }
        bridge_rows[[length(bridge_rows) + 1L]] <- data.frame(
          precision = prec, bias = bias_lab[b], prior = 0.25 * bias_w[b],
          logml = logml, mu_mean = mu_m, stringsAsFactors = FALSE
        )
      }
    }
    bdf <- do.call(rbind, bridge_rows)
    ens_df <- rbind(
      fit_robma(d, "conventional", seed, "positive", robma_default_sampling),
      fit_robma(d, "design", seed, "positive", robma_default_sampling)
    )

    do.call(rbind, lapply(c("conventional", "design"), function(prec) {
      z <- bdf[bdf$precision == prec & is.finite(bdf$logml), ]
      lw <- log(z$prior) + z$logml
      w <- exp(lw - max(lw)); w <- w / sum(w)
      is_bias <- z$bias != "none"
      er <- ens_df[ens_df$precision == prec, ]
      data.frame(
        mu_true = robma_grid$mu[cond], precision = prec, rep = rep_id,
        BF_bias_bridge = sum(w[is_bias]) / sum(w[!is_bias]),
        BF_bias_ensemble = er$BF_bias,
        P_PET_PEESE_bridge = sum(w[z$bias %in% c("PET", "PEESE")]),
        P_PET_PEESE_ensemble = er$P_PET + er$P_PEESE,
        P_selection_bridge = sum(w[grepl("selection", z$bias)]),
        P_selection_ensemble = er$P_selection,
        mu_mean_bridge = sum(w * z$mu_mean),
        mu_mean_ensemble = er$mu_mean,
        convergence_warning = er$convergence_warning,
        stringsAsFactors = FALSE
      )
    }))
  }

  lit_df <- do.call(rbind, mclapply(seq_len(nrow(tasks)), run_bridge, mc.cores = opts$cores, mc.preschedule = FALSE))
  summ <- do.call(rbind, lapply(split(lit_df, list(lit_df$mu_true, lit_df$precision), drop = TRUE), function(z) {
    data.frame(
      mu_true = z$mu_true[1], precision = z$precision[1], literatures = nrow(z),
      bias_BF_over_3_bridge = mean(z$BF_bias_bridge > 3),
      bias_BF_over_3_ensemble = mean(z$BF_bias_ensemble > 3),
      median_bias_BF_bridge = median(z$BF_bias_bridge),
      P_PET_PEESE_bridge = mean(z$P_PET_PEESE_bridge),
      P_PET_PEESE_ensemble = mean(z$P_PET_PEESE_ensemble),
      P_selection_bridge = mean(z$P_selection_bridge),
      P_selection_ensemble = mean(z$P_selection_ensemble),
      estimate_bridge = mean(z$mu_mean_bridge),
      estimate_ensemble = mean(z$mu_mean_ensemble),
      ensemble_flagged = mean(z$convergence_warning),
      agree_on_BF_over_3 = mean((z$BF_bias_bridge > 3) == (z$BF_bias_ensemble > 3)),
      stringsAsFactors = FALSE
    )
  }))
  summ <- summ[order(summ$precision != "conventional", summ$mu_true), ]
  write.csv(summ, file.path(out_dir, "robma_bridge_summary.csv"), row.names = FALSE)
  message("Wrote ", file.path(out_dir, "robma_bridge_summary.csv"))
}

# ---------------------------------------------------------------------------
# Mode 3: Five SE variants in RoBMA (Table S3)
# ---------------------------------------------------------------------------

if (opts$mode == "variants") {
  conds <- which((robma_grid$mu == 0.8 & robma_grid$retain %in% c(1, 0.1)) |
                 (robma_grid$mu == 1.2 & robma_grid$retain == 1))
  tasks <- expand.grid(cond = conds, rep = seq_len(opts$reps))

  run_variants <- function(idx) {
    cond <- tasks$cond[idx]; rep_id <- tasks$rep[idx]
    lit <- generate_robma_lit(cond, rep_id)
    d <- lit$data; seed <- lit$seed

    gbar <- as.numeric(rma(d$yi, d$sei^2, method = "REML")$b)
    for (it in 1:2) gbar <- as.numeric(rma(d$yi, 1 / d$n + gbar^2 / (2 * d$n), method = "REML")$b)

    d_mv <- d; d_mv$sei <- sqrt(1 / d$n + gbar^2 / (2 * d$n))
    d_ns <- d; d_ns$sei <- sqrt(1 / d$n)
    d_vt <- d; d_vt$yi <- sqrt(2) * asinh(d$yi / sqrt(2)); d_vt$sei <- sqrt(1 / d$n)

    fits <- list(
      conventional = fit_robma(d, "conventional", seed, "positive", robma_default_sampling),
      design       = fit_robma(d, "design", seed, "positive", robma_default_sampling),
      meanvar      = fit_robma(d_mv, "conventional", seed, "positive", robma_default_sampling),
      nullse       = fit_robma(d_ns, "conventional", seed, "positive", robma_default_sampling),
      vst          = fit_robma(d_vt, "conventional", seed, "positive", robma_default_sampling,
                               back = function(h) sqrt(2) * sinh(h / sqrt(2)))
    )
    do.call(rbind, lapply(names(fits), function(vn) {
      r <- fits[[vn]]
      r$variant <- vn
      r$mu_true <- robma_grid$mu[cond]
      r$retain <- robma_grid$retain[cond]
      r$rep <- rep_id
      r
    }))
  }

  vdf <- do.call(rbind, mclapply(seq_len(nrow(tasks)), run_variants, mc.cores = opts$cores, mc.preschedule = FALSE))
  vorder <- c("conventional", "design", "meanvar", "nullse", "vst")
  summ <- do.call(rbind, lapply(split(vdf, list(vdf$mu_true, vdf$retain, vdf$variant), drop = TRUE), function(z) {
    data.frame(
      mu_true = z$mu_true[1], retain = z$retain[1], variant = z$variant[1], reps = nrow(z),
      estimate = mean(z$mu_mean),
      P_PET_PEESE = mean(z$P_PET + z$P_PEESE),
      P_selection = mean(z$P_selection),
      P_none = mean(z$P_no_adjustment),
      share_BF_bias_over_3 = mean(z$BF_bias > 3),
      convergence_warnings = mean(z$convergence_warning),
      stringsAsFactors = FALSE
    )
  }))
  summ <- summ[order(-summ$retain, summ$mu_true, match(summ$variant, vorder)), ]
  write.csv(summ, file.path(out_dir, "robma_variants_summary.csv"), row.names = FALSE)
  message("Wrote ", file.path(out_dir, "robma_variants_summary.csv"))
}
