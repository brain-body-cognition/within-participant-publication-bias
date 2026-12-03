#!/usr/bin/env Rscript
# Study 1 Monte Carlo simulations, large-sample limits, and supporting checks.
# Run from the release root:
#   Rscript scripts/01_study1_simulation.R [--cores 8] [--reps 1000] [--checks-only]

suppressPackageStartupMessages(library(parallel))
source("R/methods.R")
require_release_root()

parse_args <- function(args) {
  opts <- list(cores = max(1L, detectCores() - 1L), reps = 1000L, checks_only = FALSE)
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--cores") {
      opts$cores <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (args[i] == "--reps") {
      opts$reps <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (args[i] == "--checks-only") {
      opts$checks_only <- TRUE; i <- i + 1L
    } else {
      stop("Unknown argument: ", args[i])
    }
  }
  stopifnot(is.finite(opts$cores), opts$cores >= 1L, is.finite(opts$reps), opts$reps >= 1L)
  opts
}

opts <- parse_args(commandArgs(trailingOnly = TRUE))
out_dir <- "outputs/simulation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Literature generator
# ---------------------------------------------------------------------------

gen_studies <- function(m, design, mu, tau, n_min, n_max, rho = 0.8) {
  n <- if (n_min == n_max) rep(n_min, m) else sample(n_min:n_max, m, replace = TRUE)
  delta <- rnorm(m, mu, tau)
  rhat <- NA_real_
  if (design == "Two groups") {
    s2 <- rchisq(m, 2 * n - 2) / (2 * n - 2)
    md <- rnorm(m, delta, sqrt(2 / n))
    g <- hedges_J(2 * n - 2) * md / sqrt(s2)
    v <- 2 / n + g^2 / (4 * n)
    prec <- sqrt(2 / n)
    t_val <- md / sqrt(s2 * 2 / n)
    p_val <- pt(t_val, 2 * n - 2, lower.tail = FALSE)
  } else if (design == "One sample") {
    s2 <- rchisq(m, n - 1) / (n - 1)
    md <- rnorm(m, delta, sqrt(1 / n))
    g <- hedges_J(n - 1) * md / sqrt(s2)
    v <- 1 / n + g^2 / (2 * n)
    prec <- sqrt(1 / n)
    t_val <- md / sqrt(s2 / n)
    p_val <- pt(t_val, n - 1, lower.tail = FALSE)
  } else if (design == "Paired") {
    nu <- n - 1
    a <- sqrt(rchisq(m, nu))
    z <- rnorm(m)
    cc <- sqrt(rchisq(m, nu - 1))
    ss <- sqrt(1 - rho^2)
    s11 <- a^2 / nu
    s12 <- (rho * a^2 + ss * a * z) / nu
    s22 <- (rho^2 * a^2 + 2 * rho * ss * a * z + ss^2 * (z^2 + cc^2)) / nu
    rhat <- s12 / sqrt(s11 * s22)
    md <- rnorm(m, delta, sqrt(2 * (1 - rho) / n))
    g <- hedges_J(n - 1) * md / sqrt((s11 + s22) / 2)
    prec <- sqrt(2 * (1 - rhat) / n)
    v <- hedges_J(n - 1)^2 * (prec^2 + g^2 / (2 * n))
    t_val <- md / sqrt((s11 + s22 - 2 * s12) / n)
    p_val <- pt(t_val, n - 1, lower.tail = FALSE)
  } else {
    stop("Unknown design: ", design)
  }
  data.frame(n = n, g = g, v = v, se = sqrt(v), prec = prec, rhat = rhat, t = t_val, p = p_val)
}

generate_literature <- function(k, design, mu, tau, n_min, n_max, retain, rho = 0.8) {
  d <- NULL
  while (is.null(d) || nrow(d) < k) {
    batch <- gen_studies(10L * k, design, mu, tau, n_min, n_max, rho)
    keep <- runif(nrow(batch)) < ifelse(batch$p < 0.05, 1, retain)
    d <- rbind(d, batch[keep, ])
  }
  d[seq_len(k), ]
}

# ---------------------------------------------------------------------------
# Condition grid (252 conditions)
# ---------------------------------------------------------------------------

build_grid <- function(reps) {
  designs <- c("Two groups", "One sample", "Paired")
  base <- data.frame(mu = 0.5, tau = 0.3, n_min = 10, n_max = 40, retain = 1, rho = 0.8, k = 40)
  vary <- function(item, x, design, ...) {
    ch <- list(...)
    b <- base[rep(1, length(x)), ]
    for (nm in names(ch)) b[[nm]] <- ch[[nm]]
    data.frame(item = item, design = design, x = x, b, stringsAsFactors = FALSE, row.names = NULL)
  }
  mus <- c(0, 0.2, 0.4, 0.6, 0.8, 1, 1.2)
  sel <- c(1, 0.5, 0.1)
  ratio <- c(1.2, 1.5, 2, 4, 7, 10)
  centre <- c(10, 20, 40, 80, 160)
  rhos <- c(0.2, 0.35, 0.5, 0.65, 0.8, 0.9)
  taus <- c(0, 0.15, 0.3, 0.6, 1, 1.3)

  grid <- do.call(rbind, c(
    unlist(lapply(c(40, 20, 80), function(k_val) {
      unlist(lapply(designs, function(des) {
        lapply(sel, function(s) {
          vary(if (k_val == 40) "effect" else "effect_k", mus, des, mu = mus, retain = s, k = k_val)
        })
      }), recursive = FALSE)
    }), recursive = FALSE),
    lapply(designs, function(des) vary("spread", ratio, des, n_min = round(20 / sqrt(ratio)), n_max = round(20 * sqrt(ratio)))),
    lapply(designs, function(des) vary("size", centre, des, n_min = centre / 2, n_max = centre * 2)),
    list(
      vary("paired_r", rhos, "Paired", rho = rhos),
      vary("paired_r_fixed_n", rhos, "Paired", rho = rhos, n_min = 25, n_max = 25)
    ),
    lapply(designs, function(des) vary("heterogeneity", taus, des, tau = taus))
  ))
  grid$id <- seq_len(nrow(grid))
  grid$reps <- reps
  grid[, c("id", "item", "design", "x", "mu", "tau", "n_min", "n_max", "retain", "rho", "k", "reps")]
}

# ---------------------------------------------------------------------------
# Estimators applied to one simulated literature
# ---------------------------------------------------------------------------

safe_fit <- function(expr) tryCatch(expr, error = function(e) NULL)

result_row <- function(method, precision, fit, mu) {
  if (is.null(fit)) {
    return(data.frame(method = method, precision = precision, estimate = NA_real_,
                      covered = NA_real_, reject = NA_real_, failed = 1))
  }
  data.frame(
    method = method,
    precision = precision,
    estimate = fit$estimate,
    covered = if (is.null(fit$lower) || is.na(fit$lower)) NA_real_ else as.numeric(fit$lower <= mu & mu <= fit$upper),
    reject = if (method == "Egger") as.numeric(fit$slope_p < 0.05)
             else if (method == "PET-PEESE") as.numeric(fit$selected == "PEESE")
             else NA_real_,
    failed = 0
  )
}

fit_design_arm <- function(d, prec_vec, prec_label, mu) {
  d$design_precision <- prec_vec
  wls <- safe_fit(wls_pet_peese(d))
  get_wls <- function(est) if (is.null(wls)) NULL else wls[wls$estimator == est & wls$precision == "design", ]
  rbind(
    result_row("Egger", prec_label, safe_fit(egger_test(d, "design")), mu),
    result_row("PET", prec_label, get_wls("PET"), mu),
    result_row("PEESE", prec_label, get_wls("PEESE"), mu),
    result_row("PET-PEESE", prec_label,
               if (is.null(wls)) NULL else pet_peese_rule(wls, "design", "positive"), mu)
  )
}

fit_vst_arm <- function(lit, design, mu) {
  rbar <- if (design == "Paired") sum(lit$n * lit$rhat) / sum(lit$n) else NA_real_
  h <- vst_forward(lit$g, vst_constants(design, if (design == "Paired") lit$rhat else NA_real_))
  kb <- vst_constants(design, rbar)
  back <- function(r) {
    if (is.null(r)) return(NULL)
    r$estimate <- vst_inverse(r$estimate, kb)
    r$lower <- vst_inverse(r$lower, kb)
    r$upper <- vst_inverse(r$upper, kb)
    r
  }
  d <- data.frame(yi = h, sei = 1 / sqrt(lit$n), design_precision = 1 / sqrt(lit$n))
  wls <- safe_fit(wls_pet_peese(d))
  get_wls <- function(est) if (is.null(wls)) NULL else wls[wls$estimator == est & wls$precision == "design", ]
  rbind(
    result_row("Egger", "transformed", back(safe_fit(egger_test(d, "design"))), mu),
    result_row("PET", "transformed", back(get_wls("PET")), mu),
    result_row("PEESE", "transformed", back(get_wls("PEESE")), mu),
    result_row("PET-PEESE", "transformed",
               if (is.null(wls)) NULL else back(pet_peese_rule(wls, "design", "positive")), mu)
  )
}

fit_one_literature <- function(lit, design, mu, item) {
  d <- data.frame(yi = lit$g, sei = lit$se, design_precision = lit$se)
  re <- safe_fit(rma(d$yi, sei = d$sei, method = "REML"))
  wls <- wls_pet_peese(d)
  out <- list(
    result_row("Random effects", "none",
               if (!is.null(re)) list(estimate = re$b[1], lower = re$ci.lb, upper = re$ci.ub), mu),
    result_row("Trim-and-fill", "conventional", safe_fit(trim_and_fill(d, "conventional")), mu),
    result_row("Egger", "conventional", safe_fit(egger_test(d, "conventional")), mu),
    result_row("PET", "conventional", wls[wls$estimator == "PET" & wls$precision == "conventional", ], mu),
    result_row("PEESE", "conventional", wls[wls$estimator == "PEESE" & wls$precision == "conventional", ], mu),
    result_row("PET-PEESE", "conventional", pet_peese_rule(wls, "conventional", "positive"), mu)
  )

  if (design == "Paired") {
    rbar <- sum(lit$n * lit$rhat) / sum(lit$n)
    precs <- list(
      study_r = lit$prec,
      design = sqrt(2 * (1 - rbar) / lit$n),
      n_only = 1 / sqrt(lit$n)
    )
  } else {
    precs <- list(design = lit$prec)
  }
  for (nm in names(precs)) {
    out <- c(out, list(fit_design_arm(d, precs[[nm]], nm, mu)))
  }
  out <- c(out, list(fit_vst_arm(lit, design, mu)))

  # The correlation sweep reports coupling under all three paired predictors.
  coupling_terms <- if (design == "Paired" && !item %in% c("paired_r", "paired_r_fixed_n")) {
    precs["study_r"]
  } else {
    precs
  }
  ci_rows <- data.frame(
    method = "Coupling index",
    precision = names(coupling_terms),
    estimate = vapply(coupling_terms, function(p) coupling_index(lit$se, p), numeric(1)),
    covered = NA_real_, reject = NA_real_, failed = 0
  )
  mg_row <- data.frame(
    method = "Mean g", precision = "none", estimate = mean(lit$g),
    covered = NA_real_, reject = NA_real_, failed = 0
  )
  rbind(do.call(rbind, out), ci_rows, mg_row)
}

# ---------------------------------------------------------------------------
# Large-sample limits (Supplement S1 and S2)
# ---------------------------------------------------------------------------

compute_limits <- function(grid) {
  large_k <- function(design, mu, tau, n_min, n_max, retain) {
    acc <- NULL
    for (n in n_min:n_max) {
      if (design == "One sample") {
        nu <- n - 1; c0 <- 1 / n; tf <- sqrt(n)
        vf <- function(g) 1 / n + g^2 / (2 * n); pr <- sqrt(1 / n)
      } else {
        nu <- 2 * n - 2; c0 <- 2 / n; tf <- sqrt(n / 2)
        vf <- function(g) 2 / n + g^2 / (4 * n); pr <- sqrt(2 / n)
      }
      s <- sqrt(tau^2 + c0)
      ncp <- mu / s
      lo <- suppressWarnings(qt(1e-9, nu, ncp))
      hi <- suppressWarnings(qt(1 - 1e-9, nu, ncp))
      x <- seq(lo, hi, length.out = 6001)
      dens <- suppressWarnings(dt(x, nu, ncp)) * (x[2] - x[1])
      keep <- ifelse(pt(s * x * tf, nu, lower.tail = FALSE) < 0.05, 1, retain)
      wt <- dens * keep
      g <- hedges_J(nu) * s * x
      v <- vf(g)
      se <- sqrt(v)
      moments <- function(w, xx) c(sum(w), sum(w * xx), sum(w * xx^2), sum(w * g), sum(w * xx * g))
      row <- c(
        moments(wt / v, se), moments(wt / v, v),
        moments(wt / pr^2, rep(pr, length(g))), moments(wt / pr^2, rep(pr^2, length(g))),
        sum(wt), sum(wt * log(se)), sum(wt * log(se)^2),
        sum(wt * log(se) * log(pr)), sum(wt * log(pr)), sum(wt * log(pr)^2)
      )
      acc <- if (is.null(acc)) row else acc + row
    }
    icpt <- function(a) {
      b1 <- (a[1] * a[5] - a[2] * a[4]) / (a[1] * a[3] - a[2]^2)
      (a[4] - b1 * a[2]) / a[1]
    }
    b <- acc[21:26] / acc[21]
    vs <- b[3] - b[2]^2; vp <- b[6] - b[5]^2; cv <- b[4] - b[2] * b[5]
    data.frame(
      PET_conventional = icpt(acc[1:5]),
      PEESE_conventional = icpt(acc[6:10]),
      PET_design = if (n_min == n_max) NA_real_ else icpt(acc[11:15]),
      PEESE_design = if (n_min == n_max) NA_real_ else icpt(acc[16:20]),
      coupling = if (vp <= 0) 1 else 1 - cv^2 / (vs * vp)
    )
  }

  ind <- grid[grid$design != "Paired", ]
  lim <- do.call(rbind, lapply(seq_len(nrow(ind)), function(i) {
    g <- ind[i, ]
    cbind(g[c("id", "item", "design", "x", "mu", "k")],
          large_k(g$design, g$mu, g$tau, g$n_min, g$n_max, g$retain))
  }))
  long <- do.call(rbind, lapply(c("PET_conventional", "PEESE_conventional", "PET_design", "PEESE_design", "coupling"), function(v) {
    data.frame(
      lim[c("id", "item", "design", "x", "mu", "k")],
      quantity = sub("_.*", "", v),
      precision = if (v == "coupling") "design" else sub(".*_", "", v),
      value = lim[[v]],
      source = "large-k quadrature",
      stringsAsFactors = FALSE
    )
  }))

  pg <- grid[grid$design == "Paired" & grid$item %in% c("paired_r", "paired_r_fixed_n"), ]
  paired <- rbind(
    data.frame(pg[c("id", "item", "design", "x", "mu", "k")],
               quantity = "PET", precision = "study_r", value = pg$mu / (1 + pg$rho),
               source = "paired fixed-n large-n limit", stringsAsFactors = FALSE),
    data.frame(pg[c("id", "item", "design", "x", "mu", "k")],
               quantity = "PEESE", precision = "study_r", value = pg$mu * (2 + pg$rho) / (2 * (1 + pg$rho)),
               source = "paired fixed-n large-n limit", stringsAsFactors = FALSE)
  )
  rbind(long, paired)
}

# ---------------------------------------------------------------------------
# Supporting numerical checks (variance share, trim-and-fill, paired r)
# ---------------------------------------------------------------------------

run_supporting_checks <- function() {
  # 1. Variance-share identity t^2 / (t^2 + 2N)
  set.seed(20261116L)
  cells <- expand.grid(
    design = c("Two groups", "One sample", "Paired"),
    mu = c(0, 0.5, 1.2),
    n_range = c("5-20", "10-40", "40-160"),
    stringsAsFactors = FALSE
  )
  vcheck <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    cl <- cells[i, ]
    nr <- as.numeric(strsplit(cl$n_range, "-")[[1]])
    s <- gen_studies(50000L, cl$design, cl$mu, 0.3, nr[1], nr[2], 0.8)
    N <- if (cl$design == "Two groups") 2 * s$n else s$n
    df <- if (cl$design == "Two groups") 2 * s$n - 2 else s$n - 1
    term <- switch(cl$design,
      "Two groups" = s$g^2 / (4 * s$n),
      "One sample" = s$g^2 / (2 * s$n),
      "Paired"     = hedges_J(s$n - 1)^2 * s$g^2 / (2 * s$n)
    )
    exact <- term / s$v
    raw <- s$t^2 / (s$t^2 + 2 * N)
    jt <- hedges_J(df)^2 * s$t^2
    cor <- jt / (jt + 2 * N)
    data.frame(
      cl,
      mean_share = mean(exact),
      mean_abs_err_raw = mean(abs(raw - exact)),
      max_abs_err_raw = max(abs(raw - exact)),
      mean_abs_err_J = mean(abs(cor - exact)),
      max_abs_err_J = max(abs(cor - exact)),
      q99_abs_err_J = unname(quantile(abs(cor - exact), 0.99))
    )
  }))
  write.csv(vcheck, file.path(out_dir, "variance_share_check.csv"), row.names = FALSE)

  # 2. Trim-and-fill low-side imputation without selection (300 one-sample literatures, mu = 0.8)
  set.seed(20261118L)
  tf_mat <- t(replicate(300L, {
    lit <- generate_literature(40L, "One sample", 0.8, 0.3, 10L, 40L, 1)
    re <- rma(lit$g, sei = lit$se, method = "REML")
    tf <- trimfill(re)
    c(random_effects = re$b[1], trim_and_fill = tf$b[1],
      imputed = tf$k0, imputed_on_low_side = as.numeric(tf$side == "left"))
  }))
  tf_df <- as.data.frame(tf_mat)
  tf_out <- data.frame(
    literatures = nrow(tf_df),
    mean_random_effects = mean(tf_df$random_effects),
    mean_trim_and_fill = mean(tf_df$trim_and_fill),
    share_with_imputed_studies = mean(tf_df$imputed > 0),
    mean_imputed = mean(tf_df$imputed),
    share_imputed_on_low_side = mean(tf_df$imputed_on_low_side[tf_df$imputed > 0])
  )
  write.csv(tf_out, file.path(out_dir, "trimfill_check.csv"), row.names = FALSE)

  # 3. Supplement S1 independent-sample correlation check (n = 100, rho = 0.8, delta = 0.4)
  sample_bvn <- function(n, rho, delta, reps) {
    z1 <- matrix(rnorm(n * reps), nrow = n, ncol = reps)
    z2 <- matrix(rnorm(n * reps), nrow = n, ncol = reps)
    x <- delta + z1
    y <- rho * z1 + sqrt(1 - rho^2) * z2
    xc <- sweep(x, 2L, colMeans(x))
    yc <- sweep(y, 2L, colMeans(y))
    list(
      md = colMeans(x) - colMeans(y),
      s11 = colSums(xc^2) / (n - 1),
      s22 = colSums(yc^2) / (n - 1),
      s12 = colSums(xc * yc) / (n - 1)
    )
  }
  set.seed(1958691351L)
  n <- 100L; rho <- 0.8; delta <- 0.4; reps <- 100000L
  batches <- lapply(seq_len(reps / 5000L), function(i) {
    main <- sample_bvn(n, rho, delta, 5000L)
    aux <- sample_bvn(n, rho, 0, 5000L)
    A <- (main$s11 + main$s22) / 2
    r_same <- main$s12 / sqrt(main$s11 * main$s22)
    r_ind <- aux$s12 / sqrt(aux$s11 * aux$s22)
    g_pop <- hedges_J(n - 1) * main$md
    data.frame(g_same = g_pop / sqrt(A), g_pop = g_pop,
               q_same = sqrt(2 * (1 - r_same) / n), q_ind = sqrt(2 * (1 - r_ind) / n))
  })
  draws <- do.call(rbind, batches)
  pet_intercept <- function(y, q) {
    X <- cbind(1, q)
    bread <- solve(crossprod(X))
    beta <- bread %*% crossprod(X, y)
    # HC0 estimates Monte Carlo uncertainty in the population regression intercept.
    meat <- crossprod(X * as.vector(y - X %*% beta))
    c(estimate = beta[1], mcse = sqrt((bread %*% meat %*% bread)[1, 1]))
  }
  f_same <- pet_intercept(draws$g_same, draws$q_same)
  f_ind <- pet_intercept(draws$g_same, draws$q_ind)
  f_pop <- pet_intercept(draws$g_pop, draws$q_same)
  ind_out <- data.frame(
    n = n, rho = rho, delta = delta, reps = reps, seed = 1958691351L,
    pet_intercept_same = f_same[["estimate"]],
    pet_intercept_same_mcse = f_same[["mcse"]],
    pet_intercept_independent_r = f_ind[["estimate"]],
    pet_intercept_independent_r_mcse = f_ind[["mcse"]],
    pet_intercept_population_standardiser = f_pop[["estimate"]],
    pet_intercept_population_standardiser_mcse = f_pop[["mcse"]],
    pet_intercept_asymptotic = delta / (1 + rho)
  )
  write.csv(ind_out, file.path(out_dir, "paired_independent_r_check.csv"), row.names = FALSE)
}

# ---------------------------------------------------------------------------
# Main execution
# ---------------------------------------------------------------------------

grid <- build_grid(opts$reps)
write.csv(grid, file.path(out_dir, "study1_grid.csv"), row.names = FALSE)

message("Computing large-sample limits...")
limits <- compute_limits(grid)
write.csv(limits, file.path(out_dir, "study1_limits.csv"), row.names = FALSE)

message("Running supporting numerical checks...")
run_supporting_checks()

if (opts$checks_only) {
  message("Checks complete (--checks-only).")
  quit(save = "no")
}

summarise_condition <- function(r, g) {
  do.call(rbind, lapply(split(r, list(r$method, r$precision), drop = TRUE), function(z) {
    e <- z$estimate[z$failed == 0]
    data.frame(
      id = g$id, method = z$method[1], precision = z$precision[1],
      ok = length(e), failures = sum(z$failed),
      mean = mean(e), median = median(e), bias = mean(e) - g$mu,
      mcse = sd(e) / sqrt(length(e)), sd = sd(e),
      rmse = sqrt(mean((e - g$mu)^2)),
      coverage = mean(z$covered, na.rm = TRUE),
      reject = mean(z$reject, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))
}

run_condition <- function(i) {
  g <- grid[i, ]
  set.seed(20261115L + i)
  reps_out <- lapply(seq_len(opts$reps), function(b) {
    lit <- generate_literature(g$k, g$design, g$mu, g$tau, g$n_min, g$n_max, g$retain, g$rho)
    fit_one_literature(lit, g$design, g$mu, g$item)
  })
  summarise_condition(do.call(rbind, reps_out), g)
}

message(sprintf("Running %d conditions x %d replicates on %d cores...", nrow(grid), opts$reps, opts$cores))
order_ids <- order(-grid$k * grid$n_max)
res_list <- mclapply(order_ids, run_condition, mc.cores = opts$cores, mc.preschedule = FALSE)
failed <- vapply(res_list, inherits, logical(1), "try-error")
if (any(failed)) {
  stop("Simulation conditions failed: ", paste(order_ids[failed], collapse = ", "))
}
summary_df <- merge(grid, do.call(rbind, res_list), by = "id")
summary_df <- summary_df[order(summary_df$id, summary_df$method, summary_df$precision), ]
write.csv(summary_df, file.path(out_dir, "study1_summary.csv"), row.names = FALSE)
message("Wrote ", file.path(out_dir, "study1_summary.csv"))
