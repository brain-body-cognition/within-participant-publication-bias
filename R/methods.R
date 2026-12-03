# Shared publication bias estimators, variance-stabilising transformation, and RoBMA wrapper.
# Requires metafor for frequentist estimators; RoBMA and posterior are loaded inside fit_robma().

suppressPackageStartupMessages(library(metafor))

require_release_root <- function() {
  if (!file.exists(".here")) {
    stop("Run scripts from the release root directory (containing .here).")
  }
}

hedges_J <- function(df) {
  exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
}

method_row <- function(estimator, precision, ...) {
  row <- list(
    estimator = estimator,
    precision = precision,
    estimate = NA_real_,
    lower = NA_real_,
    upper = NA_real_,
    slope = NA_real_,
    slope_p = NA_real_,
    intercept_p = NA_real_,
    tau = NA_real_,
    k0 = NA_integer_,
    side = NA_character_,
    selected = NA_character_
  )
  vals <- list(...)
  row[names(vals)] <- vals
  as.data.frame(row, stringsAsFactors = FALSE)
}

precision_vector <- function(d, precision) {
  if (precision == "conventional") return(d$sei)
  if (precision == "design") return(d$design_precision)
  stop("Unknown precision mode: ", precision)
}

# Unexplained standard error variance: 1 - R^2 of log(sei) on log(design_precision).
coupling_index <- function(sei, design_precision) {
  if (sd(log(design_precision)) == 0) return(1)
  1 - summary(lm(log(sei) ~ log(design_precision)))$r.squared
}

egger_test <- function(d, precision) {
  p <- precision_vector(d, precision)
  fit <- rma(d$yi, vi = p^2, mods = ~ p, method = "REML")
  method_row(
    "Egger", precision,
    estimate = fit$b[1], lower = fit$ci.lb[1], upper = fit$ci.ub[1],
    slope = fit$b[2], slope_p = fit$pval[2], intercept_p = fit$pval[1],
    tau = sqrt(fit$tau2)
  )
}

trim_and_fill <- function(d, precision = "conventional") {
  p <- precision_vector(d, precision)
  fit <- trimfill(rma(d$yi, vi = p^2, method = "REML"))
  method_row(
    "Trim-and-fill", precision,
    estimate = fit$b[1], lower = fit$ci.lb, upper = fit$ci.ub,
    tau = sqrt(fit$tau2), k0 = as.integer(fit$k0), side = fit$side
  )
}

# WLS PET (yi ~ p) and PEESE (yi ~ p^2), weighted by 1 / p^2.
wls_pet_peese <- function(d) {
  fit_one <- function(x, w, estimator, precision) {
    fit <- lm(d$yi ~ x, weights = w)
    coef_tab <- summary(fit)$coefficients
    ci <- confint(fit)[1, ]
    method_row(
      estimator, precision,
      estimate = coef_tab[1, 1], lower = ci[[1]], upper = ci[[2]],
      slope = coef_tab[2, 1], slope_p = coef_tab[2, 4], intercept_p = coef_tab[1, 4]
    )
  }
  p <- d$design_precision
  rbind(
    fit_one(d$sei, 1 / d$sei^2, "PET", "conventional"),
    fit_one(d$sei^2, 1 / d$sei^2, "PEESE", "conventional"),
    fit_one(p, 1 / p^2, "PET", "design"),
    fit_one(p^2, 1 / p^2, "PEESE", "design")
  )
}

# Conditional PET-PEESE rule: select PEESE when PET intercept exceeds zero
# one-tailed at p < .05 in effect_direction, otherwise retain PET.
pet_peese_rule <- function(wls, precision, effect_direction) {
  stopifnot(effect_direction %in% c("positive", "negative"))
  pet <- wls[wls$estimator == "PET" & wls$precision == precision, ]
  peese <- wls[wls$estimator == "PEESE" & wls$precision == precision, ]
  right_sign <- if (effect_direction == "positive") pet$estimate > 0 else pet$estimate < 0
  use_peese <- right_sign && (pet$intercept_p / 2 < 0.05)
  chosen <- if (use_peese) peese else pet
  method_row(
    "PET-PEESE", precision,
    estimate = chosen$estimate, lower = chosen$lower, upper = chosen$upper,
    intercept_p = pet$intercept_p, selected = if (use_peese) "PEESE" else "PET"
  )
}

frequentist_methods <- function(d, effect_direction) {
  re <- rma(d$yi, sei = d$sei, method = "REML")
  wls <- wls_pet_peese(d)
  out <- list(
    method_row("Random effects (REML)", "none",
               estimate = re$b[1], lower = re$ci.lb, upper = re$ci.ub, tau = sqrt(re$tau2)),
    trim_and_fill(d, "conventional")
  )
  for (pr in c("conventional", "design")) {
    out <- c(out, list(
      egger_test(d, pr),
      wls[wls$precision == pr & wls$estimator == "PET", ],
      wls[wls$precision == pr & wls$estimator == "PEESE", ],
      pet_peese_rule(wls, pr, effect_direction)
    ))
  }
  do.call(rbind, out)
}

# Hyperbolic sine variance-stabilising transformation (Pustejovsky & Rodgers, 2019).
# Conventional variance: (a + g^2 / b) / n; transformed variance is approximately 1 / n.
vst_constants <- function(design, r = NA_real_) {
  switch(
    design,
    "Two groups" = list(a = 2, b = 4),
    "One sample" = list(a = 1, b = 2),
    "Paired"     = list(a = 2 * (1 - r), b = 2),
    stop("Unknown design for VST: ", design)
  )
}

vst_forward <- function(g, k) sqrt(k$b) * asinh(g / sqrt(k$a * k$b))
vst_inverse <- function(h, k) sqrt(k$a * k$b) * sinh(h / sqrt(k$b))

# Default RoBMA 36-model PSMA ensemble.
# When precision == "design", passes d$design_precision to PET/PEESE via sei_bias
# (requires the modified RoBMA 4.0 fork at https://github.com/shanelindsay/RoBMA).
robma_default_sampling <- list(chains = 4L, sample = 10000L, burnin = 5000L, adapt = 1000L)

bias_families <- function(fit) {
  priors <- fit$priors$outcome$bias
  label_one <- function(x) {
    if (inherits(x, "prior.none")) return("No adjustment")
    if (inherits(x, "prior.PET")) return("PET")
    if (inherits(x, "prior.PEESE")) return("PEESE")
    "Selection"
  }
  if (inherits(priors, "prior.mixture")) vapply(priors, label_one, character(1)) else label_one(priors)
}

chain_diag <- function(chains_list, param) {
  mat <- do.call(cbind, lapply(chains_list, function(z) z[, param]))
  if (length(unique(as.vector(mat))) < 2L) return(c(rhat = NA_real_, ess = NA_real_))
  c(rhat = posterior::rhat(mat), ess = posterior::ess_bulk(mat))
}

fit_robma <- function(d, precision, seed, effect_direction,
                      sampling = robma_default_sampling, back = identity) {
  stopifnot(precision %in% c("conventional", "design"))
  if (!requireNamespace("RoBMA", quietly = TRUE)) {
    stop("RoBMA package is required to refit Bayesian model averaging models.")
  }
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("posterior package is required for RoBMA convergence diagnostics.")
  }
  if (precision == "design" && !("sei_bias" %in% names(formals(RoBMA::RoBMA)))) {
    stop("Installed RoBMA does not support sei_bias; install https://github.com/shanelindsay/RoBMA.")
  }

  args <- c(
    list(
      yi = d$yi,
      sei = d$sei,
      measure = "SMD",
      effect_direction = effect_direction,
      autofit = FALSE,
      parallel = FALSE,
      seed = seed,
      silent = TRUE
    ),
    sampling
  )
  if (precision == "design") {
    args$sei_bias <- d$design_precision
  }

  fit <- do.call(RoBMA::RoBMA, args)
  chains_list <- lapply(fit$fit$mcmc, as.matrix)
  draws <- do.call(rbind, chains_list)

  alt_idx <- which(vapply(
    fit$priors$outcome$mu,
    function(p) identical(attr(p, "component"), "alternative"),
    logical(1)
  ))
  active <- draws[, "mu_indicator"] == alt_idx
  mu <- back(draws[, "mu"])
  fams <- bias_families(fit)
  fam <- fams[as.integer(draws[, "bias_indicator"])]

  summ <- summary(fit)
  bf <- setNames(summ$inclusion_components[, 3], rownames(summ$inclusion_components))

  occ <- sapply(chains_list, function(x) {
    f <- fams[as.integer(x[, "bias_indicator"])]
    c(mean(f == "No adjustment"), mean(f == "Selection"), mean(f == "PET"), mean(f == "PEESE"))
  })
  diags <- lapply(c("mu", "PET", "PEESE"), function(v) chain_diag(chains_list, v))
  max_rhat <- max(vapply(diags, function(x) x[["rhat"]], numeric(1)), na.rm = TRUE)
  min_ess <- min(vapply(diags, function(x) x[["ess"]], numeric(1)), na.rm = TRUE)
  chain_range <- max(apply(occ, 1, function(x) diff(range(x))))

  data.frame(
    precision = precision,
    seed = seed,
    mu_mean = mean(mu),
    mu_lower = quantile(mu, 0.025, names = FALSE),
    mu_upper = quantile(mu, 0.975, names = FALSE),
    mu_conditional_mean = if (any(active)) mean(mu[active]) else NA_real_,
    mu_conditional_lower = if (any(active)) quantile(mu[active], 0.025, names = FALSE) else NA_real_,
    mu_conditional_upper = if (any(active)) quantile(mu[active], 0.975, names = FALSE) else NA_real_,
    BF10_effect = bf[["Effect"]],
    BF_heterogeneity = bf[["Heterogeneity"]],
    BF_bias = bf[["Publication Bias"]],
    P_no_adjustment = mean(fam == "No adjustment"),
    P_selection = mean(fam == "Selection"),
    P_PET = mean(fam == "PET"),
    P_PEESE = mean(fam == "PEESE"),
    max_rhat = max_rhat,
    min_ess = min_ess,
    family_chain_range = chain_range,
    convergence_warning = !is.finite(max_rhat) || max_rhat > 1.01 ||
      !is.finite(min_ess) || min_ess < 400 || chain_range > 0.10,
    stringsAsFactors = FALSE
  )
}
