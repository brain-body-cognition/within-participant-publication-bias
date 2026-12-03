#!/usr/bin/env Rscript
# Study 2 empirical reanalyses: adult visual search and exercise science cases,
# empirical variance-stabilised sensitivity check, and all 28 MetaLab literatures.
# By default joins saved RoBMA MCMC summaries in outputs/reanalysis/study2_robma_saved.csv;
# pass --refit-robma to refit every Study 2 RoBMA pair (requires the modified RoBMA 4.0 fork).
#
# Run from the release root:
#   Rscript scripts/03_study2_reanalysis.R [--refit-robma]

source("R/methods.R")
require_release_root()

args <- commandArgs(trailingOnly = TRUE)
refit_robma <- "--refit-robma" %in% args
bad_args <- setdiff(args, "--refit-robma")
if (length(bad_args)) stop("Unknown argument(s): ", paste(bad_args, collapse = ", "))

req_files <- c(
  "data/probabilistic_cuing.csv",
  "data/mental_fatigue.csv",
  "data/metalab_effects.csv",
  "data/metalab_literatures.csv"
)
missing_files <- req_files[!file.exists(req_files)]
if (length(missing_files)) stop("Missing required input file(s): ", paste(missing_files, collapse = ", "))

out_dir <- "outputs/reanalysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cuing <- read.csv("data/probabilistic_cuing.csv", stringsAsFactors = FALSE)
fatigue <- read.csv("data/mental_fatigue.csv", stringsAsFactors = FALSE)
ml_eff <- read.csv("data/metalab_effects.csv", stringsAsFactors = FALSE)
ml_lit <- read.csv("data/metalab_literatures.csv", stringsAsFactors = FALSE)

# ---------------------------------------------------------------------------
# 1. RoBMA estimates (saved MCMC summaries or fresh refit)
# ---------------------------------------------------------------------------

robma_saved_path <- file.path(out_dir, "study2_robma_saved.csv")
if (refit_robma) {
  message("Refitting Study 2 RoBMA pairs (30 datasets x 2 precision modes)...")
  fit_pair <- function(df, ds_id, dirn, seed_conv, seed_des = seed_conv) {
    r1 <- fit_robma(df, "conventional", seed_conv, dirn, robma_default_sampling)
    r2 <- fit_robma(df, "design", seed_des, dirn, robma_default_sampling)
    out <- rbind(r1, r2)
    out$dataset <- ds_id
    out[, c("dataset", "precision", "mu_mean", "mu_lower", "mu_upper",
            "mu_conditional_mean", "mu_conditional_lower", "mu_conditional_upper",
            "BF10_effect", "BF_bias", "P_no_adjustment", "P_selection", "P_PET", "P_PEESE",
            "max_rhat", "min_ess", "convergence_warning")]
  }
  rm_list <- list(
    fit_pair(cuing, "probabilistic_cuing", "positive", 1L),
    fit_pair(fatigue, "mental_fatigue", "negative", 20231115L)
  )
  for (i in seq_len(nrow(ml_lit))) {
    ds <- ml_lit$dataset[i]
    sub_e <- ml_eff[ml_eff$dataset == ds, ]
    seed_des <- if (ml_lit$paired_effects[i] > 0L) 20261117L else 20261115L
    rm_list[[length(rm_list) + 1L]] <- fit_pair(sub_e, ds, ml_lit$effect_direction[i], 20261115L, seed_des)
  }
  robma_df <- do.call(rbind, rm_list)
  robma_df <- robma_df[order(robma_df$dataset, robma_df$precision), ]
  write.csv(robma_df, robma_saved_path, row.names = FALSE)
} else {
  if (!file.exists(robma_saved_path)) {
    stop("Missing saved RoBMA summary file: ", robma_saved_path, " (or run with --refit-robma)")
  }
  robma_df <- read.csv(robma_saved_path, stringsAsFactors = FALSE)
}

get_robma <- function(ds, prec) {
  row <- robma_df[robma_df$dataset == ds & robma_df$precision == prec, ]
  stopifnot(nrow(row) == 1L)
  row
}

# ---------------------------------------------------------------------------
# 2. Adult cases (Table 2: Probabilistic cuing and Mental fatigue)
# ---------------------------------------------------------------------------

summarise_case <- function(df, ds_id, label, dirn) {
  m <- frequentist_methods(df, dirn)
  pick <- function(est, prec) {
    r <- m[m$estimator == est & m$precision == prec, ]
    stopifnot(nrow(r) == 1L)
    r
  }
  re <- pick("Random effects (REML)", "none")
  tf <- pick("Trim-and-fill", "conventional")
  eg_c <- pick("Egger", "conventional"); eg_d <- pick("Egger", "design")
  pet_c <- pick("PET", "conventional"); pet_d <- pick("PET", "design")
  pee_c <- pick("PEESE", "conventional"); pee_d <- pick("PEESE", "design")
  pp_c <- pick("PET-PEESE", "conventional"); pp_d <- pick("PET-PEESE", "design")
  rm_c <- get_robma(ds_id, "conventional"); rm_d <- get_robma(ds_id, "design")

  data.frame(
    dataset = ds_id,
    label = label,
    k = nrow(df),
    effect_direction = dirn,
    unexplained_se_var = coupling_index(df$sei, df$design_precision),
    unadjusted = re$estimate,
    unadjusted_lower = re$lower,
    unadjusted_upper = re$upper,
    trim_and_fill = tf$estimate,
    egger_p_conventional = eg_c$slope_p,
    egger_p_design = eg_d$slope_p,
    pet_conventional = pet_c$estimate,
    pet_lower_conventional = pet_c$lower,
    pet_upper_conventional = pet_c$upper,
    pet_design = pet_d$estimate,
    pet_lower_design = pet_d$lower,
    pet_upper_design = pet_d$upper,
    peese_conventional = pee_c$estimate,
    peese_design = pee_d$estimate,
    petpeese_conventional = pp_c$estimate,
    petpeese_design = pp_d$estimate,
    robma_mu_conventional = rm_c$mu_mean,
    robma_mu_design = rm_d$mu_mean,
    robma_bf_bias_conventional = rm_c$BF_bias,
    robma_bf_bias_design = rm_d$BF_bias,
    stringsAsFactors = FALSE
  )
}

cases_df <- rbind(
  summarise_case(cuing, "probabilistic_cuing", "Probabilistic cuing", "positive"),
  summarise_case(fatigue, "mental_fatigue", "Mental fatigue", "negative")
)
write.csv(cases_df, file.path(out_dir, "study2_cases.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Empirical variance-stabilised sensitivity check
# ---------------------------------------------------------------------------

me_eff <- ml_eff[ml_eff$dataset == "mutual_exclusivity", ]
vst_sets <- list(
  "Mutual exclusivity" = me_eff,
  "Probabilistic cuing" = cuing,
  "Mental fatigue" = fatigue
)
k_one <- vst_constants("One sample")
vst_rows <- lapply(names(vst_sets), function(nm) {
  e <- vst_sets[[nm]]
  dirn <- if (rma(e$yi, sei = e$sei, method = "REML")$b[1] > 0) "positive" else "negative"
  base <- frequentist_methods(e, dirn)
  d_h <- data.frame(yi = vst_forward(e$yi, k_one), sei = 1 / sqrt(e$n), design_precision = 1 / sqrt(e$n))
  wls_h <- wls_pet_peese(d_h)
  tr <- rbind(
    egger_test(d_h, "design"),
    wls_h[wls_h$precision == "design", ],
    pet_peese_rule(wls_h, "design", dirn)
  )
  tr$precision <- "transformed"
  for (col in c("estimate", "lower", "upper")) tr[[col]] <- vst_inverse(tr[[col]], k_one)
  comb <- rbind(base, tr)
  data.frame(
    dataset = nm, k = nrow(e),
    comb[, c("estimator", "precision", "estimate", "lower", "upper", "slope_p", "selected")],
    stringsAsFactors = FALSE
  )
})
write.csv(do.call(rbind, vst_rows), file.path(out_dir, "study2_empirical_vst.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 4. MetaLab literatures (Tables 3, S4, S5, and S6)
# ---------------------------------------------------------------------------

egger_nested <- function(y, p, paper) {
  ind <- rma(y, vi = p^2, mods = ~ p, method = "REML")
  dat <- data.frame(y = y, p = p, v = p^2, paper = paper, eff = seq_along(y))
  ml <- tryCatch(rma.mv(y, v, mods = ~ p, random = ~ 1 | paper / eff, data = dat, method = "REML"),
                 error = function(e) NULL)
  rb <- if (is.null(ml) || length(unique(paper)) < 3L) NULL else {
    tryCatch(robust(ml, cluster = dat$paper), error = function(e) NULL)
  }
  c(
    p_independent = ind$pval[2],
    p_multilevel = if (is.null(ml)) NA_real_ else ml$pval[2],
    p_robust = if (is.null(rb)) NA_real_ else rb$pval[2]
  )
}

ml_rows <- vector("list", nrow(ml_lit))
dep_rows <- vector("list", nrow(ml_lit))

for (i in seq_len(nrow(ml_lit))) {
  ds <- ml_lit$dataset[i]
  dirn <- ml_lit$effect_direction[i]
  e <- ml_eff[ml_eff$dataset == ds, ]
  stopifnot(nrow(e) == ml_lit$k[i])

  # Primary run (design_precision uses pooled r for paired effects)
  m_pool <- frequentist_methods(e, dirn)
  # Study-specific r run (for Table S5)
  e_sr <- e; e_sr$design_precision <- e_sr$design_precision_study_r
  m_sr <- frequentist_methods(e_sr, dirn)

  pick <- function(tab, est, prec) {
    r <- tab[tab$estimator == est & tab$precision == prec, ]
    stopifnot(nrow(r) == 1L)
    r
  }
  re <- pick(m_pool, "Random effects (REML)", "none")
  tf <- pick(m_pool, "Trim-and-fill", "conventional")
  eg_c <- pick(m_pool, "Egger", "conventional"); eg_d <- pick(m_pool, "Egger", "design")
  pet_c <- pick(m_pool, "PET", "conventional"); pet_d <- pick(m_pool, "PET", "design")
  pee_c <- pick(m_pool, "PEESE", "conventional"); pee_d <- pick(m_pool, "PEESE", "design")
  eg_sr <- pick(m_sr, "Egger", "design")
  pet_sr <- pick(m_sr, "PET", "design")
  pee_sr <- pick(m_sr, "PEESE", "design")

  rm_c <- get_robma(ds, "conventional")
  rm_d <- get_robma(ds, "design")

  ml_rows[[i]] <- data.frame(
    dataset = ds,
    label = ml_lit$label[i],
    k = nrow(e),
    papers = length(unique(e$paper)),
    paired_effects = ml_lit$paired_effects[i],
    r_pooled = ml_lit$r_pooled[i],
    effect_direction = dirn,
    unexplained_se_var = coupling_index(e$sei, e$design_precision_study_r),
    unadjusted = re$estimate,
    unadjusted_lower = re$lower,
    unadjusted_upper = re$upper,
    trim_and_fill = tf$estimate,
    egger_p_conventional = eg_c$slope_p,
    egger_p_design = eg_d$slope_p,
    egger_p_study_r = eg_sr$slope_p,
    pet_conventional = pet_c$estimate,
    pet_lower_conventional = pet_c$lower,
    pet_upper_conventional = pet_c$upper,
    pet_design = pet_d$estimate,
    pet_lower_design = pet_d$lower,
    pet_upper_design = pet_d$upper,
    pet_study_r = pet_sr$estimate,
    peese_conventional = pee_c$estimate,
    peese_design = pee_d$estimate,
    peese_lower_design = pee_d$lower,
    peese_upper_design = pee_d$upper,
    peese_study_r = pee_sr$estimate,
    robma_mu_conventional = rm_c$mu_mean,
    robma_mu_design = rm_d$mu_mean,
    robma_lower_design = rm_d$mu_lower,
    robma_upper_design = rm_d$mu_upper,
    robma_bf_bias_conventional = rm_c$BF_bias,
    robma_bf_bias_design = rm_d$BF_bias,
    stringsAsFactors = FALSE
  )

  d_conv <- egger_nested(e$yi, e$sei, e$paper)
  d_sr   <- egger_nested(e$yi, e$design_precision_study_r, e$paper)
  d_pool <- egger_nested(e$yi, e$design_precision, e$paper)
  dep_rows[[i]] <- data.frame(
    dataset = ds, k = nrow(e), papers = length(unique(e$paper)),
    p_ind_conventional = d_conv[["p_independent"]],
    p_ml_conventional  = d_conv[["p_multilevel"]],
    p_rob_conventional = d_conv[["p_robust"]],
    p_ind_study_r      = d_sr[["p_independent"]],
    p_ml_study_r       = d_sr[["p_multilevel"]],
    p_rob_study_r      = d_sr[["p_robust"]],
    p_ind_design       = d_pool[["p_independent"]],
    p_ml_design        = d_pool[["p_multilevel"]],
    p_rob_design       = d_pool[["p_robust"]],
    stringsAsFactors = FALSE
  )
}

ml_summary <- do.call(rbind, ml_rows)
ml_summary <- ml_summary[order(ml_summary$unexplained_se_var), ]
write.csv(ml_summary, file.path(out_dir, "metalab_literatures.csv"), row.names = FALSE)

# Table S5 subset (17 paired literatures)
ml_paired <- ml_summary[ml_summary$paired_effects > 0,
                        c("dataset", "label", "k", "paired_effects", "r_pooled",
                          "egger_p_study_r", "egger_p_design",
                          "pet_study_r", "pet_design",
                          "peese_study_r", "peese_design")]
write.csv(ml_paired, file.path(out_dir, "metalab_paired_comparison.csv"), row.names = FALSE)

# Table 3 threshold counts (k >= 10)
k10 <- ml_summary[ml_summary$k >= 10, ]
count_subset <- function(sub_df, subset_name) {
  sgn <- sign(sub_df$unadjusted)
  data.frame(
    subset = subset_name,
    literatures = nrow(sub_df),
    egger_sig_conventional = sum(sub_df$egger_p_conventional < 0.05),
    egger_sig_design = sum(sub_df$egger_p_design < 0.05),
    opposite_sign_pet_conventional = sum(sgn * sub_df$pet_conventional < 0),
    opposite_sign_pet_design = sum(sgn * sub_df$pet_design < 0),
    robma_bf_over_3_conventional = sum(sub_df$robma_bf_bias_conventional > 3),
    robma_bf_over_3_design = sum(sub_df$robma_bf_bias_design > 3),
    stringsAsFactors = FALSE
  )
}
counts_df <- rbind(
  count_subset(k10, "All literatures (k >= 10)"),
  count_subset(k10[k10$unadjusted >= 0.5, ], "Unadjusted estimate >= 0.5"),
  count_subset(k10[k10$unexplained_se_var > 0.33, ], "Unexplained SE variance > .33")
)
write.csv(counts_df, file.path(out_dir, "metalab_counts.csv"), row.names = FALSE)

# Table S6 multilevel/cluster-robust Egger counts (k >= 10)
dep_df <- do.call(rbind, dep_rows)
dep_k10 <- dep_df[dep_df$k >= 10, ]
dep_counts <- do.call(rbind, lapply(c("conventional", "study_r", "design"), function(pr) {
  data.frame(
    precision = pr,
    literatures = nrow(dep_k10),
    independent = sum(dep_k10[[paste0("p_ind_", pr)]] < 0.05),
    multilevel = sum(dep_k10[[paste0("p_ml_", pr)]] < 0.05, na.rm = TRUE),
    cluster_robust = sum(dep_k10[[paste0("p_rob_", pr)]] < 0.05, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
write.csv(dep_counts, file.path(out_dir, "metalab_egger_dependence.csv"), row.names = FALSE)

message("Study 2 reanalyses complete.")
