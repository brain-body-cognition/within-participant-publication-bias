#!/usr/bin/env Rscript
# Rebuild all main-text figures (Figures 1-8), supplement figures (Figures S1-S8),
# and simulation summary tables (Tables 1 and S1) from prepared data and saved outputs.
#
# Run from the release root:
#   Rscript scripts/04_figures_and_tables.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(patchwork)
  library(ragg)
})
source("R/methods.R")
source("R/theme_pet.R")
require_release_root()

req_files <- c(
  "data/probabilistic_cuing.csv",
  "data/mental_fatigue.csv",
  "data/metalab_effects.csv",
  "outputs/simulation/study1_summary.csv",
  "outputs/simulation/study1_limits.csv",
  "outputs/simulation/robma_summary.csv",
  "outputs/reanalysis/study2_cases.csv",
  "outputs/reanalysis/metalab_literatures.csv"
)
missing_files <- req_files[!file.exists(req_files)]
if (length(missing_files)) stop("Missing required input file(s): ", paste(missing_files, collapse = ", "))

fig_dir <- "outputs/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Summary tables from Study 1 simulations (Table 1 and Table S1)
# ---------------------------------------------------------------------------

sim <- read.csv("outputs/simulation/study1_summary.csv", stringsAsFactors = FALSE)
lim <- read.csv("outputs/simulation/study1_limits.csv", stringsAsFactors = FALSE)

# Table 1: benchmark simulation conditions
t1_conds <- sim[sim$item == "effect" &
                ((sim$retain == 1 & abs(sim$mu - 0.8) < 1e-9) |
                 (abs(sim$retain - 0.1) < 1e-9 & sim$mu %in% c(0.8, 0))), ]
t1_rows <- list()
for (ret in c(1, 0.1)) {
  mus_here <- if (ret == 1) 0.8 else c(0.8, 0)
  for (mu_v in mus_here) {
    for (des in c("Two groups", "One sample", "Paired")) {
      sub <- t1_conds[abs(t1_conds$retain - ret) < 1e-9 &
                      abs(t1_conds$mu - mu_v) < 1e-9 &
                      t1_conds$design == des, ]
      val <- function(m, p, col = "mean") sub[[col]][sub$method == m & sub$precision == p]
      t1_rows[[length(t1_rows) + 1L]] <- data.frame(
        selection = if (ret == 1) "None" else "Strong",
        mu = mu_v,
        design = des,
        unadjusted = val("Random effects", "none"),
        pet_conventional = val("PET", "conventional"),
        pet_design = val("PET", "design"),
        peese_conventional = val("PEESE", "conventional"),
        peese_design = val("PEESE", "design"),
        egger_pct_conventional = 100 * val("Egger", "conventional", "reject"),
        egger_pct_design = 100 * val("Egger", "design", "reject"),
        stringsAsFactors = FALSE
      )
    }
  }
}
write.csv(do.call(rbind, t1_rows), "outputs/simulation/table1_benchmark.csv", row.names = FALSE)

# Table S1: paired fixed-n = 25 simulated PET/PEESE with study-specific r vs large-sample limits
s1_sub <- sim[sim$item == "paired_r_fixed_n" & sim$precision == "study_r" & sim$method %in% c("PET", "PEESE"), ]
s1_wide <- reshape(s1_sub[, c("x", "method", "mean")], idvar = "x", timevar = "method", direction = "wide")
s1_wide <- s1_wide[order(s1_wide$x), ]
tS1 <- data.frame(
  rho = s1_wide$x,
  pet_simulated = s1_wide$mean.PET,
  pet_limit = 0.5 / (1 + s1_wide$x),
  peese_simulated = s1_wide$mean.PEESE,
  peese_limit = 0.5 * (2 + s1_wide$x) / (2 * (1 + s1_wide$x))
)
write.csv(tS1, "outputs/simulation/tableS1_paired_limits.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# Figure 1: Share of conventional sampling variance due to the effect
# ---------------------------------------------------------------------------

dd <- seq(0, 2, by = 0.01)
sev <- rbind(
  data.frame(g = dd, id = "p90", share = dd^2 / (0.4 + dd^2)),
  data.frame(g = dd, id = "p80", share = dd^2 / (0.8 + dd^2)),
  data.frame(g = dd, id = "one", share = dd^2 / (2 + dd^2)),
  data.frame(g = dd, id = "two", share = dd^2 / (8 + dd^2))
)
sev$id <- factor(sev$id, levels = c("p90", "p80", "one", "two"))

pts1 <- data.frame(
  id = factor(c("p90", "p80", "one", "two"), levels = levels(sev$id)),
  g = 1.0, share = c(1 / 1.4, 1 / 1.8, 1 / 3, 1 / 9),
  pct = c("71%", "56%", "33%", "11%"), nudge = 0.045
)
end_lbls <- data.frame(
  id = factor(c("p90", "p80", "one", "two"), levels = levels(sev$id)),
  g = 2.03, share = c(4 / 4.4 + 0.01, 4 / 4.8 - 0.01, 4 / 6, 4 / 12),
  lab = c(
    "'Paired (' * italic(r) == '.90)'",
    "'Paired (' * italic(r) == '.80)'",
    "atop('One sample, or', 'paired (' * italic(r) == '.50)')",
    "'Two groups'"
  )
)

p1 <- ggplot(sev, aes(x = g, y = share, colour = id)) +
  geom_vline(xintercept = 1.0, linetype = "dotted", colour = "#B8C0CC", linewidth = 0.45) +
  annotate("text", x = 1.0, y = 1.02, label = "italic(g) == 1.0", parse = TRUE,
           family = "Noto Sans", size = 3.2, colour = pet_ink_soft, vjust = 0) +
  geom_line(linewidth = 0.95) +
  geom_point(data = pts1, size = 2.1, show.legend = FALSE) +
  geom_text(data = pts1, aes(x = g - 0.04, y = share + nudge, label = pct, colour = id),
            family = "Noto Sans", size = 3.1, fontface = "bold", hjust = 1, show.legend = FALSE) +
  geom_text(data = end_lbls, aes(x = g, y = share, label = lab, colour = id),
            parse = TRUE, family = "Noto Sans", size = 3.25, hjust = 0, lineheight = 0.9, inherit.aes = FALSE) +
  scale_colour_manual(values = pet_pal_designs, guide = "none") +
  scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"),
                     breaks = seq(0, 1, by = 0.25), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(0, 2, by = 0.5), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 2), ylim = c(0, 1.04), clip = "off") +
  labs(x = expression("True standardised effect (" * italic(g) * ")"),
       y = "Share of sampling variance due to the effect") +
  theme_pet(base_size = 10.2) +
  theme(plot.margin = margin(14, 108, 6, 6))

agg_png(file.path(fig_dir, "fig1_variance_share.png"), width = 6.3, height = 3.9, units = "in", res = 300)
print(p1); invisible(dev.off())

# ---------------------------------------------------------------------------
# Figure 2: Three-panel Mutual Exclusivity funnel geometry reveal
# ---------------------------------------------------------------------------

ml_eff <- read.csv("data/metalab_effects.csv", stringsAsFactors = FALSE)
ml_sum <- read.csv("outputs/reanalysis/metalab_literatures.csv", stringsAsFactors = FALSE)
me <- ml_eff[ml_eff$dataset == "mutual_exclusivity", ]
me_unadj <- ml_sum$unadjusted[ml_sum$dataset == "mutual_exclusivity"]

Jn_approx <- function(n) 1 - 3 / (4 * (n - 1) - 1)
top_n <- sort(as.numeric(names(sort(table(me$n), decreasing = TRUE)[1:3])))
band_levels <- paste0("n_", top_n)
band_exprs <- lapply(top_n, function(n) bquote(italic(n) == .(n)))
bcol <- setNames(pet_pal_samples, band_levels)
me$band <- factor(ifelse(me$n %in% top_n, paste0("n_", me$n), NA), levels = band_levels)

ymax_me <- max(me$sei) * 1.04
xmax_me <- max(abs(me$yi)) + 0.40
xlims_me <- c(-xmax_me, xmax_me)
xbreaks_me <- c(-8, -4, 0, 4, 8)
ybreaks_me <- c(0, 0.5, 1.0, 1.5)

col_pet   <- "#B84A39"
col_peese <- "#C9821E"

sig_levels <- c("ns", "p05", "p001")
sig_fills  <- c(ns = "#FFFFFF", p05 = "#EDF0F4", p001 = "#DCE2EA")
sig_labels <- list(
  expression(italic(p) * " ≥ .05"),
  expression(".001 ≤ " * italic(p) * " < .05"),
  expression(italic(p) * " < .001")
)

z_cut_me <- c(qnorm(0.975), qnorm(0.9995))
yv_me <- seq(0, ymax_me, length.out = 250)
bands_sig_me <- do.call(rbind, lapply(1:2, function(j) {
  b <- z_cut_me[j] * yv_me
  data.frame(level = j, y = yv_me, lo = pmax(-b, xlims_me[1]), hi = pmin(b, xlims_me[2]))
}))

fit_me_lines <- function(yvar) {
  pr <- me[[yvar]]
  w <- 1 / pr^2
  pet <- coef(lm(me$yi ~ pr, weights = w))
  pe  <- coef(lm(me$yi ~ I(pr^2), weights = w))
  s <- seq(0, ymax_me, length.out = 250)
  ln <- rbind(
    data.frame(p = s, g = unname(pet[1] + pet[2] * s), model = "PET"),
    data.frame(p = s, g = unname(pe[1] + pe[2] * s^2), model = "PEESE")
  )
  ln <- ln[ln$g >= xlims_me[1] & ln$g <= xlims_me[2], ]
  ends <- data.frame(
    g = unname(c(pet[1], pe[1])),
    model = c("PET", "PEESE"),
    col = c(col_pet, col_peese)
  )
  annot <- sprintf("Unadjusted = %.2f\nPET = %s\nPEESE = %.2f",
                   me_unadj, sub("^-", "−", sprintf("%.2f", pet[1])), pe[1])
  list(ln = ln, ends = ends, annot = annot)
}

make_me_curves <- function(yvar) {
  gg <- seq(xlims_me[1], xlims_me[2], length.out = 400)
  curves <- do.call(rbind, lapply(top_n, function(n) {
    pval <- if (yvar == "sei") sqrt(Jn_approx(n)^2 / n + gg^2 / (2 * n)) else rep(1 / sqrt(n), length(gg))
    data.frame(band = factor(paste0("n_", n), levels = band_levels), g = gg, p = pval)
  }))
  curves[curves$p <= ymax_me, ]
}

conv_fit <- fit_me_lines("sei")
des_fit  <- fit_me_lines("design_precision")
curves_conv <- make_me_curves("sei")
curves_des  <- make_me_curves("design_precision")

base_me_theme <- function() {
  theme_pet(base_size = 9.6) +
    theme(
      axis.line = element_blank(),
      plot.title = element_text(size = 9.8, face = "bold", hjust = 0, colour = pet_ink, margin = margin(b = 6)),
      plot.margin = margin(5, 7, 4, 5),
      legend.position = "none"
    )
}

p2_a <- ggplot(me, aes(x = yi, y = sei)) +
  annotate("rect", xmin = xlims_me[1], xmax = xlims_me[2], ymin = 0, ymax = ymax_me, fill = sig_fills[["p001"]]) +
  geom_ribbon(data = bands_sig_me[bands_sig_me$level == 2, ], aes(y = y, xmin = lo, xmax = hi),
              fill = sig_fills[["p05"]], inherit.aes = FALSE) +
  geom_ribbon(data = bands_sig_me[bands_sig_me$level == 1, ], aes(y = y, xmin = lo, xmax = hi),
              fill = sig_fills[["ns"]], inherit.aes = FALSE) +
  pet_funnel_axes() +
  geom_vline(xintercept = 0, colour = "#AEB6C2", linewidth = 0.35, linetype = "dotted") +
  geom_vline(xintercept = me_unadj, colour = pet_ink, linewidth = 0.45) +
  geom_point(shape = 21, fill = "#4A525D", colour = "white", stroke = 0.22, size = 1.45, alpha = 0.75) +
  annotate("label", x = xlims_me[2] - 0.25, y = 0.04, label = sprintf("Unadjusted = %.2f", me_unadj),
           hjust = 1, vjust = 1, family = "Noto Sans", size = 2.75, colour = pet_ink,
           fill = "white", alpha = 0.88, linewidth = 0, label.padding = unit(0.18, "lines")) +
  scale_y_reverse(limits = c(ymax_me, 0), breaks = ybreaks_me, expand = expansion(mult = c(0, 0.035)), labels = fmt_minus) +
  scale_x_continuous(limits = xlims_me, breaks = xbreaks_me, expand = c(0, 0), labels = fmt_minus) +
  labs(tag = "A", title = "Conventional funnel plot",
       x = expression("Observed effect (Hedges' " * italic(g) * ")"), y = "Conventional standard error") +
  base_me_theme()

p2_b <- ggplot(me, aes(x = yi, y = sei)) +
  pet_funnel_axes() +
  geom_vline(xintercept = 0, colour = pet_ref_col, linewidth = 0.35, linetype = "dotted") +
  geom_vline(xintercept = me_unadj, colour = pet_ink, linewidth = 0.45) +
  geom_line(data = curves_conv, aes(x = g, y = p, colour = band), linewidth = 0.50, alpha = 0.85, inherit.aes = FALSE) +
  geom_point(data = me[is.na(me$band), ], colour = "#9AA2AE", size = 1.1, alpha = 0.58) +
  geom_point(data = me[!is.na(me$band), ], aes(fill = band), shape = 21, colour = "white", stroke = 0.28, size = 1.85) +
  geom_path(data = conv_fit$ln[conv_fit$ln$model == "PET", ], aes(x = g, y = p),
            colour = col_pet, linetype = "solid", linewidth = 0.88, inherit.aes = FALSE) +
  geom_path(data = conv_fit$ln[conv_fit$ln$model == "PEESE", ], aes(x = g, y = p),
            colour = col_peese, linetype = "22", linewidth = 0.85, inherit.aes = FALSE) +
  geom_point(data = conv_fit$ends, aes(x = g, y = 0), shape = 21, fill = conv_fit$ends$col,
             colour = "white", stroke = 0.35, size = 2.4, inherit.aes = FALSE) +
  annotate("text", x = xlims_me[2] - 0.25, y = 0.04, label = conv_fit$annot, hjust = 1, vjust = 1,
           family = "Noto Sans", size = 2.75, colour = pet_ink, lineheight = 1.05) +
  scale_y_reverse(limits = c(ymax_me, 0), breaks = ybreaks_me, expand = expansion(mult = c(0, 0.035)), labels = fmt_minus) +
  scale_x_continuous(limits = xlims_me, breaks = xbreaks_me, expand = c(0, 0), labels = fmt_minus) +
  scale_fill_manual(values = bcol, guide = "none") +
  scale_colour_manual(values = bcol, guide = "none") +
  labs(tag = "B", title = expression(bold("Equal-") * bolditalic(n) * bold(" curves revealed")),
       x = expression("Observed effect (Hedges' " * italic(g) * ")"), y = NULL) +
  base_me_theme() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_line(colour = pet_axis_col, linewidth = 0.38))

p2_c <- ggplot(me, aes(x = yi, y = design_precision)) +
  pet_funnel_axes() +
  geom_vline(xintercept = 0, colour = pet_ref_col, linewidth = 0.35, linetype = "dotted") +
  geom_vline(xintercept = me_unadj, colour = pet_ink, linewidth = 0.45) +
  geom_line(data = curves_des, aes(x = g, y = p, colour = band), linewidth = 0.50, alpha = 0.85, inherit.aes = FALSE) +
  geom_point(data = me[is.na(me$band), ], colour = "#9AA2AE", size = 1.1, alpha = 0.58) +
  geom_point(data = me[!is.na(me$band), ], aes(fill = band), shape = 21, colour = "white", stroke = 0.28, size = 1.85) +
  geom_path(data = des_fit$ln[des_fit$ln$model == "PET", ], aes(x = g, y = p),
            colour = col_pet, linetype = "solid", linewidth = 0.88, inherit.aes = FALSE) +
  geom_path(data = des_fit$ln[des_fit$ln$model == "PEESE", ], aes(x = g, y = p),
            colour = col_peese, linetype = "22", linewidth = 0.85, inherit.aes = FALSE) +
  geom_point(data = des_fit$ends, aes(x = g, y = 0), shape = 21, fill = des_fit$ends$col,
             colour = "white", stroke = 0.35, size = 2.4, inherit.aes = FALSE) +
  annotate("text", x = xlims_me[2] - 0.25, y = 0.52, label = des_fit$annot, hjust = 1, vjust = 1,
           family = "Noto Sans", size = 2.75, colour = pet_ink, lineheight = 1.05) +
  scale_y_reverse(limits = c(ymax_me, 0), breaks = ybreaks_me, expand = expansion(mult = c(0, 0.035)), labels = fmt_minus) +
  scale_x_continuous(limits = xlims_me, breaks = xbreaks_me, expand = c(0, 0), labels = fmt_minus) +
  scale_fill_manual(values = bcol, guide = "none") +
  scale_colour_manual(values = bcol, guide = "none") +
  labs(tag = "C",
       title = expression(bold("Modified SE (1/") * bold(sqrt(italic(n))) * bold(")")),
       x = expression("Observed effect (Hedges' " * italic(g) * ")"),
       y = expression("Modified SE (1/" * sqrt(italic(n)) * ")")) +
  base_me_theme()

get_leg_grob <- function(p) {
  g <- ggplotGrob(p)
  idx <- which(vapply(g$grobs, function(x) x$name == "guide-box-bottom", logical(1)))
  if (length(idx) == 0) idx <- which(vapply(g$grobs, function(x) grepl("guide-box", x$name), logical(1)))
  g$grobs[[idx[1]]]
}

leg2_row1 <- ggplot() +
  geom_tile(data = data.frame(x = 1:3, y = 1, skey = factor(sig_levels, levels = sig_levels)),
            aes(x = x, y = y, fill = skey), alpha = 0) +
  geom_point(data = data.frame(x = 1:3, y = 1, band = factor(band_levels, levels = band_levels)),
             aes(x = x, y = y, colour = band), alpha = 0) +
  scale_fill_manual(values = sig_fills, labels = sig_labels, name = "Contours (A):",
                    guide = guide_legend(order = 1, nrow = 1, keywidth = unit(0.42, "cm"), keyheight = unit(0.32, "cm"),
                                         override.aes = list(alpha = 1, colour = "#B8C0CC", linewidth = 0.35))) +
  scale_colour_manual(values = bcol, labels = band_exprs, name = "Sample size (B–C):",
                      guide = guide_legend(order = 2, nrow = 1, override.aes = list(alpha = 1, size = 2.6))) +
  theme_void(base_size = 9.0, base_family = "Noto Sans") +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(0.6, "cm"),
        legend.title = element_text(size = 8.6, colour = pet_ink_soft),
        legend.text = element_text(size = 8.6, colour = pet_ink), plot.margin = margin(0, 0, 0, 0))

line_levels_me <- c("Unadjusted", "PET", "PEESE")
leg2_row2 <- ggplot() +
  geom_line(data = data.frame(x = rep(c(0, 1), 3), y = 1,
                              lkey = factor(rep(line_levels_me, each = 2), levels = line_levels_me)),
            aes(x = x, y = y, colour = lkey, linetype = lkey), alpha = 0) +
  scale_colour_manual(values = c("Unadjusted" = pet_ink, "PET" = col_pet, "PEESE" = col_peese),
                      labels = c("Unadjusted", "PET (B–C)", "PEESE (B–C)"), name = "Lines:",
                      guide = guide_legend(nrow = 1, override.aes = list(alpha = 1, linewidth = c(0.55, 0.9, 0.85)))) +
  scale_linetype_manual(values = c("Unadjusted" = "solid", "PET" = "solid", "PEESE" = "22"),
                        labels = c("Unadjusted", "PET (B–C)", "PEESE (B–C)"), name = "Lines:",
                        guide = guide_legend(nrow = 1)) +
  theme_void(base_size = 9.0, base_family = "Noto Sans") +
  theme(legend.position = "bottom", legend.title = element_text(size = 8.6, colour = pet_ink_soft),
        legend.text = element_text(size = 8.6, colour = pet_ink), plot.margin = margin(0, 0, 0, 0))

agg_png(file.path(fig_dir, "fig2_me_geometry.png"), width = 9.2, height = 4.35, units = "in", res = 300)
p2 <- (p2_a + p2_b + p2_c + plot_layout(widths = c(1, 1, 1))) /
  wrap_elements(get_leg_grob(leg2_row1)) /
  wrap_elements(get_leg_grob(leg2_row2)) +
  plot_layout(heights = c(1, 0.10, 0.09))
print(p2); invisible(dev.off())

# ---------------------------------------------------------------------------
# Figures 3, 4, and S1-S7: Study 1 frequentist and VST simulations
# ---------------------------------------------------------------------------

designs <- c("Two groups", "One sample", "Paired")
sim$design <- factor(sim$design, designs)
lim$design <- factor(lim$design, designs)
sim <- sim[!(sim$item == "paired_r_fixed_n" & sim$precision %in% c("design", "n_only", "transformed")), ]

arms <- names(pet_pal_methods)
cols <- pet_pal_methods
ltys <- setNames(c("solid", "solid", "42", "solid"), arms)

arm_of <- function(precision) {
  a <- rep(NA_character_, length(precision))
  a[precision == "conventional"] <- arms[1]
  a[precision == "design"]       <- arms[2]
  a[precision == "study_r"]      <- arms[3]
  a[precision == "transformed"]  <- arms[4]
  factor(a, arms)
}
sim$arm <- arm_of(sim$precision)
lim$arm <- arm_of(lim$precision)

panels <- c("PET
estimate", "PEESE
estimate", "PET-PEESE
estimate", "Egger
rejection rate")
design_labels <- c("Two groups" = "Two groups", "One sample" = "One sample", "Paired" = "Paired (ρ = .8)")
fmt_spread <- function(x) ifelse(x %% 1 == 0, as.character(as.integer(x)), as.character(x))

theme_sim <- theme_pet(base_size = 10.0) + theme(
  axis.line = element_blank(), strip.clip = "off", strip.placement = "outside",
  strip.text.x = element_text(size = 10.2, face = "bold", colour = pet_ink, margin = margin(b = 7)),
  strip.text.y.left = element_text(size = 9.2, face = "plain", colour = pet_ink, angle = 90, lineheight = 0.92, margin = margin(r = 6)),
  panel.spacing.x = unit(16, "pt"), panel.spacing.y = unit(12, "pt"),
  legend.position = "bottom", legend.box = "vertical",
  legend.spacing.y = unit(0.05, "cm"), legend.margin = margin(t = 2, b = 0),
  legend.key.width = unit(1.7, "lines")
)

save_fig <- function(p, name, w = 7.6, h = 7.1) {
  agg_png(file.path(fig_dir, name), width = w, height = h, units = "in", res = 300)
  print(p); invisible(dev.off())
}

to_long <- function(d) {
  d <- d[!is.na(d$arm), ]
  m <- d[d$method %in% c("PET", "PEESE", "PET-PEESE"), ]
  m$panel <- paste0(m$method, "
estimate"); m$y <- m$mean
  e <- d[d$method == "Egger", ]
  e$panel <- panels[4]; e$y <- e$reject
  r <- rbind(m, e); r$panel <- factor(r$panel, panels); r
}
truth_df <- function(d, by = "design") merge(unique(d[c(by, "x", "mu")]), data.frame(panel = factor(panels[1:3], panels)))
nominal_df <- data.frame(panel = factor(panels[4], panels), y = 0.05)
zero_df <- data.frame(panel = factor(panels[1:3], panels), y = 0)
lim_long <- function(l) {
  l <- l[l$quantity %in% c("PET", "PEESE") & !is.na(l$arm), ]
  l$panel <- factor(paste0(l$quantity, "
estimate"), panels); l$y <- l$value; l
}

item_plot <- function(rows, xlab, logx = FALSE, by = NULL) {
  d <- to_long(sim[rows, ])
  l <- lim_long(lim[lim$id %in% unique(d$id), ])
  x_lo <- if (logx) 0 else -Inf
  p <- ggplot(d, aes(x, y, colour = arm)) +
    annotate("segment", x = x_lo, xend = Inf, y = -Inf, yend = -Inf, colour = pet_axis_col, linewidth = 0.42) +
    annotate("segment", x = x_lo, xend = x_lo, y = -Inf, yend = Inf, colour = pet_axis_col, linewidth = 0.42) +
    geom_hline(data = zero_df, aes(yintercept = y), colour = "#E6E9EF", linewidth = 0.35) +
    geom_line(data = truth_df(d), aes(x, mu, group = 1, linewidth = "True effect"), colour = "#D0D6DF", inherit.aes = FALSE) +
    scale_linewidth_manual(values = c("True effect" = 1.9), name = NULL,
                           guide = guide_legend(order = 2, override.aes = list(colour = "#C8CFD9"))) +
    geom_hline(data = nominal_df, aes(yintercept = y), linetype = "dotted", colour = "#7D8694", linewidth = 0.45) +
    facet_grid(panel ~ design, scales = "free_y", switch = "y", labeller = labeller(design = design_labels)) +
    scale_colour_manual(values = cols, name = NULL, drop = TRUE) +
    scale_y_continuous(labels = fmt_minus, expand = expansion(mult = c(0.05, 0.06))) +
    labs(x = xlab, y = NULL) + theme_sim

  p <- if (is.null(by)) {
    p + geom_line(aes(linetype = arm), linewidth = 0.72) +
      scale_linetype_manual(values = ltys, name = NULL, drop = TRUE) +
      guides(colour = guide_legend(order = 1, nrow = 2, byrow = TRUE),
             linetype = guide_legend(order = 1, nrow = 2, byrow = TRUE))
  } else {
    p + geom_line(aes(linetype = .data[[by]]), linewidth = 0.72) +
      labs(linetype = "Studies:") +
      guides(colour = guide_legend(order = 1, nrow = 2, byrow = TRUE))
  }
  p <- p + geom_point(size = 1.35)
  if (nrow(l)) {
    p <- p + geom_point(data = l, aes(x, y, shape = "Large-sample limit"),
                        colour = cols[as.character(l$arm)], fill = "white", stroke = 0.7,
                        size = 2.0, inherit.aes = FALSE) +
      scale_shape_manual(values = c("Large-sample limit" = 21), name = NULL,
                         guide = guide_legend(order = 3, override.aes = list(colour = pet_ink_soft, fill = "white", size = 2.1)))
  }
  if (logx) {
    p <- p + scale_x_log10(breaks = sort(unique(d$x)), labels = fmt_spread, expand = expansion(mult = c(0.04, 0.04))) +
      theme(axis.text.x = element_text(size = 8.6))
  } else if (identical(xlab, "True mean effect")) {
    p <- p + scale_x_continuous(breaks = c(0, 0.4, 0.8, 1.2), labels = fmt_minus, expand = expansion(mult = c(0.04, 0.04)))
  } else {
    p <- p + scale_x_continuous(labels = fmt_minus, expand = expansion(mult = c(0.04, 0.04)))
  }
  p
}

effect_rows <- function(ret) sim$item == "effect" & abs(sim$retain - ret) < 1e-9
save_fig(item_plot(effect_rows(1), "True mean effect"), "fig3_sim_effect_design.png")
save_fig(item_plot(sim$item == "spread", "Ratio of largest to smallest sample size", logx = TRUE), "fig4_sim_sample_spread.png")
save_fig(item_plot(effect_rows(0.1), "True mean effect"), "figS2_strong_selection.png")
save_fig(item_plot(effect_rows(0.5), "True mean effect"), "figS3_moderate_selection.png")
save_fig(item_plot(sim$item == "size", "Typical sample size", logx = TRUE), "figS6_typical_sample_size.png")
save_fig(item_plot(sim$item == "heterogeneity", "Between-study standard deviation"), "figS7_heterogeneity.png")

nsets <- c(paired_r = "Sample sizes of 10 to 40", paired_r_fixed_n = "Every sample of 25")
d4 <- to_long(sim[sim$item %in% names(nsets), ])
d4$nset <- factor(nsets[d4$item], nsets)
l4 <- lim_long(lim[lim$item == "paired_r_fixed_n", ])
l4$nset <- factor(nsets[l4$item], nsets)
pS1 <- ggplot(d4, aes(x, y, colour = arm)) +
  pet_panel_axes() +
  geom_hline(data = zero_df, aes(yintercept = y), colour = "#E6E9EF", linewidth = 0.35) +
  geom_line(data = truth_df(d4, "nset"), aes(x, mu, group = 1, linewidth = "True effect"), colour = "#D0D6DF", inherit.aes = FALSE) +
  scale_linewidth_manual(values = c("True effect" = 1.9), name = NULL,
                         guide = guide_legend(order = 2, override.aes = list(colour = "#C8CFD9"))) +
  geom_hline(data = nominal_df, aes(yintercept = y), linetype = "dotted", colour = "#7D8694", linewidth = 0.45) +
  geom_line(aes(linetype = arm), linewidth = 0.72) +
  geom_point(size = 1.35) +
  geom_point(data = l4, aes(x, y, shape = "Large-sample limit"),
             colour = cols[as.character(l4$arm)], fill = "white", stroke = 0.7, size = 2.0, inherit.aes = FALSE) +
  scale_shape_manual(values = c("Large-sample limit" = 21), name = NULL,
                     guide = guide_legend(order = 3, override.aes = list(colour = pet_ink_soft, fill = "white", size = 2.1))) +
  facet_grid(panel ~ nset, scales = "free_y", switch = "y") +
  scale_colour_manual(values = cols, name = NULL, drop = TRUE) +
  scale_linetype_manual(values = ltys, name = NULL, drop = TRUE) +
  scale_y_continuous(labels = fmt_minus, expand = expansion(mult = c(0.05, 0.06))) +
  scale_x_continuous(labels = fmt_minus, expand = expansion(mult = c(0.04, 0.04))) +
  guides(colour = guide_legend(order = 1, nrow = 2, byrow = TRUE),
         linetype = guide_legend(order = 1, nrow = 2, byrow = TRUE)) +
  labs(x = "Population correlation between conditions (ρ)", y = NULL) + theme_sim
save_fig(pS1, "figS1_paired_correlation.png", w = 6.6, h = 7.1)

sim$Studies <- factor(sim$k)
save_fig(item_plot(sim$item == "effect_k" & abs(sim$retain - 1) < 1e-9, "True mean effect", by = "Studies"),
         "figS4_studies_no_selection.png", h = 7.6)
save_fig(item_plot(sim$item == "effect_k" & abs(sim$retain - 0.1) < 1e-9, "True mean effect", by = "Studies"),
         "figS5_studies_strong_selection.png", h = 7.6)

# ---------------------------------------------------------------------------
# Figure 5: RoBMA simulation summary
# ---------------------------------------------------------------------------

# Share of generated one-sample studies that are nonsignificant before selection in the
# RoBMA simulation (n uniform on 10:40, delta ~ Normal(mu, 0.3), one-sided p < .05).
# Marginally over delta, t / sqrt(n * tau^2 + 1) is noncentral t with df = n - 1.
tau_sim <- 0.3
n_sim <- 10:40
nonsig <- data.frame(mu_true = c(0, 0.4, 0.8, 1.2))
nonsig$share_nonsignificant <- sapply(nonsig$mu_true, function(mu) {
  scale_n <- sqrt(n_sim * tau_sim^2 + 1)
  mean(pt(qt(.95, n_sim - 1) / scale_n, n_sim - 1, ncp = sqrt(n_sim) * mu / scale_n))
})
write.csv(nonsig, "outputs/simulation/robma_nonsignificant_before_selection.csv", row.names = FALSE)


rs <- read.csv("outputs/simulation/robma_summary.csv", stringsAsFactors = FALSE)
rs$precision <- factor(rs$precision, levels = c("conventional", "design"),
                       labels = c("Conventional SE", "Modified SE"))
rs$selection <- factor(ifelse(rs$retain == 1, "No selective publication", "Strong selective publication"),
                       levels = c("No selective publication", "Strong selective publication"))
key_r <- c("mu_true", "retain", "precision", "selection", "reps")
long_r <- rbind(
  data.frame(rs[, key_r], panel = "Model-averaged estimate", value = rs$mean_estimate),
  data.frame(rs[, key_r], panel = "Posterior weight on PET or PEESE", value = rs$mean_P_PET_PEESE),
  data.frame(rs[, key_r], panel = "Share with publication bias BF > 3", value = rs$share_BF_bias_over_3)
)
long_r$panel <- factor(long_r$panel, levels = unique(long_r$panel))
ref_r <- data.frame(panel = factor("Model-averaged estimate", levels = levels(long_r$panel)), x = c(0, 1.2), y = c(0, 1.2))
cols_r <- pet_pal_methods[c("Conventional SE", "Modified SE")]

p5 <- ggplot(long_r, aes(mu_true, value, colour = precision, linetype = selection)) +
  pet_panel_axes() +
  geom_hline(yintercept = 0, colour = "#E6E9EF", linewidth = 0.35) +
  geom_line(data = ref_r, aes(x, y, linewidth = "True effect"), colour = "#D0D6DF", inherit.aes = FALSE) +
  scale_linewidth_manual(values = c("True effect" = 1.9), name = NULL,
                         guide = guide_legend(order = 2, override.aes = list(colour = "#C8CFD9"))) +
  geom_line(linewidth = 0.85) +
  geom_point(shape = 21, aes(fill = precision), colour = "white", stroke = 0.4, size = 2.2, show.legend = FALSE) +
  facet_wrap(~ panel, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = cols_r, name = NULL, guide = guide_legend(order = 1)) +
  scale_fill_manual(values = cols_r, guide = "none") +
  scale_linetype_manual(values = c("solid", "22"), name = NULL, guide = guide_legend(order = 3)) +
  scale_x_continuous(breaks = c(0, 0.4, 0.8, 1.2), labels = fmt_minus, expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(labels = fmt_minus, expand = expansion(mult = c(0.05, 0.06))) +
  labs(x = "True mean effect", y = NULL) +
  theme_pet(base_size = 10.0) +
  theme(axis.line = element_blank(), strip.clip = "off",
        strip.text = element_text(size = 9.6, face = "bold", colour = pet_ink, margin = margin(b = 7)),
        panel.spacing.x = unit(18, "pt"), legend.box = "vertical",
        legend.spacing.y = unit(0.04, "cm"), legend.key.width = unit(1.8, "lines"))
save_fig(p5, "fig5_sim_robma.png", w = 8.2, h = 3.7)

# ---------------------------------------------------------------------------
# Figure 6: 2 x 2 funnel comparison (Probabilistic cuing and Mental fatigue)
# ---------------------------------------------------------------------------

cuing <- read.csv("data/probabilistic_cuing.csv", stringsAsFactors = FALSE)
fatigue <- read.csv("data/mental_fatigue.csv", stringsAsFactors = FALSE)
cases_sum <- read.csv("outputs/reanalysis/study2_cases.csv", stringsAsFactors = FALSE)

d6 <- rbind(
  data.frame(case = "Probabilistic cuing", g = cuing$yi, se = cuing$sei, p = cuing$design_precision),
  data.frame(case = "Mental fatigue",      g = fatigue$yi, se = fatigue$sei, p = fatigue$design_precision)
)
case_levels <- c("Probabilistic cuing", "Mental fatigue")
d6$case <- factor(d6$case, levels = case_levels)
un6 <- data.frame(
  case = factor(case_levels, levels = case_levels),
  g = c(
    cases_sum$unadjusted[cases_sum$dataset == "probabilistic_cuing"],
    cases_sum$unadjusted[cases_sum$dataset == "mental_fatigue"]
  )
)

ymaxes <- aggregate(cbind(se, p) ~ case, d6, max)
ymaxes$ymax <- pmax(ymaxes$se, ymaxes$p) * 1.08
xr <- do.call(rbind, lapply(split(d6, d6$case), function(x) {
  r <- range(x$g, 0); pad <- diff(r) * 0.08
  data.frame(case = x$case[1], lo = r[1] - pad, hi = r[2] + pad)
}))
meta_col <- merge(merge(ymaxes[, c("case", "ymax")], xr, by = "case"), un6, by = "case")
fmt_num <- function(v) sub("^-", "−", sprintf("%.2f", v))

build_row6 <- function(kind, ylab_expr, show_strips = TRUE, show_xlab = FALSE, tag_txt = NULL) {
  z <- c(qnorm(0.975), qnorm(0.9995))
  pts <- data.frame(case = d6$case, g = d6$g, y = if (kind == "conv") d6$se else d6$p)
  bands <- do.call(rbind, lapply(seq_len(nrow(meta_col)), function(i) {
    yv <- seq(0, meta_col$ymax[i], length.out = 220)
    lo_x <- meta_col$lo[i]; hi_x <- meta_col$hi[i]
    do.call(rbind, lapply(1:2, function(j) {
      b <- if (kind == "conv") z[j] * yv else {
        ifelse(z[j]^2 * yv^2 / 2 < 1, z[j] * yv / sqrt(pmax(1 - z[j]^2 * yv^2 / 2, 1e-9)), Inf)
      }
      data.frame(case = meta_col$case[i], level = j, y = yv, lo = pmax(-b, lo_x), hi = pmin(b, hi_x))
    }))
  }))
  lnB <- do.call(rbind, lapply(seq_len(nrow(meta_col)), function(i) {
    cs <- meta_col$case[i]; x <- d6[d6$case == cs, ]
    pr <- if (kind == "conv") x$se else x$p; w <- 1 / pr^2
    pet <- coef(lm(x$g ~ pr, weights = w)); pe <- coef(lm(x$g ~ I(pr^2), weights = w))
    s <- seq(0, meta_col$ymax[i], length.out = 220)
    l <- rbind(
      data.frame(case = cs, model = "PET",   y = s, g = unname(pet[1] + pet[2] * s)),
      data.frame(case = cs, model = "PEESE", y = s, g = unname(pe[1]  + pe[2]  * s^2))
    )
    l[l$g >= meta_col$lo[i] & l$g <= meta_col$hi[i], ]
  }))
  ends <- do.call(rbind, lapply(seq_len(nrow(meta_col)), function(i) {
    cs <- meta_col$case[i]; x <- d6[d6$case == cs, ]
    pr <- if (kind == "conv") x$se else x$p; w <- 1 / pr^2
    pet0 <- coef(lm(x$g ~ pr, weights = w))[[1]]; pe0 <- coef(lm(x$g ~ I(pr^2), weights = w))[[1]]
    data.frame(case = cs, model = c("PET", "PEESE"), g = c(pet0, pe0), y = 0, col = c(col_pet, col_peese))
  }))
  lab <- do.call(rbind, lapply(seq_len(nrow(meta_col)), function(i) {
    cs <- meta_col$case[i]; cname <- as.character(cs); x <- d6[d6$case == cs, ]
    pr <- if (kind == "conv") x$se else x$p; w <- 1 / pr^2
    pet0 <- coef(lm(x$g ~ pr, weights = w))[[1]]; pe0 <- coef(lm(x$g ~ I(pr^2), weights = w))[[1]]
    is_left <- (cname == "Mental fatigue") || (kind == "des")
    is_low  <- (kind == "des")
    yv <- if (is_low) meta_col$ymax[i] * 0.68 else meta_col$ymax[i] * 0.04
    xv <- if (is_left) meta_col$lo[i] + (meta_col$hi[i] - meta_col$lo[i]) * 0.03
          else meta_col$hi[i] - (meta_col$hi[i] - meta_col$lo[i]) * 0.03
    data.frame(case = cs, x = xv, y = yv, hj = if (is_left) 0 else 1,
               text = sprintf("Unadj. %s\nPET %s\nPEESE %s", fmt_num(meta_col$g[i]), fmt_num(pet0), fmt_num(pe0)))
  }))
  corners <- rbind(data.frame(case = meta_col$case, g = meta_col$lo, y = 0),
                   data.frame(case = meta_col$case, g = meta_col$hi, y = meta_col$ymax))

  ggplot() +
    geom_blank(data = corners, aes(x = g, y = y)) +
    geom_rect(data = meta_col, aes(xmin = lo, xmax = hi, ymin = 0, ymax = ymax), fill = sig_fills[["p001"]]) +
    geom_ribbon(data = bands[bands$level == 2, ], aes(y = y, xmin = lo, xmax = hi), fill = sig_fills[["p05"]]) +
    geom_ribbon(data = bands[bands$level == 1, ], aes(y = y, xmin = lo, xmax = hi), fill = sig_fills[["ns"]]) +
    pet_funnel_axes() +
    geom_vline(xintercept = 0, colour = "#AEB6C2", linewidth = 0.35, linetype = "dotted") +
    geom_vline(data = un6, aes(xintercept = g), colour = pet_ink, linewidth = 0.48) +
    geom_point(data = pts, aes(x = g, y = y), shape = 21, fill = "#4A525D", colour = "white", stroke = 0.28, size = 1.85, alpha = 0.80) +
    geom_path(data = lnB[lnB$model == "PET", ], aes(x = g, y = y), colour = col_pet, linetype = "solid", linewidth = 0.92) +
    geom_path(data = lnB[lnB$model == "PEESE", ], aes(x = g, y = y), colour = col_peese, linetype = "22", linewidth = 0.88) +
    geom_point(data = ends, aes(x = g, y = y), shape = 21, fill = ends$col, colour = "white", stroke = 0.35, size = 2.4) +
    geom_label(data = lab, aes(x = x, y = y, label = text, hjust = hj), vjust = 1, family = "Noto Sans",
               size = 2.85, colour = pet_ink, linewidth = 0, fill = "white", alpha = 0.88, lineheight = 1.02) +
    scale_y_reverse(expand = expansion(mult = c(0, 0.035)), labels = fmt_minus) +
    scale_x_continuous(expand = c(0, 0), labels = fmt_minus) +
    facet_wrap(~ case, nrow = 1, scales = "free") +
    labs(tag = tag_txt,
         x = if (show_xlab) expression("Observed effect (" * italic(d)[italic(z)] * ")") else NULL,
         y = ylab_expr) +
    theme_pet(base_size = 9.8) +
    theme(axis.line = element_blank(), strip.clip = "off",
          strip.text = if (show_strips) element_text(size = 10.2, face = "bold", colour = pet_ink, margin = margin(b = 7)) else element_blank(),
          panel.spacing.x = unit(18, "pt"), legend.position = "none")
}

leg6_plot <- ggplot() +
  geom_line(data = data.frame(x = rep(c(0, 1), 3), y = 1,
                              lkey = factor(rep(line_levels_me, each = 2), levels = line_levels_me)),
            aes(x = x, y = y, colour = lkey, linetype = lkey), alpha = 0) +
  geom_tile(data = data.frame(x = 1:3, y = 1, skey = factor(sig_levels, levels = sig_levels)),
            aes(x = x, y = y, fill = skey), alpha = 0) +
  scale_colour_manual(values = c("Unadjusted" = pet_ink, "PET" = col_pet, "PEESE" = col_peese), name = "Lines:",
                      guide = guide_legend(order = 1, nrow = 1, override.aes = list(alpha = 1, linewidth = c(0.55, 0.92, 0.88)))) +
  scale_linetype_manual(values = c("Unadjusted" = "solid", "PET" = "solid", "PEESE" = "22"), name = "Lines:",
                        guide = guide_legend(order = 1, nrow = 1)) +
  scale_fill_manual(values = sig_fills, labels = sig_labels, name = "Contours:",
                    guide = guide_legend(order = 2, nrow = 1, keywidth = unit(0.42, "cm"), keyheight = unit(0.32, "cm"),
                                         override.aes = list(alpha = 1, colour = "#B8C0CC", linewidth = 0.35))) +
  theme_void(base_size = 9.2, base_family = "Noto Sans") +
  theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(0.55, "cm"),
        legend.title = element_text(size = 8.8, colour = pet_ink_soft),
        legend.text = element_text(size = 8.8, colour = pet_ink), plot.margin = margin(0, 0, 0, 0))

agg_png(file.path(fig_dir, "fig6_study2_cases.png"), width = 7.4, height = 5.4, units = "in", res = 300)
p6 <- (build_row6("conv", "Conventional\nstandard error", TRUE, FALSE, "A") /
       build_row6("des", expression(atop("Modified SE", "(1/" * sqrt(italic(n)) * ")")), FALSE, TRUE, "B") /
       wrap_elements(get_leg_grob(leg6_plot))) +
  plot_layout(heights = c(1, 1.04, 0.14))
print(p6); invisible(dev.off())

# ---------------------------------------------------------------------------
# Figure 7 (27 MetaLab funnels), Figure 8 (dumbbell), & Figure S8 (95% CIs)
# ---------------------------------------------------------------------------

ml_k10 <- ml_sum[ml_sum$k >= 10, ]
ml_k10 <- ml_k10[order(ml_k10$unexplained_se_var), ]
stopifnot(nrow(ml_k10) == 27L)

kinds_m <- c("Conventional SE", "Modified SE")
cols_m <- pet_pal_methods[kinds_m]
fmt_prop <- function(v) sub("^0", "", sprintf("%.2f", v))

# Figure 7: 27-panel MetaLab funnel grid with legend tucked into empty cell 28
pts7 <- lin7 <- est7 <- lim7 <- list()
for (i in seq_len(nrow(ml_k10))) {
  e <- ml_eff[ml_eff$dataset == ml_k10$dataset[i], ]
  pn <- ml_k10$label[i]
  b_ord <- coef(lm(e$yi ~ e$sei, weights = 1 / e$sei^2))
  b_des <- coef(lm(e$yi ~ e$design_precision, weights = 1 / e$design_precision^2))
  r <- range(c(e$yi, 0, b_ord[1], b_des[1]))
  pad <- diff(r) * 0.06
  pts7[[i]] <- data.frame(panel = pn, g = e$yi, y = e$sei)
  s <- seq(0, max(e$sei), length.out = 100)
  l <- data.frame(panel = pn, y = s, g = b_ord[1] + b_ord[2] * s)
  lin7[[i]] <- l[l$g >= r[1] - pad & l$g <= r[2] + pad, ]
  est7[[i]] <- data.frame(panel = pn, kind = kinds_m, g = unname(c(b_ord[1], b_des[1])))
  lim7[[i]] <- data.frame(panel = pn, g = c(r[1] - pad, r[2] + pad))
}
pts7 <- do.call(rbind, pts7); lin7 <- do.call(rbind, lin7)
est7 <- do.call(rbind, est7); lim7 <- do.call(rbind, lim7)
est7$kind <- factor(est7$kind, levels = kinds_m)
centre7 <- data.frame(panel = ml_k10$label, g = ml_k10$unadjusted)
for (nm in c("pts7", "lin7", "est7", "lim7", "centre7")) {
  z <- get(nm); z$panel <- factor(z$panel, levels = ml_k10$label); assign(nm, z)
}

p7 <- ggplot() +
  geom_blank(data = lim7, aes(x = g, y = 0)) +
  pet_funnel_axes(lw = 0.36) +
  geom_vline(xintercept = 0, colour = "#C5CCD6", linewidth = 0.30, linetype = "dotted") +
  geom_vline(data = centre7, aes(xintercept = g), colour = pet_ink, linewidth = 0.40) +
  geom_point(data = pts7, aes(g, y), size = 0.55, alpha = 0.58, colour = "#4A525D") +
  geom_path(data = lin7, aes(g, y), colour = cols_m[[1]], linewidth = 0.70) +
  geom_point(data = est7, aes(g, 0, fill = kind), shape = 21, colour = "white", stroke = 0.32, size = 1.95) +
  scale_y_reverse(expand = expansion(mult = c(0.03, 0.12)), labels = fmt_minus) +
  scale_x_continuous(labels = fmt_minus, n.breaks = 4) +
  scale_fill_manual(values = cols_m, guide = "none") +
  facet_wrap(~ panel, ncol = 4, scales = "free") +
  coord_cartesian(clip = "off") +
  labs(x = expression("Observed effect (Hedges' " * italic(g) * ")"),
       y = "Conventional standard error (more precise studies higher)") +
  theme_pet(base_size = 7.8) +
  theme(axis.line = element_blank(), strip.clip = "off",
        strip.text = element_text(size = 6.4, face = "bold", colour = pet_ink, margin = margin(b = 4, t = 2)),
        panel.spacing.x = unit(14, "pt"), panel.spacing.y = unit(10, "pt"),
        legend.position = "none", plot.margin = margin(6, 8, 6, 6))

leg7_grob <- gTree(children = gList(
  textGrob("Legend", x = unit(0.02, "npc"), y = unit(0.84, "npc"), just = "left",
           gp = gpar(fontfamily = "Noto Sans", fontface = "bold", fontsize = 7.0, col = pet_ink)),
  segmentsGrob(x0 = unit(0.02, "npc"), x1 = unit(0.14, "npc"), y0 = unit(0.67, "npc"), y1 = unit(0.67, "npc"),
               gp = gpar(col = pet_ink, lwd = 1.3)),
  textGrob("Unadjusted mean", x = unit(0.19, "npc"), y = unit(0.67, "npc"), just = "left",
           gp = gpar(fontfamily = "Noto Sans", fontsize = 6.5, col = pet_ink)),
  segmentsGrob(x0 = unit(0.02, "npc"), x1 = unit(0.14, "npc"), y0 = unit(0.51, "npc"), y1 = unit(0.51, "npc"),
               gp = gpar(col = cols_m[[1]], lwd = 1.6)),
  textGrob("Conventional PET", x = unit(0.19, "npc"), y = unit(0.51, "npc"), just = "left",
           gp = gpar(fontfamily = "Noto Sans", fontsize = 6.5, col = pet_ink)),
  pointsGrob(x = unit(0.08, "npc"), y = unit(0.35, "npc"), pch = 21, size = unit(2.2, "mm"),
             gp = gpar(col = "white", fill = cols_m[[1]], lwd = 0.7)),
  textGrob("Conventional SE", x = unit(0.19, "npc"), y = unit(0.35, "npc"), just = "left",
           gp = gpar(fontfamily = "Noto Sans", fontsize = 6.5, col = pet_ink)),
  pointsGrob(x = unit(0.08, "npc"), y = unit(0.20, "npc"), pch = 21, size = unit(2.2, "mm"),
             gp = gpar(col = "white", fill = cols_m[[2]], lwd = 0.7)),
  textGrob("Modified SE", x = unit(0.19, "npc"), y = unit(0.20, "npc"), just = "left",
           gp = gpar(fontfamily = "Noto Sans", fontsize = 6.5, col = pet_ink)),
  textGrob("(PET intercepts on top axis)", x = unit(0.02, "npc"), y = unit(0.06, "npc"), just = "left",
           gp = gpar(fontfamily = "Noto Sans", fontsize = 5.9, col = pet_ink_soft))
))

agg_png(file.path(fig_dir, "fig7_metalab_grid.png"), width = 7.2, height = 8.1, units = "in", res = 300)
gt7 <- ggplotGrob(p7)
panels7 <- gt7$layout[grepl("^panel-", gt7$layout$name), ]
gt7 <- gtable::gtable_add_grob(gt7, leg7_grob,
                               t = max(panels7$t) - 1, b = max(panels7$b),
                               l = max(panels7$l), r = max(panels7$r),
                               clip = "off", name = "cell28-legend")
grid.draw(gt7); invisible(dev.off())

# Compute PET-PEESE point estimates and 95% CIs across all 27 literatures (k >= 10)
pp_list <- lapply(seq_len(nrow(ml_k10)), function(i) {
  e <- ml_eff[ml_eff$dataset == ml_k10$dataset[i], ]
  wls <- wls_pet_peese(e)
  list(
    conv = pet_peese_rule(wls, "conventional", ml_k10$effect_direction[i]),
    des  = pet_peese_rule(wls, "design", ml_k10$effect_direction[i])
  )
})
ml_k10$petpeese_conv <- vapply(pp_list, function(x) x$conv$estimate, numeric(1))
ml_k10$petpeese_des  <- vapply(pp_list, function(x) x$des$estimate,  numeric(1))
ml_k10$ylabel <- sprintf("%s (%s)", ml_k10$label, fmt_prop(ml_k10$unexplained_se_var))
y_levels_ml <- rev(ml_k10$ylabel)
ml_k10$ynum <- match(ml_k10$ylabel, y_levels_ml)
n_high_ml <- sum(ml_k10$unexplained_se_var > 0.33)
thresh_y_ml <- n_high_ml + 0.5
stripe_ml <- data.frame(
  ymin = seq(1, length(y_levels_ml), by = 2) - 0.5,
  ymax = seq(1, length(y_levels_ml), by = 2) + 0.5
)

# Figure 8: Dumbbell comparison of PET-PEESE (Panel A) and RoBMA (Panel B)
key_levels8 <- c("Unadjusted", "Conventional SE", "Modified SE")
fill_vals8 <- c(
  "Unadjusted"             = "white",
  "Conventional SE"        = pet_pal_methods[["Conventional SE"]],
  "Modified SE" = pet_pal_methods[["Modified SE"]]
)

make_dumb_panel <- function(conv_vec, des_vec, title_txt, tag_txt, show_y = TRUE, show_thresh_lab = FALSE) {
  seg <- data.frame(ynum = ml_k10$ynum, conv = conv_vec, des = des_vec)
  p <- ggplot() +
    geom_rect(data = stripe_ml, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
              fill = "#F8F9FB", inherit.aes = FALSE) +
    geom_hline(yintercept = thresh_y_ml, colour = "#8C96A5", linewidth = 0.40, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = "#AEB6C2", linewidth = 0.38, linetype = "dotted") +
    geom_segment(data = seg, aes(x = conv, xend = des, y = ynum, yend = ynum),
                 colour = "#9CA6B4", linewidth = 0.72) +
    geom_point(data = data.frame(ynum = ml_k10$ynum, est = ml_k10$unadjusted), aes(x = est, y = ynum),
               shape = 23, fill = "white", colour = pet_ink, size = 2.35, stroke = 0.78) +
    geom_point(data = data.frame(ynum = ml_k10$ynum, est = conv_vec), aes(x = est, y = ynum),
               shape = 21, fill = fill_vals8[["Conventional SE"]], colour = "white", size = 2.15, stroke = 0.28) +
    geom_point(data = data.frame(ynum = ml_k10$ynum, est = des_vec), aes(x = est, y = ynum),
               shape = 21, fill = fill_vals8[["Modified SE"]], colour = "white", size = 2.15, stroke = 0.28) +
    annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf, colour = pet_axis_col, linewidth = 0.42) +
    scale_x_continuous(limits = c(-1.12, 2.12), breaks = c(-1, 0, 1, 2), expand = c(0, 0), labels = fmt_minus) +
    scale_y_continuous(breaks = seq_along(y_levels_ml), labels = y_levels_ml, expand = expansion(add = c(0.6, 0.6))) +
    labs(tag = tag_txt, title = title_txt, x = expression("Estimate (Hedges' " * italic(g) * ")"), y = NULL) +
    theme_pet(base_size = 9.2) +
    theme(axis.line = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = if (show_y) element_text(size = 8.2, colour = pet_ink, margin = margin(r = 5)) else element_blank(),
          plot.title = element_text(size = 10.0, face = "bold", hjust = 0.5, colour = pet_ink, margin = margin(b = 6)),
          plot.margin = margin(6, 8, 4, if (show_y) 6 else 4), legend.position = "none")
  if (show_thresh_lab) {
    p <- p + annotate("text", x = 2.08, y = thresh_y_ml - 0.18,
                      label = expression("1 − " * italic(R)^2 * " > .33"),
                      hjust = 1, vjust = 1, family = "Noto Sans", size = 2.75, colour = pet_ink_soft)
  }
  p
}

p8_a <- make_dumb_panel(ml_k10$petpeese_conv, ml_k10$petpeese_des, "PET-PEESE", "A", TRUE, FALSE)
p8_b <- make_dumb_panel(ml_k10$robma_mu_conventional, ml_k10$robma_mu_design, "RoBMA", "B", FALSE, TRUE)

leg8_plot <- ggplot(data.frame(x = 1:3, y = 1, key = factor(key_levels8, levels = key_levels8)),
                    aes(x = x, y = y, fill = key)) +
  geom_point(alpha = 0) +
  scale_fill_manual(
    values = fill_vals8, name = NULL,
    guide = guide_legend(nrow = 1, override.aes = list(
      alpha = 1, shape = c(23, 21, 21), fill = unname(fill_vals8),
      colour = c(pet_ink, fill_vals8[["Conventional SE"]], fill_vals8[["Modified SE"]]),
      size = c(2.4, 2.3, 2.3), stroke = c(0.8, 0.3, 0.3)
    ))
  ) +
  theme_void(base_size = 9.0, base_family = "Noto Sans") +
  theme(legend.position = "bottom", legend.text = element_text(size = 8.8, colour = pet_ink), plot.margin = margin(0, 0, 0, 0))

agg_png(file.path(fig_dir, "fig8_metalab_dumbbell.png"), width = 7.6, height = 6.1, units = "in", res = 300)
p8 <- ((p8_a + p8_b + plot_layout(widths = c(1, 1))) / wrap_elements(get_leg_grob(leg8_plot))) +
  plot_layout(heights = c(1, 0.065))
print(p8); invisible(dev.off())

# Figure S8: Unadjusted and PET-PEESE estimates with 95% CIs across all 27 MetaLab literatures (k >= 10)
pp_rows <- lapply(seq_len(nrow(ml_k10)), function(i) {
  pp_c <- pp_list[[i]]$conv
  pp_d <- pp_list[[i]]$des
  rbind(
    data.frame(ylabel = ml_k10$ylabel[i], which = "Unadjusted",
               est = ml_k10$unadjusted[i], lo = ml_k10$unadjusted_lower[i], hi = ml_k10$unadjusted_upper[i]),
    data.frame(ylabel = ml_k10$ylabel[i], which = "PET-PEESE (conventional SE)",
               est = pp_c$estimate, lo = pp_c$lower, hi = pp_c$upper),
    data.frame(ylabel = ml_k10$ylabel[i], which = "PET-PEESE (modified SE)",
               est = pp_d$estimate, lo = pp_d$lower, hi = pp_d$upper)
  )
})
est_s8 <- do.call(rbind, pp_rows)
est_s8$ylabel <- factor(est_s8$ylabel, levels = y_levels_ml)
est_s8$which <- factor(est_s8$which, levels = c(
  "Unadjusted", "PET-PEESE (conventional SE)", "PET-PEESE (modified SE)"
))
lim_s8 <- c(-2.0, 3.0)
est_s8$lo_s <- pmin(pmax(est_s8$lo, lim_s8[1]), lim_s8[2])
est_s8$hi_s <- pmin(pmax(est_s8$hi, lim_s8[1]), lim_s8[2])
est_s8$clip_hi <- est_s8$hi > lim_s8[2]
dodge_offsets <- c("Unadjusted" = -0.22, "PET-PEESE (conventional SE)" = 0, "PET-PEESE (modified SE)" = 0.22)
est_s8$ynum <- as.numeric(est_s8$ylabel) + unname(dodge_offsets[as.character(est_s8$which)])
cols_s8 <- c("Unadjusted" = "#646C77",
             "PET-PEESE (conventional SE)" = pet_pal_methods[["Conventional SE"]],
             "PET-PEESE (modified SE)" = pet_pal_methods[["Modified SE"]])

p_s8 <- ggplot(est_s8, aes(x = est, y = ynum, colour = which)) +
  geom_rect(data = stripe_ml, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
            fill = "#F8F9FB", inherit.aes = FALSE) +
  geom_hline(yintercept = thresh_y_ml, colour = "#8C96A5", linewidth = 0.42, linetype = "dashed") +
  annotate("text", x = lim_s8[2] - 0.04, y = thresh_y_ml - 0.16,
           label = expression("1 − " * italic(R)^2 * " > .33"),
           hjust = 1, vjust = 1, family = "Noto Sans", size = 2.85, colour = pet_ink_soft) +
  geom_vline(xintercept = 0, colour = "#AEB6C2", linewidth = 0.40, linetype = "dotted") +
  geom_segment(aes(x = lo_s, xend = hi_s, y = ynum, yend = ynum), linewidth = 0.42) +
  geom_segment(data = est_s8[est_s8$clip_hi, ],
               aes(x = lim_s8[2] - 0.12, xend = lim_s8[2], y = ynum, yend = ynum, colour = which),
               linewidth = 0.42, arrow = arrow(length = unit(1.5, "mm"), type = "closed"),
               inherit.aes = FALSE, show.legend = FALSE) +
  geom_point(size = 1.75) +
  scale_colour_manual(values = cols_s8, name = NULL) +
  scale_x_continuous(limits = lim_s8, breaks = seq(-2, 3, by = 1), expand = expansion(mult = c(0.02, 0.02)), labels = fmt_minus) +
  scale_y_continuous(breaks = seq_along(y_levels_ml), labels = y_levels_ml, expand = expansion(add = c(0.6, 0.6))) +
  labs(x = expression("Estimate (Hedges' " * italic(g) * ") with 95% confidence interval"), y = NULL) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.3, linewidth = 0.6))) +
  theme_pet(base_size = 9.2) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 8.4, colour = pet_ink, margin = margin(r = 4)),
        legend.position = "bottom", legend.location = "plot",
        legend.text = element_text(size = 8.6, colour = pet_ink),
        legend.margin = margin(t = 2, b = 0), plot.margin = margin(6, 10, 6, 6))
save_fig(p_s8, "figS8_metalab_estimates.png", w = 7.2, h = 7.4)

message("All 16 figures and simulation summary tables generated in outputs/figures/.")
