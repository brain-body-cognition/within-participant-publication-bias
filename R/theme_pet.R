# Shared publication figure theme and palette.

pet_ink      <- "#1F242B"
pet_ink_soft <- "#4A525D"
pet_axis_col <- "#2B303A"
pet_grid_col <- "#ECEFF3"
pet_ref_col  <- "#C9CFD8"

pet_pal_methods <- c(
  "Conventional SE"              = "#B84A39",
  "Modified SE"                  = "#1D4E78",
  "Each study's own correlation" = "#5E8FB8",
  "Variance-stabilised effects"  = "#B5862C"
)

pet_pal_designs <- c(
  p90 = "#7A3E65",
  p80 = "#1D4E78",
  one = "#2F6B5E",
  two = "#646C77"
)

pet_pal_samples <- c("#2F6B5E", "#7A3E65", "#3B5B8C")

fmt_minus <- function(x) {
  out <- format(x, trim = TRUE, scientific = FALSE)
  sub("^-", "−", out)
}

pet_panel_axes <- function(lw = 0.42, col = pet_axis_col) {
  list(
    ggplot2::annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf, colour = col, linewidth = lw),
    ggplot2::annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf, colour = col, linewidth = lw)
  )
}

pet_funnel_axes <- function(lw = 0.42, col = pet_axis_col) {
  list(
    ggplot2::annotate("segment", x = -Inf, xend = Inf, y = Inf, yend = Inf, colour = col, linewidth = lw),
    ggplot2::annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf, colour = col, linewidth = lw),
    ggplot2::annotate("segment", x = -Inf, xend = Inf, y = 0, yend = 0, colour = "#D5DAE1", linewidth = 0.32)
  )
}

theme_pet <- function(base_size = 10.2, base_family = "Noto Sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text              = ggplot2::element_text(colour = pet_ink),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.border      = ggplot2::element_blank(),
      panel.grid        = ggplot2::element_blank(),
      axis.line         = ggplot2::element_line(colour = pet_axis_col, linewidth = 0.42),
      axis.ticks        = ggplot2::element_line(colour = pet_axis_col, linewidth = 0.38),
      axis.ticks.length = grid::unit(1.8, "mm"),
      axis.title.x      = ggplot2::element_text(size = base_size, colour = pet_ink, margin = ggplot2::margin(t = 7)),
      axis.title.y      = ggplot2::element_text(size = base_size, colour = pet_ink, margin = ggplot2::margin(r = 8)),
      axis.text         = ggplot2::element_text(size = base_size - 1.1, colour = pet_ink_soft),
      strip.background  = ggplot2::element_blank(),
      strip.text        = ggplot2::element_text(size = base_size - 0.3, face = "bold", colour = pet_ink,
                                                margin = ggplot2::margin(b = 5, t = 2)),
      strip.placement   = "outside",
      panel.spacing.x   = grid::unit(14, "pt"),
      panel.spacing.y   = grid::unit(12, "pt"),
      legend.position   = "bottom",
      legend.background = ggplot2::element_blank(),
      legend.key        = ggplot2::element_blank(),
      legend.title      = ggplot2::element_text(size = base_size - 0.7, colour = pet_ink_soft),
      legend.text       = ggplot2::element_text(size = base_size - 0.7, colour = pet_ink),
      plot.tag          = ggplot2::element_text(size = base_size + 2.2, face = "bold", colour = pet_ink),
      plot.margin       = ggplot2::margin(6, 8, 6, 6)
    )
}
