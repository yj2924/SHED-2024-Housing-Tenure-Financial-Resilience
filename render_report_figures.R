# render_report_figures.R
# Draws the report figures from the aggregate result tables written by
# SHED_Group4_Complete_Analysis.R. It does not need the SHED microdata.
#
# Usage: Rscript render_report_figures.R <results_dir> <figure_dir>
# Example: Rscript render_report_figures.R results results/figures
#
# Figures written: fig2_q1_adjustment.pdf, fig3_q2_bootstrap.pdf,
# fig4_q3_age.pdf, fig5_sensitivity.pdf, figA1_empirical_logits.pdf,
# figA2_smd.pdf

args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args) >= 1) args[1] else "results"
figure_dir <- if (length(args) >= 2) args[2] else file.path(output_dir, "figures")
if (!dir.exists(output_dir)) stop("Results directory not found: ", output_dir)
# All figures are drawn from the aggregate result files written above.
fig_dir <- figure_dir
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
col_owner <- "#424B55"; col_outright <- "#8E979E"; col_renter <- "#117168"; col_grid <- "#E2E5E7"
read_result <- function(name) read.csv(file.path(output_dir, name), stringsAsFactors = FALSE)
open_pdf <- function(name, width, height) {
  pdf(file.path(fig_dir, name), width = width, height = height, family = "Helvetica", useDingbats = FALSE)
  par(mgp = c(1.85, 0.45, 0), tcl = -0.22, cex.axis = .80, cex.lab = .85, las = 1)
}
forest <- function(labels, est, lo, hi, xlim, xlab, cols = col_owner, pch = 16, ref = 0) {
  k <- length(labels); y <- rev(seq_len(k))
  plot.new(); plot.window(xlim, c(.5, k + .5), xaxs = "i", yaxs = "i")
  abline(v = pretty(xlim), col = col_grid, lwd = .6); abline(v = ref, col = "#949CA1", lwd = .9)
  ok <- is.finite(lo) & is.finite(hi)
  segments(lo[ok], y[ok], hi[ok], y[ok], col = rep(cols, length.out = k)[ok], lwd = 1.35)
  points(est, y, pch = pch, col = cols, cex = .85)
  axis(1, at = pretty(xlim), lwd = 0, lwd.ticks = .6)
  axis(2, at = y, labels = labels, tick = FALSE, cex.axis = .76)
  title(xlab = xlab)
  invisible(y)
}

# Figure 2. Q1: standardized gap under cumulative adjustment and in the savings subsample
local({
  q1 <- read_result("q1_sequential.csv"); st <- read_result("q2_state.csv")
  sv <- read_result("q1_savings.csv")
  labels <- c("M0 Reference controls", "M1 + Household composition", "M2 + Race/ethnicity, gender",
              "M3 + Geography", "M4 + Background and health", "M5 + Wealth proxies",
              "M6 + Savings account", "S0 Savings subsample: reference", "S1 + M4 controls and wealth",
              "S2 + Savings amount")
  est <- c(q1$gap_pp, sv$gap_pp); lo <- c(q1$gap_lower_pp, sv$gap_lower_pp); hi <- c(q1$gap_upper_pp, sv$gap_upper_pp)
  open_pdf("fig2_q1_adjustment.pdf", 7.2, 3.3)
  par(mar = c(3.0, 13.2, 0.8, 0.8))
  y <- forest(labels, est, lo, hi, c(-16, 8), "Renter minus owner gap (pp)",
              cols = c(rep(col_owner, 7), rep(col_renter, 3)))
  segments(st$state_lower_pp, y[1:7] - .22, st$state_upper_pp, y[1:7] - .22, col = col_outright, lwd = 1, lty = 1)
  abline(h = 3.5, col = "#949CA1", lwd = .6, lty = 2)
  legend("topright", c("Adult-level 95% CI", "State-clustered 95% CI", "Savings subsample (n = 2,168)"),
         col = c(col_owner, col_outright, col_renter), lwd = c(1.35, 1, 1.35), bty = "n", cex = .72)
  invisible(dev.off())
})

# Figure 3. Q2: adult-level versus state-level bootstrap distributions for the M0 gap
local({
  reps <- read_result("q2_bootstrap_replicates.csv"); cmp <- read_result("q2_bootstrap_comparison.csv")
  open_pdf("fig3_q2_bootstrap.pdf", 7.2, 2.7)
  par(mar = c(3.0, 3.4, 0.8, 0.8))
  da <- density(reps$adult); ds <- density(reps$state)
  plot(da, main = "", xlab = "Bootstrap standardized gap (pp)", ylab = "Density", col = col_owner, lwd = 1.6,
       xlim = c(-16, -6), ylim = c(0, max(da$y, ds$y) * 1.45), axes = FALSE, frame.plot = FALSE)
  lines(ds, col = col_renter, lwd = 1.6)
  abline(v = cmp$gap_pp[1], col = "#949CA1", lwd = .9)
  axis(1, lwd = 0, lwd.ticks = .6); axis(2, lwd = 0, lwd.ticks = .6)
  ia <- grep("resampling adults", cmp$method); is <- grep("whole states", cmp$method)
  legend("topleft", c(sprintf("Resampling adults: s.d %.2f, 95%% CI [%.1f, %.1f]", cmp$se_pp[ia], cmp$lower_pp[ia], cmp$upper_pp[ia]),
                      sprintf("Resampling states: s.d %.2f, 95%% CI [%.1f, %.1f]", cmp$se_pp[is], cmp$lower_pp[is], cmp$upper_pp[is])),
         col = c(col_owner, col_renter), lwd = 1.6, bty = "n", cex = .74)
  invisible(dev.off())
})

# Figure 4. Q3: age-specific gaps and held-out errors (two models)
local({
  margins <- read_result("model_standardized_by_age.csv")
  cv <- subset(read_result("cv_age_tenure.csv"), tenure == "Renter")
  bands <- c("18-29", "30-44", "45-59", "60-74", "75+")
  models <- c("reference", "age_interaction"); colors <- c(col_owner, col_renter); symbols <- c(1, 16)
  axis_y <- rev(seq_along(bands))
  open_pdf("fig4_q3_age.pdf", 7.2, 2.9)
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(8.5, 1.1))
  par(mar = c(2.95, 3.6, 1.75, 0.7))
  panel <- function(xlim, ticks, xlab, title) {
    plot.new(); plot.window(xlim, c(.5, 5.5), xaxs = "i", yaxs = "i")
    abline(v = ticks, col = col_grid, lwd = .6); abline(v = 0, col = "#949CA1", lwd = .9)
    axis(1, at = ticks, lwd = 0, lwd.ticks = .6); axis(2, at = axis_y, labels = bands, tick = FALSE)
    title(xlab = xlab); mtext(title, 3, line = .5, adj = 0, cex = .9, font = 2)
  }
  panel(c(-31, 3), c(-30, -20, -10, 0), "Renter minus owner (pp)", "A   Adjusted probability gap")
  for (i in seq_along(models)) {
    rows <- margins[margins$model == models[i], ]; rows <- rows[match(bands, rows$target), ]
    y <- axis_y + c(.15, -.15)[i]
    segments(rows$gap_lo, y, rows$gap_hi, y, col = colors[i], lwd = 1.35)
    points(rows$gap_pp, y, pch = symbols[i], col = colors[i], cex = .8, lwd = 1.15)
  }
  panel(c(-13.2, 6), c(-12, -8, -4, 0, 4), "Observed minus predicted (pp)", "B   Held-out error for renters")
  cv <- cv[match(bands, cv$age_group), ]
  segments(cv$ref_residual_pp, axis_y, cv$interaction_residual_pp, axis_y, col = "#9FA9AB", lwd = 1.1)
  points(cv$ref_residual_pp, axis_y, pch = 21, bg = "white", col = colors[1], cex = .83, lwd = 1.15)
  points(cv$interaction_residual_pp, axis_y, pch = 16, col = colors[2], cex = .70)
  par(mar = rep(0, 4)); plot.new()
  legend("center", c("Reference model", "Tenure-by-age interaction"), pch = symbols, col = colors,
         horiz = TRUE, bty = "n", cex = .84)
  invisible(dev.off())
})

# Figure 5. Sensitivity of the reference gap
local({
  sens <- read_result("sensitivity_reference_model.csv")
  resp <- read_result("report_response_sensitivity.csv")
  rows <- rbind(
    sens[1, c("specification", "gap_pp", "gap_lo", "gap_hi")],
    data.frame(specification = c("Exclude unusual payment answers", "Exclude imputed records"),
               gap_pp = resp$gap_pp, gap_lo = resp$gap_lower_pp, gap_hi = resp$gap_upper_pp),
    sens[-1, c("specification", "gap_pp", "gap_lo", "gap_hi")])
  open_pdf("fig5_sensitivity.pdf", 7.2, 3.2)
  par(mar = c(3.0, 15.0, 0.8, 0.8))
  forest(rows$specification, rows$gap_pp, rows$gap_lo, rows$gap_hi, c(-16, 0), "Renter minus owner gap (pp)",
         cols = c(col_renter, rep(col_owner, nrow(rows) - 1)))
  abline(v = rows$gap_pp[1], col = col_renter, lwd = .7, lty = 2)
  invisible(dev.off())
})

# Figure A1. Empirical logits by tenure group
local({
  inc <- read_result("eda_empirical_logit_income.csv"); age <- read_result("eda_empirical_logit_age.csv")
  groups <- c("Owner, mortgage", "Owner, outright", "Renter"); cols <- c(col_owner, col_outright, col_renter)
  open_pdf("figA1_empirical_logits.pdf", 7.2, 2.9)
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(8.5, 1.1))
  par(mar = c(3.0, 3.4, 1.8, 0.6))
  plot(NA, xlim = c(1, 15), ylim = c(-3, 4), xlab = "Income bracket (lowest to highest)", ylab = "Empirical logit", axes = FALSE)
  abline(h = -3:4, col = col_grid, lwd = .6)
  for (g in seq_along(groups)) { z <- inc[inc$tenure == groups[g], ]; z <- z[order(z$score), ]
    lines(z$score, z$logit, col = cols[g], lwd = 1.3); points(z$score, z$logit, col = cols[g], pch = 16, cex = .55) }
  axis(1, at = c(1, 5, 10, 15), lwd = 0, lwd.ticks = .6); axis(2, at = -3:4, lwd = 0, lwd.ticks = .6)
  mtext("A   By income", 3, line = .5, adj = 0, cex = .85, font = 2)
  plot(NA, xlim = c(18, 92), ylim = c(-3, 4), xlab = "Age (5-year bands with n >= 30)", ylab = "Empirical logit", axes = FALSE)
  abline(h = -3:4, col = col_grid, lwd = .6)
  for (g in seq_along(groups)) { z <- age[age$tenure == groups[g], ]; z <- z[order(z$mid), ]
    lines(z$mid, z$logit, col = cols[g], lwd = 1.3); points(z$mid, z$logit, col = cols[g], pch = 16, cex = .55) }
  axis(1, lwd = 0, lwd.ticks = .6); axis(2, at = -3:4, lwd = 0, lwd.ticks = .6)
  mtext("B   By age", 3, line = .5, adj = 0, cex = .85, font = 2)
  par(mar = rep(0, 4)); plot.new()
  legend("center", groups, col = cols, lwd = 1.3, pch = 16, horiz = TRUE, bty = "n", cex = .82)
  invisible(dev.off())
})

# Figure A2. Standardized mean differences, renters minus owners
local({
  smd <- read_result("eda_smd.csv"); smd <- smd[order(smd$smd), ]
  open_pdf("figA2_smd.pdf", 7.2, 3.6)
  par(mar = c(3.0, 11.5, 0.8, 0.8))
  k <- nrow(smd); y <- seq_len(k)
  plot.new(); plot.window(c(-1.2, 1.2), c(.5, k + .5), yaxs = "i")
  abline(v = c(-.1, .1), lty = 2, col = "#949CA1", lwd = .7); abline(v = 0, col = "#949CA1", lwd = .9)
  points(smd$smd, y, pch = 16, col = ifelse(smd$smd > 0, col_renter, col_owner), cex = .8)
  axis(1, lwd = 0, lwd.ticks = .6); axis(2, at = y, labels = paste(smd$covariate, smd$level, sep = ": "), tick = FALSE, cex.axis = .66)
  title(xlab = "Standardized mean difference (renters minus owners)")
  invisible(dev.off())
})
cat("\nFigures written to", fig_dir, "\n")
