library(deSolve)
library(ggplot2)
library(cowplot)
library(readxl)

RUN_MASS_BALANCE_TESTS <- FALSE

col_cyano <- "#d95f02"
col_moss  <- "#1b9e77"
col_bistable <- "#7570b3"
col_bare <- "#ffffff"

lw <- 0.9

common_theme <- theme_classic(base_size = 8) +
  theme(
    axis.line = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    plot.margin = margin(5, 10, 7.5, 10),
    axis.text = element_text(size = 8),
    axis.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    legend.title = element_blank(),
    aspect.ratio = 1
  )

species_colors <- c("B0" = col_cyano, "B1" = col_moss)

category_order <- c("bare", "cyanobacteria", "moss", "true_bistable",
                     "bare_B0_mix", "bare_B1_mix", "bare_B0_B1_mix",
                     "coexistence_involved")
category_labels <- c(
  bare = "Bare", cyanobacteria = "B0", moss = "B1",
  true_bistable = "Bistable (B0 or B1 exclusively)",
  bare_B0_mix = "Bare / B0", bare_B1_mix = "Bare / B1",
  bare_B0_B1_mix = "Bare / B0 / B1",
  coexistence_involved = "Coexistence involved"
)
col_coexist <- "black"

category_bg <- c(
  bare = col_bare, cyanobacteria = col_cyano, moss = col_moss,
  true_bistable = col_bistable,
  bare_B0_mix = col_bare, bare_B1_mix = col_bare, bare_B0_B1_mix = col_bare,
  coexistence_involved = col_coexist
)
category_pattern <- c(
  bare = "none", cyanobacteria = "none", moss = "none", true_bistable = "none",
  bare_B0_mix = "stripe", bare_B1_mix = "stripe", bare_B0_B1_mix = "stripe",
  coexistence_involved = "none"
)
category_pattern_fill <- c(
  bare = col_bare, cyanobacteria = col_bare, moss = col_bare, true_bistable = col_bare,
  bare_B0_mix = col_cyano, bare_B1_mix = col_moss, bare_B0_B1_mix = col_bistable,
  coexistence_involved = col_moss
)

make_swatch <- function(bg, striped, line_col) {
  p <- ggplot(data.frame(x = 0, y = 0), aes(x, y)) +
    geom_tile(fill = bg, width = 0.9, height = 0.9, color = "black", linewidth = 0.3)
  if (striped) {
    p <- p + geom_segment(aes(x = -0.45, xend = 0.45, y = -0.45, yend = 0.45),
                           color = line_col, linewidth = 0.6)
  }
  p + xlim(-0.5, 0.5) + ylim(-0.5, 0.5) + coord_fixed(ratio = 1) + theme_void()
}

build_phase_legend <- function() {
  legend_categories <- c("bare", "cyanobacteria", "moss", "true_bistable",
                          "bare_B0_mix", "bare_B1_mix", "coexistence_involved")
  legend_display_labels <- c(bare = "Bare", cyanobacteria = "B0", moss = "B1",
                              true_bistable = "B0 / B1",
                              bare_B0_mix = "Bare / B0", bare_B1_mix = "Bare / B1",
                              coexistence_involved = "Coexistence")
  entries <- lapply(legend_categories, function(cat) {
    striped <- category_pattern[[cat]] == "stripe"
    swatch <- make_swatch(category_bg[[cat]], striped, category_pattern_fill[[cat]])
    label <- ggdraw() + draw_label(legend_display_labels[[cat]], size = 7, hjust = 0, x = 0.05)
    plot_grid(swatch, label, ncol = 2, rel_widths = c(0.3, 0.7))
  })
  plot_grid(plotlist = entries, ncol = 4, nrow = 2)
}

plot_phase_diagram <- function(df, xcol, ycol, xlab, ylab, example_points = NULL) {
  df$region <- factor(df$category, levels = category_order, labels = category_labels)
  df$pattern <- category_pattern[df$category]
  df$pattern_fill <- category_pattern_fill[df$category]

  xu <- sort(unique(df[[xcol]])); dx <- xu[2] - xu[1]
  yu <- sort(unique(df[[ycol]])); dy <- yu[2] - yu[1]

  striped_df <- df[df$pattern == "stripe", ]
  striped_df$x0 <- striped_df[[xcol]] - dx/2
  striped_df$x1 <- striped_df[[xcol]] + dx/2
  striped_df$y0 <- striped_df[[ycol]] - dy/2
  striped_df$y1 <- striped_df[[ycol]] + dy/2

  p <- ggplot() +
    geom_raster(data = df, aes(x = .data[[xcol]], y = .data[[ycol]], fill = region),
                show.legend = FALSE)

  if (nrow(striped_df) > 0) {
    p <- p + geom_segment(data = striped_df, aes(x = x0, xend = x1, y = y0, yend = y1,
                                                   color = pattern_fill),
                           linewidth = 0.15, show.legend = FALSE)
  }

  p <- p + scale_color_identity() +
    scale_fill_manual(values = setNames(category_bg, category_labels[category_order]), drop = FALSE)

  if (!is.null(example_points)) {
    p <- p + geom_point(data = example_points, aes(x = .data[[xcol]], y = .data[[ycol]]),
                         shape = 21, size = 3, stroke = 1, color = "black", fill = "white")
  }

  p + scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0), labels = function(y) y / 0.1) +
    labs(x = xlab, y = ylab) +
    common_theme
}

default_params_row1 <- list(
  mu0 = 0.005, mu1 = 0.001, d0 = 0.0001, d1 = 0.0005,
  K0 = 100.0, K1 = 500.0, alpha01 = 5.0, alpha10 = 0.05,
  theta = 5.0, G0 = 0.5, G1 = 0.1,
  w0 = 7.0, w1 = 30.0, V0 = 0.1, V1 = 0.1, c0 = 0.01, c1 = 0.1,
  Fmax = 0.05, m0 = 0.01, m1 = 0.001,
  I = 0.005, phi = 0.01, k = 0.01, lambda = 0.3
)

rhs_row1 <- function(t, y, p) {
  B0 <- max(y["B0"], 0); B1 <- max(y["B1"], 0)
  O0 <- y["O0"]; O1 <- y["O1"]; N <- max(y["N"], 0)

  q0 <- 1 / p$w0
  q1 <- 1 / p$w1

  crowd0 <- 1 - (B0 + p$alpha01 * B1) / p$K0
  crowd1 <- 1 - (B1 + p$alpha10 * B0) / p$K1

  photo0 <- 0.5 * p$G0 * crowd0
  photo1 <- 0.5 * p$G1 * crowd1

  upt_pot0 <- p$V0 * N / (N + p$c0)
  upt_pot1 <- p$V1 * N / (N + p$c1)

  F0 <- (photo0 - p$w0 * upt_pot0) / (p$theta + p$w0)
  F0 <- min(max(F0, 0), p$Fmax)

  F0_ret <- (1 - p$lambda) * F0

  gC0 <- photo0 - p$theta * F0
  gC1 <- photo1
  gN0 <- p$w0 * (upt_pot0 + F0_ret)
  gN1 <- p$w1 * upt_pot1

  g0 <- min(gC0, gN0)
  g1 <- min(gC1, gN1)

  growth0 <- g0 * B0
  growth1 <- g1 * B1
  pos0 <- max(growth0, 0); neg0 <- max(-growth0, 0)
  pos1 <- max(growth1, 0); neg1 <- max(-growth1, 0)

  demand0  <- q0 * pos0
  demand1  <- q1 * pos1
  fix0     <- F0 * B0
  fix0_ret <- F0_ret * B0
  fix0_leak <- p$lambda * F0 * B0
  uptake0  <- max(demand0 - fix0_ret, 0)
  leak0    <- max(fix0_ret - demand0, 0) + fix0_leak
  uptake1  <- demand1

  M0 <- (p$mu0 + p$d0) * B0
  M1 <- (p$mu1 + p$d1) * B1

  dB0 <- growth0 - M0
  dB1 <- growth1 - M1
  dO0 <- M0 + neg0 - (p$m0 + p$phi) * O0
  dO1 <- M1 + neg1 - (p$m1 + p$phi) * O1
  dN  <- p$I + p$m0 * q0 * O0 + p$m1 * q1 * O1 - uptake0 - uptake1 + leak0 - p$k * N
  dFIX <- fix0

  list(c(dB0, dB1, dO0, dO1, dN, dFIX))
}

run_row1 <- function(params, y0, t_max = 1000, n_eval = 400) {
  times <- seq(0, t_max, length.out = n_eval)
  out <- ode(y = y0, times = times, func = rhs_row1, parms = params,
             method = "lsoda", rtol = 1e-8, atol = 1e-10)
  as.data.frame(out)
}

y0_row1 <- c(B0 = 0.01, B1 = 0.01, O0 = 0.005, O1 = 0.005, N = 0.01, FIXCUM = 0)

mass_balance_test_row1 <- function(p = default_params_row1, y0 = y0_row1,
                                    t_max = 1000, tol = 1e-7) {
  p_sealed <- modifyList(p, list(I = 0, k = 0, phi = 0))
  out <- ode(y = y0, times = seq(0, t_max, by = 1), func = rhs_row1,
             parms = p_sealed, method = "lsoda", rtol = 1e-10, atol = 1e-12)
  totN <- out[, "B0"] / p$w0 + out[, "B1"] / p$w1 +
          out[, "O0"] / p$w0 + out[, "O1"] / p$w1 + out[, "N"]
  resid <- totN - out[, "FIXCUM"]
  drift <- max(abs(resid - resid[1]))
  cat(sprintf("Row 1 sealed N drift: %.3e  ->  %s\n",
              drift, if (drift < tol) "PASS" else "FAIL"))
  invisible(drift)
}

panelA_I  <- 0.05
panelA_d1_row1 <- 0.27
pA_row1 <- default_params_row1
pA_row1$d1 <- panelA_d1_row1
solA_row1 <- run_row1(pA_row1, y0_row1, t_max = 1000)
dfA_row1 <- rbind(
  data.frame(time = solA_row1$time, biomass = pmax(solA_row1$B0, 0), species = "B0"),
  data.frame(time = solA_row1$time, biomass = pmax(solA_row1$B1, 0), species = "B1")
)
p_panelA1 <- ggplot(dfA_row1, aes(time, biomass, color = species)) +
  geom_line(linewidth = lw) +
  scale_color_manual(values = species_colors) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Time (day)", y = "Biomass (g)") +
  common_theme +
  theme(legend.position = "none")

panelB_I  <- 0.10
panelB_d1_row1 <- 0.03
pB_row1 <- default_params_row1
pB_row1$I <- panelB_I
pB_row1$d1 <- panelB_d1_row1
solB_row1 <- run_row1(pB_row1, y0_row1, t_max = 1000)
dfB_row1 <- rbind(
  data.frame(time = solB_row1$time, biomass = pmax(solB_row1$B0, 0), species = "B0"),
  data.frame(time = solB_row1$time, biomass = pmax(solB_row1$B1, 0), species = "B1")
)
p_panelB1 <- ggplot(dfB_row1, aes(time, biomass, color = species)) +
  geom_line(linewidth = lw) +
  scale_color_manual(values = species_colors) +
  labs(x = "Time (day)", y = "Biomass (g)") +
  common_theme +
  theme(legend.position = "none")

phase_df1 <- as.data.frame(read_excel("~/Downloads/phase_diagram_data_row1.xlsx"))
example_points1 <- data.frame(I = c(panelA_I, panelB_I), d1 = c(panelA_d1_row1, panelB_d1_row1))
p_panelC1 <- plot_phase_diagram(
  phase_df1, "I", "d1",
  xlab = expression(paste("Nitrogen deposition rate (g day"^-1, ")")),
  ylab = expression(paste("B1 disturbance (events yr"^-1, ")")),
  example_points = example_points1
)

default_params_new <- list(
  mu0 = 0.005, mu1 = 0.001, d0 = 0.0001, d1 = 0.0005,
  K0 = 100.0, K1 = 500.0, alpha01 = 5.0, alpha10 = 0.05,
  theta = 5.0, theta_g0 = 0.5, k_g0 = 100.0, theta_g1 = 0.1, k_g1 = 1000.0,
  w0 = 7.0, w1 = 30.0, V0 = 0.1, V1 = 0.1, c0 = 0.01, c1 = 0.1, k_w = 100.0,
  f = 0.05, k_f = 500.0,
  m0 = 0.03, m1 = 0.001,
  I = 0.005, phi = 0.01, k = 0.01, lambda = 0.3,
  r0 = 10.0, r1 = 30.0, s = 3000.0, gamma = 0.5, P = 0.0
)

G0 <- function(H, p) p$theta_g0 * H / (H + p$k_g0)
G1 <- function(H, p) p$theta_g1 * H / (H + p$k_g1)
f_fix <- function(H, p) p$f * H / (H + p$k_f)
W_uptake <- function(H, p) H / (H + p$k_w)

rhs <- function(t, y, p) {
  B0 <- max(y["B0"], 0); B1 <- max(y["B1"], 0)
  O0 <- y["O0"]; O1 <- y["O1"]
  N  <- max(y["N"], 0);  H  <- max(y["H"], 0)

  q0 <- 1 / p$w0
  q1 <- 1 / p$w1

  Fceil <- f_fix(H, p)
  WH <- W_uptake(H, p)
  WM <- H / (H + p$k_g0)

  crowd0 <- 1 - (B0 + p$alpha01 * B1) / p$K0
  crowd1 <- 1 - (B1 + p$alpha10 * B0) / p$K1

  photo0 <- 0.5 * G0(H, p) * crowd0
  photo1 <- 0.5 * G1(H, p) * crowd1

  upt_pot0 <- p$V0 * N / (N + p$c0) * WH
  upt_pot1 <- p$V1 * N / (N + p$c1) * WH

  fH <- (photo0 - p$w0 * upt_pot0) / (p$theta + p$w0)
  fH <- min(max(fH, 0), Fceil)

  fH_ret <- (1 - p$lambda) * fH

  gC0 <- photo0 - p$theta * fH
  gC1 <- photo1
  gN0 <- p$w0 * (upt_pot0 + fH_ret)
  gN1 <- p$w1 * upt_pot1

  g0 <- min(gC0, gN0)
  g1 <- min(gC1, gN1)

  growth0 <- g0 * B0
  growth1 <- g1 * B1
  pos0 <- max(growth0, 0); neg0 <- max(-growth0, 0)
  pos1 <- max(growth1, 0); neg1 <- max(-growth1, 0)

  demand0   <- q0 * pos0
  demand1   <- q1 * pos1
  fix0      <- fH * B0
  fix0_ret  <- fH_ret * B0
  fix0_leak <- p$lambda * fH * B0
  uptake0   <- max(demand0 - fix0_ret, 0)
  leak0     <- max(fix0_ret - demand0, 0) + fix0_leak
  uptake1   <- demand1

  M0 <- (p$mu0 + p$d0) * B0
  M1 <- (p$mu1 + p$d1) * B1

  dB0 <- growth0 - M0
  dB1 <- growth1 - M1
  dO0 <- M0 + neg0 - (p$m0 * WM + p$phi) * O0
  dO1 <- M1 + neg1 - (p$m1 * WM + p$phi) * O1
  dN  <- p$I + p$m0 * WM * q0 * O0 + p$m1 * WM * q1 * O1 - uptake0 - uptake1 + leak0 - p$k * N
  dH  <- min(p$P, p$s + p$r0 * B0 + p$r1 * B1) - p$gamma * H
  dFIX <- fix0

  list(c(dB0, dB1, dO0, dO1, dN, dH, dFIX))
}

mass_balance_test_row2 <- function(p = default_params_new, P_const = 5,
                                    t_max = 1000, tol = 1e-7) {
  p_sealed <- modifyList(p, list(I = 0, k = 0, phi = 0, P = P_const))
  y0 <- c(B0 = 0.01, B1 = 0.01, O0 = 0.005, O1 = 0.005, N = 0.01, H = 0.01, FIXCUM = 0)
  out <- ode(y = y0, times = seq(0, t_max, by = 1), func = rhs,
             parms = p_sealed, method = "lsoda", rtol = 1e-10, atol = 1e-12)
  totN <- out[, "B0"] / p$w0 + out[, "B1"] / p$w1 +
          out[, "O0"] / p$w0 + out[, "O1"] / p$w1 + out[, "N"]
  resid <- totN - out[, "FIXCUM"]
  drift <- max(abs(resid - resid[1]))
  cat(sprintf("Row 2 sealed N drift: %.3e  ->  %s\n",
              drift, if (drift < tol) "PASS" else "FAIL"))
  invisible(drift)
}

if (RUN_MASS_BALANCE_TESTS) {
  mass_balance_test_row1()
  mass_balance_test_row2()
}

storm_shape_a <- 2.222
g_per_m2_per_mm <- 1000

calibrate_storm_high <- function(mm_per_year, rain_days_per_year, shape_a = storm_shape_a) {
  target_annual <- mm_per_year * g_per_m2_per_mm
  mean_storm_depth <- target_annual / rain_days_per_year
  mean_storm_depth * (shape_a^2 + 1)
}

sample_storm_depth <- function(storm_high) {
  r <- rbeta(1, storm_shape_a, 1)
  storm_high * (1 - r^(1 / storm_shape_a))
}

daily_rainfall <- function(storm_high, p_rain_day) {
  if (runif(1) < p_rain_day) sample_storm_depth(storm_high) else 0.0
}

simulate <- function(y0 = c(B0 = 0.01, B1 = 0.01, O0 = 0.005, O1 = 0.005,
                             N = 0.01, H = 0.01, FIXCUM = 0),
                      t_max = 500, day_length = 1,
                      mm_per_year = 500, rain_days_per_year = 50,
                      params = default_params_new) {
  storm_high <- calibrate_storm_high(mm_per_year, rain_days_per_year)
  p_rain_day <- rain_days_per_year / 365

  n_days <- round(t_max / day_length)
  y <- y0
  t_now <- 0

  t_hist <- t_now
  y_hist <- matrix(y, nrow = 1, dimnames = list(NULL, names(y0)))
  rain_hist <- 0

  for (i in seq_len(n_days)) {
    params$P <- daily_rainfall(storm_high, p_rain_day)
    out <- ode(y = y, times = c(t_now, t_now + day_length), func = rhs,
               parms = params, method = "lsoda")
    y <- out[nrow(out), -1]
    names(y) <- names(y0)
    t_now <- t_now + day_length

    t_hist <- c(t_hist, t_now)
    y_hist <- rbind(y_hist, y)
    rain_hist <- c(rain_hist, params$P)
  }

  list(t = t_hist, Y = y_hist, rain = rain_hist)
}

panelA_rdpy <- 50
panelA_d1 <- 0.25

set.seed(0)
pA_new <- default_params_new
pA_new$d1 <- panelA_d1
solA_new <- simulate(t_max = 1000, rain_days_per_year = panelA_rdpy, params = pA_new)
dfA_new <- rbind(
  data.frame(time = solA_new$t, biomass = pmax(solA_new$Y[, "B0"], 0), species = "B0"),
  data.frame(time = solA_new$t, biomass = pmax(solA_new$Y[, "B1"], 0), species = "B1")
)
p_panelA2 <- ggplot(dfA_new, aes(time, biomass, color = species)) +
  geom_line(linewidth = lw) +
  scale_color_manual(values = species_colors) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Time (day)", y = "Biomass (g)") +
  common_theme +
  theme(legend.position = "none")

panelB_rdpy <- 50
panelB_d1 <- 0.03

set.seed(0)
pB_new <- default_params_new
pB_new$d1 <- panelB_d1
solB_new <- simulate(t_max = 1000, rain_days_per_year = panelB_rdpy, params = pB_new)
dfB_new <- rbind(
  data.frame(time = solB_new$t, biomass = pmax(solB_new$Y[, "B0"], 0), species = "B0"),
  data.frame(time = solB_new$t, biomass = pmax(solB_new$Y[, "B1"], 0), species = "B1")
)
p_panelB2 <- ggplot(dfB_new, aes(time, biomass, color = species)) +
  geom_line(linewidth = lw) +
  scale_color_manual(values = species_colors) +
  labs(x = "Time (day)", y = "Biomass (g)") +
  common_theme +
  theme(legend.position = "none")

phase_df2 <- as.data.frame(read_excel("~/Downloads/phase_diagram_data_v2_reclass.xlsx"))
example_points2 <- data.frame(rainy_days_per_year = c(panelA_rdpy, panelB_rdpy),
                               d1 = c(panelA_d1, panelB_d1))
p_panelC2 <- plot_phase_diagram(
  phase_df2, "rainy_days_per_year", "d1",
  xlab = expression(paste("Wet days (days yr"^-1, ")")),
  ylab = expression(paste("B1 disturbance (events yr"^-1, ")")),
  example_points = example_points2
)

species_legend <- get_legend(p_panelA2 + theme(legend.position = "bottom"))
phase_legend <- build_phase_legend()

panels_grid <- plot_grid(
  p_panelA1, p_panelB1, p_panelC1,
  p_panelA2, p_panelB2, p_panelC2,
  nrow = 2, align = "hv", axis = "tblr"
)

legends_row <- plot_grid(species_legend, phase_legend, nrow = 1, rel_widths = c(0.25, 0.75))

final_figure <- plot_grid(panels_grid, legends_row, ncol = 1, rel_heights = c(1, 0.2))

ggsave("main_figure_merged.png", final_figure, width = 15, height = 12.3, dpi = 300, bg = "white")

appendix_row1 <- data.frame(
  parameter = c(names(default_params_row1),
                "panelA_I", "panelA_d1", "panelB_I", "panelB_d1",
                "y0 shared by panels A, B (B0,B1,O0,O1,N,FIXCUM)"),
  value = c(unlist(default_params_row1),
            panelA_I, panelA_d1_row1, panelB_I, panelB_d1_row1,
            paste(y0_row1, collapse = ", "))
)
write.csv(appendix_row1, "main_figure_merged_row1_appendix.csv", row.names = FALSE)

appendix_row2 <- data.frame(
  parameter = c(names(default_params_new),
                "panelA_rain_days_per_year", "panelA_d1",
                "panelB_rain_days_per_year", "panelB_d1",
                "y0 shared by panels A, B (B0,B1,O0,O1,N,H,FIXCUM)"),
  value = c(unlist(default_params_new),
            panelA_rdpy, panelA_d1,
            panelB_rdpy, panelB_d1,
            paste(c(0.01, 0.01, 0.005, 0.005, 0.01, 0.01, 0), collapse = ", "))
)
write.csv(appendix_row2, "main_figure_merged_row2_appendix.csv", row.names = FALSE)

print(final_figure)
