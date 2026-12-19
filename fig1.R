.need <- c("ggplot2", "cowplot", "patchwork", "sf", "rnaturalearth",
           "rnaturalearthdata", "deSolve")
.missing <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.missing))
  stop("install first:  install.packages(c(", paste0('"', .missing, '"', collapse = ", "),
       "))", call. = FALSE)

SRC_DIR <- if (file.exists("phase_lib.R")) "." else path.expand("~/Downloads")
MAIN_R  <- file.path(SRC_DIR, "main_figure_merged.R")
for (.f in c("phase_lib.R", "main_figure_merged.R"))
  if (!file.exists(file.path(SRC_DIR, .f)))
    stop("missing ", .f, " in ", normalizePath(SRC_DIR), call. = FALSE)
source(file.path(SRC_DIR, "phase_lib.R"))
library(ggplot2); library(cowplot); library(patchwork)
library(sf); library(rnaturalearth)

src <- readLines(MAIN_R, warn = FALSE)
eval(parse(text = paste(src[grep("^col_cyano <- ", src):
                            (grep("^plot_phase_diagram <- function", src) - 1)],
                        collapse = "\n")), envir = globalenv())

category_labels["true_bistable"] <- "Bistability"
.tmp_col <- category_bg[["true_bistable"]]
category_bg["true_bistable"] <- category_bg[["coexistence_involved"]]
category_bg["coexistence_involved"] <- .tmp_col
category_bg["true_bistable"] <- "#a6761d"
for (.mixcat in c("bare_B0_mix", "bare_B1_mix", "bare_B0_B1_mix")) {
  category_bg[.mixcat] <- category_bg[["bare"]]
  category_pattern[.mixcat] <- "none"
}

build_phase_legend <- function() {
  cats <- c("bare", "cyanobacteria", "true_bistable", "coexistence_involved", "moss")
  labs <- c(bare = "Bare", cyanobacteria = "Cyanobacteria", true_bistable = "Bistability",
            coexistence_involved = "Coexistence", moss = "Moss")
  entries <- lapply(cats, function(ct) {
    sw <- make_swatch(category_bg[[ct]], category_pattern[[ct]] == "stripe",
                      category_pattern_fill[[ct]])
    lb <- ggdraw() + draw_label(labs[[ct]], size = 8, hjust = 0, x = 0.05)
    plot_grid(sw, lb, ncol = 2, rel_widths = c(0.35, 0.65))
  })
  plot_grid(plotlist = entries, ncol = 1)
}

PHASE_DIR <- path.expand(Sys.getenv("PHASE_DIR",
  if (dir.exists(file.path(SRC_DIR, "phase_tables"))) file.path(SRC_DIR, "phase_tables") else "~/Downloads"))
read_phase <- function(base, xcol, ycol) {
  f <- file.path(PHASE_DIR, paste0(base, ".csv"))
  if (!file.exists(f)) stop("missing phase file: ", f, call. = FALSE)
  d <- read.csv(f)
  stopifnot(all(c(xcol, ycol, "category") %in% names(d)))
  cat(sprintf("%s: %d points (%d x %d)\n", basename(f), nrow(d),
              length(unique(d[[xcol]])), length(unique(d[[ycol]]))))
  d
}
I_DEFAULT  <- 0.001
PHASE_BASE <- "phase_gamma_wet_I0p001"
SNAP_BASE  <- "phase_gamma_wet_I0p001_y50"
SNAP_TMAX  <- 50
g2 <- read_phase(PHASE_BASE, "wet", "gamma")

T1 <- 25; T2 <- 100
snap_file <- file.path(PHASE_DIR, paste0(SNAP_BASE, ".csv"))
if (file.exists(snap_file)) {
  g_T1 <- read_phase(SNAP_BASE, "wet", "gamma")
  if (T1 != SNAP_TMAX) {
    stopifnot(paste0("category_y", T1) %in% names(g_T1))
    g_T1$category <- g_T1[[paste0("category_y", T1)]]
  }
  stopifnot(nrow(g_T1) == nrow(g2))
} else {
  warning(SNAP_BASE, " not in ", PHASE_DIR, " (run_all.sh I0p001_y50) -- ",
          "panel C shows the 100-yr table as a placeholder", call. = FALSE)
  g_T1 <- g2
}
g_T2 <- g2

SITE_FILE <- file.path(SRC_DIR, "site_climate.csv")
if (!file.exists(SITE_FILE)) stop("missing site file: ", SITE_FILE, call. = FALSE)
sites <- read.csv(SITE_FILE)
stopifnot(nrow(sites) == 274, all(sites$category %in% c("B0", "B1")),
          !anyNA(sites[, c("wet", "gamma", "Lat", "Long")]))
cat(sprintf("field sites: %d total (%d B0, %d B1)\n", nrow(sites),
            sum(sites$category == "B0"), sum(sites$category == "B1")))

axis_lab <- list(
  wet   = expression(paste("Wet days (days yr"^-1, ")")),
  gamma = expression(paste("Evaporation rate (day"^-1, ")"))
)

plot_phase <- function(df, xn, yn, title = NULL) {
  df$region <- factor(df$category, levels = category_order, labels = category_labels)
  df$pattern <- category_pattern[df$category]; df$pf <- category_pattern_fill[df$category]
  dx <- diff(sort(unique(df[[xn]]))[1:2]); dy <- diff(sort(unique(df[[yn]]))[1:2])
  sd_ <- df[df$pattern == "stripe", ]
  p <- ggplot() + geom_tile(data = df, aes(.data[[xn]], .data[[yn]], fill = region),
                            show.legend = FALSE)
  if (nrow(sd_) > 0)
    p <- p + geom_segment(data = sd_, aes(x=.data[[xn]]-dx/2, xend=.data[[xn]]+dx/2,
                                          y=.data[[yn]]-dy/2, yend=.data[[yn]]+dy/2,
                                          color=pf), linewidth=0.2, show.legend=FALSE)
  p + scale_color_identity() +
    scale_fill_manual(values = setNames(category_bg, category_labels[category_order]),
                      drop = FALSE, guide = "none") +
    scale_x_continuous(expand = c(0,0)) + scale_y_continuous(expand = c(0,0)) +
    labs(x = axis_lab[[xn]], y = axis_lab[[yn]], title = title) + common_theme +
    theme(plot.title = element_text(size = 8, hjust = 0.5))
}

site_fill <- scales::alpha(c(B0 = "white", B1 = "#66a61e"), 0.9)
site_size <- 2.5
sites$point_fill <- site_fill[sites$category]

site_layer <- list(
  geom_point(data = sites, aes(wet, gamma, shape = category, fill = I(point_fill)),
             size = site_size, stroke = 1.1, color = "black"),
  scale_shape_manual(values = c(B0 = 21, B1 = 24), guide = "none"))
pC <- plot_phase(g_T1, "wet", "gamma", bquote(italic(T)[1] == .(T1) ~ "yr")) + site_layer
pD <- plot_phase(g_T2, "wet", "gamma", bquote(italic(T)[2] == .(T2) ~ "yr")) + site_layer

site_legend <- get_legend(
  ggplot(sites, aes(wet, gamma, shape = category, fill = I(point_fill))) +
    geom_point(size = site_size, stroke = 1.1, color = "black") +
    scale_shape_manual(values = c(B0 = 21, B1 = 24),
                       labels = c(B0 = "Cyanobacteria", B1 = "Moss"), name = NULL,
                       guide = guide_legend(override.aes = list(fill = site_fill))) +
    theme(legend.position = "right", legend.key = element_rect(fill = NA, color = NA),
          legend.key.spacing.y = unit(0.15, "cm")))

gw_dx <- diff(sort(unique(g2$wet)))[1]
gw_dy <- diff(sort(unique(g2$gamma)))[1]
nearest_category <- function(wet, gamma) {
  d2 <- ((g2$wet - wet) / gw_dx)^2 + ((g2$gamma - gamma) / gw_dy)^2
  g2$category[which.min(d2)]
}
sites$predicted_raw <- mapply(nearest_category, sites$wet, sites$gamma)
pred_bucket <- c(
  cyanobacteria = "B0", moss = "B1",
  true_bistable = "Coexistence", coexistence_involved = "Coexistence",
  bare_B0_mix = "Coexistence", bare_B1_mix = "Coexistence", bare_B0_B1_mix = "Coexistence",
  bare = NA_character_
)
sites$predicted <- pred_bucket[sites$predicted_raw]
sites_pred <- sites[!is.na(sites$predicted), ]
cat("confusion table (rows predicted, columns observed):\n"); print(table(sites$predicted, sites$category, useNA = "ifany"))

g2$tau_plot <- ifelse(g2$tau > 0, g2$tau / 365, NA_real_)
tau_range <- range(g2$tau_plot, na.rm = TRUE)
tau_plot_range <- c(floor(tau_range[1] / 10) * 10, ceiling(tau_range[2] / 10) * 10)
tau_breaks <- pretty(tau_plot_range, n = 4)
tau_breaks <- tau_breaks[tau_breaks > tau_plot_range[1] & tau_breaks <= tau_plot_range[2]]
tau_labels <- parse(text = ifelse(tau_breaks >= 100, "''>=100", tau_breaks))

tau_guide <- guide_colorbar(direction = "vertical", barwidth = unit(0.3, "cm"),
                             barheight = unit(2.2, "cm"), frame.colour = "black",
                             frame.linewidth = 0.5, title = expression(tau ~ "(years)"),
                             theme = theme(legend.ticks = element_blank(),
                                           legend.title = element_text(size = 8, margin = margin(b = 6))))
tau_col <- "#e6ab02"
tau_fill <- scale_fill_gradient(
  low = "grey90", high = tau_col,
  limits = tau_plot_range, breaks = tau_breaks, labels = tau_labels,
  na.value = "white", guide = tau_guide)

sites_misclass_B0 <- sites_pred[sites_pred$category == "B0" & sites_pred$predicted == "B1", ]
cat(sprintf("misclassified B0 sites (observed B0, predicted B1): %d\n",
            nrow(sites_misclass_B0)))

pE <- ggplot(g2, aes(wet, gamma, fill = tau_plot)) +
  geom_tile() +
  tau_fill +
  geom_point(data = sites_misclass_B0, aes(wet, gamma), inherit.aes = FALSE,
             shape = 21, size = site_size, stroke = 1.1, color = "black",
             fill = site_fill[["B0"]]) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = axis_lab$wet, y = axis_lab$gamma) +
  common_theme +
  theme(legend.position = "right",
        legend.key = element_rect(fill = NA, color = NA),
        legend.margin = margin(15, 4, 2, 4))
tau_legend <- get_legend(pE)
pE <- pE + theme(legend.position = "none")

MAP_YLIM <- c(-68, 90)
world <- ne_countries(scale = 50, returnclass = "sf")
world <- world[world$continent != "Antarctica", ]

site_cells <- unique(data.frame(category = sites$category,
                                Lat = floor(sites$Lat) + 0.5,
                                Long = floor(sites$Long) + 0.5))
site_cells$point_fill <- site_fill[site_cells$category]
cat(sprintf("map site markers: %d sites in %d (type, 1-degree cell) pairs\n",
            nrow(sites), nrow(site_cells)))

pA <- ggplot() +
  geom_sf(data = world, fill = "grey80", colour = "grey80", linewidth = 0.15) +
  geom_point(data = site_cells, aes(Long, Lat, shape = category, fill = I(point_fill)),
             size = site_size, stroke = 1.1, color = "black") +
  scale_shape_manual(values = c(B0 = 21, B1 = 24), guide = "none") +
  coord_sf(xlim = c(-180, 180), ylim = MAP_YLIM, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(panel.background = element_rect(fill = "white", colour = NA),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.4),
        panel.grid = element_blank(),
        axis.text = element_text(size = 8))

DYN_WET <- 200; DYN_GAMMA <- 0.5; DYN_TMAX <- 110
BAND_HALF <- 0.75
p_dyn <- modifyList(default_params_new, list(I = I_DEFAULT, gamma = DYN_GAMMA, d1 = 5e-4))
set.seed(0)
sim <- simulate_fast(y0 = y0_row2, t_max = DYN_TMAX * 365, rain_days_per_year = DYN_WET,
                     mm_per_year = 500, params = p_dyn)
dyn_df <- rbind(data.frame(time = sim$t / 365, v = pmax(sim$Y[, "B0"], 0), species = "B0"),
                data.frame(time = sim$t / 365, v = pmax(sim$Y[, "B1"], 0), species = "B1"))
pB <- ggplot(dyn_df, aes(time, v, color = species)) +
  annotate("rect", xmin = c(T1, T2) - BAND_HALF, xmax = c(T1, T2) + BAND_HALF,
           ymin = -Inf, ymax = Inf, fill = "grey60", alpha = 0.3) +
  geom_line(linewidth = lw) +
  annotate("text", x = c(T1, T2) - BAND_HALF - 0.5, y = Inf,
           label = c("T[1]", "T[2]"), parse = TRUE,
           hjust = 1, vjust = 1.4, size = 8 / .pt) +
  scale_color_manual(values = species_colors,
                     labels = c(B0 = "Cyanobacteria", B1 = "Moss")) +
  scale_x_continuous(limits = c(0, DYN_TMAX), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 125), expand = c(0, 0)) +
  labs(x = "Time (yr)", y = expression(paste("Biomass (g C m"^-2, ")"))) +
  common_theme + theme(legend.position = "right", legend.title = element_blank(),
                       legend.text = element_text(size = 8))
species_legend <- get_legend(pB)
pB <- pB + theme(legend.position = "none")

fig <- pA + pB +
  wrap_elements(full = plot_grid(NULL, site_legend, species_legend, NULL, ncol = 1,
                                 rel_heights = c(0.3, 1, 1, 0.3))) +
  pC + pD + pE +
  wrap_elements(full = plot_grid(build_phase_legend(), tau_legend, ncol = 1,
                                 rel_heights = c(1, 0.8))) +
  plot_layout(design = "AABC\nDEFG", widths = unit(c(1, 1, 1, 1.2), c("null", "null", "null", "in")))
FIG_W <- 11; FIG_H <- 6.4
fig_locked <- gtable::gtable_add_grob(
  gtable::gtable(unit(FIG_W, "null"), unit(FIG_H, "null"), respect = TRUE),
  patchwork::patchworkGrob(fig), 1, 1)

if (interactive()) { grid::grid.newpage(); grid::grid.draw(fig_locked) }
out_png <- file.path(SRC_DIR, "fig1.png")
ggsave(out_png, fig_locked, width = FIG_W, height = FIG_H, dpi = 300, bg = "white")
cat("\nwrote", normalizePath(out_png), "\n")
