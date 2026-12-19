SRC_DIR <- if (file.exists("phase_lib.R")) "." else path.expand("~/Downloads")
MAIN_R  <- file.path(SRC_DIR, "main_figure_merged.R")
source(file.path(SRC_DIR, "phase_lib.R"))
library(ggplot2); library(cowplot); library(readxl)

src <- readLines(MAIN_R, warn = FALSE)
eval(parse(text = paste(src[grep("^col_cyano <- ", src):
                            (grep("^plot_phase_diagram <- function", src) - 1)],
                        collapse = "\n")), envir = globalenv())

FS <- 10

category_labels["true_bistable"] <- "Bistability"
.tmp_col <- category_bg[["true_bistable"]]
category_bg["true_bistable"] <- category_bg[["coexistence_involved"]]
category_bg["coexistence_involved"] <- .tmp_col
category_bg["true_bistable"] <- "#a6761d"
for (.mixcat in c("bare_B0_mix", "bare_B1_mix", "bare_B0_B1_mix")) {
  category_bg[.mixcat] <- col_bare
  category_pattern[.mixcat] <- "none"
}

category_bg["missing"] <- "grey75"; category_pattern["missing"] <- "none"

build_phase_legend <- function(show_missing = FALSE) {
  cats <- c("bare", "cyanobacteria", "true_bistable", "coexistence_involved", "moss")
  labs <- c(bare = "Bare", cyanobacteria = "Cyanobacteria", true_bistable = "Bistability",
            coexistence_involved = "Coexistence", moss = "Moss", missing = "Not computed")
  if (show_missing) cats <- c(cats, "missing")
  entries <- lapply(cats, function(ct) {
    sw <- make_swatch(category_bg[[ct]], category_pattern[[ct]] == "stripe",
                      category_pattern_fill[[ct]])
    lb <- ggdraw() + draw_label(labs[[ct]], size = 10, hjust = 0, x = 0.05)
    plot_grid(sw, lb, ncol = 2, rel_widths = c(0.317, 0.683))
  })
  plot_grid(plotlist = entries, ncol = 1)
}

I_LOW   <- 0.001;   I_HIGH  <- 0.01;   I_TAGS  <- c("_I0p001", "_I0p01")
M0_LOW  <- 0.02;    M0_HIGH <- 0.05;   M0_TAGS <- c("_I0p001_m0p02", "_I0p001_m0p05")
I_DEF   <- default_params_new$I
M0_DEF  <- default_params_new$m0

PHASE_DIR <- path.expand(Sys.getenv("PHASE_DIR",
  if (dir.exists(file.path(SRC_DIR, "phase_tables"))) file.path(SRC_DIR, "phase_tables") else "~/Downloads"))
read_phase <- function(tag) {
  f <- file.path(PHASE_DIR, paste0("phase_gamma_wet", tag, c(".xlsx", ".csv")))
  f <- f[file.exists(f)][1]
  if (is.na(f)) stop("missing phase file: phase_gamma_wet", tag, ".{xlsx,csv} in ",
                     PHASE_DIR, call. = FALSE)
  d <- if (grepl("\\.xlsx$", f)) as.data.frame(read_excel(f)) else read.csv(f)
  stopifnot(all(c("wet", "gamma", "category") %in% names(d)))
  cat(sprintf("%s: %d points (%d x %d)\n", basename(f), nrow(d),
              length(unique(d$wet)), length(unique(d$gamma))))
  n_miss <- sum(d$category %in% c("missing", "failed"))
  if (n_miss > 0) cat(sprintf("  WARNING: %d points not computed (shown grey)\n", n_miss))
  d
}

gA <- read_phase(I_TAGS[1]);  gB <- read_phase(I_TAGS[2])
gC <- read_phase(M0_TAGS[1]); gD <- read_phase(M0_TAGS[2])
any_missing <- any(sapply(list(gA, gB, gC, gD), function(g) any(g$category %in% c("missing", "failed"))))

axis_lab <- list(
  wet   = expression(paste("Wet days (days yr"^-1, ")")),
  gamma = expression(paste("Evaporation rate (day"^-1, ")"))
)

plot_phase <- function(df, title) {
  dx <- diff(sort(unique(df$wet))[1:2]); dy <- diff(sort(unique(df$gamma))[1:2])
  gap <- df$category %in% c("missing", "failed")
  miss <- df[gap, ]; df <- df[!gap, ]
  df$region <- factor(df$category, levels = category_order, labels = category_labels)
  df$pattern <- category_pattern[df$category]; df$pf <- category_pattern_fill[df$category]
  sd_ <- df[df$pattern == "stripe", ]
  p <- ggplot() + geom_tile(data = df, aes(wet, gamma, fill = region), show.legend = FALSE)
  if (nrow(miss) > 0)
    p <- p + geom_tile(data = miss, aes(wet, gamma), width = dx, height = dy,
                       fill = category_bg[["missing"]])
  if (nrow(sd_) > 0)
    p <- p + geom_segment(data = sd_, aes(x=wet-dx/2, xend=wet+dx/2,
                                          y=gamma-dy/2, yend=gamma+dy/2,
                                          color=pf), linewidth=0.2, show.legend=FALSE)
  p + scale_color_identity() +
    scale_fill_manual(values = setNames(category_bg, category_labels[category_order]),
                      drop = FALSE) +
    scale_x_continuous(expand = c(0,0)) + scale_y_continuous(expand = c(0,0)) +
    labs(x = axis_lab$wet, y = axis_lab$gamma) + common_theme +
    theme(plot.title = element_blank(),
          axis.text = element_text(size = FS), axis.title = element_text(size = FS))
}

num <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE)
phase_title <- function(I, m0) bquote(I == .(num(I)) * "," ~~ m[0] == .(num(m0)))
pA <- plot_phase(gA, phase_title(I_LOW,  M0_DEF))
pB <- plot_phase(gB, phase_title(I_HIGH, M0_DEF))
pC <- plot_phase(gC, phase_title(I_LOW,  M0_LOW))
pD <- plot_phase(gD, phase_title(I_LOW,  M0_HIGH))

LEG_W <- 0.177
legend_col <- plot_grid(NULL, build_phase_legend(any_missing), NULL, ncol = 1,
                        rel_heights = c(0.5, 1, 0.5))
rowAB <- plot_grid(pA, pB, ncol = 2, align = "hv", axis = "tblr")
rowCD <- plot_grid(pC, pD, ncol = 2, align = "hv", axis = "tblr")
panels <- plot_grid(rowAB, rowCD, ncol = 1)
fig <- plot_grid(panels, legend_col, nrow = 1, rel_widths = c(1, LEG_W))
if (interactive()) print(fig)
out_png <- file.path(SRC_DIR, "fig2_phase.png")
ggsave(out_png, fig, width = 10.65, height = 8, dpi = 300, bg = "white")
cat("\nwrote", normalizePath(out_png), "\n")
