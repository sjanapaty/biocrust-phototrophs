.need <- c("ggplot2", "cowplot", "patchwork", "sf", "rnaturalearth",
           "rnaturalearthdata", "scales")
.missing <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.missing))
  stop("install first:  install.packages(c(", paste0('"', .missing, '"', collapse = ", "),
       "))", call. = FALSE)
library(ggplot2); library(cowplot); library(patchwork)
library(sf); library(rnaturalearth)

DATA_DIR <- path.expand(Sys.getenv("DATA_DIR", if (file.exists("fig3.R")) "." else "~/Downloads"))
data_file <- function(fn) {
  f <- file.path(DATA_DIR, fn)
  if (!file.exists(f)) stop("missing input: ", f, call. = FALSE)
  f
}

category_bg <- c(bare = "#ffffff", cyanobacteria = "#d95f02", true_bistable = "#a6761d",
                 coexistence_involved = "#7570b3", moss = "#1b9e77")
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

legend_cats <- names(category_bg)
legend_labs <- c(bare = "Bare", cyanobacteria = "Cyanobacteria", true_bistable = "Bistability",
                 coexistence_involved = "Coexistence", moss = "Moss")

SCENARIOS <- c(present = "Present",
               ssp245  = "SSP2-4.5 (2041-2060)")
LOOKUP_FILES <- c(present = "global_map_lookup.csv",
                  ssp245  = "global_map_lookup_ssp245.csv")

biome_group <- c(
  "Deserts & Xeric Shrublands"                     = "Desert",
  "Tropical & Subtropical Moist Broadleaf Forests" = "Tropical forest",
  "Tropical & Subtropical Dry Broadleaf Forests"   = "Tropical forest",
  "Tropical & Subtropical Coniferous Forests"      = "Tropical forest",
  "Temperate Broadleaf & Mixed Forests"            = "Temperate forest",
  "Temperate Conifer Forests"                      = "Temperate forest",
  "Boreal Forests/Taiga"                           = "Boreal forest",
  "Tundra"                                         = "Tundra",
  "Temperate Grasslands, Savannas & Shrublands"    = "Grassland",
  "Tropical & Subtropical Grasslands, Savannas & Shrublands" = "Grassland",
  "Mediterranean Forests, Woodlands & Scrub"       = "Mediterranean"
)
bio <- read.csv(data_file("global_map_biomes.csv"))[, c("lon", "lat", "biome_name")]

R_EARTH <- 6371.0088
read_cells <- function(fn) {
  d <- read.csv(data_file(fn))
  d$cat <- ifelse(d$category %in% c("bare_B0_mix", "bare_B1_mix", "bare_B0_B1_mix"),
                  "bare", d$category)
  stopifnot(all(d$cat %in% legend_cats))
  d$cat <- factor(d$cat, levels = legend_cats)
  d <- merge(d, bio, by = c("lon", "lat"), all.x = TRUE)
  d$biome <- unname(biome_group[d$biome_name])
  d$area <- R_EARTH^2 * (pi / 180) *
    (sin((d$lat + 0.5) * pi / 180) - sin((d$lat - 0.5) * pi / 180))
  d
}
cells <- lapply(LOOKUP_FILES, read_cells)
stopifnot(length(unique(vapply(cells, nrow, 1L))) == 1)

sites <- read.csv(data_file("site_climate.csv"))
stopifnot(nrow(sites) == 274, all(sites$category %in% c("B0", "B1")))
site_cells <- unique(data.frame(category = sites$category,
                                lat = floor(sites$Lat) + 0.5, lon = floor(sites$Long) + 0.5))
site_fill <- scales::alpha(c(B0 = "white", B1 = "#66a61e"), 0.9)
site_cells$point_fill <- site_fill[site_cells$category]
SITE_SIZE <- 1.6; SITE_STROKE <- 0.8
cat(sprintf("field sites: %d in %d (type, 1 deg cell) markers\n", nrow(sites), nrow(site_cells)))

MAP_XLIM <- c(-180, 180); MAP_YLIM <- c(-58, 85)
coast <- ne_coastline(scale = 50, returnclass = "sf")
COL_UNCHANGED <- "grey90"
COL_OCEAN <- "white"
make_map <- function(d, title, present = NULL, sites = NULL) {
  if (is.null(present)) {
    shown <- d; unchanged <- d[0, ]
  } else {
    now <- present$cat[match(paste(d$lon, d$lat), paste(present$lon, present$lat))]
    changed <- as.character(d$cat) != as.character(now)
    shown <- d[changed, ]; unchanged <- d[!changed, ]
    cat(sprintf("%s: %d of %d cells change state\n", title, sum(changed), nrow(d)))
  }
  site_layer <- if (is.null(sites)) NULL else list(
    geom_point(data = sites, aes(lon, lat, shape = category, fill = I(point_fill)),
               size = SITE_SIZE, stroke = SITE_STROKE, colour = "black"),
    scale_shape_manual(values = c(B0 = 21, B1 = 24), guide = "none"))
  ggplot() +
    geom_tile(data = unchanged, aes(lon, lat), fill = COL_UNCHANGED,
              width = 1.02, height = 1.02) +
    geom_tile(data = shown, aes(lon, lat, fill = cat), width = 1.02, height = 1.02) +
    geom_sf(data = coast, colour = "grey35", linewidth = 0.15) +
    site_layer +
    scale_fill_manual(values = category_bg, guide = "none", drop = FALSE) +
    coord_sf(xlim = MAP_XLIM, ylim = MAP_YLIM, expand = FALSE) +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 8) +
    theme(panel.background = element_rect(fill = COL_OCEAN, colour = NA),
          panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.4),
          panel.grid = element_blank(),
          axis.text = element_text(size = 8),
          plot.title = element_text(size = 8, hjust = 0.5))
}

biome_area <- function(d) {
  d <- d[!is.na(d$biome), ]
  ab <- aggregate(area ~ biome + cat, data = d, FUN = sum)
  ab$frac <- ab$area / ave(ab$area, ab$biome, FUN = sum)
  ab
}
areas <- lapply(cells, biome_area)

biome_order <- with(areas$present, names(sort(tapply(area, biome, sum), decreasing = TRUE)))
stack_order <- c("bare", "moss", "true_bistable", "coexistence_involved", "cyanobacteria")
y_max <- 1.2 * max(vapply(areas, function(a) max(tapply(a$area, a$biome, sum)), 1) / 1e6)

for (s in names(areas)) {
  tab <- xtabs(area / 1e6 ~ factor(biome, levels = biome_order) +
                 factor(cat, levels = rev(stack_order)), data = areas[[s]])
  cat(sprintf("\n%s -- area by biome (10^6 km^2):\n", SCENARIOS[[s]]))
  print(round(cbind(tab, total = rowSums(tab)), 2))
}

MAP_ASPECT <- diff(MAP_YLIM) / diff(MAP_XLIM) / cos(mean(MAP_YLIM) * pi / 180)
BAR_ASPECT <- 0.59
biome_label <- function(x) sub("Mediterranean", "Mediter-\nranean", sub(" ", "\n", x))
make_bars <- function(ab) {
  ab$biome <- factor(ab$biome, levels = biome_order)
  ab$cat <- factor(ab$cat, levels = stack_order)
  ggplot(ab, aes(biome, area / 1e6, fill = cat)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.25) +
    scale_fill_manual(values = category_bg[stack_order], guide = "none") +
    scale_x_discrete(labels = biome_label, drop = FALSE) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, y_max)) +
    labs(x = NULL, y = expression(paste("Area (10"^6, " km"^2, ")")),
         title = " ") +
    common_theme +
    theme(aspect.ratio = BAR_ASPECT, plot.title = element_text(size = 8),
          axis.text.x = element_text(size = 7.5))
}

area_change <- function(ab) {
  key <- c("biome", "cat")
  m <- merge(ab[, c(key, "area")], areas$present[, c(key, "area")], by = key,
             all = TRUE, suffixes = c("_fut", "_now"))
  m[is.na(m)] <- 0
  m$change <- (m$area_fut - m$area_now) / 1e6
  m
}
changes <- lapply(areas["ssp245"], area_change)
ch_lim <- 1.15 * max(vapply(changes, function(m) max(
  tapply(pmax(m$change, 0), m$biome, sum), -tapply(pmin(m$change, 0), m$biome, sum)), 1))
change_order <- function(m) names(sort(tapply(pmax(m$change, 0), m$biome, sum), decreasing = TRUE))
for (s in names(changes)) {
  tab <- xtabs(change ~ factor(biome, levels = change_order(changes[[s]])) +
                 factor(cat, levels = rev(stack_order)), data = changes[[s]])
  cat(sprintf("\n%s -- change in area vs present (10^6 km^2):\n", SCENARIOS[[s]]))
  print(round(tab, 2))
}
make_change_bars <- function(m) {
  m$biome <- factor(m$biome, levels = change_order(m))
  m$cat <- factor(m$cat, levels = stack_order)
  ggplot(m, aes(biome, change, fill = cat)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_col(width = 0.7, color = "black", linewidth = 0.25) +
    scale_fill_manual(values = category_bg[stack_order], guide = "none") +
    scale_x_discrete(labels = biome_label, drop = FALSE) +
    scale_y_continuous(expand = c(0, 0), limits = c(-ch_lim, ch_lim)) +
    labs(x = NULL, y = expression(paste(Delta, " Area (10"^6, " km"^2, ")")),
         title = " ") +
    common_theme +
    theme(aspect.ratio = BAR_ASPECT, plot.title = element_text(size = 8),
          axis.text.x = element_text(size = 7.5))
}

row_legend <- function(title) {
  SW <- 0.30; STEP <- 0.36; TEXT_GAP <- 0.1
  TOP <- 0.09; HEAD <- 0.21
  at <- function(d) unit(1, "npc") - unit(d, "in")
  text <- function(txt, x, y) grid::textGrob(txt, unit(x, "in"), at(y), hjust = 0,
                                             gp = grid::gpar(fontsize = 8))
  cols <- category_bg; labs <- legend_labs[names(category_bg)]
  grobs <- list(text(title, 0, TOP + 0.07))
  for (i in seq_along(cols)) {
    y <- TOP + HEAD + (i - 1) * STEP + SW / 2
    grobs <- c(grobs, list(
      grid::rectGrob(unit(SW / 2, "in"), at(y), unit(SW, "in"), unit(SW, "in"),
                     gp = grid::gpar(fill = cols[[i]], col = "black", lwd = 0.3 * .pt)),
      text(labs[[i]], SW + TEXT_GAP, y)))
  }
  wrap_elements(panel = grid::grobTree(children = do.call(grid::gList, grobs)))
}

panels <- list(
  make_map(cells$present, SCENARIOS[["present"]], sites = site_cells),
  make_bars(areas$present),
  row_legend(expression(paste("Predicted Area (10"^6, " km"^2, ")"))),
  make_map(cells$ssp245, SCENARIOS[["ssp245"]], present = cells$present),
  make_change_bars(changes$ssp245),
  row_legend(expression(paste("Predicted ", Delta, " Area (10"^6, " km"^2, ")"))))
LEG_W <- 1.4
fig <- wrap_plots(panels, ncol = 3,
                  widths = unit(c(1 / MAP_ASPECT, 1 / BAR_ASPECT, LEG_W),
                                c("null", "null", "in")))
FIG_W <- 11 + LEG_W; FIG_H <- 6.4
fig_locked <- gtable::gtable_add_grob(
  gtable::gtable(unit(FIG_W, "null"), unit(FIG_H, "null"), respect = TRUE),
  patchwork::patchworkGrob(fig), 1, 1)
if (interactive()) { grid::grid.newpage(); grid::grid.draw(fig_locked) }
out_png <- file.path(DATA_DIR, "fig3.png")
ggsave(out_png, fig_locked, width = FIG_W, height = FIG_H, dpi = 300, bg = "white")
cat("\nwrote", normalizePath(out_png), "\n")
