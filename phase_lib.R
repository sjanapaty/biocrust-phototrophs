suppressPackageStartupMessages({ library(deSolve); library(parallel) })

.src <- readLines(if (exists("MAIN_R")) MAIN_R else "main_figure_merged.R", warn = FALSE)
.ev <- function(a, b) eval(parse(text = paste(.src[a:b], collapse = "\n")), envir = globalenv())

.ev(grep("^default_params_row1 <- list\\(", .src), grep("^y0_row1 <- ", .src))
.ev(grep("^default_params_new <- list\\(", .src),
    grep("^if \\(RUN_MASS_BALANCE_TESTS\\)", .src) - 1)
.ev(grep("^storm_shape_a <- ", .src), grep("^panelA_rdpy <- ", .src) - 1)

y0_row2 <- c(B0 = 0.01, B1 = 0.01, O0 = 0.005, O1 = 0.005,
             N = 0.01, H = 0.01, FIXCUM = 0)

cfg_int <- function(nm, default) as.integer(Sys.getenv(nm, as.character(default)))
cfg_num <- function(nm, default) as.numeric(Sys.getenv(nm, as.character(default)))

GRID_N <- cfg_int("GRID_N", 20)
N_ICS  <- cfg_int("N_ICS",  4)
T_MAX  <- cfg_num("T_MAX",  500)
SHARED_RAIN <- cfg_int("SHARED_RAIN", 0) == 1

n_cores <- function() {
  s <- Sys.getenv("SLURM_CPUS_PER_TASK", "")
  if (nzchar(s)) as.integer(s) else max(1, detectCores() - 1)
}

biomass_threshold <- 1.0

classify_state <- function(B0, B1, thresh = biomass_threshold) {
  b0 <- B0 >= thresh; b1 <- B1 >= thresh
  if (!b0 && !b1) "bare" else if (b0 && !b1) "cyanobacteria" else
    if (b1 && !b0) "moss" else "coexistence"
}

classify_grid_point <- function(s) {
  if ("coexistence" %in% s) return("coexistence_involved")
  s <- sort(unique(s))
  if (identical(s, c("cyanobacteria", "moss")))         return("true_bistable")
  if (identical(s, c("bare", "cyanobacteria", "moss"))) return("bare_B0_B1_mix")
  if (identical(s, c("bare", "cyanobacteria")))         return("bare_B0_mix")
  if (identical(s, c("bare", "moss")))                  return("bare_B1_mix")
  if (identical(s, "bare"))                             return("bare")
  if (identical(s, "cyanobacteria"))                    return("cyanobacteria")
  if (identical(s, "moss"))                             return("moss")
  stop("unclassified: ", paste(s, collapse = ","))
}

theta_from_phi <- function(phi, w0 = 7) w0 * phi / (1 - phi)

make_rain <- function(t_max, day_length = 1, mm_per_year = 500,
                      rain_days_per_year = 50) {
  storm_high <- calibrate_storm_high(mm_per_year, rain_days_per_year)
  p_rain <- rain_days_per_year / 365
  vapply(seq_len(ceiling(t_max / day_length)),
         function(i) daily_rainfall(storm_high, p_rain), numeric(1))
}

rhs_forced <- function(t, y, p) { p$P <- p$Pfun(t); rhs(t, y, p) }

simulate_fast <- function(y0 = y0_row2, t_max = 1000, day_length = 1,
                          mm_per_year = 500, rain_days_per_year = 50,
                          params = default_params_new, rain = NULL) {
  if (is.null(rain))
    rain <- make_rain(t_max, day_length, mm_per_year, rain_days_per_year)
  params$Pfun <- approxfun((seq_along(rain) - 1) * day_length, rain,
                           method = "constant", rule = 2)
  out <- ode(y = y0, times = seq(0, t_max, by = day_length), func = rhs_forced,
             parms = params, method = "lsoda", rtol = 1e-7, atol = 1e-9,
             maxsteps = 1e6)
  list(t = out[, 1], Y = out[, -1, drop = FALSE], rain = rain)
}

run_grid <- function(tag, xname, xvals, yname, yvals, base_settings, eval_fn) {
  grid <- expand.grid(x = xvals, y = yvals)
  cat(sprintf("[%s] %s x %s : %d points x %d ICs, t_max=%g, %d cores\n",
              tag, xname, yname, nrow(grid), N_ICS, T_MAX, n_cores()))
  flush.console()
  t0 <- Sys.time()
  grid$category <- unlist(mclapply(seq_len(nrow(grid)), function(i) {
    sett <- base_settings
    sett[[xname]] <- grid$x[i]
    sett[[yname]] <- grid$y[i]
    eval_fn(i, sett)
  }, mc.cores = n_cores()))
  names(grid)[1:2] <- c(xname, yname)
  cat(sprintf("[%s] done in %.0fs\n", tag,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  print(table(grid$category)); flush.console()
  attr(grid, "axes") <- c(xname, yname)
  grid
}

save_grid <- function(grid, base, outdir = Sys.getenv("OUTDIR", ".")) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  df <- as.data.frame(grid)
  csv <- file.path(outdir, paste0(base, ".csv"))
  write.csv(df, csv, row.names = FALSE)
  xl <- file.path(outdir, paste0(base, ".xlsx"))
  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(df, xl)
    cat("wrote ", xl, " and ", csv, "\n", sep = "")
  } else {
    cat("wrote ", csv, "  [writexl not installed -- no .xlsx written]\n", sep = "")
  }
  invisible(df)
}

grid_basename <- function(row, xname, yname) sprintf("phase_%s_%s_%s", row, xname, yname)
