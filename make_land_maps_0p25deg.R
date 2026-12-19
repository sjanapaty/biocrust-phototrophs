library(terra)

PET_TIF     <- path.expand(Sys.getenv("PET_TIF", "~/Downloads/et0_v31_yr.tif"))
WETDAYS_TIF <- path.expand(Sys.getenv("WETDAYS_TIF", "wetdays_1995_2014_0p25deg.tif"))
PET_CAP_MM  <- 4000

if (!file.exists(PET_TIF)) stop("missing PET file: ", PET_TIF, call. = FALSE)
if (!file.exists(WETDAYS_TIF)) stop("missing wet-days file: ", WETDAYS_TIF, call. = FALSE)

wet <- rast(WETDAYS_TIF)
cat(sprintf("wet-days template: %s res, extent %s\n",
            paste(res(wet), collapse = " x "),
            paste(round(as.vector(ext(wet)), 3), collapse = ", ")))

pet <- rast(PET_TIF)
pet_capped <- clamp(pet, upper = PET_CAP_MM, values = TRUE)
n_capped <- global(pet > PET_CAP_MM, "sum", na.rm = TRUE)[[1]]
cat(sprintf("PET: capped %d pixel(s) above %d mm/yr\n", n_capped, PET_CAP_MM))

gamma_native <- pet_capped / 1095
names(gamma_native) <- "gamma"

fact <- round(res(wet)[1] / res(gamma_native)[1])
cat(sprintf("aggregating PET by factor %d (native res %.6f -> ~%.4f deg)\n",
            fact, res(gamma_native)[1], fact * res(gamma_native)[1]))
gamma_agg <- aggregate(gamma_native, fact = fact, fun = "mean", na.rm = TRUE)

gamma_0p25 <- resample(gamma_agg, wet, method = "bilinear")
names(gamma_0p25) <- "gamma"

cat(sprintf("gamma (1/day) on land: min=%.5f max=%.5f mean=%.5f, %d land cells\n",
            global(gamma_0p25, "min", na.rm = TRUE)[[1]],
            global(gamma_0p25, "max", na.rm = TRUE)[[1]],
            global(gamma_0p25, "mean", na.rm = TRUE)[[1]],
            global(!is.na(gamma_0p25), "sum", na.rm = TRUE)[[1]]))

writeRaster(gamma_0p25, "evap_rate_0p25deg.tif", overwrite = TRUE)
cat("wrote evap_rate_0p25deg.tif\n\n")

wet_land <- mask(wet, gamma_0p25)
cat(sprintf("wet days on land: min=%.0f max=%.0f mean=%.1f, %d land cells (was %d cells total)\n",
            global(wet_land, "min", na.rm = TRUE)[[1]],
            global(wet_land, "max", na.rm = TRUE)[[1]],
            global(wet_land, "mean", na.rm = TRUE)[[1]],
            global(!is.na(wet_land), "sum", na.rm = TRUE)[[1]],
            global(!is.na(wet), "sum", na.rm = TRUE)[[1]]))

writeRaster(wet_land, "wetdays_1995_2014_0p25deg_land.tif", overwrite = TRUE, datatype = "FLT4S")
cat("wrote wetdays_1995_2014_0p25deg_land.tif\n")
