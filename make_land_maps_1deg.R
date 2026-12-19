library(terra)

g25 <- rast("evap_rate_0p25deg.tif")
w25 <- rast("wetdays_1995_2014_0p25deg_land.tif")

gamma_1deg <- aggregate(g25, fact = 4, fun = "mean", na.rm = TRUE)
wet_1deg   <- aggregate(w25, fact = 4, fun = "mean", na.rm = TRUE)
wet_1deg <- round(wet_1deg)

both_valid <- !is.na(gamma_1deg) & !is.na(wet_1deg)
gamma_1deg <- mask(gamma_1deg, both_valid, maskvalues = FALSE)
wet_1deg   <- mask(wet_1deg,   both_valid, maskvalues = FALSE)

n_land <- global(both_valid, "sum", na.rm = TRUE)[[1]]
cat(sprintf("1deg grid: %d x %d = %d cells total, %d land cells\n",
            nrow(gamma_1deg), ncol(gamma_1deg),
            nrow(gamma_1deg) * ncol(gamma_1deg), n_land))
cat(sprintf("gamma: min=%.5f max=%.5f mean=%.5f\n",
            global(gamma_1deg, "min", na.rm = TRUE)[[1]],
            global(gamma_1deg, "max", na.rm = TRUE)[[1]],
            global(gamma_1deg, "mean", na.rm = TRUE)[[1]]))
cat(sprintf("wet:   min=%.0f max=%.0f mean=%.1f\n",
            global(wet_1deg, "min", na.rm = TRUE)[[1]],
            global(wet_1deg, "max", na.rm = TRUE)[[1]],
            global(wet_1deg, "mean", na.rm = TRUE)[[1]]))

writeRaster(gamma_1deg, "evap_rate_1deg.tif", overwrite = TRUE)
writeRaster(wet_1deg, "wetdays_1995_2014_1deg_land.tif", overwrite = TRUE, datatype = "INT2S")
cat("wrote evap_rate_1deg.tif, wetdays_1995_2014_1deg_land.tif\n")

df <- as.data.frame(c(gamma_1deg, wet_1deg), xy = TRUE, na.rm = TRUE)
names(df) <- c("lon", "lat", "gamma", "wet")
df <- df[, c("lon", "lat", "wet", "gamma")]
stopifnot(nrow(df) == n_land)
MAX_LAT <- 80
cat(sprintf("dropping %d land cells north of %g N\n", sum(df$lat > MAX_LAT), MAX_LAT))
df <- df[df$lat <= MAX_LAT, ]
write.csv(df, "global_grid_points_1deg.csv", row.names = FALSE)
cat(sprintf("wrote global_grid_points_1deg.csv (%d rows)\n", nrow(df)))
