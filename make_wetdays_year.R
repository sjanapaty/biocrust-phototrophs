library(terra)

WET_THRESH_M <- 0.001
args <- commandArgs(trailingOnly = TRUE)

if (args[1] == "--combine") {
  files <- sort(list.files(args[2], pattern = "^wetfrac_[0-9]{4}\\.tif$", full.names = TRUE))
  stopifnot(length(files) > 0)
  cat(sprintf("combining %d years: %s to %s\n", length(files),
              basename(files[1]), basename(files[length(files)])))
  wet <- mean(rast(files)) * 365
  names(wet) <- "wet_days"
  writeRaster(wet, args[3], overwrite = TRUE, datatype = "FLT4S")
  cat(sprintf("wrote %s: min=%.1f max=%.1f mean=%.1f\n", args[3],
              global(wet, "min", na.rm = TRUE)[[1]],
              global(wet, "max", na.rm = TRUE)[[1]],
              global(wet, "mean", na.rm = TRUE)[[1]]))
} else {
  r <- rast(args[1])
  stopifnot(nlyr(r) %in% c(365, 366))
  frac <- rotate(sum(r >= WET_THRESH_M) / nlyr(r))
  names(frac) <- "wet_fraction"
  writeRaster(frac, args[2], overwrite = TRUE, datatype = "FLT4S")
  cat(sprintf("%s: %d days, mean wet fraction %.3f\n", basename(args[2]), nlyr(r),
              global(frac, "mean", na.rm = TRUE)[[1]]))
}
