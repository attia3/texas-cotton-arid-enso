#!/usr/bin/env Rscript

# Calculate the Figure 6 contrasts from the annual modeled relative-yield
# rasters. The reference is the mean of all 51 years, not Neutral years.

departure_groups <- function(enso, raster_years, years = 1975:2025) {
  if (!all(c("year", "phase") %in% names(enso))) {
    stop("The ENSO table must contain year and phase columns.", call. = FALSE)
  }
  if (!is.numeric(enso$year) || anyNA(enso$year) || anyDuplicated(enso$year)) {
    stop("The ENSO table must have one numeric year per row and no duplicates.", call. = FALSE)
  }
  if (!all(years %in% raster_years) || anyDuplicated(raster_years)) {
    stop("Expected one annual relative-yield raster per year; missing years: ",
         paste(setdiff(years, raster_years), collapse = ", "), call. = FALSE)
  }
  phase <- enso$phase[match(years, enso$year)]
  if (!all(phase %in% c("El Nino", "La Nina", "Neutral"))) {
    stop("Missing or unrecognized ENSO phase within the analysis period.", call. = FALSE)
  }
  groups <- list(all_years = years, el_nino = years[phase == "El Nino"],
                 la_nina = years[phase == "La Nina"])
  if (length(groups$el_nino) == 0L || length(groups$la_nina) == 0L) {
    stop("At least one El Nino and one La Nina year are required.", call. = FALSE)
  }
  groups
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args) %in% c(2L, 3L)) {
    stop("Usage: Rscript scripts/make_relative_yield_departures.R ",
         "OUTPUT_DIR COTTON_AREA_GEOJSON [ENSO_CSV]", call. = FALSE)
  }
  missing <- c("terra", "sf", "ggplot2")
  missing <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install: ", paste(missing, collapse = ", "), call. = FALSE)

  output_dir <- normalizePath(args[[1L]], mustWork = TRUE)
  area <- sf::st_make_valid(sf::st_read(args[[2L]], quiet = TRUE))
  enso_path <- if (length(args) == 3L) args[[3L]] else "inputs/enso_years_1975_2025.csv"
  enso <- read.csv(enso_path, stringsAsFactors = FALSE)

  # The pipeline stores both relative yield and 1 - relative yield here.
  # Match only the relative-yield files, not the complementary loss files.
  pattern <- "^relative_yield_([0-9]{4})[.]tif$"
  files <- list.files(file.path(output_dir, "relative_yield_loss"),
                      pattern = pattern, full.names = TRUE)
  raster_years <- as.integer(sub(pattern, "\\1", basename(files)))
  groups <- departure_groups(enso, raster_years)
  mean_raster <- function(years) {
    layers <- terra::rast(files[match(years, raster_years)])
    terra::app(layers, fun = "mean", na.rm = TRUE)
  }
  overall <- mean_raster(groups$all_years)
  departures <- list(el_nino = mean_raster(groups$el_nino) - overall,
                     la_nina = mean_raster(groups$la_nina) - overall)
  labels <- c(el_nino = "El Ni\u00f1o minus all-year mean",
              la_nina = "La Ni\u00f1a minus all-year mean")
  map_data <- do.call(rbind, lapply(names(departures), function(key) {
    names(departures[[key]]) <- "departure"
    vals <- as.data.frame(departures[[key]], xy = TRUE, na.rm = TRUE)
    vals$comparison <- factor(rep(labels[[key]], nrow(vals)), levels = unname(labels))
    vals
  }))
  limit <- max(c(0, abs(map_data$departure)))
  if (!nrow(map_data) || !is.finite(limit)) stop("No finite departure data.", call. = FALSE)
  if (limit == 0) limit <- 0.01
  raster_crs <- sf::st_crs(terra::crs(overall))
  if (is.na(raster_crs) || is.na(sf::st_crs(area))) {
    stop("Both rasters and the cotton boundary require a defined CRS.", call. = FALSE)
  }

  figure <- ggplot2::ggplot(map_data, ggplot2::aes(x, y, fill = departure)) +
    ggplot2::geom_tile() +
    ggplot2::geom_sf(data = area, inherit.aes = FALSE, fill = NA,
                    color = "grey20", linewidth = 0.2) +
    ggplot2::facet_wrap(~comparison, nrow = 1L) +
    ggplot2::coord_sf(crs = raster_crs, default_crs = raster_crs, expand = FALSE) +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
                                  midpoint = 0, limits = c(-limit, limit),
                                  name = "Relative-yield difference") +
    ggplot2::labs(title = "ENSO departures from average relative yield",
                  subtitle = "Positive values indicate greater modeled relative yield than the 1975\u20132025 average",
                  x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", axis.text = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())

  raster_dir <- file.path(output_dir, "relative_yield_departures")
  figure_dir <- file.path(output_dir, "manuscript_figures")
  dir.create(raster_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  terra::writeRaster(overall, file.path(raster_dir, "all_year_mean_relative_yield.tif"), overwrite = TRUE)
  for (key in names(departures)) {
    terra::writeRaster(departures[[key]], file.path(raster_dir, paste0(key, "_minus_all_year_mean.tif")),
                       overwrite = TRUE)
  }
  ggplot2::ggsave(file.path(figure_dir, "figure_6_enso_relative_yield_departures.png"),
                  plot = figure, width = 7.2, height = 4.2, units = "in", dpi = 300, bg = "white")
}

if (sys.nframe() == 0L) main()
